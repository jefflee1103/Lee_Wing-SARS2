"""Tests for the app's OMERO log-in, using a stand-in for omero-py's BlitzGateway."""

import threading
import time
import types

import pytest

from bigfish_pypeline import omero_session

Ice = pytest.importorskip("Ice")
Glacier2 = pytest.importorskip("Glacier2")
omero_gateway = pytest.importorskip("omero.gateway")

KEY = "2a3b4c5d-6e7f-8091-a2b3-c4d5e6f70819"
PASSWORD = "secret-Pa55word"
HOST = "omero.example.org"
PORT = 4064
FAST = 0.02


class FakeProperties:
    def __init__(self):
        self.values = {}

    def setProperty(self, name, value):
        self.values[name] = value


class FakeClient:
    """Stand-in for omero.client: holds the session key and the communicator's properties."""

    def __init__(self, key):
        self.key = key
        self.properties = FakeProperties()
        self.ic = self

    def getProperties(self):
        return self.properties

    def getSessionId(self):
        return self.key


class FakeGateway:
    """Stand-in for omero.gateway.BlitzGateway, keeping the password where the real one does.

    `outcome` is True (logged in), an error raised by `connect`, or an error that
    `connect` keeps as its last error while it answers False.
    """

    made = []
    outcome = True
    alive = True

    def __init__(self, username=None, passwd=None, host=None, port=None, secure=None, **kwargs):
        self._ic_props = {"omero.user": username, "omero.pass": passwd}
        self.host, self.port, self.secure = host, port, secure
        self.c = FakeClient(KEY)
        self.closed = []
        self.keep_alives = 0
        self.last_error = None
        FakeGateway.made.append(self)

    def connect(self, sUuid=None):
        for name, value in self._ic_props.items():
            self.c.properties.setProperty(name, str(value))
        outcome = FakeGateway.outcome
        if outcome is True:
            return True
        if isinstance(outcome, Ice.SyscallException):
            raise outcome
        self.last_error = outcome if outcome is not False else None
        return False

    def getLastError(self):
        return self.last_error

    def keepAlive(self):
        self.keep_alives += 1
        return FakeGateway.alive

    def close(self, hard=True):
        self.closed.append(hard)


@pytest.fixture
def gateway(monkeypatch):
    FakeGateway.made = []
    FakeGateway.outcome = True
    FakeGateway.alive = True
    monkeypatch.setattr(omero_gateway, "BlitzGateway", FakeGateway)
    monkeypatch.setattr(omero_session, "KEEP_ALIVE_SECONDS", FAST)
    yield FakeGateway
    omero_session.forget()
    omero_session.release_handed_over()


def wait_until(condition, seconds=5):
    end = time.monotonic() + seconds
    while not condition():
        assert time.monotonic() < end
        time.sleep(FAST)


def contains(value, text, seen=None):
    """True when `text` is found in `value` or in anything it holds (attributes, lists, dicts)."""
    seen = set() if seen is None else seen
    if id(value) in seen:
        return False
    seen.add(id(value))
    if isinstance(value, (types.ModuleType, type)):
        return False
    if isinstance(value, str):
        return text in value
    if isinstance(value, dict):
        return any(contains(k, text, seen) or contains(v, text, seen) for k, v in value.items())
    if isinstance(value, (list, tuple, set)):
        return any(contains(item, text, seen) for item in value)
    if hasattr(value, "__dict__") and not isinstance(value, type):
        return contains(vars(value), text, seen)
    return False


# Logging in


def test_log_in(gateway):
    login = omero_session.connect("ana", PASSWORD, HOST, "4064")
    [conn] = gateway.made
    assert login.conn is conn
    assert (login.host, login.port, login.username) == (HOST, PORT, "ana")
    assert (conn.host, conn.port, conn.secure) == (HOST, PORT, True)
    assert login.logged_in and not login.handed_over
    login.close()


def test_password_kept_nowhere(gateway):
    login = omero_session.log_in("ana", PASSWORD, HOST, PORT)
    assert not contains(login, PASSWORD)
    assert not contains(gateway.made[0], PASSWORD)
    assert not contains({name: value for name, value in vars(omero_session).items()
                         if not name.startswith("__")}, PASSWORD)
    assert PASSWORD not in repr(login)


def test_text_form_has_no_session_key(gateway):
    login = omero_session.log_in("ana", PASSWORD, HOST, PORT)
    text = repr(login) + str(login)
    assert KEY not in text
    assert "ana" in text and HOST in text


def test_wrong_password(gateway):
    gateway.outcome = Glacier2.PermissionDeniedException(reason=f"Password check failed for {PASSWORD} {KEY}")
    with pytest.raises(omero_session.OmeroLoginError) as caught:
        omero_session.log_in("ana", PASSWORD, HOST, PORT)
    assert str(caught.value) == "The OMERO user name or password is wrong."
    assert caught.value.__cause__ is None and caught.value.__context__ is None
    assert omero_session.current_login() is None
    conn = gateway.made[0]
    assert conn.closed == [False]
    assert not contains([conn._ic_props, conn.c.properties.values], PASSWORD)


@pytest.mark.parametrize("error", [
    Ice.ConnectionRefusedException(error=61),
    Ice.DNSException(host=HOST),
    None,
])
def test_server_not_reachable(gateway, error):
    gateway.outcome = error if error is not None else False
    with pytest.raises(omero_session.OmeroLoginError) as caught:
        omero_session.log_in("ana", PASSWORD, HOST, PORT)
    message = str(caught.value)
    assert message.startswith(f"Cannot reach the OMERO server {HOST} on port {PORT}.")
    assert PASSWORD not in message and KEY not in message
    assert caught.value.__cause__ is None and caught.value.__context__ is None


def test_other_refusal_hides_password_and_key(gateway):
    gateway.outcome = Glacier2.CannotCreateSessionException(reason=f"no session for {PASSWORD} ({KEY})")
    with pytest.raises(omero_session.OmeroLoginError) as caught:
        omero_session.log_in("ana", PASSWORD, HOST, PORT)
    message = str(caught.value)
    assert message.startswith(f"The OMERO server {HOST} refused the log-in (")
    assert PASSWORD not in message and KEY not in message


@pytest.mark.parametrize("username, password, host, port, expected", [
    (" ", PASSWORD, HOST, PORT, "Enter your OMERO user name."),
    ("ana", "", HOST, PORT, "Enter your OMERO password."),
    ("ana", PASSWORD, " ", PORT, "Enter the OMERO server."),
    ("ana", PASSWORD, HOST, "40a", "The OMERO port must be a whole number, such as 4064."),
])
def test_missing_values(gateway, username, password, host, port, expected):
    with pytest.raises(omero_session.OmeroLoginError, match=f"^{expected}$"):
        omero_session.log_in(username, password, host, port)
    assert gateway.made == []


# Log-out and a second log-in


def test_log_out_ends_the_session_once(gateway):
    login = omero_session.log_in("ana", PASSWORD, HOST, PORT)
    assert omero_session.current_login() is login
    assert omero_session.log_out() is True
    assert omero_session.current_login() is None
    assert gateway.made[0].closed == [True]
    assert not login.logged_in
    assert omero_session.log_out() is False
    login.close()
    assert gateway.made[0].closed == [True]


def test_second_log_in_ends_the_first(gateway):
    first = omero_session.log_in("ana", PASSWORD, HOST, PORT)
    second = omero_session.log_in("ben", PASSWORD, HOST, PORT)
    assert gateway.made[0].closed == [True]
    assert gateway.made[1].closed == []
    assert omero_session.current_login() is second
    assert not first.logged_in


def test_keep_alive_until_closed(gateway):
    login = omero_session.log_in("ana", PASSWORD, HOST, PORT)
    conn = gateway.made[0]
    wait_until(lambda: conn.keep_alives >= 3)
    omero_session.log_out()
    assert not login.keeping_alive
    count = conn.keep_alives
    time.sleep(FAST * 5)
    assert conn.keep_alives == count


def test_keep_alive_stops_when_the_session_is_gone(gateway):
    gateway.alive = False
    login = omero_session.log_in("ana", PASSWORD, HOST, PORT)
    wait_until(lambda: not login.keeping_alive)
    assert gateway.made[0].keep_alives == omero_session.KEEP_ALIVE_TRIES


def test_forget_does_not_contact_the_server(gateway):
    login = omero_session.log_in("ana", PASSWORD, HOST, PORT)
    conn = gateway.made[0]
    omero_session.forget()
    assert omero_session.current_login() is None
    assert conn.closed == []
    wait_until(lambda: not login.keeping_alive)
    count = conn.keep_alives
    time.sleep(FAST * 5)
    assert conn.keep_alives == count


def test_log_in_from_several_threads(gateway):
    logins = []

    def log_in(name):
        logins.append(omero_session.log_in(name, PASSWORD, HOST, PORT))

    threads = [threading.Thread(target=log_in, args=(f"user{n}",)) for n in range(5)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    current = omero_session.current_login()
    assert current in logins
    # every log-in but the one kept has been ended, once
    for login in logins:
        assert login.conn.closed == ([] if login is current else [True])


# Hand-over to a batch


def test_hand_over(gateway):
    login = omero_session.log_in("ana", PASSWORD, HOST, PORT)
    conn = gateway.made[0]
    extra_env = login.hand_over()
    assert extra_env == {omero_session.SESSION_VARIABLE: KEY}
    assert omero_session.SESSION_VARIABLE == "BIGFISH_PYPELINE_OMERO_SESSION"
    assert omero_session.current_login() is None
    assert login.handed_over and not login.logged_in
    assert KEY not in repr(login)
    # the handed-over connection is kept alive until it is let go of
    count = conn.keep_alives
    wait_until(lambda: conn.keep_alives > count)

    login.close()
    assert omero_session.log_out() is False
    assert conn.closed == []
    assert login.keeping_alive

    assert login.release() is True
    assert conn.closed == [False]
    assert login.release() is False
    omero_session._end_at_exit()
    assert conn.closed == [False]
    assert not login.keeping_alive


def test_release_every_handed_over_log_in(gateway):
    login = omero_session.log_in("ana", PASSWORD, HOST, PORT)
    login.hand_over()
    assert omero_session.release_handed_over() == 1
    assert gateway.made[0].closed == [False]
    assert omero_session.release_handed_over() == 0
    assert login.release() is False


def test_exit_ends_the_log_in_and_lets_go_of_a_handed_over_one(gateway):
    handed = omero_session.log_in("ana", PASSWORD, HOST, PORT)
    handed.hand_over()
    omero_session.log_in("ben", PASSWORD, HOST, PORT)
    omero_session._end_at_exit()
    assert gateway.made[0].closed == [False]
    assert gateway.made[1].closed == [True]
    assert omero_session.current_login() is None


def test_take_back(gateway):
    login = omero_session.log_in("ana", PASSWORD, HOST, PORT)
    login.hand_over()
    assert login.take_back() is True
    assert omero_session.current_login() is login
    assert login.logged_in and not login.handed_over
    assert login.keeping_alive
    assert gateway.made[0].closed == []
    assert omero_session.release_handed_over() == 0
    omero_session.log_out()
    assert gateway.made[0].closed == [True]


def test_take_back_after_another_log_in(gateway):
    first = omero_session.log_in("ana", PASSWORD, HOST, PORT)
    first.hand_over()
    second = omero_session.log_in("ben", PASSWORD, HOST, PORT)
    assert first.take_back() is False
    assert omero_session.current_login() is second
    # nobody uses the first session any more, so it is ended
    assert gateway.made[0].closed == [True]


def test_take_back_after_release(gateway):
    login = omero_session.log_in("ana", PASSWORD, HOST, PORT)
    login.hand_over()
    login.release()
    assert login.take_back() is False
    assert omero_session.current_login() is None
    assert gateway.made[0].closed == [False]


def test_hand_over_of_an_ended_log_in(gateway):
    login = omero_session.log_in("ana", PASSWORD, HOST, PORT)
    omero_session.log_out()
    with pytest.raises(omero_session.OmeroLoginError, match="Log in to OMERO"):
        login.hand_over()


# A connection that rejoined the session after a drop


def test_the_log_in_goes_on_with_a_rejoined_connection(gateway):
    login = omero_session.log_in("ana", PASSWORD, HOST, PORT)
    old = gateway.made[0]
    rejoined = FakeGateway()
    assert login.use_connection(rejoined) is True
    assert login.conn is rejoined
    # the reader that rejoined has let go of the old connection; it is not closed again
    assert old.closed == []
    assert rejoined.closed == []
    wait_until(lambda: rejoined.keep_alives >= 1)
    count = old.keep_alives
    time.sleep(FAST * 5)
    assert old.keep_alives == count
    assert login.use_connection(rejoined) is True
    assert login.use_connection(None) is True
    assert login.conn is rejoined and rejoined.closed == []
    omero_session.log_out()
    assert rejoined.closed == [True]
    assert old.closed == []


def test_the_keep_alive_starts_again_with_a_rejoined_connection(gateway):
    gateway.alive = False
    login = omero_session.log_in("ana", PASSWORD, HOST, PORT)
    wait_until(lambda: not login.keeping_alive)
    gateway.alive = True
    rejoined = FakeGateway()
    assert login.use_connection(rejoined) is True
    assert login.keeping_alive
    wait_until(lambda: rejoined.keep_alives >= 1)
    omero_session.log_out()
    assert not login.keeping_alive


@pytest.mark.parametrize("ending", ["log_out", "hand_over"])
def test_a_rejoined_connection_is_let_go_of_when_the_log_in_is_no_longer_the_apps(gateway, ending):
    login = omero_session.log_in("ana", PASSWORD, HOST, PORT)
    first = gateway.made[0]
    if ending == "log_out":
        omero_session.log_out()
    else:
        login.hand_over()
    rejoined = FakeGateway()
    assert login.use_connection(rejoined) is False
    assert rejoined.closed == [False]
    assert login.conn is first


def test_omero_loaded_only_when_logging_in():
    import subprocess
    import sys

    code = ("import sys; from bigfish_pypeline import omero_session; "
            "assert 'omero' not in sys.modules and 'Ice' not in sys.modules")
    subprocess.run([sys.executable, "-c", code], check=True)
