"""The app's log-in to OMERO.

The app is a local tool for one person, so the app keeps one log-in for its whole
process: a browser refresh or a second tab finds the same log-in. The log-in is kept
alive while the app uses it, ended at log-out and when the app stops, and handed to
a batch run when one starts; the batch run then keeps the session alive and ends it.

The password is used once, to log in, and kept nowhere. The session key never
appears in a message or in the text form of a log-in.

The `omero` package is imported only inside the functions that talk to the server.
"""

import atexit
import threading

from bigfish_pypeline import io

# The environment variable through which the app hands its session key to a batch run.
SESSION_VARIABLE = "BIGFISH_PYPELINE_OMERO_SESSION"

# How often the server is told that the session is still in use, in seconds.
KEEP_ALIVE_SECONDS = 60

# The keep-alive stops after this many failures in a row (the session is gone).
KEEP_ALIVE_TRIES = 3

# Where omero-py keeps the password (a key of the gateway's settings and of the
# settings of its connection to the server).
_PASSWORD_SETTING = "omero.pass"

LOGGED_IN = "logged in"
HANDED_OVER = "handed over to a batch run"
ENDED = "ended"


class OmeroLoginError(Exception):
    """A log-in to OMERO that could not be made or used; the message is one plain sentence."""


class OmeroLogin:
    """A log-in to OMERO: the connection, the server and the user name.

    The session is kept alive in the background every `keep_alive_seconds` until
    the log-in is ended or let go of, or the session is gone.

    conn: the connection, for reading images (see the OMERO functions of `io`).
    """

    def __init__(self, conn, host, port, username, keep_alive_seconds=None):
        self.conn = conn
        self.host = host
        self.port = int(port)
        self.username = username
        self.state = LOGGED_IN
        self._seconds = KEEP_ALIVE_SECONDS if keep_alive_seconds is None else keep_alive_seconds
        self._stop = threading.Event()
        self._start_keeping_alive()

    def __repr__(self):
        return f"<OMERO log-in of {self.username} at {self.host}, port {self.port}: {self.state}>"

    __str__ = __repr__

    @property
    def logged_in(self):
        """True while the app may use this log-in."""
        return self.state == LOGGED_IN

    @property
    def handed_over(self):
        """True while a batch run owns the session and the app still holds the connection."""
        return self.state == HANDED_OVER

    @property
    def keeping_alive(self):
        """True while the session is kept alive from here."""
        return self._keeper.is_alive()

    def _start_keeping_alive(self):
        self._keeper = threading.Thread(target=self._keep_alive, args=(self._seconds,), daemon=True,
                                        name="OMERO keep-alive")
        self._keeper.start()

    def _keep_alive(self, seconds):
        failures = 0
        while not self._stop.wait(seconds):
            try:
                alive = self.conn.keepAlive()
            except Exception:
                alive = False
            failures = 0 if alive else failures + 1
            if failures >= KEEP_ALIVE_TRIES:
                break

    def _stop_keeping_alive(self, wait=True):
        self._stop.set()
        if wait and self._keeper is not threading.current_thread():
            self._keeper.join(timeout=2)

    def close(self):
        """Log out: end the session for every program using it.

        A log-in handed to a batch run is left as it is: the batch run owns its
        session, and `release` lets go of the connection.
        """
        with _lock:
            if self.state in (HANDED_OVER, ENDED):
                return
            self.state = ENDED
            if _state["login"] is self:
                _state["login"] = None
        self._stop_keeping_alive()
        try:
            self.conn.close()
        except Exception:
            pass

    def use_connection(self, conn):
        """Go on with `conn`, a connection that rejoined this log-in's session after the
        connection dropped (see `io.OmeroImageReader`, which has let go of the connection used
        before, without ending the session); the keep-alive follows it, and starts again if
        it had stopped after failures, since the session has been rejoined.

        Returns True when the app may go on using this log-in. Returns False when the log-in
        has been ended or handed to a batch run in the meantime; `conn` is then let go of,
        without ending the session. None, or the connection already in use, changes nothing.
        """
        with _lock:
            if self.state != LOGGED_IN:
                if conn is not None and conn is not self.conn:
                    io.detach_session(conn)
                return False
            if conn is not None and conn is not self.conn:
                self.conn = conn
                if not self._keeper.is_alive() and not self._stop.is_set():
                    self._start_keeping_alive()
            return True

    def hand_over(self):
        """Give the session to a batch run about to be started.

        Returns the variables to pass to `runs.start_run` as `extra_env`. From then on
        the batch run owns the session and the app never ends it; the app is logged
        out. The connection is held, and kept alive, until `release` (or
        `release_handed_over`) is called once the batch run has its run folder or
        has ended. When the batch run could not be started, `take_back` keeps the
        user logged in.
        """
        with _lock:
            if self.state != LOGGED_IN:
                raise OmeroLoginError("Log in to OMERO first, then start the batch again.")
            try:
                key = io.session_key(self.conn)
            except ConnectionError:
                raise OmeroLoginError("The OMERO log-in has ended. Log in to OMERO again.") from None
            self.state = HANDED_OVER
            if _state["login"] is self:
                _state["login"] = None
            _state["handed_over"].append(self)
        return {SESSION_VARIABLE: key}

    def take_back(self):
        """Undo `hand_over` when the batch run could not be started.

        Returns True when the user is logged in with this log-in again. Returns False
        when it was let go of already, or when the user has logged in again in the
        meantime; the session of this log-in is then ended, as nothing uses it.
        """
        with _lock:
            if self.state != HANDED_OVER:
                return False
            _state["handed_over"].remove(self)
            if _state["login"] is None:
                self.state = LOGGED_IN
                _state["login"] = self
                return True
            self.state = LOGGED_IN
        self.close()
        return False

    def release(self):
        """Let go of a handed-over connection without ending the session, which the
        batch run owns. Returns True when it was let go of now, False when there was
        nothing to let go of."""
        with _lock:
            if self.state != HANDED_OVER:
                return False
            self._release()
            return True

    def _release(self):
        # called with the lock held
        self.state = ENDED
        if self in _state["handed_over"]:
            _state["handed_over"].remove(self)
        self._stop_keeping_alive()
        io.detach_session(self.conn)

    def _forget(self):
        # called with the lock held
        self.state = ENDED
        self._stop_keeping_alive(wait=False)


# -- logging in --------------------------------------------------------------


def connect(username, password, host, port, keep_alive_seconds=None):
    """Log in to OMERO with a user name and password, and return an OmeroLogin.

    This log-in is not the app's (see `log_in`); end it with its `close`.
    Raises OmeroLoginError with one plain sentence when the log-in fails: a missing
    value, a wrong user name or password, a server that cannot be reached, or a
    server that refuses the log-in for another reason.
    """
    username = str(username or "").strip()
    host = str(host or "").strip()
    if not username:
        raise OmeroLoginError("Enter your OMERO user name.")
    if not password:
        raise OmeroLoginError("Enter your OMERO password.")
    if not host:
        raise OmeroLoginError("Enter the OMERO server.")
    port_text = str(port).strip()
    if not port_text.isdigit():
        raise OmeroLoginError("The OMERO port must be a whole number, such as 4064.")
    port = int(port_text)

    from omero.gateway import BlitzGateway

    with io.plain_logging():
        conn = BlitzGateway(username, password, host=host, port=port, secure=True)
        try:
            try:
                connected = conn.connect()
                error = None if connected else conn.getLastError()
            except Exception as raised:
                connected, error = False, raised
        finally:
            _forget_password(conn)
        if not connected:
            io.detach_session(conn)
            problem = _login_problem(error, host, port, password)
            del error
            raise OmeroLoginError(problem)
    return OmeroLogin(conn, host, port, username, keep_alive_seconds)


def _forget_password(conn):
    """Remove the password from the places omero-py keeps it, so that it is held nowhere."""
    settings = getattr(conn, "_ic_props", None)
    if isinstance(settings, dict) and _PASSWORD_SETTING in settings:
        settings[_PASSWORD_SETTING] = None
    try:
        conn.c.ic.getProperties().setProperty(_PASSWORD_SETTING, "")
    except Exception:
        pass


def _login_problem(error, host, port, password):
    """One plain sentence for a log-in that failed with omero-py's `error` (None: no reason given)."""
    import Glacier2
    import Ice

    if isinstance(error, Glacier2.PermissionDeniedException):
        return "The OMERO user name or password is wrong."
    if error is None or isinstance(error, Ice.LocalException):
        return (f"Cannot reach the OMERO server {host} on port {port}. Check the server and the port, "
                "and that this computer is on the network the server needs (for example the VPN).")
    reason = io._omero_reason(error)
    if password:
        reason = reason.replace(str(password), "[hidden]")
    return f"The OMERO server {host} refused the log-in ({reason})."


# -- the app's one log-in ----------------------------------------------------

# Streamlit serves each browser tab from its own thread.
_lock = threading.RLock()
_state = {"login": None, "handed_over": []}


def current_login():
    """The app's log-in, or None when the user is logged out (or has handed the log-in to a batch run)."""
    with _lock:
        return _state["login"]


def log_in(username, password, host, port):
    """Log the app in to OMERO and return the log-in (see `connect`).

    A log-in already there is ended first. Raises OmeroLoginError with one plain sentence.
    """
    with _lock:
        log_out()
        login = connect(username, password, host, port)
        _state["login"] = login
        return login


def log_out():
    """End the app's log-in. Returns True when there was one to end."""
    with _lock:
        login = _state["login"]
        if login is None:
            return False
        login.close()
        return True


def forget():
    """Drop the app's log-in without contacting the server, after its session has
    ended (for example when `io.OmeroSessionEnded` was raised), so that the user is
    asked to log in again."""
    with _lock:
        login, _state["login"] = _state["login"], None
        if login is not None:
            login._forget()


def release_handed_over():
    """Let go of every log-in handed to a batch run, without ending the sessions.
    Returns the number let go of."""
    with _lock:
        handed = list(_state["handed_over"])
        for login in handed:
            login.release()
        return len(handed)


def _end_at_exit():
    """When the app stops: its log-in is ended; a log-in handed to a batch run is only let go of."""
    with _lock:
        log_out()
        release_handed_over()


atexit.register(_end_at_exit)
