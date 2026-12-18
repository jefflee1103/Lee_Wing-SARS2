"""A stand-in OMERO server for the tests of the app: omero-py's BlitzGateway is replaced by a
gateway that logs in with one user name and password, joins its one session by key, and serves
images held in memory. No test connects to a real server."""

import numpy as np
import pytest
import tifffile

from bigfish_pypeline import omero_session
from conftest import CROP_NAME, TEST_DATA

Glacier2 = pytest.importorskip("Glacier2")
omero_gateway = pytest.importorskip("omero.gateway")

from test_io_omero import FakeDataset, FakeImage  # noqa: E402
from test_omero_session import FakeGateway  # noqa: E402

KEY = "7c6b5a49-3827-1605-f4e3-d2c1b0a99887"
PASSWORD = "lab-Pa55word-x9"
HOST = "omero.example.org"
PORT = 4064
USER = "ana"
CROP_ID = 5806
CROP_IMAGE_NAME = f"{CROP_NAME}.tif"


class Server:
    """What the stand-in server holds: images by ID, datasets by ID, and the errors the next
    reads raise (`failures`) and the next look-ups of an image raise (`info_failures`)."""

    def __init__(self):
        self.images = {}
        self.datasets = {}
        self.failures = []
        self.info_failures = []
        self.gateways = []

    def add(self, image_id, name, data):
        image = FakeImage(image_id, name, data)
        self.images[image_id] = image
        return image

    @property
    def logins(self):
        return [gateway for gateway in self.gateways if not gateway.joined]

    @property
    def joins(self):
        return [gateway for gateway in self.gateways if gateway.joined]


class ServerGateway(FakeGateway):
    """BlitzGateway for the stand-in server held in `ServerGateway.server`."""

    server = None

    def __init__(self, *arguments, **keywords):
        super().__init__(*arguments, **keywords)
        self.joined = False
        self.c.key = KEY
        ServerGateway.server.gateways.append(self)

    def connect(self, sUuid=None):
        if sUuid is not None:
            self.joined = True
            return sUuid == KEY
        if self._ic_props.get("omero.pass") != PASSWORD or self._ic_props.get("omero.user") != USER:
            self.last_error = Glacier2.PermissionDeniedException(reason="Password check failed")
            return False
        return super().connect()

    @property
    def failures(self):
        return ServerGateway.server.failures

    def getObject(self, kind, object_id):
        object_id = int(object_id)
        if kind == "Image":
            if ServerGateway.server.info_failures:
                raise ServerGateway.server.info_failures.pop(0)
            image = ServerGateway.server.images.get(object_id)
            if image is not None:
                image.conn = self
            return image
        if kind == "Dataset":
            return ServerGateway.server.datasets.get(object_id)
        raise AssertionError(kind)


def crop_data():
    """The pixels of the tissue crop of the test kit, as the server holds them (TZCYX)."""
    return tifffile.imread(TEST_DATA / f"{CROP_NAME}.tif")[np.newaxis]


@pytest.fixture
def server(monkeypatch):
    """The stand-in server, serving the tissue crop as image 5806; the app is logged out
    before and after."""
    omero_session.forget()
    omero_session.release_handed_over()
    found = Server()
    found.add(CROP_ID, CROP_IMAGE_NAME, crop_data())
    ServerGateway.server = found
    FakeGateway.made = []
    FakeGateway.outcome = True
    FakeGateway.alive = True
    monkeypatch.setattr(omero_gateway, "BlitzGateway", ServerGateway)
    yield found
    omero_session.forget()
    omero_session.release_handed_over()
    ServerGateway.server = None


def log_in():
    """Log the app in to the stand-in server, as the log-in form does."""
    return omero_session.log_in(USER, PASSWORD, HOST, PORT)


def no_password_asked(monkeypatch):
    """Make the test fail if a password is asked for, or a log-in is made other than the app's."""
    import getpass

    from bigfish_pypeline import omero_tools

    def asked(*arguments, **keywords):
        raise AssertionError("a password was asked for")

    monkeypatch.setattr(getpass, "getpass", asked)
    monkeypatch.setattr(omero_tools, "connect_to_omero", asked)


def files_holding(text, *folders):
    """The files under `folders` whose bytes hold `text`."""
    from pathlib import Path

    found = []
    for folder in folders:
        for path in Path(folder).rglob("*"):
            if path.is_file() and text.encode() in path.read_bytes():
                found.append(path)
    return found


__all__ = [
    "CROP_ID", "CROP_IMAGE_NAME", "FakeDataset", "HOST", "KEY", "PASSWORD", "PORT", "USER", "Server",
    "ServerGateway", "crop_data", "files_holding", "log_in", "no_password_asked", "server",
]
