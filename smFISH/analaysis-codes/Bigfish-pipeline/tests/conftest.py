"""Shared paths for the tests: the test kit, its v1 reference results and the full-size image."""

import os
import sys
from pathlib import Path

import numpy as np
import pytest

TEST_DATA = Path(__file__).parent / "data"
CROP_NAME = "sypN_DAPI_Phal_jim-exon_crop"
FULL_IMAGE_NAME = "20240308_sypN_DAPI_Phal_jim-exon_jim-intron_100x_00001"
FISH_CHANNEL = 2
CELLPOSE_MODEL_NAME = "cpsam_v2"


def cellpose_model_path():
    """Where Cellpose keeps the model file on this computer."""
    folder = os.environ.get("CELLPOSE_LOCAL_MODELS_PATH")
    folder = Path(folder).expanduser() if folder else Path.home() / ".cellpose" / "models"
    return folder / CELLPOSE_MODEL_NAME


def assert_clusters_as_v1(found, expected):
    """
    Clusters as in v1's whole-pixel results: the same clusters, numbers and
    numbers of spots, and each exact centre less than 1 px from v1's on each
    axis. v1 cut the centres to whole pixels, so each centre is at v1's or up
    to 1 px above it.
    """
    found = np.asarray(found, dtype=np.float64)
    expected = np.asarray(expected)
    ndim = expected.shape[1] - 2
    assert found.shape == expected.shape
    np.testing.assert_array_equal(found[:, ndim:], expected[:, ndim:])
    difference = found[:, :ndim] - expected[:, :ndim]
    assert np.all(difference >= 0), difference.min(axis=0)
    assert np.all(difference < 1), difference.max(axis=0)


def pytest_collection_modifyitems(config, items):
    """Skip the tests marked `cellpose` when the model file is missing; it is never downloaded."""
    model_path = cellpose_model_path()
    if model_path.is_file():
        return
    skip = pytest.mark.skip(reason=f"Cellpose model not found: {model_path}")
    for item in items:
        if item.get_closest_marker("cellpose"):
            item.add_marker(skip)


@pytest.fixture(scope="session")
def test_kit_folder():
    """Folder holding the crop, its label image and its config."""
    return TEST_DATA


@pytest.fixture(scope="session")
def crop_path():
    return TEST_DATA / f"{CROP_NAME}.tif"


@pytest.fixture(scope="session")
def crop_labels_path():
    return TEST_DATA / f"{CROP_NAME}_seglabels.tif"


@pytest.fixture(scope="session")
def crop_config_path():
    return TEST_DATA / f"{CROP_NAME}_config.yaml"


@pytest.fixture(scope="session")
def crop_reference_folder():
    """v1 reference results for the crop, one folder per run (see its README)."""
    return TEST_DATA / "reference_v1"


@pytest.fixture(scope="session")
def full_data_folder():
    """Local folder with the full-size image; tests using it are skipped when it is absent."""
    folder = os.environ.get("BIGFISH_TEST_DATA")
    if not folder:
        pytest.skip("BIGFISH_TEST_DATA is not set")
    folder = Path(folder).expanduser()
    if not (folder / f"{FULL_IMAGE_NAME}.tiff").is_file():
        pytest.skip(f"full-size image not found in {folder}")
    return folder


@pytest.fixture(scope="session")
def full_image_path(full_data_folder):
    return full_data_folder / f"{FULL_IMAGE_NAME}.tiff"


@pytest.fixture(scope="session")
def full_reference_folder(full_data_folder):
    """v1 reference results for the full-size image, one folder per run."""
    return full_data_folder / "reference_v1" / "full"


@pytest.fixture(autouse=True)
def program_folder_for_tests(monkeypatch, tmp_path_factory):
    """Each test gets its own empty program folder (`BIGFISH_PYPELINE_HOME`), outside `tmp_path`,
    so that no test reads or writes the recent folders and runs kept in the user's home folder.
    A test that names another folder with `monkeypatch.setenv` uses that one."""
    monkeypatch.setenv("BIGFISH_PYPELINE_HOME", str(tmp_path_factory.mktemp("program_home")))


@pytest.fixture
def keep_main_module():
    """Streamlit's AppTest leaves the app's script in place of `__main__`, which the worker
    processes of later tests would then try to run again. Test files that use AppTest ask for
    this fixture for each test (`pytestmark = pytest.mark.usefixtures("keep_main_module")`)."""
    main = sys.modules["__main__"]
    yield
    sys.modules["__main__"] = main
