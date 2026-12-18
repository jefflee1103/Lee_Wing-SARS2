"""Tests for what the pages need of OMERO that is not screen (`app_tools`): an OMERO image as the
Optimise page reads it, the settings sent to the Batch page, and the settings and checks of an
OMERO batch. The server is a stand-in (`omero_server`)."""

import numpy as np
import pytest

from bigfish_pypeline import app_tools, batch, io, omero_session
from bigfish_pypeline.config import ConfigError, apply_overrides, batch_settings, load_config, update_config
from conftest import CROP_NAME, FISH_CHANNEL, TEST_DATA
from omero_server import (  # noqa: F401  (fixture)
    CROP_ID, CROP_IMAGE_NAME, HOST, KEY, PORT, USER, FakeDataset, crop_data, log_in, no_password_asked, server,
)

Ice = pytest.importorskip("Ice")

KIT = TEST_DATA / f"{CROP_NAME}_config.yaml"
SERVER = {"host": HOST, "port": PORT, "username": USER}


def kit_values(**changes):
    values = {**app_tools.batch_values(load_config(KIT)), **app_tools.batch_input_values(load_config(KIT))}
    values.update(changes)
    return values


def omero_kit(**omero):
    """The test kit's settings with OMERO input."""
    return update_config(load_config(KIT).with_full_paths(), {"run": {"input": {
        "source": "omero", "folder": "", "omero": {"host": "other.example.org", "port": 4063, "username": "ben",
                                                   **omero},
    }}})


# ---------------------------------------------------------------------------
# An OMERO image on the Optimise page
# ---------------------------------------------------------------------------


def test_an_omero_image_is_read_through_the_log_in(server):
    login = log_in()
    image = app_tools.OmeroImage(login, str(CROP_ID))
    assert image.label == f"OMERO image {CROP_ID}"
    assert image.identity == {"omero": {"host": HOST, "port": PORT, "image_id": CROP_ID}}
    assert app_tools.is_omero_identity(image.identity)
    assert not app_tools.is_omero_identity(app_tools.file_identity(TEST_DATA / f"{CROP_NAME}.tif"))
    info = image.info()
    assert (info.image_id, info.name, info.size_z, info.size_c) == (CROP_ID, CROP_IMAGE_NAME, 11, 3)
    assert (info.voxel_size_x, info.voxel_size_y, info.voxel_size_z) == (65.0, 65.0, 200.0)
    assert image.name == f"{CROP_ID}_{CROP_NAME}" == io.omero_output_name(CROP_ID, CROP_IMAGE_NAME)
    assert image.path.name == image.name == image.label
    image.check("ZCYX")
    image.check("CZYX")
    with pytest.raises(io.ImageReadError, match="does not fit the layout CYX"):
        image.check("CYX")
    channel = image.read_channel("ZCYX", FISH_CHANNEL)
    np.testing.assert_array_equal(channel, crop_data()[0, :, FISH_CHANNEL])
    assert image.calibration_images("anything") == [CROP_ID]
    assert image.saved_as() == CROP_ID
    assert image.omero_conn() is login.conn
    assert image.batch_input("exon") == {"image_ids": [CROP_ID]}
    assert server.joins == []


def test_the_information_read_once_is_used_again(server):
    login = log_in()
    info = app_tools.OmeroImage(login, CROP_ID).info()
    server.images.clear()
    again = app_tools.OmeroImage(login, CROP_ID, info=info)
    assert again.info() is info
    assert again.name == f"{CROP_ID}_{CROP_NAME}"


def test_the_settings_of_the_input_are_those_of_the_log_in(server):
    login = log_in()
    image = app_tools.OmeroImage(login, CROP_ID)
    assert image.input_settings() == {"source": "omero", "omero": SERVER}
    assert KEY not in str(image.input_settings())


def test_a_dropped_connection_is_repaired_and_the_log_in_goes_on_with_the_new_one(server):
    login = log_in()
    first = login.conn
    server.failures.append(Ice.ConnectionLostException())
    channel = app_tools.OmeroImage(login, CROP_ID).read_channel("ZCYX", FISH_CHANNEL)
    np.testing.assert_array_equal(channel, crop_data()[0, :, FISH_CHANNEL])
    [joined] = server.joins
    assert login.conn is joined
    assert first.closed == [False]
    assert joined.closed == []
    assert omero_session.current_login() is login


def test_a_session_that_has_ended_is_passed_on(server, monkeypatch):
    login = log_in()

    def ended(host, port, key):
        raise io.OmeroSessionEnded("The OMERO session has ended. Log in again and start a new run.")

    monkeypatch.setattr(io, "join_session", ended)
    server.failures.append(Ice.ConnectionLostException())
    with pytest.raises(io.OmeroSessionEnded):
        app_tools.OmeroImage(login, CROP_ID).read_channel("ZCYX", FISH_CHANNEL)


def test_an_image_id_that_is_not_on_the_server(server):
    login = log_in()
    with pytest.raises(io.ImageReadError, match="OMERO image 999: not found"):
        app_tools.OmeroImage(login, 999).info()


# ---------------------------------------------------------------------------
# From the Optimise page to the Batch page
# ---------------------------------------------------------------------------


def test_the_handover_of_an_omero_image():
    config = omero_kit()
    sent = app_tools.omero_batch_handover(config, CROP_ID, CROP_IMAGE_NAME)
    assert sent == {"config": config, "source": "omero", "image_ids": [CROP_ID], "image": f"{CROP_ID}_{CROP_NAME}"}
    assert app_tools.handover_note(sent).startswith(f"Tuned on the image {CROP_ID}_{CROP_NAME}. ")
    values = {**app_tools.batch_values(config, sent), **app_tools.batch_input_values(config, sent)}
    assert (values["input_source"], values["omero_by"], values["dataset_id"], values["image_ids"]) == (
        "omero", "images", None, str(CROP_ID))


def test_the_input_values_start_from_the_settings():
    assert app_tools.batch_input_values(load_config(KIT)) == {
        "input_source": "local", "omero_by": "images", "dataset_id": None, "image_ids": ""}
    assert app_tools.batch_input_values(omero_kit(dataset_id=12)) == {
        "input_source": "omero", "omero_by": "dataset", "dataset_id": 12, "image_ids": ""}
    assert app_tools.batch_input_values(omero_kit(image_ids=[5806, 5795]))["image_ids"] == "5806, 5795"
    local = app_tools.batch_handover(omero_kit(image_ids=[1]), TEST_DATA, "", ".tif", TEST_DATA / "a.tif")
    assert app_tools.batch_input_values(omero_kit(image_ids=[1]), local)["input_source"] == "local"


@pytest.mark.parametrize("text, expected", [
    ("5806, 5795", ["5806", "5795"]),
    ("5806 5795", ["5806", "5795"]),
    (" 5806,5795 ,, 12\n", ["5806", "5795", "12"]),
    ("", []),
    (None, []),
    ("abc", ["abc"]),
])
def test_image_ids_typed_with_commas_or_spaces(text, expected):
    assert app_tools.image_id_list(text) == expected


# ---------------------------------------------------------------------------
# The settings of an OMERO batch
# ---------------------------------------------------------------------------


def test_settings_sent_from_the_optimise_page_are_those_it_saves(tmp_path):
    config = update_config(omero_kit(), {"run": {"workers": "auto", "output_folder": str(tmp_path)}})
    sent = app_tools.omero_batch_handover(config, CROP_ID, CROP_IMAGE_NAME)
    values = {**app_tools.batch_values(config, sent), **app_tools.batch_input_values(config, sent)}
    made = app_tools.batch_page_config(config, values, from_optimise=True, omero_server=SERVER)
    expected = update_config(
        batch_settings(config, image_ids=[CROP_ID], output_folder=str(tmp_path)),
        {"run": {"input": {"omero": SERVER}, "name": config.run.name, "keep_awake": config.run.keep_awake}},
    )
    assert made == expected
    assert made.run.input.source == "omero" and made.run.input.omero.image_ids == [CROP_ID]
    assert (made.run.input.omero.host, made.run.input.omero.port, made.run.input.omero.username) == (HOST, PORT, USER)


def test_a_dataset_id_and_a_list_of_image_ids_from_a_settings_file(tmp_path):
    base = load_config(KIT)
    by_dataset = app_tools.batch_page_config(
        base, kit_values(input_source="omero", omero_by="dataset", dataset_id=12, image_ids="5806",
                         output_folder=str(tmp_path)), omero_server=SERVER)
    expected = apply_overrides(update_config(base, {"run": {"input": {"source": "omero"}}}), dataset_id=12,
                               output_folder=str(tmp_path), workers=1)
    expected = update_config(expected, {"run": {"input": {"omero": SERVER}, "name": base.run.name,
                                                "keep_awake": base.run.keep_awake}})
    assert by_dataset == expected
    assert by_dataset.run.input.omero.dataset_id == 12 and by_dataset.run.input.omero.image_ids == []

    by_ids = app_tools.batch_page_config(
        omero_kit(dataset_id=3), kit_values(input_source="omero", omero_by="images", dataset_id=12,
                                            image_ids="5806 5795", output_folder=str(tmp_path)), omero_server=SERVER)
    assert by_ids.run.input.omero.image_ids == [5806, 5795] and by_ids.run.input.omero.dataset_id is None
    assert by_ids.run.input.omero.host == HOST


def test_local_input_for_settings_that_name_omero(tmp_path):
    made = app_tools.batch_page_config(omero_kit(image_ids=[1]), kit_values(output_folder=str(tmp_path)))
    assert made.run.input.source == "local" and made.full_input_folder() == TEST_DATA


def test_an_image_id_that_is_not_a_number_gives_the_plain_message(tmp_path):
    values = kit_values(input_source="omero", omero_by="images", image_ids="5806, abc", output_folder=str(tmp_path))
    with pytest.raises(ConfigError) as from_file:
        app_tools.batch_page_config(load_config(KIT), values, omero_server=SERVER)
    with pytest.raises(ConfigError) as expected:
        apply_overrides(load_config(KIT), image_ids=["5806", "abc"])
    assert app_tools.problem_lines(from_file.value) == app_tools.problem_lines(expected.value) == [
        "Problem: `run.input.omero.image_ids[1]` must be a whole number of 1 or more (found `abc`)."]
    with pytest.raises(ConfigError) as from_optimise:
        app_tools.batch_page_config(omero_kit(), values, from_optimise=True, omero_server=SERVER)
    assert app_tools.problem_lines(from_optimise.value) == app_tools.problem_lines(expected.value)


def test_no_omero_images_given_from_the_optimise_page():
    values = kit_values(input_source="omero", omero_by="dataset", dataset_id=None)
    with pytest.raises(ConfigError) as error:
        app_tools.batch_page_config(load_config(KIT), values, from_optimise=True, omero_server=SERVER)
    assert app_tools.problem_lines(error.value) == [
        "Problem: Give the OMERO images for the batch: a dataset ID or a list of image IDs."]


def test_repeat_of_an_omero_run_keeps_its_images(tmp_path):
    earlier = omero_kit(image_ids=[CROP_ID]).with_resolved([f"{CROP_ID}_{CROP_NAME}"], {2: 18.0})
    values = {**app_tools.batch_values(earlier), **app_tools.batch_input_values(earlier)}
    values.update(output_folder=str(tmp_path), image_ids="1, 2", input_source="local")
    repeated = app_tools.batch_page_config(earlier, values, repeat=True, omero_server=SERVER)
    assert repeated.resolved == earlier.resolved
    assert repeated.run.input.source == "omero" and repeated.run.input.omero.image_ids == [CROP_ID]
    assert repeated.run.input.omero.host == HOST and repeated.run.input.omero.username == USER


def test_a_note_when_the_settings_name_another_server(server):
    login = log_in()
    assert app_tools.other_server_note(omero_kit(), login) == (
        f"The settings name the OMERO server other.example.org, port 4063; this run uses {HOST}, "
        f"port {PORT}, where you are logged in.")
    same = update_config(omero_kit(), {"run": {"input": {"omero": {"host": HOST, "port": PORT}}}})
    assert app_tools.other_server_note(same, login) is None
    assert app_tools.other_server_note(load_config(KIT), login) is None


# ---------------------------------------------------------------------------
# The checks of an OMERO batch
# ---------------------------------------------------------------------------


def without_cells():
    """The test kit's settings without per-cell results, whose label files name local images."""
    return update_config(load_config(KIT), {"segmentation": {"enabled": False}})


def test_the_checks_of_an_omero_batch_use_the_log_in(server, tmp_path, monkeypatch):
    no_password_asked(monkeypatch)
    server.add(5795, "second image.tif", crop_data())
    server.datasets[12] = FakeDataset([server.images[5795], server.images[CROP_ID]])
    login = log_in()
    config = app_tools.batch_page_config(
        without_cells(), kit_values(input_source="omero", omero_by="images", image_ids="5806, 5795",
                                     output_folder=str(tmp_path)), omero_server=SERVER)
    found = app_tools.check_batch(config, "my settings", omero_conn=login.conn)
    assert found.ok, found.problem
    assert [image["Image"] for image in found.images] == [f"{CROP_ID}_{CROP_NAME}", "5795_second image"]
    assert login.logged_in and login.conn.closed == []
    assert omero_session.current_login() is login
    assert KEY not in "\n".join(found.lines)

    by_dataset = app_tools.batch_page_config(
        without_cells(), kit_values(input_source="omero", omero_by="dataset", dataset_id=12,
                                     output_folder=str(tmp_path)), omero_server=SERVER)
    found = app_tools.check_batch(by_dataset, "my settings", omero_conn=login.conn)
    assert [image["Image"] for image in found.images] == ["5795_second image", f"{CROP_ID}_{CROP_NAME}"]
    assert login.conn.closed == []


def test_the_checks_name_an_image_missing_from_the_server(server, tmp_path):
    login = log_in()
    config = app_tools.batch_page_config(
        without_cells(), kit_values(input_source="omero", omero_by="images", image_ids="5806, 4",
                                     output_folder=str(tmp_path)), omero_server=SERVER)
    found = app_tools.check_batch(config, "s", omero_conn=login.conn)
    assert not found.ok
    assert "4" in found.problem[0] and "not found on OMERO" in found.problem[0]


def test_checks_of_omero_images_without_a_login_ask_for_no_password(server, tmp_path, monkeypatch):
    no_password_asked(monkeypatch)
    monkeypatch.setattr(batch, "_log_in_to_omero", lambda config: pytest.fail("a log-in was made"))
    config = app_tools.batch_page_config(
        without_cells(), kit_values(input_source="omero", omero_by="images", image_ids=str(CROP_ID),
                                     output_folder=str(tmp_path)), omero_server=SERVER)
    found = app_tools.check_batch(config, "my settings")
    assert found.problem == ["Log in to OMERO to check the images."]


def test_omero_images_need_a_folder_for_the_results(tmp_path):
    """The pages ask for the results folder in their own words, not with the name of a setting."""
    values = kit_values(input_source="omero", omero_by="images", image_ids=str(CROP_ID), output_folder="")
    with pytest.raises(ConfigError) as problem:
        app_tools.batch_page_config(without_cells(), values, omero_server=SERVER)
    assert app_tools.problem_lines(problem.value) == [f"Problem: {app_tools.OMERO_RESULTS_FOLDER_NEEDED}"]
    assert "run.output_folder" not in app_tools.OMERO_RESULTS_FOLDER_NEEDED

    with_folder = app_tools.batch_page_config(
        without_cells(), {**values, "output_folder": str(tmp_path)}, omero_server=SERVER)
    assert app_tools.results_folder_problem(with_folder) is None
    without = update_config(with_folder, {"run": {"output_folder": ""}})
    assert app_tools.results_folder_problem(without) == app_tools.OMERO_RESULTS_FOLDER_NEEDED
    assert app_tools.results_folder_problem(load_config(KIT)) is None
