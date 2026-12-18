"""Tests for OMERO in the app, with Streamlit's AppTest: the log-in shared by the Optimise and
Batch pages, an OMERO image on the Optimise page, its results saved, "Send to Batch", a batch of
OMERO images started from the Batch page with the session handed over, and an OMERO run on the
Results page. The server is a stand-in (`omero_server`); no test connects to a real server."""

import hashlib
import sys
import textwrap
import time
from pathlib import Path

import pytest
import streamlit as st
import yaml
from streamlit.testing.v1 import AppTest

from bigfish_pypeline import app_tools, batch, config as config_module, io, omero_session, runs
from bigfish_pypeline.config import apply_overrides, load_config, save_config, update_config
from conftest import CROP_NAME, FISH_CHANNEL, TEST_DATA
from omero_server import (  # noqa: F401  (fixture)
    CROP_ID, CROP_IMAGE_NAME, HOST, KEY, PASSWORD, PORT, USER, FakeDataset, crop_data, files_holding, log_in,
    no_password_asked, server,
)
from test_omero_session import contains

Ice = pytest.importorskip("Ice")

pytestmark = pytest.mark.usefixtures("keep_main_module")

APP = Path(__file__).resolve().parents[1] / "app"
OPTIMISE = APP / "app_pages" / "optimise.py"
BATCH = APP / "app_pages" / "batch.py"
RESULTS = APP / "app_pages" / "results.py"
CROP = TEST_DATA / f"{CROP_NAME}.tif"
NAME = "jim-exon"
CROP_OUTPUT_NAME = f"{CROP_ID}_{CROP_NAME}"
ENDED = "The OMERO log-in has ended. Log in to OMERO again."


@pytest.fixture(autouse=True)
def home(tmp_path, monkeypatch):
    """The program's folder of each test; the folder dialog is never opened."""
    folder = tmp_path / "home"
    monkeypatch.setenv(runs.HOME_VARIABLE, str(folder))

    def never(*args, **kwargs):
        raise AssertionError("the folder dialog was opened")

    monkeypatch.setattr(app_tools, "choose_folder", never)
    monkeypatch.setattr(app_tools, "folder_dialog_available", lambda: False)
    return folder


@pytest.fixture
def went_to(monkeypatch):
    pages = []
    monkeypatch.setattr(st, "switch_page", pages.append)
    return pages


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def texts(page, kind):
    return [element.value for element in getattr(page, kind)]


def all_text(page):
    metrics = [f"{m.label}: {m.value}" for m in page.metric]
    return "\n".join(texts(page, "markdown") + texts(page, "caption") + texts(page, "info")
                     + texts(page, "error") + texts(page, "warning") + texts(page, "success")
                     + texts(page, "code") + metrics)


def assert_no_problem(page):
    assert not page.exception, page.exception
    assert not texts(page, "error"), texts(page, "error")


def keys_of(page, kind):
    return [element.key for element in getattr(page, kind)]


def metrics(page):
    return {metric.label: metric.value for metric in page.metric}


def password_nowhere(page):
    """The password is under no key of the session state, nor in anything held there."""
    for key in page.session_state:
        assert not contains(page.session_state[key], PASSWORD), key
        assert PASSWORD not in str(key)


def key_nowhere(page):
    for key in page.session_state:
        value = page.session_state[key]
        if isinstance(value, (str, dict, list, tuple)):
            assert not contains(value, KEY), key


def log_in_on(page, password=PASSWORD):
    """Fill in and send the log-in form, as the user does."""
    page.text_input(key="omero_host").set_value(HOST)
    page.number_input(key="omero_port").set_value(PORT)
    page.text_input(key="omero_username").set_value(USER)
    page.text_input(key="omero_password").set_value(password)
    page.button(key="omero_log_in").click().run()
    assert not page.exception, page.exception
    return page


def log_out_on(page):
    page.button(key="omero_log_out").click().run()
    assert not page.exception, page.exception
    return page


def form_shown(page):
    return "omero_password" in keys_of(page, "text_input")


def optimise_page():
    return AppTest.from_file(str(OPTIMISE), default_timeout=180).run()


def go_tab(page, tab, check=True):
    if page.segmented_control(key="opt_tab").value != tab:
        page.segmented_control(key="opt_tab").set_value(tab).run()
    if check:
        assert_no_problem(page)


def choose_omero(page):
    go_tab(page, "image")
    page.segmented_control(key="opt_source_kind").set_value("omero").run()
    assert not page.exception, page.exception
    return page


def choose_omero_image(page, image_id=CROP_ID):
    go_tab(page, "image")
    page.number_input(key="opt_omero_image_id").set_value(image_id).run()
    assert_no_problem(page)


def open_and_choose_channel(page, name=NAME):
    go_tab(page, "image")
    page.button(key="opt_open_image").click().run()
    assert_no_problem(page)
    page.selectbox(key="opt_channel").set_value(FISH_CHANNEL).run()
    page.text_input(key="opt_channel_name").set_value(name).run()
    page.session_state["opt_cell_results"] = False
    page.run()
    assert_no_problem(page)


def run_spots(page):
    go_tab(page, "spots")
    page.button(key="opt_run_spots").click().run()
    assert_no_problem(page)
    return metrics(page)


def omero_to_threshold(page, image_id=CROP_ID):
    choose_omero(page)
    log_in_on(page)
    choose_omero_image(page, image_id)
    open_and_choose_channel(page)
    return run_spots(page)


def local_to_threshold(page):
    go_tab(page, "image")
    page.text_input(key="opt_folder").set_value(str(TEST_DATA)).run()
    page.text_input(key="opt_filter").set_value(CROP_NAME).run()
    assert_no_problem(page)
    open_and_choose_channel(page)
    return run_spots(page)


# ---------------------------------------------------------------------------
# The log-in
# ---------------------------------------------------------------------------


def test_log_in_and_log_out(server):
    page = choose_omero(optimise_page())
    assert form_shown(page)
    assert page.text_input(key="omero_host").value == config_module.OMERO_HOST
    assert page.number_input(key="omero_port").value == config_module.OMERO_PORT
    assert "opt_omero_image_id" not in keys_of(page, "number_input")

    log_in_on(page)
    assert_no_problem(page)
    login = omero_session.current_login()
    assert login is not None and (login.host, login.port, login.username) == (HOST, PORT, USER)
    assert not form_shown(page)
    assert any(f"Logged in to OMERO as **{USER}**" in text and HOST in text for text in texts(page, "markdown"))
    assert "opt_omero_image_id" in keys_of(page, "number_input")
    password_nowhere(page)
    key_nowhere(page)

    log_out_on(page)
    assert omero_session.current_login() is None
    assert login.conn.closed == [True]
    assert form_shown(page)
    assert page.text_input(key="omero_username").value == USER
    assert page.text_input(key="omero_password").value == ""
    password_nowhere(page)


def test_a_wrong_password_gives_its_sentence(server):
    page = choose_omero(optimise_page())
    log_in_on(page, password="not-the-" + PASSWORD)
    assert texts(page, "error") == ["The OMERO user name or password is wrong."]
    assert omero_session.current_login() is None
    assert form_shown(page)
    assert page.text_input(key="omero_password").value == ""
    for key in page.session_state:
        assert not contains(page.session_state[key], "not-the-" + PASSWORD), key
    log_in_on(page)
    assert_no_problem(page)
    password_nowhere(page)


def test_the_log_in_is_shared_by_the_pages(server, tmp_path):
    page = batch_with_file(omero_settings_file(tmp_path, image_ids=[CROP_ID]))
    log_in_on(page)
    assert not form_shown(page)
    page = choose_omero(optimise_page())
    assert not form_shown(page)
    assert "opt_omero_image_id" in keys_of(page, "number_input")
    log_out_on(page)
    page = batch_with_file(omero_settings_file(tmp_path, image_ids=[CROP_ID]))
    assert form_shown(page)


@pytest.mark.parametrize("where", ["information", "reading"])
def test_a_session_that_has_ended_brings_the_form_back(server, monkeypatch, where):
    page = choose_omero(optimise_page())
    log_in_on(page)
    if where == "reading":
        choose_omero_image(page)

    def ended(host, port, key):
        raise io.OmeroSessionEnded("The OMERO session has ended. Log in again and start a new run.")

    monkeypatch.setattr(io, "join_session", ended)
    if where == "information":
        server.info_failures.append(Ice.ConnectionLostException())
        page.number_input(key="opt_omero_image_id").set_value(CROP_ID).run()
    else:
        server.failures.append(Ice.ConnectionLostException())
        page.button(key="opt_open_image").click().run()
    assert not page.exception, page.exception
    assert omero_session.current_login() is None
    assert form_shown(page)
    assert ENDED in texts(page, "warning")
    assert not texts(page, "error"), texts(page, "error")
    log_in_on(page)
    assert ENDED not in texts(page, "warning")


# ---------------------------------------------------------------------------
# An OMERO image on the Optimise page
# ---------------------------------------------------------------------------


def test_an_image_id_that_is_not_on_the_server(server):
    page = choose_omero(optimise_page())
    log_in_on(page)
    page.number_input(key="opt_omero_image_id").set_value(999).run()
    assert not page.exception, page.exception
    assert texts(page, "error") == [
        "Problem: OMERO image 999: not found, or you cannot see it from your current group"]
    assert "OMERO image 999" in all_text(page)


def test_an_omero_image_gives_the_spots_of_the_same_pixels_in_a_local_file(server, tmp_path):
    local = local_to_threshold(optimise_page())

    page = choose_omero(optimise_page())
    log_in_on(page)
    choose_omero_image(page)
    assert page.selectbox(key="opt_layout").value == "ZCYX"
    assert page.number_input(key="opt_voxel_yx").value == 65
    assert page.number_input(key="opt_voxel_z").value == 200
    assert any(text.startswith("384 × 384 pixels") for text in texts(page, "caption"))
    open_and_choose_channel(page)
    assert "previews" in page.session_state["_figures"]
    found = run_spots(page)
    assert (found["Threshold"], found["Spots found"]) == (local["Threshold"], local["Spots found"])
    assert found["Threshold"] != "—"

    config = page.session_state["opt_config"]
    assert config.run.input.source == "omero"
    omero = config.run.input.omero
    assert (omero.host, omero.port, omero.username) == (HOST, PORT, USER)
    text = app_tools.settings_text(config)
    assert KEY not in text and PASSWORD not in text

    go_tab(page, "save")
    page.text_input(key="opt_settings_folder").set_value(str(tmp_path)).run()
    page.button(key="opt_save_settings").click().run()
    assert_no_problem(page)
    saved = tmp_path / "batch-settings.yaml"
    written = yaml.safe_load(saved.read_text(encoding="utf-8"))["run"]["input"]
    assert written["source"] == "omero"
    assert written["omero"] == {"host": HOST, "port": PORT, "username": USER, "dataset_id": None,
                                "image_ids": [CROP_ID]}
    assert files_holding(KEY, tmp_path) == [] and files_holding(PASSWORD, tmp_path) == []
    password_nowhere(page)
    key_nowhere(page)


def test_a_changed_image_id_and_a_log_out_leave_no_results_of_the_image_before(server):
    server.add(5795, "other.tif", crop_data()[:, :, ::-1].copy())
    page = optimise_page()
    omero_to_threshold(page)
    assert "threshold" in page.session_state["opt_step_results"]

    choose_omero_image(page, 5795)
    assert "threshold" not in page.session_state["opt_step_results"]
    assert "image" not in page.session_state["opt_step_results"]
    go_tab(page, "spots")
    assert metrics(page) == {}
    assert "Open an image and pick a FISH channel" in all_text(page)

    choose_omero_image(page, CROP_ID)
    open_and_choose_channel(page)
    run_spots(page)
    assert metrics(page)["Threshold"] != "—"
    go_tab(page, "image")
    log_out_on(page)
    assert page.session_state["opt_step_results"] == {}
    go_tab(page, "spots")
    assert metrics(page) == {}
    assert "Open an image and pick a FISH channel" in all_text(page)
    go_tab(page, "save")
    assert "Choose an image and a FISH channel" in all_text(page)


def test_a_calibrated_threshold_uses_the_open_image_alone(server):
    page = optimise_page()
    choose_omero(page)
    log_in_on(page)
    choose_omero_image(page)
    open_and_choose_channel(page)
    go_tab(page, "spots")
    page.segmented_control(key="opt_threshold_mode").set_value("calibrated").run()
    page.text_input(key="opt_calibration_filter").set_value("crop").run()
    found = run_spots(page)
    assert found["Threshold"] != "—"
    calibration = page.session_state["opt_config"].resolved
    assert calibration is not None and FISH_CHANNEL in calibration.thresholds
    assert ("OMERO image: the threshold is calibrated on the open image alone; "
            "the batch calibrates over its own images.") in all_text(page)


def test_saving_the_results_of_an_omero_image(server, tmp_path, monkeypatch):
    no_password_asked(monkeypatch)
    page = optimise_page()
    omero_to_threshold(page)
    go_tab(page, "save")
    assert ("Choose a folder: a new run folder is made in it. Images on OMERO have no folder of their own."
            in texts(page, "caption"))
    page.text_input(key="opt_output_folder").set_value(str(tmp_path / "page")).run()
    assert f"A new run folder is made in {tmp_path / 'page'}." in texts(page, "caption")
    page.button(key="opt_save_results").click().run()
    assert_no_problem(page)
    [folder] = [path for path in (tmp_path / "page").iterdir() if path.is_dir()]
    assert omero_session.current_login() is not None

    from test_save_image import assert_same_results

    config = page.session_state["opt_config"]
    direct = batch.save_image_results(
        update_config(config, {"run": {"output_folder": str(tmp_path / "direct")}}), CROP_ID,
        omero_conn=omero_session.current_login().conn)
    assert direct.status == "finished", direct.message
    assert_same_results(folder, direct.run_folder, same_output_folder=False)
    assert (folder / "per_image" / f"{CROP_OUTPUT_NAME}_images.csv").is_file()
    saved = load_config(folder / "run_config.yaml")
    assert saved.run.input.source == "omero" and saved.resolved.images == [CROP_OUTPUT_NAME]
    assert files_holding(KEY, tmp_path, Path(runs.runs_home())) == []
    assert files_holding(PASSWORD, tmp_path, Path(runs.runs_home())) == []

    results = AppTest.from_file(str(RESULTS), default_timeout=120)
    results.session_state[app_tools.RESULTS_RUN_FOLDER_KEY] = str(folder)
    results.run()
    assert_no_problem(results)
    assert list(results.dataframe[0].value["image"]) == [CROP_OUTPUT_NAME]
    results.segmented_control(key="results_tab").set_value("inspector").run()
    assert_no_problem(results)
    assert ("The interactive picture is offered for images in a local folder only; this image is on OMERO."
            in texts(results, "caption"))


# ---------------------------------------------------------------------------
# From the Optimise page to a batch
# ---------------------------------------------------------------------------

# Stands in for `bigfish-pypeline batch`: it notes a checksum of the session key it was given,
# names its run folder once the file `go_on` is there, and ends once the file `end` is there
# (without a run folder when `end` comes first).
STAND_IN_BATCH = textwrap.dedent(
    """
    import hashlib
    import os
    import sys
    import time
    from pathlib import Path

    go_on, end, run_folder, report = (Path(name) for name in sys.argv[1:5])
    key = os.environ.get("BIGFISH_PYPELINE_OMERO_SESSION", "")
    report.write_text(hashlib.sha256(key.encode()).hexdigest(), encoding="utf-8")


    def wait_for(*paths):
        stop = time.monotonic() + 120
        while not any(path.exists() for path in paths) and time.monotonic() < stop:
            time.sleep(0.05)


    wait_for(go_on, end)
    if not go_on.exists():
        sys.exit("Problem: stopped before the run folder was made.")
    run_folder.mkdir(parents=True, exist_ok=True)
    print(f"Run folder: {run_folder}", flush=True)
    wait_for(end)
    """
)


@pytest.fixture
def stand_in_batch(tmp_path, monkeypatch):
    """Runs started by the page use the stand-in batch; the files that move it on, and every
    call of `runs.start_run`."""
    script = tmp_path / "scripts" / "stand_in_batch.py"
    script.parent.mkdir()
    script.write_text(STAND_IN_BATCH, encoding="utf-8")
    files = {name: tmp_path / "signals" / name for name in ("go_on", "end", "report")}
    files["run_folder"] = tmp_path / "out" / "20261202_120000_my_run"
    files["go_on"].parent.mkdir()
    monkeypatch.setattr(runs, "BATCH_PROGRAM", (sys.executable, str(script), str(files["go_on"]), str(files["end"]),
                                                str(files["run_folder"]), str(files["report"])))
    calls = []
    start_run = runs.start_run

    def recording(config, **arguments):
        calls.append((config, dict(arguments.get("extra_env") or {})))
        return start_run(config, **arguments)

    monkeypatch.setattr(runs, "start_run", recording)
    files["calls"] = calls
    yield files
    for name in ("go_on", "end"):
        files[name].write_text("", encoding="utf-8")
    end = time.monotonic() + 30
    while runs.running_app_run() is not None and time.monotonic() < end:
        time.sleep(0.1)


def refresh_until(page, check, seconds=60):
    end = time.monotonic() + seconds
    while True:
        page.run()
        assert not page.exception, page.exception
        if check():
            return
        assert time.monotonic() < end
        time.sleep(0.1)


def sent_to_batch(server, went_to, tmp_path):
    """An OMERO image opened on the Optimise page and sent to the Batch page; returns the Batch page."""
    page = optimise_page()
    choose_omero(page)
    log_in_on(page)
    choose_omero_image(page)
    open_and_choose_channel(page)
    go_tab(page, "save")
    page.button(key="opt_send_to_batch").click().run()
    assert not page.exception, page.exception
    assert went_to == ["app_pages/batch.py"]
    handover = page.session_state[app_tools.SEND_TO_BATCH_KEY]
    assert handover["source"] == "omero" and handover["image_ids"] == [CROP_ID]
    assert app_tools.settings_text(handover["config"]).count(KEY) == 0

    batch_page = AppTest.from_file(str(BATCH), default_timeout=120)
    batch_page.session_state[app_tools.SEND_TO_BATCH_KEY] = handover
    batch_page.session_state[app_tools.NEW_SEND_KEY] = True
    batch_page.run()
    assert not batch_page.exception, batch_page.exception
    return batch_page


def test_send_to_batch_and_start_hands_the_session_over(server, went_to, tmp_path, home, stand_in_batch,
                                                         monkeypatch):
    no_password_asked(monkeypatch)
    page = sent_to_batch(server, went_to, tmp_path)
    assert page.segmented_control(key="batch_source").value == app_tools.FROM_OPTIMISE
    assert page.segmented_control(key="batch_input_source").value == "omero"
    assert page.text_input(key="batch_image_ids").value == str(CROP_ID)
    assert f"Tuned on the image {CROP_OUTPUT_NAME}." in all_text(page)
    page.text_input(key="batch_output_folder").set_value(str(tmp_path / "out")).run()
    assert_no_problem(page)
    assert list(page.dataframe[0].value["Image"]) == [CROP_OUTPUT_NAME]
    login = omero_session.current_login()

    page.button(key="batch_start").click().run()
    assert_no_problem(page)
    [(config, extra_env)] = stand_in_batch["calls"]
    assert extra_env == {omero_session.SESSION_VARIABLE: KEY}
    assert config.run.input.source == "omero" and config.run.input.omero.image_ids == [CROP_ID]
    assert omero_session.current_login() is None
    assert login.handed_over
    run_id = page.session_state["batch_run_id"]
    assert page.segmented_control(key="batch_tab").value == "live"
    assert ("The batch now holds the OMERO log-in: log in again for further OMERO work in the app."
            in all_text(page))
    assert login.handed_over and login.conn.closed == []

    stand_in_batch["go_on"].write_text("", encoding="utf-8")
    refresh_until(page, lambda: runs.watch_run(run_id).run_folder is not None)
    page.run()
    assert not login.handed_over
    assert login.conn.closed == [False]
    assert omero_session.release_handed_over() == 0

    stand_in_batch["end"].write_text("", encoding="utf-8")
    refresh_until(page, lambda: not runs.watch_run(run_id).active)
    page.run()
    assert "This batch ended the OMERO log-in it was given" in all_text(page)
    assert "The batch now holds the OMERO log-in" not in all_text(page)
    assert stand_in_batch["report"].read_text(encoding="utf-8") == hashlib.sha256(KEY.encode()).hexdigest()

    settings_file = home / runs.RUNS_FOLDER_NAME / run_id / runs.SETTINGS_NAME
    written = yaml.safe_load(settings_file.read_text(encoding="utf-8"))
    assert written["run"]["input"]["source"] == "omero"
    assert written["run"]["input"]["omero"]["image_ids"] == [CROP_ID]
    assert (written["run"]["input"]["omero"]["host"], written["run"]["input"]["omero"]["username"]) == (HOST, USER)
    assert files_holding(KEY, home, tmp_path / "out") == []
    assert files_holding(PASSWORD, home, tmp_path / "out", tmp_path / "signals") == []
    password_nowhere(page)
    key_nowhere(page)


def test_a_batch_that_ended_before_its_run_folder_lets_go_of_the_session(server, went_to, tmp_path, stand_in_batch):
    page = sent_to_batch(server, went_to, tmp_path)
    page.text_input(key="batch_output_folder").set_value(str(tmp_path / "out")).run()
    login = omero_session.current_login()
    page.button(key="batch_start").click().run()
    assert_no_problem(page)
    assert login.handed_over
    run_id = page.session_state["batch_run_id"]
    stand_in_batch["end"].write_text("", encoding="utf-8")
    runs._started[run_id].wait(timeout=60)
    assert runs.watch_run(run_id).state == runs.NOT_STARTED
    assert login.handed_over
    # the page opened again, as after a browser refresh
    again = AppTest.from_file(str(BATCH), default_timeout=120).run()
    assert not again.exception, again.exception
    assert not login.handed_over and login.conn.closed == [False]


def test_a_start_that_fails_leaves_the_user_logged_in(server, went_to, tmp_path, monkeypatch):
    page = sent_to_batch(server, went_to, tmp_path)
    page.text_input(key="batch_output_folder").set_value(str(tmp_path / "out")).run()
    login = omero_session.current_login()

    def refused(config, **arguments):
        raise OSError("No room left on the disk")

    monkeypatch.setattr(runs, "start_run", refused)
    page.button(key="batch_start").click().run()
    assert not page.exception, page.exception
    assert any("No room left on the disk" in text for text in texts(page, "error"))
    assert omero_session.current_login() is login and login.logged_in
    assert omero_session.release_handed_over() == 0


# ---------------------------------------------------------------------------
# The Batch page with OMERO settings
# ---------------------------------------------------------------------------


def omero_settings_file(tmp_path, **omero):
    config = update_config(load_config(TEST_DATA / f"{CROP_NAME}_config.yaml").with_full_paths(), {
        "segmentation": {"enabled": False},
        "run": {"output_folder": str(tmp_path / "out"), "input": {
            "source": "omero", "folder": "", "omero": {"host": "other.example.org", "port": 4063, **omero}}},
    })
    path = tmp_path / "settings" / "omero.yaml"
    path.parent.mkdir(exist_ok=True)
    save_config(config, path)
    return path


@pytest.fixture
def checks(monkeypatch):
    """Every set of settings the Batch page checks."""
    found = []
    check_batch = app_tools.check_batch

    def recording(config, label, omero_conn=None):
        found.append((config, omero_conn))
        return check_batch(config, label, omero_conn=omero_conn)

    monkeypatch.setattr(app_tools, "check_batch", recording)
    return found


def batch_with_file(path):
    page = AppTest.from_file(str(BATCH), default_timeout=120).run()
    page.segmented_control(key="batch_source").set_value(app_tools.FROM_FILE).run()
    page.text_input(key="batch_settings_file").set_value(str(path)).run()
    assert not page.exception, page.exception
    return page


def test_omero_settings_need_the_log_in_before_any_check(server, tmp_path, checks):
    path = omero_settings_file(tmp_path, image_ids=[CROP_ID])
    page = batch_with_file(path)
    assert page.segmented_control(key="batch_input_source").value == "omero"
    assert form_shown(page)
    assert checks == []
    assert "Log in to OMERO to check the images." in texts(page, "caption")
    assert any("Waiting for the OMERO log-in" in text for text in texts(page, "markdown"))
    assert not page.button(key="batch_start").value and page.button(key="batch_start").disabled
    assert "batch_check" not in page.session_state

    log_in_on(page)
    assert_no_problem(page)
    assert not form_shown(page)
    [(config, conn)] = checks
    assert conn is omero_session.current_login().conn
    assert (config.run.input.omero.host, config.run.input.omero.port, config.run.input.omero.username) == (
        HOST, PORT, USER)
    assert ("The settings name the OMERO server other.example.org, port 4063; this run uses "
            f"{HOST}, port {PORT}, where you are logged in.") in texts(page, "caption")
    assert list(page.dataframe[0].value["Image"]) == [CROP_OUTPUT_NAME]
    password_nowhere(page)


def test_a_dataset_id_and_a_list_of_image_ids_reach_the_settings(server, tmp_path, checks):
    server.add(5795, "second.tif", crop_data())
    server.datasets[12] = FakeDataset([server.images[5795], server.images[CROP_ID]])
    path = omero_settings_file(tmp_path, image_ids=[CROP_ID])
    log_in()
    page = batch_with_file(path)
    base = load_config(path)
    server_values = {"run": {"input": {"omero": {"host": HOST, "port": PORT, "username": USER}},
                             "name": base.run.name, "keep_awake": base.run.keep_awake}}

    page.segmented_control(key="batch_omero_by").set_value("dataset").run()
    page.number_input(key="batch_dataset_id").set_value(12).run()
    assert_no_problem(page)
    expected = update_config(apply_overrides(base, dataset_id=12, output_folder=str(tmp_path / "out"),
                                             workers=base.run.workers), server_values)
    assert checks[-1][0] == expected
    assert list(page.dataframe[0].value["Image"]) == ["5795_second", CROP_OUTPUT_NAME]

    page.segmented_control(key="batch_omero_by").set_value("images").run()
    page.text_input(key="batch_image_ids").set_value("5795  5806").run()
    assert_no_problem(page)
    expected = update_config(apply_overrides(base, image_ids=["5795", "5806"], output_folder=str(tmp_path / "out"),
                                             workers=base.run.workers), server_values)
    assert checks[-1][0] == expected
    assert list(page.dataframe[0].value["Image"]) == ["5795_second", CROP_OUTPUT_NAME]

    page.text_input(key="batch_image_ids").set_value("5806, abc").run()
    assert not page.exception, page.exception
    assert texts(page, "error") == [
        "Problem: `run.input.omero.image_ids[1]` must be a whole number of 1 or more (found `abc`)."]

    page.segmented_control(key="batch_input_source").set_value("local").run()
    assert not form_shown(page)


def test_repeat_of_an_omero_run_keeps_its_images(server, tmp_path, checks):
    run_folder = tmp_path / "earlier"
    run_folder.mkdir()
    earlier = load_config(omero_settings_file(tmp_path, image_ids=[CROP_ID])).with_resolved([CROP_OUTPUT_NAME], {})
    save_config(earlier, run_folder / "run_config.yaml")
    log_in()
    page = AppTest.from_file(str(BATCH), default_timeout=120).run()
    page.segmented_control(key="batch_source").set_value(app_tools.FROM_RUN).run()
    page.selectbox(key="batch_earlier_run").set_value("__other__").run()
    page.text_input(key="batch_earlier_folder").set_value(str(run_folder)).run()
    assert_no_problem(page)
    assert page.segmented_control(key="batch_repeat").value == app_tools.REPEAT_RUN
    config = checks[-1][0]
    assert config.resolved == earlier.resolved
    assert config.run.input.omero.host == HOST
    assert "the 1 OMERO image of the earlier run" in all_text(page)
    assert list(page.dataframe[0].value["Image"]) == [CROP_OUTPUT_NAME]
