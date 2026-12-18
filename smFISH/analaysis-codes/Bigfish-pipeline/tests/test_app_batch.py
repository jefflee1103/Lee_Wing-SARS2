"""Tests for the Batch page with Streamlit's AppTest: settings from the Optimise page, a settings
file or an earlier run, the checks, Start, the live view, Cancel, and the page after a refresh.

Runs are real commands, started in a program's folder of each test's own
(`BIGFISH_PYPELINE_HOME`). Runs that must last use the stand-in command of `test_runs`. Timers
do not fire in AppTest: the page is run again to refresh it. The folder dialog is never opened.
"""

import gc
import subprocess
import sys
import time
import weakref
from pathlib import Path

import psutil
import pytest
import streamlit as st
from streamlit.testing.v1 import AppTest

from bigfish_pypeline import app_tools, io, runs
from bigfish_pypeline.config import apply_overrides, batch_settings, load_config, save_config, update_config
from conftest import CROP_NAME, TEST_DATA
from test_batch_run import local_config, tiny_images
from test_runs import (  # noqa: F401  (fixtures)
    WAIT_S, home, no_process_left, real_home_untouched, record, stand_in_program, stand_in_settings, wait_for,
)
from test_save_image import CULTURE, CULTURE_NAME, assert_same_results

pytestmark = pytest.mark.usefixtures("keep_main_module")

APP = Path(__file__).resolve().parents[1] / "app"
PAGE = APP / "app_pages" / "batch.py"
CROP = TEST_DATA / f"{CROP_NAME}.tif"


@pytest.fixture(autouse=True)
def no_dialog(monkeypatch):
    def never(*args, **kwargs):
        raise AssertionError("the folder dialog was opened")

    monkeypatch.setattr(app_tools, "choose_folder", never)
    monkeypatch.setattr(app_tools, "folder_dialog_available", lambda: False)


@pytest.fixture
def went_to(monkeypatch):
    pages = []
    monkeypatch.setattr(st, "switch_page", pages.append)
    return pages


@pytest.fixture
def stand_in(tmp_path, monkeypatch):
    """Runs started by the page use the stand-in command, whose images named `slow` last."""
    monkeypatch.setattr(runs, "BATCH_PROGRAM", tuple(stand_in_program(tmp_path)))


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


def badges(page):
    return [value for value in texts(page, "markdown") if "-badge[" in value]


def metrics(page):
    return {metric.label: metric.value for metric in page.metric}


def new_page(handover=None):
    page = AppTest.from_file(str(PAGE), default_timeout=120)
    if handover is not None:
        page.session_state[app_tools.SEND_TO_BATCH_KEY] = handover
    return page.run()


def assert_no_exception(page):
    assert not page.exception, page.exception


def start_button(page):
    return page.button(key="batch_start")


def start(page):
    assert not start_button(page).disabled, all_text(page)
    start_button(page).click().run()
    assert_no_exception(page)
    return page.session_state["batch_run_id"]


def with_file(page, path):
    if page.segmented_control(key="batch_tab").value != "configure":
        page.segmented_control(key="batch_tab").set_value("configure").run()
    page.segmented_control(key="batch_source").set_value(app_tools.FROM_FILE).run()
    page.text_input(key="batch_settings_file").set_value(str(path)).run()
    assert_no_exception(page)
    return page


def send(page, handover):
    """What a press of "Send to Batch" on the Optimise page leaves, then the Batch page opened."""
    page.session_state[app_tools.SEND_TO_BATCH_KEY] = handover
    page.session_state[app_tools.NEW_SEND_KEY] = True
    page.run()
    assert_no_exception(page)
    return page


def crop_handover(tmp_path):
    config = optimise_like(TEST_DATA / f"{CROP_NAME}_config.yaml", tmp_path / "out")
    return app_tools.batch_handover(config, TEST_DATA, "", ".tif", CROP)


@pytest.fixture
def timers(monkeypatch):
    """The page timers (`run_every` of a fragment) set while the page is run, in seconds."""
    from streamlit.runtime.forward_msg_queue import ForwardMsgQueue

    found = []
    enqueue = ForwardMsgQueue.enqueue

    def recording(queue, msg):
        if msg.HasField("auto_rerun"):
            found.append(msg.auto_rerun.interval)
        return enqueue(queue, msg)

    monkeypatch.setattr(ForwardMsgQueue, "enqueue", recording)
    return found


def refresh_until(page, run_id, states, seconds=WAIT_S):
    """Run the page again (as its timer does) until the run is in one of `states`."""
    end = time.monotonic() + seconds
    while True:
        page.run()
        assert_no_exception(page)
        view = runs.watch_run(run_id)
        if view.state in states:
            page.run()
            return view
        assert time.monotonic() < end, f"state {view.state}: {view.message}\n{view.output}"
        time.sleep(0.2)


def direct_run(settings, cwd):
    """`bigfish-pypeline batch` on a settings file; returns the run folder."""
    done = subprocess.run([sys.executable, "-m", "bigfish_pypeline.cli", "batch", str(settings)],
                          cwd=cwd, capture_output=True, text=True, timeout=600)
    assert done.returncode == 0, done.stderr
    [line] = [line for line in done.stdout.splitlines() if line.startswith("Run folder: ")][:1]
    return Path(line[len("Run folder: "):])


def optimise_like(config_path, output_folder):
    """A test kit's settings as the Optimise page holds them: workers automatic, its results
    folder as the output folder."""
    return update_config(load_config(config_path).with_full_paths(),
                         {"run": {"workers": "auto", "output_folder": str(output_folder)}})


def page_run_equals_command(tmp_path, went_to, config_path, image, name_filter):
    """Send the settings as the Optimise page does, start them from the page and compare the
    run folder with `bigfish-pypeline batch` on the settings file the Optimise page saves."""
    out = tmp_path / "out"
    config = optimise_like(config_path, out)
    handover = app_tools.batch_handover(config, TEST_DATA, name_filter, ".tif", image)
    saved = tmp_path / "batch-settings.yaml"
    save_config(batch_settings(config, input_folder=TEST_DATA, filter=name_filter, output_folder=str(out),
                               extension=".tif"), saved)
    direct = direct_run(saved, tmp_path)

    page = new_page(handover)
    assert_no_exception(page)
    assert page.segmented_control(key="batch_tab").value == "configure"
    assert page.segmented_control(key="batch_source").value == app_tools.FROM_OPTIMISE
    assert f"Tuned on the image {image.name}." in all_text(page)
    # one status for the checks; orange when this computer has little memory free at the moment
    status = [badge for badge in badges(page) if "Ready" in badge]
    assert status in ([":green-badge[:material/check_circle: Ready to start]"],
                      [":orange-badge[:material/warning: Ready, but may be slow]"])
    assert "No problems found" not in all_text(page)
    assert f"Results are saved in a new run folder inside `{out}`." in all_text(page)
    run_id = start(page)
    assert page.segmented_control(key="batch_tab").value == "live"
    view = refresh_until(page, run_id, runs.ENDED_STATES, seconds=600)
    assert view.state == runs.FINISHED, view.message
    assert view.run_folder != direct and view.run_folder.parent == direct.parent
    assert_same_results(view.run_folder, direct)
    assert view.message in texts(page, "success")

    page.button(key="batch_show_results").click().run()
    assert_no_exception(page)
    assert went_to == ["app_pages/results.py"]
    assert page.session_state[app_tools.RESULTS_RUN_FOLDER_KEY] == str(view.run_folder)


# ---------------------------------------------------------------------------
# From the Optimise page to a finished batch, as the command
# ---------------------------------------------------------------------------


def test_tissue_crop_from_the_optimise_page_equals_the_command(tmp_path, went_to):
    page_run_equals_command(tmp_path, went_to, TEST_DATA / f"{CROP_NAME}_config.yaml", CROP, CROP_NAME)


@pytest.mark.cellpose
def test_culture_with_cellpose_from_the_optimise_page_equals_the_command(tmp_path, went_to):
    page_run_equals_command(tmp_path, went_to, TEST_DATA / f"{CULTURE_NAME}_config.yaml", CULTURE, CULTURE_NAME)


def test_the_page_shows_the_settings_sent_and_their_images(tmp_path):
    config = optimise_like(TEST_DATA / f"{CROP_NAME}_config.yaml", tmp_path / "out")
    page = new_page(app_tools.batch_handover(config, TEST_DATA, "", ".tif", CROP))
    assert_no_exception(page)
    text = all_text(page)
    assert "1 FISH channel in the settings: channel 2 (jim-exon)." in text
    # every image of the test kit is listed; all fit the settings, so no column of problems is shown
    images = page.dataframe[0].value
    assert list(images["Image"]) == [path.name for path in io.list_images(TEST_DATA, "", ".tif")]
    assert len(images) == 2 and list(images.columns) == ["Image"]
    # the number of images at once is chosen by the app, and why is one click away
    assert page.number_input(key="batch_workers").label == "Images at once"
    assert page.number_input(key="batch_workers").value is None
    assert "Why this number?" in [expander.label for expander in page.expander]
    assert "Each worker processes one image at a time." in texts(page, "caption")
    assert any(line.startswith("This run: ") and "chosen automatically" in line for line in texts(page, "caption"))
    assert "Suggested for this computer and these images: " not in text
    # the memory numbers are given once, behind "Why this number?"
    assert not any("GB" in warning for warning in texts(page, "warning"))
    assert "The batch runs on its own" in text
    assert "Checks before the run" in texts(page, "subheader")


def test_the_folder_of_the_results_is_given_before_start(tmp_path):
    folder = tiny_images(tmp_path / "input", ["a", "b", "c"])
    settings = tmp_path / "settings.yaml"
    save_config(local_config(folder, ""), settings)
    page = with_file(new_page(), settings)
    assert page.text_input(key="batch_output_folder").value == ""
    line = f"3 images. Results are saved in a new run folder inside `{folder / 'bigfish_results'}`."
    assert line in texts(page, "markdown")
    page.text_input(key="batch_output_folder").set_value(str(tmp_path / "mine")).run()
    assert f"3 images. Results are saved in a new run folder inside `{tmp_path / 'mine'}`." in texts(page, "markdown")
    assert line not in texts(page, "markdown")


def test_memory_that_may_run_short_gives_one_orange_status(tmp_path, monkeypatch):
    from types import SimpleNamespace

    monkeypatch.setattr(psutil, "virtual_memory", lambda: SimpleNamespace(available=2.6e9, total=16e9))
    folder = tiny_images(tmp_path / "input", ["a", "b"])
    settings = tmp_path / "settings.yaml"
    save_config(local_config(folder, tmp_path / "out", workers=2), settings)
    page = with_file(new_page(), settings)
    assert badges(page) == [":orange-badge[:material/warning: Ready, but memory may run short]"]
    assert texts(page, "success") == []
    assert texts(page, "warning") == [
        "Memory may run short with 2 images at once. If images fail unexpectedly, lower Images at once, "
        "or leave it empty for the app to choose."
    ]
    assert metrics(page)["Images at once"] == "2"
    why = [line for line in texts(page, "caption") if "GB" in line]
    assert len(why) == 1 and why[0].startswith("Suggested for this computer and these images: 1 worker, ")
    assert not start_button(page).disabled


# ---------------------------------------------------------------------------
# Settings that cannot be used
# ---------------------------------------------------------------------------


def test_a_settings_file_that_cannot_be_used(tmp_path):
    page = new_page()
    assert page.segmented_control(key="batch_source").options == ["Settings file", "Earlier run"]
    broken = tmp_path / "broken.yaml"
    broken.write_text("config_version: 1\nrun: [unclosed\n", encoding="utf-8")
    with_file(page, broken)
    [error] = texts(page, "error")
    assert error.startswith("Problem: `broken.yaml` is not a valid settings file near line")
    assert start_button(page).disabled

    with_file(page, tmp_path / "missing.yaml")
    assert texts(page, "error") == [f"The file `{tmp_path / 'missing.yaml'}` was not found."]
    assert start_button(page).disabled


def test_an_input_folder_without_images(tmp_path):
    empty = tmp_path / "empty"
    empty.mkdir()
    settings = tmp_path / "settings.yaml"
    save_config(local_config(empty, tmp_path / "out"), settings)
    page = with_file(new_page(), settings)
    [error] = texts(page, "error")
    assert error.startswith(f"Problem: No images in {empty} match the filter")
    assert start_button(page).disabled

    # images added: "Check again" finds them
    tiny_images(empty, ["a"])
    page.button(key="batch_check_again").click().run()
    assert texts(page, "error") == []
    assert not start_button(page).disabled


def test_repeat_this_run_keeps_its_images_and_other_images_lists_them_afresh(tmp_path):
    folder = tiny_images(tmp_path / "input", ["a", "b"])
    (folder / "c.tif").write_bytes(b"not an image")
    run_folder = tmp_path / "earlier_run"
    run_folder.mkdir()
    save_config(local_config(folder, tmp_path / "out").with_resolved(["a.tif"], {}), run_folder / "run_config.yaml")
    page = new_page()
    page.segmented_control(key="batch_source").set_value(app_tools.FROM_RUN).run()
    page.text_input(key="batch_earlier_folder").set_value(str(run_folder)).run()
    assert_no_exception(page)
    assert page.segmented_control(key="batch_repeat").value == app_tools.REPEAT_RUN
    assert list(page.dataframe[0].value["Image"]) == ["a.tif"]
    assert "the 1 image of the earlier run" in all_text(page)

    page.segmented_control(key="batch_repeat").set_value(app_tools.OTHER_IMAGES).run()
    assert_no_exception(page)
    images = page.dataframe[0].value
    assert list(images["Image"]) == ["a.tif", "b.tif", "c.tif"]
    assert list(images["Problem"])[:2] == ["", ""] and list(images["Problem"])[2]
    assert "**Images (3)**, in processing order; 1 cannot be used and will be listed as failed" \
        in texts(page, "markdown")
    assert page.text_input(key="batch_input_folder").value == str(folder)


# ---------------------------------------------------------------------------
# A run: live view, refresh, cancel, a killed run, a run that did not start
# ---------------------------------------------------------------------------


def test_cancel_from_the_page_and_the_page_after_a_refresh(tmp_path, home, stand_in):
    settings = stand_in_settings(tmp_path, ["a", "b_slow"])
    page = with_file(new_page(), settings)
    run_id = start(page)
    view = wait_for(run_id, [runs.RUNNING], check=lambda found: found.progress["in_progress"] == ["b_slow"])
    page.run()
    text = all_text(page)
    assert ":blue-badge[:material/sync: Running]" in badges(page)
    assert "State" not in metrics(page)
    assert metrics(page)["Images at once"] == "1"
    assert metrics(page)["Time so far"] != "—"
    assert "Run name: **test**" in text
    assert "In progress: b_slow" in text
    assert "1 of 2 images finished" in [element.proto.text for element in page.get("progress")]
    assert any("b_slow: started" in code for code in texts(page, "code"))
    assert "**Latest lines of the log**" in texts(page, "markdown")

    # a refresh of the browser: a new session finds the run on the live tab and disables Start
    again = new_page()
    assert again.session_state["batch_run_id"] == run_id
    assert again.segmented_control(key="batch_tab").value == "live"
    assert "Live batch" in texts(again, "subheader")
    with_file(again, settings)
    assert start_button(again).disabled
    assert "started from this app is running. Start is off until it ends" in all_text(again)

    again.segmented_control(key="batch_tab").set_value("live").run()
    # Cancel asks first, and the question stays when the page is drawn again by its timer
    again.button(key="batch_cancel").click().run()
    assert_no_exception(again)
    assert "batch_cancel_result" not in again.session_state
    assert runs.watch_run(run_id).state == runs.RUNNING
    again.run()
    [question] = [warning for warning in texts(again, "warning") if warning.startswith("**Cancel this batch?**")]
    assert "Images already finished are kept" in question and "Images in progress are stopped" in question
    assert again.button(key="batch_cancel_confirm").label == "Cancel the batch"
    assert again.button(key="batch_cancel_keep").label == "Keep running"
    assert "batch_cancel" not in [button.key for button in again.button]

    # "Keep running" takes the question away; asked again, "Cancel the batch" cancels
    again.button(key="batch_cancel_keep").click().run()
    assert "batch_cancel_confirm" not in [button.key for button in again.button]
    assert runs.watch_run(run_id).state == runs.RUNNING
    again.button(key="batch_cancel").click().run()
    again.button(key="batch_cancel_confirm").click().run()
    assert_no_exception(again)
    assert again.session_state["batch_cancel_result"] == [run_id, runs.CANCEL_SENT]
    view = refresh_until(again, run_id, runs.ENDED_STATES)
    assert view.state == runs.CANCELLED
    assert view.message in texts(again, "warning")
    assert "Last batch" in texts(again, "subheader")
    assert "batch_cancel_pending" not in again.session_state
    assert metrics(again)["Time taken"].endswith(" s")
    assert f"Run folder: `{view.run_folder}`" in all_text(again)
    again.segmented_control(key="batch_tab").set_value("configure").run()
    assert not start_button(again).disabled


def test_configure_and_start_watches_for_the_end_of_a_run_only_while_one_runs(tmp_path, home, stand_in, timers):
    settings = stand_in_settings(tmp_path, ["a_slow"])
    page = with_file(new_page(), settings)
    assert timers == []
    run_id = start(page)
    wait_for(run_id, [runs.RUNNING])
    page.segmented_control(key="batch_tab").set_value("configure").run()
    timers.clear()
    page.run()
    assert timers == [2]
    assert start_button(page).disabled

    assert runs.cancel_run(run_id) == runs.CANCEL_SENT
    wait_for(run_id, runs.ENDED_STATES)
    timers.clear()
    page.run()
    assert timers == []
    assert not start_button(page).disabled


def test_configure_and_start_redraws_itself_when_the_run_ends(tmp_path, home, stand_in, monkeypatch):
    """The run ends after the page has looked for a running batch and before the watcher of
    "Configure & start" runs, as when its timer fires: the page is drawn again with Start on."""
    settings = stand_in_settings(tmp_path, ["a_slow"])
    page = with_file(new_page(), settings)
    run_id = start(page)
    wait_for(run_id, [runs.RUNNING])
    page.segmented_control(key="batch_tab").set_value("configure").run()
    held = runs.running_app_run()
    assert held is not None and held.run_id == run_id

    assert runs.cancel_run(run_id) == runs.CANCEL_SENT
    wait_for(run_id, runs.ENDED_STATES)
    real = runs.running_app_run
    first = iter([held])
    monkeypatch.setattr(runs, "running_app_run", lambda *args, **kwargs: next(first, None) or real(*args, **kwargs))
    page.run()
    assert_no_exception(page)
    assert page.segmented_control(key="batch_tab").value == "configure"
    assert "Start is off until it ends" not in all_text(page)
    assert not start_button(page).disabled


def test_the_cancel_asked_for_is_shown(tmp_path, home, stand_in):
    settings = stand_in_settings(tmp_path, ["a_slow"])
    page = with_file(new_page(), settings)
    run_id = start(page)
    wait_for(run_id, [runs.RUNNING], check=lambda found: found.progress["in_progress"] == ["a_slow"])
    # the runner is held back from seeing the cancel: the page shows it was asked for
    run_home = home / runs.RUNS_FOLDER_NAME / run_id
    (run_home / runs.CANCEL_ASKED_NAME).write_text("", encoding="utf-8")
    page.run()
    assert "Cancel asked for. No new image starts" in "\n".join(texts(page, "warning"))
    assert runs.cancel_run(run_id) == runs.CANCEL_SENT
    assert refresh_until(page, run_id, runs.ENDED_STATES).state == runs.CANCELLED


def test_a_killed_run_is_shown_as_stopped(tmp_path, home, stand_in):
    settings = stand_in_settings(tmp_path, ["a_slow"])
    page = with_file(new_page(), settings)
    run_id = start(page)
    wait_for(run_id, [runs.RUNNING], check=lambda found: found.progress["in_progress"] == ["a_slow"])
    process = psutil.Process(record(home, run_id)["pid"])
    workers = process.children(recursive=True)
    for one in (process, *workers):
        one.kill()
    psutil.wait_procs([process, *workers], timeout=10)

    page = new_page()
    assert_no_exception(page)
    page.segmented_control(key="batch_tab").set_value("live").run()
    assert ":red-badge[:material/error: Stopped]" in badges(page)
    assert metrics(page)["Time taken"] == "—"
    assert "Run name: **test**" in all_text(page)
    assert runs.ENDED_UNEXPECTEDLY_MESSAGE in texts(page, "error")
    assert "Last batch" in texts(page, "subheader")
    assert "batch_cancel" not in [button.key for button in page.button]


def test_a_run_that_did_not_start_shows_what_the_command_printed(tmp_path, home):
    folder = tiny_images(tmp_path / "input", ["a"])
    config = apply_overrides(local_config(folder, tmp_path / "out"), filter="no_such_image")
    run_id = runs.start_run(config)
    wait_for(run_id, [runs.NOT_STARTED])
    page = new_page()
    assert_no_exception(page)
    page.segmented_control(key="batch_tab").set_value("live").run()
    [said] = texts(page, "error")
    assert said.startswith("The batch did not start. The lines below, written by the program, say why")
    [printed] = texts(page, "code")
    assert printed.startswith("Problem: No images in") and "no_such_image" in printed
    assert "batch_show_results" not in [button.key for button in page.button]


# ---------------------------------------------------------------------------
# Memory handed over to the batch
# ---------------------------------------------------------------------------


def test_start_lets_go_of_what_the_optimise_page_holds(tmp_path, home, stand_in):
    settings = stand_in_settings(tmp_path, ["a"])
    page = AppTest.from_file(str(PAGE), default_timeout=120)
    for key in app_tools.OPTIMISE_HELD_KEYS:
        page.session_state[key] = {"held": key}
    page.session_state["opt_folder"] = "/my/images"
    page.session_state["_figures"] = {"elbow": (1, b""), "final_qc": (1, b""), "other": (1, b"")}
    page.run()
    with_file(page, settings)
    run_id = start(page)
    for key in app_tools.OPTIMISE_HELD_KEYS:
        assert key not in page.session_state
    assert page.session_state["opt_folder"] == "/my/images"
    assert set(page.session_state["_figures"]) == {"other"}
    assert refresh_until(page, run_id, runs.ENDED_STATES).state == runs.FINISHED


def test_letting_go_frees_the_filtered_channel_of_the_optimise_page():
    """The page is used as a user does (spots found, then other steps shown) before the batch
    starts: nothing left over from those earlier runs of the page may still hold the images."""
    optimise = AppTest.from_file(str(APP / "app_pages" / "optimise.py"), default_timeout=300).run()
    optimise.text_input(key="opt_folder").set_value(str(TEST_DATA)).run()
    optimise.text_input(key="opt_filter").set_value(CROP_NAME).run()
    optimise.button(key="opt_open_image").click().run()
    optimise.selectbox(key="opt_channel").set_value(2).run()
    optimise.segmented_control(key="opt_tab").set_value("spots").run()
    optimise.button(key="opt_run_spots").click().run()
    optimise.segmented_control(key="opt_tab").set_value("clusters").run()
    optimise.segmented_control(key="opt_tab").set_value("save").run()
    assert not optimise.exception
    held = optimise.session_state["opt_step_results"]["background"][1]["filtered"]
    filtered, log = weakref.ref(held["rna"]), weakref.ref(held["rna_log"])
    del held

    app_tools.let_go_of_optimise(optimise.session_state)
    gc.collect()
    assert filtered() is None and log() is None


def test_the_optimise_page_works_again_after_letting_go(tmp_path):
    optimise = AppTest.from_file(str(APP / "app_pages" / "optimise.py"), default_timeout=300).run()
    optimise.text_input(key="opt_folder").set_value(str(TEST_DATA)).run()
    optimise.text_input(key="opt_filter").set_value(CROP_NAME).run()
    optimise.button(key="opt_open_image").click().run()
    optimise.selectbox(key="opt_channel").set_value(2).run()
    optimise.segmented_control(key="opt_tab").set_value("spots").run()
    optimise.button(key="opt_run_spots").click().run()
    assert not optimise.exception and "background" in optimise.session_state["opt_step_results"]

    app_tools.let_go_of_optimise(optimise.session_state)
    assert set(optimise.session_state["opt_step_results"]) == {"image"}
    assert "opt_log_view" not in optimise.session_state
    optimise.run()
    assert not optimise.exception and not texts(optimise, "error")
    assert any("Run spots & threshold" in msg for msg in texts(optimise, "info"))
    optimise.segmented_control(key="opt_tab").set_value("image").run()
    assert optimise.number_input(key="opt_voxel_yx").value == 65
    optimise.segmented_control(key="opt_tab").set_value("spots").run()
    optimise.button(key="opt_run_spots").click().run()
    assert not optimise.exception and not texts(optimise, "error"), texts(optimise, "error")
    assert "background" in optimise.session_state["opt_step_results"]


# ---------------------------------------------------------------------------
# Settings sent again from the Optimise page
# ---------------------------------------------------------------------------


def test_each_send_from_the_optimise_page_opens_the_settings_sent(tmp_path, home, stand_in, went_to):
    optimise = AppTest.from_file(str(APP / "app_pages" / "optimise.py"), default_timeout=300).run()
    optimise.text_input(key="opt_folder").set_value(str(TEST_DATA)).run()
    optimise.text_input(key="opt_filter").set_value(CROP_NAME).run()
    optimise.button(key="opt_open_image").click().run()
    optimise.selectbox(key="opt_channel").set_value(2).run()
    optimise.segmented_control(key="opt_tab").set_value("save").run()
    assert not optimise.exception
    batch = AppTest.from_file(str(PAGE), default_timeout=120)

    def send_from_optimise():
        optimise.button(key="opt_send_to_batch").click().run()
        assert not optimise.exception
        assert optimise.session_state[app_tools.NEW_SEND_KEY] is True
        # one session in the app: the Batch page takes the mark away when it opens
        batch.session_state[app_tools.SEND_TO_BATCH_KEY] = optimise.session_state[app_tools.SEND_TO_BATCH_KEY]
        batch.session_state[app_tools.NEW_SEND_KEY] = True
        del optimise.session_state[app_tools.NEW_SEND_KEY]
        batch.run()
        assert_no_exception(batch)
        return app_tools.hash_settings(batch.session_state[app_tools.SEND_TO_BATCH_KEY])

    first = send_from_optimise()
    assert batch.segmented_control(key="batch_tab").value == "configure"
    assert batch.segmented_control(key="batch_source").value == app_tools.FROM_OPTIMISE

    # another batch is started and has ended: the page shows "Live / last run"
    run_id = start(with_file(batch, stand_in_settings(tmp_path, ["a"])))
    assert batch.segmented_control(key="batch_tab").value == "live"
    assert refresh_until(batch, run_id, runs.ENDED_STATES).state == runs.FINISHED

    # the same settings sent again
    assert send_from_optimise() == first
    assert batch.segmented_control(key="batch_tab").value == "configure"
    assert batch.segmented_control(key="batch_source").value == app_tools.FROM_OPTIMISE

    # the Batch page opened again without a new send keeps the tab and the source shown
    batch.segmented_control(key="batch_source").set_value(app_tools.FROM_FILE).run()
    batch.segmented_control(key="batch_tab").set_value("live").run()
    batch.run()
    assert_no_exception(batch)
    assert batch.segmented_control(key="batch_tab").value == "live"
    batch.segmented_control(key="batch_tab").set_value("configure").run()
    assert batch.segmented_control(key="batch_source").value == app_tools.FROM_FILE


def test_settings_sent_while_a_batch_runs_leave_the_live_tab(tmp_path, home, stand_in):
    page = with_file(new_page(), stand_in_settings(tmp_path, ["a_slow"]))
    run_id = start(page)
    wait_for(run_id, [runs.RUNNING])
    handover = crop_handover(tmp_path)
    for _ in range(2):
        send(page, handover)
        assert page.segmented_control(key="batch_tab").value == "live"
        assert "Live batch" in texts(page, "subheader")
    page.segmented_control(key="batch_tab").set_value("configure").run()
    assert page.segmented_control(key="batch_source").value == app_tools.FROM_OPTIMISE
    assert start_button(page).disabled

    assert runs.cancel_run(run_id) == runs.CANCEL_SENT
    assert refresh_until(page, run_id, runs.ENDED_STATES).state == runs.CANCELLED


# ---------------------------------------------------------------------------
# What the page says, with a run shown as the page finds it
# ---------------------------------------------------------------------------


def shown_run(monkeypatch, view):
    """The page finds `view` as the batch running from this app."""
    monkeypatch.setattr(runs, "running_app_run", lambda *args, **kwargs: view)
    monkeypatch.setattr(runs, "watch_run", lambda *args, **kwargs: view)


def test_images_at_once_is_not_known_while_the_run_gets_ready(monkeypatch):
    shown_run(monkeypatch, runs.RunView(run_id="20261203-001654-abcdef", name="test", state=runs.STARTING))
    page = new_page()
    assert_no_exception(page)
    assert page.segmented_control(key="batch_tab").value == "live"
    assert metrics(page)["Images at once"] == "—"


def test_the_start_of_a_run_is_written_as_on_the_results_page(monkeypatch):
    from bigfish_pypeline import run_results

    started = "2026-12-03T00:16:54+00:00"
    progress = {"status": "running", "step": "images", "n_images": 4, "n_finished": 1, "in_progress": [],
                "workers": 2, "started": started, "updated": started}
    shown_run(monkeypatch, runs.RunView(run_id="20261203-001654-abcdef", name="test", state=runs.RUNNING,
                                        progress=progress))
    page = new_page()
    assert_no_exception(page)
    assert metrics(page)["Images at once"] == "2"
    assert f"Run name: **test** · Started {run_results.time_text(started)}" in texts(page, "caption")


def test_an_earlier_run_is_listed_with_its_start_as_on_the_results_page(tmp_path, home):
    from bigfish_pypeline import run_results
    from test_run_results import remember

    run_folder = tmp_path / "2026-12-01_1530_kit"
    run_folder.mkdir()
    save_config(local_config(tmp_path / "input", tmp_path / "out"), run_folder / "run_config.yaml")
    remember(home, "20261201-153000-aaaaaa", "kit", f"Run folder: {run_folder}\n")
    page = new_page()
    page.segmented_control(key="batch_source").set_value(app_tools.FROM_RUN).run()
    assert_no_exception(page)
    when = run_results.time_text("2026-12-01T15:30:00+00:00")
    assert page.selectbox(key="batch_earlier_run").options[0] == f"{run_folder.name} (started {when})"


def test_the_empty_live_view_has_a_button_to_configure(home):
    page = new_page()
    page.segmented_control(key="batch_tab").set_value("live").run()
    assert_no_exception(page)
    page.button(key="batch_go_configure").click().run()
    assert_no_exception(page)
    assert page.segmented_control(key="batch_tab").value == "configure"


def test_a_missing_image_folder_says_what_to_do(tmp_path):
    settings = tmp_path / "settings.yaml"
    save_config(local_config(tmp_path / "nowhere", tmp_path / "out"), settings)
    page = with_file(new_page(), settings)
    assert "Check the path, or choose the folder with Browse." in texts(page, "error")[0]


def test_the_memory_held_by_the_optimise_page_is_named_under_why_this_number(tmp_path):
    folder = tiny_images(tmp_path / "input", ["a"])
    settings = tmp_path / "settings.yaml"
    save_config(local_config(folder, tmp_path / "out"), settings)
    page = with_file(new_page(), settings)
    sentence = [line for line in texts(page, "caption") if "gives its memory back" in line]
    assert sentence == []

    page = AppTest.from_file(str(PAGE), default_timeout=120)
    page.session_state["opt_tables"] = {"held": "tables"}
    page.run()
    with_file(page, settings)
    [sentence] = [line for line in texts(page, "caption") if "gives its memory back" in line]
    assert "may be able to process more images at once" in sentence
