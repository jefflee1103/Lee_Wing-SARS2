"""Tests for the Optimise page of the app, from choosing an image to the threshold, with
Streamlit's AppTest on the tissue crop of the test kit. The folder dialog is never opened: a
stand-in takes the place of `app_tools.choose_folder`."""

import json
import re
import shutil
from pathlib import Path

import numpy as np
import pytest
import tifffile
from streamlit.testing.v1 import AppTest

from bigfish_pypeline import app_tools, batch, io, runs, steps
from bigfish_pypeline.config import (
    BackgroundSettings, BailoutSettings, ChannelSettings, MicroscopeSettings, SegmentationSettings,
    ThresholdSettings, new_config, update_channel,
)
from conftest import CROP_NAME, FISH_CHANNEL, TEST_DATA

pytestmark = pytest.mark.usefixtures("keep_main_module")

PAGE = Path(__file__).resolve().parents[1] / "app" / "app_pages" / "optimise.py"
CROP = TEST_DATA / f"{CROP_NAME}.tif"
NAME = "jim-exon"


class DialogStandIn:
    """Takes the place of the folder dialog: records each call and gives the folder set."""

    def __init__(self, folder=None):
        self.folder = folder
        self.calls = []

    def __call__(self, start=None, timeout=None):
        self.calls.append(start)
        return app_tools.FolderDialogResult(self.folder, True)


@pytest.fixture(autouse=True)
def program_home(tmp_path_factory, monkeypatch):
    """The program's folder, where recent folders are kept, apart from the test's own folder."""
    folder = tmp_path_factory.mktemp("program_home")
    monkeypatch.setenv(runs.HOME_VARIABLE, str(folder))
    return folder


@pytest.fixture
def dialog(monkeypatch):
    stand_in = DialogStandIn()
    monkeypatch.setattr(app_tools, "choose_folder", stand_in)
    monkeypatch.setattr(app_tools, "folder_dialog_available", lambda: True)
    return stand_in


@pytest.fixture
def page(dialog):
    return AppTest.from_file(str(PAGE), default_timeout=120).run()


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def texts(page, kind):
    return [element.value for element in getattr(page, kind)]


def all_text(page):
    return "\n".join(texts(page, "markdown") + texts(page, "caption") + texts(page, "info")
                     + texts(page, "error") + texts(page, "warning"))


def assert_no_problem(page):
    assert not page.exception, page.exception
    assert not texts(page, "error"), texts(page, "error")


def go_tab(page, tab, check=True):
    if page.segmented_control(key="opt_tab").value != tab:
        page.segmented_control(key="opt_tab").set_value(tab).run()
    if check:
        assert_no_problem(page)


def choose_image(page, folder=TEST_DATA, name_filter=CROP_NAME):
    go_tab(page, "image")
    page.text_input(key="opt_folder").set_value(str(folder)).run()
    page.text_input(key="opt_filter").set_value(name_filter).run()
    assert_no_problem(page)


def open_image(page):
    go_tab(page, "image")
    page.button(key="opt_open_image").click().run()
    assert_no_problem(page)


def choose_channel(page, index=FISH_CHANNEL, name=NAME):
    go_tab(page, "image")
    page.selectbox(key="opt_channel").set_value(index).run()
    page.text_input(key="opt_channel_name").set_value(name).run()
    assert_no_problem(page)


def run_spots(page):
    go_tab(page, "spots")
    page.button(key="opt_run_spots").click().run()
    assert_no_problem(page)


def to_threshold(page):
    choose_image(page)
    open_image(page)
    choose_channel(page)
    run_spots(page)


def held(page):
    """The steps that hold a result on the page."""
    return set(page.session_state["opt_step_results"])


def result(page, step):
    return page.session_state["opt_step_results"][step][1]


def page_config(page):
    return page.session_state["opt_config"]


def notebook_config(threshold=None, channel_index=FISH_CHANNEL, name=NAME, radius=5):
    """The settings the notebook's steps 4 to 7 give for the values of the page."""
    config = new_config("ZCYX", {"yx": 65, "z": 200},
                        [{"index": channel_index, "name": name, "ex": 570, "em": 610, "assay_type": "smFISH"}],
                        False, {"type": "confocal", "NA": 1.45, "RI": 1.45})
    config = update_channel(config, channel_index, {"background": {"method": "rolling_ball", "radius_px": radius}})
    threshold = {"mode": "auto", "value": None, "lower_limit": None, "calibration_filter": "", **(threshold or {})}
    return update_channel(config, channel_index, {
        "threshold": threshold, "bailout": {"enabled": False, "max_spots": None},
    })


def detect_as_notebook(config, channel_index=FISH_CHANNEL):
    channel = config.channel(channel_index)
    image = io.read_channel(CROP, "ZCYX", channel_index)
    radius = steps.spot_radius(config, channel)
    filtered = steps.filter_image(config, channel, image, radius["spot_radius_px"])
    return steps.detect(config, channel, filtered["rna_log"], radius["spot_radius_px"], elbow=True)


def assert_same_spots(page, expected):
    found = result(page, "threshold")["detected"]
    np.testing.assert_array_equal(found["spots"], expected["spots"])
    assert found["threshold"] == expected["threshold"]


@pytest.fixture(scope="module")
def auto_spots():
    return detect_as_notebook(notebook_config())


@pytest.fixture
def at_threshold(page):
    to_threshold(page)
    return page


# ---------------------------------------------------------------------------
# The page from start to threshold
# ---------------------------------------------------------------------------


def test_the_page_opens_with_the_pipelines_defaults(page):
    assert not page.exception
    state = page.session_state
    assert page.segmented_control(key="opt_tab").value == "image"
    fields = ChannelSettings.model_fields
    assert page.number_input(key="opt_ex").value == fields["ex"].default
    assert page.number_input(key="opt_em").value == fields["em"].default
    assert page.text_input(key="opt_channel_name").value == fields["name"].default
    assert page_config(page) is None

    # Tab 2 sidebar shows spots/threshold defaults
    go_tab(page, "spots")
    microscope = MicroscopeSettings()
    assert (state["opt_microscope_type"], state["opt_na"], state["opt_ri"]) == (microscope.type, microscope.NA, microscope.RI)
    assert page.selectbox(key="opt_microscope_type").value == microscope.type
    assert page.number_input(key="opt_na").value == microscope.NA
    assert page.number_input(key="opt_ri").value == microscope.RI
    background = BackgroundSettings()
    assert page.segmented_control(key="opt_background_method").value == background.method
    assert page.number_input(key="opt_background_radius").value == background.radius_px
    threshold = ThresholdSettings()
    assert page.segmented_control(key="opt_threshold_mode").value == threshold.mode
    assert page.number_input(key="opt_lower_limit").value == threshold.lower_limit
    assert state["opt_calibration_filter"] == threshold.calibration_filter
    assert page.number_input(key="opt_bailout_max").value == BailoutSettings().max_spots

    # Tab 4 sidebar shows per-cell toggle
    go_tab(page, "cells")
    assert page.toggle(key="opt_cell_results").value == SegmentationSettings().enabled


def test_from_image_to_threshold_as_the_notebook(at_threshold, auto_spots):
    page = at_threshold
    assert page_config(page) == notebook_config()
    assert_same_spots(page, auto_spots)
    text = all_text(page)
    assert "Threshold used: 12.0 (automatic)." in text
    assert "601 spots found." in text
    assert held(page) == {"image", "channel", "background", "threshold"}
    # The summary of the settings in the sidebar.
    summary = [element.value for element in page.sidebar.caption]
    assert "Image: layout ZCYX, pixel size 65 nm, planes 200 nm apart." in summary
    assert any(line.startswith("Channel 2 (jim-exon)") for line in summary)


def test_the_image_information_is_read_from_the_file(page):
    choose_image(page)
    assert page.selectbox(key="opt_layout").value == "ZCYX"
    assert page.number_input(key="opt_voxel_yx").value == 65
    assert page.number_input(key="opt_voxel_z").value == 200
    assert "384 × 384 pixels · 16-bit (uint16)" in texts(page, "caption")
    assert page.selectbox(key="opt_channel").options == ["0", "1", "2"]


def test_the_steps_wait_for_their_run_button(page):
    choose_image(page)
    open_image(page)
    choose_channel(page)
    assert held(page) == {"image"}
    go_tab(page, "spots")
    assert any("Run spots & threshold" in message for message in texts(page, "info"))
    run_spots(page)
    assert held(page) == {"image", "channel", "background", "threshold"}


def test_the_background_runs_only_after_the_image_is_opened(page):
    choose_image(page)
    page.selectbox(key="opt_channel").set_value(FISH_CHANNEL).run()
    go_tab(page, "spots")
    page.button(key="opt_run_spots").click().run()
    assert any("Open the image first" in message for message in texts(page, "error"))
    assert held(page) == set()


def test_quick_run_with_defaults_runs_tabs_2_and_3_and_opens_spots(page, auto_spots):
    choose_image(page)
    open_image(page)
    choose_channel(page)
    page.button(key="opt_quick_run").click().run()
    assert_no_problem(page)
    assert page.segmented_control(key="opt_tab").value == "spots"
    assert held(page) == {"image", "channel", "background", "threshold", "dense", "clusters"}
    assert_same_spots(page, auto_spots)


def marks(page):
    """The class names of the hidden elements that tell the style sheet what has just happened."""
    bodies = [element.proto.body for element in page.get("html")
              if "bf-marks" in element.proto.body and "<style>" not in element.proto.body]
    assert len(bodies) == 2
    return {name for body in bodies for name in re.search(r'class="([^"]*)"', body).group(1).split()}


def test_the_marks_say_which_steps_are_finished_and_that_a_result_has_arrived(page):
    choose_image(page)
    assert marks(page) == {"bf-marks"}
    open_image(page)
    choose_channel(page)
    assert {mark for mark in marks(page) if mark.startswith("bf-done")} == {"bf-done-1"}
    page.button(key="opt_quick_run").click().run()
    found = marks(page)
    assert {mark for mark in found if mark.startswith("bf-done")} == {"bf-done-1", "bf-done-2", "bf-done-3"}
    assert found & {"bf-arrived-a", "bf-arrived-b"}
    assert found & {"bf-fwd-a", "bf-fwd-b"}


def manual_before_any_run(page):
    """Manual threshold chosen before spots & threshold has run, so the slider has no value yet."""
    choose_image(page)
    open_image(page)
    choose_channel(page)
    go_tab(page, "spots")
    page.segmented_control(key="opt_threshold_mode").set_value("manual").run()
    assert_no_problem(page)
    assert page.session_state["opt_manual_value"] is None
    assert page_config(page) is None
    go_tab(page, "image")


@pytest.mark.parametrize("key", ["opt_quick_run", "opt_sb_quick_run"])
def test_quick_run_in_manual_mode_before_the_slider_has_a_value(page, key):
    manual_before_any_run(page)
    page.button(key=key).click().run()
    assert_no_problem(page)
    assert page.segmented_control(key="opt_tab").value == "spots"
    assert page.slider(key="opt_manual_value").value == 12
    assert held(page) == {"image", "channel", "background", "threshold", "dense", "clusters"}
    assert_same_spots(page, detect_as_notebook(notebook_config({"mode": "manual", "value": 12})))


def test_quick_run_keeps_to_the_manual_spot_limit(at_threshold, monkeypatch):
    page = at_threshold
    monkeypatch.setattr(app_tools, "MANUAL_SPOT_LIMIT", 1000)
    page.segmented_control(key="opt_threshold_mode").set_value("manual").run()
    page.slider(key="opt_manual_value").set_value(5).run()
    page.number_input(key="opt_background_radius").set_value(6).run()
    assert "background" not in held(page)
    detections = []
    detect = steps.detect
    monkeypatch.setattr(steps, "detect", lambda *a, **kw: detections.append(1) or detect(*a, **kw))
    go_tab(page, "image")
    page.button(key="opt_quick_run").click().run()
    assert not page.exception
    assert not texts(page, "error")
    assert detections == []
    assert page.segmented_control(key="opt_tab").value == "spots"
    assert held(page) == {"image", "channel", "background"}
    assert any("too many to show" in message for message in texts(page, "warning"))


def test_quick_run_in_manual_mode_without_a_value_keeps_to_the_spot_limit(page, monkeypatch):
    monkeypatch.setattr(app_tools, "MANUAL_SPOT_LIMIT", 10)
    manual_before_any_run(page)
    page.button(key="opt_quick_run").click().run()
    assert not page.exception
    assert not texts(page, "error")
    assert page.segmented_control(key="opt_tab").value == "spots"
    assert held(page) == {"image", "channel", "background"}
    assert any("too many to show" in message for message in texts(page, "warning"))


def test_parameters_persist_across_tab_switches(page):
    choose_image(page)
    open_image(page)
    choose_channel(page)
    go_tab(page, "spots")
    page.number_input(key="opt_background_radius").set_value(9).run()
    go_tab(page, "clusters")
    page.number_input(key="opt_cluster_radius").set_value(500).run()
    go_tab(page, "image")
    go_tab(page, "spots")
    assert page.number_input(key="opt_background_radius").value == 9
    go_tab(page, "clusters")
    assert page.number_input(key="opt_cluster_radius").value == 500


# ---------------------------------------------------------------------------
# Threshold modes
# ---------------------------------------------------------------------------


def test_manual_threshold_through_the_slider(at_threshold):
    page = at_threshold
    page.segmented_control(key="opt_threshold_mode").set_value("manual").run()
    assert_no_problem(page)
    # The slider starts at the automatic value, and spots are found without a Run button.
    assert page.slider(key="opt_manual_value").value == 12
    assert "601 spots found." in all_text(page)
    page.slider(key="opt_manual_value").set_value(20).run()
    assert_no_problem(page)
    assert page_config(page) == notebook_config({"mode": "manual", "value": 20})
    assert_same_spots(page, detect_as_notebook(notebook_config({"mode": "manual", "value": 20})))
    text = all_text(page)
    assert "Threshold used: 20.0 (manual)." in text
    assert "The automatic threshold of this image would be 12.0." in text
    # The automatic value taken over as the manual one.
    page.button(key="opt_use_automatic").click().run()
    assert page.slider(key="opt_manual_value").value == 12
    assert "601 spots found." in all_text(page)


def profile_threshold(page):
    """The threshold lines drawn on the line profile and the words beside them."""
    for chart in page.get("plotly_chart"):
        spec = json.loads(chart.proto.spec)
        if any(trace.get("name") == "LoG value" for trace in spec["data"]):
            layout = spec["layout"]
            return (
                [shape["y0"] for shape in layout.get("shapes", [])],
                [note["text"] for note in layout.get("annotations", [])],
            )
    raise AssertionError("no line profile on the page")


def test_the_line_profile_shows_the_threshold_in_use(at_threshold):
    page = at_threshold
    assert profile_threshold(page) == ([12.0], ["Threshold 12"])
    page.segmented_control(key="opt_threshold_mode").set_value("manual").run()
    page.slider(key="opt_manual_value").set_value(20).run()
    assert_no_problem(page)
    assert profile_threshold(page) == ([20.0], ["Threshold 20"])


def test_a_far_too_low_manual_threshold_finds_no_spots(at_threshold, monkeypatch):
    page = at_threshold
    monkeypatch.setattr(app_tools, "MANUAL_SPOT_LIMIT", 1000)  # the crop has 720 candidates above 12
    page.segmented_control(key="opt_threshold_mode").set_value("manual").run()
    assert "601 spots found." in all_text(page)
    page.slider(key="opt_manual_value").set_value(5).run()
    assert not page.exception
    assert texts(page, "warning") == [
        "4,448 candidate spots are above a threshold of 5: too many to show. Raise the threshold."
    ]
    assert "threshold" not in held(page)
    assert "spots found" not in all_text(page)
    assert page.button(key="opt_use_automatic")
    page.slider(key="opt_manual_value").set_value(20).run()
    assert_no_problem(page)
    assert not texts(page, "warning")
    assert_same_spots(page, detect_as_notebook(notebook_config({"mode": "manual", "value": 20})))
    page.slider(key="opt_manual_value").set_value(5).run()
    page.button(key="opt_use_automatic").click().run()
    assert "601 spots found." in all_text(page)


def test_the_automatic_mode_has_no_limit(page, monkeypatch):
    monkeypatch.setattr(app_tools, "MANUAL_SPOT_LIMIT", 10)
    to_threshold(page)
    assert "601 spots found." in all_text(page)


def test_calibrated_mode_by_changing_the_mode_alone(at_threshold):
    page = at_threshold
    page.segmented_control(key="opt_threshold_mode").set_value("calibrated").run()
    # The calibration filter is needed, and is named in the package's words.
    assert any("calibration_filter" in message for message in texts(page, "error"))
    page.text_input(key="opt_calibration_filter").set_value("sypN").run()
    assert "threshold" not in held(page)
    run_spots(page)
    config = notebook_config({"mode": "calibrated", "calibration_filter": "sypN"})
    calibration = batch.calibrate_images(config, FISH_CHANNEL, io.list_images(TEST_DATA, "sypN", ".tif"))
    expected_config = calibration.with_threshold(config)
    assert page_config(page) == expected_config
    assert page_config(page).resolved.thresholds == {FISH_CHANNEL: pytest.approx(12.0)}
    assert_same_spots(page, detect_as_notebook(expected_config))
    text = all_text(page)
    assert "Threshold used: 12.0 (calibrated)." in text
    assert "Calibration" in text
    assert any("(calibration): automatic threshold 12" in line for line in texts(page, "caption"))


def test_lower_limit_and_bailout(at_threshold, monkeypatch):
    page = at_threshold
    page.number_input(key="opt_lower_limit").set_value(20.0).run()
    page.number_input(key="opt_bailout_max").set_value(100).run()
    assert "threshold" not in held(page)
    assert "background" in held(page)  # background is reused when only threshold settings change
    bg_calls = []
    with monkeypatch.context() as m:
        m.setattr(steps, "filter_image", lambda *a, **kw: bg_calls.append(1))
        run_spots(page)
    assert bg_calls == []  # background was NOT recomputed
    expected = notebook_config({"lower_limit": 20})
    expected = update_channel(expected, FISH_CHANNEL, {"bailout": {"enabled": True, "max_spots": 100}})
    assert page_config(page) == expected
    assert_same_spots(page, detect_as_notebook(expected))
    text = all_text(page)
    assert "it was raised to the lower limit of 20." in text
    assert any(message.startswith("The batch would skip this channel: bailout:") for message in texts(page, "warning"))


# ---------------------------------------------------------------------------
# A second channel
# ---------------------------------------------------------------------------


def test_a_second_channel(at_threshold):
    page = at_threshold
    page.number_input(key="opt_background_radius").set_value(7).run()
    run_spots(page)
    page.selectbox(key="opt_channel").set_value(1).run()
    assert held(page) == {"image"}  # only one channel in memory
    go_tab(page, "image")
    page.text_input(key="opt_channel_name").set_value("phalloidin").run()
    go_tab(page, "spots")
    page.number_input(key="opt_background_radius").set_value(5).run()
    run_spots(page)
    first = notebook_config(radius=7)
    second = notebook_config(channel_index=1, name="phalloidin")
    assert [channel.index for channel in page_config(page).channels] == [FISH_CHANNEL, 1]
    assert page_config(page).channel(FISH_CHANNEL) == first.channel(FISH_CHANNEL)
    assert page_config(page).channel(1) == second.channel(1)
    assert_same_spots(page, detect_as_notebook(second, channel_index=1))
    # Back to the first channel: the settings it was tuned with are shown again.
    page.selectbox(key="opt_channel").set_value(FISH_CHANNEL).run()
    assert page.number_input(key="opt_background_radius").value == 7
    go_tab(page, "image")
    assert page.text_input(key="opt_channel_name").value == NAME


def test_a_channel_only_looked_at_is_not_kept(at_threshold):
    page = at_threshold
    page.selectbox(key="opt_channel").set_value(0).run()
    page.selectbox(key="opt_channel").set_value(1).run()
    assert [channel.index for channel in page_config(page).channels] == [FISH_CHANNEL, 1]


# ---------------------------------------------------------------------------
# A changed value clears what follows
# ---------------------------------------------------------------------------

CHANGES = {
    "pixel size": ("image", "number_input", "opt_voxel_yx", 70.0, "background"),
    "distance between planes": ("image", "number_input", "opt_voxel_z", 250.0, "background"),
    "microscope type": ("spots", "selectbox", "opt_microscope_type", "widefield", "background"),
    "numerical aperture": ("spots", "number_input", "opt_na", 1.3, "background"),
    "refractive index": ("spots", "number_input", "opt_ri", 1.52, "background"),
    "excitation": ("image", "number_input", "opt_ex", 488, "background"),
    "emission": ("image", "number_input", "opt_em", 520, "background"),
    "channel": ("spots", "selectbox", "opt_channel", 1, "channel"),
    "background radius": ("spots", "number_input", "opt_background_radius", 8, "background"),
    "background method": ("spots", "segmented_control", "opt_background_method", "tophat", "background"),
    "threshold mode": ("spots", "segmented_control", "opt_threshold_mode", "calibrated", "threshold"),
    "lower limit": ("spots", "number_input", "opt_lower_limit", 15.0, "threshold"),
}
ORDER = ["image", "channel", "background", "threshold"]


@pytest.mark.parametrize("change", CHANGES)
def test_a_changed_value_clears_the_later_results(at_threshold, change):
    page = at_threshold
    tab, kind, key, value, first_cleared = CHANGES[change]
    go_tab(page, tab)
    getattr(page, kind)(key=key).set_value(value).run()
    assert not page.exception
    kept = set(ORDER[:ORDER.index(first_cleared)])
    assert held(page) == kept
    assert "spots found" not in all_text(page)


def test_names_and_per_cell_results_keep_the_results(at_threshold):
    page = at_threshold
    go_tab(page, "image")
    page.text_input(key="opt_channel_name").set_value("renamed").run()
    go_tab(page, "cells")
    page.toggle(key="opt_cell_results").set_value(True).run()
    assert held(page) == set(ORDER)
    assert page_config(page).channel(FISH_CHANNEL).name == "renamed"
    assert page_config(page).segmentation.enabled


def test_another_image_clears_every_result(at_threshold):
    page = at_threshold
    go_tab(page, "image")
    page.text_input(key="opt_filter").set_value("crop").run()
    assert held(page) == set(ORDER)  # the same image is still picked
    other = [name for name in page.selectbox(key="opt_image").options if not name.startswith(CROP_NAME)][0]
    page.selectbox(key="opt_image").set_value(other).run()
    assert held(page) == set()
    go_tab(page, "spots")
    assert "spots found" not in all_text(page)


def test_the_same_file_saved_again_clears_every_result(dialog, tmp_path):
    shutil.copy(CROP, tmp_path / CROP.name)
    page = AppTest.from_file(str(PAGE), default_timeout=120).run()
    choose_image(page, folder=tmp_path)
    open_image(page)
    choose_channel(page)
    run_spots(page)
    path = tmp_path / CROP.name
    path.write_bytes(path.read_bytes())
    stat = path.stat()
    import os
    os.utime(path, ns=(stat.st_atime_ns, stat.st_mtime_ns + 5_000_000_000))
    page.run()
    assert held(page) == set()


def test_a_changed_layout_clears_every_result(dialog, tmp_path):
    """A file without its own layout or pixel sizes: both are entered, never assumed."""
    data = tifffile.imread(CROP)
    tifffile.imwrite(tmp_path / "plain.tif", data, metadata={}, photometric="minisblack")
    page = AppTest.from_file(str(PAGE), default_timeout=120).run()
    choose_image(page, folder=tmp_path, name_filter="")
    assert page.selectbox(key="opt_layout").value is None
    assert page.number_input(key="opt_voxel_yx").value is None
    assert page.number_input(key="opt_voxel_z").value is None
    assert page.selectbox(key="opt_layout").options == ["ZCYX (11 planes, 3 channels)", "CZYX (3 planes, 11 channels)"]
    page.selectbox(key="opt_layout").select_index(0).run()
    page.number_input(key="opt_voxel_yx").set_value(65.0).run()
    open_image(page)
    page.selectbox(key="opt_channel").set_value(FISH_CHANNEL).run()
    # The distance between planes is missing: the settings are refused in the package's words.
    assert any("voxel_size_nm.z" in message for message in texts(page, "error"))
    go_tab(page, "spots", check=False)
    page.button(key="opt_run_spots").click().run()
    assert "background" not in held(page)
    go_tab(page, "image", check=False)
    page.number_input(key="opt_voxel_z").set_value(200.0).run()
    run_spots(page)
    assert "601 spots found." in all_text(page)
    go_tab(page, "image")
    page.selectbox(key="opt_layout").select_index(1).run()
    assert held(page) == set()


# ---------------------------------------------------------------------------
# Problems
# ---------------------------------------------------------------------------


def test_a_refused_value_shows_its_plain_message(at_threshold):
    page = at_threshold
    go_tab(page, "image")
    page.number_input(key="opt_voxel_yx").set_value(0.0).run()
    errors = texts(page, "error")
    assert errors and all(message.startswith("Problem: ") for message in errors)
    assert any("voxel_size_nm.yx" in message for message in errors)
    go_tab(page, "spots", check=False)
    page.button(key="opt_run_spots").click().run()
    assert not page.exception
    assert "background" not in held(page)
    assert page_config(page) is None
    assert "Traceback" not in all_text(page)


def test_a_problem_while_running_keeps_no_result(at_threshold, monkeypatch):
    page = at_threshold

    def refuses(*args, **kwargs):
        raise ValueError("The radius cannot be used with this image.")

    monkeypatch.setattr(steps, "filter_image", refuses)
    page.number_input(key="opt_background_radius").set_value(6).run()
    page.button(key="opt_run_spots").click().run()
    assert not page.exception
    assert "Problem: ValueError: The radius cannot be used with this image." in texts(page, "error")
    assert held(page) == {"image", "channel"}


def test_a_folder_that_does_not_exist(page, tmp_path):
    page.text_input(key="opt_folder").set_value(f"  '{tmp_path / 'missing'}' ").run()
    assert not page.exception
    assert texts(page, "error") == [f"The folder `{tmp_path / 'missing'}` was not found."]


def test_a_folder_without_matching_images(page):
    choose_image(page, name_filter="no such image")
    assert texts(page, "warning") == [
        "No image in this folder has a name that matches. 2 images in this folder end in .tif, "
        "but none has `no such image` in its name: check the filter."
    ]


def test_a_folder_of_tiff_files_says_which_ending_to_choose(page, tmp_path):
    folder = tmp_path / "tiff images"
    folder.mkdir()
    for name in ("a.tiff", "b.tiff"):
        shutil.copy(CROP, folder / name)
    choose_image(page, folder=folder, name_filter="")
    assert texts(page, "warning") == [
        "No image in this folder has a name that matches. "
        "2 images in this folder end in .tiff: choose the ending .tiff instead."
    ]


def test_an_empty_folder_gives_no_hint(page, tmp_path):
    choose_image(page, folder=tmp_path, name_filter="")
    assert "No image in this folder has a name that matches." in texts(page, "warning")


def test_a_typed_folder_is_kept_with_the_image_folders(page, tmp_path):
    choose_image(page)
    assert app_tools.recent_folders(kind="images") == [TEST_DATA.resolve()]
    assert app_tools.recent_folders(kind="runs") == []
    # Redrawing the page does not record the folder again.
    files = app_tools._recent_folders_file()
    before = files.stat().st_mtime_ns
    page.run()
    assert files.stat().st_mtime_ns == before
    # A folder that does not exist is not kept.
    page.text_input(key="opt_folder").set_value(str(tmp_path / "missing")).run()
    assert app_tools.recent_folders(kind="images") == [TEST_DATA.resolve()]


# ---------------------------------------------------------------------------
# The folder dialog
# ---------------------------------------------------------------------------


def test_browse_opens_in_app_picker_and_system_dialog_fallback(page, dialog, tmp_path, monkeypatch):
    from bigfish_pypeline import runs

    monkeypatch.setenv(runs.HOME_VARIABLE, str(tmp_path / "home"))
    dialog.folder = TEST_DATA
    page.button(key="opt_folder_browse").click().run()
    assert not page.exception
    assert page.button(key="_picker_select")
    # Secondary system dialog fallback still works
    page.button(key="_picker_system_dialog").click().run()
    assert dialog.calls == [str(Path.home().resolve())]
    assert page.text_input(key="opt_folder").value == str(TEST_DATA)
    assert page.selectbox(key="opt_image").options


def test_in_app_picker_selects_and_records_folder(page, tmp_path, monkeypatch):
    from bigfish_pypeline import runs

    home = tmp_path / "home"
    monkeypatch.setenv(runs.HOME_VARIABLE, str(home))
    page.text_input(key="opt_folder").set_value(str(TEST_DATA)).run()
    page.button(key="opt_folder_browse").click().run()
    page.button(key="_picker_select").click().run()
    assert not page.exception
    assert Path(page.text_input(key="opt_folder").value).resolve() == TEST_DATA.resolve()
    assert TEST_DATA.resolve() in app_tools.recent_folders()


def test_a_cancelled_system_dialog_keeps_the_box(page, dialog, tmp_path, monkeypatch):
    from bigfish_pypeline import runs

    monkeypatch.setenv(runs.HOME_VARIABLE, str(tmp_path / "home"))
    page.text_input(key="opt_folder").set_value(str(TEST_DATA)).run()
    page.button(key="opt_folder_browse").click().run()
    page.button(key="_picker_system_dialog").click().run()
    assert dialog.calls == [str(TEST_DATA.resolve())]
    assert page.text_input(key="opt_folder").value == str(TEST_DATA)


def test_without_system_dialog_in_app_browse_still_works(monkeypatch):
    def never(*args, **kwargs):
        raise AssertionError("the system folder dialog was opened")

    monkeypatch.setattr(app_tools, "choose_folder", never)
    monkeypatch.setattr(app_tools, "folder_dialog_available", lambda: False)
    page = AppTest.from_file(str(PAGE), default_timeout=120).run()
    assert not page.exception
    assert "Browse" in [button.label for button in page.button]
    page.button(key="opt_folder_browse").click().run()
    assert "_picker_system_dialog" not in [button.key for button in page.button]
    assert page.text_input(key="opt_folder")
    choose_image(page)
    assert page.selectbox(key="opt_image").value == CROP.name
