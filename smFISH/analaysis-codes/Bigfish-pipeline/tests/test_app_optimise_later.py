"""Tests for the second half of the Optimise page: dense regions to measurements, further
channels, segmentation, cell assignment, saving and "Send to Batch", with Streamlit's AppTest
on the crops of the test kit. The folder dialog is never opened, and Cellpose is a stand-in
except in the tests marked `cellpose`."""

import sys
from pathlib import Path

import numpy as np
import pytest
import tifffile
import streamlit as st
from streamlit.testing.v1 import AppTest

from bigfish_pypeline import app_tools, batch, runs, segmentation, steps
from bigfish_pypeline.config import (
    CellposeSettings, ClusterSettings, DecompositionSettings, MeasurementSettings, OutputSettings,
    SegmentationSettings, batch_settings, load_config, new_config, update_channel, update_config,
)
from conftest import CROP_NAME, FISH_CHANNEL, TEST_DATA
from test_save_image import CULTURE, CULTURE_NAME, assert_same_results

sys.path.insert(0, str(Path(__file__).parent))
from cellpose_standin import StandInModel  # noqa: E402

pytestmark = pytest.mark.usefixtures("keep_main_module")

PAGE = Path(__file__).resolve().parents[1] / "app" / "app_pages" / "optimise.py"
CROP = TEST_DATA / f"{CROP_NAME}.tif"
MICROSCOPE = {"type": "confocal", "NA": 1.45, "RI": 1.45}
LATER = ["dense", "clusters", "segmentation", "assign"]


@pytest.fixture(autouse=True)
def program_home(tmp_path_factory, monkeypatch):
    """The program's folder, where recent folders are kept, apart from the test's own folder."""
    folder = tmp_path_factory.mktemp("program_home")
    monkeypatch.setenv(runs.HOME_VARIABLE, str(folder))
    return folder


@pytest.fixture(autouse=True)
def no_dialog(monkeypatch):
    def never(*args, **kwargs):
        raise AssertionError("the folder dialog was opened")

    monkeypatch.setattr(app_tools, "choose_folder", never)
    monkeypatch.setattr(app_tools, "folder_dialog_available", lambda: False)


@pytest.fixture
def cellpose_loads(monkeypatch):
    """Cellpose replaced by a stand-in that finds three cells; the list records each model load."""
    loads = []

    def load_model(name, device, threads=None):
        loads.append((name, device))
        return StandInModel(n_cells=3)

    monkeypatch.setattr(segmentation, "choose_device", lambda setting: ("cpu", "Cellpose runs on the CPU.", []))
    monkeypatch.setattr(segmentation, "load_cellpose_model", load_model)
    return loads


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def texts(page, kind):
    return [element.value for element in getattr(page, kind)]


def all_text(page):
    metrics = [f"{m.label}: {m.value}" for m in page.metric]
    return "\n".join(
        texts(page, "markdown")
        + texts(page, "caption")
        + texts(page, "info")
        + texts(page, "error")
        + texts(page, "warning")
        + texts(page, "success")
        + metrics
    )


def assert_no_problem(page):
    assert not page.exception, page.exception
    assert not texts(page, "error"), texts(page, "error")


def held(page):
    return set(page.session_state["opt_step_results"])


def result(page, step):
    return page.session_state["opt_step_results"][step][1]


def new_page():
    return AppTest.from_file(str(PAGE), default_timeout=300).run()


def go_tab(page, tab, check=True):
    if page.segmented_control(key="opt_tab").value != tab:
        page.segmented_control(key="opt_tab").set_value(tab).run()
    if check:
        assert_no_problem(page)


def open_crop(page, name=CROP_NAME, channel=FISH_CHANNEL, channel_name="jim-exon"):
    go_tab(page, "image")
    page.text_input(key="opt_folder").set_value(str(TEST_DATA)).run()
    page.text_input(key="opt_filter").set_value(name).run()
    page.button(key="opt_open_image").click().run()
    page.selectbox(key="opt_channel").set_value(channel).run()
    page.text_input(key="opt_channel_name").set_value(channel_name).run()
    assert_no_problem(page)


def run(page, *steps_to_run):
    tab_for_button = {
        "spots": ("spots", "opt_run_spots"),
        "clusters": ("clusters", "opt_run_clusters"),
        "cells": ("cells", "opt_run_cells"),
    }
    for step in steps_to_run:
        if step in ("background", "threshold"):
            tab, key = "spots", "opt_run_spots"
        elif step in ("dense", "clusters"):
            tab, key = "clusters", "opt_run_clusters"
        elif step in ("segmentation", "assign"):
            tab, key = "cells", "opt_run_cells"
        else:
            tab, key = tab_for_button[step]
        go_tab(page, tab)
        page.button(key=key).click().run()
        assert_no_problem(page)


def use_label_files(page):
    go_tab(page, "cells")
    page.toggle(key="opt_cell_results").set_value(True).run()
    page.segmented_control(key="opt_seg_source").set_value("label_files").run()
    page.text_input(key="opt_label_folder").set_value(str(TEST_DATA)).run()
    assert_no_problem(page)


def set_kit_values(page):
    """The values of the test kit's settings (`sypN_DAPI_Phal_jim-exon_crop_config.yaml`)."""
    go_tab(page, "spots")
    page.segmented_control(key="opt_background_method").set_value("tophat").run()
    go_tab(page, "clusters")
    page.number_input(key="opt_cluster_radius").set_value(600).run()
    page.number_input(key="opt_cluster_min").set_value(12).run()
    use_label_files(page)


def to_the_end(page, manual=None):
    go_tab(page, "spots")
    if manual is None:
        run(page, "spots")
    else:
        run(page, "spots")
        page.segmented_control(key="opt_threshold_mode").set_value("manual").run()
        page.slider(key="opt_manual_value").set_value(manual).run()
        assert_no_problem(page)
    run(page, "clusters")
    if page.session_state["opt_cell_results"]:
        run(page, "cells")


def notebook_settings(channel=None, segmentation_values=None, cell_results=True, output_folder=""):
    """The settings the notebook's steps 4 to 12 give for these values, cell by cell."""
    channel = {"index": FISH_CHANNEL, "name": "jim-exon", "ex": 570, "em": 610, "assay_type": "smFISH",
               **(channel or {})}
    changes = {key: channel.pop(key) for key in list(channel)
               if key in ("background", "threshold", "bailout", "decomposition", "subpixel", "clusters",
                          "measurements")}
    config = new_config("ZCYX", {"yx": 65, "z": 200}, [channel], cell_results, MICROSCOPE)
    for group in (("background",), ("threshold", "bailout"), ("decomposition", "subpixel"),
                  ("clusters", "measurements")):
        part = {name: changes[name] for name in group if name in changes}
        if part:
            config = update_channel(config, channel["index"], part)
    config = update_config(config, {"segmentation": {"enabled": cell_results, **(segmentation_values or {})}})
    return update_config(config, {"run": {"output_folder": output_folder}, "outputs": OutputSettings().model_dump()})


KIT_CHANNEL = {
    "background": {"method": "tophat", "radius_px": 5},
    "threshold": {"mode": "manual", "value": 18, "lower_limit": None, "calibration_filter": ""},
    "bailout": {"enabled": False, "max_spots": None},
    "decomposition": {"enabled": True, "alpha": 0.5, "beta": 1},
    "subpixel": {"enabled": False},
    "clusters": {"enabled": True, "radius_nm": 600, "min_spots": 12},
    "measurements": {"snr": False, "intensity": False},
}
KIT_SEGMENTATION = {"source": "label_files", "label_folder": str(TEST_DATA)}


def run_folder_of(root):
    folders = [path for path in Path(root).iterdir() if path.is_dir()]
    assert len(folders) == 1, folders
    return folders[0]


# ---------------------------------------------------------------------------
# The tissue crop with its label file, as the notebook
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def kit_page(tmp_path_factory):
    """The tissue crop taken to the end of the page with the kit's values, its results saved and
    its settings saved in a folder."""
    base = tmp_path_factory.mktemp("kit_page")
    main = sys.modules["__main__"]
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(app_tools, "folder_dialog_available", lambda: False)
        patch.setenv(runs.HOME_VARIABLE, str(base / "program_home"))
        page = new_page()
        open_crop(page)
        set_kit_values(page)
        to_the_end(page, manual=18)
        go_tab(page, "save")
        page.text_input(key="opt_output_folder").set_value(str(base / "page")).run()
        page.button(key="opt_save_results").click().run()
        assert_no_problem(page)
        page.text_input(key="opt_settings_folder").set_value(str(base / "settings")).run()
        (base / "settings").mkdir()
        page.button(key="opt_save_settings").click().run()
        assert_no_problem(page)
    sys.modules["__main__"] = main
    return page, base


def test_the_kit_settings_equal_the_notebooks(kit_page):
    page, base = kit_page
    expected = notebook_settings(KIT_CHANNEL, KIT_SEGMENTATION, output_folder=str(base / "page"))
    assert page.session_state["opt_config"] == expected


def test_the_saved_settings_file_is_the_notebooks(kit_page):
    page, base = kit_page
    config = notebook_settings(KIT_CHANNEL, KIT_SEGMENTATION, output_folder=str(base / "page"))
    expected = batch_settings(config, input_folder=TEST_DATA, filter=CROP_NAME, output_folder=str(base / "page"),
                              extension=".tif")
    saved = load_config(base / "settings" / "batch-settings.yaml")
    assert saved == expected
    assert saved.run.input.folder == str(TEST_DATA)


def test_the_saved_results_equal_the_notebooks(kit_page, tmp_path):
    page, base = kit_page
    config = notebook_settings(KIT_CHANNEL, KIT_SEGMENTATION, output_folder=str(tmp_path))
    saved = batch.save_image_results(config, CROP)
    assert saved.status == "finished", saved.message
    page_folder = run_folder_of(base / "page")
    assert_same_results(page_folder, saved.run_folder, same_output_folder=False)
    assert f"Results saved in {page_folder}" in all_text(page)


def test_the_kit_page_shows_each_step(kit_page):
    page, _ = kit_page
    go_tab(page, "spots")
    assert "Threshold used: 18.0 (manual)." in all_text(page)
    go_tab(page, "clusters")
    assert "Detected spots:" in all_text(page)
    go_tab(page, "cells")
    assert "44 cells in the label file." in all_text(page)
    assert held(page) >= {"image", "channel", "background", "threshold", "dense", "clusters", "segmentation",
                          "assign"}
    tables = result(page, "assign")["tables"]
    assert len(tables["cells"]) == 44
    assert "**Cells** (44 rows)" in texts(page, "markdown")


# ---------------------------------------------------------------------------
# The sidebar
# ---------------------------------------------------------------------------


def test_the_later_settings_start_at_the_pipelines_defaults():
    page = new_page()
    go_tab(page, "cells")
    page.toggle(key="opt_cell_results").set_value(True).run()
    state = page.session_state
    decomposition, clusters, measurements = DecompositionSettings(), ClusterSettings(), MeasurementSettings()
    assert (state["opt_alpha"], state["opt_beta"]) == (decomposition.alpha, decomposition.beta)
    assert (state["opt_cluster_radius"], state["opt_cluster_min"]) == (clusters.radius_nm, clusters.min_spots)
    assert (state["opt_snr"], state["opt_intensity"]) == (measurements.snr, measurements.intensity)
    assert state["opt_decomposition_on"] and state["opt_clusters_on"]  # smFISH's choice
    defaults, cellpose = SegmentationSettings(), CellposeSettings()
    assert page.segmented_control(key="opt_seg_source").value == defaults.source
    assert state["opt_seg_channel"] == defaults.channel
    assert page.selectbox(key="opt_seg_channel_waiting").disabled
    assert page.number_input(key="opt_cp_flow").value == cellpose.flow_threshold
    assert page.number_input(key="opt_cp_max_fraction").value == cellpose.max_size_fraction
    assert page.number_input(key="opt_cp_diameter").value is None
    assert page.toggle(key="opt_drop_border").value == defaults.drop_border_cells
    go_tab(page, "save")
    outputs = OutputSettings()
    assert page.selectbox(key="opt_qc_final").value == outputs.qc.final
    assert page.toggle(key="opt_out_labels").value == outputs.label_images


def test_the_cell_channel_is_chosen_as_the_fish_channel_is():
    page = new_page()
    open_crop(page)
    fish_options = page.selectbox(key="opt_channel").options
    go_tab(page, "cells")
    # A channel the image does not have is put back to the first one before it is shown.
    page.session_state["opt_seg_channel"] = 9
    page.toggle(key="opt_cell_results").set_value(True).run()
    assert_no_problem(page)
    cell_channel = page.selectbox(key="opt_seg_channel")
    assert cell_channel.options == fish_options
    assert cell_channel.value == 0
    cell_channel.set_value(1).run()
    assert_no_problem(page)
    assert page.session_state["opt_seg_channel"] == 1
    assert page.session_state["opt_config"].segmentation.channel == 1


def test_the_assay_type_sets_both_switches_which_can_then_change():
    page = new_page()
    page.segmented_control(key="opt_assay_type").set_value("amplified").run()
    go_tab(page, "clusters")
    assert not page.toggle(key="opt_decomposition_on").value
    assert not page.toggle(key="opt_clusters_on").value
    page.toggle(key="opt_clusters_on").set_value(True).run()
    assert page.toggle(key="opt_clusters_on").value
    go_tab(page, "image")
    page.segmented_control(key="opt_assay_type").set_value("smFISH").run()
    go_tab(page, "clusters")
    assert page.toggle(key="opt_decomposition_on").value and page.toggle(key="opt_clusters_on").value


def test_changing_cluster_radius_reuses_cached_dense_result(cellpose_loads):
    page = new_page()
    open_crop(page)
    run(page, "spots", "clusters")
    dense_calls = []
    orig_decompose = steps.decompose
    try:
        steps.decompose = lambda *a, **kw: dense_calls.append(1) or orig_decompose(*a, **kw)
        page.number_input(key="opt_cluster_radius").set_value(700).run()
        assert "dense" in held(page)
        assert "clusters" not in held(page)
        run(page, "clusters")
        assert dense_calls == []
    finally:
        steps.decompose = orig_decompose


def test_segmentation_before_clusters_shows_qc_and_assigns_later(cellpose_loads):
    page = new_page()
    open_crop(page)
    go_tab(page, "cells")
    page.toggle(key="opt_cell_results").set_value(True).run()
    run(page, "cells")
    assert "segmentation" in held(page)
    assert "assign" not in held(page)
    assert "Cellpose found 3 cells." in all_text(page)
    assert any("once **3. Dense & clusters** has run" in msg for msg in texts(page, "info"))
    run(page, "spots", "clusters", "cells")
    assert "assign" in held(page)
    assert "Spots in cells: " in all_text(page)


# ---------------------------------------------------------------------------
# What clears what
# ---------------------------------------------------------------------------


@pytest.fixture
def at_the_end(cellpose_loads):
    page = new_page()
    open_crop(page)
    use_label_files(page)
    to_the_end(page)
    assert held(page) >= set(LATER)
    return page


@pytest.mark.parametrize("tab, kind, key, value, cleared", [
    ("image", "segmented_control", "opt_assay_type", "amplified", {"dense", "clusters", "assign"}),
    ("clusters", "toggle", "opt_decomposition_on", False, {"dense", "clusters", "assign"}),
    ("clusters", "toggle", "opt_subpixel_on", True, {"dense", "clusters", "assign"}),
    ("clusters", "number_input", "opt_alpha", 0.7, {"dense", "clusters", "assign"}),
    ("clusters", "toggle", "opt_clusters_on", False, {"clusters", "assign"}),
    ("clusters", "number_input", "opt_cluster_radius", 700, {"clusters", "assign"}),
    ("clusters", "toggle", "opt_snr", True, {"clusters", "assign"}),
    ("cells", "toggle", "opt_drop_border", True, {"assign"}),
])
def test_a_changed_value_clears_what_was_made_with_the_old_one(at_the_end, tab, kind, key, value, cleared):
    page = at_the_end
    go_tab(page, tab)
    getattr(page, kind)(key=key).set_value(value).run()
    assert not page.exception
    assert held(page) & set(LATER) == set(LATER) - cleared


def test_another_channel_keeps_the_cells(at_the_end):
    page = at_the_end
    page.selectbox(key="opt_channel").set_value(1).run()
    assert held(page) == {"image", "segmentation"}


def test_another_image_clears_the_cells(at_the_end):
    page = at_the_end
    go_tab(page, "image")
    page.text_input(key="opt_filter").set_value("crop").run()
    other = [name for name in page.selectbox(key="opt_image").options if not name.startswith(CROP_NAME)][0]
    page.selectbox(key="opt_image").set_value(other).run()
    assert held(page) == set()


def test_a_changed_label_folder_clears_the_cells(at_the_end, tmp_path):
    page = at_the_end
    go_tab(page, "cells")
    page.text_input(key="opt_label_folder").set_value(str(tmp_path)).run()
    assert "segmentation" not in held(page) and "assign" not in held(page)
    page.button(key="opt_run_cells").click().run()
    assert any(message.startswith("Problem: ") for message in texts(page, "error"))
    assert "segmentation" not in held(page)


# ---------------------------------------------------------------------------
# Cells off, a refused value
# ---------------------------------------------------------------------------


def test_without_cell_results_there_is_no_segmentation_or_assignment():
    page = new_page()
    open_crop(page)
    to_the_end(page)
    go_tab(page, "cells")
    keys = [button.key for button in page.button]
    assert "opt_run_cells" not in keys
    assert page.button(key="opt_enable_cells")
    go_tab(page, "spots")
    assert "601 spots found." in all_text(page)
    go_tab(page, "clusters")
    assert "Detected spots: 601" in all_text(page)
    assert "After decomposition: 868" in all_text(page)
    tables = result(page, "clusters")["tables"]
    assert tables["cells"] is None and len(tables["spots"]) == 868


def test_label_files_without_a_folder_are_refused_plainly():
    page = new_page()
    open_crop(page)
    go_tab(page, "cells")
    page.toggle(key="opt_cell_results").set_value(True).run()
    page.segmented_control(key="opt_seg_source").set_value("label_files").run()
    errors = texts(page, "error")
    assert errors and all(message.startswith("Problem: ") for message in errors)
    assert any("label_folder" in message for message in errors)
    go_tab(page, "spots", check=False)
    page.button(key="opt_run_spots").click().run()
    assert "background" not in held(page)


def test_a_step_run_too_early_names_the_step_before():
    page = new_page()
    open_crop(page)
    go_tab(page, "clusters")
    page.button(key="opt_run_clusters").click().run()
    assert any("has not been run with the settings now shown" in message for message in texts(page, "error"))


def test_dense_and_clusters_without_a_channel_or_image_are_refused_plainly():
    page = new_page()
    go_tab(page, "clusters")
    page.button(key="opt_run_clusters").click().run()
    assert not page.exception
    assert texts(page, "error") == ["Choose the FISH channel first."]
    go_tab(page, "image")
    page.text_input(key="opt_folder").set_value(str(TEST_DATA)).run()
    page.text_input(key="opt_filter").set_value(CROP_NAME).run()
    page.selectbox(key="opt_channel").set_value(FISH_CHANNEL).run()
    go_tab(page, "clusters")
    page.button(key="opt_run_clusters").click().run()
    assert not page.exception
    assert texts(page, "error") == ["Open the image first (**1. Image & channel**)."]
    assert held(page) == set()


def test_segmentation_without_a_fish_channel_is_refused_plainly(cellpose_loads):
    page = new_page()
    go_tab(page, "image")
    page.text_input(key="opt_folder").set_value(str(TEST_DATA)).run()
    page.text_input(key="opt_filter").set_value(CROP_NAME).run()
    page.button(key="opt_open_image").click().run()
    assert page.session_state["opt_channel"] is None
    go_tab(page, "cells")
    page.toggle(key="opt_cell_results").set_value(True).run()
    page.button(key="opt_run_cells").click().run()
    assert not page.exception
    assert texts(page, "error") == ["Choose the FISH channel first."]
    assert held(page) == {"image"}


def test_segmentation_in_manual_mode_before_the_slider_has_a_value(cellpose_loads):
    page = new_page()
    open_crop(page)
    go_tab(page, "spots")
    page.segmented_control(key="opt_threshold_mode").set_value("manual").run()
    assert page.session_state["opt_manual_value"] is None
    go_tab(page, "cells")
    page.toggle(key="opt_cell_results").set_value(True).run()
    run(page, "cells")
    assert "segmentation" in held(page)
    assert "Cellpose found 3 cells." in all_text(page)
    calls = len(page.session_state["opt_cellpose"].model.calls)
    # The slider gets its value: the cells found stay current.
    run(page, "spots")
    assert page.session_state["opt_manual_value"] is not None
    assert "segmentation" in held(page)
    run(page, "clusters", "cells")
    assert "Cellpose found 3 cells." in all_text(page)
    assert len(page.session_state["opt_cellpose"].model.calls) == calls
    assert len(cellpose_loads) == 1
    assert "assign" in held(page)


# ---------------------------------------------------------------------------
# Cellpose: the model is loaded once
# ---------------------------------------------------------------------------


def test_the_cellpose_model_is_loaded_once(cellpose_loads):
    page = new_page()
    open_crop(page)
    go_tab(page, "cells")
    page.toggle(key="opt_cell_results").set_value(True).run()
    run(page, "cells")
    assert "Cellpose found 3 cells." in all_text(page)
    page.number_input(key="opt_cp_diameter").set_value(40.0).run()
    assert "segmentation" not in held(page)
    run(page, "cells")
    page.selectbox(key="opt_seg_channel").set_value(1).run()
    run(page, "cells")
    assert len(cellpose_loads) == 1
    # Another device loads it again.
    page.selectbox(key="opt_device").set_value("cpu").run()
    run(page, "cells")
    assert len(cellpose_loads) == 2


def test_saving_uses_the_cells_found_on_the_page(cellpose_loads, tmp_path):
    page = new_page()
    open_crop(page)
    go_tab(page, "cells")
    page.toggle(key="opt_cell_results").set_value(True).run()
    to_the_end(page)
    calls = len(page.session_state["opt_cellpose"].model.calls)
    go_tab(page, "save")
    page.text_input(key="opt_output_folder").set_value(str(tmp_path)).run()
    page.button(key="opt_save_results").click().run()
    assert_no_problem(page)
    assert len(page.session_state["opt_cellpose"].model.calls) == calls  # Cellpose not run again
    assert len(cellpose_loads) == 1
    folder = run_folder_of(tmp_path)
    labels = next(folder.rglob(f"{CROP_NAME}_seglabels.tif"))
    np.testing.assert_array_equal(tifffile.imread(labels), result(page, "segmentation")["masks"])


# ---------------------------------------------------------------------------
# Further channels
# ---------------------------------------------------------------------------


def test_channels_are_listed_kept_and_removed():
    page = new_page()
    open_crop(page)
    to_the_end(page)
    go_tab(page, "image")
    page.selectbox(key="opt_channel").set_value(1).run()
    page.text_input(key="opt_channel_name").set_value("phalloidin").run()
    page.segmented_control(key="opt_assay_type").set_value("amplified").run()
    run(page, "spots", "clusters")
    config = page.session_state["opt_config"]
    assert [channel.index for channel in config.channels] == [FISH_CHANNEL, 1]
    assert not config.channel(1).decomposition.enabled and config.channel(FISH_CHANNEL).decomposition.enabled
    go_tab(page, "save")
    assert "**2 FISH channels in the settings: channels 2 (jim-exon) and 1 (phalloidin).**" in texts(page, "markdown")
    # The tables of channel 2 are kept for showing; its images are not.
    assert [expander.label for expander in page.expander if expander.label.startswith("Channel 2")] == [
        "Channel 2 (jim-exon): 868 spots"]
    assert held(page) & {"channel"} and result(page, "channel").shape[0] == 11
    # Back to channel 2: its own assay type and switches come back.
    go_tab(page, "image")
    page.selectbox(key="opt_channel").set_value(FISH_CHANNEL).run()
    assert page.segmented_control(key="opt_assay_type").value == "smFISH"
    go_tab(page, "clusters")
    assert page.toggle(key="opt_decomposition_on").value
    page.selectbox(key="opt_channel").set_value(1).run()
    go_tab(page, "image")
    assert page.segmented_control(key="opt_assay_type").value == "amplified"
    # Removing channel 2.
    go_tab(page, "save")
    page.button(key=f"opt_remove_{FISH_CHANNEL}").click().run()
    assert_no_problem(page)
    assert [channel.index for channel in page.session_state["opt_config"].channels] == [1]
    assert f"opt_remove_{FISH_CHANNEL}" not in [button.key for button in page.button]


def test_the_channel_shown_cannot_be_removed():
    page = new_page()
    open_crop(page)
    run(page, "spots")
    page.selectbox(key="opt_channel").set_value(1).run()
    run(page, "spots")
    assert [channel.index for channel in page.session_state["opt_config"].channels] == [FISH_CHANNEL, 1]
    go_tab(page, "save")
    keys = [button.key for button in page.button]
    assert f"opt_remove_{FISH_CHANNEL}" in keys and f"opt_sb_remove_{FISH_CHANNEL}" in keys
    assert "opt_remove_1" not in keys and "opt_sb_remove_1" not in keys


# ---------------------------------------------------------------------------
# Send to Batch
# ---------------------------------------------------------------------------


def test_send_to_batch_leaves_the_settings_and_the_images(monkeypatch):
    went_to = []
    monkeypatch.setattr(st, "switch_page", went_to.append)
    page = new_page()
    open_crop(page)
    go_tab(page, "spots")
    page.segmented_control(key="opt_threshold_mode").set_value("calibrated").run()
    page.text_input(key="opt_calibration_filter").set_value("sypN").run()
    run(page, "spots")
    go_tab(page, "save")
    page.button(key="opt_send_to_batch").click().run()
    assert not page.exception
    assert went_to == ["app_pages/batch.py"]
    sent = page.session_state[app_tools.SEND_TO_BATCH_KEY]
    assert set(sent) == {"config", "source", "folder", "filter", "extension", "image"}
    assert sent["config"] == page.session_state["opt_config"]
    assert sent["config"].resolved.thresholds == {FISH_CHANNEL: pytest.approx(12.0)}
    assert sent["source"] == "local"
    assert sent["folder"] == str(TEST_DATA)
    assert sent["filter"] == CROP_NAME
    assert sent["extension"] == ".tif"
    assert sent["image"] == str(CROP)


def test_the_settings_can_be_downloaded():
    page = new_page()
    open_crop(page)
    go_tab(page, "save")
    assert "Download YAML" in [element.label for element in page.get("download_button")]


# ---------------------------------------------------------------------------
# The cultured-cell crop with the real Cellpose model
# ---------------------------------------------------------------------------


@pytest.mark.cellpose
def test_culture_with_cellpose_equals_the_notebook(tmp_path):
    page = new_page()
    open_crop(page, name=CULTURE_NAME, channel=2, channel_name="exon-Q570")
    go_tab(page, "cells")
    page.toggle(key="opt_cell_results").set_value(True).run()
    page.selectbox(key="opt_seg_channel").set_value(1).run()
    page.number_input(key="opt_z_first").set_value(12).run()
    page.number_input(key="opt_z_last").set_value(30).run()
    to_the_end(page)
    assert f"Cellpose found {result(page, 'segmentation')['n_cells']} cells." in all_text(page)
    go_tab(page, "save")
    page.text_input(key="opt_output_folder").set_value(str(tmp_path / "page")).run()
    page.button(key="opt_save_results").click().run()
    assert_no_problem(page)
    segmentation_values = {"source": "cellpose", "channel": 1, "z_planes": {"first": 12, "last": 30}}
    expected = notebook_settings({"name": "exon-Q570"}, segmentation_values, output_folder=str(tmp_path / "page"))
    assert page.session_state["opt_config"] == expected
    reference = batch.save_image_results(
        update_config(expected, {"run": {"output_folder": str(tmp_path / "notebook")}}), CULTURE,
    )
    assert reference.status == "finished", reference.message
    assert_same_results(run_folder_of(tmp_path / "page"), reference.run_folder, same_output_folder=False)
