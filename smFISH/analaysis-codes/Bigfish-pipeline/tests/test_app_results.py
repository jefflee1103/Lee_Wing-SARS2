"""Tests for the Results page of the app, with Streamlit's AppTest, on run folders made in the
tests (see test_run_results.py). The folder dialog is never opened."""

import json
import shutil
from pathlib import Path

import pytest
import yaml
from streamlit.proto.Common_pb2 import StringTriggerValue
from streamlit.proto.WidgetStates_pb2 import WidgetState
from streamlit.testing.v1 import AppTest

from bigfish_pypeline import app_tools, outputs, run_results, runs
from conftest import CROP_NAME
from test_run_results import (  # noqa: F401  (fixtures)
    cancelled_run, changed_settings, digit_named_run, failed_run, kit_run, no_cells_run, real_home_untouched,
    remember, stalled_copy,
)

pytestmark = pytest.mark.usefixtures("keep_main_module")

PAGE = Path(__file__).resolve().parents[1] / "app" / "app_pages" / "results.py"


@pytest.fixture(autouse=True)
def home(tmp_path, monkeypatch):
    folder = tmp_path / "home"
    monkeypatch.setenv(runs.HOME_VARIABLE, str(folder))
    monkeypatch.setattr(app_tools, "folder_dialog_available", lambda: False)
    return folder


def open_page(run_folder=None):
    page = AppTest.from_file(str(PAGE), default_timeout=120)
    if run_folder is not None:
        page.session_state["results_run_folder"] = str(run_folder)
    return page.run()


def texts(page, kind):
    return [element.value for element in getattr(page, kind)]


def all_text(page):
    metrics = [f"{m.label}: {m.value}" for m in page.metric]
    return "\n".join(texts(page, "markdown") + texts(page, "caption") + texts(page, "info")
                     + texts(page, "error") + texts(page, "warning") + texts(page, "success")
                     + texts(page, "subheader") + metrics)


def go_tab(page, tab):
    if page.segmented_control(key="results_tab").value != tab:
        page.segmented_control(key="results_tab").set_value(tab).run()
    assert_no_problem(page)


def downloads(page):
    return [element.proto.label for element in page.get("download_button")]


def assert_no_problem(page):
    assert not page.exception, page.exception
    assert not texts(page, "error"), texts(page, "error")


def test_page_opens_without_a_run():
    page = open_page()
    assert_no_problem(page)
    assert texts(page, "info") == ["Choose a run folder above."]
    assert "No run has been started from this app yet." in texts(page, "caption")


def test_the_key_from_the_batch_page_opens_the_run(kit_run):
    page = open_page(kit_run)
    assert_no_problem(page)
    assert page.segmented_control(key="results_tab").value == "overview"
    message = run_results.run_summary(kit_run).message
    assert message.startswith("The run finished: 1 image")
    assert texts(page, "success") == [message]
    assert "Run: testkit_crop" in texts(page, "subheader")
    metrics = {m.label: m.value for m in page.metric}
    assert metrics["Images finished"] == "1 of 1"
    assert metrics["Channels done"] == "1"
    summary = page.dataframe[0].value
    assert list(summary["image"]) == [CROP_NAME]
    labels = downloads(page)
    for name in ("images.csv", "spots.csv", "clusters.csv", "cells.csv", "run_config.yaml", "run.log"):
        assert any(name in label for label in labels), name


def test_typing_a_run_folder_shows_it(cancelled_run):
    page = open_page()
    page.text_input(key="results_folder").set_value(f"  '{cancelled_run}' ").run()
    assert_no_problem(page)
    assert page.session_state["results_run_folder"] == f"  '{cancelled_run}' "
    assert texts(page, "warning")[0].startswith("The run was cancelled")
    metrics = {m.label: m.value for m in page.metric}
    assert metrics["Images finished"] == "1 of 4"
    assert app_tools.recent_folders(kind="runs") == [Path(cancelled_run).resolve()]
    assert app_tools.recent_folders(kind="images") == []


def test_a_folder_that_is_not_a_run_folder(tmp_path):
    page = open_page()
    page.text_input(key="results_folder").set_value(str(tmp_path)).run()
    assert not page.exception
    assert len(page.warning) == 1
    assert "is not a run folder" in page.warning[0].value
    assert "run_info.yaml" in page.warning[0].value
    assert not page.dataframe


def test_a_folder_that_does_not_exist(tmp_path):
    page = open_page(tmp_path / "missing")
    assert not page.exception
    assert texts(page, "warning") == [
        f"The folder `{tmp_path / 'missing'}` was not found. Check the path, or choose the folder with Browse."]


def test_kit_run_shows_its_pictures_tables_and_details(kit_run):
    page = open_page(kit_run)
    assert_no_problem(page)
    assert "Pipeline version" in list(page.table[0].value.index)
    log = page.code[0].value
    assert log.splitlines()[-1].endswith("The run finished: 1 image processed.")

    go_tab(page, "inspector")
    text = all_text(page)
    tabs = [tab.label for tab in page.tabs]
    assert tabs == ["Elbow plot, channel 2 (jim-exon)", "Detection plot, channel 2 (jim-exon)",
                    "Reference spot, channel 2 (jim-exon)", "Final picture, channel 2 (jim-exon)"]
    assert len(page.get("image")) == 4  # three saved pictures and the drawn reference spot
    assert "Spots (692 rows)" in [expander.label for expander in page.expander]
    assert "First 200 of 692 rows; full table in downloads below." in text
    assert any(f"{CROP_NAME}_ch2_final.png" in label for label in downloads(page))


def test_the_interactive_view_is_built_on_demand(kit_run):
    page = open_page(kit_run)
    go_tab(page, "inspector")
    assert not page.get("plotly_chart")
    page.button(key="results_build_view").click().run()
    assert_no_problem(page)
    assert len(page.get("plotly_chart")) == 1
    assert page.session_state["results_final_view"]["key"][1] == CROP_NAME
    # kept while switching tabs and filtering
    go_tab(page, "overview")
    page.pills(key="results_status_filter").set_value(["done"]).run()
    go_tab(page, "inspector")
    assert len(page.get("plotly_chart")) == 1


def test_the_interactive_view_when_the_image_is_gone(kit_run, tmp_path):
    moved = changed_settings(kit_run, tmp_path / "moved",
                             lambda data: data["run"]["input"].update(folder=str(tmp_path / "gone")))
    page = open_page(moved)
    go_tab(page, "inspector")
    assert_no_problem(page)
    assert any("is no longer at" in value for value in texts(page, "info"))
    assert not page.get("plotly_chart")
    assert not [button for button in page.button if button.key == "results_build_view"]
    # the saved pictures are still shown
    assert len(page.get("image")) == 4


def test_a_run_with_failed_images(failed_run):
    page = open_page(failed_run)
    assert_no_problem(page)
    assert texts(page, "success") == [run_results.run_summary(failed_run).message]
    assert "Why 2 channels failed" in [expander.label for expander in page.expander]
    reasons = page.dataframe[1].value
    assert reasons["reason"].str.contains("damaged or incomplete").all()
    page.pills(key="results_status_filter").set_value(["failed"]).run()
    assert_no_problem(page)
    assert list(page.dataframe[0].value["image"]) == ["c_corrupt", "c_corrupt"]
    assert "2 of 6 rows." in texts(page, "caption")
    go_tab(page, "inspector")
    assert page.selectbox(key="results_image").value == "c_corrupt"
    assert "No channel of this image finished, so there is nothing to draw." in texts(page, "info")


def test_a_run_without_cells_and_with_pictures_off(no_cells_run):
    page = open_page(no_cells_run)
    assert_no_problem(page)
    assert not any("cells.csv" in label for label in downloads(page))
    go_tab(page, "inspector")
    text = all_text(page)
    assert "Not saved in this run, because they were off in its settings" in text
    assert not page.tabs
    assert "Cells" not in " ".join(expander.label for expander in page.expander)
    # Two channels: one channel is chosen for the interactive picture.
    page.selectbox(key="results_channel").set_value(1).run()
    page.button(key="results_build_view").click().run()
    assert_no_problem(page)
    assert len(page.get("plotly_chart")) == 1


def press_inspect(page, row):
    """Press the Inspect button of row `row` (counted from 0) of the shown summary table, as the
    browser does: a click on a button column reaches the script as a trigger value of its widget."""
    widget_id = page.dataframe[0].proto.button_click_widgets["inspect"]
    states = page._tree.get_widget_states()
    states.widgets.append(WidgetState(
        id=widget_id,
        string_trigger_value=StringTriggerValue(data=json.dumps({"row": row, "label": "Inspect"})),
    ))
    page._run(states)
    assert_no_problem(page)
    return page


@pytest.fixture
def short_pages(monkeypatch):
    """Summary table pages of two rows, so that a small run has several pages."""
    real = run_results.table_page
    monkeypatch.setattr(run_results, "table_page", lambda table, page: real(table, page, rows=2))


def test_inspect_row_callback_selects_image_and_switches_to_inspector(failed_run):
    page = open_page(failed_run)
    assert_no_problem(page)
    assert page.segmented_control(key="results_tab").value == "overview"
    overview_rows = page.dataframe[0].value
    assert "inspect" in overview_rows.columns
    assert overview_rows["inspect"].iloc[0] == ":material/visibility: Inspect"
    target_row = list(overview_rows["image"]).index("b")
    press_inspect(page, target_row)
    assert page.segmented_control(key="results_tab").value == "inspector"
    assert page.selectbox(key="results_image").value == "b"


def test_an_image_named_with_digits_is_found_by_the_inspector(digit_named_run):
    page = open_page(digit_named_run)
    assert_no_problem(page)
    assert set(page.dataframe[0].value["image"]) == {"001", "002"}
    go_tab(page, "inspector")
    assert page.selectbox(key="results_image").value == "001"
    assert set(page.dataframe[0].value["image"]) == {"001"}


def column_labels(frame):
    """The labels a shown table gives its columns, by column name."""
    config = json.loads(frame.proto.columns or "{}")
    return {name.removeprefix("_pos:").removeprefix("col:"): item.get("label") for name, item in config.items()}


def test_the_inspector_labels_its_table_as_the_overview_does(kit_run):
    page = open_page(kit_run)
    overview = column_labels(page.dataframe[0])
    assert overview["status"] == "Status" and overview["n_spots"] == "Spots"
    assert overview["n_spots_detected"] == "Detected spots"
    assert any(line.startswith("**Spots** are counted after decomposition") for line in texts(page, "caption"))
    assert overview["inspect"] == "Inspect"
    go_tab(page, "inspector")
    inspector = column_labels(page.dataframe[0])
    assert "inspect" not in inspector
    assert inspector == {name: label for name, label in overview.items() if name != "inspect"}
    assert page.dataframe[0].value["status"].iloc[0] == ["Done"]


def test_run_details_show_every_file_read(no_cells_run, tmp_path):
    folder = tmp_path / "with_label_files"
    shutil.copytree(no_cells_run, folder)
    path = folder / outputs.RUN_INFO_NAME
    info = yaml.safe_load(path.read_text(encoding="utf-8"))
    info["files_read"] = [
        {"kind": "label file", "path": f"/labels/{name}_labels.tif", "last_changed": "2026-12-01 15:30"}
        for name in ("a", "b", "c")
    ]
    path.write_text(yaml.safe_dump(info, sort_keys=False), encoding="utf-8")
    page = open_page(folder)
    assert_no_problem(page)
    details = page.table[0].value
    values = [str(value) for value in details.iloc[:, 0]]
    assert list(details.index).count("File read (label file)") == 3
    for name in ("a", "b", "c"):
        assert sum(f"/labels/{name}_labels.tif" in value for value in values) == 1
    assert f"/labels/a_labels.tif ({run_results.time_text('2026-12-01 15:30')})" in values
    expected, _ = run_results.run_details(folder)
    assert list(details.index) == [label for label, _ in expected]


def test_image_channels_and_table_page_are_kept_between_tabs(failed_run, short_pages):
    page = open_page(failed_run)
    assert_no_problem(page)
    page.pagination(key="results_table_page").set_value(2).run()
    assert_no_problem(page)
    second_page = list(page.dataframe[0].value["image"])
    go_tab(page, "inspector")
    page.selectbox(key="results_image").set_value("b").run()
    go_tab(page, "overview")
    assert page.pagination(key="results_table_page").value == 2
    assert list(page.dataframe[0].value["image"]) == second_page
    go_tab(page, "inspector")
    assert page.selectbox(key="results_image").value == "b"


def test_inspect_from_a_later_page_and_from_a_filtered_table(failed_run, short_pages):
    page = open_page(failed_run)
    page.pagination(key="results_table_page").set_value(3).run()
    rows = list(page.dataframe[0].value["image"])
    press_inspect(page, 1)
    assert page.segmented_control(key="results_tab").value == "inspector"
    assert page.selectbox(key="results_image").value == rows[1]
    go_tab(page, "overview")
    assert page.pagination(key="results_table_page").value == 3

    page.pills(key="results_status_filter").set_value(["failed"]).run()
    assert_no_problem(page)
    assert not page.pagination  # one page: two failed rows
    assert list(page.dataframe[0].value["image"]) == ["c_corrupt", "c_corrupt"]
    press_inspect(page, 0)
    assert page.selectbox(key="results_image").value == "c_corrupt"
    go_tab(page, "overview")
    page.pills(key="results_status_filter").set_value(["done"]).run()
    assert_no_problem(page)
    assert page.pagination(key="results_table_page").value == 1  # page 3 no longer exists


def test_the_channel_of_the_interactive_picture_is_kept_between_tabs(no_cells_run):
    page = open_page(no_cells_run)
    go_tab(page, "inspector")
    channels = page.selectbox(key="results_channel").options
    page.selectbox(key="results_channel").set_value(int(channels[1])).run()
    go_tab(page, "overview")
    go_tab(page, "inspector")
    assert str(page.selectbox(key="results_channel").value) == channels[1]


def test_a_newly_shown_run_starts_on_the_overview_without_a_filter(failed_run, no_cells_run, short_pages):
    page = open_page(failed_run)
    page.pagination(key="results_table_page").set_value(2).run()
    page.pills(key="results_status_filter").set_value(["failed"]).run()
    go_tab(page, "inspector")
    assert page.selectbox(key="results_image").value == "c_corrupt"

    # The same run sent again (e.g. by the Batch page) keeps the user's place.
    page.session_state["results_run_folder"] = str(failed_run)
    page.run()
    assert_no_problem(page)
    assert page.segmented_control(key="results_tab").value == "inspector"
    assert page.selectbox(key="results_image").value == "c_corrupt"

    # Another run, as the Batch page's "Show results" sends it.
    page.session_state["results_run_folder"] = str(no_cells_run)
    page.run()
    assert_no_problem(page)
    assert page.segmented_control(key="results_tab").value == "overview"
    assert page.pills(key="results_status_filter").value == []
    assert any(value.startswith("Run: ") for value in texts(page, "subheader"))
    assert page.pagination(key="results_table_page").value == 1
    assert "No image matches the current status filter" not in all_text(page)
    go_tab(page, "inspector")
    assert page.selectbox(key="results_image").value == "a"


def test_a_run_whose_files_stopped_mid_way(no_cells_run, tmp_path):
    stalled = stalled_copy(no_cells_run, tmp_path / "stalled", age_s=600)
    page = open_page(stalled)
    assert not page.exception
    assert texts(page, "error")[0].startswith("The run is not running")
    assert any("The combined tables were not made" in value for value in texts(page, "info"))
    assert list(page.dataframe[0].value["image"]) == ["a", "a", "b", "b"]
    assert not any(": images.csv " in label for label in downloads(page))
    go_tab(page, "inspector")
    assert any(": a_images.csv " in label for label in downloads(page))


def test_a_run_still_running(no_cells_run, tmp_path):
    running = stalled_copy(no_cells_run, tmp_path / "running", age_s=0)
    page = open_page(running)
    assert_no_problem(page)
    assert texts(page, "info")[0].startswith("Still running. In progress: d.")
    assert page.button(key="results_refresh")
    assert "Time so far" in {m.label for m in page.metric}


def test_recent_runs_with_a_missing_folder(home, kit_run, cancelled_run, tmp_path):
    gone = tmp_path / "gone_run"
    shutil.copytree(cancelled_run, gone)
    remember(home, "20261201-150000-aaaaaa", "kit", f"Run folder: {kit_run}\n")
    remember(home, "20261201-151500-bbbbbb", "gone", f"Run folder: {gone}\n")
    shutil.rmtree(gone)
    page = open_page()
    assert_no_problem(page)
    options = page.selectbox(key="results_recent").options
    assert options[0].endswith("folder no longer there") and options[0].startswith("gone")
    assert str(kit_run) in options[1]
    assert page.button(key="results_show_recent").disabled
    assert any("is no longer there" in value for value in texts(page, "caption"))
    page.selectbox(key="results_recent").set_value(options[1]).run()
    page.button(key="results_show_recent").click().run()
    assert_no_problem(page)
    assert page.session_state["results_run_folder"] == str(kit_run)
    assert "Run: testkit_crop" in texts(page, "subheader")


def test_the_page_never_changes_a_run_folder(kit_run):
    def state():
        return sorted((str(path), path.stat().st_mtime_ns) for path in kit_run.rglob("*"))

    before = state()
    page = open_page(kit_run)
    go_tab(page, "inspector")
    page.button(key="results_build_view").click().run()
    assert_no_problem(page)
    assert state() == before


# ---------------------------------------------------------------------------
# The folder chooser
# ---------------------------------------------------------------------------


def open_chooser(folder):
    page = open_page()
    page.text_input(key="results_folder").set_value(str(folder)).run()
    page.button(key="results_folder_browse").click().run()
    assert not page.exception, page.exception
    return page


def test_every_shortcut_of_the_chooser_has_a_button(tmp_path, monkeypatch):
    drives = [(f"{letter}:", tmp_path) for letter in "CDEFGH"]
    monkeypatch.setattr(app_tools, "folder_shortcuts", lambda: [("Home", tmp_path), ("Desktop", tmp_path), *drives])
    page = open_chooser(tmp_path)
    labels = [button.label for button in page.button if button.key.startswith("_picker_short_")]
    assert labels == ["Home", "Desktop", "C:", "D:", "E:", "F:", "G:", "H:"]


def test_a_folder_whose_name_ends_in_a_space_opens_in_the_chooser(tmp_path):
    folder = tmp_path / "base" / "images "
    folder.mkdir(parents=True)
    page = open_chooser(tmp_path / "base")
    [button] = [button for button in page.button if button.key.startswith("_picker_sub_")]
    button.click().run()
    assert page.session_state["_folder_picker_dir"] == str(folder.resolve())

    page = open_chooser(folder)
    assert f"Current folder: `{folder.resolve()}`" in texts(page, "caption")
    page.button(key="_picker_select").click().run()
    assert not page.exception, page.exception
    assert page.text_input(key="results_folder").value == str(folder.resolve())
    assert "is not a run folder" in page.warning[0].value


def test_a_folder_that_cannot_be_read_cannot_be_selected(tmp_path):
    import os

    if os.geteuid() == 0:
        pytest.skip("the administrator can read every folder")
    locked = tmp_path / "locked"
    locked.mkdir()
    locked.chmod(0o000)
    try:
        page = open_chooser(locked)
        assert any("Cannot open" in warning for warning in texts(page, "warning"))
        assert page.button(key="_picker_select").disabled
    finally:
        locked.chmod(0o755)
