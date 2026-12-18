"""Tests for what the Optimise page shows beside its results: the status of each step, the
sidebar, the "Next" buttons, the labels and help, and the table previews, with Streamlit's
AppTest on the tissue crop of the test kit."""

import ast
from pathlib import Path

import pytest

from bigfish_pypeline import app_tools
from conftest import TEST_DATA
from test_app_optimise import (  # noqa: F401
    PAGE, all_text, assert_no_problem, at_threshold, choose_channel, choose_image, dialog, go_tab, open_image,
    page, program_home, run_spots, texts,
)

pytestmark = pytest.mark.usefixtures("keep_main_module")

UP_TO_DATE = ":green-badge[:material/check_circle: Up to date]"
NEEDS_RERUN = ":orange-badge[:material/pending: Needs re-run]"
NOT_RUN = ":gray-badge[:material/schedule: Not run]"
BADGES = (UP_TO_DATE, NEEDS_RERUN, NOT_RUN)


def badge(page):
    """The status badge of the step shown."""
    found = [text for text in texts(page.main, "markdown") if text in BADGES]
    assert len(found) == 1, found
    return found[0]


def sidebar_markdown(page):
    return texts(page.sidebar, "markdown")


def run_clusters(page):
    go_tab(page, "clusters")
    page.button(key="opt_run_clusters").click().run()
    assert_no_problem(page)


# ---------------------------------------------------------------------------
# The status of a step and the sidebar show the same page run
# ---------------------------------------------------------------------------


def test_the_badge_follows_the_manual_slider(at_threshold):
    page = at_threshold
    page.segmented_control(key="opt_threshold_mode").set_value("manual").run()
    assert badge(page) == UP_TO_DATE
    page.slider(key="opt_manual_value").set_value(20).run()
    assert_no_problem(page)
    assert badge(page) == UP_TO_DATE


def test_the_badge_says_not_run_up_to_date_or_needs_re_run(page):
    choose_image(page)
    open_image(page)
    choose_channel(page)
    go_tab(page, "spots")
    assert badge(page) == NOT_RUN
    run_spots(page)
    assert badge(page) == UP_TO_DATE
    page.number_input(key="opt_background_radius").set_value(6).run()
    assert badge(page) == NEEDS_RERUN
    go_tab(page, "image")
    go_tab(page, "spots")
    assert badge(page) == NEEDS_RERUN
    page.number_input(key="opt_background_radius").set_value(5).run()
    page.button(key="opt_run_spots").click().run()
    go_tab(page, "clusters")
    assert badge(page) == NOT_RUN
    run_clusters(page)
    assert badge(page) == UP_TO_DATE
    page.number_input(key="opt_cluster_radius").set_value(700).run()
    assert badge(page) == NEEDS_RERUN
    go_tab(page, "image")
    go_tab(page, "clusters")
    assert badge(page) == NEEDS_RERUN


def test_another_channel_is_not_run(at_threshold):
    page = at_threshold
    page.selectbox(key="opt_channel").set_value(1).run()
    assert badge(page) == NOT_RUN


def test_the_channel_badges_show_the_channel_just_chosen(page):
    choose_image(page)
    open_image(page)
    page.selectbox(key="opt_channel").set_value(2).run()
    assert ":primary-badge[Ch 2]" in sidebar_markdown(page)
    page.text_input(key="opt_channel_name").set_value("jim-exon").run()
    assert ":primary-badge[Ch 2 (jim-exon)]" in sidebar_markdown(page)


def test_the_summary_shows_the_manual_value(at_threshold):
    page = at_threshold
    page.segmented_control(key="opt_threshold_mode").set_value("manual").run()
    page.slider(key="opt_manual_value").set_value(20).run()
    config = page.session_state["opt_config"]
    assert config.channel(2).threshold.value == 20
    summary = texts(page.sidebar, "caption")
    assert all(line in summary for line in app_tools.config_summary(config))


def test_a_move_of_the_slider_runs_the_whole_page():
    """A widget inside a fragment runs only the fragment again, so the badge and the sidebar
    would not follow it: the slider and the button beside it are drawn outside any fragment."""
    tree = ast.parse(Path(PAGE).read_text(encoding="utf-8"))
    functions = {node.name: node for node in tree.body if isinstance(node, ast.FunctionDef)}

    def is_fragment(name):
        return any(ast.unparse(decorator) == "st.fragment" for decorator in functions[name].decorator_list)

    for name in ("manual_slider", "spots_detection_card", "spots_cards", "tab_spots"):
        assert not is_fragment(name), name


# ---------------------------------------------------------------------------
# "Next" on steps 2 to 4
# ---------------------------------------------------------------------------


def test_next_is_shown_when_the_settings_have_a_problem(at_threshold):
    page = at_threshold
    go_tab(page, "cells")
    page.toggle(key="opt_cell_results").set_value(True).run()
    go_tab(page, "image")
    page.number_input(key="opt_voxel_yx").set_value(0.0).run()
    for tab, key in (("spots", "opt_next_clusters"), ("clusters", "opt_next_cells"), ("cells", "opt_next_save")):
        go_tab(page, tab, check=False)
        assert texts(page.main, "error"), tab
        page.button(key=key).click().run()
        assert not page.exception


# ---------------------------------------------------------------------------
# Setup checklist
# ---------------------------------------------------------------------------


def layout_ticked(page):
    lines = [line for line in sidebar_markdown(page) if line.endswith("Layout & pixel sizes")]
    assert len(lines) == 1, lines
    return lines[0].startswith(":material/check_circle:")


def test_layout_is_ticked_only_with_the_pixel_sizes(page):
    choose_image(page)
    assert layout_ticked(page)
    page.number_input(key="opt_voxel_yx").set_value(None).run()
    assert not layout_ticked(page)
    page.number_input(key="opt_voxel_yx").set_value(65.0).run()
    assert layout_ticked(page)
    page.number_input(key="opt_voxel_z").set_value(None).run()
    assert not layout_ticked(page)


# ---------------------------------------------------------------------------
# Labels, help and buttons
# ---------------------------------------------------------------------------


def test_the_spot_radius_names_its_axes(at_threshold):
    labels = [metric.label for metric in at_threshold.metric]
    assert "Spot radius z, y, x (px)" in labels


def test_wavelengths_have_help(page):
    assert "excitation" in page.number_input(key="opt_ex").help
    assert "emission" in page.number_input(key="opt_em").help


def test_fewest_spots_says_what_it_counts(page):
    go_tab(page, "clusters")
    assert page.number_input(key="opt_cluster_min").label == "Fewest per cluster"


def test_cellpose_documentation_is_linked(page):
    go_tab(page, "cells")
    assert "https://cellpose.readthedocs.io/en/latest/settings.html" in all_text(page)


def test_save_tab_has_one_filled_button_and_says_where_results_go(at_threshold, tmp_path):
    page = at_threshold
    go_tab(page, "save")
    assert page.button(key="opt_send_to_batch").proto.type == "primary"
    assert page.button(key="opt_save_results").proto.type == "secondary"
    captions = texts(page.main, "caption")
    assert f"A new run folder is made in {TEST_DATA / 'bigfish_results'}." in captions
    page.text_input(key="opt_output_folder").set_value(str(tmp_path)).run()
    assert f"A new run folder is made in {tmp_path}." in texts(page.main, "caption")


# ---------------------------------------------------------------------------
# Table previews
# ---------------------------------------------------------------------------


def test_tables_show_their_first_200_rows(at_threshold):
    page = at_threshold
    run_clusters(page)
    spots = page.session_state["opt_step_results"]["clusters"][1]["tables"]["spots"]
    assert len(spots) > 200
    assert f"**Spots** ({len(spots):,} rows)" in texts(page.main, "markdown")
    assert f"First 200 of {len(spots):,} rows" in texts(page.main, "caption")
    assert len(page.dataframe[0].value) == 200
