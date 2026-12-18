"""Tests for what the Optimise page needs from `app_tools`: its settings, their summary, the line
drawn on the LoG picture by a drag, and the range of the threshold slider."""

import numpy as np
import pytest

from bigfish_pypeline import app_tools
from bigfish_pypeline.config import ConfigError, add_channel, new_config, update_channel

CHANNEL = {"index": 2, "name": "jim-exon", "ex": 570, "em": 610, "assay_type": "smFISH"}


def values(**changes):
    channel = dict(CHANNEL)
    channel.update(changes.pop("channel", {}))
    result = {
        "layout": "ZCYX",
        "voxel_size_nm": {"yx": 65, "z": 200},
        "microscope": {"type": "confocal", "NA": 1.45, "RI": 1.45},
        "cell_results": False,
        "channel": channel,
    }
    result.update(changes)
    return result


# ---------------------------------------------------------------------------
# The settings
# ---------------------------------------------------------------------------


def test_a_first_config_is_that_of_the_notebook():
    page = app_tools.optimise_config(values(channel={
        "background": {"method": "tophat", "radius_px": 7},
        "threshold": {"mode": "manual", "value": 14, "lower_limit": None, "calibration_filter": ""},
        "bailout": {"enabled": True, "max_spots": 900},
    }))
    expected = new_config("ZCYX", {"yx": 65, "z": 200}, [CHANNEL], False,
                          {"type": "confocal", "NA": 1.45, "RI": 1.45})
    expected = update_channel(expected, 2, {"background": {"method": "tophat", "radius_px": 7}})
    expected = update_channel(expected, 2, {
        "threshold": {"mode": "manual", "value": 14, "lower_limit": None, "calibration_filter": ""},
        "bailout": {"enabled": True, "max_spots": 900},
    })
    assert page == expected


def test_the_assay_type_sets_the_switches():
    smfish = app_tools.optimise_config(values()).channel(2)
    assert smfish.decomposition.enabled and smfish.clusters.enabled
    amplified = app_tools.optimise_config(values(channel={"assay_type": "amplified"})).channel(2)
    assert not amplified.decomposition.enabled and not amplified.clusters.enabled
    chosen = app_tools.optimise_config(values(channel={"assay_type": "amplified", "clusters": {"enabled": True}}))
    assert chosen.channel(2).clusters.enabled


def test_a_changed_assay_type_changes_a_kept_channel():
    kept = app_tools.optimise_config(values())
    changed = app_tools.optimise_config(values(channel={"assay_type": "amplified"}), kept, {2})
    assert not changed.channel(2).decomposition.enabled


def test_an_unknown_assay_type_is_refused():
    with pytest.raises(ConfigError, match="assay_type"):
        app_tools.optimise_config(values(channel={"assay_type": "smfish!"}))


def test_a_flat_layout_has_no_plane_distance():
    config = app_tools.optimise_config(values(layout="CYX"))
    assert config.image.voxel_size_nm.z is None


def test_a_missing_pixel_size_is_refused_plainly():
    with pytest.raises(ConfigError, match="voxel_size_nm.yx"):
        app_tools.optimise_config(values(voxel_size_nm={"yx": None, "z": 200}))


def test_channels_tuned_before_are_kept_and_others_left_out():
    first = app_tools.optimise_config(values(channel={"background": {"radius_px": 7}}))
    second = app_tools.optimise_config(values(channel={"index": 1, "name": "other"}), first, {2})
    assert [channel.index for channel in second.channels] == [2, 1]
    assert second.channel(2).background.radius_px == 7
    # As in the notebook: the first config, then the second channel added.
    assert second == add_channel(first, {"index": 1, "name": "other", "ex": 570, "em": 610, "assay_type": "smFISH"})
    # A channel only looked at is not kept.
    third = app_tools.optimise_config(values(channel={"index": 0}), second, {2})
    assert [channel.index for channel in third.channels] == [2, 0]


def test_image_and_microscope_changes_reach_every_kept_channel():
    first = app_tools.optimise_config(values())
    second = app_tools.optimise_config(values(channel={"index": 1}), first, {2})
    changed = app_tools.optimise_config(
        values(channel={"index": 1}, voxel_size_nm={"yx": 70, "z": 250}, cell_results=True,
               microscope={"type": "widefield", "NA": 1.3, "RI": 1.52}),
        second, {1, 2},
    )
    assert changed.image.voxel_size_nm.yx == 70 and changed.image.voxel_size_nm.z == 250
    assert changed.microscope.type == "widefield" and changed.segmentation.enabled
    assert [channel.index for channel in changed.channels] == [2, 1]


def test_calibrated_thresholds_of_kept_channels_stay():
    first = app_tools.optimise_config(values(channel={"threshold": {"mode": "calibrated", "calibration_filter": "a"}}))
    first = first.with_resolved(["a.tif"], {2: 12.0})
    second = app_tools.optimise_config(values(channel={"index": 1}), first, {2})
    assert second.resolved.thresholds == {2: 12.0}


def test_the_config_given_is_not_changed():
    first = app_tools.optimise_config(values())
    before = first.to_dict()
    app_tools.optimise_config(values(channel={"name": "changed", "index": 1}), first, ())
    assert first.to_dict() == before


def test_summary_lines():
    config = app_tools.optimise_config(values(channel={
        "threshold": {"mode": "auto", "lower_limit": 10}, "bailout": {"enabled": True, "max_spots": 500},
    }))
    config = app_tools.optimise_config(values(channel={"index": 0, "name": "", "assay_type": "amplified",
                                                       "threshold": {"mode": "manual", "value": 18}}),
                                       config, {2})
    lines = app_tools.config_summary(config)
    assert lines[:3] == [
        "Image: layout ZCYX, pixel size 65 nm, planes 200 nm apart.",
        "Microscope: confocal, NA 1.45, refractive index 1.45.",
        "Results for each cell: off.",
    ]
    assert lines[3] == (
        "Channel 2 (jim-exon): excitation 570 nm, emission 610 nm; background rolling ball, radius 5 px; "
        "threshold automatic, at least 10; skipped above 500 spots; decomposition, clusters."
    )
    assert lines[4] == (
        "Channel 0: excitation 570 nm, emission 610 nm; background rolling ball, radius 5 px; "
        "threshold 18 (manual); no spot limit; no decomposition or clusters."
    )


def test_summary_of_a_calibrated_flat_image():
    config = app_tools.optimise_config(values(layout="CYX", channel={
        "threshold": {"mode": "calibrated", "calibration_filter": "sypN"}}))
    assert app_tools.config_summary(config)[0] == "Image: layout CYX, pixel size 65 nm."
    assert "threshold calibrated on images containing “sypN”;" in app_tools.config_summary(config)[3]
    config = config.with_resolved(["a"], {2: 12.5})
    assert "threshold calibrated on images containing “sypN” (12.5);" in app_tools.config_summary(config)[3]


# ---------------------------------------------------------------------------
# The line drawn on the LoG picture
# ---------------------------------------------------------------------------


def test_a_drag_gives_the_line_from_where_it_started_to_where_it_ended():
    selection = {"points": [], "box": [{"xref": "x", "yref": "y", "x": [40.4, 10.6], "y": [3.2, 30.5]}]}
    assert app_tools.selection_line(selection, (50, 80)) == ((3, 40), (30, 11))


def test_the_ends_of_a_drag_stay_inside_the_picture():
    selection = {"box": [{"x": [-12.0, 95.0], "y": [60.0, -0.4]}]}
    assert app_tools.selection_line(selection, (50, 80)) == ((49, 0), (0, 79))


def test_positions_of_a_reduced_picture_are_those_of_the_full_picture():
    # A picture of 2304 pixels is shown in squares of 2, placed at 0.5, 2.5, ...
    selection = {"box": [{"x": [2.5, 2301.5], "y": [1000.5, 1002.5]}]}
    assert app_tools.selection_line(selection, (2304, 2304)) == ((1000, 2), (1002, 2302))


def test_the_last_box_of_a_selection_is_the_line():
    selection = {"box": [{"x": [0, 5], "y": [0, 5]}, {"x": [7, 9], "y": [1, 2]}]}
    assert app_tools.selection_line(selection, (50, 80)) == ((1, 7), (2, 9))


@pytest.mark.parametrize("selection", [
    None, {}, {"box": []}, {"points": [{"x": 3, "y": 4}], "box": []},
    {"box": [{"x": [10.2, 9.9], "y": [4.1, 3.8]}]},  # a click: start and end on one pixel
    {"box": [{"x": [10], "y": [4]}]},
])
def test_a_click_or_an_empty_selection_draws_no_line(selection):
    assert app_tools.selection_line(selection, (50, 80)) is None


def log_view(shape=(50, 80)):
    from bigfish_pypeline import qc

    picture = np.random.default_rng(0).random(shape).astype(np.float32)
    return qc.draw_log_view(picture)


def test_the_log_picture_is_set_up_for_drawing_by_dragging():
    figure = app_tools.log_view_for_drawing(log_view())
    assert figure.layout.dragmode == "select"
    assert figure.layout.height == app_tools.LOG_VIEW_PAGE_HEIGHT_PX
    assert not figure.layout.title.text
    assert len(figure.data) == 1 and figure.data[0].type == "heatmap"


@pytest.mark.parametrize("shape, block", [((384, 384), 1), ((2048, 100), 1), ((2049, 100), 2), ((2304, 2304), 2),
                                          ((100, 4100), 3)])
def test_the_block_of_a_reduced_log_picture_is_that_of_the_view(shape, block):
    assert app_tools.log_view_block(shape) == block


def test_the_block_agrees_with_the_squares_of_the_view():
    figure = log_view((2304, 50))
    y = figure.data[0].y
    assert y[1] - y[0] == app_tools.log_view_block((2304, 50)) == 2


def test_the_notebooks_log_picture_is_unchanged():
    from bigfish_pypeline import qc

    figure = log_view()
    assert figure.layout.dragmode == "pan" and figure.layout.height == qc.LOG_VIEW_HEIGHT_PX
    assert figure.layout.uirevision is None


def test_the_line_is_drawn_once_and_leaves_the_pixels_their_values():
    figure = app_tools.log_view_for_drawing(log_view())
    app_tools.draw_line(figure, (3, 40), (30, 11))
    app_tools.draw_line(figure, (5, 6), (7, 8))
    heatmaps = [trace for trace in figure.data if trace.type == "heatmap"]
    lines = [trace for trace in figure.data if trace.type == "scatter"]
    assert len(heatmaps) == 1 and len(lines) == 1
    line = lines[0]
    assert list(line.x) == [6, 8] and list(line.y) == [5, 7]
    assert line.hoverinfo == "skip"
    assert line.line.color == app_tools.LINE_COLOUR
    assert list(line.marker.symbol)[0] != list(line.marker.symbol)[1]  # the start and the end differ
    assert figure.layout.selections == ()


def test_the_part_shown_around_a_line():
    # A line of 20 pixels: a square of 60 around its middle.
    assert app_tools.line_view((100, 90), (100, 110), (384, 384)) == ((70.0, 130.0), (70.0, 130.0))
    # A short line: at least 40 pixels a side.
    assert app_tools.line_view((100, 100), (100, 104), (384, 384)) == ((80.0, 120.0), (82.0, 122.0))
    # Near a corner the square is moved to lie inside the picture.
    assert app_tools.line_view((2, 2), (2, 22), (384, 384)) == ((-0.5, 59.5), (-0.5, 59.5))
    assert app_tools.line_view((380, 360), (380, 380), (384, 384)) == ((323.5, 383.5), (323.5, 383.5))
    # A side longer than the picture gives the whole of that side.
    assert app_tools.line_view((10, 10), (10, 310), (100, 2000)) == ((-0.5, 99.5), (-0.5, 899.5))
    assert app_tools.line_view((0, 0), (383, 383), (384, 384)) == ((-0.5, 383.5), (-0.5, 383.5))


def test_the_picture_shows_the_part_around_the_line_or_the_whole():
    figure = app_tools.log_view_for_drawing(log_view())
    shape = (len(figure.data[0].y), len(figure.data[0].x))
    app_tools.draw_line(figure, (20, 20), (20, 30), shape, around_line=True)
    assert tuple(figure.layout.xaxis.range) == (5.0, 45.0)
    assert tuple(figure.layout.yaxis.range) == (40.0, 0.0)  # y runs downwards
    app_tools.draw_line(figure, (20, 20), (20, 30), shape)
    assert tuple(figure.layout.xaxis.range) == (-0.5, shape[1] - 0.5)
    assert tuple(figure.layout.yaxis.range) == (shape[0] - 0.5, -0.5)


def test_the_first_line_crosses_the_middle():
    assert app_tools.middle_line((384, 384)) == ((192, 96), (192, 288))
    start, end = app_tools.middle_line((3, 2))
    assert start != end


def test_the_line_profile_draws_the_threshold_as_a_dashed_line():
    distance, values_along = np.arange(5.0), np.array([3, 8, 40, 9, 2], dtype=np.uint16)
    figure = app_tools.profile_figure(distance, values_along, threshold=42.5)
    assert list(figure.data[0].y) == [3, 8, 40, 9, 2]
    (shape,) = figure.layout.shapes
    assert (shape.y0, shape.y1) == (42.5, 42.5)
    assert shape.line.dash == "dash"
    assert shape.line.color == app_tools.PROFILE_THRESHOLD_COLOUR
    assert shape.line.color != figure.data[0].line.color
    assert [note.text for note in figure.layout.annotations] == ["Threshold 42.5"]


def test_the_line_profile_has_no_threshold_line_when_none_is_known():
    figure = app_tools.profile_figure(np.arange(3.0), np.array([1.0, 2.0, 1.0]))
    assert not figure.layout.shapes
    assert not figure.layout.annotations


def test_threshold_label_drops_trailing_zeros():
    assert app_tools.threshold_label(12.0) == "Threshold 12"
    assert app_tools.threshold_label(np.float32(7.25)) == "Threshold 7.25"


def test_threshold_range_of_whole_numbers():
    assert app_tools.threshold_range(np.array([[0, 5], [198, 3]], dtype=np.uint16)) == (0, 198, 1)


def test_threshold_range_of_decimals():
    low, high, step = app_tools.threshold_range(np.array([[0.0, 2.5], [np.nan, 37.0]]))
    assert (low, high) == (0.0, 37.0)
    assert step == pytest.approx(0.01)


def test_threshold_range_of_a_flat_picture():
    assert app_tools.threshold_range(np.zeros((4, 4), dtype=np.uint8)) == (0, 1, 1)


# ---------------------------------------------------------------------------
# The later settings, the settings file and the handover to the Batch page
# ---------------------------------------------------------------------------


def test_segmentation_outputs_and_output_folder_are_put_in():
    from bigfish_pypeline.config import update_config

    later = values(segmentation={"source": "label_files", "label_folder": "/data/labels", "drop_border_cells": True},
                   outputs={"npz": True, "qc": {"final": "html"}}, output_folder="/data/out", cell_results=True)
    config = app_tools.optimise_config(later)
    expected = update_config(new_config("ZCYX", {"yx": 65, "z": 200}, [CHANNEL], True,
                                        {"type": "confocal", "NA": 1.45, "RI": 1.45}), {
        "segmentation": {"enabled": True, "source": "label_files", "label_folder": "/data/labels",
                         "drop_border_cells": True},
        "outputs": {"npz": True, "qc": {"final": "html"}},
        "run": {"output_folder": "/data/out"},
    })
    assert config == expected
    # And the same on top of settings kept from before.
    assert app_tools.optimise_config(later, app_tools.optimise_config(values()), {2}) == expected


def test_summary_of_the_cells():
    cellpose = app_tools.optimise_config(values(cell_results=True, segmentation={
        "channel": 1, "z_planes": {"first": 12, "last": 30}}))
    assert app_tools.config_summary(cellpose)[2] == (
        "Results for each cell: on, cells found by Cellpose on channel 1, planes 12 to 30.")
    labels = app_tools.optimise_config(values(cell_results=True, segmentation={
        "source": "label_files", "label_folder": "/data/labels"}))
    assert app_tools.config_summary(labels)[2] == "Results for each cell: on, cells from the label files in /data/labels."


def test_the_settings_text_is_the_saved_file(tmp_path):
    from bigfish_pypeline.config import load_config, save_config

    config = app_tools.optimise_config(values())
    save_config(config, tmp_path / "settings.yaml")
    assert app_tools.settings_text(config) == (tmp_path / "settings.yaml").read_text(encoding="utf-8")
    assert load_config(tmp_path / "settings.yaml") == config


def test_the_handover_to_the_batch_page(tmp_path):
    config = app_tools.optimise_config(values())
    image = tmp_path / "Mes images" / "a.tif"
    sent = app_tools.batch_handover(config, tmp_path / "Mes images", "exon", ".tif", image)
    assert sent == {"config": config, "source": "local", "folder": str(tmp_path / "Mes images"), "filter": "exon",
                    "extension": ".tif", "image": str(image)}
    assert app_tools.batch_handover(config, tmp_path, None, ".tiff", image)["filter"] == ""
