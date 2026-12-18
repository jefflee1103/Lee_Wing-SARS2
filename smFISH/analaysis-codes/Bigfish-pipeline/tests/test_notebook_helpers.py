"""Tests for the helpers of the Optimise notebook (notebook.py)."""

import subprocess
import sys
import textwrap

import pytest

from bigfish_pypeline import io, notebook, segmentation, steps
from bigfish_pypeline.batch import BatchError
from bigfish_pypeline.config import ConfigError, new_config


@pytest.mark.parametrize("error", [
    ConfigError("`channels[0].threshold.mode` must be one of `manual`, `auto` or `calibrated`."),
    steps.ChannelError("no calibrated threshold for channel 2"),
    io.ImageReadError("crop.tif: channel 5 does not exist"),
    io.OmeroSessionEnded("The OMERO session has ended."),
    FileNotFoundError("Folder not found: images"),
    ConnectionError("Could not connect to OMERO server at host:4064."),
    BatchError("There are no calibration images for channel 2: no image name contains the calibration filter (`threshold.calibration_filter`). The filter is plain text that the names contain; `*` has no special meaning."),
    segmentation.LabelFileError("The label file crop_seglabels.tif does not exist."),
    segmentation.SegmentationError("Cellpose could not segment the image (out of memory)."),
    notebook.StepNotRun("Step 7 (the threshold) has not run."),
])
def test_the_packages_own_problems_are_shown_as_their_message_alone(error):
    assert notebook.problem_text(error) == f"Problem: {error}"


def test_a_value_error_is_shown_with_its_name():
    error = ValueError("The start and end points are the same.")

    assert notebook.problem_text(error) == "Problem: ValueError: The start and end points are the same."


def test_several_config_problems_are_shown_one_per_line():
    error = ConfigError(["first problem", "second problem"])

    assert notebook.problem_text(error) == "Problem: - first problem\n- second problem"


def test_the_problems_shown_plainly_are_the_expected_ones_and_other_errors_are_not():
    assert issubclass(ConfigError, notebook.PLAIN_PROBLEMS)
    assert issubclass(io.OmeroConnectionLost, notebook.PLAIN_PROBLEMS)
    for plain in (BatchError, segmentation.LabelFileError, segmentation.SegmentationError, notebook.StepNotRun):
        assert issubclass(plain, notebook.PLAIN_PROBLEMS)
    for other in (KeyError, IndexError, ZeroDivisionError, MemoryError):
        assert not issubclass(other, notebook.PLAIN_PROBLEMS)


def test_outside_a_notebook_nothing_is_set_up_and_nothing_happens():
    assert notebook.show_problems_plainly() is False


def test_in_an_ipython_session_the_handler_is_installed(tmp_path):
    script = textwrap.dedent("""
        from IPython.testing.globalipapp import start_ipython
        ip = start_ipython()
        from bigfish_pypeline import notebook
        assert notebook.show_problems_plainly() is True
        assert ip.custom_exceptions == notebook.PLAIN_PROBLEMS
        print("ok")
    """)
    done = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, cwd=tmp_path)

    assert done.returncode == 0, done.stderr
    assert "ok" in done.stdout


# ---------------------------------------------------------------------------
# Which steps have run
# ---------------------------------------------------------------------------


def run_to_the_end(progress, *names):
    for name in names:
        progress.start(name)
        progress.done(name)


def test_the_steps_of_a_channel_run_in_order():
    progress = notebook.Progress()

    run_to_the_end(progress, "image", "channel", "background", "threshold", "dense", "clusters")


def test_a_step_run_before_the_step_before_it_is_refused_with_a_plain_message():
    progress = notebook.Progress()
    run_to_the_end(progress, "image", "channel")

    with pytest.raises(notebook.StepNotRun) as refused:
        progress.start("threshold")

    assert notebook.problem_text(refused.value) == (
        "Problem: Step 6 (background and LoG filter) has not run, or it stopped with a problem. "
        "Run its cell first (after fixing the problem it showed), then run this one."
    )


def test_a_step_that_stopped_with_a_problem_holds_back_the_steps_after_it():
    progress = notebook.Progress()
    run_to_the_end(progress, "image", "channel", "background", "threshold", "dense", "clusters")

    progress.start("threshold")  # run again, and stopped with a problem: done is never reached

    for later in ("dense", "clusters", "assign"):
        with pytest.raises(notebook.StepNotRun):
            progress.start(later, needs=["segmentation"])


def test_running_a_step_again_clears_the_steps_after_it_but_not_those_before():
    progress = notebook.Progress()
    run_to_the_end(progress, "image", "channel", "background", "threshold", "dense", "clusters")

    run_to_the_end(progress, "threshold")

    progress.start("background")  # still there
    with pytest.raises(notebook.StepNotRun):
        progress.start("clusters")


def test_the_cells_of_the_image_stay_when_another_channel_is_chosen():
    progress = notebook.Progress()
    run_to_the_end(progress, "image", "channel", "segmentation")

    run_to_the_end(progress, "channel")

    assert "segmentation" in progress.finished


def test_a_step_that_needs_the_cells_is_refused_until_they_are_found():
    progress = notebook.Progress()
    run_to_the_end(progress, "image", "channel", "background", "threshold", "dense", "clusters")

    with pytest.raises(notebook.StepNotRun, match="Step 10 \\(segmentation\\)"):
        progress.start("assign", needs=["segmentation"])

    run_to_the_end(progress, "segmentation")
    progress.start("assign", needs=["segmentation"])


def test_a_step_outside_the_channels_order_needs_only_what_it_names():
    progress = notebook.Progress()

    with pytest.raises(notebook.StepNotRun, match="Step 6"):
        progress.start("picture", needs=["background"])
    run_to_the_end(progress, "image", "channel", "background")
    progress.start("picture", needs=["background"])


def test_the_channel_is_refused_until_the_image_has_been_opened():
    progress = notebook.Progress()

    with pytest.raises(notebook.StepNotRun) as refused:
        progress.start("channel")

    assert notebook.problem_text(refused.value).startswith(
        "Problem: Step 4 (image information) has not run, or it stopped with a problem."
    )
    progress.start("image")  # the image is being opened: its last cell has not run yet
    with pytest.raises(notebook.StepNotRun, match="Step 4"):
        progress.start("channel")
    progress.done("image")
    progress.start("channel")


def test_opening_an_image_clears_every_step_and_the_cells_of_the_image():
    progress = notebook.Progress()
    run_to_the_end(progress, "image", "channel", "background", "threshold", "dense", "clusters", "segmentation")
    progress.start("assign", needs=["segmentation"])
    progress.done("assign")

    progress.start("image")

    assert progress.finished == set()
    progress.done("image")
    for step, needs in (("background", []), ("segmentation", ["channel"]), ("assign", ["segmentation"]),
                        ("save", ["segmentation"])):
        with pytest.raises(notebook.StepNotRun):
            progress.start(step, needs=needs)


# ---------------------------------------------------------------------------
# The channels the settings hold
# ---------------------------------------------------------------------------


def channels_config(*channels):
    return new_config("ZCYX", {"yx": 65, "z": 200}, [
        {"index": index, "name": name, "ex": 570, "em": 610, "assay_type": "smFISH"} for index, name in channels
    ])


@pytest.mark.parametrize("channels, line", [
    ([(2, "jim-exon")], "1 FISH channel in the settings: channel 2 (jim-exon)."),
    ([(2, "")], "1 FISH channel in the settings: channel 2."),
    ([(2, "jim-exon"), (0, "")], "2 FISH channels in the settings: channels 2 (jim-exon) and 0."),
    ([(2, "a"), (0, "b"), (1, "c")], "3 FISH channels in the settings: channels 2 (a), 0 (b) and 1 (c)."),
])
def test_the_channels_of_the_settings_are_named_in_one_line(channels, line):
    assert notebook.channels_line(channels_config(*channels)) == line
