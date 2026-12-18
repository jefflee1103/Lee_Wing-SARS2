"""Tests for run_results: what the Results and Help pages read from a run folder, on run folders
made in the tests (the tissue crop through the real pipeline, and quick runs with the stand-in
image function)."""

import json
import os
import shutil
import time
from pathlib import Path

import pandas as pd
import pytest
import yaml

from batch_helpers import fake_process_image
from bigfish_pypeline import batch, outputs, qc, run_results, runs
from bigfish_pypeline.config import load_config
from conftest import CROP_NAME, FISH_CHANNEL
from test_batch_run import QC_OFF, generated_image, local_config, tiny_images, with_changes


# ---------------------------------------------------------------------------
# Run folders made once for the tests of this file and of the Results page
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def kit_run(crop_config_path, test_kit_folder, tmp_path_factory):
    """The tissue crop through the real pipeline, with every QC picture (PNG) and its label file."""
    folder = tmp_path_factory.mktemp("kit_input")
    shutil.copy(test_kit_folder / f"{CROP_NAME}.tif", folder)
    shutil.copy(test_kit_folder / f"{CROP_NAME}_seglabels.tif", folder)
    output = tmp_path_factory.mktemp("kit_output")

    def change(data):
        data["run"]["input"]["folder"] = str(folder)
        data["run"]["output_folder"] = str(output)
        data["segmentation"]["label_folder"] = str(folder)

    result = batch.run_batch(with_changes(load_config(crop_config_path), change))
    assert result.status == "finished"
    return result.run_folder


@pytest.fixture(scope="module")
def cancelled_run(tmp_path_factory):
    base = tmp_path_factory.mktemp("cancelled")
    folder = tiny_images(base / "input", ["a", "b_slow", "c_cancel", "d"])
    result = batch.run_batch(local_config(folder, base / "out", workers=2), image_function=fake_process_image)
    assert result.status == "cancelled"
    return result.run_folder


@pytest.fixture(scope="module")
def failed_run(tmp_path_factory):
    """Three generated images, one of them damaged, through the real pipeline; no QC pictures."""
    base = tmp_path_factory.mktemp("failed")
    folder = base / "input"
    folder.mkdir()
    for seed, name in enumerate(("b", "c_corrupt", "d"), start=2):
        generated_image(folder / f"{name}.tif", seed=seed)
    corrupt = folder / "c_corrupt.tif"
    corrupt.write_bytes(corrupt.read_bytes()[:3000])
    result = batch.run_batch(local_config(folder, base / "out"))
    assert result.status == "finished"
    return result.run_folder


@pytest.fixture(scope="module")
def no_cells_run(tmp_path_factory):
    """A finished run with segmentation off, with the stand-in image function."""
    base = tmp_path_factory.mktemp("no_cells")
    folder = tiny_images(base / "input", ["a", "b"])
    result = batch.run_batch(local_config(folder, base / "out"), image_function=fake_process_image)
    assert result.status == "finished"
    return result.run_folder


@pytest.fixture(scope="module")
def digit_named_run(tmp_path_factory):
    """A finished run of two images whose names are all digits, with the stand-in image function."""
    base = tmp_path_factory.mktemp("digits")
    folder = tiny_images(base / "input", ["001", "002"])
    result = batch.run_batch(local_config(folder, base / "out"), image_function=fake_process_image)
    assert result.status == "finished"
    return result.run_folder


def stalled_copy(run_folder, destination, age_s):
    """A copy of a run folder as a run whose files stopped mid-way: progress.json still says
    running, written `age_s` seconds ago; the record is not completed; no combined tables."""
    shutil.copytree(run_folder, destination)
    for kind in run_results.COMBINED_TABLES:
        (destination / f"{kind}.csv").unlink(missing_ok=True)
    progress = json.loads((destination / batch.PROGRESS_NAME).read_text(encoding="utf-8"))
    progress.update(status="running", step="images", message="The run has started.", in_progress=["d"])
    (destination / batch.PROGRESS_NAME).write_text(json.dumps(progress), encoding="utf-8")
    info = outputs.read_run_info(destination)
    info.update(status=batch.NOT_ENDED, message=batch.NOT_ENDED_MESSAGE, ended=batch.NOT_ENDED,
                duration=batch.NOT_ENDED)
    outputs.write_run_info(destination, info)
    when = time.time() - age_s
    os.utime(destination / batch.PROGRESS_NAME, (when, when))
    return destination


def changed_settings(run_folder, destination, change):
    """A copy of a run folder whose run_config.yaml was changed by `change(data)`."""
    shutil.copytree(run_folder, destination)
    path = destination / outputs.RUN_CONFIG_NAME
    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    change(data)
    path.write_text(yaml.safe_dump(data, sort_keys=False), encoding="utf-8")
    return destination


def remember(home, run_id, name, output_text):
    """An entry of the program's list of runs, as start_run leaves it."""
    folder = home / runs.RUNS_FOLDER_NAME / run_id
    folder.mkdir(parents=True)
    (folder / runs.OUTPUT_NAME).write_text(output_text, encoding="utf-8")
    entry = {"run_id": run_id, "name": name, "started": "2026-12-01T15:30:00+00:00",
             "settings_file": str(folder / runs.SETTINGS_NAME)}
    runs._remember_run(home, entry)


@pytest.fixture
def home(tmp_path, monkeypatch):
    folder = tmp_path / "home"
    monkeypatch.setenv(runs.HOME_VARIABLE, str(folder))
    return folder


@pytest.fixture(scope="module", autouse=True)
def real_home_untouched():
    real = Path.home() / runs.HOME_FOLDER_NAME
    existed = real.exists()
    yield
    assert real.exists() == existed


# ---------------------------------------------------------------------------
# Is this a run folder?
# ---------------------------------------------------------------------------


def test_run_folders_are_recognised(kit_run, cancelled_run, tmp_path):
    assert run_results.check_run_folder(str(kit_run)).ok
    assert run_results.check_run_folder(f'  "{cancelled_run}"  ').path == cancelled_run
    assert run_results.is_run_folder(kit_run)


def test_a_folder_that_is_not_a_run_folder(tmp_path):
    (tmp_path / "image.tif").write_bytes(b"")
    found = run_results.check_run_folder(str(tmp_path))
    assert not found.ok
    assert "is not a run folder" in found.problem
    assert "run_info.yaml" in found.problem and "images.csv" in found.problem
    assert run_results.check_run_folder(str(tmp_path / "missing")).problem.startswith("The folder")
    assert run_results.check_run_folder("").problem == "No folder given."


def test_a_folder_holding_run_folders_names_one(kit_run):
    found = run_results.check_run_folder(str(kit_run.parent))
    assert not found.ok
    assert kit_run.name in found.problem


def test_one_or_several_run_folders_inside_are_said_in_full(tmp_path):
    for name in ("2026-12-01_1530_a", "2026-12-02_0900_b"):
        (tmp_path / name).mkdir()
        (tmp_path / name / "run_info.yaml").write_text("")
        found = run_results.check_run_folder(str(tmp_path))
        if name.endswith("_a"):
            assert found.problem.endswith(f"This folder holds the run folder `{name}`: choose that one.")
        else:
            assert found.problem.endswith(f"This folder holds 2 run folders, for example `{name}`: choose one of them.")


# ---------------------------------------------------------------------------
# The run at a glance
# ---------------------------------------------------------------------------


def test_summary_of_a_finished_run(kit_run):
    summary = run_results.run_summary(kit_run)
    assert summary.state == run_results.FINISHED
    assert summary.state_words == "Finished"
    assert summary.message == "The run finished: 1 image processed."
    assert summary.name == "testkit_crop"
    assert (summary.n_images, summary.n_finished) == (1, 1)
    assert summary.channels == {"done": 1, "failed": 0, "skipped": 0}
    assert summary.combined
    assert summary.started and summary.ended and summary.duration.endswith("s")


def test_summary_of_a_cancelled_run(cancelled_run):
    summary = run_results.run_summary(cancelled_run)
    assert summary.state == run_results.CANCELLED
    assert "cancelled" in summary.message
    assert (summary.n_images, summary.n_finished) == (4, 1)
    assert summary.channels["done"] == 2


def test_summary_of_a_run_with_failed_images(failed_run):
    summary = run_results.run_summary(failed_run)
    assert summary.state == run_results.FINISHED
    assert "2 channels failed" in summary.message
    assert summary.channels == {"done": 4, "failed": 2, "skipped": 0}


def test_a_run_whose_files_stopped_mid_way(no_cells_run, tmp_path):
    stalled = stalled_copy(no_cells_run, tmp_path / "stalled", age_s=600)
    summary = run_results.run_summary(stalled)
    assert summary.state == run_results.STOPPED
    assert "has not been updated for more than a minute" in summary.message
    assert not summary.combined
    assert summary.n_finished == 2
    # The images finished are read from per_image/.
    table = run_results.images_table(stalled)
    assert run_results.image_names(table) == ["a", "b"]
    assert not run_results.images_table_from_combined(stalled)


def test_a_run_still_running(no_cells_run, tmp_path):
    running = stalled_copy(no_cells_run, tmp_path / "running", age_s=0)
    summary = run_results.run_summary(running)
    assert summary.state == run_results.RUNNING
    assert summary.message is None
    assert summary.in_progress == ["d"]
    assert summary.ended == ""


def test_a_run_without_progress_whose_record_never_ended(no_cells_run, tmp_path):
    folder = stalled_copy(no_cells_run, tmp_path / "old", age_s=600)
    (folder / batch.PROGRESS_NAME).unlink()
    when = time.time() - 600
    os.utime(folder / outputs.RUN_INFO_NAME, (when, when))
    summary = run_results.run_summary(folder)
    assert summary.state == run_results.STOPPED
    assert summary.message == run_results.NOT_ENDED_STOPPED
    assert summary.channels["done"] == 4


# ---------------------------------------------------------------------------
# Tables, files and details
# ---------------------------------------------------------------------------


def test_tables_and_filter(failed_run):
    table = run_results.images_table(failed_run)
    assert len(table) == 6
    failed = run_results.filter_status(table, ["failed"])
    assert run_results.image_names(failed) == ["c_corrupt"]
    assert len(run_results.filter_status(table, [])) == 6
    reasons = run_results.failed_rows(table)
    assert list(reasons["image"]) == ["c_corrupt", "c_corrupt"]
    assert reasons["reason"].str.contains("damaged or incomplete").all()


def test_image_names_made_of_digits_are_read_as_text(digit_named_run):
    table = run_results.images_table(digit_named_run)
    assert run_results.image_names(table) == ["001", "002"]
    assert list(table["image"]) == [name for name in table["image"] if isinstance(name, str)]
    tables = run_results.image_tables(digit_named_run, "001")
    assert set(tables["images"]["image"]) == {"001"}
    for kind in ("spots", "clusters", "cells"):
        if kind in tables and len(tables[kind]):
            assert set(tables[kind]["image"]) == {"001"}


def test_table_pages():
    table = pd.DataFrame({"n": range(450)})
    rows, n_pages = run_results.table_page(table, 1)
    assert (len(rows), n_pages) == (200, 3)
    rows, _ = run_results.table_page(table, 3)
    assert list(rows["n"])[:1] == [400] and len(rows) == 50
    rows, _ = run_results.table_page(table, 9)
    assert len(rows) == 50
    assert run_results.table_page(table.head(0), 1)[1] == 1


def test_run_files(kit_run, cancelled_run, no_cells_run):
    names = [item.name for item in run_results.run_files(kit_run)]
    assert names == ["images.csv", "spots.csv", "clusters.csv", "cells.csv", "run_config.yaml",
                     "run_info.yaml", "run.log"]
    assert "cells.csv" not in [item.name for item in run_results.run_files(no_cells_run)]
    item = run_results.run_files(cancelled_run)[0]
    assert item.read() == (cancelled_run / "images.csv").read_bytes()
    assert item.size_text.endswith("bytes")


def test_combined_spots_table_is_not_read(kit_run, monkeypatch):
    read = []
    real = pd.read_csv

    def counted(path, *args, **kwargs):
        read.append(Path(path).name)
        return real(path, *args, **kwargs)

    monkeypatch.setattr(pd, "read_csv", counted)
    run_results.run_summary(kit_run)
    run_results.images_table(kit_run)
    run_results.image_tables(kit_run, CROP_NAME)
    run_results.run_files(kit_run)
    assert "spots.csv" not in read
    assert f"{CROP_NAME}_spots.csv" in read


def test_run_details_and_log(kit_run):
    details, versions = run_results.run_details(kit_run)
    words = dict(details)
    assert words["Pipeline version"]
    assert words["Cellpose ran on"] == "not used"
    assert words["Images processed at the same time (workers)"] == "1"
    assert any(name.startswith("File read (label file)") for name, _ in details)
    assert dict(versions)["numpy"] == outputs.package_versions()["numpy"]
    tail = run_results.log_tail(kit_run, 3)
    assert len(tail.splitlines()) == 3
    assert tail.splitlines()[-1].endswith("The run finished: 1 image processed.")
    assert run_results.log_tail(kit_run.parent) == ""


def test_long_log_is_read_from_its_end(tmp_path):
    lines = [f"2026-12-01 10:00:00  line {index}" for index in range(20000)]
    (tmp_path / batch.LOG_NAME).write_text("\n".join(lines) + "\n", encoding="utf-8")
    assert run_results.log_tail(tmp_path, 2).splitlines() == lines[-2:]


def test_times_and_lengths():
    assert run_results.duration_text(4) == "4 s"
    assert run_results.duration_text(200) == "3 min 20 s"
    assert run_results.duration_text(7500) == "2 h 5 min"
    assert run_results.time_text("not a time") == "not a time"
    assert run_results.time_text("") == ""


# ---------------------------------------------------------------------------
# One image
# ---------------------------------------------------------------------------


def test_qc_pictures_of_the_kit(kit_run):
    pictures = run_results.qc_pictures(kit_run, CROP_NAME)
    assert [(item.kind, item.channel, item.exists) for item in pictures] == [
        ("elbow", FISH_CHANNEL, True), ("detection", FISH_CHANNEL, True),
        ("reference_spot", FISH_CHANNEL, True), ("final_png", FISH_CHANNEL, True),
    ]
    data = run_results.picture_bytes(pictures[1].path, max_side=300)
    from io import BytesIO

    from PIL import Image
    assert max(Image.open(BytesIO(data)).size) == 300
    figure = run_results.reference_spot_figure(pictures[2].path, CROP_NAME, FISH_CHANNEL)
    assert figure.axes


def test_qc_pictures_switched_off_say_which_setting(no_cells_run):
    pictures = run_results.qc_pictures(no_cells_run, "a")
    assert len(pictures) == 8  # 4 kinds for each of 2 channels; no Cellpose figure without segmentation
    assert all(item.setting_off and not item.exists for item in pictures)
    assert "outputs.qc.elbow_plot" in pictures[0].why_missing
    text = run_results.settings_off_text(pictures)
    assert "“Elbow plot”" in text and "“Final picture of each channel”" in text
    assert text.count("Final picture of each channel") == 1


def test_qc_pictures_of_a_failed_channel(failed_run, tmp_path):
    folder = changed_settings(failed_run, tmp_path / "qc_on",
                              lambda data: data["outputs"]["qc"].update(elbow_plot=True, detection=True))
    pictures = run_results.qc_pictures(folder, "c_corrupt")
    elbow = pictures[0]
    assert elbow.kind == "elbow" and not elbow.setting_off
    assert elbow.why_missing.startswith("Not saved: this channel failed (c_corrupt.tif: the file is damaged")


def test_cellpose_figure_is_listed_for_a_cellpose_run(no_cells_run, tmp_path):
    def change(data):
        data["segmentation"].update(enabled=True, source="cellpose")
        data["outputs"]["qc"].update(cellpose=True)

    folder = changed_settings(no_cells_run, tmp_path / "cellpose", change)
    last = run_results.qc_pictures(folder, "a")[-1]
    assert last.kind == "cellpose" and not last.exists and not last.setting_off
    assert "cells of this image were not found" in last.why_missing


def test_tables_and_files_of_one_image(kit_run):
    tables = run_results.image_tables(kit_run, CROP_NAME)
    assert set(tables) == {"images", "spots", "clusters", "cells"}
    assert len(tables["spots"]) == 692 and len(tables["cells"]) == 44
    names = [item.name for item in run_results.image_files(kit_run, CROP_NAME)]
    assert f"{CROP_NAME}_spots.csv" in names and f"{CROP_NAME}_ch2_final.png" in names
    assert f"{CROP_NAME}_ch2_referencespot.tif" in names


def test_files_of_an_image_leave_out_another_image_with_a_longer_name(tmp_path):
    for name in ("a_ch0_final.png", "a_b_ch0_final.png", "a_cellpose_qc.png"):
        (tmp_path / "qc").mkdir(exist_ok=True)
        (tmp_path / "qc" / name).write_bytes(b"x")
    names = [item.name for item in run_results.image_files(tmp_path, "a")]
    assert names == ["a_cellpose_qc.png", "a_ch0_final.png"]


# ---------------------------------------------------------------------------
# The interactive final view
# ---------------------------------------------------------------------------


def test_final_view_of_the_kit(kit_run):
    source = run_results.image_source(kit_run, CROP_NAME)
    assert source.readable and source.path.name == f"{CROP_NAME}.tif"
    figure, notes = run_results.final_view(kit_run, CROP_NAME, FISH_CHANNEL)
    assert notes == []
    names = {trace.name for trace in figure.data}
    assert {"Cell outlines", "Spots inside cells", "Spots outside cells", "Clusters"} <= names
    assert "44 cells | 692 spots | 6 clusters" in figure.layout.title.text


def test_final_view_when_the_image_is_gone(kit_run, tmp_path):
    folder = changed_settings(kit_run, tmp_path / "moved",
                              lambda data: data["run"]["input"].update(folder=str(tmp_path / "gone")))
    source = run_results.image_source(folder, CROP_NAME)
    assert not source.readable
    assert "is no longer at" in source.problem and str(tmp_path / "gone") in source.problem
    with pytest.raises(ValueError, match="is no longer at"):
        run_results.final_view(folder, CROP_NAME, FISH_CHANNEL)


def test_final_view_of_an_omero_image_is_not_built_yet(kit_run, tmp_path):
    def change(data):
        data["run"]["input"].update(source="omero", folder="")
        data["run"]["input"]["omero"].update(host="omero.example.org", image_ids=[123])

    folder = changed_settings(kit_run, tmp_path / "omero", change)
    source = run_results.image_source(folder, "123_crop")
    assert source.omero_id == 123
    assert source.problem == run_results.OMERO_NOT_YET


def test_final_view_without_the_label_image(kit_run, tmp_path):
    folder = changed_settings(kit_run, tmp_path / "labels_gone",
                              lambda data: data["segmentation"].update(label_folder=str(tmp_path / "gone")))
    figure, notes = run_results.final_view(folder, CROP_NAME, FISH_CHANNEL)
    assert len(notes) == 1 and notes[0].startswith("The cells are not drawn: Label file not found")
    assert "no cells" in figure.layout.title.text


def test_final_view_without_cells(no_cells_run):
    figure, notes = run_results.final_view(no_cells_run, "a", 0)
    assert notes == []
    assert "no cells" in figure.layout.title.text


# ---------------------------------------------------------------------------
# Runs started from the app, and the Help page
# ---------------------------------------------------------------------------


def test_recent_runs_with_a_missing_folder(home, kit_run, tmp_path):
    remember(home, "20261201-150000-aaaaaa", "kept", f"Run folder: {kit_run}\n")
    remember(home, "20261201-151500-bbbbbb", "removed", f"Run folder: {tmp_path / 'removed'}\n")
    remember(home, "20261201-153000-cccccc", "refused", "The settings file was refused.\n")
    choices = run_results.recent_choices()
    assert [choice.usable for choice in choices] == [False, False, True]
    assert choices[0].label.endswith("no run folder yet")
    assert choices[1].label.startswith("removed – ") and choices[1].label.endswith("folder no longer there")
    assert "is no longer there" in choices[1].note
    assert choices[2].folder == kit_run and str(kit_run) in choices[2].label
    assert run_results.programs_folder() == home


def test_versions():
    found = dict(run_results.versions())
    assert found["bigfish-pypeline"] == run_results.__version__
    assert found["numpy"] == outputs.package_versions()["numpy"]
    assert "Python" in found


def test_cellpose_device_sets_the_thread_variables_while_it_looks(monkeypatch):
    for name in batch.THREAD_VARIABLES:
        monkeypatch.setenv(name, "1")
    seen = {}

    def chooser(setting):
        seen["setting"] = setting
        seen["threads"] = {name: os.environ[name] for name in batch.THREAD_VARIABLES}
        return "mps", "Cellpose runs on the Apple GPU (mps), chosen automatically.", []

    found = run_results.cellpose_device(chooser)
    assert seen["setting"] == "auto"
    expected = str(batch.cellpose_threads(os.cpu_count()))
    assert set(seen["threads"].values()) == {expected}
    assert all(os.environ[name] == "1" for name in batch.THREAD_VARIABLES)
    assert found.device == "mps" and found.words == "Apple graphics (mps)"


def test_cellpose_device_problem_is_plain():
    def chooser(setting):
        raise RuntimeError("no torch")

    found = run_results.cellpose_device(chooser)
    assert found.device is None
    assert found.report == "The device could not be found: no torch"
