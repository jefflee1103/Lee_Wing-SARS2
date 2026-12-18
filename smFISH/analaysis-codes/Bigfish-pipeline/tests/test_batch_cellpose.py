"""Tests for batch runs that segment the cells with Cellpose in the main process.

Most tests use stand-ins for the Cellpose model (tests/cellpose_standin.py), so
neither Cellpose's model file nor a GPU is needed. The test marked `cellpose`
uses the real model.
"""

import json
import os
import shutil
import signal
import subprocess
import sys
import textwrap
import threading
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import tifffile

from batch_helpers import fake_process_image
from bigfish_pypeline import batch, cli, io, segmentation
from bigfish_pypeline.config import load_config, save_config
from cellpose_standin import BlockingModel, FailingModel, StandInModel
from conftest import CROP_NAME
from test_batch_run import (
    KEY,
    FakeConn,
    OwnedConn,
    generated_image,
    local_config,
    log_text,
    no_password,
    omero_config,
    omero_info,  # noqa: F401  (fixture)
    progress,
    read_table,
    run_info,
    same_tables,
    tiny_images,
    with_changes,
)

LABELS = batch.LABEL_FOLDER_NAME
TEMPORARY_LABELS = batch.TEMPORARY_LABEL_FOLDER_NAME
CPU_REPORT = "Cellpose runs on the CPU, as set in the config."


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def cpu_device(setting):
    """Stand-in for segmentation.choose_device: always the CPU, with its warning."""
    return "cpu", CPU_REPORT, [segmentation.CPU_WARNING]


def loader_for(model, loads=None):
    """Stand-in for segmentation.load_cellpose_model that gives `model`."""
    def load(model_name, device, threads=None):
        if loads is not None:
            loads.append({"model_name": model_name, "device": device, "threads": threads})
        return model
    return load


def run_cellpose(config, model, loads=None, **arguments):
    return batch.run_batch(config, device_chooser=cpu_device, model_loader=loader_for(model, loads),
                           **arguments)


def with_cellpose(config, label_images=True, qc=True, **settings):
    """Copy of a config that segments with Cellpose."""
    def change(data):
        data["segmentation"].update(enabled=True, source="cellpose", label_folder="", **settings)
        data["outputs"]["label_images"] = label_images
        data["outputs"]["qc"]["cellpose"] = qc
    return with_changes(config, change)


def label_files(folder):
    folder = Path(folder)
    return sorted(path.name for path in folder.iterdir()) if folder.is_dir() else []


def qc_files(run_folder):
    return label_files(run_folder / "qc")


def image_rows(run_folder, name):
    """Rows of the images table for one image, every value read as text."""
    images = pd.read_csv(run_folder / "images.csv", keep_default_na=False, dtype=str)
    return images[images["image"] == name]


# ---------------------------------------------------------------------------
# Test kit with a stand-in model, one and two workers
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def kit(crop_config_path, test_kit_folder, tmp_path_factory):
    """The test kit crop and one generated image, set up for Cellpose."""
    folder = tmp_path_factory.mktemp("cellpose_kit_input")
    shutil.copy(test_kit_folder / f"{CROP_NAME}.tif", folder)
    generated_image(folder / "zz_generated.tif", n_channels=3)
    output = tmp_path_factory.mktemp("cellpose_kit_output")

    def change(data):
        data["run"]["input"].update(folder=str(folder), filter="")
        data["run"]["output_folder"] = str(output)

    return with_cellpose(with_changes(load_config(crop_config_path), change))


@pytest.fixture(scope="module")
def kit_runs(kit):
    runs = {}
    for workers in (1, 2):
        model = StandInModel(n_cells=3)
        loads = []
        config = with_changes(kit, lambda data: data["run"].update(workers=workers))
        runs[workers] = (run_cellpose(config, model, loads), model, loads)
    return runs


def test_kit_one_and_two_workers(kit_runs):
    (one, model, loads), (two, _, _) = kit_runs[1], kit_runs[2]
    for result in (one, two):
        assert result.status == "finished", result.message
        folder = result.run_folder
        for name in ("images.csv", "spots.csv", "clusters.csv", "cells.csv"):
            assert (folder / name).is_file(), name
        assert label_files(folder / LABELS) == [f"{CROP_NAME}_seglabels.tif", "zz_generated_seglabels.tif"]
        assert [name for name in qc_files(folder) if name.endswith("_cellpose_qc.png")] == [
            f"{CROP_NAME}_cellpose_qc.png", "zz_generated_cellpose_qc.png"]
        assert not (folder / TEMPORARY_LABELS).exists()
        assert progress(folder)["status"] == "finished"
        assert progress(folder)["segmenting"] is None
        assert run_info(folder, "finished")["cellpose_device"] == "cpu"
    same_tables(one.run_folder, two.run_folder)

    # the model is loaded once and every image is segmented once, with the config's settings
    assert loads == [{"model_name": "cpsam_v2", "device": "cpu",
                      "threads": batch.cellpose_threads(os.cpu_count())}]
    assert len(model.calls) == 2
    assert model.calls[0]["x"].shape == (384, 384)
    assert model.calls[0]["flow_threshold"] == 0.4 and model.calls[0]["do_3D"] is False

    labels = tifffile.imread(one.run_folder / LABELS / f"{CROP_NAME}_seglabels.tif")
    assert labels.shape == (384, 384) and labels.dtype == np.uint32

    images = read_table(one.run_folder, "images")
    assert list(images["segmentation_source"]) == ["cellpose", "cellpose"]
    assert list(images["segmentation_status"]) == ["done", "done"]
    assert list(images["n_cells"]) == [3, 3]
    cells = read_table(one.run_folder, "cells")
    assert sorted(cells.loc[cells["image"] == CROP_NAME, "cell_id"]) == [1, 2, 3]
    assert (read_table(one.run_folder, "spots")["cell_id"] > 0).any()


def test_kit_final_qc_with_the_runs_own_labels(kit, kit_runs, tmp_path):
    for name in (f"{CROP_NAME}_ch2_final.png", "zz_generated_ch2_final.png"):
        assert name in qc_files(kit_runs[1][0].run_folder)
    config = with_changes(kit, lambda data: (
        data["outputs"]["qc"].update(final="html"),
        data["run"].update(output_folder=str(tmp_path / "out")),
    ))
    result = run_cellpose(config, StandInModel(n_cells=3))
    assert result.status == "finished", result.message
    files = qc_files(result.run_folder)
    assert f"{CROP_NAME}_ch2_final.html" in files and "plotly.min.js" not in files
    assert not any(name.endswith("_final.png") for name in files)
    page = (result.run_folder / "qc" / f"{CROP_NAME}_ch2_final.html").read_text(encoding="utf-8")
    # the three cells of the stand-in model's label image, and their counts from cells.csv
    assert "3 cells" in page and "692 spots" in page
    assert "Spots in clusters: %{customdata[2]:.0f}" in page
    cells = read_table(result.run_folder, "cells")
    assert sorted(cells.loc[cells["image"] == CROP_NAME, "cell_id"]) == [1, 2, 3]
    assert "Cellpose QC figure" in log_text(result.run_folder)


def test_kit_labels_reused_as_label_files(kit_runs, tmp_path):
    first = kit_runs[1][0].run_folder
    label_folder = first / LABELS
    config = load_config(first / "run_config.yaml").without_resolved()
    config = with_changes(config, lambda data: (
        data["segmentation"].update(source="label_files", label_folder=str(label_folder)),
        data["run"].update(output_folder=str(tmp_path / "out")),
    ))
    result = batch.run_batch(config)
    assert result.status == "finished", result.message
    second = result.run_folder

    for kind in ("spots", "clusters", "cells"):
        pd.testing.assert_frame_equal(read_table(first, kind), read_table(second, kind))
    images = read_table(second, "images")
    assert list(images["segmentation_source"]) == ["label_files", "label_files"]
    assert list(images["n_cells"]) == list(read_table(first, "images")["n_cells"])

    # label files given by the user are named, not copied
    assert not (second / LABELS).exists()
    assert f"Label folder: {label_folder}" in log_text(second)
    assert load_config(second / "run_config.yaml").segmentation.label_folder == str(label_folder)


def test_kit_without_label_images(kit, kit_runs):
    config = with_cellpose(with_changes(kit, lambda data: data["run"].update(workers=2)), label_images=False)
    result = run_cellpose(config, StandInModel(n_cells=3))
    assert result.status == "finished", result.message
    folder = result.run_folder
    assert not (folder / LABELS).exists()
    assert not (folder / TEMPORARY_LABELS).exists()
    first = kit_runs[1][0].run_folder
    for kind in ("spots", "clusters", "cells"):
        pd.testing.assert_frame_equal(read_table(first, kind), read_table(folder, kind))
    assert "Label images: not kept (`outputs.label_images` is off)" in log_text(folder)


def test_kit_log(kit_runs):
    text = log_text(kit_runs[1][0].run_folder)
    for expected in (
        "Segmentation: Cellpose model cpsam_v2 on channel 0 (max projection | rolling ball 200 px).",
        CPU_REPORT,
        f"Warning: {segmentation.CPU_WARNING}",
        f"it uses {batch._count(batch.cellpose_threads(os.cpu_count()), 'processor thread')}.",
        f"Label images: saved in {kit_runs[1][0].run_folder / LABELS}",
        f"{CROP_NAME}: segmenting with Cellpose",
        f"{CROP_NAME}: segmented with Cellpose in ",
        "3 cells (",
        f"{CROP_NAME}, channel 2: done, threshold 18, 692 spots, 6 clusters, 3 cells",
        "Summary: 2 of 2 images finished",
    ):
        assert expected in text, expected
    # each image is segmented before its worker starts
    assert text.index(f"{CROP_NAME}: segmented with") < text.index(f"{CROP_NAME}: started")


# ---------------------------------------------------------------------------
# Cancel during a segmentation
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("how, label_images", [("file", True), ("file", False), ("ctrl_c", False)])
def test_cancel_during_segmentation(tmp_path, how, label_images):
    folder = tiny_images(tmp_path / "input", ["a", "b", "c"])
    config = with_cellpose(local_config(folder, tmp_path / "out"), label_images=label_images)
    model = BlockingModel(block_from=2, n_cells=2)
    seen = {}

    # Once `a` has finished, `b` is being segmented and its `eval` is waiting.
    def show(text):
        if text.startswith("Run folder: "):
            seen["run_folder"] = Path(text[len("Run folder: "):])
        if text == "a: finished":
            assert model.waiting.wait(30)
            seen["progress"] = progress(seen["run_folder"])
            seen["cancelled_at"] = time.monotonic()
            if how == "file":
                (seen["run_folder"] / batch.CANCEL_NAME).write_text("", encoding="utf-8")
            else:
                signal.raise_signal(signal.SIGINT)

    try:
        result = run_cellpose(config, model, image_function=fake_process_image, show=show)
        took = time.monotonic() - seen["cancelled_at"]
        assert result.status == "cancelled"
        assert ("Ctrl+C" if how == "ctrl_c" else "cancel") in result.message
        assert took < 5
        assert not model.returned.is_set()  # Cellpose was still busy with `b`
        assert len(model.calls) == 1  # `b` has not returned; `c` was never started
    finally:
        model.release.set()

    run_folder = result.run_folder
    assert seen["progress"]["segmenting"] == "b"
    assert progress(run_folder)["status"] == "cancelled"
    assert progress(run_folder)["segmenting"] is None
    assert list(dict.fromkeys(read_table(run_folder, "images")["image"])) == ["a"]
    text = log_text(run_folder)
    assert "Discarded (in progress): b (being segmented)" in text
    assert "c: segmenting" not in text
    info = run_info(run_folder, "cancelled")
    assert info["message"] == result.message
    assert info["cellpose_device"] == "cpu"

    # once Cellpose has finished `b`, nothing of it is written
    assert model.returned.wait(10)
    time.sleep(0.5)
    if label_images:
        assert label_files(run_folder / LABELS) == ["a_seglabels.tif"]
    else:
        assert not (run_folder / LABELS).exists()
    assert not (run_folder / TEMPORARY_LABELS).exists()
    assert qc_files(run_folder) == ["a_cellpose_qc.png"]
    assert sorted(path.name for path in (run_folder / "per_image").iterdir()) == ["a_images.csv", "a_spots.csv"]


def test_progress_written_during_a_long_segmentation(tmp_path, monkeypatch):
    monkeypatch.setattr(batch, "PROGRESS_INTERVAL_S", 0.5)
    folder = tiny_images(tmp_path / "input", ["a", "b"])
    config = with_cellpose(local_config(folder, tmp_path / "out"), qc=False)
    model = BlockingModel(block_from=2, n_cells=2)
    seen = {"updates": set()}

    def show(text):
        if text.startswith("Run folder: "):
            seen["run_folder"] = Path(text[len("Run folder: "):])

    # While `b` is segmented, a second thread reads progress.json for 3.5 s, then lets Cellpose go on.
    def watch():
        assert model.waiting.wait(60)
        end = time.monotonic() + 3.5
        while time.monotonic() < end:
            try:
                state = progress(seen["run_folder"])
            except (OSError, json.JSONDecodeError):
                state = {}
            if state.get("segmenting") == "b":
                seen["updates"].add(state["updated"])
            time.sleep(0.1)
        model.release.set()

    watcher = threading.Thread(target=watch, daemon=True)
    watcher.start()
    try:
        result = run_cellpose(config, model, image_function=fake_process_image, show=show)
    finally:
        model.release.set()
        watcher.join(10)
    assert result.status == "finished", result.message
    assert len(seen["updates"]) >= 2  # renewed while `b` was segmented
    assert "b: segmented with Cellpose" in log_text(result.run_folder)
    assert "a: finished" in log_text(result.run_folder)


# ---------------------------------------------------------------------------
# Stopped worker, failures and no cells
# ---------------------------------------------------------------------------


def test_stopped_worker_is_retried_with_its_label_file(tmp_path):
    folder = tiny_images(tmp_path / "input", ["a", "b_crash_once", "c"])
    config = with_cellpose(local_config(folder, tmp_path / "out", workers=2), label_images=False, qc=False)
    model = StandInModel(n_cells=2)
    result = run_cellpose(config, model, image_function=fake_process_image)
    assert result.status == "finished", result.message
    images = read_table(result.run_folder, "images")
    assert list(dict.fromkeys(images["image"])) == ["a", "b_crash_once", "c"]
    assert (images["segmentation_status"] == "done").all()
    assert (images["n_cells"] == 2).all()
    assert len(model.calls) == 3  # not segmented again for the retry
    assert "b_crash_once will be tried once more" in log_text(result.run_folder)
    assert not (result.run_folder / TEMPORARY_LABELS).exists()


@pytest.fixture
def generated_folder(tmp_path):
    folder = tmp_path / "input"
    folder.mkdir()
    for seed, name in enumerate(("a", "b", "c")):
        generated_image(folder / f"{name}.tif", seed=seed)
    return folder


def test_failed_segmentation_keeps_the_spots(generated_folder, tmp_path):
    config = with_cellpose(local_config(generated_folder, tmp_path / "out", workers=2), qc=False)
    model = FailingModel(fail_on=(2,), n_cells=2)
    result = run_cellpose(config, model)
    assert result.status == "finished", result.message
    run_folder = result.run_folder

    failed = image_rows(run_folder, "b")
    reason = "Cellpose could not segment the image (RuntimeError: the stand-in model failed)"
    assert list(failed["status"]) == ["done", "done"]
    assert list(failed["segmentation_source"]) == ["cellpose", "cellpose"]
    assert list(failed["segmentation_status"]) == ["failed", "failed"]
    assert list(failed["n_cells"]) == ["", ""]
    assert all(f"no cell results: segmentation failed: {reason}" in text for text in failed["warnings"])
    for name in ("a", "c"):
        rows = image_rows(run_folder, name)
        assert list(rows["segmentation_status"]) == ["done", "done"]
        assert list(rows["n_cells"]) == ["2", "2"]

    assert "b" in set(read_table(run_folder, "spots")["image"])
    assert "b" not in set(read_table(run_folder, "cells")["image"])
    assert label_files(run_folder / LABELS) == ["a_seglabels.tif", "c_seglabels.tif"]
    text = log_text(run_folder)
    assert f"b: segmentation failed: {reason}" in text
    assert "SegmentationError" not in text.split("Traceback")[0]
    assert "Traceback" in text  # the full details


def test_unreadable_segmentation_channel(generated_folder, tmp_path, monkeypatch):
    read_channel = io.read_channel

    def failing_read(path, layout, channel):
        if Path(path).stem == "c":
            raise io.ImageReadError("c.tif: the pixel data cannot be read (stand-in)")
        return read_channel(path, layout, channel)

    # only the main process is changed: the workers read the FISH channels as usual
    monkeypatch.setattr(batch.io, "read_channel", failing_read)
    config = with_cellpose(local_config(generated_folder, tmp_path / "out"), qc=False)
    result = run_cellpose(config, StandInModel(n_cells=2))
    assert result.status == "finished", result.message
    rows = image_rows(result.run_folder, "c")
    assert list(rows["status"]) == ["done", "done"]
    assert list(rows["segmentation_status"]) == ["failed", "failed"]
    assert "c: segmentation failed: c.tif: the pixel data cannot be read (stand-in)" in log_text(result.run_folder)


def test_no_cells(generated_folder, tmp_path):
    config = with_cellpose(local_config(generated_folder, tmp_path / "out"))
    result = run_cellpose(config, StandInModel(n_cells=0))
    assert result.status == "finished", result.message
    images = pd.read_csv(result.run_folder / "images.csv", keep_default_na=False)
    assert (images["status"] == "done").all()
    assert (images["segmentation_status"] == "done").all()
    assert (images["n_cells"] == 0).all()
    assert images["warnings"].str.contains(segmentation.NO_CELLS_WARNING, regex=False).all()
    assert (read_table(result.run_folder, "spots")["cell_id"] == -1).all()
    cells = result.run_folder / "cells.csv"
    assert not cells.exists() or len(pd.read_csv(cells)) == 0
    assert f"a: warning: {segmentation.NO_CELLS_WARNING}" in log_text(result.run_folder)
    assert "0 cells (" in log_text(result.run_folder)


def test_failed_qc_figure_does_not_fail_the_image(generated_folder, tmp_path, monkeypatch):
    from bigfish_pypeline import qc

    def broken(*args, **kwargs):
        raise ValueError("no figure today")

    monkeypatch.setattr(qc, "write_cellpose_qc", broken)
    config = with_cellpose(local_config(generated_folder, tmp_path / "out"))
    result = run_cellpose(config, StandInModel(n_cells=2))
    assert result.status == "finished", result.message
    images = read_table(result.run_folder, "images")
    assert (images["segmentation_status"] == "done").all()
    assert (images["n_cells"] == 2).all()
    warning = "the Cellpose QC figure could not be written: ValueError: no figure today"
    assert f"a: warning: {warning}" in log_text(result.run_folder)
    assert images["warnings"].str.contains(warning, regex=False).all()


# ---------------------------------------------------------------------------
# Problems before processing, `check` and loaded packages
# ---------------------------------------------------------------------------


def test_unknown_model_stops_before_processing(tmp_path):
    folder = tiny_images(tmp_path / "input", ["a"])
    config = with_cellpose(local_config(folder, tmp_path / "out"))
    config = with_changes(config, lambda data: data["segmentation"]["cellpose"].update(model="cpsam_v9"))
    with pytest.raises(batch.BatchError) as raised:
        batch.run_batch(config, device_chooser=cpu_device, image_function=fake_process_image)
    message = str(raised.value)
    assert message.startswith("Unknown Cellpose model 'cpsam_v9'")
    assert "CellposeSetupError" not in message
    assert not (tmp_path / "out").exists()


def test_device_that_does_not_work_stops_before_processing(tmp_path, monkeypatch):
    monkeypatch.setattr(segmentation, "_device_available", lambda name: name == "cpu")
    folder = tiny_images(tmp_path / "input", ["a"])
    config = with_cellpose(local_config(folder, tmp_path / "out"), device="cuda")
    loads = []
    with pytest.raises(batch.BatchError) as raised:
        batch.run_batch(config, model_loader=loader_for(StandInModel(), loads),
                        image_function=fake_process_image)
    assert str(raised.value) == (
        "`device: cuda` is set in the config, but the NVIDIA GPU (cuda) is not available on "
        "this computer. Use `device: auto` or `device: cpu` instead."
    )
    assert loads == []
    assert not (tmp_path / "out").exists()


def test_check_does_not_load_the_model(tmp_path, monkeypatch, capsys):
    def must_not_run(*args, **kwargs):
        raise AssertionError("not to be called by `check`")

    monkeypatch.setattr(segmentation, "choose_device", must_not_run)
    monkeypatch.setattr(segmentation, "load_cellpose_model", must_not_run)
    folder = tiny_images(tmp_path / "input", ["a"])
    settings = tmp_path / "settings.yaml"
    save_config(with_cellpose(local_config(folder, tmp_path / "out")), settings)
    assert cli.main(["check", str(settings)]) == cli.EXIT_OK
    out = capsys.readouterr().out
    assert "Cell results: yes, cells found by Cellpose (model cpsam_v2, channel 0, device: auto)" in out
    assert "Label images: saved in `labels/` in the run folder" in out
    assert not (tmp_path / "out").exists()


def test_check_stops_when_the_segmentation_channel_is_missing(tmp_path, capsys):
    folder = tiny_images(tmp_path / "input", ["a"])
    settings = tmp_path / "settings.yaml"
    save_config(with_cellpose(local_config(folder, tmp_path / "out"), channel=7), settings)
    assert cli.main(["check", str(settings)]) == cli.EXIT_PROBLEM
    assert "channel 7 does not exist" in capsys.readouterr().err


def run_script(tmp_path, source, *arguments, timeout=180):
    """Run a Python script in a fresh process; returns its printed output."""
    script = tmp_path / "script.py"
    script.write_text(textwrap.dedent(source), encoding="utf-8")
    environment = dict(os.environ)
    environment["PYTHONPATH"] = os.pathsep.join(
        [str(Path(__file__).parent)] + ([environment["PYTHONPATH"]] if environment.get("PYTHONPATH") else [])
    )
    done = subprocess.run([sys.executable, str(script), *map(str, arguments)], capture_output=True,
                          text=True, timeout=timeout, env=environment, cwd=tmp_path)
    assert done.returncode == 0, done.stdout + done.stderr
    return done.stdout


def test_cellpose_and_torch_not_loaded_without_cellpose(tmp_path):
    folder = tmp_path / "input"
    folder.mkdir()
    generated_image(folder / "a.tif")
    labels = tmp_path / "labels"
    labels.mkdir()
    tifffile.imwrite(labels / "a_seglabels.tif", np.ones((64, 64), dtype=np.uint16))
    base = local_config(folder, tmp_path / "out")
    save_config(with_cellpose(base), tmp_path / "cellpose.yaml")
    save_config(with_changes(base, lambda data: data["segmentation"].update(
        enabled=True, source="label_files", label_folder=str(labels))), tmp_path / "label_files.yaml")

    output = run_script(tmp_path, """
        import sys
        from bigfish_pypeline import batch, cli
        from bigfish_pypeline.config import load_config

        def loaded():
            return [name for name in ("cellpose", "torch") if name in sys.modules]

        if __name__ == "__main__":
            assert loaded() == [], loaded()
            assert cli.main(["check", "cellpose.yaml"]) == 0
            assert loaded() == [], loaded()
            result = batch.run_batch(load_config("label_files.yaml"))
            assert result.status == "finished", result.message
            assert loaded() == [], loaded()
            print("nothing loaded")
            print(result.run_folder)
    """)
    assert "nothing loaded" in output
    # the record still holds the versions of the packages that were not loaded
    info = run_info(Path(output.strip().splitlines()[-1]), "finished")
    assert info["cellpose_device"] == "not used"
    for name in ("cellpose", "torch"):
        assert info["package_versions"][name] != "not available"


QC_OFF = {"elbow_plot": False, "detection": False, "reference_spot": False, "cellpose": False,
          "final": "none"}

WORKER_MODULES_SCRIPT = """
    import sys
    from bigfish_pypeline import batch
    from bigfish_pypeline.config import load_config

    MODULES = ("cellpose", "torch", "matplotlib", "plotly")

    def process_image(config, image_name, image_source, run_folder, **arguments):
        # the real function, then the packages loaded in the worker, as a log line
        result = batch.process_image(config, image_name, image_source, run_folder, **arguments)
        loaded = [name for name in MODULES if name in sys.modules]
        result["log_lines"].append(f"{image_name}: worker loaded {loaded}")
        return result

    if __name__ == "__main__":
        import script
        result = batch.run_batch(load_config(sys.argv[1]), image_function=script.process_image)
        assert result.status == "finished", result.message
        print(result.run_folder)
"""


@pytest.mark.parametrize("qc, loaded", [
    ({"elbow_plot": True, "detection": True, "reference_spot": True, "final": "html"},
     ["matplotlib", "plotly"]),
    (QC_OFF, []),
])
def test_workers_with_qc_files_load_neither_cellpose_nor_torch(tmp_path, qc, loaded):
    folder = tmp_path / "input"
    folder.mkdir()
    generated_image(folder / "a.tif")
    labels = tmp_path / "labels"
    labels.mkdir()
    tifffile.imwrite(labels / "a_seglabels.tif", np.ones((64, 64), dtype=np.uint16))
    config = with_changes(local_config(folder, tmp_path / "out"), lambda data: (
        data["segmentation"].update(enabled=True, source="label_files", label_folder=str(labels)),
        data["outputs"]["qc"].update(qc),
    ))
    save_config(config, tmp_path / "settings.yaml")
    output = run_script(tmp_path, WORKER_MODULES_SCRIPT, "settings.yaml")
    run_folder = Path(output.strip().splitlines()[-1])
    assert f"a: worker loaded {loaded}" in log_text(run_folder)
    assert bool(qc_files(run_folder)) == bool(loaded)


# ---------------------------------------------------------------------------
# Threads and memory
# ---------------------------------------------------------------------------

THREAD_SCRIPT = """
    import json, os, sys, threading, time
    from bigfish_pypeline import batch, segmentation
    from bigfish_pypeline.config import parse_config

    if sys.argv[1] == "variables_first":
        for name in batch.THREAD_VARIABLES:
            os.environ[name] = "1"

    config = parse_config({
        "config_version": 1,
        "image": {"axes": "ZCYX", "voxel_size_nm": {"z": 200, "yx": 65}},
        "channels": [{"index": 1}],
        "segmentation": {"enabled": True, "source": "cellpose", "device": "cpu"},
    })

    def loader(model_name, device, threads=None):
        # the real function, with Cellpose's model class replaced so that no model is read
        from cellpose import models
        models.CellposeModel = lambda **settings: "model"
        return segmentation.load_cellpose_model(model_name, device, threads=threads)

    setup = batch.prepare_cellpose(config, model_loader=loader)
    batch._set_thread_variables()  # as the run does before the workers start
    import torch

    found = {}

    def work():
        found["threads"] = torch.get_num_threads()
        image = torch.randn(1, 32, 512, 512)
        layer = torch.nn.Conv2d(32, 32, 3)
        with torch.no_grad():
            layer(image)
            wall, cpu = time.perf_counter(), time.process_time()
            for _ in range(6):
                layer(image)
            found["cpu_per_wall"] = (time.process_time() - cpu) / (time.perf_counter() - wall)

    thread = threading.Thread(target=work)
    thread.start()
    thread.join()
    found["variables"] = [os.environ[name] for name in batch.THREAD_VARIABLES]
    found["expected"] = setup.threads
    print(json.dumps(found))
"""


@pytest.mark.parametrize("order", ["torch_first", "variables_first"])
def test_cellpose_threads_with_the_worker_variables(tmp_path, order):
    """With the real PyTorch, Cellpose keeps its threads although the thread variables are 1."""
    found = json.loads(run_script(tmp_path, THREAD_SCRIPT, order).strip().splitlines()[-1])
    assert found["variables"] == ["1", "1", "1"]
    assert found["expected"] == batch.cellpose_threads(os.cpu_count())
    assert found["threads"] == found["expected"]
    if found["expected"] >= 2:
        assert found["cpu_per_wall"] > 1.4, found


def test_auto_workers_keep_more_memory_free_with_cellpose():
    channel = 2048 * 2048 * 35
    without = batch.choose_workers("auto", 10, channel, 8, 17e9)
    with_cellpose_on = batch.choose_workers("auto", 10, channel, 8, 17e9, cellpose=True)
    assert without[0] == 2  # (17 − 2) GB ÷ 5.6 GB
    assert with_cellpose_on[0] == 2  # (17 − 5) GB ÷ 5.6 GB
    assert batch.choose_workers("auto", 10, channel, 8, 14e9)[0] == 2
    assert batch.choose_workers("auto", 10, channel, 8, 14e9, cellpose=True)[0] == 1
    assert "for the Cellpose model" in with_cellpose_on[1]
    assert batch.memory_reserve(True) == batch.MEMORY_RESERVE + batch.CELLPOSE_MEMORY_RESERVE
    with pytest.raises(batch.BatchError, match="for the Cellpose model"):
        batch.choose_workers("auto", 10, channel, 8, 4e9, total_memory=9e9, cellpose=True)


def test_workers_auto_uses_the_cellpose_reserve_in_the_log(tmp_path, monkeypatch):
    from types import SimpleNamespace

    monkeypatch.setattr(batch.psutil, "virtual_memory", lambda: SimpleNamespace(available=64e9, total=64e9))
    folder = tiny_images(tmp_path / "input", ["a"])
    config = with_cellpose(local_config(folder, tmp_path / "out", workers="auto"), qc=False)
    result = run_cellpose(config, StandInModel(), image_function=fake_process_image)
    assert "kept free (including 3.0 GB for the Cellpose model)" in log_text(result.run_folder)


def workers_line(run_folder):
    [line] = [line for line in log_text(run_folder).splitlines() if "Workers: " in line]
    return line


@pytest.mark.parametrize("device", ["auto", "cpu"])
def test_workers_auto_leaves_cores_to_cellpose_on_the_cpu(tmp_path, monkeypatch, device):
    from types import SimpleNamespace

    monkeypatch.setattr(batch.psutil, "virtual_memory", lambda: SimpleNamespace(available=64e9, total=64e9))
    monkeypatch.setattr(batch.os, "cpu_count", lambda: 6)
    folder = tiny_images(tmp_path / "input", ["a", "b", "c"])
    config = with_cellpose(local_config(folder, tmp_path / "out", workers="auto"), qc=False, device=device)
    result = run_cellpose(config, StandInModel(), image_function=fake_process_image)
    assert result.status == "finished", result.message
    line = workers_line(result.run_folder)
    if device == "cpu":
        # known before the run: two cores are left for workers beside the four Cellpose threads
        assert "Workers: 2 workers, chosen automatically: 6 processor cores (4 left for Cellpose on the CPU)" in line
    else:
        # the device is chosen after the workers are counted
        assert "Workers: 3 workers, chosen automatically: 6 processor cores (one left for the main process)" in line
        assert line.endswith("; lowered to 2 because Cellpose runs on the CPU with 4 threads.")
    assert progress(result.run_folder)["workers"] == 2
    info = run_info(result.run_folder, "finished")
    assert info["workers"] == 2
    assert line.endswith(f"Workers: {info['workers_reason']}.")


def test_workers_set_in_the_config_are_kept_with_cellpose_on_the_cpu(tmp_path, monkeypatch):
    monkeypatch.setattr(batch.os, "cpu_count", lambda: 6)
    folder = tiny_images(tmp_path / "input", ["a", "b", "c"])
    config = with_cellpose(local_config(folder, tmp_path / "out", workers=3), qc=False)
    result = run_cellpose(config, StandInModel(), image_function=fake_process_image)
    assert result.status == "finished", result.message
    assert "Workers: 3 workers, as set in the config." in workers_line(result.run_folder)


# ---------------------------------------------------------------------------
# OMERO, with stand-ins for the server
# ---------------------------------------------------------------------------


def lost_connection(image_id):
    """The error io raises when the connection drops while an OMERO image is read."""
    reason = f"ConnectionLostException: session {KEY}"
    error = io.OmeroConnectionLost(f"OMERO image {image_id}: lost the connection to OMERO ({reason})")
    error.reason = reason
    return error


def _recorded_as_finished(output, image_id):
    """True once the log of the run in `output` holds the line that image `image_id` finished."""
    for log in output.glob("*/run.log"):
        for line in log.read_text(encoding="utf-8").splitlines():
            if line.endswith(": finished") and line.split("  ", 1)[-1].startswith(f"{image_id}_"):
                return True
    return False


def segmentation_reads(monkeypatch, drops=(), ended_after=None, output=None):
    """Stand-ins for reading the segmentation channel in the main process.

    drops: image IDs whose first read finds the connection dropped.
    ended_after: an image ID; reading it waits until the run has recorded the image
        before it as finished (its line in `run.log`), then finds that the session has
        ended. The image's files alone are not enough: a result that the run has not
        recorded yet is not kept when the run stops.
    Returns (reads, joined, detached): the (connection, image ID) of each read, the
    connections made by rejoining, and the connections let go.
    """
    reads, joined, detached = [], [], []
    dropped = set()

    def read_omero_channels(conn, image_id, layout, channels):
        reads.append((conn, image_id))
        if image_id == ended_after:
            deadline = time.monotonic() + 60
            while not _recorded_as_finished(output, image_id - 1) and time.monotonic() < deadline:
                time.sleep(0.05)
            raise io.OmeroSessionEnded("The OMERO session has ended.")
        if image_id in drops and image_id not in dropped:
            dropped.add(image_id)
            raise lost_connection(image_id)
        return {channels[0]: np.ones((2, 16, 16), dtype=np.uint16)}

    def join_session(host, port, key):
        joined.append(FakeConn([]))
        return joined[-1]

    monkeypatch.setattr(io, "read_omero_channels", read_omero_channels)
    monkeypatch.setattr(io, "join_session", join_session)
    monkeypatch.setattr(io, "detach_session", detached.append)
    return reads, joined, detached


def test_omero_segmentation_channel_read_by_the_main_process(tmp_path, omero_info, monkeypatch):  # noqa: F811
    conn = FakeConn([(1, "a.tif"), (2, "b.tif"), (3, "c.tif")])
    reads, joined, detached = segmentation_reads(monkeypatch, drops=[2])
    config = with_cellpose(omero_config(tmp_path / "out", image_ids=[1, 2, 3]))
    result = run_cellpose(config, StandInModel(n_cells=2), omero_conn=conn, image_function=fake_process_image)
    assert result.status == "finished", result.message
    # the connection drops while image 2 is read: the session is rejoined once,
    # and image 3 is read with the new connection
    [rejoined] = joined
    assert reads == [(conn, 1), (conn, 2), (rejoined, 2), (rejoined, 3)]
    assert detached == [conn, rejoined]
    assert not conn.closed and not rejoined.closed
    images = read_table(result.run_folder, "images")
    assert (images["segmentation_status"] == "done").all()
    assert label_files(result.run_folder / LABELS) == ["1_a_seglabels.tif", "2_b_seglabels.tif", "3_c_seglabels.tif"]
    assert ("2_b: OMERO image 2: lost the connection to OMERO (ConnectionLostException: session [hidden]); "
            "rejoining the session and trying again") in log_text(result.run_folder)
    for path in result.run_folder.rglob("*"):
        if path.is_file() and path.suffix in (".csv", ".log", ".json", ".yaml"):
            assert KEY not in path.read_text(encoding="utf-8"), path.name


def test_omero_session_of_the_run_ended_after_a_rejoin(tmp_path, omero_info, monkeypatch):  # noqa: F811
    conn = FakeConn([(1, "a.tif"), (2, "b.tif")])
    monkeypatch.setattr(batch, "_log_in_to_omero", lambda config: conn)
    _, joined, detached = segmentation_reads(monkeypatch, drops=[1])
    config = with_cellpose(omero_config(tmp_path / "out", image_ids=[1, 2]))
    result = run_cellpose(config, StandInModel(n_cells=2), image_function=fake_process_image)
    assert result.status == "finished", result.message
    [rejoined] = joined
    # the run logged in, so it ends the session, through the connection it rejoined with
    assert detached == [conn]
    assert rejoined.closed


def test_omero_session_handed_over_kept_alive_and_ended_after_a_rejoin(tmp_path, omero_info,  # noqa: F811
                                                                      monkeypatch):
    no_password(monkeypatch)
    monkeypatch.setattr(batch, "OMERO_KEEP_ALIVE_SECONDS", 0.02)
    reads, joined, detached = segmentation_reads(monkeypatch, drops=[1])

    def join_session(host, port, key):
        assert key == KEY
        joined.append(OwnedConn([(1, "a.tif"), (2, "b.tif")]))
        return joined[-1]

    monkeypatch.setattr(io, "join_session", join_session)
    config = with_cellpose(omero_config(tmp_path / "out", image_ids=[1, 2]))
    result = run_cellpose(config, StandInModel(n_cells=2), image_function=fake_process_image, omero_key=KEY)
    assert result.status == "finished", result.message
    # the session handed over is joined, then rejoined once after the drop
    taken, rejoined = joined
    assert [(conn is taken, image_id) for conn, image_id in reads] == [(True, 1), (False, 1), (False, 2)]
    assert detached == [taken]
    # the keep-alive follows the connection the run uses, and the session is ended once, through it
    assert rejoined.keep_alives >= 1
    assert taken.ends == 0
    assert rejoined.ends == 1
    count = rejoined.keep_alives
    time.sleep(0.1)
    assert rejoined.keep_alives == count


def test_omero_segmentation_read_twice_lost(tmp_path, omero_info, monkeypatch):  # noqa: F811
    conn = FakeConn([(1, "a.tif"), (2, "b.tif")])
    _, joined, _ = segmentation_reads(monkeypatch, drops=[1])
    first_read = io.read_omero_channels

    def read_omero_channels(read_conn, image_id, layout, channels):
        # the rejoined connection drops too while image 1 is read
        if read_conn is not conn and image_id == 1:
            raise lost_connection(image_id)
        return first_read(read_conn, image_id, layout, channels)

    monkeypatch.setattr(io, "read_omero_channels", read_omero_channels)
    config = with_cellpose(omero_config(tmp_path / "out", image_ids=[1, 2]))
    result = run_cellpose(config, StandInModel(n_cells=2), omero_conn=conn, image_function=fake_process_image)
    assert result.status == "finished", result.message
    images = read_table(result.run_folder, "images")
    status = images.groupby("image")["segmentation_status"].agg(set).to_dict()
    assert status == {"1_a": {"failed"}, "2_b": {"done"}}
    assert len(joined) == 1
    text = log_text(result.run_folder)
    assert ("1_a: segmentation failed: OMERO image 1: lost the connection to OMERO twice "
            "(ConnectionLostException: session [hidden])") in text
    assert KEY not in text


def test_omero_session_ended_during_segmentation(tmp_path, omero_info, monkeypatch):  # noqa: F811
    conn = FakeConn([(1, "a.tif"), (2, "b.tif"), (3, "c.tif")])
    output = tmp_path / "out"
    segmentation_reads(monkeypatch, ended_after=2, output=output)
    config = with_changes(with_cellpose(omero_config(output, image_ids=[1, 2, 3])),
                          lambda data: data["run"].update(workers=1))
    result = run_cellpose(config, StandInModel(n_cells=2), omero_conn=conn, image_function=fake_process_image)
    assert result.status == "stopped"
    assert "Log in again" in result.message
    assert list(dict.fromkeys(read_table(result.run_folder, "images")["image"])) == ["1_a"]
    assert label_files(result.run_folder / LABELS) == ["1_a_seglabels.tif"]
    assert "3_c: segmenting" not in log_text(result.run_folder)


def test_omero_session_ended_when_rejoining_for_segmentation(tmp_path, omero_info, monkeypatch):  # noqa: F811
    conn = FakeConn([(1, "a.tif"), (2, "b.tif")])
    segmentation_reads(monkeypatch, drops=[1])

    def ended(host, port, key):
        raise io.OmeroSessionEnded("The OMERO session has ended.")

    monkeypatch.setattr(io, "join_session", ended)
    config = with_cellpose(omero_config(tmp_path / "out", image_ids=[1, 2]))
    result = run_cellpose(config, StandInModel(n_cells=2), omero_conn=conn, image_function=fake_process_image)
    assert result.status == "stopped"
    assert "Log in again" in result.message
    assert not (result.run_folder / "per_image" / "1_a_images.csv").exists()


# ---------------------------------------------------------------------------
# The real Cellpose model
# ---------------------------------------------------------------------------


@pytest.mark.cellpose
def test_kit_with_the_real_model(kit, tmp_path):
    config = with_changes(kit, lambda data: (
        data["run"]["input"].update(filter=CROP_NAME),
        data["run"].update(output_folder=str(tmp_path / "out")),
    ))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = batch.run_batch(config)
    assert result.status == "finished", result.message
    run_folder = result.run_folder

    labels = tifffile.imread(run_folder / LABELS / f"{CROP_NAME}_seglabels.tif")
    assert labels.shape == (384, 384)
    assert labels.dtype == np.uint32
    assert f"{CROP_NAME}_cellpose_qc.png" in qc_files(run_folder)
    for name in ("images.csv", "spots.csv", "clusters.csv", "cells.csv"):
        assert (run_folder / name).is_file(), name
    images = read_table(run_folder, "images")
    assert list(images["segmentation_source"]) == ["cellpose"]
    assert list(images["segmentation_status"]) == ["done"]

    text = log_text(run_folder)
    assert "Segmentation: Cellpose model cpsam_v2 on channel 0" in text
    assert "Cellpose runs on " in text
    assert f"{CROP_NAME}: segmented with Cellpose in " in text
    assert not [warning for warning in caught if "Sparse invariant checks" in str(warning.message)]


# ---------------------------------------------------------------------------
# Label folder that cannot be made
# ---------------------------------------------------------------------------


def test_label_folder_that_cannot_be_made(tmp_path, monkeypatch, capsys):
    # a folder inside a folder that does not exist cannot be made
    monkeypatch.setattr(batch, "LABEL_FOLDER_NAME", "missing/labels")
    folder = tiny_images(tmp_path / "input", ["a"])
    config = with_cellpose(local_config(folder, tmp_path / "out"))
    with pytest.raises(batch.BatchError, match="The folder for the label images") as raised:
        run_cellpose(config, StandInModel(), image_function=fake_process_image)
    assert raised.value.__context__ is None or raised.value.__suppress_context__
    [run_folder] = (tmp_path / "out").iterdir()
    assert str(run_folder / "missing" / "labels") in str(raised.value)
    text = log_text(run_folder)
    assert "The folder for the label images" in text
    assert "so the run stopped before any image was processed" in text
    info = run_info(run_folder, "stopped")
    assert info["message"] == str(raised.value)

    # from the command: a plain message, no Python error report
    settings = tmp_path / "settings.yaml"
    save_config(with_cellpose(local_config(folder, tmp_path / "again")), settings)
    monkeypatch.setattr(cli, "run_batch", lambda config, **arguments: run_cellpose(
        config, StandInModel(), image_function=fake_process_image, **arguments))
    assert cli.main(["batch", str(settings)]) == cli.EXIT_PROBLEM
    captured = capsys.readouterr()
    assert "Problem: The folder for the label images" in captured.err
    assert "Traceback" not in captured.out + captured.err
    [run_folder] = (tmp_path / "again").iterdir()
    assert sorted(path.name for path in run_folder.iterdir()) == ["per_image", "run.log", "run_info.yaml"]


# ---------------------------------------------------------------------------
# Images marked failed by the runner, label files and the Cellpose QC figure
# ---------------------------------------------------------------------------


def test_image_marked_failed_keeps_its_segmentation(tmp_path):
    """Images lost in two stopped workers: their rows keep the segmentation status
    and warnings, whether the segmentation went well or failed."""
    folder = tiny_images(tmp_path / "input", ["a", "b_crash_always", "c_crash_always", "d"])
    config = with_cellpose(local_config(folder, tmp_path / "out", workers=4), qc=False)
    model = FailingModel(fail_on=(3,), n_cells=0)
    result = run_cellpose(config, model, image_function=fake_process_image)
    assert result.status == "finished", result.message
    run_folder = result.run_folder

    done = image_rows(run_folder, "b_crash_always")
    assert list(done["status"]) == ["failed", "failed"]
    assert set(done["reason"]) == {batch.WORKER_STOPPED_REASON}
    assert list(done["segmentation_source"]) == ["cellpose", "cellpose"]
    assert list(done["segmentation_status"]) == ["done", "done"]
    assert set(done["warnings"]) == {segmentation.NO_CELLS_WARNING}

    failed = image_rows(run_folder, "c_crash_always")
    reason = "Cellpose could not segment the image (RuntimeError: the stand-in model failed)"
    assert list(failed["status"]) == ["failed", "failed"]
    assert list(failed["segmentation_status"]) == ["failed", "failed"]
    assert set(failed["warnings"]) == {f"no cell results: segmentation failed: {reason}"}


class OutcomeSegmenter:
    """Stand-in for batch._Segmenter whose segmentations end as soon as they start.
    For an image with `seg_session_ended` in its name, it reports that the OMERO
    session has ended."""

    def __init__(self, run, setup):
        self.task = None
        self.future = None

    @property
    def busy(self):
        return self.task is not None

    def start(self, task):
        from concurrent.futures import Future

        outcome = {"error": None, "details": None, "session_ended": None, "warnings": [],
                   "notes": [], "n_cells": 0, "seconds": 0.0, "total_seconds": 0.0}
        if "seg_session_ended" in task.image.name:
            outcome["session_ended"] = "The OMERO session has ended."
        self.task, self.future = task, Future()
        self.future.set_result(outcome)

    def take(self):
        if self.task is None or not self.future.done():
            return None, None
        task, outcome = self.task, self.future.result()
        self.task = self.future = None
        return task, outcome

    def abandon(self):
        task, self.task, self.future = self.task, None, None
        return task


def test_stop_from_the_segmentation_takes_no_worker_result_of_the_same_pass(tmp_path, monkeypatch):
    """The Cellpose step reports that the OMERO session has ended in the same pass
    as a worker's result: that result is not kept and its files are removed."""
    from test_batch_run import InProcessPool

    monkeypatch.setattr(batch, "_Segmenter", OutcomeSegmenter)
    monkeypatch.setattr(batch, "_WorkerPool", InProcessPool)
    folder = tiny_images(tmp_path / "input", ["a", "b_seg_session_ended", "c"])
    config = with_cellpose(local_config(folder, tmp_path / "out", workers=2), qc=False)
    shown = []
    result = run_cellpose(config, StandInModel(n_cells=0), image_function=fake_process_image,
                          show=shown.append)
    assert result.status == "stopped"
    assert result.message == batch.OMERO_SESSION_ENDED_MESSAGE
    run_folder = result.run_folder
    text = log_text(run_folder)
    assert "a: started" in text
    assert "a: finished" not in text
    assert "Discarded (in progress): a" in text
    assert sorted(path.name for path in (run_folder / "per_image").iterdir()) == []
    assert not (run_folder / "images.csv").exists()
    assert shown[-1] == batch.OMERO_SESSION_ENDED_MESSAGE


def test_label_files_carry_the_pixel_size(tmp_path):
    folder = tiny_images(tmp_path / "input", ["a"])
    config = with_cellpose(local_config(folder, tmp_path / "out"), qc=False)
    result = run_cellpose(config, StandInModel(n_cells=2))
    assert result.status == "finished", result.message
    path = result.run_folder / LABELS / "a_seglabels.tif"
    with tifffile.TiffFile(path) as tif:
        page = tif.pages[0]
        numerator, denominator = page.tags["XResolution"].value
        assert numerator / denominator == pytest.approx(1000 / 65, rel=1e-6)
        numerator, denominator = page.tags["YResolution"].value
        assert numerator / denominator == pytest.approx(1000 / 65, rel=1e-6)
        # the unit as Fiji (ImageJ) reads it
        assert tif.imagej_metadata["unit"] == "micron"
        labels = tif.asarray()
    assert labels.dtype == np.uint32
    assert len(np.unique(labels)) == 3
    # the run's own label files are read back as they were written
    assert segmentation.read_label_file(path.parent, "a", labels.shape).tolist() == labels.tolist()


@pytest.mark.parametrize("segmentation_channel, name", [(0, "DAPI"), (1, None)])
def test_cellpose_qc_figure_names_the_channel(tmp_path, monkeypatch, segmentation_channel, name):
    from bigfish_pypeline import qc

    titles = []
    original = qc.draw_cellpose_qc

    def keep(*args, **kwargs):
        figure = original(*args, **kwargs)
        titles.append(figure._suptitle.get_text())
        return figure

    monkeypatch.setattr(qc, "draw_cellpose_qc", keep)
    folder = tiny_images(tmp_path / "input", ["a"])
    config = local_config(folder, tmp_path / "out", channels=[{"index": 0, "name": "DAPI"}, {"index": 1}])
    config = with_cellpose(config, channel=segmentation_channel)
    result = run_cellpose(config, StandInModel(n_cells=2), image_function=fake_process_image)
    assert result.status == "finished", result.message
    [title] = titles
    expected = f"channel {segmentation_channel}" + (f" ({name})" if name else " |")
    assert expected in title.replace("\n", " "), title


def test_pretreatment_text_in_the_order_the_steps_run(tmp_path, monkeypatch):
    """The clip comes after background subtraction, in the Cellpose QC figure title and in `run.log`."""
    from bigfish_pypeline import qc

    titles = []
    original = qc.draw_cellpose_qc

    def keep(*args, **kwargs):
        figure = original(*args, **kwargs)
        titles.append(figure._suptitle.get_text())
        return figure

    monkeypatch.setattr(qc, "draw_cellpose_qc", keep)
    folder = tiny_images(tmp_path / "input", ["a"])
    config = with_cellpose(local_config(folder, tmp_path / "out"), projection="mean",
                           clip={"enabled": True, "value": 100}, median_px=3)
    result = run_cellpose(config, StandInModel(n_cells=2), image_function=fake_process_image)
    assert result.status == "finished", result.message
    text = "mean projection | rolling ball 200 px | clip 100 | median 3 px"
    [title] = titles
    assert text in title.replace("\n", " | "), title
    assert f"Segmentation: Cellpose model cpsam_v2 on channel 0 ({text})." in log_text(result.run_folder)


# ---------------------------------------------------------------------------
# Planes for the segmentation projection
# ---------------------------------------------------------------------------


def plane_problem(name, n_planes, plane):
    return (f"{name}: the image has {n_planes} planes (numbered 0 to {n_planes - 1}), "
            f"so plane {plane} does not exist (`segmentation.z_planes`)")


def test_projection_of_chosen_planes_reaches_cellpose_and_the_records(tmp_path, monkeypatch):
    from bigfish_pypeline import qc

    titles = []
    original = qc.draw_cellpose_qc

    def keep(*args, **kwargs):
        figure = original(*args, **kwargs)
        titles.append(figure._suptitle.get_text())
        return figure

    monkeypatch.setattr(qc, "draw_cellpose_qc", keep)
    folder = tmp_path / "input"
    folder.mkdir()
    generated_image(folder / "a.tif", shape=(8, 64, 64))
    config = with_cellpose(local_config(folder, tmp_path / "out"), z_planes={"first": 2, "last": 5},
                           background={"enabled": False})
    model = StandInModel(n_cells=2)
    result = run_cellpose(config, model, image_function=fake_process_image)
    assert result.status == "finished", result.message

    channel = io.read_channel(folder / "a.tif", "ZCYX", 0)
    [call] = model.calls
    np.testing.assert_array_equal(call["x"], channel[2:6].max(axis=0).astype(np.float32))
    assert not np.array_equal(call["x"], channel.max(axis=0).astype(np.float32))

    text = "max projection of planes 2–5 | no background subtraction"
    [title] = titles
    assert text in title.replace("\n", " | "), title
    assert f"Segmentation: Cellpose model cpsam_v2 on channel 0 ({text})." in log_text(result.run_folder)
    saved = load_config(result.run_folder / "run_config.yaml").segmentation.z_planes
    assert (saved.first, saved.last) == (2, 5)


def test_image_without_the_planes_fails_on_its_own(tmp_path, capsys):
    """An image with too few planes for `segmentation.z_planes` is found from its header
    when the run is planned, listed by `check`, and fails on its own in the run."""
    folder = tmp_path / "input"
    folder.mkdir()
    generated_image(folder / "a_short.tif", shape=(4, 64, 64), seed=1)
    generated_image(folder / "b.tif", shape=(8, 64, 64), seed=2)
    config = with_cellpose(local_config(folder, tmp_path / "out"), z_planes={"first": 2, "last": 6})
    problem = plane_problem("a_short.tif", 4, 6)
    plan = batch.plan_run(config)
    assert plan.problems == [problem, None]

    settings = tmp_path / "settings.yaml"
    save_config(config, settings)
    assert cli.main(["check", str(settings)]) == cli.EXIT_OK
    lines = capsys.readouterr().out.splitlines()
    start = lines.index("Images that cannot be used (1); a run would list them as failed:")
    assert lines[start + 1] == f"  - {problem}"
    [cells_line] = [line for line in lines if line.startswith("Cell results:")]
    assert "channel 0, projection of planes 2–6, device:" in cells_line
    assert not (tmp_path / "out").exists()

    model = StandInModel(n_cells=2)
    result = run_cellpose(config, model)
    assert result.status == "finished", result.message
    assert len(model.calls) == 1
    rows = image_rows(result.run_folder, "a_short")
    assert list(rows["status"]) == ["failed", "failed"]
    assert set(rows["reason"]) == {problem}
    assert set(rows["segmentation_status"]) == {"failed"}
    assert set(rows["warnings"]) == {""}
    rows = image_rows(result.run_folder, "b")
    assert "failed" not in set(rows["status"])
    assert set(rows["segmentation_status"]) == {"done"}
    text = log_text(result.run_folder)
    assert f"a_short: segmentation failed: {problem}" in text
    assert f"a_short: failed: {problem}" in text
    assert label_files(result.run_folder / LABELS) == ["b_seglabels.tif"]


@pytest.mark.parametrize("planes, plane", [({"first": 8}, 8), ({"last": 9}, 9), ({"first": 3, "last": 8}, 8)])
def test_no_image_has_the_planes(tmp_path, planes, plane):
    folder = tmp_path / "input"
    folder.mkdir()
    generated_image(folder / "a.tif", shape=(8, 64, 64))
    config = with_cellpose(local_config(folder, tmp_path / "out"), z_planes=planes)
    with pytest.raises(batch.BatchError) as raised:
        run_cellpose(config, StandInModel(n_cells=2))
    assert str(raised.value) == (
        "None of the images can be used with these settings. The first image: "
        + plane_problem("a.tif", 8, plane)
    )
    assert not (tmp_path / "out").exists()


def test_planes_inside_the_image_are_not_a_problem(tmp_path):
    folder = tmp_path / "input"
    folder.mkdir()
    generated_image(folder / "a.tif", shape=(8, 64, 64))
    config = local_config(folder, tmp_path / "out")
    for planes in ({"first": 7}, {"last": 7}, {"first": 0, "last": 7}, {}):
        assert batch.plan_run(with_cellpose(config, z_planes=planes)).problems == [None]


def test_planes_not_checked_without_cellpose(tmp_path):
    """With label files, or segmentation off, the planes are not used."""
    folder = tmp_path / "input"
    folder.mkdir()
    generated_image(folder / "a.tif", shape=(4, 64, 64))
    labels = tmp_path / "labels"
    labels.mkdir()
    config = local_config(folder, tmp_path / "out")
    label_settings = with_changes(config, lambda data: data["segmentation"].update(
        enabled=True, source="label_files", label_folder=str(labels), z_planes={"first": 10}))
    off = with_changes(config, lambda data: data["segmentation"].update(z_planes={"last": 10}))
    for settings in (label_settings, off):
        assert batch.plan_run(settings).problems == [None]


def test_omero_image_without_the_planes(tmp_path):
    def info(image_id, size_z):
        return io.OmeroImageInfo(
            image_id=image_id, name="x", size_z=size_z, size_c=2, size_t=1, size_y=16, size_x=16,
            pixel_type="uint16", dtype=np.dtype("uint16"), voxel_size_z=200.0,
            voxel_size_y=65.0, voxel_size_x=65.0, channel_names=["a", "b"],
        )

    config = with_cellpose(omero_config(tmp_path / "out", image_ids=[1, 2]), z_planes={"first": 2, "last": 4})
    assert batch._image_problem(config, info(1, 5)) is None
    assert batch._image_problem(config, info(2, 4)) == plane_problem("OMERO image 2", 4, 4)
    with pytest.raises(batch.BatchError, match="The first image: OMERO image 1: the image has 3 planes"):
        batch._image_problems(config, [info(1, 3), info(2, 2)], [None, None])
    assert batch._image_problems(config, [info(1, 3), info(2, 6)], [None, None]) == [
        plane_problem("OMERO image 1", 3, 4), None]


def test_omero_run_with_an_image_without_the_planes(tmp_path, monkeypatch):
    def get_omero_image_info(conn, image_id):
        return io.OmeroImageInfo(
            image_id=image_id, name="x", size_z=2 if image_id == 1 else 4, size_c=2, size_t=1,
            size_y=16, size_x=16, pixel_type="uint16", dtype=np.dtype("uint16"), voxel_size_z=200.0,
            voxel_size_y=65.0, voxel_size_x=65.0, channel_names=["a", "b"],
        )

    monkeypatch.setattr(io, "get_omero_image_info", get_omero_image_info)
    conn = FakeConn([(1, "a.tif"), (2, "b.tif")])
    config = with_cellpose(omero_config(tmp_path / "out", image_ids=[1, 2]), z_planes={"first": 1, "last": 3})
    plan = batch.plan_run(config, omero_conn=conn)
    assert plan.problems == [plane_problem("OMERO image 1", 2, 3), None]
