"""Tests for what the Batch page needs that is not screen (`app_tools`, "The Batch page")."""

from pathlib import Path
from types import SimpleNamespace

import pytest

from bigfish_pypeline import app_tools, batch, cli, runs
from bigfish_pypeline.config import batch_settings, load_config, save_config, update_config
from conftest import CROP_NAME, TEST_DATA
from test_batch_run import local_config, tiny_images

KIT = TEST_DATA / f"{CROP_NAME}_config.yaml"


def kit_values(**changes):
    values = app_tools.batch_values(load_config(KIT))
    values.update(changes)
    return values


# ---------------------------------------------------------------------------
# Reading the settings
# ---------------------------------------------------------------------------


def test_a_settings_file_is_read(tmp_path):
    loaded = app_tools.load_batch_settings(f'  "{KIT}" ')
    assert loaded.ok and loaded.path == KIT
    assert loaded.config == load_config(KIT)


def test_settings_files_that_cannot_be_used_say_why(tmp_path):
    assert app_tools.load_batch_settings("").problem == ["No file given."]
    missing = tmp_path / "missing.yaml"
    assert app_tools.load_batch_settings(str(missing)).problem == [f"The file `{missing}` was not found."]

    broken = tmp_path / "broken.yaml"
    broken.write_text("run: [unclosed\n", encoding="utf-8")
    [line] = app_tools.load_batch_settings(str(broken)).problem
    assert line.startswith("Problem: `broken.yaml` is not a valid settings file near line")

    wrong = tmp_path / "wrong.yaml"
    wrong.write_text(KIT.read_text(encoding="utf-8").replace("workers: 1", "workers: many")
                     .replace("NA: 1.45", "NA: high"), encoding="utf-8")
    lines = app_tools.load_batch_settings(str(wrong)).problem
    assert lines[0] == "2 problems were found:"
    assert len(lines) == 3 and any("run.workers" in line for line in lines)


def test_an_earlier_run_is_read_from_its_folder(tmp_path):
    folder = tmp_path / "run"
    folder.mkdir()
    lines = app_tools.load_run_settings(str(folder)).problem
    assert lines == [f"There is no run_config.yaml in `{folder}`. Choose the folder of a run: it holds "
                     "run_config.yaml, run.log and the tables."]
    config = local_config(tmp_path / "input", tmp_path / "out").with_resolved(["a.tif"], {})
    save_config(config, folder / "run_config.yaml")
    loaded = app_tools.load_run_settings(str(folder))
    assert loaded.ok and loaded.config.resolved.images == ["a.tif"]
    assert app_tools.load_run_settings(str(tmp_path / "nowhere")).problem == [
        f"The folder `{tmp_path / 'nowhere'}` was not found. Check the path, or choose the folder with Browse."]


# ---------------------------------------------------------------------------
# The settings of the batch
# ---------------------------------------------------------------------------


def test_the_values_start_from_the_settings():
    config = load_config(KIT)
    values = app_tools.batch_values(config)
    assert values == {"input_folder": str(TEST_DATA), "filter": CROP_NAME, "extension": ".tif",
                      "output_folder": "", "run_name": "testkit_crop", "workers": 1, "keep_awake": False}
    handover = app_tools.batch_handover(update_config(config, {"run": {"workers": "auto"}}), "/images", "exon",
                                        ".tiff", "/images/a.tiff")
    values = app_tools.batch_values(handover["config"], handover)
    assert (values["input_folder"], values["filter"], values["extension"], values["workers"]) == (
        str(Path("/images").absolute()), "exon", ".tiff", None)


def test_settings_from_the_optimise_page_are_those_it_saves(tmp_path):
    """The batch of the Batch page runs with the settings file the Optimise page saves."""
    config = update_config(load_config(KIT), {"run": {"workers": "auto", "output_folder": str(tmp_path)}})
    config = config.with_resolved([], {2: 18})
    values = app_tools.batch_values(config, app_tools.batch_handover(config, TEST_DATA, CROP_NAME, ".tif",
                                                                     TEST_DATA / f"{CROP_NAME}.tif"))
    made = app_tools.batch_page_config(config, values, from_optimise=True)
    expected = batch_settings(config, input_folder=TEST_DATA, filter=CROP_NAME, output_folder=str(tmp_path),
                              extension=".tif")
    assert made == expected
    assert made.resolved is None


def test_page_values_are_put_on_the_settings(tmp_path):
    values = kit_values(output_folder=f"'{tmp_path}'", run_name="mine", workers=None, keep_awake=True,
                        filter="crop", extension=".tiff")
    made = app_tools.batch_page_config(load_config(KIT), values)
    assert made.run.output_folder == str(tmp_path)
    assert made.run.name == "mine" and made.run.workers == "auto" and made.run.keep_awake
    assert made.run.input.filter == "crop" and made.run.input.extension == ".tiff"
    assert made.full_label_folder() == TEST_DATA
    assert app_tools.batch_page_config(load_config(KIT), kit_values(workers=3)).run.workers == 3


def test_repeat_keeps_the_resolved_block_and_other_images_drop_it(tmp_path):
    earlier = load_config(KIT).with_full_paths().with_resolved([f"{CROP_NAME}.tif"], {2: 18.0})
    values = app_tools.batch_values(earlier)
    values.update(output_folder=str(tmp_path / "again"), workers=2, input_folder=str(tmp_path), filter="x")

    repeated = app_tools.batch_page_config(earlier, values, repeat=True)
    assert repeated.resolved == earlier.resolved
    assert repeated.full_input_folder() == TEST_DATA and repeated.run.input.filter == CROP_NAME
    assert repeated.run.output_folder == str(tmp_path / "again") and repeated.run.workers == 2

    other = app_tools.batch_page_config(earlier, values, repeat=False)
    assert other.resolved is None
    assert other.full_input_folder() == tmp_path and other.run.input.filter == "x"
    same_folder = app_tools.batch_page_config(earlier, app_tools.batch_values(earlier), repeat=False)
    assert same_folder.resolved is None


def test_an_empty_input_folder_from_the_optimise_page_is_refused():
    config = load_config(KIT)
    with pytest.raises(Exception) as error:
        app_tools.batch_page_config(config, kit_values(input_folder=""), from_optimise=True)
    assert app_tools.problem_lines(error.value) == [
        "Problem: Give the input folder: the folder holding the images to analyse."]


# ---------------------------------------------------------------------------
# The checks
# ---------------------------------------------------------------------------


def test_the_checks_are_those_of_the_check_command(tmp_path, monkeypatch):
    # the sentence about the workers names the memory free at that moment
    monkeypatch.setattr(batch.psutil, "virtual_memory", lambda: SimpleNamespace(available=8e9, total=16e9))
    folder = tiny_images(tmp_path / "input", ["a", "b"])
    (folder / "c.tif").write_bytes(b"not an image")
    config = local_config(folder, tmp_path / "out", workers=2)
    found = app_tools.check_batch(config, "my settings")
    assert found.ok
    assert [image["Image"] for image in found.images] == ["a.tif", "b.tif", "c.tif"]
    assert found.images[0]["Problem"] == "" and found.images[2]["Problem"]
    plan = batch.plan_run(config)
    assert found.lines == cli.describe_plan(config, plan, "my settings")
    assert found.lines[0] == "Settings file: my settings"
    assert found.n_workers == 2 and found.workers_reason == plan.workers_reason
    automatic = batch.plan_run(update_config(config, {"run": {"workers": "auto"}}))
    assert (found.suggested_workers, found.suggested_reason) == (automatic.n_workers, automatic.workers_reason)


def test_checks_that_fail_give_the_plain_message(tmp_path):
    empty = tmp_path / "empty"
    empty.mkdir()
    found = app_tools.check_batch(local_config(empty, tmp_path / "out"), "x")
    assert not found.ok and found.images == []
    [line] = found.problem
    assert line.startswith(f"Problem: No images in {empty} match the filter")


def test_the_check_key_follows_the_settings_and_the_folder(tmp_path):
    folder = tiny_images(tmp_path / "input", ["a"])
    config = local_config(folder, tmp_path / "out")
    key = app_tools.check_key(config)
    assert app_tools.check_key(config) == key
    assert app_tools.check_key(update_config(config, {"run": {"workers": 2}})) != key
    import os
    os.utime(folder, (1, 1))
    assert app_tools.check_key(config) != key


# ---------------------------------------------------------------------------
# The progress of a run
# ---------------------------------------------------------------------------


def test_the_progress_in_words():
    view = runs.RunView(run_id="x", name="n", state=runs.RUNNING, progress={
        "status": "running", "step": "images", "n_images": 10, "n_finished": 3, "in_progress": ["a", "b"],
        "segmenting": "c", "calibration": {"total": 0, "finished": 0}, "workers": 2,
    })
    found = app_tools.run_progress(view)
    assert found == app_tools.RunProgress("Running", 0.3, "3 of 10 images finished", "In progress: a, b",
                                          "Finding the cells of: c", None, "Images at once: 2")
    view.progress.update(step="calibration", calibration={"total": 4, "finished": 1}, in_progress=[], segmenting=None)
    assert app_tools.run_progress(view).calibration == "Calibrating the threshold: 1 of 4 images"
    view.state = runs.FINISHED
    ended = app_tools.run_progress(view)
    assert ended.state == "Finished" and ended.in_progress is None and ended.calibration is None
    assert app_tools.run_progress(runs.RunView(run_id="x", name="", state=runs.STARTING)) == app_tools.RunProgress(
        "Getting ready", None, None, None, None, None, None)


def test_the_time_of_a_run():
    from datetime import datetime, timedelta, timezone

    started = datetime(2026, 12, 2, 10, 0, 0, tzinfo=timezone.utc)
    progress = {"status": "running", "step": "calibration", "n_images": 10, "n_finished": 0,
                "started": started.isoformat(timespec="seconds"), "workers": 2}
    view = runs.RunView(run_id="x", name="n", state=runs.RUNNING, progress=progress)

    # calibrating, then no image finished yet: the time so far, nothing about the time left
    found = app_tools.run_progress(view, now=started + timedelta(minutes=4, seconds=5))
    assert (found.elapsed, found.time_left, found.took) == ("4 min 5 s", None, None)
    progress["step"] = "images"
    assert app_tools.run_progress(view, now=started + timedelta(minutes=5)).time_left is None

    # 2 of 10 images in 10 minutes: about 40 minutes for the other 8
    progress["n_finished"] = 2
    found = app_tools.run_progress(view, now=started + timedelta(minutes=10))
    assert (found.elapsed, found.time_left) == ("10 min 0 s", "about 40 min left")
    progress["n_finished"] = 10
    assert app_tools.run_progress(view, now=started + timedelta(minutes=50)).time_left is None

    # ended: how long it took, from progress.json, or from its times for an older run
    view.state = runs.FINISHED
    progress.update(status="finished", step="end", seconds=3725.4)
    found = app_tools.run_progress(view)
    assert (found.elapsed, found.time_left, found.took) == (None, None, "1 h 2 min")
    del progress["seconds"]
    progress["updated"] = (started + timedelta(seconds=80)).isoformat(timespec="seconds")
    assert app_tools.run_progress(view).took == "1 min 20 s"
    view.state = runs.STOPPED
    assert app_tools.run_progress(view).took is None


@pytest.mark.parametrize("seconds, words", [
    (30, "less than a minute left"), (61, "about 1 min left"), (25 * 60 + 20, "about 25 min left"),
    (3600, "about 1 h left"), (2 * 3600 + 8 * 60, "about 2 h 10 min left"),
])
def test_the_time_left_is_rounded(seconds, words):
    assert app_tools.time_left_text(seconds) == words


def test_duration_in_words():
    assert [app_tools.duration_text(s) for s in (45, 80, 3725)] == ["45 s", "1 min 20 s", "1 h 2 min"]


# ---------------------------------------------------------------------------
# Ready to start: one status, the folder of the results
# ---------------------------------------------------------------------------


def test_ready_status_is_green_without_a_memory_warning():
    check = app_tools.BatchCheck(n_workers=3, workers_reason="3 workers, chosen automatically: x",
                                 suggested_workers=3, suggested_reason="3 workers, chosen automatically: x",
                                 automatic=True)
    status = app_tools.ready_status(check)
    assert (status.badge, status.color, status.warning) == ("Ready to start", "green", None)
    assert status.why == ["Each worker processes one image at a time.",
                          "This run: 3 workers, chosen automatically: x."]


def test_ready_status_is_orange_when_memory_may_run_short():
    reason, warning = batch.choose_workers("auto", 10, 2048 * 2048 * 30, 8, 4e9, total_memory=16e9)[1:]
    check = app_tools.BatchCheck(n_workers=1, workers_reason=reason, workers_warning=warning,
                                 suggested_workers=1, suggested_reason=reason, automatic=True)
    status = app_tools.ready_status(check)
    assert (status.badge, status.color) == ("Ready, but may be slow", "orange")
    assert status.warning.startswith("Little memory is free on this computer at the moment")
    assert "GB" not in status.warning and sum("GB" in line for line in status.why) == 1

    reason, warning = batch.choose_workers(3, 10, 2048 * 2048 * 30, 8, 8e9)[1:]
    suggested = batch.choose_workers("auto", 10, 2048 * 2048 * 30, 8, 8e9)[1]
    check = app_tools.BatchCheck(n_workers=3, workers_reason=reason, workers_warning=warning,
                                 suggested_workers=1, suggested_reason=suggested, automatic=False)
    status = app_tools.ready_status(check)
    assert (status.badge, status.color) == ("Ready, but memory may run short", "orange")
    assert status.warning == ("Memory may run short with 3 images at once. If images fail unexpectedly, "
                              "lower Images at once, or leave it empty for the app to choose.")
    assert status.why[1:] == ["This run: 3 workers, as set in the config.",
                              f"Suggested for this computer and these images: {suggested}."]


def test_the_check_says_whether_the_number_is_automatic(tmp_path):
    folder = tiny_images(tmp_path / "input", ["a"])
    assert not app_tools.check_batch(local_config(folder, tmp_path / "out", workers=2), "s").automatic
    assert app_tools.check_batch(local_config(folder, tmp_path / "out", workers="auto"), "s").automatic


def test_the_destination_of_the_results(tmp_path):
    folder = tiny_images(tmp_path / "input", ["a", "b"])
    config = app_tools.batch_page_config(local_config(folder, ""), app_tools.batch_values(local_config(folder, "")))
    assert app_tools.destination_line(config, 2) == (
        f"2 images. Results are saved in a new run folder inside `{folder / 'bigfish_results'}`."
    )
    values = app_tools.batch_values(config)
    values["output_folder"] = str(tmp_path / "mine")
    chosen = app_tools.batch_page_config(config, values)
    assert app_tools.destination_line(chosen, 1) == (
        f"1 image. Results are saved in a new run folder inside `{tmp_path / 'mine'}`."
    )
    # "Repeat this run" with the folder for the results left empty
    earlier = local_config(folder, "").with_resolved(["a.tif"], {})
    values = app_tools.batch_values(earlier)
    values["output_folder"] = ""
    repeated = app_tools.batch_page_config(earlier, values, repeat=True)
    assert app_tools.destination_line(repeated, 1).endswith(f"inside `{folder / 'bigfish_results'}`.")


def test_no_destination_when_the_folder_of_the_results_cannot_be_worked_out(monkeypatch):
    from bigfish_pypeline import outputs

    def refused(config):
        raise outputs.OutputError("OMERO runs need an output folder: set `run.output_folder`.")

    monkeypatch.setattr(outputs, "output_root", refused)
    assert app_tools.destination_line(load_config(KIT), 1) is None


# ---------------------------------------------------------------------------
# Memory handed over to the batch
# ---------------------------------------------------------------------------


class HeldModel:
    released = False

    def release(self):
        self.released = True


def test_the_optimise_page_lets_go_of_what_it_holds():
    model = HeldModel()
    store = {key: object() for key in app_tools.OPTIMISE_HELD_KEYS}
    store.update(opt_cellpose=model, opt_folder="/images", opt_info={"kept": True},
                 _figures={name: (1, b"") for name in (*app_tools.OPTIMISE_FIGURES, "previews", "results_picture")})
    gone = app_tools.let_go_of_optimise(store)
    assert sorted(gone) == sorted(app_tools.OPTIMISE_HELD_KEYS)
    assert model.released
    assert set(store) == {"opt_folder", "opt_info", "_figures"}
    assert set(store["_figures"]) == {"previews", "results_picture"}
    assert app_tools.let_go_of_optimise({}) == []

    # the projections of the opened image stay, so that the image stays open
    store = {"opt_step_results": {"image": ("k1", "projections"), "channel": ("k2", "channel"),
                                  "background": ("k3", "filtered")}}
    held = store["opt_step_results"]
    assert app_tools.let_go_of_optimise(store) == ["opt_step_results"]
    assert store == {"opt_step_results": {"image": ("k1", "projections")}}
    # the same dictionary, emptied: whatever else holds it lets go of the results as well
    assert store["opt_step_results"] is held
