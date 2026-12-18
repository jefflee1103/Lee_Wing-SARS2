"""Tests for the command line: `bigfish-pypeline batch` and `bigfish-pypeline check`."""

import functools
import os
import shutil
import subprocess
import sys
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import tifffile
import yaml

from batch_helpers import fake_process_image
from bigfish_pypeline import __version__, batch, cli
from bigfish_pypeline.config import save_config
from conftest import CROP_NAME, TEST_DATA
from synthetic import make_image
from test_batch_run import KEY, FakeConn, omero_config, omero_info  # noqa: F401  (fixture)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def write_image(path, seed=0):
    """A small two-channel 3D image with voxel sizes of 200 nm (Z) and 65 nm (Y, X)."""
    channels = [make_image((8, 64, 64), n_spots=8, seed=seed + channel)[0] for channel in range(2)]
    metadata = {"axes": "ZCYX", "unit": "um", "spacing": 0.2}
    tifffile.imwrite(
        path, np.stack(channels, axis=1), imagej=True, metadata=metadata,
        resolution=(1 / 0.065, 1 / 0.065),
    )
    return path


def write_config(path, input_folder):
    """A settings file for generated images: top-hat background, manual threshold 50."""
    data = {
        "config_version": 1,
        "run": {
            "name": "cli_test",
            "input": {"source": "local", "folder": str(input_folder)},
            "workers": 1,
            "keep_awake": False,
        },
        "image": {"axes": "ZCYX", "voxel_size_nm": {"z": 200, "yx": 65}},
        "channels": [
            {"index": index, "background": {"method": "tophat", "radius_px": 5},
             "threshold": {"mode": "manual", "value": 50}}
            for index in (0, 1)
        ],
        "outputs": {"qc": {"elbow_plot": False, "detection": False, "reference_spot": False,
                           "cellpose": False, "final": "none"}},
    }
    path.write_text(yaml.safe_dump(data), encoding="utf-8")
    return path


def kit_settings_without_qc(path):
    """A copy of the test kit's config that draws no QC images, with the kit's folders named in full."""
    data = yaml.safe_load((TEST_DATA / f"{CROP_NAME}_config.yaml").read_text(encoding="utf-8"))
    data["run"]["input"]["folder"] = str(TEST_DATA)
    data["segmentation"]["label_folder"] = str(TEST_DATA)
    data["outputs"]["qc"].update(elbow_plot=False, detection=False, reference_spot=False, final="none")
    path.write_text(yaml.safe_dump(data), encoding="utf-8")
    return path


@pytest.fixture
def images(tmp_path):
    """Two folders of generated images: `first` holds a_1 and a_2, `second` holds b_1, b_2 and b_3."""
    first = tmp_path / "first"
    second = tmp_path / "second"
    first.mkdir()
    second.mkdir()
    for number, name in enumerate(("a_1", "a_2")):
        write_image(first / f"{name}.tif", seed=number)
    for number, name in enumerate(("b_1", "b_2", "b_3")):
        write_image(second / f"{name}.tif", seed=10 + number)
    return first, second


def run_command(capsys, *arguments):
    """Run the command in this process: (exit code, text printed, text of messages)."""
    code = cli.main([str(argument) for argument in arguments])
    captured = capsys.readouterr()
    return code, captured.out, captured.err


def run_folder_from(output):
    """The run folder named in the last lines of the command's text."""
    lines = [line for line in output.splitlines() if line.startswith("Run folder: ")]
    assert lines, output
    folder = Path(lines[-1][len("Run folder: "):])
    assert folder.is_dir()
    return folder


def assert_run_folder_before_summary(lines, run_folder):
    """The run folder is shown again just before the summary at the end of the run."""
    index = max(number for number, line in enumerate(lines) if line == f"Run folder: {run_folder}")
    assert lines[index + 1].startswith("Summary: "), lines[index:]


def folder_contents(folder):
    return sorted(str(path.relative_to(folder)) for path in Path(folder).rglob("*"))


def installed_command():
    """The `bigfish-pypeline` program next to the Python that runs the tests, or None."""
    folders = [Path(sys.executable).parent, Path(sys.executable).parent / "Scripts"]
    found = shutil.which(cli.PROGRAM, path=os.pathsep.join(str(folder) for folder in folders))
    return found


@pytest.fixture(scope="module")
def kit_run(crop_config_path, tmp_path_factory):
    """`batch` on the test kit config."""
    output = tmp_path_factory.mktemp("kit_output")
    code = cli.main(["batch", str(crop_config_path), "--output-folder", str(output)])
    return code, output


# ---------------------------------------------------------------------------
# Test kit
# ---------------------------------------------------------------------------


def test_check_test_kit(crop_config_path, test_kit_folder, tmp_path, capsys):
    output = tmp_path / "results"
    before = folder_contents(test_kit_folder)
    code, out, err = run_command(capsys, "check", crop_config_path, "--output-folder", output)
    assert code == 0, err
    assert err == ""
    assert f"{CROP_NAME}.tif" in out
    assert "Images (1)" in out
    assert "channel 2 (jim-exon): manual, threshold 18" in out
    assert "Cell results: yes, from the label files in" in out
    assert str(output) in out
    assert "1 worker, as set in the config" in out
    assert not output.exists()
    assert folder_contents(tmp_path) == []
    assert folder_contents(test_kit_folder) == before


def test_batch_test_kit(kit_run):
    code, output = kit_run
    assert code == 0
    folders = [path for path in output.iterdir() if path.is_dir()]
    assert len(folders) == 1
    spots = pd.read_csv(folders[0] / "spots.csv")
    assert len(spots) == 692
    assert (folders[0] / "run_config.yaml").is_file()


def test_batch_writes_the_command_in_the_run_record(crop_config_path, kit_run):
    _, output = kit_run
    [folder] = [path for path in output.iterdir() if path.is_dir()]
    info = yaml.safe_load((folder / "run_info.yaml").read_text(encoding="utf-8"))
    assert info["status"] == "finished"
    assert info["command"] == cli.command_line(["batch", str(crop_config_path), "--output-folder", str(output)])
    assert info["command"].startswith("bigfish-pypeline batch ")
    assert info["settings_file"] == str(crop_config_path)


@pytest.mark.skipif(sys.platform == "win32", reason="quotes differ on Windows")
def test_command_line_quotes():
    assert cli.command_line(["batch", "my settings.yaml", "--workers", "2"]) == (
        "bigfish-pypeline batch 'my settings.yaml' --workers 2"
    )


def test_batch_test_kit_messages(tmp_path, capsys):
    settings = kit_settings_without_qc(tmp_path / "settings.yaml")
    code, out, err = run_command(capsys, "batch", settings, "--output-folder", tmp_path / "out")
    assert code == 0, err
    assert f"{CROP_NAME}, channel 2: done, threshold 18, 692 spots" in out
    lines = out.splitlines()
    # the run folder comes before the summary, and the message with the counts is the last line
    assert lines[-1] == "The run finished: 1 image processed."
    assert_run_folder_before_summary(lines, run_folder_from(out))
    assert lines[-2].startswith("Summary: 1 of 1 image finished")
    assert run_folder_from(out).parent == tmp_path / "out"


# ---------------------------------------------------------------------------
# Options
# ---------------------------------------------------------------------------


def test_options_override_the_file(images, tmp_path, capsys):
    first, second = images
    config = write_config(tmp_path / "settings.yaml", first)
    output = tmp_path / "out"

    code, out, _ = run_command(capsys, "check", config, "--output-folder", output)
    assert code == 0
    assert "Images (2)" in out
    assert "a_1.tif" in out and "b_1.tif" not in out

    code, out, _ = run_command(capsys, "check", config, "--input-folder", second, "--output-folder", output)
    assert code == 0
    assert "Images (3)" in out
    assert "b_1.tif" in out and "a_1.tif" not in out

    code, out, _ = run_command(
        capsys, "check", config, "--input-folder", second, "--filter", "b_2", "--output-folder", output
    )
    assert code == 0
    assert "Images (1)" in out
    assert "b_2.tif" in out and "b_1.tif" not in out
    assert not output.exists()


def test_batch_options_choose_other_images(images, tmp_path, capsys):
    first, second = images
    config = write_config(tmp_path / "settings.yaml", first)
    code, out, err = run_command(
        capsys, "batch", config, "--input-folder", second, "--filter", "b_1", "--workers", "1",
        "--output-folder", tmp_path / "out",
    )
    assert code == 0, err
    spots = pd.read_csv(run_folder_from(out) / "spots.csv")
    assert set(spots["image"]) == {"b_1"}


def test_workers_option(images, tmp_path, capsys):
    first, _ = images
    config = write_config(tmp_path / "settings.yaml", first)
    output = tmp_path / "out"

    code, out, _ = run_command(capsys, "check", config, "--workers", "2", "--output-folder", output)
    assert code == 0
    assert "2 workers, as set in the config" in out

    code, out, _ = run_command(capsys, "check", config, "--workers", "1", "--output-folder", output)
    assert code == 0
    assert "1 worker, as set in the config" in out

    code, out, _ = run_command(capsys, "check", config, "--workers", "auto", "--output-folder", output)
    assert code == 0
    assert "chosen automatically" in out

    code, out, err = run_command(capsys, "batch", config, "--workers", "auto", "--output-folder", output)
    assert code == 0, err
    assert "chosen automatically" in out


@pytest.mark.parametrize("value", ["lots", "0", "-1", "1.5", ""])
def test_bad_workers_value(images, tmp_path, capsys, value):
    first, _ = images
    config = write_config(tmp_path / "settings.yaml", first)
    code, out, err = run_command(capsys, "batch", config, f"--workers={value}", "--output-folder", tmp_path / "out")
    assert code == 1
    assert out == ""
    assert "`--workers` must be `auto` or a whole number of 1 or more" in err
    assert "Traceback" not in err
    assert not (tmp_path / "out").exists()


# ---------------------------------------------------------------------------
# Problems
# ---------------------------------------------------------------------------


def test_config_with_two_mistakes(images, tmp_path, capsys):
    first, _ = images
    config = write_config(tmp_path / "settings.yaml", first)
    data = yaml.safe_load(config.read_text(encoding="utf-8"))
    data["run"]["wokers"] = 2
    data["image"]["axes"] = "XYZ"
    config.write_text(yaml.safe_dump(data), encoding="utf-8")

    for command in ("check", "batch"):
        code, out, err = run_command(capsys, command, config, "--output-folder", tmp_path / "out")
        assert code == 1
        assert out == ""
        assert "2 problems were found" in err
        assert "run.wokers" in err
        assert "image.axes" in err
        assert "Traceback" not in err
    assert not (tmp_path / "out").exists()


def test_missing_config_file(tmp_path, capsys):
    for command in ("check", "batch"):
        code, out, err = run_command(capsys, command, tmp_path / "nothing.yaml")
        assert code == 1
        assert out == ""
        assert "was not found" in err
        assert "Traceback" not in err


def test_filter_matching_no_image(images, tmp_path, capsys):
    first, _ = images
    config = write_config(tmp_path / "settings.yaml", first)
    for command in ("check", "batch"):
        code, out, err = run_command(
            capsys, command, config, "--filter", "no_such_image", "--output-folder", tmp_path / "out"
        )
        assert code == 1
        assert "No images in" in err and "no_such_image" in err
        assert "Traceback" not in err
    assert not (tmp_path / "out").exists()


def test_failed_image_is_reported(images, tmp_path, capsys):
    first, _ = images
    damaged = first / "a_2.tif"
    damaged.write_bytes(damaged.read_bytes()[:3000])
    config = write_config(tmp_path / "settings.yaml", first)
    code, out, err = run_command(capsys, "batch", config, "--output-folder", tmp_path / "out")
    assert code == 0, err
    lines = out.splitlines()
    assert lines[-1] == (
        "The run finished: 2 images processed; 2 channels failed. "
        "See images.csv and run.log in the run folder."
    )
    assert_run_folder_before_summary(lines, run_folder_from(out))
    info = yaml.safe_load((run_folder_from(out) / "run_info.yaml").read_text(encoding="utf-8"))
    assert info["message"] == lines[-1]


def test_stopped_run_gives_its_message_once(tmp_path, capsys, monkeypatch):
    """A run that stops (here: the OMERO session has ended) gives its message once
    in the terminal, at the end, and once in run.log; the command ends with 1."""
    folder = tmp_path / "input"
    folder.mkdir()
    for seed, name in enumerate(("a", "b_session_ended", "c")):
        write_image(folder / f"{name}.tif", seed=seed)
    config = write_config(tmp_path / "settings.yaml", folder)
    monkeypatch.setattr(cli, "run_batch", functools.partial(batch.run_batch, image_function=fake_process_image))
    code, out, err = run_command(capsys, "batch", config, "--output-folder", tmp_path / "out")
    assert code == cli.EXIT_PROBLEM
    message = batch.OMERO_SESSION_ENDED_MESSAGE
    lines = out.splitlines()
    assert out.count(message) == 1 and err.count(message) == 0
    assert lines[-1] == message
    run_folder = run_folder_from(out)
    assert_run_folder_before_summary(lines, run_folder)
    assert (run_folder / "run.log").read_text(encoding="utf-8").count(message) == 1
    assert "c: started" not in out


def test_check_refuses_values_the_steps_cannot_use(images, tmp_path, capsys):
    first, _ = images
    config = write_config(tmp_path / "settings.yaml", first)
    data = yaml.safe_load(config.read_text(encoding="utf-8"))
    channel = data["channels"][0]
    channel["decomposition"] = {"alpha": 2, "beta": 0}
    channel["background"]["radius_px"] = 0.5
    channel["threshold"] = {"mode": "manual", "value": float("nan"), "lower_limit": float("inf")}
    channel["clusters"] = {"min_spots": 1}
    data["segmentation"] = {"cellpose": {"min_size": -5, "model": ""}}
    config.write_text(yaml.safe_dump(data), encoding="utf-8")
    code, out, err = run_command(capsys, "check", config, "--output-folder", tmp_path / "out")
    assert code == 1
    assert out == ""
    assert "Traceback" not in err
    expected = [
        "`channels[0].background.radius_px` must be a number of 1 or more (found `0.5`).",
        "`channels[0].threshold.value` must be a number, not infinite and not `.nan` (found `.nan`).",
        "`channels[0].threshold.lower_limit` must be a number, not infinite and not `.nan` (found `.inf`).",
        "`channels[0].decomposition.alpha` must be a number from 0 to 1 (found `2`).",
        "`channels[0].decomposition.beta` must be a positive number (found `0`).",
        "`channels[0].clusters.min_spots` must be a whole number of 2 or more (found `1`).",
        "`segmentation.cellpose.model` must name a Cellpose model, such as `cpsam_v2`, "
        "or give the full path to a model file.",
        "`segmentation.cellpose.min_size` must be a whole number of -1 or more (found `-5`).",
    ]
    assert f"{len(expected)} problems were found" in err
    for message in expected:
        assert f"  - {message}" in err, message
    assert "Nothing was run." in err


REFUSED_PIXEL_TYPES = {
    "float32": "32-bit with decimal values (float32)",
    "int16": "16-bit signed (int16)",
    "int32": "32-bit signed (int32)",
    "uint32": "32-bit (uint32)",
}


def refusal(name, text):
    return (
        f"{name}: the pixel type is {text}, which cannot be used; only 8-bit, 12-bit and 16-bit images are "
        "accepted. Convert the image to 16-bit, for example in Fiji with Image › Type › 16-bit "
        "(https://imagej.net/ij/docs/menus/image.html#type), then run it again. In Fiji, first untick \"Scale when converting\" under Edit › Options › Conversions, so that the pixel values are kept."
    )


def write_other_pixel_type(path, dtype):
    channels = [make_image((8, 64, 64), n_spots=8, seed=channel)[0] for channel in range(2)]
    tifffile.imwrite(path, np.stack(channels, axis=1).astype(dtype), metadata={"axes": "ZCYX"},
                     photometric="minisblack")
    return path


def test_check_lists_images_of_other_pixel_types(images, tmp_path, capsys):
    first, _ = images
    for dtype in REFUSED_PIXEL_TYPES:
        write_other_pixel_type(first / f"b_{dtype}.tif", dtype)
    config = write_config(tmp_path / "settings.yaml", first)
    code, out, err = run_command(capsys, "check", config, "--output-folder", tmp_path / "out")
    assert code == 0, err
    lines = out.splitlines()
    start = lines.index("Images that cannot be used (4); a run would list them as failed:")
    assert lines[start + 1:start + 5] == [
        f"  - {refusal(f'b_{dtype}.tif', text)}" for dtype, text in sorted(REFUSED_PIXEL_TYPES.items())
    ]
    assert "a_1.tif" in out and "Nothing was processed" in out


@pytest.mark.parametrize("dtype", REFUSED_PIXEL_TYPES)
def test_first_image_of_another_pixel_type_fails_on_its_own(tmp_path, capsys, dtype):
    folder = tmp_path / "input"
    folder.mkdir()
    write_other_pixel_type(folder / "a.tif", dtype)
    write_image(folder / "b.tif")
    config = write_config(tmp_path / "settings.yaml", folder)
    code, out, err = run_command(capsys, "check", config, "--output-folder", tmp_path / "out")
    assert code == 0, err
    lines = out.splitlines()
    start = lines.index("Images that cannot be used (1); a run would list them as failed:")
    assert lines[start + 1] == f"  - {refusal('a.tif', REFUSED_PIXEL_TYPES[dtype])}"
    assert not (tmp_path / "out").exists()

    code, out, err = run_command(capsys, "batch", config, "--output-folder", tmp_path / "out")
    assert code == 0, err
    assert out.splitlines()[-1] == (
        "The run finished: 2 images processed; 2 channels failed. "
        "See images.csv and run.log in the run folder."
    )
    images = pd.read_csv(run_folder_from(out) / "images.csv")
    assert list(images["status"]) == ["failed", "failed", "done", "done"]
    assert set(images[images["image"] == "a"]["reason"]) == {refusal("a.tif", REFUSED_PIXEL_TYPES[dtype])}


def test_no_image_can_be_used(tmp_path, capsys):
    folder = tmp_path / "input"
    folder.mkdir()
    write_other_pixel_type(folder / "a.tif", "float32")
    write_other_pixel_type(folder / "b.tif", "int16")
    config = write_config(tmp_path / "settings.yaml", folder)
    for command in ("check", "batch"):
        code, out, err = run_command(capsys, command, config, "--output-folder", tmp_path / "out")
        assert code == 1
        assert out == ""
        assert err.splitlines() == [
            "Problem: None of the images can be used with these settings. "
            f"The first image: {refusal('a.tif', REFUSED_PIXEL_TYPES['float32'])}",
            "Nothing was run.",
        ]
    assert not (tmp_path / "out").exists()


def test_odd_files_at_the_front_of_a_folder(tmp_path, capsys):
    """A packed 10-bit file, a 3-sample file saved as YXC and a colour file come
    before the test kit crop: `check` lists the three and ends with 0; the run
    processes the crop and lists the three as failed, each with its reason."""
    folder = tmp_path / "input"
    folder.mkdir()
    tifffile.imwrite(folder / "a_10bit.tif", np.ones((11, 3, 64, 64), np.uint16), bitspersample=10,
                     imagej=True, metadata={"axes": "ZCYX"})
    tifffile.imwrite(folder / "b_yxc.tif", np.ones((64, 64, 3), np.uint16), photometric="minisblack",
                     planarconfig="contig", metadata={"axes": "YXC"})
    tifffile.imwrite(folder / "c_rgb.tif", np.ones((64, 64, 3), np.uint8), photometric="rgb")
    shutil.copy(TEST_DATA / f"{CROP_NAME}.tif", folder)
    settings = kit_settings_without_qc(tmp_path / "settings.yaml")
    data = yaml.safe_load(settings.read_text(encoding="utf-8"))
    data["run"]["input"].update(folder=str(folder), filter="")
    settings.write_text(yaml.safe_dump(data), encoding="utf-8")
    colour = "colour (RGB) images are not accepted; save the channels as separate planes"
    reasons = {
        "a_10bit": refusal("a_10bit.tif", "10-bit"),
        "b_yxc": f"b_yxc.tif: {colour}",
        "c_rgb": f"c_rgb.tif: {colour}",
    }

    code, out, err = run_command(capsys, "check", settings, "--output-folder", tmp_path / "out")
    assert code == 0, err
    lines = out.splitlines()
    start = lines.index("Images that cannot be used (3); a run would list them as failed:")
    assert lines[start + 1:start + 4] == [f"  - {reason}" for reason in reasons.values()]
    assert not (tmp_path / "out").exists()

    code, out, err = run_command(capsys, "batch", settings, "--output-folder", tmp_path / "out")
    assert code == 0, err
    assert out.splitlines()[-1].startswith("The run finished: 4 images processed; 3 channels failed.")
    images = pd.read_csv(run_folder_from(out) / "images.csv")
    assert list(images["image"]) == list(reasons) + [CROP_NAME]
    assert list(images["status"]) == ["failed", "failed", "failed", "done"]
    assert list(images["reason"].iloc[:3]) == list(reasons.values())
    spots = pd.read_csv(run_folder_from(out) / "spots.csv")
    assert len(spots) == 692


# ---------------------------------------------------------------------------
# Repeating a run
# ---------------------------------------------------------------------------


def test_repeat_run_from_run_config(images, tmp_path, capsys):
    first, second = images
    config = write_config(tmp_path / "settings.yaml", first)
    code, out, err = run_command(capsys, "batch", config, "--output-folder", tmp_path / "out")
    assert code == 0, err
    first_run = run_folder_from(out)
    run_config = first_run / "run_config.yaml"
    assert "resolved" in yaml.safe_load(run_config.read_text(encoding="utf-8"))

    code, out, err = run_command(capsys, "batch", run_config, "--output-folder", tmp_path / "again")
    assert code == 0, err
    second_run = run_folder_from(out)
    assert second_run != first_run
    one, two = (pd.read_csv(folder / "spots.csv") for folder in (first_run, second_run))
    pd.testing.assert_frame_equal(one, two)

    # Another filter starts afresh: the images are listed again.
    code, out, err = run_command(
        capsys, "batch", run_config, "--input-folder", second, "--filter", "b_3",
        "--output-folder", tmp_path / "other",
    )
    assert code == 0, err
    other_run = run_folder_from(out)
    resolved = yaml.safe_load((other_run / "run_config.yaml").read_text(encoding="utf-8"))["resolved"]
    assert resolved["images"] == ["b_3.tif"]

    code, out, _ = run_command(capsys, "check", run_config, "--filter", "a_1", "--output-folder", tmp_path / "x")
    assert code == 0
    assert "Images (1)" in out


def test_repeat_run_with_missing_image(images, tmp_path, capsys):
    first, _ = images
    config = write_config(tmp_path / "settings.yaml", first)
    code, out, err = run_command(capsys, "batch", config, "--output-folder", tmp_path / "out")
    assert code == 0, err
    run_config = run_folder_from(out) / "run_config.yaml"
    (first / "a_2.tif").unlink()
    code, out, err = run_command(capsys, "check", run_config, "--output-folder", tmp_path / "out")
    assert code == 1
    assert "a_2.tif" in err
    assert "Traceback" not in err


# ---------------------------------------------------------------------------
# Help, version and the installed command
# ---------------------------------------------------------------------------


def test_no_command_prints_help(capsys):
    code, out, _ = run_command(capsys)
    assert code == 0
    assert "bigfish-pypeline check my_settings.yaml" in out
    commands = out.split("commands:")[1].split("Examples:")[0]
    assert "batch" in commands and "check" in commands and "app" in commands


def test_help_and_version_in_process(capsys):
    code, out, _ = run_command(capsys, "--version")
    assert code == 0
    assert out.strip() == f"{cli.PROGRAM} {__version__}"

    code, out, _ = run_command(capsys, "--help")
    assert code == 0
    assert "settings file" in out

    code, out, _ = run_command(capsys, "batch", "--help")
    assert code == 0
    assert "--workers" in out and "Ctrl+C" in out


def test_installed_command(crop_config_path, tmp_path):
    command = installed_command()
    if command is None:
        pytest.skip("the bigfish-pypeline command is not installed next to this Python")
    work = tmp_path / "work"
    work.mkdir()

    version = subprocess.run([command, "--version"], cwd=work, capture_output=True, text=True)
    assert version.returncode == 0, version.stderr
    assert version.stdout.strip() == f"bigfish-pypeline {__version__}"

    output = tmp_path / "results"
    check = subprocess.run(
        [command, "check", str(crop_config_path), "--output-folder", str(output)],
        cwd=work, capture_output=True, text=True,
    )
    assert check.returncode == 0, check.stderr
    assert f"{CROP_NAME}.tif" in check.stdout
    assert not output.exists()
    assert list(work.iterdir()) == []


def test_python_module(tmp_path):
    result = subprocess.run(
        [sys.executable, "-m", "bigfish_pypeline.cli", "--version"],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == f"bigfish-pypeline {__version__}"


# ---------------------------------------------------------------------------
# Unexpected problems and warnings in the terminal
# ---------------------------------------------------------------------------


def test_unexpected_problem_gives_a_plain_message(tmp_path, capsys, monkeypatch, omero_info):  # noqa: F811
    """A problem whose text holds the OMERO session key: a plain message without
    the key and without a Python error report, and exit code 1."""
    def broken(*args, **kwargs):
        raise RuntimeError(f"session {KEY} refused")

    conn = FakeConn([(123, "a.tif"), (124, "b.tif")])
    monkeypatch.setattr(cli, "run_batch", functools.partial(
        batch.run_batch, omero_conn=conn, image_function=fake_process_image))
    monkeypatch.setattr(batch.outputs, "combine_tables", broken)
    settings = tmp_path / "settings.yaml"
    save_config(omero_config(tmp_path / "out", dataset_id=5), settings)

    code, out, err = run_command(capsys, "batch", settings)
    assert code == cli.EXIT_PROBLEM
    run_folder = run_folder_from(out)
    assert err.splitlines() == [
        "The run stopped because of an unexpected problem: RuntimeError: session [hidden] refused",
        f"The details are in run.log in the run folder: {run_folder}",
    ]
    assert out.splitlines()[-1] == f"Run folder: {run_folder}"
    assert KEY not in out + err
    assert "Traceback" not in out + err
    for path in run_folder.rglob("*"):
        if path.is_file():
            assert KEY not in path.read_text(encoding="utf-8"), path.name


@pytest.mark.parametrize("command", ["batch", "check"])
def test_unexpected_problem_outside_a_run_hides_the_session_key(tmp_path, capsys, monkeypatch,
                                                                crop_config_path, command):
    """A problem nobody foresaw, before any run folder exists: Python's report is
    shown with the OMERO session key hidden, and the exit code is 1."""
    def broken(*args, **kwargs):
        raise RuntimeError(f"session {KEY} refused")

    monkeypatch.setattr(cli, "run_batch", broken)
    monkeypatch.setattr(cli, "plan_run", broken)
    code, out, err = run_command(capsys, command, crop_config_path, "--output-folder", tmp_path / "out")
    assert code == cli.EXIT_PROBLEM
    assert KEY not in out + err
    assert err.startswith("The command stopped because of an unexpected problem.")
    assert "RuntimeError: session [hidden] refused" in err
    assert not (tmp_path / "out").exists()


def test_mean_intensity_warning_not_in_the_terminal(tmp_path):
    """A real run of the test kit, from the command and from Python with a worker
    that gives another warning: big-fish's FutureWarning about `mean_intensity` is
    not shown, the other warning is."""
    crop_config_path = kit_settings_without_qc(tmp_path / "kit_settings.yaml")
    script = tmp_path / "script.py"
    script.write_text(textwrap.dedent(f"""
        import sys
        import warnings

        from bigfish_pypeline import batch, cli
        from bigfish_pypeline.config import load_config


        def warning_process_image(*args, **kwargs):
            warnings.warn("another warning from a worker", UserWarning)
            return batch.process_image(*args, **kwargs)


        def show(text):
            print(text)
            if text.endswith(": started"):
                warnings.warn("another warning from the main process", UserWarning)


        if __name__ == "__main__":
            settings = {str(crop_config_path)!r}
            assert cli.main(["batch", settings, "--output-folder", "from_command"]) == 0
            config = cli.apply_overrides(load_config(settings), output_folder="from_python")
            result = batch.run_batch(config, image_function=warning_process_image, show=show)
            assert result.status == "finished", result.message
    """), encoding="utf-8")
    done = subprocess.run([sys.executable, str(script)], capture_output=True, text=True,
                          timeout=300, cwd=tmp_path)
    terminal = done.stdout + done.stderr
    assert done.returncode == 0, terminal
    assert terminal.count("sypN_DAPI_Phal_jim-exon_crop, channel 2: done, threshold 18, 692 spots") == 2
    assert "RegionProperties.mean_intensity" not in terminal
    assert "FutureWarning" not in terminal
    assert "UserWarning: another warning from a worker" in done.stderr
    assert "UserWarning: another warning from the main process" in done.stderr


# ---------------------------------------------------------------------------
# An OMERO session handed over by the app
# ---------------------------------------------------------------------------

SESSION_VARIABLE = "BIGFISH_PYPELINE_OMERO_SESSION"


def test_batch_takes_over_the_session_handed_over(tmp_path):
    """`batch` in a fresh process, with the session key in its environment as the app
    passes it: the run finishes, the session is ended once, and the key is in no file,
    in nothing printed and not in the environment of a worker."""
    settings = tmp_path / "settings.yaml"
    save_config(omero_config(tmp_path / "out", image_ids=[1, 2]), settings)
    script = tmp_path / "script.py"
    script.write_text(textwrap.dedent(f"""
        import functools
        import getpass
        import os
        import sys

        import numpy as np

        from batch_helpers import environment_process_image, log_like_omero
        from bigfish_pypeline import batch, cli, io, omero_tools
        from test_batch_run import KEY, OwnedConn

        SESSION_VARIABLE = {SESSION_VARIABLE!r}
        joins = []


        def join_session(host, port, key):
            assert (host, port, key) == ("omero.example", 4064, KEY)
            log_like_omero(KEY)
            joins.append(OwnedConn([(1, "a.tif"), (2, "b.tif")]))
            return joins[-1]


        def get_omero_image_info(conn, image_id):
            return io.OmeroImageInfo(
                image_id=image_id, name="x", size_z=2, size_c=2, size_t=1, size_y=16, size_x=16,
                pixel_type="uint16", dtype=np.dtype("uint16"), voxel_size_z=200.0,
                voxel_size_y=65.0, voxel_size_x=65.0, channel_names=["a", "b"],
            )


        def asked(*args, **kwargs):
            raise AssertionError("a password was asked for")


        if __name__ == "__main__":
            assert os.environ[SESSION_VARIABLE] == KEY
            io.join_session = join_session
            io.get_omero_image_info = get_omero_image_info
            getpass.getpass = omero_tools.connect_to_omero = asked
            cli.run_batch = functools.partial(batch.run_batch, image_function=environment_process_image)
            code = cli.main(["batch", {str(settings)!r}])
            print(f"variable left: {{SESSION_VARIABLE in os.environ}}")
            print(f"joins: {{len(joins)}}, ends: {{sum(conn.ends for conn in joins)}}")
            sys.exit(code)
    """), encoding="utf-8")
    environment = dict(os.environ)
    environment[SESSION_VARIABLE] = KEY
    environment["PYTHONPATH"] = os.pathsep.join(
        [str(Path(__file__).parent)] + ([environment["PYTHONPATH"]] if environment.get("PYTHONPATH") else [])
    )
    done = subprocess.run([sys.executable, str(script)], capture_output=True, text=True,
                          timeout=300, env=environment, cwd=tmp_path)
    terminal = done.stdout + done.stderr
    assert done.returncode == 0, terminal
    assert KEY not in terminal
    assert "Traceback" not in terminal and "WARNING:" not in terminal
    assert "variable left: False" in done.stdout
    assert "joins: 1, ends: 1" in done.stdout
    run_folder = run_folder_from(done.stdout)
    text = (run_folder / batch.LOG_NAME).read_text(encoding="utf-8")
    assert "1_a: session variable in the worker: False" in text
    assert "2_b: session variable in the worker: False" in text
    for path in run_folder.rglob("*"):
        if path.is_file():
            assert KEY.encode() not in path.read_bytes(), path.name


@pytest.mark.parametrize("error, line", [
    ("ended", "Problem: The OMERO log-in handed over by the app has ended. "
              "Log in again in the app, then start the batch again."),
    ("unreachable", "Problem: Cannot reach the OMERO server at omero.example:4064 "
                    "(ConnectionRefusedException: [hidden])."),
])
def test_batch_with_a_session_that_cannot_be_taken_over(tmp_path, capsys, monkeypatch, error, line):
    from bigfish_pypeline import io

    def join_session(host, port, key):
        if error == "ended":
            raise io.OmeroSessionEnded("The OMERO session has ended. Log in again and start a new run.")
        raise ConnectionError(f"cannot reach the OMERO server at {host}:{port} (ConnectionRefusedException: {key})")

    monkeypatch.setattr(io, "join_session", join_session)
    monkeypatch.setattr(batch, "_log_in_to_omero", lambda config: pytest.fail("logged in"))
    monkeypatch.setenv(SESSION_VARIABLE, KEY)
    settings = tmp_path / "settings.yaml"
    save_config(omero_config(tmp_path / "out", image_ids=[1, 2]), settings)
    code, out, err = run_command(capsys, "batch", settings)
    assert code == cli.EXIT_PROBLEM
    assert err.splitlines() == [line, "Nothing was run."]
    assert KEY not in out + err
    assert SESSION_VARIABLE not in os.environ
    assert not (tmp_path / "out").exists()


def test_check_ignores_the_session_handed_over(tmp_path, capsys, monkeypatch, omero_info):  # noqa: F811
    from bigfish_pypeline import io

    from test_batch_run import OwnedConn

    conn = OwnedConn([(1, "a.tif"), (2, "b.tif")])
    monkeypatch.setattr(batch, "_log_in_to_omero", lambda config: conn)
    monkeypatch.setattr(io, "join_session", lambda *args: pytest.fail("the session handed over was joined"))
    monkeypatch.setenv(SESSION_VARIABLE, KEY)
    settings = tmp_path / "settings.yaml"
    save_config(omero_config(tmp_path / "out", image_ids=[1, 2]), settings)
    code, out, err = run_command(capsys, "check", settings)
    assert code == cli.EXIT_OK, err
    # only the log-in `check` made itself is ended
    assert conn.ends == 1
    assert KEY not in out + err
