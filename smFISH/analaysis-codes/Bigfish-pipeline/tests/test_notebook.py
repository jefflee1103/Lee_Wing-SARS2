"""Tests for the Optimise notebook (`notebooks/bigfish-optimise.ipynb`).

The notebook is run with nbclient in the environment's own `python3` kernel. A run
replaces the values of chosen `values:<step>` cells (as a user would edit them),
adds a last cell that writes the settings and the tables of each channel to a
folder, and returns the executed notebook with the files that cell wrote. The
settings file of step 13 is written to that folder as well.
OMERO is replaced by the stand-in connection of `test_io_omero.py`. Cellpose is
the real model in the tests marked `cellpose` (skipped when the model file is
missing), and a stand-in model elsewhere; most runs use label files or no cells.
"""

import ast
import copy
import json
import os
import pickle
import re
import shutil
import sys
import tempfile
from pathlib import Path
from unittest import mock

import nbformat
import numpy as np
import pandas as pd
import pytest
import tifffile
import yaml
from nbclient import NotebookClient
from nbclient.exceptions import CellExecutionError

from bigfish_pypeline import cli, io, steps
from bigfish_pypeline.config import load_config, parse_config, save_config
from conftest import CROP_NAME, FISH_CHANNEL, TEST_DATA
from test_batch_run import with_changes
from test_notebook_steps import assert_tables_saved
from test_save_image import CULTURE_NAME, assert_same_results
from test_steps import run_steps

REPOSITORY = Path(__file__).resolve().parent.parent
NOTEBOOK_FOLDER = REPOSITORY / "notebooks"
NOTEBOOK = NOTEBOOK_FOLDER / "bigfish-optimise.ipynb"
LABELS = TEST_DATA / f"{CROP_NAME}_seglabels.tif"

# The values cells, in the order of the notebook.
VALUES_STEPS = [
    "source", "image", "channel", "background", "log-picture", "threshold",
    "dense-regions", "clusters", "segmentation", "final-qc", "save", "batch",
]
# The cells from the channel values to the result of a channel (what a user runs again for another channel).
CHANNEL_FIRST_TAG = "values:channel"
CHANNEL_LAST_ID = "clusters"

OMERO_IMAGE_ID = 1234
OMERO_IMAGE_NAME = f"{CROP_NAME}.tif"

# The last cell added to every run.
SAVE_RESULTS = """
import pathlib
import pickle

import tifffile

from bigfish_pypeline.config import save_config

out = pathlib.Path({folder!r})
save_config(config, out / "settings.yaml")
with open(out / "tables.pkl", "wb") as file:
    pickle.dump(tables_by_channel, file)
if masks is not None:
    tifffile.imwrite(out / "masks.tif", masks)
for index, tables in tables_by_channel.items():
    tables["spots"].to_csv(out / f"spots_ch{{index}}.csv", index=False)
    tables["clusters"].to_csv(out / f"clusters_ch{{index}}.csv", index=False)
"""

# A stand-in for the OMERO server, written into the folder the notebook runs in.
OMERO_STAND_IN = """
import json
import sys
from pathlib import Path

import numpy as np
import tifffile

sys.path.insert(0, {tests!r})
from test_io_omero import FakeConn, FakeImage

from bigfish_pypeline import omero_tools


class Conn(FakeConn):
    def close(self, hard=True):
        Path("closed.txt").write_text("closed")


def install():
    stack = tifffile.imread({crop!r})
    conn = Conn(images=[FakeImage({image_id}, {image_name!r}, stack[np.newaxis])])

    def connect_to_omero(username, host, port, password=None, secure=True):
        Path("login.json").write_text(json.dumps(
            dict(username=username, host=host, port=port, password_given=password is not None)
        ))
        return conn

    omero_tools.connect_to_omero = connect_to_omero
"""

# A stand-in for Cellpose, installed before the segmentation cell: three cells, and a count of the model loads.
CELLPOSE_STAND_IN = """
import sys

sys.path.insert(0, {tests!r})
from cellpose_standin import StandInModel

from bigfish_pypeline import segmentation

loads = []


def load_model(name, device, threads=None):
    loads.append(name)
    return StandInModel(n_cells=3)


segmentation.choose_device = lambda setting: ("cpu", "Cellpose runs on the CPU.", [])
segmentation.load_cellpose_model = load_model
"""


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def load_notebook():
    return nbformat.read(NOTEBOOK, as_version=4)


def tag_of(cell):
    return next((tag for tag in cell.metadata.get("tags", []) if tag.startswith("values:")), None)


def values_cell(notebook, step):
    found = [cell for cell in notebook.cells if tag_of(cell) == f"values:{step}"]
    assert len(found) == 1, f"values:{step} is in {len(found)} cells"
    return found[0]


def set_values(cells, step, **assignments):
    """Replace the right-hand side of named assignments in a values cell, keeping their comments."""
    cell = values_cell(cells, step) if hasattr(cells, "cells") else cells
    lines = cell.source.split("\n")
    for name, value in assignments.items():
        pattern = re.compile(rf"^{re.escape(name)} = (?P<value>.*?)(?P<comment>\s+#.*)?$")
        for position, line in enumerate(lines):
            found = pattern.match(line)
            if found:
                lines[position] = f"{name} = {value!r}{found.group('comment') or ''}"
                break
        else:
            raise AssertionError(f"{name} is not set in the values cell of {step}")
    cell.source = "\n".join(lines)


def repeat_for_channel(notebook, replacements):
    """Run the cells from the channel values to the result of a channel a second time,
    with other values, as a user does for another channel.

    replacements: {step: {name: value}} for the values cells of the repeated cells.
    """
    cells = notebook.cells
    first = next(i for i, cell in enumerate(cells) if tag_of(cell) == CHANNEL_FIRST_TAG)
    last = next(i for i, cell in enumerate(cells) if cell.id == CHANNEL_LAST_ID)
    again = copy.deepcopy(cells[first:last + 1])
    for cell in again:
        cell.id = f"{cell.id}-again"
        step = (tag_of(cell) or "").removeprefix("values:")
        if step in replacements:
            set_values(cell, step, **replacements[step])
    cells[last + 1:last + 1] = again


def position_of(notebook, cell_id):
    return next(i for i, cell in enumerate(notebook.cells) if cell.id == cell_id)


def insert_before(notebook, cell_id, source):
    cell = nbformat.v4.new_code_cell(source)
    cell.id = f"added-{cell_id}"
    notebook.cells.insert(position_of(notebook, cell_id), cell)


def insert_after(notebook, cell_id, source):
    cell = nbformat.v4.new_code_cell(source)
    cell.id = f"added-after-{cell_id}"
    notebook.cells.insert(position_of(notebook, cell_id) + 1, cell)


def copy_cells_after(notebook, first_id, last_id, after_id, suffix, replacements=None):
    """Copies of the cells from `first_id` to `last_id`, placed after the cell `after_id`, with
    other values: as when a user changes values and runs those cells again."""
    first, last = position_of(notebook, first_id), position_of(notebook, last_id)
    again = copy.deepcopy(notebook.cells[first:last + 1])
    for cell in again:
        cell.id = f"{cell.id}-{suffix}"
        step = (tag_of(cell) or "").removeprefix("values:")
        if step in (replacements or {}):
            set_values(cell, step, **replacements[step])
    position = position_of(notebook, after_id) + 1
    notebook.cells[position:position] = again


def run_notebook(notebook, work_folder, out_folder, allow_errors=False):
    """Execute a notebook in `work_folder` and return the executed copy; the settings, the tables
    and the settings file of step 13 are written to `out_folder`. Raises nbclient's
    CellExecutionError when a cell fails, unless `allow_errors`."""
    notebook = copy.deepcopy(notebook)
    work_folder, out_folder = Path(work_folder), Path(out_folder)
    out_folder.mkdir(parents=True, exist_ok=True)
    set_values(notebook, "batch", settings_file=str(out_folder / "batch-settings.yaml"))
    cell = nbformat.v4.new_code_cell(SAVE_RESULTS.format(folder=str(out_folder)))
    cell.id = "test-save-results"
    notebook.cells.append(cell)
    # the kernel of this environment, whatever the shell's PATH
    path = os.pathsep.join([str(Path(sys.executable).parent), os.environ.get("PATH", "")])
    with mock.patch.dict(os.environ, {"PATH": path}):
        client = NotebookClient(
            notebook, kernel_name="python3", timeout=300, allow_errors=allow_errors,
            resources={"metadata": {"path": str(work_folder)}},
        )
        client.execute()
    return notebook


def cell_by_id(notebook, cell_id):
    return next(cell for cell in notebook.cells if cell.id == cell_id)


def printed(notebook, cell_id):
    """The text a cell printed."""
    cell = cell_by_id(notebook, cell_id)
    return "".join(out.text for out in cell.outputs if out.output_type == "stream")


def mime_types(notebook, cell_id):
    """The richest outputs of a cell, one list of types for each figure or table shown."""
    cell = cell_by_id(notebook, cell_id)
    return [list(out.data) for out in cell.outputs if out.output_type in ("display_data", "execute_result")]


def n_pictures(notebook, cell_id):
    return sum("image/png" in types for types in mime_types(notebook, cell_id))


def problem_shown(notebook, cell_id):
    """What a cell that stopped with a problem showed: one line on the error stream, no traceback."""
    outputs = cell_by_id(notebook, cell_id).outputs
    assert [out.output_type for out in outputs][-1:] == ["stream"], outputs
    shown = [out for out in outputs if out.output_type == "stream" and out.name == "stderr"]
    assert len(shown) == 1 and not [out for out in outputs if out.output_type == "error"]
    return shown[0].text


def assert_everything_ran(notebook):
    for cell in notebook.cells:
        if cell.cell_type == "code":
            assert cell.execution_count is not None, f"cell {cell.id} did not run"
            assert not [out for out in cell.outputs if out.output_type == "error"], cell.id


def saved_folder(notebook):
    """The run folder that step 12 saved the results in."""
    return Path(re.search(r"Results saved in (.*)", printed(notebook, "save")).group(1))


def batch_run_folder(output_folder):
    """The one run folder in an output folder."""
    folders = [path for path in Path(output_folder).iterdir() if path.is_dir()]
    assert len(folders) == 1, folders
    return folders[0]


def batch_of_settings(base):
    """The run folder of the batch command on the settings file that step 13 saved in `base/out`;
    the command is run the first time only."""
    output = Path(base) / "batch"
    if not output.is_dir() or not any(output.iterdir()):
        assert cli.main(["batch", str(Path(base) / "out" / "batch-settings.yaml")]) == 0
    return batch_run_folder(output)


def assert_shown_tables_were_saved(folder, image_name, base):
    """The tables the notebook held in memory are, written as the batch writes them, those saved in `folder`."""
    assert_tables_saved(
        load_config(Path(folder) / "run_config.yaml"), image_name, tables_of(Path(base) / "out"), folder,
        Path(tempfile.mkdtemp(dir=base)),
    )


def assert_batch_gives_the_saved_results(saved, batch_folder):
    """The batch's run folder and the one step 12 saved hold the same results. The settings differ in what
    the batch is told to list (images whose names contain the filter, where the notebook saves one image)
    and in the folder of the results."""
    path = Path(batch_folder) / "run_config.yaml"
    save_config(with_changes(load_config(path), lambda data: data["run"]["input"].update(filter="")), path)
    assert_same_results(saved, batch_folder, same_output_folder=False)


def reference_config(overrides=None):
    """The test kit's settings with changes to its one channel: nested dictionaries, as in the settings file."""
    data = load_config(TEST_DATA / f"{CROP_NAME}_config.yaml").to_dict()
    for name, value in (overrides or {}).items():
        if isinstance(value, dict):
            data["channels"][0][name] = {**data["channels"][0][name], **value}
        else:
            data["channels"][0][name] = value
    return parse_config(data)


# The channel settings of the pipeline's defaults (the notebook's values as committed), written
# over the test kit's settings, which reproduce the old v1 run (top-hat, manual 18, clusters 600 and 12).
DEFAULT_CHANNEL = {
    "background": {"method": "rolling_ball", "radius_px": 5},
    "threshold": {"mode": "auto", "value": None, "lower_limit": None, "calibration_filter": "sypN"},
    "clusters": {"radius_nm": 500, "min_spots": 4},
}


def default_config(overrides=None):
    """The settings the notebook gives as committed (the defaults) for the test kit's channel 2,
    with changes to its one channel."""
    merged = {name: dict(value) for name, value in DEFAULT_CHANNEL.items()}
    for name, value in (overrides or {}).items():
        merged[name] = {**merged.get(name, {}), **value} if isinstance(value, dict) else value
    return reference_config(merged)


def groups(config):
    """The groups of settings that steps 1 to 9 of the notebook set."""
    data = config.to_dict()
    return {name: data[name] for name in ("image", "microscope", "channels")}


def expected_tables(config, image_name, channel_index=FISH_CHANNEL, masks=None):
    """The spots and clusters tables of the steps called one by one, as csv text."""
    image = io.read_channel(TEST_DATA / f"{CROP_NAME}.tif", "ZCYX", channel_index)
    tables = run_steps(config, image_name, image, masks)
    return (
        tables["spots"].to_csv(index=False),
        tables["clusters"].to_csv(index=False),
    )


def assert_tables(out_folder, config, image_name, channel_index=FISH_CHANNEL, masks=None):
    spots, clusters = expected_tables(config, image_name, channel_index, masks)
    assert (Path(out_folder) / f"spots_ch{channel_index}.csv").read_text() == spots
    assert (Path(out_folder) / f"clusters_ch{channel_index}.csv").read_text() == clusters


def tables_of(out_folder):
    with open(Path(out_folder) / "tables.pkl", "rb") as file:
        return pickle.load(file)


def label_image():
    return tifffile.imread(LABELS)


@pytest.fixture(scope="module")
def committed():
    return load_notebook()


# ---------------------------------------------------------------------------
# The committed file
# ---------------------------------------------------------------------------


def test_the_notebook_is_valid_nbformat_with_the_python3_kernel(committed):
    nbformat.validate(committed)
    assert committed.nbformat == 4
    assert committed.metadata["kernelspec"]["name"] == "python3"


def test_the_notebook_is_committed_without_outputs_or_execution_counts(committed):
    for cell in committed.cells:
        if cell.cell_type == "code":
            assert cell.outputs == [], cell.id
            assert cell.execution_count is None, cell.id


def test_the_values_tags_are_unique_and_cover_every_step(committed):
    tags = [tag_of(cell) for cell in committed.cells if tag_of(cell)]
    assert len(tags) == len(set(tags))
    assert tags == [f"values:{step}" for step in VALUES_STEPS]
    assert all(cell.cell_type == "code" for cell in committed.cells if tag_of(cell))


def test_the_notebook_has_no_path_outside_the_repository(committed):
    text = NOTEBOOK.read_text(encoding="utf-8")
    assert not re.search(r"/(Users|home|private|tmp|var|Volumes)/|[A-Za-z]:\\\\|~/", text)
    folders = re.findall(r'^folder = "([^"]*)"', values_cell(committed, "source").source, re.M)
    assert folders == ["../tests/data"]
    assert (NOTEBOOK_FOLDER / folders[0]).resolve() == TEST_DATA.resolve()
    for password in ("password =", "password="):
        assert password not in text


def test_every_values_cell_holds_only_commented_assignments(committed):
    for step in VALUES_STEPS:
        source = values_cell(committed, step).source
        lines = source.split("\n")
        assert lines[0].startswith("# Values for step"), step
        for line in lines[1:]:
            assert line.startswith("# ") or re.match(r"^\w+ = .+\s+# \S", line), (step, line)
        names = [node.targets[0].id for node in ast.parse(source).body]
        assert len(names) == len(set(names)), step


def test_the_names_of_the_values_are_unique_in_the_whole_notebook(committed):
    names = [
        node.targets[0].id for step in VALUES_STEPS for node in ast.parse(values_cell(committed, step).source).body
    ]
    assert len(names) == len(set(names))


def test_the_notebook_leaves_the_pipeline_to_the_package(committed):
    code = "\n".join(cell.source for cell in committed.cells if cell.cell_type == "code")
    for lower_level in (
        "detect_spots", "filter_channel", "decompose_dense_regions", "detect_clusters",
        "measure_spots", "bigfish.detection", "bigfish.stack", "get_seed",
        "tifffile", "assign_cells", "segment_cells", "pretreat_channel", "calibrate_threshold",
        "run_calibration",
    ):
        assert lower_level not in code, lower_level
    assert not re.search(r"(?<!steps\.)\bfit_subpixel\(", code)


def test_the_values_helper_changes_only_the_value_and_keeps_the_comment(committed):
    cell = copy.deepcopy(values_cell(committed, "threshold"))
    before = cell.source.split("\n")

    set_values(cell, "threshold", threshold_mode="auto", lower_limit=5)

    after = cell.source.split("\n")
    changed = [line for line, old in zip(after, before) if line != old]
    assert [line.split("  ")[0] for line in changed] == ['threshold_mode = \'auto\'', "lower_limit = 5"]
    assert all("  # " in line for line in changed)
    with pytest.raises(AssertionError, match="not set"):
        set_values(cell, "threshold", no_such_value=1)


def committed_values(committed):
    """Every value of every values cell as committed, by name."""
    found = {}
    for step in VALUES_STEPS:
        for node in ast.parse(values_cell(committed, step).source).body:
            found[node.targets[0].id] = ast.literal_eval(node.value)
    return found


def test_the_values_as_committed_are_the_defaults_of_the_settings(committed):
    from bigfish_pypeline import config as models

    channel = models.ChannelSettings(index=0)
    microscope = models.MicroscopeSettings()
    segmentation = models.SegmentationSettings()
    cellpose = segmentation.cellpose
    outputs = models.OutputSettings()
    run = models.RunSettings()
    defaults = {
        # step 3
        "extension": models.InputSettings().extension,
        "omero_port": models.OMERO_PORT,
        # step 4
        "microscope_type": microscope.type,
        "numerical_aperture": microscope.NA,
        "refractive_index": microscope.RI,
        # step 5
        "excitation_nm": channel.ex,
        "emission_nm": channel.em,
        "assay_type": models.ASSAY_SMFISH,  # the smFISH preset equals the defaults
        # step 6
        "background_method": channel.background.method,
        "background_radius_px": channel.background.radius_px,
        # step 7
        "threshold_mode": channel.threshold.mode,
        "threshold_value": channel.threshold.value,
        "lower_limit": channel.threshold.lower_limit,
        "bailout_max_spots": channel.bailout.max_spots,
        # step 8
        "alpha": channel.decomposition.alpha,
        "beta": channel.decomposition.beta,
        "use_subpixel": channel.subpixel.enabled,
        "cluster_radius_nm": channel.clusters.radius_nm,
        "cluster_min_spots": channel.clusters.min_spots,
        "measure_snr": channel.measurements.snr,
        "measure_intensity": channel.measurements.intensity,
        # step 10
        "cell_source": segmentation.source,
        "label_folder": segmentation.label_folder,
        "segmentation_channel": segmentation.channel,
        "projection": segmentation.projection,
        "first_plane": segmentation.z_planes.first,
        "last_plane": segmentation.z_planes.last,
        "cellpose_diameter": cellpose.diameter,
        "flow_threshold": cellpose.flow_threshold,
        "cell_probability_threshold": cellpose.cellprob_threshold,
        "min_cell_size": cellpose.min_size,
        "max_cell_size_fraction": cellpose.max_size_fraction,
        "subtract_background": segmentation.background.enabled,
        "segmentation_background_method": segmentation.background.method,
        "segmentation_background_radius_px": segmentation.background.radius_px,
        "clip_above": segmentation.clip.enabled,
        "clip_value": segmentation.clip.value,
        "median_px": segmentation.median_px,
        "gaussian_sigma_px": segmentation.gaussian_sigma_px,
        "cellpose_model": cellpose.model,
        "normalise": cellpose.normalize,
        "batch_size": cellpose.batch_size,
        "niter": cellpose.niter,
        "cellpose_device": segmentation.device,
        "drop_border_cells": segmentation.drop_border_cells,
        # step 12
        "output_folder": run.output_folder,
        "save_label_image": outputs.label_images,
        "save_arrays": outputs.npz,
        "qc_elbow_plot": outputs.qc.elbow_plot,
        "qc_detection": outputs.qc.detection,
        "qc_reference_spot": outputs.qc.reference_spot,
        "qc_cellpose": outputs.qc.cellpose,
        "qc_final": outputs.qc.final,
        # step 13
        "batch_input_folder": run.input.folder,
        "batch_filter": run.input.filter,
        "batch_output_folder": run.output_folder,
        "batch_workers": run.workers,
        "batch_dataset_id": run.input.omero.dataset_id,
        "batch_image_ids": run.input.omero.image_ids,
    }
    # the facts of the test kit's image and of the kit's calibration images, a choice made for the run,
    # and values that are not settings
    not_settings = {
        "image_source", "cell_results", "folder", "name_filter", "image_number", "omero_host",
        "omero_username", "omero_image_id", "layout", "voxel_size_yx_nm", "voxel_size_z_nm",
        "show_previews", "channel_index", "channel_name", "profile_start", "profile_end",
        "save_log_picture", "log_picture_file", "calibration_filter", "interactive_view",
        "save_results", "settings_file",
        # None keeps the choice of the assay type
        "use_decomposition", "use_clusters",
    }
    values = committed_values(committed)

    assert set(values) == set(defaults) | not_settings
    for name, default in defaults.items():
        assert values[name] == default, name
    assert values["use_decomposition"] is None and values["use_clusters"] is None
    # the test kit's own facts
    assert (values["layout"], values["voxel_size_yx_nm"], values["voxel_size_z_nm"]) == ("ZCYX", 65, 200)
    assert (values["channel_index"], values["channel_name"]) == (FISH_CHANNEL, "jim-exon")
    assert values["calibration_filter"] == "sypN"
    assert values["cell_results"] is True and values["save_results"] is False
    assert values["interactive_view"] is False
    # the settings file is made in a folder named like the batch's own results folder, next to the notebook
    assert values["settings_file"] == "bigfish_results/batch-settings.yaml"


def test_the_calibration_filter_of_the_kit_matches_the_test_image_only(committed):
    value = committed_values(committed)["calibration_filter"]

    listed = io.list_images(TEST_DATA, value, ".tif")

    assert [path.name for path in listed] == [f"{CROP_NAME}.tif"]


# ---------------------------------------------------------------------------
# The notebook as committed, run from its own folder on the tissue crop
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def committed_run(committed, tmp_path_factory):
    out = tmp_path_factory.mktemp("committed_out")
    executed = run_notebook(committed, NOTEBOOK_FOLDER, out)
    return executed, out


@pytest.fixture(scope="module")
def without_cells_run(committed, tmp_path_factory):
    """The notebook as committed, with cell results switched off, so that no model is needed; and with
    step 12 saving the results and step 13 giving a batch of this one image."""
    base = tmp_path_factory.mktemp("without_cells")
    notebook = copy.deepcopy(committed)
    set_values(notebook, "source", cell_results=False)
    set_values(notebook, "save", save_results=True, output_folder=str(base / "saved"))
    set_values(notebook, "batch", batch_filter=CROP_NAME, batch_output_folder=str(base / "batch"))
    executed = run_notebook(notebook, NOTEBOOK_FOLDER, base / "out")
    return executed, base


@pytest.mark.cellpose
def test_the_committed_notebook_runs_top_to_bottom_with_cellpose(committed_run):
    executed, out = committed_run

    assert_everything_ran(executed)
    found = int(re.search(r"Cellpose found (\d+) cells", printed(executed, "segmentation")).group(1))
    assert found > 0
    assert n_pictures(executed, "segmentation") == 1  # the four panels are one figure
    assert n_pictures(executed, "assign") == 1
    assert "text/html" in mime_types(executed, "assign")[-1]  # the first rows of the cells table
    assert printed(executed, "save") == "Nothing is saved: save_results is False.\n"
    # the cells of Cellpose are those the tables and the settings file hold
    masks = tifffile.imread(out / "masks.tif")
    assert len(np.unique(masks[masks > 0])) == found
    assert_tables(out, default_config(), CROP_NAME, masks=masks)
    saved = load_config(out / "settings.yaml")
    assert saved.segmentation.enabled and saved.segmentation.source == "cellpose"
    assert saved.segmentation.cellpose.model == "cpsam_v2" and saved.segmentation.channel == 0
    # the folder of the notebook and the test kit are left as they were found
    assert not list(NOTEBOOK_FOLDER.glob("*.tif"))
    assert not (TEST_DATA / "bigfish_results").exists()


def test_the_committed_notebook_runs_top_to_bottom_without_cells(without_cells_run):
    executed, _ = without_cells_run

    assert_everything_ran(executed)
    assert "0  sypN_DAPI_Phal_jim-exon_crop.tif" in printed(executed, "source-open")
    assert "Layout: ZCYX (11 planes, 3 channels)" in printed(executed, "image-info")
    assert "Channel 2 read: (11, 384, 384)" in printed(executed, "channel")
    assert not list(NOTEBOOK_FOLDER.glob("*.tif"))
    assert not (TEST_DATA / "bigfish_results").exists()


def test_the_committed_notebook_shows_its_figures(without_cells_run):
    executed, _ = without_cells_run

    # the figures of matplotlib are pictures; the interactive LoG view is a plotly output
    assert n_pictures(executed, "previews") == 1
    assert n_pictures(executed, "log-picture") == 2
    assert n_pictures(executed, "threshold") == 3  # elbow plot, histogram, detection plot
    assert n_pictures(executed, "dense") == 1
    assert n_pictures(executed, "clusters") == 1
    log_view = mime_types(executed, "filter")
    assert log_view and all("application/vnd.plotly.v1+json" in types for types in log_view)
    assert "text/html" in mime_types(executed, "clusters")[-1]  # the first rows of the spots table


def test_the_committed_notebook_gives_the_default_settings_for_the_test_kit_image(without_cells_run):
    executed, base = without_cells_run

    saved = load_config(base / "out" / "settings.yaml")
    assert groups(saved) == groups(default_config())
    assert [channel.index for channel in saved.channels] == [FISH_CHANNEL]
    assert not saved.segmentation.enabled  # cell_results is off in this run
    assert saved.resolved is None


def test_the_committed_notebook_gives_the_spots_and_clusters_of_the_steps(without_cells_run):
    executed, base = without_cells_run

    assert_tables(base / "out", default_config(), CROP_NAME)
    assert "Threshold used: 12.0 (automatic)." in printed(executed, "threshold")
    assert "601 spots found." in printed(executed, "threshold")
    assert "Spots before decomposition: 601; after: 868." in printed(executed, "dense")
    assert "29 clusters, holding 230 of the 868 spots." in printed(executed, "clusters")


def test_steps_that_are_switched_off_print_one_line(without_cells_run):
    executed, _ = without_cells_run

    assert printed(executed, "dense").endswith("Subpixel fitting is switched off for this channel.\n")
    assert printed(executed, "clusters").endswith("Measurements are switched off for this channel.\n")
    assert printed(executed, "omero-close") == "There is no OMERO session to close.\n"


def test_with_cell_results_off_steps_10_and_11_say_so(without_cells_run):
    executed, base = without_cells_run

    assert printed(executed, "segmentation") == (
        "Cell results are switched off in step 3: spots are counted for the whole image.\n"
    )
    assert printed(executed, "assign") == (
        "Cell results are switched off in step 3, so there are no cells to assign spots to.\n"
    )
    assert mime_types(executed, "segmentation") == [] and mime_types(executed, "assign") == []
    assert not (base / "out" / "masks.tif").exists()


def test_with_cell_results_off_the_results_are_still_saved(without_cells_run):
    executed, base = without_cells_run

    folder = saved_folder(executed)
    assert folder.parent == base / "saved"
    assert "finished" in printed(executed, "save")
    table = pd.read_csv(folder / "images.csv")
    assert list(table["status"]) == ["done"] and list(table["channel"]) == [FISH_CHANNEL]
    assert_shown_tables_were_saved(folder, CROP_NAME, base)
    assert load_config(folder / "run_config.yaml").run.output_folder == str(base / "saved")


def test_step_13_saves_the_settings_and_prints_the_commands(without_cells_run):
    executed, base = without_cells_run

    file = base / "out" / "batch-settings.yaml"
    text = printed(executed, "batch")
    assert f"Settings saved in {file.resolve()}" in text
    assert f"bigfish-pypeline check {file.resolve()}" in text
    assert f"bigfish-pypeline batch {file.resolve()}" in text
    shown = yaml.safe_load(text.split("Settings saved in")[0])
    settings = load_config(file)
    assert parse_config(shown) == settings
    # the folder of the open image, every image of it, the output folder given, and no calibrated value
    assert settings.run.input.source == "local"
    assert Path(settings.run.input.folder) == TEST_DATA.resolve()
    assert settings.run.input.filter == CROP_NAME and settings.run.workers == "auto"
    assert settings.run.output_folder == str(base / "batch")
    assert settings.resolved is None
    assert groups(settings) == groups(default_config())


def test_the_settings_file_of_the_notebook_runs_unchanged_through_the_batch_command(without_cells_run):
    executed, base = without_cells_run

    assert_batch_gives_the_saved_results(saved_folder(executed), batch_of_settings(base))


# ---------------------------------------------------------------------------
# Label files: the tables of step 11 are the batch's
# ---------------------------------------------------------------------------


KIT_VALUES = {
    "background": {"background_method": "tophat"},
    "threshold": {"threshold_mode": "manual", "threshold_value": 18},
    "clusters": {"cluster_radius_nm": 600, "cluster_min_spots": 12},
}


def with_label_files(notebook, base, kit_values=False, **save):
    """The notebook with the tissue crop's label file as the cells and the results saved in `base`."""
    set_values(notebook, "source", folder=str(TEST_DATA))
    set_values(notebook, "image", show_previews=False)
    set_values(notebook, "segmentation", cell_source="label_files", label_folder=str(TEST_DATA))
    set_values(notebook, "save", save_results=True, output_folder=str(base / "saved"), **save)
    set_values(notebook, "batch", batch_filter=CROP_NAME, batch_output_folder=str(base / "batch"))
    if kit_values:
        for step, values in KIT_VALUES.items():
            set_values(notebook, step, **values)


@pytest.fixture(scope="module")
def label_files_run(committed, tmp_path_factory):
    """The tissue crop with the kit's values and its label file, saved by step 12."""
    base = tmp_path_factory.mktemp("label_files")
    notebook = copy.deepcopy(committed)
    with_label_files(notebook, base, kit_values=True)
    executed = run_notebook(notebook, base, base / "out")
    return executed, base


def test_label_files_give_the_cells_of_the_file(label_files_run):
    executed, base = label_files_run

    assert printed(executed, "segmentation") == "44 cells in the label file.\n"
    assert n_pictures(executed, "assign") == 1
    np.testing.assert_array_equal(tifffile.imread(base / "out" / "masks.tif"), label_image())
    assert "Threshold used: 18.0 (manual)." in printed(executed, "threshold")


def test_the_tables_of_step_11_are_those_of_the_steps_with_the_label_file(label_files_run):
    _, base = label_files_run

    assert_tables(base / "out", reference_config(), CROP_NAME, masks=label_image())
    cells = tables_of(base / "out")[FISH_CHANNEL]["cells"]
    assert len(cells) == 44


def test_the_tables_of_step_11_equal_those_of_the_batch_for_the_same_settings(label_files_run):
    _, base = label_files_run

    assert_tables_saved(
        load_config(base / "out" / "settings.yaml"), CROP_NAME, tables_of(base / "out"), batch_of_settings(base),
        Path(tempfile.mkdtemp(dir=base)),
    )


def test_done_when_the_settings_file_runs_unchanged_and_gives_the_tables_the_notebook_saved(label_files_run):
    executed, base = label_files_run

    saved = saved_folder(executed)
    settings = load_config(base / "out" / "batch-settings.yaml")
    assert settings.segmentation.source == "label_files"
    assert Path(settings.segmentation.label_folder) == TEST_DATA.resolve()
    assert_batch_gives_the_saved_results(saved, batch_of_settings(base))
    # what the notebook saved is what it showed
    assert_shown_tables_were_saved(saved, CROP_NAME, base)


# ---------------------------------------------------------------------------
# The stand-in for Cellpose: the model is loaded once
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def stand_in_cellpose_run(committed, tmp_path_factory):
    base = tmp_path_factory.mktemp("stand_in_cellpose")
    notebook = copy.deepcopy(committed)
    set_values(notebook, "source", folder=str(TEST_DATA))
    set_values(notebook, "image", show_previews=False)
    set_values(notebook, "segmentation", cellpose_diameter=60)
    set_values(notebook, "save", save_results=True, output_folder=str(base / "saved"))
    insert_before(notebook, "values-segmentation", CELLPOSE_STAND_IN.format(tests=str(Path(__file__).resolve().parent)))
    # the cell again with the same values, then again with another model
    copy_cells_after(notebook, "segmentation", "segmentation", "segmentation", "again")
    copy_cells_after(
        notebook, "values-segmentation", "segmentation", "segmentation-again", "other",
        {"segmentation": {"cellpose_model": "another-model"}},
    )
    insert_after(notebook, "segmentation-other", "print('loads:', loads)")
    executed = run_notebook(notebook, base, base / "out")
    return executed, base


def test_the_cellpose_model_is_loaded_once_and_again_only_when_it_changes(stand_in_cellpose_run):
    executed, _ = stand_in_cellpose_run

    # the cell run again with the same values loads nothing; another model is loaded once
    assert printed(executed, "added-after-segmentation-other") == "loads: ['cpsam_v2', 'another-model']\n"
    for cell_id in ("segmentation", "segmentation-again", "segmentation-other"):
        # the device is named each time the cell runs
        assert printed(executed, cell_id).count("Cellpose runs on the CPU.") == 1
        assert "Cellpose found 3 cells." in printed(executed, cell_id)


def test_the_cells_found_in_step_10_are_saved_as_they_are(stand_in_cellpose_run):
    executed, base = stand_in_cellpose_run

    masks = tifffile.imread(base / "out" / "masks.tif")
    folder = saved_folder(executed)
    np.testing.assert_array_equal(tifffile.imread(folder / "labels" / f"{CROP_NAME}_seglabels.tif"), masks)
    assert len(np.unique(masks[masks > 0])) == 3
    assert_shown_tables_were_saved(folder, CROP_NAME, base)
    assert load_config(folder / "run_config.yaml").segmentation.cellpose.diameter == 60


# ---------------------------------------------------------------------------
# Values replaced: calibrated threshold, the amplified preset, subpixel fitting and measurements
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def calibrated_run(committed, tmp_path_factory):
    base = tmp_path_factory.mktemp("calibrated")
    images = base / "images"
    images.mkdir()
    for name in ("crop_a", "crop_b"):
        shutil.copy(TEST_DATA / f"{CROP_NAME}.tif", images / f"{name}.tif")
    (images / "other.tif").write_bytes(b"not an image")  # listed, but not named by the calibration filter

    notebook = copy.deepcopy(committed)
    set_values(notebook, "source", folder=str(images), name_filter="", cell_results=False)
    set_values(notebook, "channel", assay_type="amplified")
    set_values(notebook, "background", background_radius_px=6)
    set_values(notebook, "log-picture", save_log_picture=True, log_picture_file="log.tif")
    set_values(
        notebook, "threshold", threshold_mode="calibrated", lower_limit=5, calibration_filter="crop_",
        bailout_max_spots=100000,
    )
    set_values(notebook, "dense-regions", use_subpixel=True)
    set_values(notebook, "clusters", measure_snr=True, measure_intensity=True)
    work = base / "work"
    work.mkdir()
    executed = run_notebook(notebook, work, base / "out")
    return executed, base, work


def test_calibration_gives_the_median_of_the_images_and_records_it_in_the_settings(calibrated_run):
    executed, base, work = calibrated_run

    # the automatic value of the crop with the same background and lower limit
    auto = default_config({"background": {"radius_px": 6}, "threshold": {"lower_limit": 5}})
    image = io.read_channel(TEST_DATA / f"{CROP_NAME}.tif", "ZCYX", FISH_CHANNEL)
    radius = steps.spot_radius(auto, auto.channels[0])
    filtered = steps.filter_image(auto, auto.channels[0], image, radius["spot_radius_px"])
    value = steps.detect(auto, auto.channels[0], filtered["rna_log"], radius["spot_radius_px"])["threshold"]

    saved = load_config(base / "out" / "settings.yaml")
    assert saved.resolved.thresholds == {FISH_CHANNEL: pytest.approx(value)}
    assert saved.resolved.images == ["crop_a.tif", "crop_b.tif"]
    text = printed(executed, "threshold")
    assert f"crop_a, channel 2 (calibration): automatic threshold {value:g}" in text
    assert f"crop_b, channel 2 (calibration): automatic threshold {value:g}" in text
    assert n_pictures(executed, "threshold") == 4  # calibration plot, elbow plot, histogram, detection plot
    assert f"Threshold used: {value:.1f} (calibrated)." in text


def test_the_amplified_preset_switches_decomposition_and_clusters_off(calibrated_run):
    executed, base, _ = calibrated_run

    assert printed(executed, "dense").startswith("Decomposition is switched off for this channel.\n")
    assert printed(executed, "clusters").startswith("Clusters are switched off for this channel.\n")
    assert n_pictures(executed, "dense") == 0
    saved = load_config(base / "out" / "settings.yaml")
    channel = saved.channels[0]
    assert not channel.decomposition.enabled and not channel.clusters.enabled
    assert channel.subpixel.enabled
    assert channel.measurements.snr and channel.measurements.intensity
    assert not saved.segmentation.enabled  # cell_results is off
    assert channel.bailout.enabled and channel.bailout.max_spots == 100000


def test_the_settings_and_tables_with_calibration_subpixel_and_measurements(calibrated_run):
    executed, base, _ = calibrated_run

    saved = load_config(base / "out" / "settings.yaml")
    value = saved.resolved.thresholds[FISH_CHANNEL]
    expected = default_config({
        "background": {"radius_px": 6},
        "threshold": {"mode": "calibrated", "lower_limit": 5, "calibration_filter": "crop_"},
        "bailout": {"enabled": True, "max_spots": 100000},
        "decomposition": {"enabled": False},
        "clusters": {"enabled": False},
        "subpixel": {"enabled": True},
        "measurements": {"snr": True, "intensity": True},
    }).with_resolved(["crop_a.tif", "crop_b.tif"], {FISH_CHANNEL: value})
    assert groups(saved) == groups(expected)
    assert_tables(base / "out", expected, "crop_a")
    spots = (base / "out" / f"spots_ch{FISH_CHANNEL}.csv").read_text().split("\n")[0]
    assert {"snr", "log_intensity"} <= set(spots.split(","))
    assert printed(executed, "clusters").endswith("Measured for each spot: snr, log_intensity\n")
    assert_everything_ran(executed)


def test_the_settings_file_of_a_calibrated_channel_leaves_the_value_out_for_the_batch_to_find(calibrated_run):
    _, base, _ = calibrated_run

    settings = load_config(base / "out" / "batch-settings.yaml")

    assert settings.resolved is None
    channel = settings.channels[0]
    assert channel.threshold.mode == "calibrated" and channel.threshold.calibration_filter == "crop_"


def test_the_log_picture_is_saved_as_a_tiff_with_the_pixel_size(calibrated_run):
    _, _, work = calibrated_run

    with tifffile.TiffFile(work / "log.tif") as tif:
        assert tif.series[0].shape == (384, 384)
        assert tif.series[0].dtype == np.float32
    assert io.get_image_info(work / "log.tif").voxel_size_x == pytest.approx(65)


@pytest.fixture(scope="module")
def calibrated_by_the_mode_alone(committed, tmp_path_factory):
    """Only `threshold_mode` is changed: the committed calibration filter matches the test image."""
    base = tmp_path_factory.mktemp("calibrated_alone")
    notebook = copy.deepcopy(committed)
    set_values(notebook, "source", cell_results=False)
    set_values(notebook, "threshold", threshold_mode="calibrated")
    executed = run_notebook(notebook, NOTEBOOK_FOLDER, base)
    return executed, base


def test_calibrated_mode_works_by_changing_the_mode_alone(calibrated_by_the_mode_alone):
    executed, base = calibrated_by_the_mode_alone

    assert_everything_ran(executed)
    text = printed(executed, "threshold")
    assert f"{CROP_NAME}, channel 2 (calibration): automatic threshold 12\n" in text
    assert "Threshold used: 12.0 (calibrated)." in text
    assert n_pictures(executed, "threshold") == 4
    saved = load_config(base / "settings.yaml")
    assert saved.resolved.thresholds == {FISH_CHANNEL: pytest.approx(12.0)}
    assert saved.channels[0].threshold.mode == "calibrated"
    assert saved.channels[0].threshold.calibration_filter == "sypN"


def test_each_calibration_image_is_listed_with_its_value_as_it_is_read(calibrated_run):
    executed, _, _ = calibrated_run

    lines = [line for line in printed(executed, "threshold").split("\n") if "(calibration)" in line]
    assert len(lines) == 2


# ---------------------------------------------------------------------------
# Values replaced: two channels, one after the other, saved together
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def two_channel_run(committed, tmp_path_factory):
    base = tmp_path_factory.mktemp("two_channels")
    notebook = copy.deepcopy(committed)
    # the first channel has the values of the test kit's settings file (the old v1 run)
    with_label_files(notebook, base, kit_values=True)
    # the second is channel 0, with the defaults, an automatic threshold with a lower limit, amplified FISH
    repeat_for_channel(notebook, {
        "channel": {"channel_index": 0, "channel_name": "DAPI", "assay_type": "amplified"},
        "background": {"background_method": "rolling_ball", "background_radius_px": 8},
        "threshold": {"threshold_mode": "auto", "threshold_value": None, "lower_limit": 10},
        "clusters": {"cluster_radius_nm": 500, "cluster_min_spots": 4},
    })
    # the first channel's pictures, followed before the second channel is read and looked for after it
    insert_before(notebook, "channel-again", """
import weakref
first_channel = [weakref.ref(item) for item in (image, filtered["rna"], filtered["rna_log"])]
""")
    insert_after(notebook, "channel-again", "print([reference() is None for reference in first_channel], filtered is None)")
    executed = run_notebook(notebook, base, base / "out")
    return executed, base


def test_a_second_channel_tuned_after_the_first_gives_a_config_with_two_channels(two_channel_run):
    executed, base = two_channel_run

    saved = load_config(base / "out" / "settings.yaml")
    assert [channel.index for channel in saved.channels] == [2, 0]
    first, second = saved.channels
    assert (first.name, first.threshold.mode, first.threshold.value) == ("jim-exon", "manual", 18)
    assert first.decomposition.enabled and first.clusters.enabled
    assert (second.name, second.threshold.mode, second.threshold.lower_limit) == ("DAPI", "auto", 10)
    assert not second.decomposition.enabled and not second.clusters.enabled
    assert (first.background.method, second.background.method) == ("tophat", "rolling_ball")
    assert (first.background.radius_px, second.background.radius_px) == (5, 8)
    assert saved.image.axes == "ZCYX" and saved.image.voxel_size_nm.yx == 65
    assert_everything_ran(executed)


def test_the_first_channel_with_the_kits_values_gives_the_kits_settings_and_numbers(two_channel_run):
    executed, base = two_channel_run

    # the settings file of the test kit, which reproduces the v1 run: image, microscope and the channel
    kit = load_config(TEST_DATA / f"{CROP_NAME}_config.yaml").to_dict()
    saved = load_config(base / "out" / "settings.yaml").to_dict()
    assert kit["channels"][0]["threshold"].pop("calibration_filter") == ""
    assert saved["image"] == kit["image"]
    assert saved["microscope"] == kit["microscope"]
    # (the calibration filter is the one thing the notebook adds: it names the test image, for calibrated mode)
    assert saved["channels"][0]["threshold"].pop("calibration_filter") == "sypN"
    assert saved["channels"][0] == kit["channels"][0]
    # its spots and clusters are those of the steps for that file, and of the v1 run's numbers
    assert "Threshold used: 18.0 (manual)." in printed(executed, "threshold")
    assert "473 spots found." in printed(executed, "threshold")
    assert "The automatic threshold of this image would be 13.0." in printed(executed, "threshold")
    assert "Spots before decomposition: 473; after: 692." in printed(executed, "dense")
    assert "6 clusters, holding 94 of the 692 spots." in printed(executed, "clusters")


def test_the_threshold_used_is_shown_for_each_channel(two_channel_run):
    executed, _ = two_channel_run

    assert "(automatic)." in printed(executed, "threshold-again")
    assert printed(executed, "previews") == "Previews are switched off.\n"


def test_only_one_channel_is_in_memory_when_the_next_is_read(two_channel_run):
    executed, _ = two_channel_run

    # the first channel's picture and its filtered copies are gone
    assert printed(executed, "added-after-channel-again") == "[True, True, True] True\n"


def test_the_second_channel_is_read_and_its_settings_written_while_the_first_stay(two_channel_run):
    executed, _ = two_channel_run

    assert "Channel 0 read:" in printed(executed, "channel-again")
    assert "Spots before decomposition" in printed(executed, "dense")
    assert printed(executed, "dense-again").startswith("Decomposition is switched off for this channel.\n")


def test_both_channels_are_in_the_saved_results_and_in_the_settings_file(two_channel_run):
    executed, base = two_channel_run

    folder = saved_folder(executed)
    table = pd.read_csv(folder / "images.csv")
    assert list(table["channel"]) == [2, 0] and list(table["status"]) == ["done", "done"]
    assert [channel.index for channel in load_config(folder / "run_config.yaml").channels] == [2, 0]
    settings = load_config(base / "out" / "batch-settings.yaml")
    assert [channel.index for channel in settings.channels] == [2, 0]
    assert settings.channels[0].threshold.value == 18 and settings.channels[1].threshold.lower_limit == 10
    spots = pd.read_csv(folder / "per_image" / f"{CROP_NAME}_spots.csv")
    assert sorted(spots["channel"].unique()) == [0, 2]


def test_the_settings_file_with_both_channels_runs_unchanged_through_the_batch(two_channel_run):
    executed, base = two_channel_run

    assert_batch_gives_the_saved_results(saved_folder(executed), batch_of_settings(base))


def test_the_last_channel_in_memory_gives_the_tables_of_the_steps(two_channel_run):
    _, base = two_channel_run

    second = default_config({
        "index": 0, "name": "DAPI",
        "background": {"radius_px": 8},
        "threshold": {"lower_limit": 10},
        "decomposition": {"enabled": False},
        "clusters": {"enabled": False},
    })
    # step 11 was run for the second channel only: the first channel's tables are those of step 8b, without cells
    assert_tables(base / "out", second, CROP_NAME, channel_index=0, masks=label_image())
    assert_tables(base / "out", reference_config(), CROP_NAME, channel_index=2)


# ---------------------------------------------------------------------------
# The cultured-cell crop with the real Cellpose model
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def culture_run(committed, tmp_path_factory):
    base = tmp_path_factory.mktemp("culture")
    notebook = copy.deepcopy(committed)
    set_values(notebook, "source", folder=str(TEST_DATA), name_filter=CULTURE_NAME)
    set_values(notebook, "image", show_previews=False)
    set_values(notebook, "channel", channel_index=2, channel_name="exon-Q570")
    set_values(notebook, "segmentation", segmentation_channel=1, first_plane=12, last_plane=30)
    set_values(notebook, "save", save_results=True, output_folder=str(base / "saved"))
    set_values(notebook, "batch", batch_filter=CULTURE_NAME, batch_output_folder=str(base / "batch"))
    executed = run_notebook(notebook, base, base / "out")
    return executed, base


@pytest.mark.cellpose
def test_the_cultured_cell_crop_segments_planes_12_to_30_with_cellpose(culture_run):
    executed, base = culture_run

    assert_everything_ran(executed)
    assert int(re.search(r"Cellpose found (\d+) cells", printed(executed, "segmentation")).group(1)) > 0
    saved = load_config(saved_folder(executed) / "run_config.yaml")
    assert saved.segmentation.channel == 1
    assert (saved.segmentation.z_planes.first, saved.segmentation.z_planes.last) == (12, 30)


@pytest.mark.cellpose
def test_done_when_the_cultured_cell_settings_file_runs_unchanged_and_gives_the_saved_tables(culture_run):
    executed, base = culture_run

    folder = saved_folder(executed)
    assert_batch_gives_the_saved_results(folder, batch_of_settings(base))
    assert_shown_tables_were_saved(folder, CULTURE_NAME, base)


# ---------------------------------------------------------------------------
# Values that cannot be used, and what a user sees when a cell stops
# ---------------------------------------------------------------------------


def run_with_a_bad_value(committed, tmp_path, step, stops_in, cell_results=False, **assignments):
    """Run the notebook with a value that cannot be used, up to the cell that finds out.

    Returns what that cell wrote to the error stream, and the error nbclient raised for it.
    """
    notebook = copy.deepcopy(committed)
    set_values(notebook, "source", folder=str(TEST_DATA), cell_results=cell_results)
    set_values(notebook, step, **assignments)
    with pytest.raises(CellExecutionError) as stopped:
        run_notebook(notebook, tmp_path, tmp_path / "out")
    # the same run, up to the cell that stops, to see what the user sees
    stop = position_of(notebook, stops_in)
    notebook.cells = notebook.cells[:stop + 1]
    NotebookClient(
        notebook, kernel_name="python3", allow_errors=True, resources={"metadata": {"path": str(tmp_path)}},
    ).execute()
    outputs = notebook.cells[-1].outputs
    assert [out.output_type for out in outputs] == ["stream"]  # no traceback
    return outputs[0], stopped.value


def test_a_threshold_mode_that_does_not_exist_stops_with_the_packages_plain_message(committed, tmp_path):
    shown, error = run_with_a_bad_value(
        committed, tmp_path, "threshold", "threshold", threshold_mode="automatic",
    )

    assert error.ename == "ConfigError"
    assert shown.name == "stderr"
    assert shown.text == (
        "Problem: `channels[0].threshold.mode` must be one of `manual`, `auto` or `calibrated` "
        "(found `automatic`).\n"
    )


def test_a_layout_that_does_not_fit_the_image_stops_with_a_plain_message(committed, tmp_path):
    shown, error = run_with_a_bad_value(committed, tmp_path, "image", "previews", layout="ZYX")

    assert error.ename == "ImageReadError"
    assert shown.text == (
        "Problem: sypN_DAPI_Phal_jim-exon_crop.tif: the file has 4 axes (11 × 3 × 384 × 384) "
        "but the layout ZYX needs 3\n"
    )


def test_a_manual_threshold_without_a_value_is_refused(committed, tmp_path):
    shown, _ = run_with_a_bad_value(
        committed, tmp_path, "threshold", "threshold", threshold_mode="manual",
    )

    assert "`channels[0].threshold.value` is needed when `mode` is `manual`" in shown.text


def test_a_calibration_that_finds_no_images_says_so(committed, tmp_path):
    shown, error = run_with_a_bad_value(
        committed, tmp_path, "threshold", "threshold", threshold_mode="calibrated", calibration_filter="no such name",
    )

    assert error.ename == "BatchError"
    assert shown.text == "Problem: There are no calibration images for channel 2: no image name contains the calibration filter (`threshold.calibration_filter`). The filter is plain text that the names contain; `*` has no special meaning.\n"


def test_a_missing_label_file_says_so(committed, tmp_path):
    shown, error = run_with_a_bad_value(
        committed, tmp_path, "segmentation", "segmentation", cell_results=True, cell_source="label_files",
        label_folder=str(tmp_path),
    )

    assert error.ename == "LabelFileError"
    assert shown.text.startswith("Problem: ") and "seglabels" in shown.text


@pytest.fixture(scope="module")
def after_a_problem(committed, tmp_path_factory):
    """The threshold cell run again with a value that is refused, then the cells after it run."""
    base = tmp_path_factory.mktemp("after_a_problem")
    notebook = copy.deepcopy(committed)
    set_values(notebook, "source", folder=str(TEST_DATA), cell_results=False)
    set_values(notebook, "image", show_previews=False)
    copy_cells_after(
        notebook, "values-threshold", "threshold", "clusters", "refused", {"threshold": {"threshold_mode": "manual"}},
    )
    copy_cells_after(notebook, "values-dense-regions", "clusters", "threshold-refused", "after")
    copy_cells_after(notebook, "values-threshold", "threshold", "clusters-after", "mended", {"threshold": {"lower_limit": 5}})
    copy_cells_after(notebook, "values-dense-regions", "clusters", "threshold-mended", "last")
    executed = run_notebook(notebook, base, base / "out", allow_errors=True)
    return executed


def test_a_cell_that_stops_with_a_problem_is_shown_as_one_line(after_a_problem):
    text = problem_shown(after_a_problem, "threshold-refused")

    assert "`channels[0].threshold.value` is needed when `mode` is `manual`" in text
    assert text.startswith("Problem: ")


def test_the_cells_after_a_problem_do_not_show_results_for_the_values_before_it(after_a_problem):
    dense = problem_shown(after_a_problem, "dense-after")
    clusters = problem_shown(after_a_problem, "clusters-after")

    assert dense == (
        "Problem: Step 7 (the threshold) has not run, or it stopped with a problem. "
        "Run its cell first (after fixing the problem it showed), then run this one.\n"
    )
    assert clusters.startswith("Problem: Step 8a (dense regions and subpixel positions) has not run")
    for cell_id in ("dense-after", "clusters-after"):
        assert mime_types(after_a_problem, cell_id) == []
        assert "Spots before" not in printed(after_a_problem, cell_id)


def test_the_cells_run_again_once_the_cell_with_the_problem_has_run_to_the_end(after_a_problem):
    assert "Threshold used" in printed(after_a_problem, "threshold-mended")
    assert "Spots before decomposition" in printed(after_a_problem, "dense-last")
    assert "clusters" in printed(after_a_problem, "clusters-last")
    assert not [out for out in cell_by_id(after_a_problem, "clusters-last").outputs if out.output_type == "error"]


# ---------------------------------------------------------------------------
# Values changed and cells run again
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def assay_type_changed(committed, tmp_path_factory):
    """Decomposition and clusters switched off by hand; then set back to `None`; then the same
    channel run again from step 5 as `amplified`."""
    base = tmp_path_factory.mktemp("assay_type_changed")
    notebook = copy.deepcopy(committed)
    set_values(notebook, "source", folder=str(TEST_DATA), cell_results=False)
    set_values(notebook, "image", show_previews=False)
    set_values(notebook, "dense-regions", use_decomposition=False)
    set_values(notebook, "clusters", use_clusters=False)
    copy_cells_after(
        notebook, "values-dense-regions", "clusters", "clusters", "preset",
        {"dense-regions": {"use_decomposition": None}, "clusters": {"use_clusters": None}},
    )
    copy_cells_after(
        notebook, "values-channel", "clusters", "clusters-preset", "amplified",
        {"channel": {"assay_type": "amplified"}, "dense-regions": {"use_decomposition": None},
         "clusters": {"use_clusters": None}},
    )
    executed = run_notebook(notebook, base, base / "out")
    return executed, base


def test_none_gives_the_assay_types_choice_again_after_a_switch_was_set_by_hand(assay_type_changed):
    executed, _ = assay_type_changed

    assert printed(executed, "dense").startswith("Decomposition is switched off for this channel.\n")
    assert printed(executed, "clusters").startswith("Clusters are switched off for this channel.\n")
    assert printed(executed, "dense-preset").startswith("Spots before decomposition: 601; after: 868.\n")
    assert printed(executed, "clusters-preset").startswith("29 clusters, holding 230 of the 868 spots.\n")


def test_an_assay_type_changed_for_a_channel_already_tuned_is_used(assay_type_changed):
    executed, base = assay_type_changed

    assert printed(executed, "dense-amplified").startswith("Decomposition is switched off for this channel.\n")
    assert printed(executed, "clusters-amplified").startswith("Clusters are switched off for this channel.\n")
    saved = load_config(base / "out" / "settings.yaml")
    assert [channel.index for channel in saved.channels] == [FISH_CHANNEL]
    assert not saved.channels[0].decomposition.enabled and not saved.channels[0].clusters.enabled
    batch = load_config(base / "out" / "batch-settings.yaml").channels[0]
    assert not batch.decomposition.enabled and not batch.clusters.enabled


def test_step_5_names_the_channels_the_settings_hold(assay_type_changed, two_channel_run):
    assert printed(assay_type_changed[0], "channel").endswith("1 FISH channel in the settings: channel 2 (jim-exon).\n")
    assert printed(two_channel_run[0], "channel-again").endswith(
        "2 FISH channels in the settings: channels 2 (jim-exon) and 0 (DAPI).\n"
    )


def test_an_assay_type_that_does_not_exist_is_refused_for_a_channel_already_tuned(committed, tmp_path):
    notebook = copy.deepcopy(committed)
    set_values(notebook, "source", folder=str(TEST_DATA), cell_results=False)
    set_values(notebook, "image", show_previews=False)
    copy_cells_after(notebook, "values-channel", "filter", "clusters", "again", {"channel": {"assay_type": "HCR"}})

    executed = run_notebook(notebook, tmp_path, tmp_path / "out", allow_errors=True)

    assert problem_shown(executed, "channel-again") == (
        "Problem: `channel.assay_type` must be one of `smFISH` or `amplified` (found `HCR`). "
        "Use `amplified` for amplified FISH such as HCR or RNAscope.\n"
    )
    assert problem_shown(executed, "filter-again").startswith("Problem: Step 5 (the channel) has not run")


@pytest.fixture(scope="module")
def image_opened_again(committed, tmp_path_factory):
    """Every step run with the label file; then the image opened again (the first cell of step 4)
    and cells of later steps run before the cells in between; then everything run in order."""
    base = tmp_path_factory.mktemp("image_opened_again")
    notebook = copy.deepcopy(committed)
    with_label_files(notebook, base)
    set_values(notebook, "save", save_results=False)
    copy_cells_after(notebook, "image-info", "image-info", "assign", "reopened")
    last = "image-info-reopened"
    for cell_id in ("channel", "filter", "segmentation", "assign"):
        copy_cells_after(notebook, cell_id, cell_id, last, "early")
        last = f"{cell_id}-early"
    copy_cells_after(notebook, "previews", "previews", last, "reopened")
    copy_cells_after(notebook, "assign", "assign", "previews-reopened", "before-its-steps")
    copy_cells_after(notebook, "values-channel", "assign", "assign-before-its-steps", "last")
    executed = run_notebook(notebook, base, base / "out", allow_errors=True)
    return executed, base


def test_after_an_image_is_opened_no_cell_shows_the_image_opened_before(image_opened_again):
    executed, _ = image_opened_again

    step_4 = "Problem: Step 4 (image information) has not run, or it stopped with a problem."
    step_5 = "Problem: Step 5 (the channel) has not run, or it stopped with a problem."
    assert problem_shown(executed, "channel-early").startswith(step_4)
    assert problem_shown(executed, "filter-early").startswith(step_5)
    assert problem_shown(executed, "segmentation-early").startswith(step_5)
    assert problem_shown(executed, "assign-early").startswith("Problem: Step 8b")
    # with step 4 run to the end, the cells of the image opened before are still not used
    assert problem_shown(executed, "assign-before-its-steps").startswith("Problem: Step 8b")
    for cell_id in ("channel-early", "filter-early", "segmentation-early", "assign-early", "assign-before-its-steps"):
        assert mime_types(executed, cell_id) == []


def test_every_step_runs_again_for_the_image_opened(image_opened_again):
    executed, base = image_opened_again

    assert "Channel 2 read" in printed(executed, "channel-last")
    assert printed(executed, "segmentation-last") == printed(executed, "segmentation") == "44 cells in the label file.\n"
    assert mime_types(executed, "assign-last") == mime_types(executed, "assign")
    assert n_pictures(executed, "assign-last") == 1
    for cell_id in ("previews-reopened", "channel-last", "filter-last", "threshold-last", "dense-last",
                    "clusters-last", "segmentation-last", "assign-last", "save", "batch"):
        assert not [out for out in cell_by_id(executed, cell_id).outputs if out.output_type == "error"], cell_id
        assert not [out for out in cell_by_id(executed, cell_id).outputs if out.get("name") == "stderr"], cell_id


@pytest.fixture(scope="module")
def flat_image_run(committed, tmp_path_factory):
    """A flat image (layout CYX): the maximum projection of the tissue crop, with its label file."""
    base = tmp_path_factory.mktemp("flat_image")
    images, labels = base / "images", base / "labels"
    images.mkdir()
    labels.mkdir()
    crop = tifffile.imread(TEST_DATA / f"{CROP_NAME}.tif")
    tifffile.imwrite(
        images / "flat.tif", crop.max(axis=0), imagej=True, resolution=(1 / 0.065, 1 / 0.065),
        metadata={"unit": "um", "axes": "CYX"},
    )
    shutil.copy(LABELS, labels / "flat_seglabels.tif")
    notebook = copy.deepcopy(committed)
    set_values(notebook, "source", folder=str(images), name_filter="flat")
    set_values(notebook, "image", layout="CYX")
    set_values(notebook, "segmentation", cell_source="label_files", label_folder=str(labels))
    set_values(notebook, "save", save_results=True, output_folder=str(base / "saved"))
    set_values(notebook, "batch", batch_output_folder=str(base / "batch"))
    executed = run_notebook(notebook, base, base / "out")
    return executed, base


def test_a_flat_image_runs_top_to_bottom_and_its_axes_are_named_without_planes(flat_image_run):
    executed, _ = flat_image_run

    assert_everything_ran(executed)
    assert "Layout: CYX (1 plane, 3 channels)" in printed(executed, "image-info")
    assert printed(executed, "channel").startswith("Channel 2 read: (384, 384) (y, x), uint16\n")
    assert printed(executed, "filter") == "Spot radius in pixels (y, x): (0.99, 0.99)\n"
    assert "planes" not in printed(executed, "channel") + printed(executed, "filter")


def test_the_settings_file_of_a_flat_image_gives_the_tables_the_notebook_saved(flat_image_run):
    executed, base = flat_image_run

    saved = saved_folder(executed)
    assert_shown_tables_were_saved(saved, "flat", base)
    assert_batch_gives_the_saved_results(saved, batch_of_settings(base))


def test_the_axes_of_a_stack_are_named_with_planes(without_cells_run):
    executed, _ = without_cells_run

    assert printed(executed, "channel").startswith("Channel 2 read: (11, 384, 384) (planes, y, x), uint16\n")
    assert printed(executed, "filter") == "Spot radius in pixels (planes, y, x): (1.12, 0.99, 0.99)\n"


def test_step_12_shows_the_last_line_of_the_run_once(without_cells_run):
    executed, _ = without_cells_run

    assert printed(executed, "save").count("The run finished: 1 image processed.") == 1


# ---------------------------------------------------------------------------
# OMERO, with a stand-in for the server
# ---------------------------------------------------------------------------


def run_omero(committed, tmp_path_factory, name, threshold_values, save):
    pytest.importorskip("Ice")
    pytest.importorskip("omero.gateway")
    base = tmp_path_factory.mktemp(name)
    (base / "omero_stand_in.py").write_text(OMERO_STAND_IN.format(
        tests=str(Path(__file__).resolve().parent), crop=str(TEST_DATA / f"{CROP_NAME}.tif"),
        image_id=OMERO_IMAGE_ID, image_name=OMERO_IMAGE_NAME,
    ), encoding="utf-8")
    notebook = copy.deepcopy(committed)
    set_values(
        notebook, "source", image_source="omero", omero_username="someone", omero_image_id=OMERO_IMAGE_ID,
        cell_results=False,
    )
    set_values(notebook, "threshold", **threshold_values)
    if save:
        set_values(notebook, "save", save_results=True, output_folder=str(base / "saved"))
    set_values(notebook, "batch", batch_dataset_id=77, batch_output_folder=str(base / "batch"))
    insert_before(notebook, "source-open", "import omero_stand_in\nomero_stand_in.install()")
    work = base / "work"
    work.mkdir()
    shutil.copy(base / "omero_stand_in.py", work)
    executed = run_notebook(notebook, work, base / "out")
    return executed, base, work


@pytest.fixture(scope="module")
def omero_run(committed, tmp_path_factory):
    return run_omero(committed, tmp_path_factory, "omero", {}, save=True)


@pytest.fixture(scope="module")
def omero_calibrated_run(committed, tmp_path_factory):
    return run_omero(committed, tmp_path_factory, "omero_calibrated", {"threshold_mode": "calibrated"}, save=False)


def test_an_omero_image_runs_through_the_notebook(omero_run):
    executed, base, _ = omero_run

    name = io.omero_output_name(OMERO_IMAGE_ID, OMERO_IMAGE_NAME)
    assert_everything_ran(executed)
    assert "Image: sypN_DAPI_Phal_jim-exon_crop.tif (image ID 1234)" in printed(executed, "image-info")
    assert "Channels: 0 ch0, 1 ch1, 2 ch2" in printed(executed, "image-info")
    assert groups(load_config(base / "out" / "settings.yaml")) == groups(default_config())
    assert_tables(base / "out", default_config(), name)
    assert n_pictures(executed, "previews") == 1


def test_the_omero_log_in_asks_for_the_password_and_the_session_is_closed_at_the_end(omero_run):
    _, base, work = omero_run

    login = json.loads((work / "login.json").read_text())
    # no password is passed in, so that the notebook's own password box asks for it
    assert login == {"username": "someone", "host": "10.34.168.89", "port": 4064, "password_given": False}
    assert (work / "closed.txt").read_text() == "closed"
    for name in ("settings.yaml", "batch-settings.yaml"):
        text = (base / "out" / name).read_text()
        assert "username: someone" in text and "password" not in text


def test_an_omero_image_is_saved_through_the_session_of_the_notebook(omero_run):
    executed, base, _ = omero_run

    folder = saved_folder(executed)
    name = io.omero_output_name(OMERO_IMAGE_ID, OMERO_IMAGE_NAME)
    table = pd.read_csv(folder / "images.csv")
    assert list(table["image"]) == [name] and list(table["status"]) == ["done"]
    saved = load_config(folder / "run_config.yaml")
    assert saved.run.input.omero.image_ids == [OMERO_IMAGE_ID] and saved.run.input.omero.username == "someone"
    assert_shown_tables_were_saved(folder, name, base)


def test_the_omero_server_port_and_user_are_in_the_settings_and_the_batch_takes_a_dataset(omero_run):
    _, base, _ = omero_run

    settings = load_config(base / "out" / "batch-settings.yaml")

    assert settings.run.input.source == "omero"
    omero = settings.run.input.omero
    assert (omero.host, omero.port, omero.username, omero.dataset_id, omero.image_ids) == (
        "10.34.168.89", 4064, "someone", 77, [],
    )
    assert settings.resolved is None


def test_calibration_of_an_omero_image_uses_the_open_image_alone(omero_calibrated_run):
    executed, base, _ = omero_calibrated_run

    text = printed(executed, "threshold")
    assert "OMERO image: calibrating on the open image alone; the batch calibrates over its dataset." in text
    assert "Threshold used: 12.0 (calibrated)." in text
    assert n_pictures(executed, "threshold") == 4
    assert load_config(base / "out" / "settings.yaml").resolved.thresholds == {FISH_CHANNEL: pytest.approx(12.0)}
