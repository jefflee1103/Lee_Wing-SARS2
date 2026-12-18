"""Optimise page: tune spot detection, clustering and segmentation on one image before Batch.

The page has five steps (`opt_tab`) that can be opened in any order; the sidebar shows the
settings of the step shown. Step results are kept in `app_tools.StepResults` and reused
whenever earlier settings have not changed. The validated config lives in
`st.session_state["opt_config"]` (None while invalid, with the plain problem in
`st.session_state["opt_config_problem"]`). "Send to Batch" leaves the handover dictionary under
`app_tools.SEND_TO_BATCH_KEY`.
"""

import math
import os
import sys
from functools import partial
from pathlib import Path

import streamlit as st

APP_FOLDER = str(Path(__file__).resolve().parents[1])
if APP_FOLDER not in sys.path:
    sys.path.insert(0, APP_FOLDER)

import page_parts  # noqa: E402

from bigfish_pypeline import app_tools, batch, io, notebook, omero_session, outputs, qc, steps  # noqa: E402
from bigfish_pypeline.config import (  # noqa: E402
    ASSAY_AMPLIFIED, ASSAY_SMFISH, BackgroundSettings, BailoutSettings, ChannelSettings, ClusterSettings,
    DecompositionSettings, MeasurementSettings, MicroscopeSettings, OmeroSettings, OutputSettings,
    SegmentationSettings, SubpixelSettings, ThresholdSettings, assay_switches, batch_settings, remove_channel,
    save_config,
)

PROBLEMS = notebook.PLAIN_PROBLEMS + (app_tools.EarlierStepNeeded,)
batch.hide_mean_intensity_warning()  # a notice from scikit-image that needs no action
KEEP = "session"
SAVED_FROM = "bigfish-pypeline app (Optimise page)"

_channel = ChannelSettings.model_fields
_segmentation = SegmentationSettings()
_cellpose = _segmentation.cellpose
_outputs = OutputSettings()
_smfish = assay_switches(ASSAY_SMFISH)
_omero = OmeroSettings()
LOCAL_INPUT = {
    "source": app_tools.LOCAL_SOURCE,
    "omero": {"host": _omero.host, "port": _omero.port, "username": _omero.username},
}
OMERO_CALIBRATION_NOTE = (
    "OMERO image: the threshold is calibrated on the open image alone; the batch calibrates over its own images."
)

DEFAULTS = {
    "opt_tab": "image",
    "opt_source_kind": app_tools.LOCAL_SOURCE,
    "opt_omero_image_id": None,
    "opt_folder": "",
    "opt_filter": "",
    "opt_extension": ".tif",
    "opt_cell_results": _segmentation.enabled,
    "opt_assay_type": ASSAY_SMFISH,
    "opt_assay_types": {},
    "opt_channel_name": _channel["name"].default,
    "opt_ex": _channel["ex"].default,
    "opt_em": _channel["em"].default,
    "opt_microscope_type": MicroscopeSettings().type,
    "opt_na": MicroscopeSettings().NA,
    "opt_ri": MicroscopeSettings().RI,
    "opt_background_method": BackgroundSettings().method,
    "opt_background_radius": BackgroundSettings().radius_px,
    "opt_threshold_mode": ThresholdSettings().mode,
    "opt_lower_limit": ThresholdSettings().lower_limit,
    "opt_calibration_filter": ThresholdSettings().calibration_filter,
    "opt_manual_value": ThresholdSettings().value,
    "opt_bailout_max": BailoutSettings().max_spots,
    "opt_channel": None,
    "opt_decomposition_on": _smfish["decomposition"],
    "opt_alpha": DecompositionSettings().alpha,
    "opt_beta": float(DecompositionSettings().beta),
    "opt_subpixel_on": SubpixelSettings().enabled,
    "opt_clusters_on": _smfish["clusters"],
    "opt_cluster_radius": ClusterSettings().radius_nm,
    "opt_cluster_min": ClusterSettings().min_spots,
    "opt_snr": MeasurementSettings().snr,
    "opt_intensity": MeasurementSettings().intensity,
    "opt_seg_source": _segmentation.source,
    "opt_label_folder": _segmentation.label_folder,
    "opt_seg_channel": _segmentation.channel,
    "opt_projection": _segmentation.projection,
    "opt_z_first": _segmentation.z_planes.first,
    "opt_z_last": _segmentation.z_planes.last,
    "opt_clip_on": _segmentation.clip.enabled,
    "opt_clip_value": float(_segmentation.clip.value),
    "opt_seg_background_on": _segmentation.background.enabled,
    "opt_seg_background_method": _segmentation.background.method,
    "opt_seg_background_radius": _segmentation.background.radius_px,
    "opt_median": _segmentation.median_px,
    "opt_gaussian": _segmentation.gaussian_sigma_px,
    "opt_cp_model": _cellpose.model,
    "opt_cp_diameter": _cellpose.diameter,
    "opt_cp_flow": float(_cellpose.flow_threshold),
    "opt_cp_cellprob": float(_cellpose.cellprob_threshold),
    "opt_cp_min_size": _cellpose.min_size,
    "opt_cp_max_fraction": float(_cellpose.max_size_fraction),
    "opt_cp_normalize": _cellpose.normalize,
    "opt_cp_batch_size": _cellpose.batch_size,
    "opt_cp_niter": _cellpose.niter,
    "opt_device": _segmentation.device,
    "opt_drop_border": _segmentation.drop_border_cells,
    "opt_out_labels": _outputs.label_images,
    "opt_out_npz": _outputs.npz,
    "opt_qc_elbow": _outputs.qc.elbow_plot,
    "opt_qc_detection": _outputs.qc.detection,
    "opt_qc_reference": _outputs.qc.reference_spot,
    "opt_qc_cellpose": _outputs.qc.cellpose,
    "opt_qc_final": _outputs.qc.final,
    "opt_output_folder": "",
    "opt_settings_folder": "",
    "opt_settings_name": "batch-settings.yaml",
    "opt_interactive": False,
}
for _key, _value in DEFAULTS.items():
    st.session_state.setdefault(_key, _value)

OPT_TABS = {
    "image": "1. Image & channel",
    "spots": "2. Spots & threshold",
    "clusters": "3. Dense & clusters",
    "cells": "4. Cell segmentation",
    "save": "5. Save & batch",
}

# The workflow tabs are the main navigation of the page: taller and bolder than the other controls,
# with the active tab filled. The fill takes the button's own text colour, which is the accent
# colour of the theme in use, so it follows the light and the dark theme; it is darkened a little
# so that the white label has a contrast of at least 4.5:1 in both. A step whose results match the
# settings shown gets a tick after its name (`page_parts.done_marks` says which); the tick fades
# in when the step finishes and goes when a setting it depends on is changed. The same state is
# given in words by the badge beside the heading of each step.
# The ticks need room: the side padding is small and the labels are smaller in a narrow window, so
# that the five steps stay on one line on a laptop screen with the sidebar open.
_TICK = (
    "url(\"data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 24 24' fill='none' "
    "stroke='black' stroke-width='3' stroke-linecap='round' stroke-linejoin='round'%3E"
    "%3Cpath d='M5 12.5l4.5 4.5L19 7.5'/%3E%3C/svg%3E\")"
)
_STEP = '.st-key-opt_tab [role="radiogroup"] button[role="radio"]'
_DONE = ",\n".join(
    f".stApp:has(.bf-done-{position}) {_STEP}:nth-of-type({position}) p::after" for position in range(1, 6)
)
OPT_TAB_STYLE = f"""
<style>
{_STEP} {{
    height: 2.75rem;
    min-height: 2.75rem;
    padding-inline: 0.75rem;
}}
{_STEP} p {{
    font-size: 1.1rem;
    font-weight: 600;
}}
{_STEP}[aria-checked="true"] {{
    background-color: color-mix(in srgb, currentColor 85%, black);
}}
{_STEP}[aria-checked="true"] p {{
    color: #ffffff;
}}
{_STEP} p::after {{
    content: "";
    display: inline-block;
    width: 0.8em;
    height: 0.8em;
    margin-left: 0.35em;
    vertical-align: -0.05em;
    background-color: currentColor;
    -webkit-mask: {_TICK} center / contain no-repeat;
    mask: {_TICK} center / contain no-repeat;
    opacity: 0;
    transition: opacity 120ms linear;
}}
{_DONE} {{
    opacity: 1;
    transition: opacity 200ms linear 150ms;
}}
@media (max-width: 1400px) {{
    {_STEP} p {{ font-size: 1rem; }}
}}
</style>
"""

MICROSCOPE_WORDS = {"confocal": "Confocal", "widefield": "Widefield", "nipkow": "Spinning disk (Nipkow)"}
METHOD_WORDS = {"rolling_ball": "Rolling ball", "tophat": "Top-hat"}
MODE_WORDS = {"auto": "Automatic", "manual": "Manual", "calibrated": "Calibrated"}
ASSAY_WORDS = {ASSAY_SMFISH: "smFISH", ASSAY_AMPLIFIED: "Amplified FISH"}
SOURCE_WORDS = {"cellpose": "Cellpose", "label_files": "Label files"}
PROJECTION_WORDS = {"max": "Maximum", "mean": "Mean"}
DEVICE_WORDS = {
    "auto": "Automatic",
    "cuda": "NVIDIA graphics card (cuda)",
    "mps": "Apple graphics (mps)",
    "cpu": "Processor only (cpu)",
}
FINAL_WORDS = {"png": "Picture (PNG)", "html": "Interactive page (HTML)", "none": "None"}
PREVIEW_PANEL_SHARE = 3 / 16
FIRST_ROWS = 200
TABLE_HEIGHT = 300
RAN_KEY = "opt_ran_steps"

results = app_tools.StepResults(st.session_state, name="opt_step_results")


# ---------------------------------------------------------------------------
# Where the image comes from
# ---------------------------------------------------------------------------


class LocalImage:
    """An image file in a local folder: what the page reads from it."""

    def __init__(self, path, folder, extension):
        self.path = Path(path)
        self.folder = folder
        self.extension = extension
        self.name = io.output_name(self.path)
        self.label = self.path.name
        self.identity = app_tools.file_identity(self.path)

    def info(self):
        with app_tools.image_read_lock:
            return io.get_image_info(self.path)

    def check(self, layout):
        with app_tools.image_read_lock:
            io.check_image(self.path, layout)

    def read_channel(self, layout, index):
        with app_tools.image_read_lock:
            return io.read_channel(self.path, layout, index)

    def calibration_images(self, filter_text):
        return io.list_images(self.folder, filter_text, self.extension)

    def saved_as(self):
        """What `batch.save_image_results` is given for this image."""
        return self.path

    def omero_conn(self):
        return None

    def batch_input(self, filter_text):
        """The images of a batch tuned on this image, as `config.batch_settings` takes them."""
        return {"input_folder": self.folder, "filter": filter_text, "extension": self.extension}

    def input_settings(self):
        """`run.input` of the settings for this image, apart from the folder the batch is given."""
        return LOCAL_INPUT


def resolve_local_source():
    """Resolve the currently configured local folder, matching filenames, and selected image."""
    raw_folder = st.session_state.get("opt_folder") or ""
    if not raw_folder.strip():
        return None, [], None, "info", "Choose or type the folder that holds your images."
    folder = app_tools.check_folder(raw_folder)
    if not folder.ok:
        return folder, [], None, "error", folder.problem
    filter_text = st.session_state.get("opt_filter") or ""
    extension = st.session_state.get("opt_extension") or ".tif"
    images = io.list_images(folder.path, filter_text, extension)
    if not images:
        message = "No image in this folder has a name that matches."
        hint = io.no_images_hint(folder.path, filter_text, extension)
        return folder, [], None, "warning", f"{message} {hint}" if hint else message
    names = [path.name for path in images]
    if st.session_state.get("opt_image") not in names:
        st.session_state["opt_image"] = names[0]
    picked = st.session_state["opt_image"]
    return folder, names, LocalImage(folder.path / picked, folder.path, st.session_state["opt_extension"]), None, None


def forget_omero_image():
    """Let go of the results of an OMERO image once the app is logged out of OMERO, so that none
    is shown, or held in memory, without the log-in."""
    held = st.session_state.get("opt_info")
    if held is None or not app_tools.is_omero_identity(held["identity"]):
        return
    results.drop_all()
    for key in ("opt_info", "opt_omero_info", "opt_log_view", "opt_final_view", "opt_tables", "opt_saved", RAN_KEY):
        st.session_state.pop(key, None)


def resolve_omero_source():
    """The OMERO image of the image ID typed, read through the app's log-in, or None."""
    login = omero_session.current_login()
    if login is None:
        return None, [], None, None, None
    image_id = st.session_state.get("opt_omero_image_id")
    if image_id is None:
        return None, [], None, "info", "Type the ID of the image, as shown in OMERO."
    identity = app_tools.omero_identity(login.host, login.port, image_id)
    held = st.session_state.get("opt_omero_info")
    info = held[1] if held is not None and held[0] == identity else None
    return None, [], app_tools.OmeroImage(login, image_id, info=info), None, None


def resolve_source():
    """`(folder_info, names, source, msg_kind, msg_text)` for the choice of local folder or OMERO."""
    if omero_session.current_login() is None:
        forget_omero_image()
    if st.session_state.get("opt_source_kind") == app_tools.OMERO_SOURCE:
        return resolve_omero_source()
    return resolve_local_source()


# ---------------------------------------------------------------------------
# The image information
# ---------------------------------------------------------------------------


def read_information(source):
    """The header of the image and what it suggests, kept until another file is picked."""
    held = st.session_state.get("opt_info")
    if held is None or held["identity"] != source.identity:
        try:
            info = source.info()
            suggestion = io.suggest_image_settings(info)
            problem = None
        except io.OmeroSessionEnded:
            page_parts.omero_ended()
        except PROBLEMS as error:
            suggestion, problem = None, notebook.problem_text(error)
        else:
            if app_tools.is_omero_identity(source.identity):
                st.session_state["opt_omero_info"] = (source.identity, info)
        held = {"identity": source.identity, "suggestion": suggestion, "problem": problem}
        st.session_state["opt_info"] = held
        if suggestion is not None:
            st.session_state["opt_layout"] = suggestion.layout
            st.session_state["opt_voxel_yx"] = suggestion.voxel_size_nm["yx"]
            st.session_state["opt_voxel_z"] = suggestion.voxel_size_nm["z"]
    return held


def resolve_info(source):
    """Return `(held_info, suggestion, layout, n_channels)` from session state without drawing."""
    if source is None:
        return None, None, None, 0
    held = read_information(source)
    if held["problem"]:
        return held, None, None, 0
    suggestion = held["suggestion"]
    if suggestion.problems:
        return held, suggestion, None, 0
    layout = st.session_state.get("opt_layout")
    if layout not in suggestion.possible_layouts:
        layout = suggestion.layout if suggestion.layout in suggestion.possible_layouts else None
    n_channels = suggestion.counts_by_layout[layout][1] if layout is not None else 0
    return held, suggestion, layout, n_channels


def resolve_channel(n_channels):
    """Keep `opt_channel` valid for `n_channels` and return the selected index or None."""
    if not n_channels:
        return None
    channel_index = st.session_state.get("opt_channel")
    if channel_index is not None and channel_index >= n_channels:
        st.session_state["opt_channel"] = None
        return None
    return channel_index


def _plural(number, word):
    return f"{number} {word}" if number == 1 else f"{number} {word}s"


def _counts_text(suggestion, layout):
    planes, channels = suggestion.counts_by_layout[layout]
    return f"{_plural(planes, 'plane')}, {_plural(channels, 'channel')}"


def image_information(held, suggestion):
    """The layout and voxel sizes to confirm. Returns `layout`, or None when unusable."""
    if held is None:
        return None
    if held["problem"]:
        st.error(held["problem"])
        return None
    for problem in suggestion.problems:
        st.error(f"This image cannot be used: {problem}")
    if suggestion.problems:
        return None

    st.markdown("**Image metadata**")
    st.caption("Confirm these values against your microscope settings; fill any empty field.")
    layout_column, yx_column, z_column = st.columns(3)
    with layout_column:
        layout = st.selectbox(
            "Layout",
            suggestion.possible_layouts,
            key="opt_layout",
            placeholder="Choose the layout",
            persist_state=KEEP,
            format_func=lambda name: f"{name} ({_counts_text(suggestion, name)})",
            help="Axis order: Z for planes, C for channels, Y and X for the picture.",
        )
    with yx_column:
        st.number_input(
            "Pixel size x/y (nm)",
            min_value=0.0,
            step=1.0,
            format="%g",
            key="opt_voxel_yx",
            persist_state=KEEP,
            placeholder="Not given by file",
        )
    with z_column:
        has_planes = layout is not None and "Z" in layout
        st.number_input(
            "Pixel size z (nm)",
            min_value=0.0,
            step=10.0,
            format="%g",
            key="opt_voxel_z",
            persist_state=KEEP,
            disabled=not has_planes,
            placeholder="Not given by file" if has_planes else "No planes",
            help="Distance between planes." if has_planes else "Flat images have no planes.",
        )
    st.caption(f"{suggestion.size_yx[0]} × {suggestion.size_yx[1]} pixels · {suggestion.pixel_type}")
    for note in suggestion.notes:
        st.info(note)
    if layout is None:
        st.info("Choose the layout to continue.")
    return layout


def open_image(source, layout, n_channels, show=lambda line: None):
    """Check that the image can be read with this layout and project each channel."""
    show("Checking the image")
    source.check(layout)
    projections = []
    for number in range(n_channels):
        show(f"Reading channel {number} of {n_channels} (counted from 0)" if n_channels > 1 else "Reading the image")
        projections.append(qc.project_for_detection(source.read_channel(layout, number)))
    return {"projections": projections}


# ---------------------------------------------------------------------------
# Values on screen, step settings and the config
# ---------------------------------------------------------------------------


def _whole(value):
    return int(value) if isinstance(value, float) and value.is_integer() else value


def assay_type_changed():
    """A chosen assay type sets decomposition and clusters switches; either can change afterwards."""
    switches = assay_switches(st.session_state["opt_assay_type"])
    st.session_state["opt_decomposition_on"] = switches["decomposition"]
    st.session_state["opt_clusters_on"] = switches["clusters"]


def load_channel_settings(channel_names):
    """Load tuned settings when switching channels; untuned channels keep screen values + file name."""
    index = st.session_state.get("opt_channel")
    kept = st.session_state.get("opt_kept_config")
    if index is None:
        return
    if kept is None or index not in [channel.index for channel in kept.channels]:
        st.session_state["opt_channel_name"] = channel_names[index] if index < len(channel_names) else ""
        return
    channel = kept.channel(index)
    st.session_state.update({
        "opt_channel_name": channel.name,
        "opt_ex": _whole(channel.ex),
        "opt_em": _whole(channel.em),
        "opt_assay_type": st.session_state["opt_assay_types"].get(index, st.session_state["opt_assay_type"]),
        "opt_background_method": channel.background.method,
        "opt_background_radius": _whole(channel.background.radius_px),
        "opt_threshold_mode": channel.threshold.mode,
        "opt_lower_limit": channel.threshold.lower_limit,
        "opt_calibration_filter": channel.threshold.calibration_filter,
        "opt_manual_value": channel.threshold.value,
        "opt_bailout_max": channel.bailout.max_spots if channel.bailout.enabled else None,
        "opt_decomposition_on": channel.decomposition.enabled,
        "opt_alpha": float(channel.decomposition.alpha),
        "opt_beta": float(channel.decomposition.beta),
        "opt_subpixel_on": channel.subpixel.enabled,
        "opt_clusters_on": channel.clusters.enabled,
        "opt_cluster_radius": channel.clusters.radius_nm,
        "opt_cluster_min": channel.clusters.min_spots,
        "opt_snr": channel.measurements.snr,
        "opt_intensity": channel.measurements.intensity,
    })


def segmentation_values():
    """The segmentation settings on screen, written as in the settings file."""
    state = st.session_state
    return {
        "source": state["opt_seg_source"],
        "label_folder": str(app_tools.typed_path(state["opt_label_folder"]) or ""),
        "channel": state["opt_seg_channel"],
        "projection": state["opt_projection"],
        "z_planes": {"first": state["opt_z_first"], "last": state["opt_z_last"]},
        "clip": {"enabled": state["opt_clip_on"], "value": state["opt_clip_value"]},
        "background": {
            "enabled": state["opt_seg_background_on"],
            "method": state["opt_seg_background_method"],
            "radius_px": state["opt_seg_background_radius"],
        },
        "median_px": state["opt_median"],
        "gaussian_sigma_px": state["opt_gaussian"],
        "cellpose": {
            "model": state["opt_cp_model"],
            "diameter": state["opt_cp_diameter"],
            "flow_threshold": state["opt_cp_flow"],
            "cellprob_threshold": state["opt_cp_cellprob"],
            "min_size": state["opt_cp_min_size"],
            "max_size_fraction": state["opt_cp_max_fraction"],
            "normalize": state["opt_cp_normalize"],
            "batch_size": state["opt_cp_batch_size"],
            "niter": state["opt_cp_niter"],
        },
        "device": state["opt_device"],
        "drop_border_cells": state["opt_drop_border"],
    }


def screen_values(layout, channel_index, source=None):
    """The values on screen, written as `app_tools.optimise_config` takes them."""
    state = st.session_state
    mode = state["opt_threshold_mode"]
    output_folder = app_tools.typed_path(state["opt_output_folder"])
    return {
        "input": LOCAL_INPUT if source is None else source.input_settings(),
        "layout": layout,
        "voxel_size_nm": {"yx": state.get("opt_voxel_yx"), "z": state.get("opt_voxel_z")},
        "microscope": {"type": state["opt_microscope_type"], "NA": state["opt_na"], "RI": state["opt_ri"]},
        "cell_results": state["opt_cell_results"],
        "channel": {
            "index": channel_index,
            "name": state["opt_channel_name"],
            "ex": state["opt_ex"],
            "em": state["opt_em"],
            "assay_type": state["opt_assay_type"],
            "background": {"method": state["opt_background_method"], "radius_px": state["opt_background_radius"]},
            "threshold": {
                "mode": mode,
                "value": state["opt_manual_value"] if mode == "manual" else None,
                "lower_limit": state["opt_lower_limit"],
                "calibration_filter": state["opt_calibration_filter"],
            },
            "bailout": {"enabled": state["opt_bailout_max"] is not None, "max_spots": state["opt_bailout_max"]},
            "decomposition": {
                "enabled": state["opt_decomposition_on"],
                "alpha": state["opt_alpha"],
                "beta": state["opt_beta"],
            },
            "subpixel": {"enabled": state["opt_subpixel_on"]},
            "clusters": {
                "enabled": state["opt_clusters_on"],
                "radius_nm": state["opt_cluster_radius"],
                "min_spots": state["opt_cluster_min"],
            },
            "measurements": {"snr": state["opt_snr"], "intensity": state["opt_intensity"]},
        },
        "segmentation": segmentation_values(),
        "outputs": {
            "label_images": state["opt_out_labels"],
            "npz": state["opt_out_npz"],
            "qc": {
                "elbow_plot": state["opt_qc_elbow"],
                "detection": state["opt_qc_detection"],
                "reference_spot": state["opt_qc_reference"],
                "cellpose": state["opt_qc_cellpose"],
                "final": state["opt_qc_final"],
            },
        },
        "output_folder": "" if output_folder is None else str(output_folder),
    }


def step_settings(source, values, calibration_images):
    """The settings of each step, for `StepResults`."""
    settings = {}
    if source is None or values["layout"] is None:
        return settings
    settings["image"] = {"file": source.identity, "layout": values["layout"]}
    segmentation = dict(values["segmentation"])
    segmentation.pop("drop_border_cells")
    if segmentation["source"] == "label_files":
        folder = app_tools.typed_path(segmentation["label_folder"])
        label_file = None if folder is None else folder / f"{source.name}{io.LABEL_SUFFIX}.tif"
        settings["segmentation"] = {
            "source": "label_files",
            "label_file": None if label_file is None else app_tools.file_identity(label_file),
        }
    else:
        settings["segmentation"] = segmentation
    channel = values["channel"]
    if channel["index"] is None:
        return settings
    settings["channel"] = {"index": channel["index"]}
    voxel_size = dict(values["voxel_size_nm"])
    if "Z" not in values["layout"]:
        voxel_size["z"] = None
    settings["background"] = {
        "voxel_size_nm": voxel_size,
        "microscope": values["microscope"],
        "wavelengths": [channel["ex"], channel["em"]],
        "background": channel["background"],
    }
    threshold = channel["threshold"]
    mode = threshold["mode"]
    chosen = {"mode": mode}
    if mode == "manual":
        chosen["value"] = threshold["value"]
    else:
        chosen["lower_limit"] = threshold["lower_limit"]
    if mode == "calibrated":
        chosen["calibration_filter"] = threshold["calibration_filter"]
        chosen["calibration_images"] = [
            app_tools.file_identity(image) if isinstance(image, (str, os.PathLike)) else image
            for image in calibration_images
        ]
    settings["threshold"] = chosen
    settings["dense"] = {
        "assay_type": channel["assay_type"],
        "decomposition": channel["decomposition"],
        "subpixel": channel["subpixel"],
    }
    settings["assign"] = {"drop_border_cells": values["segmentation"]["drop_border_cells"]}
    return settings


def add_cluster_settings(settings, values, config):
    if "dense" in settings and config is not None:
        settings["clusters"] = {
            "clusters": values["channel"]["clusters"],
            "measurements": values["channel"]["measurements"],
            "columns": list(steps.run_spot_columns(config)),
        }


def current(step, settings):
    """The result of a step for the values on screen, or None."""
    try:
        return results.get(step, settings)
    except ValueError:
        return None


def figure_key(step, settings, *extra):
    return app_tools.hash_settings([results.key(step, settings), *extra])


def compute_state(source, layout, channel_index):
    """Resolve `values`, `settings`, `background`, `config`, `config_problem` and `config_note`."""
    if channel_index is not None:
        st.session_state["opt_assay_types"][channel_index] = st.session_state["opt_assay_type"]
    values = screen_values(layout, channel_index, source)
    calibration_images = []
    if source is not None and st.session_state["opt_threshold_mode"] == "calibrated":
        try:
            calibration_images = source.calibration_images(st.session_state["opt_calibration_filter"])
        except PROBLEMS:
            calibration_images = []
    settings = step_settings(source, values, calibration_images)
    background = current("background", settings)
    if st.session_state["opt_threshold_mode"] == "manual" and background is not None:
        value = slider_value(st.session_state["opt_manual_value"], background)
        if value != st.session_state["opt_manual_value"]:
            st.session_state["opt_manual_value"] = value
            values = screen_values(layout, channel_index, source)
            settings = step_settings(source, values, calibration_images)

    config = None
    config_problem = None
    config_note = "Choose an image, its layout and a FISH channel to see the settings."
    if "channel" in settings:
        if st.session_state["opt_threshold_mode"] == "manual" and st.session_state["opt_manual_value"] is None:
            config_note = (
                "The manual threshold is set with the slider once spots & threshold has run."
            )
        else:
            try:
                config = app_tools.optimise_config(
                    values, st.session_state.get("opt_kept_config"), st.session_state.get("opt_tuned", set())
                )
            except PROBLEMS as error:
                config_problem = notebook.problem_text(error)
    if config is not None:
        st.session_state["opt_kept_config"] = config
        found = current("threshold", settings)
        if found is not None and found["calibration"] is not None and found["calibration"].threshold is not None:
            config = found["calibration"].with_threshold(config)
            st.session_state["opt_kept_config"] = config
    add_cluster_settings(settings, values, config)
    st.session_state["opt_config"] = config
    st.session_state["opt_config_problem"] = config_problem
    return values, settings, background, config, config_problem, config_note


# ---------------------------------------------------------------------------
# Step runners
# ---------------------------------------------------------------------------


def run_background(source, config, values, settings, show=lambda line: None):
    index = values["channel"]["index"]
    channel = config.channel(index)
    if not results.has("channel", settings):
        show(f"Reading channel {index}")
    image = results.run("channel", settings, lambda: source.read_channel(values["layout"], index))
    radius = steps.spot_radius(config, channel)
    show("Subtracting background and applying LoG filter")
    filtered = steps.filter_image(config, channel, image, radius["spot_radius_px"])
    log_mip = qc.project_for_detection(filtered["rna_log"])
    show("Finding candidate spots")
    candidates = steps.find_candidates(config, channel, filtered["rna_log"], radius["spot_radius_px"])
    results.put("background", settings, {
        "radius": radius,
        "filtered": filtered,
        "log_mip": log_mip,
        "candidates": candidates,
    })
    st.session_state["opt_tuned"] = st.session_state.get("opt_tuned", set()) | {index}


def automatic_value(background):
    elbow_values = background["candidates"]["elbow_values"]
    return None if elbow_values is None or elbow_values[2] is None else float(elbow_values[2])


def slider_value(value, background):
    low, high, step = app_tools.threshold_range(background["log_mip"])
    if value is None:
        value = automatic_value(background)
    if value is None:
        value = low
    value = min(max(value, low), high)
    return int(math.floor(value)) if isinstance(step, int) else float(value)


def run_threshold(source, config, values, settings, background, show=None):
    index = values["channel"]["index"]
    calibration = None
    lines = []
    if config.channel(index).threshold.mode == "calibrated":
        images = source.calibration_images(config.channel(index).threshold.calibration_filter)

        def note(line):
            lines.append(line)
            if show is not None:
                show(line)

        if source.omero_conn() is not None:
            note(OMERO_CALIBRATION_NOTE)
        if show is not None:
            show(f"Finding the automatic threshold of {_plural(len(images), 'image')}, one at a time")
        with app_tools.image_read_lock:
            calibration = batch.calibrate_images(config, index, images, omero_conn=source.omero_conn(), show=note)
        config = calibration.with_threshold(config)
    channel = config.channel(index)
    if show is not None:
        show("Finding spots")
    detected = steps.detect(
        config,
        channel,
        background["filtered"]["rna_log"],
        background["radius"]["spot_radius_px"],
        elbow=True,
        candidates=background["candidates"],
    )
    results.put("threshold", settings, {"detected": detected, "calibration": calibration, "lines": lines})


def run_dense(source, config, values, settings, show):
    inputs = results.inputs("dense", settings)
    background = results.get("background", settings)
    detected = inputs["threshold"]["detected"]
    index = values["channel"]["index"]
    channel = config.channel(index)
    filtered, radius = background["filtered"], background["radius"]
    show("Splitting dense regions" if channel.decomposition.enabled else "Decomposition is off")
    decomposed = steps.decompose(config, channel, source.name, filtered["rna"], detected["spots"], radius["spot_radius_nm"])
    spots = decomposed["spots_post_decomposition"]
    if channel.subpixel.enabled:
        show("Fitting subpixel positions")
    fitted = steps.fit_subpixel(config, channel, filtered["rna"], spots, radius["spot_radius_nm"])
    results.put("dense", settings, {
        "decomposed": decomposed,
        "spots": spots,
        "fitted": fitted,
        "n_detected": len(detected["spots"]),
    })


def run_clusters(source, config, values, settings, show):
    inputs = results.inputs("clusters", settings)
    dense = inputs["dense"]
    background = results.get("background", settings)
    channel = config.channel(values["channel"]["index"])
    filtered, radius = background["filtered"], background["radius"]
    spots, fitted = dense["spots"], dense["fitted"]
    show("Finding clusters" if channel.clusters.enabled else "Clusters are off")
    clustered = steps.find_clusters(config, channel, spots, fitted["spots_subpixel"])
    if channel.measurements.snr or channel.measurements.intensity:
        show("Measuring each spot")
    measured = steps.measure(config, channel, filtered["rna"], filtered["rna_log"], spots, radius["spot_radius_px"])
    assigned = steps.assign_to_cells(config, channel, None, spots, clustered)
    tables = steps.make_tables(config, channel, source.name, spots, fitted, clustered, measured, assigned)
    results.put("clusters", settings, {"clustered": clustered, "measured": measured, "tables": tables})
    keep_tables(source, config, channel.index, tables, with_cells=False)


def run_segmentation(source, config, values, suggestion, show):
    settings_ = config.segmentation
    if settings_.source == "label_files":
        show("Reading label file")
        masks = steps.read_labels(config, source.name, tuple(suggestion.size_yx))
        return {
            "masks": masks,
            "cells": None,
            "n_cells": int(len(set(masks[masks > 0].ravel().tolist()))),
            "report": None,
            "warnings": [],
        }
    held = st.session_state.get("opt_cellpose")
    if (
        held is None
        or held.model is None
        or held.model_name != settings_.cellpose.model
        or held.device_setting != settings_.device
    ):
        show("Loading Cellpose model")
    setup = batch.cellpose_for(config, held)
    st.session_state["opt_cellpose"] = setup
    show(f"Reading channel {settings_.channel}")
    image = source.read_channel(values["layout"], settings_.channel)
    show("Finding cells")
    cells = steps.segment(config, image, setup.model, source.name)
    return {
        "masks": cells["masks"],
        "cells": cells,
        "n_cells": int(cells["n_cells"]),
        "report": setup.report,
        "warnings": list(setup.warnings),
    }


def run_assign(source, config, values, settings, show):
    inputs = results.inputs("assign", settings)
    dense = results.get("dense", settings)
    found = inputs["clusters"]
    masks = inputs["segmentation"]["masks"]
    channel = config.channel(values["channel"]["index"])
    show("Assigning spots and clusters to cells")
    assigned = steps.assign_to_cells(config, channel, masks, dense["spots"], found["clustered"])
    tables = steps.make_tables(
        config, channel, source.name, dense["spots"], dense["fitted"], found["clustered"], found["measured"], assigned
    )
    results.put("assign", settings, {"tables": tables})
    keep_tables(source, config, channel.index, tables, with_cells=True)


def earlier_step(step, settings):
    try:
        results.inputs(step, settings)
    except app_tools.EarlierStepNeeded as error:
        return str(error)
    return None


def _execute_open_image(source, layout, n_channels):
    image_settings = {"image": {"file": source.identity, "layout": layout}}
    try:
        with page_parts.running("Opening the image") as show:
            results.put("image", image_settings, open_image(source, layout, n_channels, show))
    except PROBLEMS as error:
        page_parts.show_problem(error)
        return
    page_parts.arrived("optimise")
    st.rerun()


def stand_in_config(values, config):
    """`config`, or when it is None (a manual threshold without a value yet) the settings with an
    automatic threshold, for the steps that do not use the threshold."""
    if config is not None:
        return config
    auto_values = {**values, "channel": {**values["channel"], "threshold": {"mode": "auto"}}}
    return app_tools.optimise_config(
        auto_values, st.session_state.get("opt_kept_config"), st.session_state.get("opt_tuned", set())
    )


def channel_and_image_problem(settings):
    """The message shown when no FISH channel is chosen or the image is not open, or None."""
    if "channel" not in settings:
        return "Choose the FISH channel first."
    if current("image", settings) is None:
        return "Open the image first (**1. Image & channel**)."
    return None


def spots_and_threshold_steps(source, layout, channel_index, state, show):
    """Run background and threshold where they are not current; in manual mode the threshold
    runs only up to `app_tools.MANUAL_SPOT_LIMIT` candidate spots. `state` is
    `(values, settings, background, config)`. Returns it as it is afterwards, or None after
    showing a problem."""
    values, settings, background, config = state
    if current("background", settings) is None:
        run_background(source, stand_in_config(values, config), values, settings, show)
        values, settings, background, config, problem, _ = compute_state(source, layout, channel_index)
        if problem:
            st.error(problem)
            return None
    if st.session_state["opt_threshold_mode"] == "manual":
        above = steps.count_candidates(background["candidates"], st.session_state["opt_manual_value"])
        if above <= app_tools.MANUAL_SPOT_LIMIT and current("threshold", settings) is None:
            run_threshold(source, config, values, settings, background, show=show)
    elif current("threshold", settings) is None:
        run_threshold(source, config, values, settings, background, show=show)
    return values, settings, background, config


def _execute_spots_and_threshold(source, layout, channel_index):
    values, settings, background, config, problem, _ = compute_state(source, layout, channel_index)
    if problem:
        st.error(problem)
        return
    problem = channel_and_image_problem(settings)
    if problem:
        st.error(problem)
        return
    try:
        with page_parts.running("Spots & threshold") as show:
            state = spots_and_threshold_steps(
                source, layout, channel_index, (values, settings, background, config), show
            )
            if state is None:
                return
    except PROBLEMS as error:
        page_parts.show_problem(error)
        return
    page_parts.arrived("optimise")
    st.rerun()


def _execute_dense_and_clusters(source, layout, channel_index):
    values, settings, _, config, problem, _ = compute_state(source, layout, channel_index)
    if problem:
        st.error(problem)
        return
    problem = channel_and_image_problem(settings)
    if problem:
        st.error(problem)
        return
    waiting = earlier_step("dense", settings)
    if waiting:
        st.error(waiting)
        return
    try:
        with page_parts.running("Dense & clusters") as show:
            if current("dense", settings) is None:
                run_dense(source, config, values, settings, show)
            if current("clusters", settings) is None:
                run_clusters(source, config, values, settings, show)
    except PROBLEMS as error:
        page_parts.show_problem(error)
        return
    page_parts.arrived("optimise")
    st.rerun()


def _execute_segmentation_and_assign(source, layout, channel_index, suggestion):
    values, settings, _, config, problem, _ = compute_state(source, layout, channel_index)
    if problem:
        st.error(problem)
        return
    problem = channel_and_image_problem(settings)
    if problem:
        st.error(problem)
        return
    try:
        with page_parts.running("Cell segmentation & assignment") as show:
            if current("segmentation", settings) is None:
                found = run_segmentation(source, stand_in_config(values, config), values, suggestion, show)
                results.put("segmentation", settings, found)
            if current("clusters", settings) is not None and current("assign", settings) is None:
                run_assign(source, config, values, settings, show)
    except PROBLEMS as error:
        page_parts.show_problem(error)
        return
    page_parts.arrived("optimise")
    st.rerun()


def _execute_quick_run(source, layout, channel_index):
    values, settings, background, config, problem, _ = compute_state(source, layout, channel_index)
    if problem:
        st.error(problem)
        return
    problem = channel_and_image_problem(settings)
    if problem:
        st.error(problem)
        return
    try:
        with page_parts.running("Quick run with defaults") as show:
            state = spots_and_threshold_steps(
                source, layout, channel_index, (values, settings, background, config), show
            )
            if state is None:
                return
            values, settings, background, config = state
            if current("threshold", settings) is not None:
                if current("dense", settings) is None:
                    run_dense(source, config, values, settings, show)
                if current("clusters", settings) is None:
                    run_clusters(source, config, values, settings, show)
    except PROBLEMS as error:
        page_parts.show_problem(error)
        return
    st.session_state["_opt_pending_tab"] = "spots"
    page_parts.arrived("optimise")
    st.rerun()


# ---------------------------------------------------------------------------
# Tab helpers and badges
# ---------------------------------------------------------------------------


def go_to_tab(tab_name: str):
    st.session_state["opt_tab"] = tab_name


def steps_done(settings, cell_results):
    """The positions, from 1, of the workflow steps whose results match the settings shown."""
    groups = (("image",), ("background", "threshold"), ("dense", "clusters"), ("segmentation", "assign"))
    done = []
    for position, names in enumerate(groups, start=1):
        if position == 4 and not cell_results:
            continue
        if all(name in settings and current(name, settings) is not None for name in names):
            done.append(position)
    return done


def _ran_key(settings):
    """The image file and FISH channel shown, or None while either is missing."""
    if "image" not in settings or "channel" not in settings:
        return None
    return app_tools.hash_settings([settings["image"]["file"], settings["channel"]["index"]])


def note_results(settings):
    """Remember the steps that have held a result for the image and FISH channel shown. A result
    is let go as soon as a setting it was made with changes, so this record is what tells a step
    that needs running again from one that has never run."""
    key = _ran_key(settings)
    if key is None:
        return
    record = st.session_state.setdefault(RAN_KEY, {})
    record[key] = record.get(key, set()) | set(st.session_state.get("opt_step_results") or {})


def step_status_badge(step_names: tuple[str, ...], settings: dict):
    """ "Up to date" when every step has a result for the settings shown, "Needs re-run" when a
    step has had a result made with other settings, otherwise "Not run"."""
    is_current = {step: step in settings and current(step, settings) is not None for step in step_names}
    if step_names and all(is_current.values()):
        st.badge("Up to date", icon=":material/check_circle:", color="green")
        return
    ran = st.session_state.get(RAN_KEY, {}).get(_ran_key(settings), set())
    if any(step in ran and not is_current[step] for step in step_names):
        st.badge("Needs re-run", icon=":material/pending:", color="orange")
    else:
        st.badge("Not run", icon=":material/schedule:", color="gray")


def _truncate_name(name: str, limit: int = 28) -> str:
    if len(name) <= limit:
        return name
    return name[: limit - 1] + "…"


# ---------------------------------------------------------------------------
# The sidebar: the settings of the step shown
# ---------------------------------------------------------------------------


def _channel_label(num, channel_names):
    return f"{num} ({channel_names[num]})" if num < len(channel_names) else str(num)


def _channel_selector(n_channels, channel_names, label="Channel"):
    if n_channels:
        return st.selectbox(
            label,
            list(range(n_channels)),
            key="opt_channel",
            persist_state=KEEP,
            placeholder="Choose the FISH channel",
            format_func=lambda num: _channel_label(num, channel_names),
            on_change=load_channel_settings,
            args=(channel_names,),
            help="Counted from 0, as in the channel previews.",
        )
    st.selectbox(label, [], placeholder="Choose an image first", disabled=True, key="opt_channel_waiting")
    return None


def _segmentation_controls(n_channels, channel_names):
    source = st.segmented_control(
        "Cells from",
        list(SOURCE_WORDS),
        key="opt_seg_source",
        format_func=SOURCE_WORDS.get,
        required=True,
        persist_state=KEEP,
        width="stretch",
        help="Cellpose finds cells in one channel; label files use `<image name>_seglabels.tif`.",
    )
    if source == "label_files":
        page_parts.folder_chooser(
            "Folder of the label files",
            "opt_label_folder",
            narrow=True,
            extension=".tif",
            kind="labels",
            help="Folder holding `<image name>_seglabels.tif` files.",
        )
    else:
        if n_channels:
            stored = st.session_state.get("opt_seg_channel")
            if not isinstance(stored, int) or not 0 <= stored < n_channels:
                st.session_state["opt_seg_channel"] = 0
            st.selectbox(
                "Channel that shows cells",
                list(range(n_channels)),
                key="opt_seg_channel",
                persist_state=KEEP,
                format_func=lambda num: _channel_label(num, channel_names),
                help="Usually DAPI or Phalloidin. Counted from 0, as in the channel previews.",
            )
        else:
            st.selectbox(
                "Channel that shows cells",
                [],
                placeholder="Choose an image first",
                disabled=True,
                key="opt_seg_channel_waiting",
            )
        first_col, last_col = st.columns(2)
        with first_col:
            st.number_input(
                "First plane",
                min_value=0,
                step=1,
                key="opt_z_first",
                persist_state=KEEP,
                placeholder="First",
                help="First Z plane included (0-based). Empty starts at 0.",
            )
        with last_col:
            st.number_input(
                "Last plane",
                min_value=0,
                step=1,
                key="opt_z_last",
                persist_state=KEEP,
                placeholder="Last",
                help="Last Z plane included (0-based). Empty goes to the last plane.",
            )
        st.number_input(
            "Cell diameter (pixels)",
            min_value=0.0,
            step=5.0,
            format="%g",
            key="opt_cp_diameter",
            persist_state=KEEP,
            placeholder="Automatic",
            help="Typical cell width in pixels; set if cells merge or split.",
        )
        flow_col, prob_col = st.columns(2, vertical_alignment="bottom")
        with flow_col:
            st.number_input(
                "Flow threshold",
                min_value=0.0,
                step=0.1,
                format="%g",
                key="opt_cp_flow",
                persist_state=KEEP,
                help="Higher keeps more cells, including irregular shapes.",
            )
        with prob_col:
            st.number_input(
                "Cell probability",
                step=0.5,
                format="%g",
                key="opt_cp_cellprob",
                persist_state=KEEP,
                help="Usually -6 to 6: lower finds more/larger cells.",
            )

    st.toggle(
        "Drop border cells",
        key="opt_drop_border",
        persist_state=KEEP,
        help="Cells touching the image border are excluded; their spots count as outside every cell.",
    )
    return source


def _segmentation_advanced():
    with st.expander("Advanced", icon=":material/settings:", expanded=False):
        small_col, large_col = st.columns(2, vertical_alignment="bottom")
        with small_col:
            st.number_input(
                "Smallest cell (px)",
                min_value=-1,
                step=5,
                key="opt_cp_min_size",
                persist_state=KEEP,
                help="Cells smaller than this are removed; -1 keeps all.",
            )
        with large_col:
            st.number_input(
                "Largest cell (fraction)",
                min_value=0.0,
                max_value=1.0,
                step=0.05,
                format="%g",
                key="opt_cp_max_fraction",
                persist_state=KEEP,
                help="Cells larger than this image fraction are removed; 1 keeps all.",
            )
        st.selectbox(
            "Planes combined by",
            list(PROJECTION_WORDS),
            key="opt_projection",
            persist_state=KEEP,
            format_func=PROJECTION_WORDS.get,
        )
        st.toggle("Subtract background", key="opt_seg_background_on", persist_state=KEEP)
        method_col, radius_col = st.columns(2, vertical_alignment="bottom")
        with method_col:
            st.selectbox(
                "Method",
                list(METHOD_WORDS),
                key="opt_seg_background_method",
                persist_state=KEEP,
                format_func=METHOD_WORDS.get,
            )
        with radius_col:
            st.number_input(
                "Radius (px)",
                min_value=0,
                step=10,
                key="opt_seg_background_radius",
                persist_state=KEEP,
                help="Larger than the cells.",
            )
        clip_col, value_col = st.columns(2, vertical_alignment="bottom")
        with clip_col:
            st.toggle("Clip bright values", key="opt_clip_on", persist_state=KEEP)
        with value_col:
            st.number_input(
                "Cut-off",
                min_value=0.0,
                step=10.0,
                format="%g",
                key="opt_clip_value",
                persist_state=KEEP,
            )
        med_col, gauss_col = st.columns(2, vertical_alignment="bottom")
        with med_col:
            st.number_input(
                "Median filter (px)",
                min_value=0,
                step=1,
                key="opt_median",
                persist_state=KEEP,
                placeholder="None",
            )
        with gauss_col:
            st.number_input(
                "Gaussian blur (px)",
                min_value=0.0,
                step=0.5,
                format="%g",
                key="opt_gaussian",
                persist_state=KEEP,
                placeholder="None",
            )
        st.text_input("Cellpose model", key="opt_cp_model", persist_state=KEEP)
        st.selectbox(
            "Device",
            list(DEVICE_WORDS),
            key="opt_device",
            persist_state=KEEP,
            format_func=DEVICE_WORDS.get,
        )
        st.toggle("Normalise brightness", key="opt_cp_normalize", persist_state=KEEP)
        batch_col, steps_col = st.columns(2, vertical_alignment="bottom")
        with batch_col:
            st.number_input("Batch size", min_value=0, step=1, key="opt_cp_batch_size", persist_state=KEEP)
        with steps_col:
            st.number_input(
                "Mask steps",
                min_value=0,
                step=50,
                key="opt_cp_niter",
                persist_state=KEEP,
                placeholder="Auto",
            )


def sidebar_image(active_tab, source, suggestion, n_channels, channel_names):
    """The image in use and, on steps 2 to 5, the FISH channel."""
    st.markdown("**Active image**")
    if source is None:
        st.caption("No image selected yet.")
    else:
        st.markdown(f"`{_truncate_name(source.label)}`", help=source.label)
        if suggestion is not None:
            st.caption(f"{suggestion.size_yx[0]} × {suggestion.size_yx[1]} px · {suggestion.pixel_type}")

    if active_tab != "image" and n_channels:
        _channel_selector(n_channels, channel_names, label="FISH channel")


def tuned_channel_badges(channel_index):
    """A badge for each channel in the settings, the channel shown highlighted."""
    kept = st.session_state.get("opt_kept_config")
    if kept is not None and kept.channels:
        with st.container(horizontal=True):
            for ch in kept.channels:
                label = f"Ch {ch.index} ({ch.name})" if ch.name else f"Ch {ch.index}"
                st.badge(label, color="primary" if ch.index == channel_index else "gray")


def pixel_sizes_given(layout):
    """Whether the pixel sizes that `layout` needs are filled in: x/y, and z for a layout with planes."""
    state = st.session_state
    if not state.get("opt_voxel_yx"):
        return False
    return "Z" not in layout or bool(state.get("opt_voxel_z"))


def render_sidebar(active_tab, source, suggestion, layout, n_channels, channel_index, channel_names):
    """The settings of the step shown."""
    kept = st.session_state.get("opt_kept_config")
    st.space("small")

    if active_tab == "image":
        st.markdown("**Setup checklist**")
        image_ok = source is not None and suggestion is not None and not suggestion.problems
        layout_ok = layout is not None
        sizes_ok = layout_ok and pixel_sizes_given(layout)
        opened_ok = (
            source is not None
            and layout is not None
            and current("image", {"image": {"file": source.identity, "layout": layout}}) is not None
        )
        channel_ok = channel_index is not None
        for label, ok in (
            ("Image selected", image_ok),
            ("Layout & pixel sizes", sizes_ok),
            ("Image opened", opened_ok),
            ("FISH channel", channel_ok),
        ):
            icon = ":material/check_circle:" if ok else ":material/radio_button_unchecked:"
            st.markdown(f"{icon} {label}")

        sb_open = st.button(
            "Open image",
            key="opt_sb_open_image",
            icon=":material/image:",
            width="stretch",
            disabled=not (image_ok and layout_ok),
        )
        sb_quick = st.button(
            "Quick run with defaults",
            key="opt_sb_quick_run",
            type="primary",
            icon=":material/bolt:",
            width="stretch",
            disabled=not (opened_ok and channel_ok),
        )
        return {"open": sb_open, "quick": sb_quick}

    if active_tab == "spots":
        st.segmented_control(
            "Background method",
            list(METHOD_WORDS),
            key="opt_background_method",
            format_func=METHOD_WORDS.get,
            required=True,
            persist_state=KEEP,
            width="stretch",
            help="Rolling ball is standard for new analyses; top-hat reproduces older results.",
        )
        st.number_input(
            "Background radius (px)",
            min_value=0,
            step=1,
            key="opt_background_radius",
            persist_state=KEEP,
            help="Larger than a spot, smaller than large uneven patches.",
        )
        mode = st.segmented_control(
            "Threshold mode",
            list(MODE_WORDS),
            key="opt_threshold_mode",
            format_func=MODE_WORDS.get,
            required=True,
            persist_state=KEEP,
            width="stretch",
            help="Automatic uses the elbow curve; Manual uses the slider; Calibrated uses the median across images.",
        )
        if mode != "manual":
            st.number_input(
                "Lower limit",
                min_value=0.0,
                step=1.0,
                format="%g",
                key="opt_lower_limit",
                persist_state=KEEP,
                placeholder="No limit",
                help="Minimum threshold floor to protect noisy spot-free images.",
            )
        if mode == "calibrated":
            st.text_input(
                "Calibrate on images containing",
                key="opt_calibration_filter",
                persist_state=KEEP,
                help="The threshold is worked out on the images whose name contains this text, such as `control`.",
            )
        run_spots = st.button(
            "Run spots & threshold",
            key="opt_run_spots",
            type="primary",
            icon=":material/play_arrow:",
            width="stretch",
        )
        with st.expander("Advanced", icon=":material/settings:", expanded=False):
            st.selectbox(
                "Microscope",
                list(MICROSCOPE_WORDS),
                key="opt_microscope_type",
                persist_state=KEEP,
                format_func=MICROSCOPE_WORDS.get,
            )
            na_col, ri_col = st.columns(2, vertical_alignment="bottom")
            with na_col:
                st.number_input(
                    "NA",
                    min_value=0.0,
                    step=0.05,
                    format="%.2f",
                    key="opt_na",
                    persist_state=KEEP,
                    help="Numerical aperture of the objective.",
                )
            with ri_col:
                st.number_input(
                    "RI",
                    min_value=0.0,
                    step=0.01,
                    format="%.2f",
                    key="opt_ri",
                    persist_state=KEEP,
                    help="Refractive index of immersion medium.",
                )
            st.number_input(
                "Bailout max spots",
                min_value=0,
                step=100,
                key="opt_bailout_max",
                persist_state=KEEP,
                placeholder="No limit",
                help="Batch skips a channel with more spots than this.",
            )
        return {"run_spots": run_spots}

    if active_tab == "clusters":
        decomposition = st.toggle(
            "Decomposition of dense regions",
            key="opt_decomposition_on",
            persist_state=KEEP,
            help="Estimates multiple overlapping spots inside bright regions.",
        )
        st.toggle(
            "Subpixel fitting",
            key="opt_subpixel_on",
            persist_state=KEEP,
            help="Refines spot coordinates to sub-pixel precision.",
        )
        clusters = st.toggle(
            "Clusters",
            key="opt_clusters_on",
            persist_state=KEEP,
            help="Groups nearby spots into clusters.",
        )
        rad_col, min_col = st.columns(2, vertical_alignment="bottom")
        with rad_col:
            st.number_input(
                "Cluster radius (nm)",
                min_value=0,
                step=50,
                key="opt_cluster_radius",
                persist_state=KEEP,
                disabled=not clusters,
            )
        with min_col:
            st.number_input(
                "Fewest per cluster",
                min_value=0,
                step=1,
                key="opt_cluster_min",
                persist_state=KEEP,
                disabled=not clusters,
            )
        run_clust = st.button(
            "Run dense & clusters",
            key="opt_run_clusters",
            type="primary",
            icon=":material/play_arrow:",
            width="stretch",
        )
        with st.expander("Advanced", icon=":material/settings:", expanded=False):
            alpha_col, beta_col = st.columns(2)
            with alpha_col:
                st.number_input(
                    "Alpha",
                    min_value=0.0,
                    max_value=1.0,
                    step=0.05,
                    format="%.2f",
                    key="opt_alpha",
                    persist_state=KEEP,
                    disabled=not decomposition,
                )
            with beta_col:
                st.number_input(
                    "Beta",
                    min_value=0.0,
                    step=0.1,
                    format="%g",
                    key="opt_beta",
                    persist_state=KEEP,
                    disabled=not decomposition,
                )
            st.toggle("Spot SNR", key="opt_snr", persist_state=KEEP)
            st.toggle("Spot LoG intensity", key="opt_intensity", persist_state=KEEP)
        return {"run_clusters": run_clust}

    if active_tab == "cells":
        cell_on = st.toggle(
            "Per-cell results",
            key="opt_cell_results",
            persist_state=KEEP,
            help="Assign spots and clusters to segmented cells.",
        )
        if not cell_on:
            st.caption("Turn on per-cell results to configure segmentation.")
            return {}
        seg_source = _segmentation_controls(n_channels, channel_names)
        run_cells = st.button(
            "Run segmentation & assign cells",
            key="opt_run_cells",
            type="primary",
            icon=":material/play_arrow:",
            width="stretch",
        )
        if seg_source == "cellpose":
            _segmentation_advanced()
        return {"run_cells": run_cells}

    # active_tab == "save"
    st.markdown("**Outputs & QC files**")
    st.toggle("Label image of cells (.tif)", key="opt_out_labels", persist_state=KEEP)
    st.toggle("Positions (.npz)", key="opt_out_npz", persist_state=KEEP)
    st.toggle("Elbow plot", key="opt_qc_elbow", persist_state=KEEP)
    st.toggle("Detection plot", key="opt_qc_detection", persist_state=KEEP)
    st.toggle("Reference spot", key="opt_qc_reference", persist_state=KEEP)
    st.toggle("Cellpose figure", key="opt_qc_cellpose", persist_state=KEEP)
    st.selectbox(
        "Final QC format",
        list(FINAL_WORDS),
        key="opt_qc_final",
        persist_state=KEEP,
        format_func=FINAL_WORDS.get,
    )
    if kept is not None and len(kept.channels) > 1:
        st.markdown("**Tuned channels**")
        for ch in kept.channels:
            if ch.index == channel_index:
                continue
            ch_label = f"Ch {ch.index} ({ch.name})" if ch.name else f"Ch {ch.index}"
            st.button(
                f"Remove {ch_label}",
                key=f"opt_sb_remove_{ch.index}",
                icon=":material/delete:",
                type="tertiary",
                width="stretch",
                on_click=remove_tuned_channel,
                args=(ch.index,),
            )
    return {}


def sidebar_summary(config, problem, note):
    with st.expander("Settings summary", icon=":material/summarize:", expanded=bool(problem)):
        if problem:
            st.error(problem)
            return
        if config is None:
            st.caption(note)
            return
        for line in app_tools.config_summary(config):
            st.caption(line)


# ---------------------------------------------------------------------------
# Tab 1: Image & channel
# ---------------------------------------------------------------------------


def tab_image(folder_info, names, source, msg_kind, msg_text, held_info, suggestion, layout, n_channels, channel_index, channel_names, config_problem, sb_actions):
    with st.container(border=True):
        kind = st.segmented_control(
            "Images from",
            list(app_tools.INPUT_SOURCES),
            key="opt_source_kind",
            format_func=app_tools.INPUT_SOURCES.get,
            required=True,
            persist_state=KEEP,
        )
        st.subheader("Image & metadata")
        if kind == app_tools.OMERO_SOURCE:
            if page_parts.omero_login() is not None:
                st.number_input(
                    "Image ID",
                    min_value=1,
                    step=1,
                    key="opt_omero_image_id",
                    persist_state=KEEP,
                    placeholder="The ID shown in OMERO",
                    help="The number OMERO shows for the image, such as 5806.",
                )
        else:
            page_parts.folder_chooser(
                "Folder with your images",
                "opt_folder",
                extension=st.session_state.get("opt_extension"),
                help="Only the top level of the folder is searched.",
            )
            filter_col, ext_col = st.columns([3, 1])
            with filter_col:
                st.text_input(
                    "Only names containing",
                    key="opt_filter",
                    persist_state=KEEP,
                    help="Only images whose name contains this text are listed, such as `exon`. The batch uses the same text.",
                )
            with ext_col:
                st.selectbox("Ending", io.EXTENSIONS, key="opt_extension", persist_state=KEEP)

        if msg_kind == "info":
            st.info(msg_text)
        elif msg_kind == "error":
            st.error(msg_text)
        elif msg_kind == "warning":
            st.warning(msg_text)
        elif names:
            st.selectbox(f"Image ({len(names)} found)", names, key="opt_image", persist_state=KEEP)

        if source is not None:
            layout = image_information(held_info, suggestion)

        image_settings = {"image": {"file": source.identity, "layout": layout}} if source is not None and layout else {}
        if image_settings:
            open_clicked = st.button(
                "Open image",
                key="opt_open_image",
                type="primary",
                icon=":material/image:",
                help="Checks that the image can be read with this layout and previews every channel.",
            )
            if open_clicked or sb_actions.get("open"):
                _execute_open_image(source, layout, n_channels)

    image_settings = {"image": {"file": source.identity, "layout": layout}} if source is not None and layout else {}
    opened = current("image", image_settings) if image_settings else None
    if image_settings and opened is None:
        st.info("Press **Open image** to check readability and preview each channel.")
    elif opened is not None:
        with page_parts.arrival("optimise", "previews", border=True):
            st.subheader("Channel previews")
            st.caption("Maximum projections with independent contrast: compare structure, not brightness.")
            in_a_row = min(len(opened["projections"]), qc.CHANNEL_PREVIEW_MAX_COLUMNS)
            share = PREVIEW_PANEL_SHARE * in_a_row
            preview_col, _ = st.columns([share, 1 - share])
            with preview_col:
                page_parts.show_figure(
                    lambda: qc.draw_channel_previews(opened["projections"], suggestion.channel_names, source.name),
                    "previews",
                    figure_key("image", image_settings),
                    alt="Maximum intensity projection preview of each channel",
                )

    with st.container(border=True):
        st.subheader("FISH channel")
        ch_col, name_col, assay_col = st.columns([1.3, 1.3, 1.6], vertical_alignment="bottom")
        with ch_col:
            channel_index = _channel_selector(n_channels, channel_names, label="Channel")
        with name_col:
            st.text_input(
                "Name",
                key="opt_channel_name",
                persist_state=KEEP,
                placeholder="Optional label",
                help="Used in titles and exported tables.",
            )
        with assay_col:
            st.segmented_control(
                "Assay type",
                list(ASSAY_WORDS),
                key="opt_assay_type",
                format_func=ASSAY_WORDS.get,
                on_change=assay_type_changed,
                required=True,
                persist_state=KEEP,
                width="stretch",
                help="smFISH enables dense-region decomposition and clustering; Amplified FISH turns both off.",
            )
        ex_col, em_col = st.columns(2)
        with ex_col:
            st.number_input(
                "Ex (nm)",
                min_value=0,
                step=1,
                key="opt_ex",
                persist_state=KEEP,
                help=(
                    "The excitation wavelength of the fluorophore, used to work out the size of a spot. "
                    "It is on the probe's data sheet or in the channel settings of the microscope."
                ),
            )
        with em_col:
            st.number_input(
                "Em (nm)",
                min_value=0,
                step=1,
                key="opt_em",
                persist_state=KEEP,
                help=(
                    "The emission wavelength of the fluorophore, used to work out the size of a spot. "
                    "It is on the probe's data sheet or in the channel settings of the microscope."
                ),
            )

    with st.container(horizontal=True):
        quick_clicked = st.button(
            "Quick run with defaults",
            key="opt_quick_run",
            type="primary",
            icon=":material/bolt:",
            disabled=opened is None or channel_index is None or bool(config_problem),
            help="Finds the spots with the settings as they are, then the dense regions and clusters where they apply, "
            "and shows step 2.",
        )
        st.button(
            "Go to Spots & threshold",
            key="opt_next_spots",
            icon=":material/arrow_forward:",
            on_click=go_to_tab,
            args=("spots",),
        )
    if quick_clicked or sb_actions.get("quick"):
        _execute_quick_run(source, layout, channel_index)


# ---------------------------------------------------------------------------
# Tab 2: Spots & threshold
# ---------------------------------------------------------------------------


def use_automatic_value(value):
    st.session_state["opt_manual_value"] = value


def manual_slider(background):
    low, high, step = app_tools.threshold_range(background["log_mip"])
    slider_col, btn_col = st.columns([3, 1], vertical_alignment="bottom")
    with slider_col:
        st.slider(
            "Threshold (LoG value)",
            min_value=low,
            max_value=high,
            step=step,
            key="opt_manual_value",
            persist_state=KEEP,
            help="Detected spots update as you adjust the threshold.",
        )
    automatic = automatic_value(background)
    with btn_col:
        if automatic is not None:
            st.button(
                f"Use automatic ({automatic:g})",
                key="opt_use_automatic",
                on_click=use_automatic_value,
                args=(slider_value(automatic, background),),
                width="stretch",
            )


def find_manual_spots(source, layout, channel_index):
    """In Manual mode, find the spots of the slider value when they are not held yet. It runs
    before the step's status, the sidebar and the cards are drawn, so that all of them show the
    spots of the value on the slider. Returns `{"too_many": count}` when more candidate spots
    than `app_tools.MANUAL_SPOT_LIMIT` are above the value, `{"problem": error}` when finding
    them fails, otherwise an empty dictionary."""
    if st.session_state["opt_threshold_mode"] != "manual":
        return {}
    values, settings, background, config, problem, _ = compute_state(source, layout, channel_index)
    if problem or background is None or config is None:
        return {}
    above = steps.count_candidates(background["candidates"], st.session_state["opt_manual_value"])
    if above > app_tools.MANUAL_SPOT_LIMIT:
        results.drop("threshold")
        return {"too_many": above}
    if current("threshold", settings) is None:
        try:
            run_threshold(source, config, values, settings, background)
        except PROBLEMS as error:
            return {"problem": error}
    return {}


def radius_readout(radius_px):
    """The label and the value of the spot radius, with its axes named."""
    axes = ("z", "y", "x")[-len(radius_px):]
    return f"Spot radius {', '.join(axes)} (px)", ", ".join(f"{float(v):.2f}" for v in radius_px)


def spots_detection_card(source, layout, channel_index, manual):
    """The threshold, the spots and their figures. `manual` is what `find_manual_spots` returned."""
    values, settings, background, config, problem, _ = compute_state(source, layout, channel_index)
    if problem:
        st.error(problem)
        return
    if background is None:
        return
    if manual.get("problem") is not None:
        page_parts.show_problem(manual["problem"])
        return

    mode = st.session_state["opt_threshold_mode"]
    too_many = manual.get("too_many") if mode == "manual" else None
    found = current("threshold", settings)
    radius_label, radius_text = radius_readout(background["radius"]["spot_radius_px"])

    with st.container(border=True):
        if found is None:
            with page_parts.readout("spots"):
                st.metric("Threshold", "—", width="content")
                st.metric("Spots found", "—", width="content")
                st.metric(radius_label, radius_text, width="content")
            if mode == "manual":
                manual_slider(background)
                if too_many is not None:
                    st.warning(
                        f"{too_many:,} candidate spots are above a threshold of "
                        f"{st.session_state['opt_manual_value']:g}: too many to show. Raise the threshold."
                    )
            else:
                st.info("Not run with the settings shown. Press **Run spots & threshold** in the sidebar.")
            return

        index = values["channel"]["index"]
        name = values["channel"]["name"]
        channel = config.channel(index)
        detected = found["detected"]
        limit = None if mode == "manual" else channel.threshold.lower_limit

        with page_parts.readout("spots"):
            st.metric("Threshold", f"{float(detected['threshold']):g}", width="content")
            st.metric("Spots found", f"{len(detected['spots']):,}", width="content")
            st.metric(radius_label, radius_text, width="content")

        st.caption("  \n".join(qc.describe_threshold(detected, mode, limit)))
        reason = steps.bailout_reason(config, channel, detected["spots"])
        if reason:
            st.warning(f"The batch would skip this channel: {reason}.")

        if mode == "manual":
            manual_slider(background)

        key = figure_key("threshold", settings, name)
        st.markdown("**Detection plot**")
        page_parts.show_figure(
            lambda: qc.draw_detection_plot(
                background["filtered"]["rna_mip"],
                detected["spots"],
                source.name,
                index,
                background["radius"]["spot_radius_px"],
                channel_name=name,
            ),
            "detection",
            key,
            alt="Detected spots overlaid on background-subtracted maximum projection",
        )

        elbow_col, hist_col = st.columns(2)
        with elbow_col:
            st.markdown("**Elbow plot**")
            page_parts.show_figure(
                lambda: qc.draw_elbow_plot(detected, source.name, index, mode, limit, name),
                "elbow",
                key,
                alt="Threshold elbow curve",
            )
        with hist_col:
            st.markdown("**Histogram**")
            page_parts.show_figure(
                lambda: qc.draw_log_histogram(
                    background["log_mip"],
                    detected["threshold"],
                    image_name=source.name,
                    channel=index,
                    channel_name=name,
                ),
                "threshold_histogram",
                key,
                alt="LoG intensity histogram with threshold cut-off",
            )

        if found["calibration"] is not None:
            st.markdown("**Calibration**")
            for line in found["lines"]:
                st.caption(line)
            page_parts.show_figure(
                found["calibration"].plot,
                "calibration",
                key,
                alt="Calibrated threshold summary across images",
            )


def take_drag(shape):
    chart = st.session_state.get("opt_log_view_chart") or {}
    line = app_tools.selection_line(chart.get("selection"), shape)
    if line is None:
        return
    (start_y, start_x), (end_y, end_x) = line
    st.session_state.update({
        "opt_profile_start_y": start_y,
        "opt_profile_start_x": start_x,
        "opt_profile_end_y": end_y,
        "opt_profile_end_x": end_x,
        "opt_profile_around_line": True,
    })


def line_typed():
    st.session_state["opt_profile_around_line"] = True


def profile_threshold(settings):
    """The threshold drawn on the line profile: the slider value in manual mode, otherwise the
    threshold of the result for the settings shown, or None."""
    if st.session_state["opt_threshold_mode"] == "manual":
        return st.session_state.get("opt_manual_value")
    found = current("threshold", settings)
    if found is None:
        return None
    return found["detected"].get("threshold")


@st.fragment
def log_profile_card(source, layout, channel_index):
    values, settings, background, _, _, _ = compute_state(source, layout, channel_index)
    if background is None:
        return
    index = values["channel"]["index"]
    name = values["channel"]["name"]
    log_mip = background["log_mip"]
    shape = log_mip.shape
    if st.session_state.get("opt_profile_for") != [source.identity, list(shape)]:
        start, end = app_tools.middle_line(shape)
        st.session_state.update({
            "opt_profile_for": [source.identity, list(shape)],
            "opt_profile_start_y": start[0],
            "opt_profile_start_x": start[1],
            "opt_profile_end_y": end[0],
            "opt_profile_end_x": end[1],
            "opt_profile_around_line": False,
        })

    with st.container(border=True):
        with st.container(horizontal=True, vertical_alignment="center"):
            st.subheader("LoG picture & line profile")
            with st.popover("Guide", icon=":material/help:"):
                st.markdown(
                    "- Spots should appear as sharp bright dots on a dark, uniform background.\n"
                    "- Drag across spots (circle to cross) to inspect their LoG peak height vs background.\n"
                    "- Scroll to zoom; use **Autoscale** in the plot toolbar to reset the view."
                )
        st.caption("Drag across spots to measure LoG peak intensity; scroll to zoom or enter coordinates on the right.")
        block = app_tools.log_view_block(shape)
        if block > 1:
            st.caption(f"Reduced view ({block} × {block} max blocks); coordinates and profile use full pixels.")

        view_key = figure_key("background", settings, name)
        held = st.session_state.get("opt_log_view")
        if held is None or held[0] != view_key:
            figure = qc.draw_log_view(log_mip, image_name=source.name, channel=index, channel_name=name)
            held = (view_key, app_tools.log_view_for_drawing(figure))
            st.session_state["opt_log_view"] = held

        start = (st.session_state["opt_profile_start_y"], st.session_state["opt_profile_start_x"])
        end = (st.session_state["opt_profile_end_y"], st.session_state["opt_profile_end_x"])
        picture_col, values_col = st.columns([5, 3])
        with picture_col:
            around_line = st.session_state.get("opt_profile_around_line", False)
            st.plotly_chart(
                app_tools.draw_line(held[1], start, end, shape, around_line),
                key="opt_log_view_chart",
                theme=None,
                on_select=partial(take_drag, shape),
                selection_mode="box",
                config={"scrollZoom": True},
                alt="LoG filtered maximum projection with interactive line profile overlay",
            )
        with values_col:
            for end_name in ("start", "end"):
                y_col, x_col = st.columns(2)
                with y_col:
                    st.number_input(
                        f"{end_name.capitalize()} y",
                        min_value=0,
                        max_value=shape[0] - 1,
                        step=1,
                        key=f"opt_profile_{end_name}_y",
                        persist_state=KEEP,
                        on_change=line_typed,
                    )
                with x_col:
                    st.number_input(
                        f"{end_name.capitalize()} x",
                        min_value=0,
                        max_value=shape[1] - 1,
                        step=1,
                        key=f"opt_profile_{end_name}_x",
                        persist_state=KEEP,
                        on_change=line_typed,
                    )
            try:
                distance, prof_values = qc.line_profile_values(log_mip, start, end)
            except PROBLEMS as error:
                page_parts.show_problem(error)
            else:
                st.plotly_chart(
                    app_tools.profile_figure(distance, prof_values, profile_threshold(settings)),
                    key="opt_profile_chart",
                    config={"displayModeBar": False},
                    alt="LoG values along the selected line, with the threshold as a dashed line",
                )


def spots_cards(source, layout, channel_index, manual):
    """The two cards of step 2. They are not a fragment: a move of the manual slider runs the
    whole page once, so that the step's status and the sidebar follow it."""
    spots_detection_card(source, layout, channel_index, manual)
    log_profile_card(source, layout, channel_index)


def next_button(tab):
    """The "Next" button at the end of a step, which shows the step `tab`."""
    labels = {"clusters": "Next: Dense & clusters", "cells": "Next: Cell segmentation", "save": "Next: Save & batch"}
    st.button(
        labels[tab],
        key=f"opt_next_{tab}",
        icon=":material/arrow_forward:",
        on_click=go_to_tab,
        args=(tab,),
    )


def tab_spots(source, layout, channel_index, settings, config_problem, manual):
    with st.container(horizontal=True, vertical_alignment="center"):
        st.subheader("Spots & threshold")
        step_status_badge(("background", "threshold"), settings)
        with st.popover("Guide", icon=":material/help:"):
            st.markdown(
                "- Orange circles on empty background mean the threshold is too low.\n"
                "- Bright spots without circles mean the threshold is too high.\n"
                "- Changing threshold settings reuses the filtered LoG picture without recomputing it."
            )

    if source is None or layout is None or current("image", settings) is None or channel_index is None:
        with st.container():
            st.info("Open an image and pick a FISH channel in **1. Image & channel** first.")
            st.button(
                "Go to Image & channel",
                key="opt_back_to_image",
                icon=":material/image:",
                on_click=go_to_tab,
                args=("image",),
            )
        return

    if config_problem:
        st.error(config_problem)
    elif current("background", settings) is None:
        with st.container():
            st.info("Press **Run spots & threshold** in the sidebar to filter this channel and detect spots.")
    else:
        with page_parts.arrival("optimise", "spots"):
            spots_cards(source, layout, channel_index, manual)

    next_button("clusters")


# ---------------------------------------------------------------------------
# Tab 3: Dense & clusters
# ---------------------------------------------------------------------------


def show_table(title, table, alt=None):
    """The first `FIRST_ROWS` rows of a table, in a box of limited height that scrolls."""
    st.markdown(f"**{title}** ({len(table):,} rows)")
    st.dataframe(
        table.head(FIRST_ROWS), hide_index=True, height=TABLE_HEIGHT, alt=alt or f"{title} preview table"
    )
    if len(table) > FIRST_ROWS:
        st.caption(f"First {FIRST_ROWS} of {len(table):,} rows")


def tab_clusters(source, config, values, settings, config_problem, background):
    with st.container(horizontal=True, vertical_alignment="center"):
        st.subheader("Dense regions & clusters")
        step_status_badge(("dense", "clusters"), settings)
        with st.popover("Guide", icon=":material/help:"):
            st.markdown(
                "- **Decomposition** splits bright overlapping spots using a single-spot reference.\n"
                "- **Clusters** groups spots closer than the cluster radius, with at least *Fewest per cluster* spots.\n"
                "- Changing cluster settings reuses decomposition results automatically."
            )

    if config_problem:
        st.error(config_problem)
        next_button("cells")
        return

    dense = current("dense", settings)
    found = current("clusters", settings)
    if dense is None or found is None:
        with st.container():
            if current("threshold", settings) is None:
                st.info("Run **2. Spots & threshold** first, then press **Run dense & clusters** in the sidebar.")
            else:
                st.info("Not run with the settings shown. Press **Run dense & clusters** in the sidebar.")
        next_button("cells")
        return

    with page_parts.arrival("optimise", "clusters"):
        channel = config.channel(values["channel"]["index"])
        decomposed = dense["decomposed"]
        clustered, measured, tables = found["clustered"], found["measured"], found["tables"]
        spots = dense["spots"]
        in_clusters = int((clustered["cluster_id"] >= 0).sum()) if channel.clusters.enabled else 0
        n_clusters = len(clustered["clusters"]) if channel.clusters.enabled else 0

        with page_parts.readout("clusters"):
            st.metric("Detected spots", f"{dense['n_detected']:,}", width="content")
            st.metric(
                "After decomposition",
                f"{len(spots):,}" if channel.decomposition.enabled else "Off",
                width="content",
            )
            st.metric("Clusters", f"{n_clusters:,}" if channel.clusters.enabled else "Off", width="content")
            st.metric("Spots in clusters", f"{in_clusters:,}" if channel.clusters.enabled else "Off", width="content")

        if channel.decomposition.enabled:
            if decomposed["warning"]:
                st.warning(decomposed["warning"])
            if decomposed["reference_spot_for_qc"]:
                with st.container(border=True):
                    st.markdown("**Reference spot**")
                    st.caption("Typical single spot used to decompose dense regions.")
                    page_parts.show_figure(
                        lambda: qc.draw_reference_spot(
                            decomposed["reference_spot"], source.name, channel.index, channel.name
                        ),
                        "reference_spot",
                        figure_key("dense", settings, channel.name),
                        width="content",
                        alt="Reference single-spot PSF profile",
                    )

        if measured:
            st.caption("Measured for each spot: " + ", ".join(measured) + ".")

        with st.container(border=True):
            st.markdown("**Final spots & clusters**")
            cluster_table = clustered["clusters"]
            page_parts.show_figure(
                lambda: qc.draw_detection_plot(
                    background["filtered"]["rna_mip"],
                    steps.final_positions(spots, dense["fitted"]),
                    source.name,
                    channel.index,
                    background["radius"]["spot_radius_px"],
                    clusters=None if cluster_table is None else cluster_table[:, : steps.get_ndim(config)],
                    cluster_radius_px=channel.clusters.radius_nm / config.image.voxel_size_nm.yx,
                    channel_name=channel.name,
                ),
                "clusters_detection",
                figure_key("clusters", settings, channel.name),
                alt="Final detected spots and cluster outlines",
            )
            st.caption("Orange circles: final spots. Cyan outlines: clusters.")

        tab_names = ["Spots", "Clusters"] if channel.clusters.enabled else ["Spots"]
        preview_tabs = st.tabs(tab_names)
        with preview_tabs[0]:
            show_table("Spots", tables["spots"], alt="Preview of detected spots table")
        if channel.clusters.enabled:
            with preview_tabs[1]:
                show_table("Clusters", tables["clusters"], alt="Preview of clusters table")

    next_button("cells")


# ---------------------------------------------------------------------------
# Tab 4: Cell segmentation
# ---------------------------------------------------------------------------


def _enable_cell_results():
    st.session_state["opt_cell_results"] = True


def tab_cells(source, config, values, settings, config_problem, cell_results):
    with st.container(horizontal=True, vertical_alignment="center"):
        st.subheader("Cell segmentation & assignment")
        if cell_results:
            step_status_badge(("segmentation", "assign"), settings)
        with st.popover("Guide", icon=":material/help:"):
            st.markdown(
                "- Cell masks belong to the image and are reused across FISH channels.\n"
                "- Adjust **Cell diameter** if cells merge or split; lower **Cell probability** to detect fainter cells.\n"
                "- Each Cellpose setting is explained in the "
                "[Cellpose documentation](https://cellpose.readthedocs.io/en/latest/settings.html)."
            )

    if not cell_results:
        with st.container():
            st.info(
                "Per-cell results are off: spots and clusters are reported for the whole image. "
                "Turn on **Per-cell results** to segment cells and count spots per cell."
            )
            st.button(
                "Turn on per-cell results",
                key="opt_enable_cells",
                type="primary",
                icon=":material/grid_view:",
                on_click=_enable_cell_results,
            )
        next_button("save")
        return

    if config_problem:
        st.error(config_problem)
        next_button("save")
        return

    seg = current("segmentation", settings)
    assigned = current("assign", settings)
    if seg is None:
        with st.container():
            if "segmentation" not in settings or current("image", settings) is None:
                st.info("Open an image in **1. Image & channel** first.")
            else:
                st.info("Not run with the settings shown. Press **Run segmentation & assign cells** in the sidebar.")
        next_button("save")
        return

    with page_parts.arrival("optimise", "cells"):
        n_cells = seg["n_cells"]
        if assigned is not None:
            spots_df = assigned["tables"]["spots"]
            in_cells = int((spots_df["cell_id"] >= 0).sum()) if "cell_id" in spots_df.columns else 0
            outside = len(spots_df) - in_cells
            in_cells_text = f"{in_cells:,}"
            outside_text = f"{outside:,}"
        else:
            in_cells_text = "—"
            outside_text = "—"

        with page_parts.readout("cells"):
            st.metric("Cells found", f"{n_cells:,}", width="content")
            st.metric("Spots in cells", in_cells_text, width="content")
            st.metric("Outside cells", outside_text, width="content")

        with st.container(border=True):
            st.markdown("**Segmentation QC**")
            if seg["cells"] is None:
                st.markdown(f"{seg['n_cells']} cells in the label file.")
            else:
                if seg["report"]:
                    st.caption(seg["report"])
                for warning in seg["warnings"]:
                    st.caption(f"Note: {warning}")
                st.markdown(f"Cellpose found {seg['n_cells']} cells.")
                if seg["cells"]["warning"]:
                    st.warning(seg["cells"]["warning"])
                try:
                    qc_config = stand_in_config(values, config)
                except PROBLEMS as error:
                    page_parts.show_problem(error)
                else:
                    page_parts.show_figure(
                        lambda: steps.draw_cellpose_qc(qc_config, source.name, seg["cells"]),
                        "cellpose_qc",
                        figure_key("segmentation", settings),
                        alt="Cellpose input projection, cell outlines, coloured masks and flows",
                    )

        if assigned is not None:
            channel = config.channel(values["channel"]["index"])
            image = results.get("channel", settings)
            masks = seg["masks"]
            tables = assigned["tables"]
            with st.container(border=True):
                with st.container(horizontal=True, vertical_alignment="center"):
                    st.markdown("**Final QC & cell counts**")
                    interactive = st.toggle(
                        "Interactive picture",
                        key="opt_interactive",
                        persist_state=KEEP,
                        help="Zoomable overlay with spot and cell hover details.",
                    )
                st.caption("Orange circles: spots in cells; pink crosses: outside; cyan outlines: clusters.")
                key = figure_key("assign", settings, channel.name)
                if interactive:
                    held = st.session_state.get("opt_final_view")
                    if held is None or held[0] != key:
                        held = (key, steps.draw_final_qc(config, channel, source.name, image, tables, masks, interactive=True))
                        st.session_state["opt_final_view"] = held
                    st.plotly_chart(
                        held[1],
                        key="opt_final_view_chart",
                        theme=None,
                        alt="Interactive final QC overlay of cells, spots and clusters",
                    )
                else:
                    page_parts.show_figure(
                        lambda: steps.draw_final_qc(config, channel, source.name, image, tables, masks, interactive=False),
                        "final_qc",
                        key,
                        alt="Final QC overlay of cells, spots and clusters",
                    )
                show_table("Cells", tables["cells"], alt="Preview of per-cell counts table")
        else:
            st.info("Spots will be assigned once **3. Dense & clusters** has run and you click **Run segmentation & assign cells**.")

    next_button("save")


# ---------------------------------------------------------------------------
# Tab 5: Save & batch and tuned-channel management
# ---------------------------------------------------------------------------


def keep_tables(source, config, index, tables, with_cells):
    st.session_state.setdefault("opt_tables", {})[index] = {
        "image": source.identity,
        "config": channel_record(config, index),
        "tables": tables,
        "with_cells": with_cells,
    }


def channel_record(config, index):
    return app_tools.hash_settings({
        "channel": config.channel(index).model_dump(),
        "image": config.image.model_dump(),
        "microscope": config.microscope.model_dump(),
        "segmentation": config.segmentation.model_dump(),
        "resolved": None if config.resolved is None else config.resolved.thresholds.get(index),
    })


def remove_tuned_channel(index):
    kept = st.session_state.get("opt_kept_config")
    if kept is not None and index in [channel.index for channel in kept.channels] and len(kept.channels) > 1:
        st.session_state["opt_kept_config"] = remove_channel(kept, index)
    st.session_state["opt_tuned"] = st.session_state.get("opt_tuned", set()) - {index}
    st.session_state.get("opt_tables", {}).pop(index, None)
    st.session_state["opt_assay_types"].pop(index, None)


def channels_in_settings(source, config, shown_index):
    """The channels in the settings with the tables kept for each, and a Remove button for each
    channel except `shown_index`, the channel shown."""
    if config is None or not config.channels:
        return
    with st.container(border=True):
        st.markdown("**" + notebook.channels_line(config) + "**")
        st.caption("All tuned channels below are exported together and sent to Batch.")
        kept_tables = st.session_state.get("opt_tables", {})
        for channel in config.channels:
            name = f" ({channel.name})" if channel.name else ""
            held = kept_tables.get(channel.index)
            current_tables = (
                held is not None
                and source is not None
                and held["image"] == source.identity
                and held["config"] == channel_record(config, channel.index)
            )
            if current_tables:
                spots = len(held["tables"]["spots"])
                label = f"Channel {channel.index}{name}: {spots} spots"
            else:
                label = f"Channel {channel.index}{name}"
            with st.expander(label, key=f"opt_channel_card_{channel.index}"):
                if current_tables:
                    show_table("Spots", held["tables"]["spots"])
                    if held["with_cells"]:
                        show_table("Cells", held["tables"]["cells"])
                else:
                    st.caption("No tables cached for current settings: switch to this channel and run its steps.")
                if len(config.channels) > 1 and channel.index != shown_index:
                    st.button(
                        f"Remove channel {channel.index}",
                        key=f"opt_remove_{channel.index}",
                        icon=":material/delete:",
                        on_click=remove_tuned_channel,
                        args=(channel.index,),
                    )


def batch_config(config, source):
    return batch_settings(
        config,
        output_folder=config.run.output_folder,
        **source.batch_input(st.session_state["opt_filter"]),
    )


def handover(config, source):
    """What "Send to Batch" leaves for the Batch page."""
    if source.omero_conn() is not None:
        return app_tools.omero_batch_handover(config, source.image_id, source.info().name)
    return app_tools.batch_handover(
        config, source.folder, st.session_state["opt_filter"], source.extension, source.path
    )


def saved_key(source, config):
    return app_tools.hash_settings({"image": source.identity, "config": config.to_dict()})


def save_results(source, config, settings, show):
    cells = None
    model = None
    if config.segmentation.enabled and config.segmentation.source == "cellpose":
        found = current("segmentation", settings)
        setup = st.session_state.get("opt_cellpose")
        if found is not None:
            cells = found["cells"]
        else:
            show("Loading Cellpose model")
            setup = batch.cellpose_for(config, setup)
            st.session_state["opt_cellpose"] = setup
        if setup is not None and setup.model is not None and setup.model_name == config.segmentation.cellpose.model:
            model = setup.model
    with app_tools.image_read_lock:
        return batch.save_image_results(
            config,
            source.saved_as(),
            omero_conn=source.omero_conn(),
            cellpose_result=cells,
            cellpose_model=model,
            command=SAVED_FROM,
            show=show,
        )


def results_destination(source, config):
    """Where "Save results" makes its run folder: inside the folder chosen; with none chosen,
    in `bigfish_results` in the folder of a local image. An OMERO image needs a folder."""
    chosen = config.full_output_folder()
    if chosen is not None:
        return f"A new run folder is made in {chosen}."
    if source.omero_conn() is not None:
        return "Choose a folder: a new run folder is made in it. Images on OMERO have no folder of their own."
    return f"A new run folder is made in {Path(source.folder) / outputs.RESULTS_FOLDER_NAME}."


def tab_save(source, config, config_problem, settings):
    st.subheader("Save & send to Batch")
    if config_problem:
        st.error(config_problem)
        return
    if config is None or source is None:
        with st.container():
            st.info("Choose an image and a FISH channel in **1. Image & channel** first.")
        return

    channels_in_settings(source, config, settings.get("channel", {}).get("index"))

    try:
        settings_file = batch_config(config, source)
    except PROBLEMS as error:
        page_parts.show_problem(error)
        return

    left_col, right_col = st.columns(2)
    with left_col:
        with st.container(border=True, height="stretch"):
            st.markdown("**Send to Batch & export settings**")
            st.caption("Carry all tuned channels to Batch, or export a YAML settings file.")
            if st.button("Send to Batch", key="opt_send_to_batch", type="primary", icon=":material/send:", width="stretch"):
                st.session_state[app_tools.SEND_TO_BATCH_KEY] = handover(config, source)
                st.session_state[app_tools.NEW_SEND_KEY] = True
                st.switch_page("app_pages/batch.py")
            st.download_button(
                "Download YAML",
                data=app_tools.settings_text(settings_file),
                file_name=st.session_state["opt_settings_name"] or "batch-settings.yaml",
                mime="text/yaml",
                key="opt_download_settings",
                icon=":material/download:",
                width="stretch",
            )
            with st.expander("Save YAML to a folder", icon=":material/save:", expanded=False):
                folder = page_parts.folder_chooser("Settings folder", "opt_settings_folder", kind="settings")
                st.text_input("File name", key="opt_settings_name", persist_state=KEEP)
                if st.button("Save settings", key="opt_save_settings", icon=":material/save:", width="stretch"):
                    name = (st.session_state["opt_settings_name"] or "").strip()
                    if not folder.ok:
                        st.error(folder.problem)
                    elif not name:
                        st.error("Give a name for the settings file.")
                    else:
                        path = folder.path / name
                        try:
                            save_config(settings_file, path)
                            st.toast(f"Settings saved to {path.name}", icon=":material/check_circle:")
                            st.success(f"Settings saved in {path}")
                        except OSError as error:
                            st.error(f"Problem: the settings could not be saved in {path}: {error}")

    with right_col:
        with st.container(border=True, height="stretch"):
            st.markdown("**Save this image's results**")
            st.caption("Runs the full batch pipeline on this image alone and saves tables and QC files.")
            page_parts.folder_chooser("Folder for the results", "opt_output_folder", kind="results")
            st.caption(results_destination(source, config))
            folder_problem = app_tools.results_folder_problem(config)
            pressed = st.button("Save results", key="opt_save_results", icon=":material/save:", width="stretch")
            if pressed and folder_problem:
                st.error(folder_problem)
            elif pressed:
                try:
                    with page_parts.running("Saving this image's results") as show:
                        saved = save_results(source, config, settings, show)
                    st.session_state["opt_saved"] = {
                        "key": saved_key(source, config),
                        "folder": str(saved.run_folder),
                        "message": saved.message,
                        "images": saved.images,
                    }
                    st.toast("Image results saved", icon=":material/check_circle:")
                except PROBLEMS as error:
                    page_parts.show_problem(error)
            saved = st.session_state.get("opt_saved")
            if saved is not None and saved["key"] == saved_key(source, config):
                st.success(f"{saved['message']} Results saved in {saved['folder']}")
                st.dataframe(saved["images"], hide_index=True, alt="Summary of saved image results")


# ---------------------------------------------------------------------------
# The page
# ---------------------------------------------------------------------------

def show_page():
    """The page. Its values live in this function and not in the script's own names: Streamlit
    keeps the names of earlier runs alive for as long as it keeps their callbacks, and the
    filtered channel must not stay in memory with them."""
    st.title("Optimise")
    st.write("Tune spot detection, clustering and cell segmentation on one image before running a batch.")

    _pending_tab = st.session_state.pop("_opt_pending_tab", None)
    if _pending_tab in OPT_TABS:
        st.session_state["opt_tab"] = _pending_tab

    st.html(OPT_TAB_STYLE)
    active_tab = st.segmented_control(
        "Workflow step",
        list(OPT_TABS),
        key="opt_tab",
        format_func=OPT_TABS.get,
        required=True,
        persist_state=KEEP,
        label_visibility="collapsed",
        width="stretch",
    )
    page_parts.motion_marks("optimise", view=active_tab, order=list(OPT_TABS))

    folder_info, names, source, msg_kind, msg_text = resolve_source()
    held_info, suggestion, layout, n_channels = resolve_info(source)
    channel_names = suggestion.channel_names if suggestion is not None else []
    channel_index = resolve_channel(n_channels)

    # The channel badges and the summary are drawn last, into places kept for them, so that they
    # show the settings and the spots worked out in this page run.
    with st.sidebar:
        sidebar_image(active_tab, source, suggestion, n_channels, channel_names)
        channels_place = st.container()
        sb_actions = render_sidebar(active_tab, source, suggestion, layout, n_channels, channel_index, channel_names)
        summary_place = st.container()

    manual = find_manual_spots(source, layout, channel_index) if active_tab == "spots" else {}
    values, settings, background, config, config_problem, config_note = compute_state(source, layout, channel_index)
    note_results(settings)

    with channels_place:
        tuned_channel_badges(channel_index)
    with summary_place:
        sidebar_summary(config, config_problem, config_note)

    with page_parts.view_panel(active_tab):
        if active_tab == "image":
            tab_image(
                folder_info,
                names,
                source,
                msg_kind,
                msg_text,
                held_info,
                suggestion,
                layout,
                n_channels,
                channel_index,
                channel_names,
                config_problem,
                sb_actions,
            )
        elif active_tab == "spots":
            if sb_actions.get("run_spots"):
                _execute_spots_and_threshold(source, layout, channel_index)
            tab_spots(source, layout, channel_index, settings, config_problem, manual)
        elif active_tab == "clusters":
            if sb_actions.get("run_clusters"):
                _execute_dense_and_clusters(source, layout, channel_index)
            tab_clusters(source, config, values, settings, config_problem, background)
        elif active_tab == "cells":
            if sb_actions.get("run_cells"):
                _execute_segmentation_and_assign(source, layout, channel_index, suggestion)
            tab_cells(source, config, values, settings, config_problem, st.session_state["opt_cell_results"])
        elif active_tab == "save":
            tab_save(source, config, config_problem, settings)

    page_parts.done_marks(steps_done(settings, st.session_state["opt_cell_results"]))


show_page()
