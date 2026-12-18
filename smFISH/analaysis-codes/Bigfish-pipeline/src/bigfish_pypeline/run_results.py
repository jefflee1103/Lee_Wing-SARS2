"""What the Results and Help pages of the app show that is not screen: whether a folder is a
run folder, how a run ended, its tables, the files of one image, the interactive final view
built again from the tables, and the versions and Cellpose device of this computer.

Nothing here changes a run folder or starts or cancels a run. Nothing here uses Streamlit, so
each part can be tested without a browser.
"""

import json
import os
import platform
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

import pandas as pd
import yaml

from bigfish_pypeline import __version__, app_tools, batch, io, outputs, qc, runs, segmentation

# How a run ended, in the words of the runner (`progress.json` and `run_info.yaml`).
FINISHED = runs.FINISHED
CANCELLED = runs.CANCELLED
STOPPED = runs.STOPPED
RUNNING = runs.RUNNING
STATE_WORDS = {
    FINISHED: "Finished",
    CANCELLED: "Cancelled",
    STOPPED: "Stopped",
    RUNNING: "Still running",
}
# A run counts as running only while its progress.json says so and is younger than this.
STALE_AFTER_S = runs.STALE_AFTER_S

COMBINED_TABLES = ("images", "spots", "clusters", "cells")
LOG_TAIL_LINES = 40
# How much of the end of run.log is read for its last lines.
LOG_TAIL_BYTES = 64 * 1024
TABLE_PAGE_ROWS = 200

NOT_A_RUN_FOLDER = (
    "`{folder}` is not a run folder. A run folder is the folder a batch run makes for its results, "
    "named like `2026-12-01_1530_my_run`. It holds `run_info.yaml`, `run_config.yaml`, `run.log` and, "
    "once the run has ended, `images.csv`, with the folders `per_image` and `qc`. By default it is "
    "inside a folder `bigfish_results` next to the images."
)
# The files and folders of which at least one marks a run folder.
RUN_FOLDER_MARKS = (outputs.RUN_INFO_NAME, outputs.RUN_CONFIG_NAME, batch.PROGRESS_NAME, "images.csv")

NOT_ENDED_STOPPED = (
    "The run did not end properly: its record says it has not ended, and there is no sign that it is "
    "still going (the program running it was probably closed, or the computer was switched off). "
    "The images finished before are in `per_image/` in the run folder; the combined tables were not made."
)

# Words for the QC files of one image and channel, and the setting that saves each.
QC_KINDS = ("elbow", "detection", "reference_spot", "final_png", "final_html")
QC_WORDS = {
    "elbow": "Elbow plot",
    "detection": "Detection plot",
    "reference_spot": "Reference spot",
    "final_png": "Final picture",
    "final_html": "Final picture (interactive page)",
    "cellpose": "Cellpose figure",
}
QC_SETTING = {
    "elbow": ("Elbow plot", "outputs.qc.elbow_plot"),
    "detection": ("Detection plot", "outputs.qc.detection"),
    "reference_spot": ("Reference spot", "outputs.qc.reference_spot"),
    "final_png": ("Final picture of each channel", "outputs.qc.final"),
    "final_html": ("Final picture of each channel", "outputs.qc.final"),
    "cellpose": ("Cellpose figure", "outputs.qc.cellpose"),
}

OMERO_NOT_YET = "The interactive picture is offered for images in a local folder only; this image is on OMERO."


# ---------------------------------------------------------------------------
# Small readers
# ---------------------------------------------------------------------------


def _read_text(path):
    try:
        return Path(path).read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError):
        return None


def _read_json(path):
    text = _read_text(path)
    if text is None:
        return None
    try:
        data = json.loads(text)
    except ValueError:
        return None
    return data if isinstance(data, dict) else None


def _read_yaml(path):
    text = _read_text(path)
    if text is None:
        return None
    try:
        data = yaml.safe_load(text)
    except yaml.YAMLError:
        return None
    return data if isinstance(data, dict) else None


def _parse_time(text):
    if not text or not isinstance(text, str):
        return None
    try:
        when = datetime.fromisoformat(text.strip())
    except ValueError:
        return None
    return when if when.tzinfo is not None else when.astimezone()


def time_text(text):
    """A time as the runner writes it, shown as e.g. "1 Dec 2026, 15:30"; the text as it is
    when it is not a time."""
    when = _parse_time(text)
    if when is None:
        return str(text) if text else ""
    when = when.astimezone()
    return f"{when.day} {when:%b %Y, %H:%M}"


def duration_text(seconds):
    """A length of time as the runner writes it, e.g. "4 s", "3 min 20 s", "2 h 5 min"."""
    seconds = int(round(max(0.0, float(seconds))))
    if seconds < 60:
        return f"{seconds} s"
    minutes, seconds = divmod(seconds, 60)
    if minutes < 60:
        return f"{minutes} min {seconds} s"
    hours, minutes = divmod(minutes, 60)
    return f"{hours} h {minutes} min"


def _limit_text(seconds):
    if seconds >= 60 and seconds % 60 == 0:
        minutes = int(seconds // 60)
        return "a minute" if minutes == 1 else f"{minutes} minutes"
    return f"{seconds:g} seconds"


def _file_age_s(path):
    try:
        return datetime.now().timestamp() - Path(path).stat().st_mtime
    except OSError:
        return None


# ---------------------------------------------------------------------------
# Is this a run folder?
# ---------------------------------------------------------------------------


def is_run_folder(folder):
    """True when the folder holds at least one of the files a run makes (`run_info.yaml`,
    `run_config.yaml`, `progress.json`, `images.csv`) or a `per_image` folder."""
    folder = Path(folder)
    try:
        if not folder.is_dir():
            return False
        return (any((folder / name).is_file() for name in RUN_FOLDER_MARKS)
                or (folder / outputs.PER_IMAGE_FOLDER_NAME).is_dir())
    except OSError:
        return False


RUN_FOLDERS_INSIDE = "This folder holds {n} run folders, for example `{first}`: choose one of them."
ONE_RUN_FOLDER_INSIDE = "This folder holds the run folder `{first}`: choose that one."
MAX_FOLDERS_LOOKED_AT = 500


def run_folders_inside(folder, limit=MAX_FOLDERS_LOOKED_AT):
    """The run folders directly inside `folder` (such as a `bigfish_results` folder), newest
    name first; at most `limit` subfolders are looked at."""
    found = []
    try:
        for index, path in enumerate(Path(folder).iterdir()):
            if index >= limit:
                break
            if not path.name.startswith(".") and is_run_folder(path):
                found.append(path)
    except OSError:
        return []
    return sorted(found, key=lambda path: path.name, reverse=True)


def check_run_folder(text):
    """Check that typed text names a run folder. Returns `app_tools.PathCheck`: the folder,
    and what is wrong with it as a plain sentence (None when it is a run folder). A folder
    that holds run folders says so."""
    found = app_tools.with_next_step(app_tools.check_folder(text))
    if not found.ok:
        return found
    if not is_run_folder(found.path):
        problem = NOT_A_RUN_FOLDER.format(folder=found.path)
        inside = run_folders_inside(found.path)
        if inside:
            sentence = ONE_RUN_FOLDER_INSIDE if len(inside) == 1 else RUN_FOLDERS_INSIDE
            problem += " " + sentence.format(n=len(inside), first=inside[0].name)
        return app_tools.PathCheck(found.path, problem)
    return found


def table_key(folder):
    """A value that changes when the run's tables change: the times `images.csv`, `per_image/`
    and `progress.json` were last changed."""
    folder = Path(folder)
    key = [str(folder)]
    for path in (folder / "images.csv", folder / outputs.PER_IMAGE_FOLDER_NAME, folder / batch.PROGRESS_NAME):
        try:
            key.append(path.stat().st_mtime_ns)
        except OSError:
            key.append(None)
    return tuple(key)


# ---------------------------------------------------------------------------
# The run at a glance
# ---------------------------------------------------------------------------


@dataclass
class RunSummary:
    """How a run stands, read from its files as they are.

    state: FINISHED, CANCELLED, STOPPED or RUNNING.
    message: the runner's own sentence on how the run ended (or why it is shown as stopped);
        None while it is running.
    name: the run name of its settings, or the folder name.
    started, ended: times as text ("" when not known; ended is "" while running).
    duration: how long it took (or has taken so far), as text.
    n_images: the images of the run; None when not known.
    n_finished: the images finished (their files are all in `per_image/`).
    channels: counts of channels "done", "failed" and "skipped".
    in_progress: names of the images being processed (running runs only).
    combined: True when `images.csv` was written (the run reached its end).
    """

    folder: Path
    state: str
    message: str | None
    name: str
    started: str = ""
    ended: str = ""
    duration: str = ""
    n_images: int | None = None
    n_finished: int = 0
    channels: dict = field(default_factory=lambda: {"done": 0, "failed": 0, "skipped": 0})
    in_progress: list = field(default_factory=list)
    combined: bool = False

    @property
    def state_words(self):
        return STATE_WORDS.get(self.state, self.state)


def _settings_data(folder):
    return _read_yaml(Path(folder) / outputs.RUN_CONFIG_NAME) or {}


def _listed_images(folder):
    """The output names of the run's images, in run order, from `run_config.yaml`."""
    data = _settings_data(folder)
    listed = ((data.get("resolved") or {}).get("images")) or []
    source = ((data.get("run") or {}).get("input") or {}).get("source", "local")
    if source == "omero":
        return [str(name) for name in listed]
    return [io.output_name(str(name)) for name in listed]


def _finished_images(folder):
    """Output names of the images whose `_images.csv` is in `per_image/` (all their files are there)."""
    per_image = Path(folder) / outputs.PER_IMAGE_FOLDER_NAME
    suffix = "_images.csv"
    try:
        names = [path.name[:-len(suffix)] for path in per_image.iterdir()
                 if path.name.endswith(suffix) and path.is_file()]
    except OSError:
        return []
    order = {name: index for index, name in enumerate(_listed_images(folder))}
    return sorted(names, key=lambda name: (order.get(name, len(order)), name))


def run_summary(folder, stale_after_s=STALE_AFTER_S):
    """How the run in `folder` stands, as a RunSummary, from `progress.json` and
    `run_info.yaml` as they are. A run whose `progress.json` says it is running but has not
    been written for `stale_after_s` seconds is shown as stopped."""
    folder = Path(folder)
    progress = _read_json(folder / batch.PROGRESS_NAME)
    info = _read_yaml(folder / outputs.RUN_INFO_NAME) or {}
    settings = _settings_data(folder)
    name = str((settings.get("run") or {}).get("name") or folder.name)
    combined = (folder / "images.csv").is_file()
    status = progress.get("status") if progress else None
    info_status = info.get("status")

    if status in (FINISHED, CANCELLED, STOPPED):
        state, message = status, str(progress.get("message") or info.get("message") or "")
    elif info_status in (FINISHED, CANCELLED, STOPPED):
        state, message = info_status, str(info.get("message") or "")
    else:
        # The run says it has not ended: it is going on, or its program was ended.
        watched = folder / batch.PROGRESS_NAME if progress else folder / outputs.RUN_INFO_NAME
        age = _file_age_s(watched)
        if age is not None and age <= stale_after_s:
            state, message = RUNNING, None
        elif progress:
            state = STOPPED
            message = runs.NOT_UPDATED_MESSAGE.format(limit=_limit_text(stale_after_s))
        else:
            state, message = STOPPED, NOT_ENDED_STOPPED

    finished = _finished_images(folder)
    summary = RunSummary(folder=folder, state=state, message=message, name=name, combined=combined)
    started = (progress or {}).get("started") or info.get("started")
    summary.started = time_text(started)
    if state == RUNNING:
        begun = _parse_time(started)
        if begun is not None:
            summary.duration = duration_text((datetime.now().astimezone() - begun).total_seconds())
        summary.in_progress = list((progress or {}).get("in_progress") or [])
    else:
        ended = info.get("ended")
        if ended and ended != batch.NOT_ENDED:
            summary.ended = time_text(ended)
            summary.duration = str(info.get("duration") or "")
        elif progress and progress.get("updated"):
            summary.ended = time_text(progress["updated"])
            begun, last = _parse_time(started), _parse_time(progress["updated"])
            if begun is not None and last is not None:
                summary.duration = duration_text((last - begun).total_seconds())

    listed = _listed_images(folder)
    if progress and isinstance(progress.get("n_images"), int):
        summary.n_images = progress["n_images"]
    elif listed:
        summary.n_images = len(listed)
    summary.n_finished = len(finished)
    counts = (progress or {}).get("channels")
    if isinstance(counts, dict):
        summary.channels = {key: int(counts.get(key, 0) or 0) for key in ("done", "failed", "skipped")}
    else:
        table = images_table(folder)
        summary.channels = {key: int((table["status"] == key).sum()) if "status" in table else 0
                            for key in ("done", "failed", "skipped")}
    return summary


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------


# Columns that hold names: read as text, so that an image named `001` stays `001`.
NAME_COLUMNS = {"image": str, "channel_name": str}


def _read_csv(path):
    try:
        return pd.read_csv(path, keep_default_na=False, na_values=[""], dtype=NAME_COLUMNS)
    except (OSError, ValueError, pd.errors.ParserError):
        return None


def images_table(folder):
    """The summary table of the run (one row for each image and channel): `images.csv`, or for a
    run that did not reach its end, the `_images.csv` files of the images finished, joined in run
    order. An empty table with the usual columns when there is none."""
    folder = Path(folder)
    combined = folder / "images.csv"
    if combined.is_file():
        table = _read_csv(combined)
        if table is not None:
            return table
    parts = [_read_csv(outputs.per_image_path(folder, name, "images")) for name in _finished_images(folder)]
    parts = [part for part in parts if part is not None and len(part.columns)]
    if not parts:
        return pd.DataFrame(columns=outputs.IMAGE_COLUMNS)
    return pd.concat(parts, ignore_index=True)


def images_table_from_combined(folder):
    """True when `images_table` comes from `images.csv` rather than from `per_image/`."""
    return (Path(folder) / "images.csv").is_file()


def filter_status(table, statuses):
    """The rows of the images table whose status is one of `statuses` (all when empty)."""
    if not statuses or "status" not in table:
        return table
    return table[table["status"].isin(list(statuses))].reset_index(drop=True)


def image_names(table):
    """The images of a table, in the order they first appear."""
    if "image" not in table:
        return []
    return list(dict.fromkeys(str(name) for name in table["image"]))


def failed_rows(table):
    """Image, channel and reason of each failed row."""
    if "status" not in table:
        return pd.DataFrame(columns=["image", "channel", "reason"])
    rows = table[table["status"] == "failed"]
    return rows[[name for name in ("image", "channel", "channel_name", "reason") if name in rows]].reset_index(
        drop=True)


def table_page(table, page, rows=TABLE_PAGE_ROWS):
    """One page of a long table: (rows of page `page`, counted from 1, number of pages)."""
    n_pages = max(1, -(-len(table) // rows))
    page = min(max(1, int(page)), n_pages)
    return table.iloc[(page - 1) * rows: page * rows], n_pages


# ---------------------------------------------------------------------------
# Files to download
# ---------------------------------------------------------------------------


@dataclass
class RunFile:
    """A file of the run folder that can be downloaded."""

    label: str
    path: Path
    size: int

    @property
    def name(self):
        return self.path.name

    @property
    def size_text(self):
        return size_text(self.size)

    def read(self):
        """The contents, read only when asked for (a table can be large)."""
        return self.path.read_bytes()


def size_text(n_bytes):
    """A file size in words, e.g. "12 KB", "3.4 MB"."""
    n_bytes = float(n_bytes)
    for unit in ("bytes", "KB", "MB", "GB"):
        if n_bytes < 1000 or unit == "GB":
            if unit == "bytes":
                return f"{int(n_bytes)} bytes"
            return f"{n_bytes:.1f} {unit}" if n_bytes < 10 else f"{n_bytes:.0f} {unit}"
        n_bytes /= 1000
    return f"{n_bytes:.1f} GB"


def _run_file(label, path):
    path = Path(path)
    try:
        if path.is_file():
            return RunFile(label, path, path.stat().st_size)
    except OSError:
        pass
    return None


RUN_FILE_LABELS = (
    ("images.csv", "Summary of each image and channel"),
    ("spots.csv", "Spots"),
    ("clusters.csv", "Clusters"),
    ("cells.csv", "Cells"),
    (outputs.CALIBRATION_NAME, "Calibrated thresholds"),
    (outputs.RUN_CONFIG_NAME, "Settings file of the run"),
    (outputs.RUN_INFO_NAME, "Run record"),
    (batch.LOG_NAME, "Log"),
)


def run_files(folder):
    """The files of the run folder that exist, among the combined tables, the calibration
    table, the settings file of the run, the run record and the log, as RunFile."""
    found = [_run_file(label, Path(folder) / name) for name, label in RUN_FILE_LABELS]
    return [item for item in found if item is not None]


# ---------------------------------------------------------------------------
# Run details and the log
# ---------------------------------------------------------------------------


# The code version is the short name GitHub gives to each saved state of the code.
CODE_VERSION_WORDS = "Exact code version"
DETAIL_WORDS = (
    ("settings_file", "Settings file used"),
    ("command", "Command"),
    ("started_in_folder", "Started in folder"),
    ("pipeline_version", "Pipeline version"),
    ("git_commit", CODE_VERSION_WORDS),
    ("python_version", "Python"),
    ("operating_system", "Operating system"),
    ("processor_cores", "Processor cores"),
    ("computer_memory", "Memory of the computer"),
    ("cellpose_device", "Cellpose ran on"),
    ("workers", "Images processed at the same time (workers)"),
    ("workers_reason", "Why that number"),
    ("worker_restarts", "Worker restarts"),
    ("random_seed", "Random seed"),
    ("calibrated_thresholds", "Calibrated thresholds"),
    ("omero_server", "OMERO server"),
)
DEVICE_WORDS = {"cuda": "NVIDIA graphics card (cuda)", "mps": "Apple graphics (mps)", "cpu": "Processor (cpu)"}


def _plain_value(value):
    if isinstance(value, dict):
        return "; ".join(f"{key}: {_plain_value(item)}" for key, item in value.items())
    if isinstance(value, list):
        return "; ".join(_plain_value(item) for item in value) or "none"
    return "" if value is None else str(value)


def run_details(folder):
    """The run record (`run_info.yaml`) in plain words: a list of (what, value), and the
    versions of the packages as a list of (package, version). Both empty when there is no
    readable record."""
    info = _read_yaml(Path(folder) / outputs.RUN_INFO_NAME)
    if not info:
        return [], []
    details = []
    for key, words in DETAIL_WORDS:
        if key not in info:
            continue
        value = info[key]
        if key == "cellpose_device":
            value = DEVICE_WORDS.get(value, value)
        details.append((words, _plain_value(value)))
    files = info.get("files_read")
    if isinstance(files, list):
        for record in files:
            if isinstance(record, dict):
                details.append((f"File read ({record.get('kind', 'file')})",
                                f"{record.get('path', '')} ({time_text(record.get('last_changed', ''))})"))
    versions = info.get("package_versions") or {}
    return details, [(str(name), str(version)) for name, version in versions.items()]


def log_tail(folder, n_lines=LOG_TAIL_LINES):
    """The last lines of `run.log`, as one text, without the details Python gives of a
    problem (`runs.without_error_details`); "" when there is no log."""
    path = Path(folder) / batch.LOG_NAME
    try:
        with open(path, "rb") as file:
            file.seek(0, os.SEEK_END)
            size = file.tell()
            file.seek(max(0, size - LOG_TAIL_BYTES))
            data = file.read()
    except OSError:
        return ""
    lines = data.decode("utf-8", errors="replace").splitlines()
    if size > LOG_TAIL_BYTES:
        lines = lines[1:]  # the first line read may be cut
    return "\n".join(runs.without_error_details(lines)[-n_lines:])


# ---------------------------------------------------------------------------
# One image
# ---------------------------------------------------------------------------


@dataclass
class QcPicture:
    """One QC file of an image: what it is, its path, and when it is missing, why (a plain sentence)."""

    kind: str
    channel: int | None
    path: Path
    exists: bool
    why_missing: str | None = None
    setting_off: bool = False

    @property
    def words(self):
        return QC_WORDS[self.kind]


def _outputs_settings(folder):
    data = _settings_data(folder)
    return (data.get("outputs") or {}), (data.get("segmentation") or {}), (data.get("channels") or [])


def _setting_off(kind):
    shown, written = QC_SETTING[kind]
    return (f"Not saved: “{shown}” was off in the settings of this run (`{written}` in the settings file). "
            "Switch it on to save it in later runs.")


def qc_pictures(folder, image, rows=None):
    """The QC files of one image, as QcPicture: for each of its channels the elbow plot, the
    detection plot, the reference spot and the final picture (as the run saved it, PNG or
    interactive page), then the Cellpose figure of the image when the run used Cellpose.
    Missing files say why: the setting that saves them was off, or the channel did not finish.

    rows: the image's rows of the images table (read from `per_image/` when not given).
    """
    folder = Path(folder)
    if rows is None:
        rows = image_tables(folder, image).get("images")
    out, seg, channel_settings = _outputs_settings(folder)
    qc_set = out.get("qc") or {}
    settings_by_index = {item.get("index"): item for item in channel_settings if isinstance(item, dict)}
    pictures = []
    records = [] if rows is None else rows.to_dict("records")
    final = qc_set.get("final", "png")
    for row in records:
        channel = int(row["channel"])
        status = str(row.get("status") or "")
        warnings = str(row.get("warnings") or "") if not pd.isna(row.get("warnings")) else ""
        reason = str(row.get("reason") or "") if not pd.isna(row.get("reason")) else ""
        channel_set = settings_by_index.get(channel, {})
        kinds = ["elbow", "detection", "reference_spot"]
        kinds.append("final_html" if final == "html" else "final_png")
        for kind in kinds:
            path = {
                "elbow": qc.elbow_path, "detection": qc.detection_path,
                "reference_spot": qc.reference_spot_path, "final_png": qc.final_png_path,
                "final_html": qc.final_html_path,
            }[kind](folder, image, channel)
            exists = path.is_file()
            why = None
            if not exists:
                switch = {"elbow": "elbow_plot", "detection": "detection",
                          "reference_spot": "reference_spot"}.get(kind)
                if (switch and qc_set.get(switch) is False) or (kind.startswith("final") and final == "none"):
                    why = _setting_off(kind)
                elif status != "done":
                    why = f"Not saved: this channel {'failed' if status == 'failed' else 'was skipped'}"
                    why += f" ({reason})." if reason else "."
                elif kind == "reference_spot" and not (channel_set.get("decomposition") or {}).get("enabled", True):
                    why = "Not saved: decomposition of dense regions was off for this channel, so there is no reference spot."
                elif kind == "elbow" and batch.NO_ELBOW_PLOT_WARNING in warnings:
                    why = "Not saved: too few candidate spots in this channel to draw one."
                elif kind == "reference_spot":
                    why = "Not saved: decomposition was skipped for this channel (see the warnings of its row)."
                else:
                    why = "Not saved: see the warnings of this channel's row and the log."
            off = not exists and why == _setting_off(kind)
            pictures.append(QcPicture(kind, channel, path, exists, why, off))
    if seg.get("enabled") and seg.get("source", "cellpose") == "cellpose":
        path = qc.cellpose_qc_path(folder, image)
        exists = path.is_file()
        why = None
        if not exists:
            why = _setting_off("cellpose") if qc_set.get("cellpose") is False else (
                "Not saved: the cells of this image were not found (see the log).")
        pictures.append(QcPicture("cellpose", None, path, exists, why, why == _setting_off("cellpose")))
    return pictures


SCREEN_PICTURE_SIDE = 1600


def picture_bytes(path, max_side=SCREEN_PICTURE_SIDE):
    """A saved picture (PNG) as PNG bytes at most `max_side` pixels on its longer side, for the
    screen; the file itself is not changed."""
    from io import BytesIO

    from PIL import Image

    with Image.open(path) as picture:
        picture.load()
        if max(picture.size) > max_side:
            picture.thumbnail((max_side, max_side))
        buffer = BytesIO()
        picture.save(buffer, format="PNG")
    return buffer.getvalue()


def reference_spot_figure(path, image, channel, channel_name=None):
    """The reference spot the run saved (a small TIFF), drawn plane by plane."""
    import tifffile

    return qc.draw_reference_spot(tifffile.imread(path), image, channel, channel_name)


def settings_off_text(pictures):
    """One sentence naming the pictures not saved because their setting was off, or None."""
    off = {}
    for item in pictures:
        if item.setting_off:
            off.setdefault(QC_SETTING[item.kind], None)
    if not off:
        return None
    names = ", ".join(f"“{shown}” (`{written}`)" for shown, written in off)
    return (f"Not saved in this run, because they were off in its settings: {names}. "
            "Switch them on under “7. What is saved” in the sidebar of the Optimise page, or in the settings file, "
            "to save them in later runs.")


def image_tables(folder, image):
    """The tables of one image from `per_image/`: a dict of kind ("images", "spots", "clusters",
    "cells") to table, for the files that exist. The combined tables are never read."""
    found = {}
    for kind in outputs.TABLE_KINDS:
        path = outputs.per_image_path(folder, image, kind)
        if path.is_file():
            table = _read_csv(path)
            if table is not None:
                found[kind] = table
    return found


def image_files(folder, image):
    """The files of one image that can be downloaded, as RunFile: its tables, its QC files, its
    label image and its `.npz` files."""
    folder = Path(folder)
    found = []
    for kind in outputs.TABLE_KINDS:
        item = _run_file(f"Table: {kind}", outputs.per_image_path(folder, image, kind))
        if item is not None:
            found.append(item)
    try:
        qc_files = sorted((folder / outputs.QC_FOLDER_NAME).glob(f"{_glob_safe(image)}_*"))
    except OSError:
        qc_files = []
    for path in qc_files:
        if path.suffix == outputs.TEMPORARY_SUFFIX or not _belongs_to(path.name, image):
            continue
        item = _run_file("Picture", path)
        if item is not None:
            found.append(item)
    label = label_file_in_run(folder, image)
    if label is not None:
        found.append(_run_file("Label image of the cells", label))
    try:
        npz_files = sorted((folder / outputs.NPZ_FOLDER_NAME).glob(f"{_glob_safe(image)}_ch*.npz"))
    except OSError:
        npz_files = []
    for path in npz_files:
        item = _run_file("Positions (.npz)", path)
        if item is not None:
            found.append(item)
    return [item for item in found if item is not None]


def _glob_safe(name):
    return "".join(f"[{c}]" if c in "*?[]" else c for c in name)


def _belongs_to(file_name, image):
    """True when a QC file name is the image's own (`<image>_ch2_...` or `<image>_cellpose_qc.png`),
    and not that of another image whose name starts with this one."""
    rest = file_name[len(image):]
    return rest.startswith("_ch") or rest.startswith(qc.CELLPOSE_QC_SUFFIX)


def label_file_in_run(folder, image):
    """The label image the run saved for this image (`labels/<image>_seglabels.tif`), or None."""
    path = segmentation.label_file_path(Path(folder) / batch.LABEL_FOLDER_NAME, image)
    return path if path.is_file() else None


# ---------------------------------------------------------------------------
# The interactive final view, built again from the tables
# ---------------------------------------------------------------------------


@dataclass
class ImageSource:
    """Where the run read an image, and whether it can be read there now.

    path: the image file (local runs), or None.
    omero_id: the OMERO image ID (OMERO runs), or None.
    problem: why the image cannot be read now, as a plain sentence; None when it can.
    """

    path: Path | None
    omero_id: int | None
    problem: str | None

    @property
    def readable(self):
        return self.problem is None


def _run_config(folder):
    """The settings of the run (`run_config.yaml`) as a Config, or None when it cannot be read."""
    from bigfish_pypeline.config import load_config
    try:
        return load_config(Path(folder) / outputs.RUN_CONFIG_NAME)
    except Exception:
        return None


def image_source(folder, image):
    """Where the run read `image` (its output name), from the run's settings file."""
    folder = Path(folder)
    config = _run_config(folder)
    if config is None:
        return ImageSource(None, None, f"The settings file of the run ({outputs.RUN_CONFIG_NAME}) cannot be read, "
                                       "so where the image was is not known.")
    if config.run.input.source == "omero":
        image_id = None
        head = str(image).split("_", 1)[0]
        if head.isdigit():
            image_id = int(head)
        return ImageSource(None, image_id, OMERO_NOT_YET)
    listed = config.resolved.images if config.resolved is not None else []
    matches = [name for name in listed if io.output_name(name) == image]
    input_folder = config.full_input_folder()
    if not matches or input_folder is None:
        return ImageSource(None, None, f"The image `{image}` is not in the list of images of the run's settings file.")
    path = input_folder / matches[0]
    if not path.is_file():
        return ImageSource(path, None, (
            f"The image is no longer at {path}, where the run read it (it may have been moved, renamed or "
            "deleted, or the drive is not connected), so the interactive picture cannot be built. "
            "The pictures the run saved are not affected."))
    return ImageSource(path, None, None)


def _labels_for(config, folder, image, shape_yx):
    """The label image the run used for this image, and a plain note when the cells cannot
    be drawn; (None, None) when the run had no cells."""
    if not config.segmentation.enabled:
        return None, None
    in_run = label_file_in_run(folder, image)
    if in_run is not None:
        label_folder = in_run.parent
    elif config.segmentation.source == "label_files" and config.full_label_folder() is not None:
        label_folder = config.full_label_folder()
    else:
        return None, ("The cells are not drawn: the run did not keep the label image of this image "
                      "(“Label image of the cells”, `outputs.label_images`, was off).")
    try:
        return segmentation.read_label_file(label_folder, image, shape_yx), None
    except segmentation.LabelFileError as error:
        return None, f"The cells are not drawn: {error}"


def final_view(folder, image, channel):
    """Build the interactive final picture of one image and channel from the run's tables, its
    label image and the image itself, read again where the run read it.

    Returns (figure, notes): a plotly figure, and plain sentences on what could not be drawn.
    Raises ValueError with a plain sentence when the image cannot be read (see `image_source`).
    """
    folder = Path(folder)
    source = image_source(folder, image)
    if not source.readable:
        raise ValueError(source.problem)
    config = _run_config(folder)
    channel = int(channel)
    try:
        settings = config.channel(channel)
    except Exception:
        settings = None
    tables = image_tables(folder, image)

    def rows_of(kind):
        table = tables.get(kind)
        if table is None or "channel" not in table:
            return None
        return table[table["channel"] == channel].reset_index(drop=True)

    spots = rows_of("spots")
    clusters = rows_of("clusters")
    if settings is not None and not settings.clusters.enabled:
        clusters = None
    cells = rows_of("cells")
    with app_tools.image_read_lock:
        picture = io.read_channel(source.path, config.image.axes, channel)
    picture = qc.project_for_detection(picture)
    notes = []
    labels, note = _labels_for(config, folder, image, picture.shape)
    if note:
        notes.append(note)
    name = settings.name if settings is not None else None
    figure = qc.draw_final_html(picture, spots, clusters, cells, labels, image, channel, channel_name=name)
    figure.update_layout(height=qc.LOG_VIEW_HEIGHT_PX)
    return figure, notes


# ---------------------------------------------------------------------------
# Runs started from the app
# ---------------------------------------------------------------------------


@dataclass
class RecentChoice:
    """One run started from the app, as the Results page lists it."""

    label: str
    folder: Path | None
    usable: bool
    note: str | None


def recent_choices(home=None):
    """The runs started from the app (`runs.recent_runs`), newest first, as RecentChoice: a label
    with the run name, when it started and its folder; a run whose folder is gone, or not yet
    made, cannot be chosen and says why."""
    choices = []
    for run in runs.recent_runs(home):
        when = time_text(run.started)
        if run.run_folder is None:
            label = f"{run.name} – {when} – no run folder yet"
            choices.append(RecentChoice(label, None, False, "This run has no run folder yet, or it ended before it "
                                                             "started (see the Batch page)."))
        elif run.run_folder_missing:
            label = f"{run.name} – {when} – folder no longer there"
            choices.append(RecentChoice(label, run.run_folder, False,
                                        f"The run folder {run.run_folder} is no longer there."))
        else:
            label = f"{run.name} – {when} – {run.run_folder}"
            choices.append(RecentChoice(label, run.run_folder, True, None))
    return choices


# ---------------------------------------------------------------------------
# For the Help page
# ---------------------------------------------------------------------------


def versions():
    """The pipeline's version, the code version (git commit, when known), Python and the main
    packages, as the run record gives them: a list of (name, version)."""
    found = [("bigfish-pypeline", __version__)]
    commit = outputs.git_commit()
    if commit:
        found.append((CODE_VERSION_WORDS, commit))
    found.append(("Python", platform.python_version()))
    found += list(outputs.package_versions().items())
    return found


@dataclass
class DeviceReport:
    """The device Cellpose would use on this computer with `device: auto`."""

    device: str | None
    words: str
    report: str
    warnings: list


def cellpose_device(chooser=None):
    """Find the device Cellpose would use with `device: auto`, as a batch run does: an NVIDIA
    graphics card, then Apple graphics, then the processor, each after a quick test calculation.

    This loads PyTorch, which takes a few seconds the first time. While it runs, the thread
    variables (OMP_NUM_THREADS and the others) are set to the number of threads Cellpose may
    use, because PyTorch loaded while they are 1 stays on one thread.

    chooser: a stand-in for `segmentation.choose_device`, used by the tests.
    """
    chooser = chooser or segmentation.choose_device
    threads = str(batch.cellpose_threads(os.cpu_count()))
    old = {name: os.environ.get(name) for name in batch.THREAD_VARIABLES}
    for name in batch.THREAD_VARIABLES:
        os.environ[name] = threads
    try:
        device, report, warnings = chooser("auto")
    except Exception as error:
        return DeviceReport(None, "Not known", f"The device could not be found: {error}", [])
    finally:
        for name, value in old.items():
            if value is None:
                os.environ.pop(name, None)
            else:
                os.environ[name] = value
    return DeviceReport(device, DEVICE_WORDS.get(device, device), report, list(warnings))


def programs_folder():
    """The folder where the program keeps its own files (the list of runs started from the app)."""
    return runs.runs_home()


# The repository's front page, with its README (installation and the notebooks).
REPOSITORY_LINK = "https://github.com/JeffLeeLab/bigfish-pypeline"
