"""What the pages of the app need that is not screen: typed paths, the folder dialog,
pictures for display, the results of each step kept for a session, one-at-a-time reading
of image files, and the settings of the Optimise page.

Nothing here uses Streamlit, so each part can be tested without a browser.
"""

import dataclasses
import hashlib
import importlib.util
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
from pathlib import Path
from typing import NamedTuple

import numpy as np

from bigfish_pypeline import config as config_module
from bigfish_pypeline import folder_dialog, qc

# ---------------------------------------------------------------------------
# A typed path
# ---------------------------------------------------------------------------

_QUOTES = "\"'“”‘’"


def typed_path(text):
    """The path in text typed or pasted by a user, or None when there is none.

    Spaces and a pair of quotes around the path are removed (Windows adds quotes to a path it
    copies), and `~` at its start stands for the home folder. Spaces, accents and other
    characters inside the path are kept as they are, and so are the spaces at its end when a
    file or folder of that name exists (a name may end in a space).
    """
    if text is None:
        return None
    if isinstance(text, os.PathLike):
        text = os.fspath(text)
    with_end_spaces = text.lstrip()
    if with_end_spaces != with_end_spaces.rstrip():
        path = _home_expanded(Path(with_end_spaces))
        if _exists(path, Path.exists):
            return path
    text = text.strip()
    while len(text) >= 2 and text[0] in _QUOTES and text[-1] in _QUOTES:
        text = text[1:-1].strip()
    if not text:
        return None
    return _home_expanded(Path(text))


def _home_expanded(path):
    try:
        return path.expanduser()
    except RuntimeError:  # no home folder is known for `~name`
        return path


class PathCheck(NamedTuple):
    """The path made from typed text, and what is wrong with it: a plain sentence, or None."""

    path: Path | None
    problem: str | None

    @property
    def ok(self):
        return self.problem is None


def _exists(path, test):
    try:
        return test(path)
    except (OSError, ValueError):  # a name that is too long or cannot be a name
        return False


def check_folder(text):
    """Check that typed text names a folder that exists. `PathCheck.problem` says what is
    wrong, naming the path; empty text is "No folder given." and nothing else."""
    path = typed_path(text)
    if path is None:
        return PathCheck(None, "No folder given.")
    if _exists(path, Path.is_dir):
        return PathCheck(path, None)
    if _exists(path, Path.exists):
        return PathCheck(path, f"`{path}` is a file, not a folder.")
    return PathCheck(path, f"The folder `{path}` was not found.")


# What to do when a folder typed in a folder chooser is not found.
FOLDER_NEXT_STEP = "Check the path, or choose the folder with Browse."


def with_next_step(check):
    """`check` (a `PathCheck` of `check_folder`) with `FOLDER_NEXT_STEP` after a folder that was
    not found or is a file; as it is otherwise."""
    if check.ok or check.path is None:
        return check
    return PathCheck(check.path, f"{check.problem} {FOLDER_NEXT_STEP}")


def check_file(text):
    """Check that typed text names a file that exists, as `check_folder` does for a folder."""
    path = typed_path(text)
    if path is None:
        return PathCheck(None, "No file given.")
    if _exists(path, Path.is_file):
        return PathCheck(path, None)
    if _exists(path, Path.exists):
        return PathCheck(path, f"`{path}` is a folder, not a file.")
    return PathCheck(path, f"The file `{path}` was not found.")


# ---------------------------------------------------------------------------
# The folder dialog
# ---------------------------------------------------------------------------

POLL_SECONDS = 0.25
STOP_WAIT_SECONDS = 2


class FolderDialogResult(NamedTuple):
    """What the folder dialog gave.

    A folder was chosen: `folder` is it and `available` is True. The dialog was closed
    without a choice: `folder` is None and `available` is True. The dialog could not be used:
    `available` is False and `reason` says why in a plain sentence, so that a page can show a
    text box instead.
    """

    folder: Path | None
    available: bool
    reason: str = ""

    @property
    def cancelled(self):
        return self.available and self.folder is None


def folder_dialog_available(platform=None):
    """Whether the folder dialog can be expected to open: on macOS, `osascript` is there;
    elsewhere `tkinter` is installed and, on Linux, there is a screen. Quick, and opens
    nothing; `choose_folder` still reports a dialog that fails to open."""
    platform = sys.platform if platform is None else platform
    if platform == "darwin":
        return shutil.which("osascript") is not None
    if folder_dialog.display_problem(platform) is not None:
        return False
    try:
        return importlib.util.find_spec("_tkinter") is not None and importlib.util.find_spec("tkinter") is not None
    except (ImportError, ValueError):
        return False


def _helper_command(start, platform=None):
    """The command of the helper process that shows the dialog: the system's own chooser on
    macOS, the `tkinter` dialog of `folder_dialog` elsewhere."""
    platform = sys.platform if platform is None else platform
    if platform == "darwin":
        return folder_dialog.mac_command(start)
    command = [sys.executable, "-X", "utf8", "-m", "bigfish_pypeline.folder_dialog"]
    if start is not None:
        command.append(str(start))
    return command


def _stop(process):
    """Make sure the helper process is gone and has been waited for."""
    if process.poll() is None:
        process.terminate()
        try:
            process.wait(STOP_WAIT_SECONDS)
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait()
    for stream in (process.stdout, process.stderr):
        if stream is not None:
            stream.close()


def _unavailable(reason):
    return FolderDialogResult(None, False, reason)


def choose_folder(start=None, timeout=None):
    """Open the system's folder dialog and return a `FolderDialogResult`.

    start: the folder the dialog opens in, when it exists; otherwise the home folder.
    timeout: seconds after which the dialog is closed and reported as not available; None
        waits for as long as the dialog stays open.

    The dialog runs in a helper process, which is stopped before this function returns, also
    when this function is interrupted (the interrupt then goes on as it came). Any failure
    to open the dialog is returned, never raised.
    """
    start = typed_path(start)
    if start is not None and not _exists(start, Path.is_dir):
        start = None
    try:
        process = subprocess.Popen(
            _helper_command(start),
            stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        )
    except (OSError, ValueError) as error:
        return _unavailable(f"The folder dialog could not be started: {error}")
    waited = 0.0
    try:
        # Short waits, so that an interrupt arrives between them and not after the dialog.
        while True:
            try:
                output, errors = process.communicate(timeout=POLL_SECONDS)
                break
            except subprocess.TimeoutExpired:
                waited += POLL_SECONDS
                if timeout is not None and waited >= timeout:
                    return _unavailable("The folder dialog did not answer in time.")
    finally:
        _stop(process)

    if process.returncode == folder_dialog.NOT_AVAILABLE:
        message = errors.decode("utf-8", "replace").strip().splitlines()
        return _unavailable(message[-1] if message else "The folder dialog is not available on this computer.")
    if process.returncode != 0:
        return _unavailable("The folder dialog stopped unexpectedly.")
    chosen = output.decode("utf-8", "replace").strip("\r\n")
    if not chosen:
        return FolderDialogResult(None, True)
    if len(chosen) > 1:
        chosen = chosen.rstrip("/")  # the macOS chooser ends a folder with a slash
    return FolderDialogResult(Path(chosen), True)


# ---------------------------------------------------------------------------
# In-app folder picker and recent folders
# ---------------------------------------------------------------------------

RECENT_FOLDERS_NAME = "recent_folders.json"
MAX_RECENT_FOLDERS = 8
FOLDER_COUNT_LIMIT = 200
_NATURAL_PART = re.compile(r"(\d+)")


class FolderEntry(NamedTuple):
    """One subfolder inside a browsed directory."""

    name: str
    path: Path
    image_count: int | None = None
    readable: bool = True


class FolderListing(NamedTuple):
    """Contents of a directory for the in-app folder picker."""

    folder: Path
    parent: Path | None
    subfolders: list[FolderEntry]
    image_count: int | None
    problem: str | None = None


def _natural_key(name: str):
    return [(0, int(part)) if part.isdigit() else (1, part.casefold()) for part in _NATURAL_PART.split(name)]


def _normalise_extensions(extension) -> tuple[str, ...]:
    if extension is None:
        return ()
    items = [extension] if isinstance(extension, str) else list(extension)
    cleaned = []
    for item in items:
        text = str(item).strip().lower()
        if text:
            cleaned.append(text if text.startswith(".") else f".{text}")
    return tuple(dict.fromkeys(cleaned))


def _matches_extension(name: str, extensions: tuple[str, ...]) -> bool:
    if not extensions:
        return False
    lowered = name.lower()
    return any(lowered.endswith(ext) for ext in extensions)


def _count_matching_files(folder: Path, extensions: tuple[str, ...]) -> int | None:
    try:
        count = 0
        with os.scandir(folder) as entries:
            for entry in entries:
                if entry.name.startswith("."):
                    continue
                try:
                    if entry.is_file(follow_symlinks=True) and _matches_extension(entry.name, extensions):
                        count += 1
                except OSError:
                    continue
        return count
    except OSError:
        return None


def list_subfolders(
    folder,
    extension=None,
    include_hidden: bool = False,
    count_limit: int = FOLDER_COUNT_LIMIT,
) -> FolderListing:
    """List subdirectories of `folder` naturally sorted, with optional matching image counts."""
    resolved = typed_path(folder)
    if resolved is None:
        resolved = Path.home()
    try:
        resolved = resolved.resolve()
    except OSError:
        pass
    parent = resolved.parent if resolved.parent != resolved else None
    extensions = _normalise_extensions(extension)
    try:
        with os.scandir(resolved) as entries:
            raw_entries = list(entries)
    except OSError as error:
        return FolderListing(resolved, parent, [], None, problem=f"Cannot open `{resolved}`: {error.strerror or error}.")

    image_count = 0 if extensions else None
    subdirs: list[tuple[str, Path]] = []
    for entry in raw_entries:
        name = entry.name
        if not include_hidden and name.startswith("."):
            continue
        try:
            if entry.is_dir(follow_symlinks=True):
                subdirs.append((name, Path(entry.path)))
            elif extensions and entry.is_file(follow_symlinks=True) and _matches_extension(name, extensions):
                image_count += 1
        except OSError:
            continue

    subdirs.sort(key=lambda item: _natural_key(item[0]))
    entries_out: list[FolderEntry] = []
    for index, (name, path) in enumerate(subdirs):
        if extensions and index < count_limit:
            sub_count = _count_matching_files(path, extensions)
            entries_out.append(FolderEntry(name, path, image_count=sub_count, readable=sub_count is not None))
        else:
            try:
                readable = os.access(path, os.R_OK | os.X_OK)
            except OSError:
                readable = False
            entries_out.append(FolderEntry(name, path, image_count=None, readable=readable))
    return FolderListing(resolved, parent, entries_out, image_count)


def folder_shortcuts(home=None, platform=None) -> list[tuple[str, Path]]:
    """Return existing standard directory shortcuts (Home, Desktop, Documents, Downloads, volumes)."""
    home_dir = Path(home).expanduser() if home is not None else Path.home()
    platform_name = sys.platform if platform is None else platform
    shortcuts: list[tuple[str, Path]] = []
    seen: set[Path] = set()

    def add(label: str, candidate: Path):
        if not _exists(candidate, Path.is_dir):
            return
        try:
            resolved = candidate.resolve()
        except OSError:
            resolved = candidate
        if resolved not in seen:
            seen.add(resolved)
            shortcuts.append((label, candidate))

    add("Home", home_dir)
    for name in ("Desktop", "Documents", "Downloads"):
        add(name, home_dir / name)

    if platform_name == "darwin":
        volumes = Path("/Volumes")
        if _exists(volumes, Path.is_dir):
            try:
                for entry in sorted(os.scandir(volumes), key=lambda item: _natural_key(item.name)):
                    if entry.name.startswith("."):
                        continue
                    candidate = Path(entry.path)
                    try:
                        if candidate.is_symlink() and candidate.resolve() == Path("/"):
                            continue
                    except OSError:
                        continue
                    add(entry.name, candidate)
            except OSError:
                pass
    elif platform_name == "win32":
        for letter in "CDEFGHIJKLMNOPQRSTUVWXYZ":
            drive = Path(f"{letter}:\\")
            if _exists(drive, Path.is_dir):
                add(f"{letter}:", drive)
    else:
        for base in (Path("/media") / home_dir.name, Path("/mnt")):
            if _exists(base, Path.is_dir):
                try:
                    for entry in sorted(os.scandir(base), key=lambda item: _natural_key(item.name)):
                        if not entry.name.startswith("."):
                            add(entry.name, Path(entry.path))
                except OSError:
                    pass
    return shortcuts


def _recent_folders_file(home=None) -> Path:
    from bigfish_pypeline import runs

    return runs.runs_home(home) / RECENT_FOLDERS_NAME


# The kinds of folder that keep their own list of recent folders.
RECENT_KINDS = ("images", "results", "runs", "settings", "labels")
RECENT_LABEL_LIMIT = 48


def _check_kind(kind):
    if kind not in RECENT_KINDS:
        raise ValueError(f"Unknown kind of folder {kind!r}; use one of {', '.join(RECENT_KINDS)}.")
    return kind


def _read_recent_store(home=None) -> dict[str, list[str]]:
    """The lists kept in the recent-folders file, by kind. A file holding one plain list (as
    written by earlier versions) gives that list as the image folders. A missing or damaged
    file gives no lists."""
    store_file = _recent_folders_file(home)
    try:
        if not store_file.is_file():
            return {}
        raw = json.loads(store_file.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    if isinstance(raw, list):
        raw = {"images": raw}
    if not isinstance(raw, dict):
        return {}
    store = {}
    for kind, items in raw.items():
        if kind in RECENT_KINDS and isinstance(items, list):
            store[kind] = [item for item in items if isinstance(item, str) and item.strip()]
    return store


def recent_folders(home=None, existing_only: bool = True, kind: str = "images") -> list[Path]:
    """Return the folders recently chosen for this kind of folder, newest first, without
    creating the store folder. `kind` is one of `RECENT_KINDS`."""
    items = _read_recent_store(home).get(_check_kind(kind), [])
    found: list[Path] = []
    seen: set[str] = set()
    for item in items:
        path = Path(item)
        key = str(path)
        if key in seen:
            continue
        if existing_only and not _exists(path, Path.is_dir):
            continue
        seen.add(key)
        found.append(path)
    return found


def record_recent_folder(path, home=None, limit: int = MAX_RECENT_FOLDERS, kind: str = "images") -> list[Path]:
    """Persist `path` at the top of the recent folders of this kind (atomically, capped at
    `limit`). The lists of the other kinds are kept as they are."""
    _check_kind(kind)
    target = typed_path(path)
    if target is None or not _exists(target, Path.is_dir):
        return recent_folders(home=home, kind=kind)
    try:
        target = target.resolve()
    except OSError:
        pass
    store = _read_recent_store(home)
    existing = [Path(item) for item in store.get(kind, [])]
    updated = [target] + [item for item in dict.fromkeys(existing) if item != target]
    if limit >= 0:
        updated = updated[:limit]
    store[kind] = [str(item) for item in updated]
    store_file = _recent_folders_file(home)
    try:
        store_file.parent.mkdir(parents=True, exist_ok=True)
        payload = json.dumps(store, indent=2)
        with tempfile.NamedTemporaryFile(
            mode="w", encoding="utf-8", dir=store_file.parent, prefix=".recent_", suffix=".tmp", delete=False
        ) as handle:
            tmp_name = handle.name
            handle.write(payload)
        os.replace(tmp_name, store_file)
    except OSError:
        try:
            if "tmp_name" in locals() and os.path.exists(tmp_name):
                os.unlink(tmp_name)
        except OSError:
            pass
    return [item for item in updated if _exists(item, Path.is_dir)]


def recent_folder_label(path, limit: int = RECENT_LABEL_LIMIT, user_home=None) -> str:
    """The words on the button of a recent folder: its path, with the home folder written as
    `~`, such as `~/Documents/exp1/images`. A path longer than `limit` characters keeps its
    last folders and starts with `…`, such as `…/exp1/images`; the last folder is always kept."""
    path = Path(path)
    home_dir = Path(user_home) if user_home is not None else Path.home()
    try:
        inside_home = path.relative_to(home_dir).parts
    except ValueError:
        inside_home = None
    if inside_home is not None:
        start, parts = "~", list(inside_home)
        text = os.sep.join([start, *parts])
    else:
        start, parts = path.anchor, list(path.parts[1:] if path.anchor else path.parts)
        text = str(path)
    if len(text) <= limit or len(parts) <= 1:
        return text
    kept = [parts[-1]]
    for part in reversed(parts[:-1]):
        if len(os.sep.join(["…", part, *kept])) > limit:
            break
        kept.insert(0, part)
    return os.sep.join(["…", *kept])


# ---------------------------------------------------------------------------
# Pictures for display
# ---------------------------------------------------------------------------

DISPLAY_MAX_SIDE = 1024


class DisplayPicture(NamedTuple):
    """A picture ready to show, and by how much it was reduced.

    picture: 8-bit grey levels (y, x).
    factor: the side, in pixels of the full picture, of the square that one pixel of
        `picture` stands for; 1 when the picture was not reduced.
    """

    picture: np.ndarray
    factor: int


def picture_for_display(picture, max_side=DISPLAY_MAX_SIDE):
    """A 2D picture (y, x) made for the screen: reduced so that its longer side is at most
    `max_side` pixels, and stretched to 8-bit levels.

    Each square of pixels is shown as its brightest pixel, so single spots stay visible.
    The darkest level is the lowest value of the full picture and the brightest its 99.9th
    percentile, as in the other views of `qc`. The picture given is left as it is.
    """
    picture = qc.check_picture_2d(picture)
    low, high = qc.display_limits(picture)
    reduced, factor = qc.block_maximum(picture, max_side)
    levels = np.nan_to_num(np.asarray(reduced, dtype=np.float32), nan=low, posinf=high, neginf=low)
    stretched = np.clip((levels - low) / (high - low), 0, 1) * 255
    return DisplayPicture(np.rint(stretched).astype(np.uint8), factor)


def _check_factor(factor):
    if int(factor) != factor or factor < 1:
        raise ValueError("The factor of a reduction must be a whole number of at least 1.")
    return int(factor)


def full_position(position, factor, full_shape=None):
    """The position (y, x) in the full picture of a position (y, x) on its reduced picture.

    Positions are pixel numbers, counted from 0 at the first pixel, as in the views of `qc`.
    A pixel of the reduced picture is placed at the middle of the square it stands for, so
    that a click on a pixel gives the position of that square's centre. With `full_shape`
    (y, x) the result is kept inside the full picture, where the last square may be
    smaller than the others.
    """
    factor = _check_factor(factor)
    result = [float(value) * factor + (factor - 1) / 2 for value in position]
    if full_shape is not None:
        result = [min(max(value, 0.0), size - 1.0) for value, size in zip(result, full_shape)]
    return tuple(result)


def display_position(position, factor):
    """The position (y, x) on the reduced picture of a position (y, x) in the full picture;
    the other direction of `full_position`."""
    factor = _check_factor(factor)
    return tuple((float(value) - (factor - 1) / 2) / factor for value in position)


# ---------------------------------------------------------------------------
# The results of each step, kept for a session
# ---------------------------------------------------------------------------

# Each step with the steps whose results it is made from.
OPTIMISE_STEPS = {
    "image": (),
    "channel": ("image",),
    "background": ("channel",),
    "threshold": ("background",),
    "dense": ("threshold",),
    "clusters": ("dense",),
    "segmentation": ("image",),
    "assign": ("clusters", "segmentation"),
}
STEP_LABELS = {
    "image": "The image information",
    "channel": "The channel",
    "background": "Background and LoG filter",
    "threshold": "The threshold",
    "dense": "Dense regions and subpixel positions",
    "clusters": "Clusters and measurements",
    "segmentation": "Segmentation",
    "assign": "Cell assignment",
}


class EarlierStepNeeded(Exception):
    """A step was run before a step it is made from has a result for the settings now shown,
    with a plain one-sentence reason."""


def _plain(value):
    """A value of a setting as nested numbers, text, booleans, None and tagged lists, in an
    order that does not depend on how a dictionary or a set was written."""
    if value is None or isinstance(value, (bool, str)):
        return value
    if isinstance(value, os.PathLike):
        return os.fspath(value)
    if isinstance(value, np.generic):
        return _plain(value.item())
    if isinstance(value, int):
        return value
    if isinstance(value, float):
        if math.isfinite(value) and value == int(value):
            return int(value)  # 5 and 5.0 are one setting
        return value
    if isinstance(value, np.ndarray):
        return _plain(value.tolist())
    if isinstance(value, (list, tuple)):
        return {"list": [_plain(item) for item in value]}
    if isinstance(value, (set, frozenset)):
        return {"set": sorted(json.dumps(_plain(item)) for item in value)}
    if isinstance(value, dict):
        pairs = sorted((json.dumps(_plain(key)), _plain(item)) for key, item in value.items())
        return {"dict": pairs}
    if hasattr(value, "model_dump"):
        return _plain(value.model_dump())
    if dataclasses.is_dataclass(value) and not isinstance(value, type):
        return _plain(dataclasses.asdict(value))
    raise TypeError(
        f"A setting of type {type(value).__name__} cannot be used to tell whether a result is "
        "up to date; give numbers, text, True or False, None, lists, dictionaries or paths."
    )


def hash_settings(value):
    """A short text that is the same for equal settings and differs for different ones, whatever
    the order of the entries of a dictionary."""
    text = json.dumps(_plain(value), separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def file_identity(path):
    """The settings that stand for a file that may change: its path, its size and the time it was
    last modified. A file that is not there is given with no size and time."""
    path = Path(path).expanduser()
    try:
        info = path.stat()
    except OSError:
        return {"path": str(path), "size": None, "modified": None}
    return {"path": str(path), "size": info.st_size, "modified": info.st_mtime_ns}


class StepResults:
    """The result of each step of a page, kept while the settings it was made with are still
    the ones shown.

    store: a mapping that lives as long as the session (Streamlit's session state; a plain
        dictionary in tests). A new `StepResults` made from the same mapping sees the same results.
    steps: each step with the steps it depends on, as `OPTIMISE_STEPS`.
    labels: how each step is named in a message; defaults to `STEP_LABELS`.

    The key of a result is worked out from the settings of its step and the keys of the steps
    it depends on, so that a changed setting anywhere before a step makes its result out of
    date. The settings are given with every call, as a dictionary with the settings of each
    step (plain values: numbers, text, True or False, None, lists, dictionaries, paths); it
    must hold the settings of the step asked for and of every step before it.

    One result is kept for each step. A result found to be out of date is dropped at once,
    with the results that were made from it, so that the memory of large images is freed.
    """

    def __init__(self, store, steps=None, labels=None, name="step_results"):
        self._steps = {step: tuple(after) for step, after in (OPTIMISE_STEPS if steps is None else steps).items()}
        self._labels = STEP_LABELS if labels is None else labels
        for step, after in self._steps.items():
            for earlier in after:
                if earlier not in self._steps:
                    raise ValueError(f"Step `{step}` depends on `{earlier}`, which is not a step.")
        self._before = {}
        for step in self._steps:
            self._before[step] = self._ancestors(step, ())
        self._after = {
            step: [other for other in self._steps if step in self._before[other]]
            for step in self._steps
        }
        # Parents before children.
        self._order = sorted(self._steps, key=lambda step: len(self._before[step]))
        if name not in store:
            store[name] = {}
        self._held = store[name]

    def _ancestors(self, step, path):
        if step in path:
            raise ValueError(f"The steps depend on each other in a circle at `{step}`.")
        found = []
        for earlier in self._steps[step]:
            for item in (*self._ancestors(earlier, (*path, step)), earlier):
                if item not in found:
                    found.append(item)
        return found

    def _label(self, step):
        return self._labels.get(step, step)

    # Keys

    def _key(self, step, settings, memo):
        if step in memo:
            return memo[step]
        if step not in settings:
            raise ValueError(f"No settings were given for the step `{step}`.")
        memo[step] = hash_settings({
            "step": step,
            "settings": settings[step],
            "after": {earlier: self._key(earlier, settings, memo) for earlier in sorted(self._steps[step])},
        })
        return memo[step]

    def key(self, step, settings):
        """The key of the result of a step for these settings."""
        self._known(step)
        return self._key(step, settings, {})

    def _known(self, step):
        if step not in self._steps:
            raise ValueError(f"`{step}` is not a step.")

    # What is kept

    def _forget(self, step):
        """Drop the result of a step and the results made from it."""
        for gone in (step, *self._after[step]):
            self._held.pop(gone, None)

    def _forget_out_of_date(self, settings):
        """Drop every result that was made with other settings than these, wherever the
        settings are enough to tell. Returns the keys worked out."""
        memo = {}
        for step in self._order:
            if step not in self._held:
                continue
            try:
                current = self._key(step, settings, memo)
            except ValueError:
                continue
            if self._held[step][0] != current:
                self._forget(step)
        return memo

    def get(self, step, settings, default=None):
        """The result of a step when it was made with exactly these settings and those of the
        steps before it; otherwise `default`."""
        self._known(step)
        memo = self._forget_out_of_date(settings)
        self._key(step, settings, memo)  # asks for the settings the step needs
        return self._held[step][1] if step in self._held else default

    def has(self, step, settings):
        """Whether the result of a step is current."""
        self._known(step)
        self._key(step, settings, self._forget_out_of_date(settings))
        return step in self._held

    def put(self, step, settings, result):
        """Keep a result for a step, made with these settings, in place of the one held."""
        self._known(step)
        memo = self._forget_out_of_date(settings)
        key = self._key(step, settings, memo)
        if step in self._held and self._held[step][0] != key:
            self._forget(step)
        self._held[step] = (key, result)

    def inputs(self, step, settings):
        """The current results of the steps this step depends on, by step. Raises
        `EarlierStepNeeded` naming the first of them that has none."""
        self._known(step)
        memo = self._forget_out_of_date(settings)
        self._key(step, settings, memo)
        found = {}
        for earlier in self._steps[step]:
            if earlier not in self._held:
                raise EarlierStepNeeded(
                    f"{self._label(earlier)} has not been run with the settings now shown. "
                    "Run it first, then run this step."
                )
            found[earlier] = self._held[earlier][1]
        return found

    def run(self, step, settings, compute):
        """The current result of a step; when there is none, `compute()` is called, its result
        kept and returned. A `compute` that raises keeps nothing. The steps this one depends
        on must have current results (`EarlierStepNeeded` otherwise)."""
        self._known(step)
        memo = self._forget_out_of_date(settings)
        key = self._key(step, settings, memo)
        if step in self._held:
            return self._held[step][1]
        self.inputs(step, settings)
        result = compute()
        self._held[step] = (key, result)
        return result

    def current(self, settings):
        """The steps that hold a current result for these settings, in the order of the steps.
        A step whose settings, or those of a step before it, are not in `settings` is not named."""
        memo = self._forget_out_of_date(settings)
        return [step for step in self._steps if step in self._held and step in memo]

    def drop(self, step):
        """Drop the result of a step and of the steps made from it."""
        self._known(step)
        self._forget(step)

    def drop_all(self):
        """Drop every result, for instance before a batch needs the memory."""
        self._held.clear()


# ---------------------------------------------------------------------------
# Reading one image at a time
# ---------------------------------------------------------------------------

# Streamlit serves each browser tab from its own thread, and the check for damaged files in
# `io` is not made for use from several threads. A page holds this lock around every read of
# an image file: `with image_read_lock: io.read_channel(...)`. It can be taken again by the
# thread that holds it.
image_read_lock = threading.RLock()


# ---------------------------------------------------------------------------
# An image on OMERO
# ---------------------------------------------------------------------------

# Where the images of the Optimise and Batch pages come from (`run.input.source`).
LOCAL_SOURCE = "local"
OMERO_SOURCE = "omero"
INPUT_SOURCES = {LOCAL_SOURCE: "Local folder", OMERO_SOURCE: "OMERO"}

# The two ways of naming the OMERO images of a batch.
BY_DATASET = "dataset"
BY_IMAGES = "images"
OMERO_IMAGE_CHOICES = {BY_DATASET: "Dataset ID", BY_IMAGES: "Image IDs"}

# What the Batch page says while OMERO images wait for the log-in.
OMERO_LOGIN_NEEDED = "Log in to OMERO to check the images."

# What the pages say when results of OMERO images have nowhere to go.
OMERO_RESULTS_FOLDER_NEEDED = "Choose the folder for the results: images on OMERO have no folder of their own."


def results_folder_problem(config):
    """The sentence asking for the results folder when the images are on OMERO and none is
    given, or None. A local image has its own folder, where `bigfish_results` is made."""
    if config.run.input.source == OMERO_SOURCE and config.full_output_folder() is None:
        return OMERO_RESULTS_FOLDER_NEEDED
    return None


def omero_identity(host, port, image_id):
    """The settings that stand for an OMERO image, in place of a file's identity: the server,
    the port and the image ID."""
    return {"omero": {"host": str(host), "port": int(port), "image_id": int(image_id)}}


def is_omero_identity(identity):
    """Whether `identity` stands for an OMERO image (`omero_identity`) rather than a file."""
    return isinstance(identity, dict) and "omero" in identity


class OmeroImage:
    """An image on OMERO, read through the app's log-in (`omero_session`): what the Optimise
    page reads from it. It offers what the page's local image offers.

    login: the app's log-in. A connection that rejoined the session after a drop is handed to
        it, so that the log-in goes on with that one.
    image_id: the image ID (a whole number, or text such as "5806").
    info: the image information read before for this image, or None to read it when needed.

    Reads are made one at a time (`image_read_lock`). They raise `io.ImageReadError` when the
    image cannot be read and `io.OmeroSessionEnded` when the session has ended.
    """

    def __init__(self, login, image_id, info=None):
        from bigfish_pypeline import io

        self.login = login
        self.image_id = io._id_number(image_id)
        self.host = login.host
        self.port = int(login.port)
        self.username = login.username
        self.identity = omero_identity(self.host, self.port, self.image_id)
        self._info = info

    @property
    def name(self):
        """The output name, `<image ID>_<image name>`."""
        from bigfish_pypeline import io

        return io.omero_output_name(self.image_id, self.info().name)

    @property
    def path(self):
        """The output name in place of a file path, as `io.OmeroImageInfo.path`."""
        return Path(self.name)

    @property
    def label(self):
        """How the page names the image: its output name once its information has been read,
        otherwise `OMERO image <ID>`."""
        return f"OMERO image {self.image_id}" if self._info is None else self.name

    def _read(self, read):
        from bigfish_pypeline import io

        with image_read_lock:
            conn = self.login.conn
            try:
                key = io.session_key(conn)
            except ConnectionError:
                raise io.OmeroSessionEnded("The OMERO session has ended. Log in to OMERO again.") from None
            reader = io.OmeroImageReader(conn, self.image_id, self.host, self.port, key)
            try:
                return read(reader)
            finally:
                if reader.conn is not None and reader.conn is not conn:
                    self.login.use_connection(reader.conn)

    def info(self):
        """The image information (`io.OmeroImageInfo`), read from the server once."""
        if self._info is None:
            self._info = self._read(lambda reader: reader.info())
        return self._info

    def check(self, layout):
        """The checks a batch makes of the image before reading it, with this layout."""
        from bigfish_pypeline import batch

        self._info = self._read(lambda reader: reader.info())
        batch._check_omero_image(self._info, layout, ())

    def read_channel(self, layout, index):
        index = int(index)
        return self._read(lambda reader: reader.channels(layout, [index])[index])

    def calibration_images(self, filter_text):
        """The images a calibrated threshold is worked out on here: this image alone. A batch
        calibrates over its own images."""
        return [self.image_id]

    def saved_as(self):
        """What `batch.save_image_results` is given for this image."""
        return self.image_id

    def omero_conn(self):
        """The connection of the log-in, for `batch.calibrate_images` and `batch.save_image_results`."""
        return self.login.conn

    def batch_input(self, filter_text):
        """The images of a batch tuned on this image, as `config.batch_settings` takes them."""
        return {"image_ids": [self.image_id]}

    def input_settings(self):
        """`run.input` of the settings for this image: the server, port and user name of the log-in."""
        return {"source": OMERO_SOURCE, "omero": {"host": self.host, "port": self.port, "username": self.username}}


# ---------------------------------------------------------------------------
# A line drawn on the LoG picture
# ---------------------------------------------------------------------------

LINE_COLOUR = qc.PROFILE_LINE_COLOUR
LOG_VIEW_PAGE_HEIGHT_PX = 520
_LINE_TRACE = "line profile"


def selection_line(selection, shape):
    """The line (start, end) that a drag across the LoG picture draws, or None.

    selection: what the plotly picture gives back after a drag in its box mode: a mapping with
        "box", a list of boxes, each with "x" and "y" as [where the drag started, where it
        ended], in the positions of the full picture.
    shape: (y, x) of the full picture.

    The line runs from where the drag started to where it ended, each end taken to the
    nearest pixel and kept inside the picture. A drag that ends where it started (a click)
    gives None, as does a selection without a box.
    """
    boxes = (selection or {}).get("box") or []
    if not boxes:
        return None
    box = boxes[-1]
    xs, ys = box.get("x") or [], box.get("y") or []
    if len(xs) != 2 or len(ys) != 2:
        return None
    height, width = shape

    def pixel(value, size):
        return int(min(max(round(float(value)), 0), size - 1))

    start = (pixel(ys[0], height), pixel(xs[0], width))
    end = (pixel(ys[1], height), pixel(xs[1], width))
    if start == end:
        return None
    return start, end


def log_view_for_drawing(figure, height=LOG_VIEW_PAGE_HEIGHT_PX):
    """The LoG picture of `qc.draw_log_view`, set up for drawing a line on it by dragging: a
    drag draws a box (the line is its diagonal) and scrolling zooms. The title is left out, as
    the page says what the picture is. Changes `figure` and returns it."""
    figure.update_layout(
        title=dict(text=""),
        margin=dict(t=30),
        dragmode="select",
        height=height,
        newselection=dict(line=dict(width=1, dash="dot")),
        activeselection=dict(fillcolor="rgba(0, 0, 0, 0)", opacity=0.5),
    )
    return figure


def log_view_block(shape):
    """The side of the blocks of pixels that `qc.draw_log_view` shows as one square, for a
    picture of this shape (y, x); 1 when the picture is shown as it is."""
    return max(1, -(-max(shape) // qc.HTML_MAX_IMAGE_SIDE))


# The part of the picture shown around a line: a square this many times the line's length on
# a side, and at least this many pixels.
LINE_VIEW_TIMES = 3
LINE_VIEW_SMALLEST_PX = 40


def line_view(start, end, shape, times=LINE_VIEW_TIMES, smallest=LINE_VIEW_SMALLEST_PX):
    """The part of a picture to show around the line from `start` to `end` ((y, x) in pixels):
    a square around the middle of the line, `times` the length of the line on a side and at
    least `smallest` pixels, moved to lie inside the picture of this `shape` (y, x).

    Returns ((y_low, y_high), (x_low, x_high)) in the positions of the picture, where pixel 0
    reaches from -0.5 to 0.5. A side as long as the picture or longer gives the whole of that
    side.
    """
    (y0, x0), (y1, x1) = start, end
    side = max(times * float(np.hypot(y1 - y0, x1 - x0)), float(smallest))

    def bounds(middle, size):
        if side >= size:
            return -0.5, size - 0.5
        low = min(max(middle - side / 2, -0.5), size - 0.5 - side)
        return low, low + side

    return bounds((y0 + y1) / 2, shape[0]), bounds((x0 + x1) / 2, shape[1])


def draw_line(figure, start, end, shape=None, around_line=False):
    """The LoG picture with the line from `start` to `end` ((y, x) in pixels) drawn on it, in
    place of any line drawn before: a circle at the start and a cross at the end, as in
    `qc.plot_line_profile`. The line does not take the values shown under the pointer from
    the pixels under it. Changes `figure` and returns it.

    shape: (y, x) of the full picture. When given, the part of the picture shown is set too:
        the part around the line (`line_view`) with `around_line`, else the whole picture.
    """
    import plotly.graph_objects as go

    if shape is not None:
        height, width = shape
        (y_low, y_high), (x_low, x_high) = (
            line_view(start, end, shape) if around_line else ((-0.5, height - 0.5), (-0.5, width - 0.5))
        )
        figure.update_layout(xaxis_range=[x_low, x_high], yaxis_range=[y_high, y_low])

    figure.data = tuple(trace for trace in figure.data if trace.name != _LINE_TRACE)
    (y0, x0), (y1, x1) = start, end
    figure.add_trace(go.Scatter(
        x=[x0, x1], y=[y0, y1], name=_LINE_TRACE, mode="lines+markers", hoverinfo="skip", showlegend=False,
        line=dict(color=LINE_COLOUR, width=2),
        marker=dict(symbol=["circle-open", "x-thin-open"], size=12, color=LINE_COLOUR,
                    line=dict(width=2, color=LINE_COLOUR)),
    ))
    figure.update_layout(selections=[])
    return figure


def middle_line(shape):
    """A line across the middle of a picture of this shape (y, x), from a quarter to three
    quarters of its width: the line a profile starts with."""
    height, width = shape
    return (height // 2, width // 4), (height // 2, min(width - 1, max(width * 3 // 4, width // 4 + 1)))


PROFILE_COLOUR = qc.PROFILE_CURVE_COLOUR
PROFILE_THRESHOLD_COLOUR = qc.SELECTED_COLOUR
PROFILE_HEIGHT_PX = 350


def threshold_label(threshold):
    """The words beside the threshold line of a line profile, such as "Threshold 42.5"."""
    return f"Threshold {float(threshold):g}"


def profile_figure(distance, values, threshold=None, height=PROFILE_HEIGHT_PX):
    """The LoG values along a line (`qc.line_profile_values`) as a plotly figure, with a dashed
    horizontal line at `threshold` and its value written above the line's right end. No
    threshold line when `threshold` is None. The threshold stays in view when it is above or
    below every value."""
    import plotly.graph_objects as go

    figure = go.Figure(go.Scatter(
        x=np.asarray(distance), y=np.asarray(values), mode="lines", name="LoG value",
        line=dict(color=PROFILE_COLOUR, width=2),
        hovertemplate="Distance %{x:.1f} px<br>LoG value %{y:g}<extra></extra>",
    ))
    if threshold is not None:
        figure.add_hline(
            y=float(threshold),
            line=dict(color=PROFILE_THRESHOLD_COLOUR, width=2, dash="dash"),
            annotation_text=threshold_label(threshold),
            annotation_position="top right",
            annotation_font_size=13,
        )
    figure.update_layout(
        height=height,
        margin=dict(t=20, b=10, l=10, r=10),
        showlegend=False,
        xaxis_title="Distance along the line (pixels)",
        yaxis_title="LoG value",
    )
    return figure


def threshold_range(log_picture):
    """The range a threshold can be chosen in for a LoG picture, as (lowest, highest, step):
    from its lowest to its highest value, in steps of 1 for a picture of whole numbers and in
    about a thousand steps otherwise."""
    values = np.asarray(log_picture)
    finite = values[np.isfinite(values)] if np.issubdtype(values.dtype, np.floating) else values
    if finite.size == 0:
        return 0, 1, 1
    low, high = finite.min().item(), finite.max().item()
    if np.issubdtype(values.dtype, np.integer):
        return int(low), int(max(high, low + 1)), 1
    if high <= low:
        high = low + 1.0
    step = 10.0 ** math.floor(math.log10((high - low) / 1000))
    return float(low), float(high), step


# A manual threshold with more candidate spots above it than this finds and draws no spots:
# on a full-size image it would take minutes at each move of the slider.
MANUAL_SPOT_LIMIT = 100_000


# ---------------------------------------------------------------------------
# The settings of the Optimise page
# ---------------------------------------------------------------------------


def optimise_config(values, kept=None, keep_channels=()):
    """The settings (`config.Config`) for the values shown on the Optimise page.

    values: a dictionary with
        "layout": the layout, such as "ZCYX";
        "voxel_size_nm": {"yx": ..., "z": ...}; z is left out for a layout without planes;
        "microscope": {"type": ..., "NA": ..., "RI": ...};
        "cell_results": True for results for each cell;
        "channel": the channel shown: "index", "name", "ex", "em", "assay_type", and any other
            settings of a channel written as in the settings file, such as
            "background": {"method": "rolling_ball", "radius_px": 5};
        and, when given, "segmentation" and "outputs" (written as in the settings file; the
        segmentation switch is "cell_results"), "output_folder" (`run.output_folder`) and
        "input" (`run.input`, such as {"source": "omero", "omero": {"host": ..., "port": ...,
        "username": ...}}).
    kept: the settings worked out before, or None. Their other settings and the channels named
        in `keep_channels` are kept, as in the notebook, where the settings of each channel tuned
        stay in `config`; their other channels are left out.

    The assay type sets decomposition and clusters on or off unless "channel" sets them itself.
    Raises `ConfigError` with the package's plain messages for a value that cannot be used.
    """
    layout = values["layout"]
    voxel_size = dict(values["voxel_size_nm"])
    if isinstance(layout, str) and "Z" not in layout:
        voxel_size["z"] = None
    channel = dict(values["channel"])
    assay_type = channel.pop("assay_type", None)
    switches = config_module.assay_switches(assay_type)
    for step, enabled in switches.items():
        group = dict(channel.get(step) or {})
        group.setdefault("enabled", enabled)
        channel[step] = group
    microscope = dict(values.get("microscope") or {})
    cell_results = bool(values.get("cell_results", False))

    others = {"segmentation": {**dict(values.get("segmentation") or {}), "enabled": cell_results}}
    if values.get("outputs") is not None:
        others["outputs"] = values["outputs"]
    if values.get("output_folder") is not None:
        others["run"] = {"output_folder": values["output_folder"]}
    if values.get("input") is not None:
        others.setdefault("run", {})["input"] = values["input"]

    if kept is None:
        config = config_module.new_config(
            layout, voxel_size, [{**channel, "assay_type": assay_type}], cell_results, microscope,
        )
        return config_module.update_config(config, others)
    config = config_module.update_config(kept, {
        "image": {"axes": layout, "voxel_size_nm": voxel_size},
        "microscope": microscope,
        **others,
    })
    index = channel.get("index")
    if any(existing.index == index for existing in config.channels):
        changes = {name: value for name, value in channel.items() if name != "index"}
        config = config_module.update_channel(config, index, changes)
    else:
        config = config_module.add_channel(config, {**channel, "assay_type": assay_type})
    for existing in list(config.channels):
        if existing.index != index and existing.index not in keep_channels:
            config = config_module.remove_channel(config, existing.index)
    return config


_MODE_WORDS = {"auto": "automatic", "manual": "manual", "calibrated": "calibrated"}
_METHOD_WORDS = {"rolling_ball": "rolling ball", "tophat": "top-hat"}


def _number(value):
    return f"{value:g}" if isinstance(value, (int, float)) else str(value)


def _channel_summary(config, channel):
    name = f" ({channel.name})" if channel.name else ""
    threshold = channel.threshold
    words = _MODE_WORDS.get(threshold.mode, threshold.mode)
    if threshold.mode == "manual":
        threshold_text = f"threshold {_number(threshold.value)} (manual)"
    else:
        threshold_text = f"threshold {words}"
        resolved = config.resolved.thresholds if config.resolved is not None else {}
        if threshold.mode == "calibrated":
            threshold_text += f" on images containing “{threshold.calibration_filter}”"
            if channel.index in resolved:
                threshold_text += f" ({_number(resolved[channel.index])})"
        if threshold.lower_limit is not None:
            threshold_text += f", at least {_number(threshold.lower_limit)}"
    limit = (f"skipped above {channel.bailout.max_spots} spots" if channel.bailout.enabled
             else "no spot limit")
    steps_on = [label for label, on in (
        ("decomposition", channel.decomposition.enabled), ("clusters", channel.clusters.enabled),
        ("subpixel fitting", channel.subpixel.enabled),
    ) if on]
    return (
        f"Channel {channel.index}{name}: excitation {_number(channel.ex)} nm, emission {_number(channel.em)} nm; "
        f"background {_METHOD_WORDS.get(channel.background.method, channel.background.method)}, "
        f"radius {_number(channel.background.radius_px)} px; {threshold_text}; {limit}; "
        f"{', '.join(steps_on) if steps_on else 'no decomposition or clusters'}."
    )


def _cells_summary(segmentation):
    if not segmentation.enabled:
        return "off"
    if segmentation.source == "label_files":
        return f"on, cells from the label files in {segmentation.label_folder or '(no folder given)'}"
    planes = segmentation.z_planes
    text = f"on, cells found by Cellpose on channel {segmentation.channel}"
    if planes.chosen:
        first = 0 if planes.first is None else planes.first
        last = "the last" if planes.last is None else planes.last
        text += f", planes {first} to {last}"
    return text


def config_summary(config):
    """The settings as a few short lines for the page: the image, the microscope, the
    per-cell results and one line for each FISH channel."""
    image = config.image
    sizes = f"pixel size {_number(image.voxel_size_nm.yx)} nm"
    if image.voxel_size_nm.z is not None:
        sizes += f", planes {_number(image.voxel_size_nm.z)} nm apart"
    microscope = config.microscope
    lines = [
        f"Image: layout {image.axes}, {sizes}.",
        f"Microscope: {microscope.type}, NA {_number(microscope.NA)}, refractive index {_number(microscope.RI)}.",
        f"Results for each cell: {_cells_summary(config.segmentation)}.",
    ]
    lines.extend(_channel_summary(config, channel) for channel in config.channels)
    return lines


def settings_text(config):
    """The settings file of `config` as text, exactly as `config.save_config` writes it."""
    import tempfile

    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "settings.yaml"
        config_module.save_config(config, path)
        return path.read_text(encoding="utf-8")


# ---------------------------------------------------------------------------
# From the Optimise page to the Batch page
# ---------------------------------------------------------------------------

# The key in Streamlit's session state under which "Send to Batch" leaves, as a dictionary:
#   "config": the settings (`config.Config`) as they were on the Optimise page, a calibrated
#       threshold included;
#   "source": "local";
#   "folder": the folder of the images, as a full path (text);
#   "filter": the name filter of the page (text, "" for every image);
#   "extension": ".tif" or ".tiff";
#   "image": the image tuned on the page, as a full path (text).
# For an image on OMERO the dictionary is that of `omero_batch_handover`.
SEND_TO_BATCH_KEY = "optimise_to_batch"
# Set to True by each press of "Send to Batch", even when the settings sent are unchanged. The
# Batch page takes it away when it opens, picks the settings sent as its source and, when no
# batch is running, opens on "Configure & start".
NEW_SEND_KEY = "optimise_to_batch_new"


def batch_handover(config, folder, name_filter, extension, image):
    """What "Send to Batch" leaves for the Batch page (see `SEND_TO_BATCH_KEY`)."""
    return {
        "config": config,
        "source": "local",
        "folder": str(Path(folder).expanduser().absolute()),
        "filter": name_filter or "",
        "extension": extension,
        "image": str(Path(image).expanduser().absolute()),
    }


def omero_batch_handover(config, image_id, image_name):
    """What "Send to Batch" leaves for the Batch page for an image on OMERO: "config", "source"
    ("omero"), "image_ids" (this image's ID, as the list of image IDs of the batch) and "image"
    (its output name, `<image ID>_<image name>`)."""
    from bigfish_pypeline import io

    return {
        "config": config,
        "source": OMERO_SOURCE,
        "image_ids": [int(image_id)],
        "image": io.omero_output_name(image_id, image_name),
    }


# ---------------------------------------------------------------------------
# The Batch page
# ---------------------------------------------------------------------------

# Where the settings of a batch come from. OMERO adds its own way of giving the images, not
# another source of settings.
FROM_OPTIMISE = "optimise"
FROM_FILE = "file"
FROM_RUN = "run"
SETTINGS_SOURCES = {
    FROM_OPTIMISE: "Sent from the Optimise page",
    FROM_FILE: "A settings file",
    FROM_RUN: "An earlier run",
}

# The two ways of using the settings of an earlier run (spec 6.3).
REPEAT_RUN = "repeat"
OTHER_IMAGES = "other"
EARLIER_RUN_CHOICES = {
    REPEAT_RUN: "Repeat this run",
    OTHER_IMAGES: "Use these settings on other images",
}

# The key under which the Batch page leaves the run folder (full path, as text) for the
# Results page.
RESULTS_RUN_FOLDER_KEY = "results_run_folder"


def problem_lines(error):
    """A problem as the lines the page shows: the package's plain sentence, or, for a settings
    file with several problems, a first line giving their number and one line for each, as
    `bigfish-pypeline check` prints them."""
    from bigfish_pypeline import notebook

    messages = getattr(error, "messages", None)
    if isinstance(error, config_module.ConfigError) and messages and len(messages) > 1:
        return [f"{len(messages)} problems were found:", *messages]
    return [notebook.problem_text(error)]


class LoadedSettings(NamedTuple):
    """Settings read for the Batch page: the Config and the file they came from, or None and
    the lines saying what is wrong."""

    config: object
    path: Path | None
    problem: list | None

    @property
    def ok(self):
        return self.problem is None


def load_batch_settings(text):
    """The settings of a settings file whose path was typed (`config.load_config`), as
    `LoadedSettings`."""
    checked = check_file(text)
    if not checked.ok:
        return LoadedSettings(None, checked.path, [checked.problem])
    try:
        return LoadedSettings(config_module.load_config(checked.path), checked.path, None)
    except config_module.ConfigError as error:
        return LoadedSettings(None, checked.path, problem_lines(error))


def load_run_settings(text):
    """The settings of an earlier run: the `run_config.yaml` of the run folder whose path was
    typed, as `LoadedSettings`."""
    from bigfish_pypeline import outputs

    checked = with_next_step(check_folder(text))
    if not checked.ok:
        return LoadedSettings(None, checked.path, [checked.problem])
    path = checked.path / outputs.RUN_CONFIG_NAME
    if not _exists(path, Path.is_file):
        return LoadedSettings(None, path, [
            f"There is no {outputs.RUN_CONFIG_NAME} in `{checked.path}`. Choose the folder of a run: it holds "
            f"{outputs.RUN_CONFIG_NAME}, run.log and the tables."
        ])
    return load_batch_settings(path)


def handover_note(handover):
    """A sentence saying which image and channels the settings sent from the Optimise page
    were tuned on."""
    from bigfish_pypeline import notebook

    return f"Tuned on the image {Path(handover['image']).name}. {notebook.channels_line(handover['config'])}"


def _folder_text(path):
    return "" if path is None else str(path)


def batch_values(config, handover=None):
    """The values the Batch page starts with for these settings: "input_folder", "filter",
    "extension", "output_folder", "run_name", "workers" (None for automatic, or a number) and
    "keep_awake". With `handover` (see `batch_handover`), the images are those of the
    Optimise page."""
    workers = config.run.workers
    values = {
        "input_folder": _folder_text(config.full_input_folder()),
        "filter": config.run.input.filter,
        "extension": config.run.input.extension,
        "output_folder": _folder_text(config.full_output_folder()),
        "run_name": config.run.name,
        "workers": None if workers == "auto" else int(workers),
        "keep_awake": config.run.keep_awake,
    }
    if handover is not None and handover.get("source", LOCAL_SOURCE) == LOCAL_SOURCE:
        values.update(input_folder=handover["folder"], filter=handover["filter"], extension=handover["extension"])
    return values


def batch_input_values(config, handover=None):
    """Where the Batch page takes the images from, for these settings: "input_source" (local or
    OMERO), "omero_by" (a dataset or a list of images), "dataset_id" (None or a number) and
    "image_ids" (the image IDs as text, separated by commas). With `handover`, the images are
    those of the Optimise page."""
    omero = config.run.input.omero
    values = {
        "input_source": config.run.input.source,
        "omero_by": BY_DATASET if omero.dataset_id is not None else BY_IMAGES,
        "dataset_id": omero.dataset_id,
        "image_ids": ", ".join(str(image_id) for image_id in omero.image_ids),
    }
    if handover is not None:
        if handover.get("source", LOCAL_SOURCE) == OMERO_SOURCE:
            values.update(input_source=OMERO_SOURCE, omero_by=BY_IMAGES, dataset_id=None,
                          image_ids=", ".join(str(image_id) for image_id in handover["image_ids"]))
        else:
            values["input_source"] = LOCAL_SOURCE
    return values


def image_id_list(text):
    """The image IDs typed in one box, separated by commas or spaces, as a list of texts."""
    return [part for part in re.split(r"[,\s]+", str(text or "")) if part]


def other_server_note(base, login):
    """A sentence saying that the settings `base` name another OMERO server than the one the
    user is logged in to (`login`), or None."""
    omero = base.run.input.omero
    if base.run.input.source != OMERO_SOURCE or (omero.host.strip(), int(omero.port)) == (login.host, int(login.port)):
        return None
    return (f"The settings name the OMERO server {omero.host}, port {omero.port}; this run uses {login.host}, "
            f"port {login.port}, where you are logged in.")


def _typed_folder(text):
    return _folder_text(typed_path(text))


def _omero_batch_config(base, values, from_optimise, repeat, output_folder, workers):
    if repeat and base.resolved is not None:
        return config_module.apply_overrides(base, output_folder=output_folder, workers=workers)
    by = values.get("omero_by") or BY_IMAGES
    dataset_id = values.get("dataset_id") if by == BY_DATASET else None
    image_ids = (image_id_list(values.get("image_ids")) or None) if by == BY_IMAGES else None
    cleared = config_module.update_config(base.without_resolved(), {"run": {"input": {
        "source": OMERO_SOURCE, "omero": {"dataset_id": None, "image_ids": []},
    }}})
    if from_optimise:
        return config_module.batch_settings(cleared, dataset_id=dataset_id, image_ids=image_ids,
                                            output_folder=output_folder, workers=workers)
    return config_module.apply_overrides(cleared, dataset_id=dataset_id, image_ids=image_ids,
                                         output_folder=output_folder, workers=workers)


def batch_page_config(base, values, from_optimise=False, repeat=False, omero_server=None):
    """The settings a batch started from the Batch page runs with.

    base: the settings chosen (the Optimise page's, a settings file's or an earlier run's).
    values: the page's values, as `batch_values` gives them; "workers" None is automatic.
    from_optimise: the settings come from the Optimise page; they are made with
        `config.batch_settings`, exactly as the settings file the Optimise page saves.
    repeat: "Repeat this run": the images and the thresholds already worked out (the
        `resolved` block) are kept, and only the output folder, the run name, the workers and
        keep-awake are taken from the page. Otherwise the `resolved` block is dropped, so the
        images are listed and the thresholds calibrated afresh.
    omero_server: {"host", "port", "username"} of the app's log-in, put on the settings of a
        batch of OMERO images.

    The images come from a local folder or from OMERO as `values["input_source"]` says (local
    when it is not given); "Repeat this run" keeps the source of the earlier run. OMERO images
    are a dataset ID or a list of image IDs, as `values["omero_by"]` says.

    Raises `ConfigError` with the package's plain messages for a value that cannot be used.
    """
    workers = "auto" if values.get("workers") is None else values["workers"]
    output_folder = _typed_folder(values.get("output_folder"))
    source = values.get("input_source") or LOCAL_SOURCE
    if repeat and base.resolved is not None:
        source = base.run.input.source
    if source == OMERO_SOURCE:
        config = _omero_batch_config(base, values, from_optimise, repeat, output_folder, workers)
        if omero_server is not None:
            config = config_module.update_config(config, {"run": {"input": {"omero": dict(omero_server)}}})
        if results_folder_problem(config):
            raise config_module.ConfigError(OMERO_RESULTS_FOLDER_NEEDED)
    elif from_optimise:
        config = config_module.batch_settings(
            base, input_folder=_typed_folder(values.get("input_folder")), filter=values.get("filter") or "",
            output_folder=output_folder, workers=workers, extension=values.get("extension"),
        )
    elif repeat and base.resolved is not None:
        config = config_module.apply_overrides(base, output_folder=output_folder, workers=workers)
    else:
        config = config_module.apply_overrides(
            base.without_resolved(), input_folder=_typed_folder(values.get("input_folder")),
            filter=values.get("filter") or "", output_folder=output_folder, workers=workers,
        )
        if values.get("extension"):
            config = config_module.update_config(config, {"run": {"input": {"extension": values["extension"]}}})
        if config.run.input.source != LOCAL_SOURCE:
            config = config_module.update_config(config, {"run": {"input": {"source": LOCAL_SOURCE}}})
    return config_module.update_config(config, {"run": {
        "name": values.get("run_name") or "", "keep_awake": bool(values.get("keep_awake")),
    }})


@dataclasses.dataclass
class BatchCheck:
    """What the checks of `bigfish-pypeline check` found for the settings of a batch.

    problem: the lines saying why the run cannot start, or None when it can.
    images: one dict for each image, in run order: "Image" (its name) and "Problem" (why it
        cannot be used; empty when it can). An image that cannot be used among images that
        can fails in the run with this reason.
    lines: what `bigfish-pypeline check` prints for these settings.
    n_workers, workers_reason, workers_warning: the workers the run would use, the sentence
        giving the reason, and a warning that memory may run short (or None).
    suggested_workers, suggested_reason: the number of workers chosen automatically for this
        computer and these images, and why.
    automatic: True when the settings leave the number of workers to the app ("auto").
    """

    problem: list | None = None
    images: list = dataclasses.field(default_factory=list)
    lines: list = dataclasses.field(default_factory=list)
    n_workers: int | None = None
    workers_reason: str | None = None
    workers_warning: str | None = None
    suggested_workers: int | None = None
    suggested_reason: str | None = None
    automatic: bool = False

    @property
    def ok(self):
        return self.problem is None


def _check_problems():
    from bigfish_pypeline import notebook, outputs

    return notebook.PLAIN_PROBLEMS + (OSError, outputs.OutputError)


def check_batch(config, settings_label, omero_conn=None):
    """The checks made before a run (`batch.plan_run`, as `bigfish-pypeline check` makes them),
    for the settings of a batch, as `BatchCheck`. `settings_label` takes the place of the
    settings file in the first line of `lines`. Nothing is made or processed.

    omero_conn: for OMERO images, the connection of the app's log-in. The checks read through
    it, one at a time with the reads of the pages; they neither ask for a password nor end the
    session. Without it, OMERO images are not checked: the app never asks for a password
    outside its log-in form."""
    import contextlib

    from bigfish_pypeline import batch, cli

    if config.run.input.source == OMERO_SOURCE and omero_conn is None:
        return BatchCheck(problem=[OMERO_LOGIN_NEEDED])
    with image_read_lock if omero_conn is not None else contextlib.nullcontext():
        return _check_batch(batch, cli, config, settings_label, omero_conn)


def _check_batch(batch, cli, config, settings_label, omero_conn):
    problems = _check_problems()
    try:
        plan = batch.plan_run(config, omero_conn=omero_conn)
    except problems as error:
        return BatchCheck(problem=problem_lines(error))
    try:
        lines = cli.describe_plan(config, plan, settings_label)
        images = [{"Image": image.listed, "Problem": problem or ""}
                  for image, problem in zip(plan.images, plan.problems or [None] * len(plan.images))]
        found = BatchCheck(images=images, lines=lines, n_workers=plan.n_workers,
                           workers_reason=plan.workers_reason, workers_warning=plan.workers_warning,
                           automatic=config.run.workers == "auto")
    finally:
        plan.close()
    if found.automatic:
        found.suggested_workers, found.suggested_reason = plan.n_workers, plan.workers_reason
    else:
        automatic = config_module.update_config(config, {"run": {"workers": "auto"}})
        try:
            other = batch.plan_run(automatic, omero_conn=omero_conn)
        except problems:
            return found
        try:
            found.suggested_workers, found.suggested_reason = other.n_workers, other.workers_reason
        finally:
            other.close()
    return found


def check_key(config):
    """What the result of `check_batch` depends on: the settings, and the folders of the
    images and the label files as they are now (a file added or removed changes the key)."""
    folders = [config.full_input_folder(), config.full_label_folder()]
    return hash_settings({
        "settings": config.to_dict(),
        "folders": [None if folder is None else file_identity(folder) for folder in folders],
    })


class ReadyStatus(NamedTuple):
    """How the Batch page shows settings that passed the checks (a `BatchCheck` with `ok`).

    badge, color: the words and colour of the badge ("green" or "orange").
    warning: a plain sentence about memory, or None.
    why: the sentences behind the number of images processed at once, with the numbers.
    """

    badge: str
    color: str
    warning: str | None
    why: list


def ready_status(check):
    """The status of settings that passed the checks, as `ReadyStatus`: green when ready, orange
    when ready but memory may run short (`batch.choose_workers` gives the warning)."""
    why = ["Each worker processes one image at a time.", f"This run: {check.workers_reason}."]
    if not check.automatic and check.suggested_reason:
        why.append(f"Suggested for this computer and these images: {check.suggested_reason}.")
    if not check.workers_warning:
        return ReadyStatus("Ready to start", "green", None, why)
    if check.automatic:
        return ReadyStatus("Ready, but may be slow", "orange", (
            "Little memory is free on this computer at the moment, so one image is processed at a time "
            "and the run may be slow. Closing other programs frees memory."
        ), why)
    return ReadyStatus("Ready, but memory may run short", "orange", (
        f"Memory may run short with {check.n_workers} image{'' if check.n_workers == 1 else 's'} at once. "
        "If images fail unexpectedly, "
        "lower Images at once, or leave it empty for the app to choose."
    ), why)


def destination_line(config, n_images):
    """A sentence giving the number of images and the folder in which the run folder is made
    (`outputs.output_root`), or None when that folder cannot be worked out."""
    from bigfish_pypeline import outputs

    try:
        root = outputs.output_root(config)
    except outputs.OutputError:
        return None
    return f"{n_images} image{'' if n_images == 1 else 's'}. Results are saved in a new run folder inside `{root}`."


# The state of a run in words, as `runs.watch_run` gives it.
RUN_STATE_WORDS = {
    "starting": "Getting ready",
    "running": "Running",
    "finished": "Finished",
    "cancelled": "Cancelled",
    "stopped": "Stopped",
    "not_started": "Did not start",
    "missing": "Not found",
}


class RunProgress(NamedTuple):
    """The progress of a run, in words for the page.

    state: the state in words (`RUN_STATE_WORDS`).
    fraction: the part of the images finished, from 0 to 1, or None before it is known.
    finished: "3 of 10 images finished", or None before it is known.
    in_progress: "In progress: a, b", or None.
    segmenting: "Finding the cells of: a", or None.
    calibration: "Calibrating the threshold: 2 of 5 images", while that step runs, or None.
    workers: "Images at once: 2", or None.
    elapsed: how long a run that has not ended has been going, e.g. "12 min 3 s", or None.
    time_left: "about 25 min left", worked out from the images finished so far, while images
        remain; None before the first image has finished.
    took: how long a run that has ended took, e.g. "1 h 5 min", or None when not known.
    """

    state: str
    fraction: float | None
    finished: str | None
    in_progress: str | None
    segmenting: str | None
    calibration: str | None
    workers: str | None
    elapsed: str | None = None
    time_left: str | None = None
    took: str | None = None


def duration_text(seconds):
    """A length of time in words: "45 s", "12 min 3 s" or "1 h 5 min"."""
    seconds = int(round(seconds))
    if seconds < 60:
        return f"{seconds} s"
    minutes, seconds = divmod(seconds, 60)
    if minutes < 60:
        return f"{minutes} min {seconds} s"
    hours, minutes = divmod(minutes, 60)
    return f"{hours} h {minutes} min"


def time_left_text(seconds):
    """An estimate of the time left, rounded: "less than a minute left", "about 25 min left",
    "about 2 h 10 min left" (to the nearest 5 minutes from 1 hour)."""
    if seconds < 60:
        return "less than a minute left"
    if seconds < 3600:
        return f"about {max(1, round(seconds / 60))} min left"
    hours, minutes = divmod(round(seconds / 300) * 5, 60)
    return f"about {hours} h left" if minutes == 0 else f"about {hours} h {minutes} min left"


def _time_of(text):
    from datetime import datetime

    try:
        return datetime.fromisoformat(str(text))
    except (TypeError, ValueError):
        return None


def _seconds_between(start, end):
    if start is None or end is None or (start.tzinfo is None) != (end.tzinfo is None):
        return None
    return max((end - start).total_seconds(), 0.0)


def run_times(progress, active, state, now=None):
    """(elapsed, time_left, took) for `RunProgress`, from the contents of progress.json.

    The time left is the time so far divided by the images finished, times the images still to
    do; it is given only while images are processed (not while thresholds are calibrated) and
    once at least one image has finished. `now`: the time now (a timezone-aware datetime), for
    tests."""
    from datetime import datetime

    started = _time_of(progress.get("started"))
    if not active:
        seconds = progress.get("seconds")
        if not isinstance(seconds, (int, float)) and state in ("finished", "cancelled"):
            seconds = _seconds_between(started, _time_of(progress.get("updated")))
        took = duration_text(seconds) if isinstance(seconds, (int, float)) else None
        return None, None, took
    if now is None:
        now = datetime.now().astimezone() if started is None or started.tzinfo else datetime.now()
    so_far = _seconds_between(started, now)
    if so_far is None:
        return None, None, None
    total, done = progress.get("n_images"), progress.get("n_finished")
    time_left = None
    if (progress.get("step") == "images" and isinstance(total, int) and isinstance(done, int)
            and 0 < done < total):
        time_left = time_left_text(so_far / done * (total - done))
    return duration_text(so_far), time_left, None


def run_progress(view, now=None):
    """What the page shows of the progress of a run (a `runs.RunView`), as `RunProgress`.
    `now`: the time now (a timezone-aware datetime), for tests."""
    state = RUN_STATE_WORDS.get(view.state, view.state)
    progress = view.progress if isinstance(view.progress, dict) else None
    if progress is None:
        return RunProgress(state, None, None, None, None, None, None)
    total = progress.get("n_images")
    done = progress.get("n_finished")
    fraction = finished = None
    if isinstance(total, int) and isinstance(done, int) and total > 0:
        fraction = min(max(done / total, 0.0), 1.0)
        finished = f"{done} of {total} image{'' if total == 1 else 's'} finished"
    in_progress = segmenting = calibration = workers = None
    if view.active:
        names = progress.get("in_progress") or []
        if names:
            in_progress = "In progress: " + ", ".join(str(name) for name in names)
        if progress.get("segmenting"):
            segmenting = f"Finding the cells of: {progress['segmenting']}"
        counts = progress.get("calibration") or {}
        if progress.get("step") == "calibration" and counts.get("total"):
            calibration = (f"Calibrating the threshold: {counts.get('finished', 0)} of {counts['total']} "
                           f"image{'' if counts['total'] == 1 else 's'}")
        if progress.get("workers"):
            workers = f"Images at once: {progress['workers']}"
    elapsed, time_left, took = run_times(progress, view.active, view.state, now)
    return RunProgress(state, fraction, finished, in_progress, segmenting, calibration, workers,
                       elapsed, time_left, took)


# What the Optimise page holds in memory: its step results (the filtered channel among them), the
# LoG and final pictures, the tables kept for each channel and the Cellpose model; and the names
# of the pictures it keeps for its figures. Its typed settings are not in this list, nor the
# small projections of the opened image and their picture, so that the image stays open.
OPTIMISE_HELD_KEYS = ("opt_step_results", "opt_log_view", "opt_final_view", "opt_tables", "opt_cellpose")
OPTIMISE_KEPT_STEPS = ("image",)
OPTIMISE_FIGURES = ("detection", "elbow", "threshold_histogram", "calibration", "reference_spot",
                    "clusters_detection", "cellpose_qc", "final_qc")
FIGURES_KEY = "_figures"


def let_go_of_optimise(store):
    """Let go of what the Optimise page holds in memory (see `OPTIMISE_HELD_KEYS`), so that a
    batch gets the memory; the Cellpose model also hands back the memory of the graphics card.
    `store` is the session state. The page reads the channel again when its steps are run.
    Returns the keys let go of."""
    import gc

    gone = []
    cellpose = store.get("opt_cellpose")
    if cellpose is not None and hasattr(cellpose, "release"):
        try:
            cellpose.release()
        except Exception:
            pass
    for key in OPTIMISE_HELD_KEYS:
        if key in store:
            held = store[key]
            gone.append(key)
            if key == "opt_step_results" and isinstance(held, dict):
                # Emptied in place: the page's `StepResults` of earlier runs hold this same
                # dictionary, and would keep the images alive if it were only taken out.
                for step in [step for step in held if step not in OPTIMISE_KEPT_STEPS]:
                    del held[step]
                if held:
                    continue
            del store[key]
    figures = store.get(FIGURES_KEY)
    if isinstance(figures, dict):
        for name in OPTIMISE_FIGURES:
            figures.pop(name, None)
    gc.collect()
    return gone
