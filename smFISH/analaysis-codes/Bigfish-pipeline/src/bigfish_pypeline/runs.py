"""Starting, watching and cancelling a batch run from another program, such as the app.

A run is started as `bigfish-pypeline batch <settings file>` in a process of its own,
which keeps running when the program that started it ends (`start_run`). The program
keeps a folder in the user's home folder (`~/.bigfish-pypeline/`, see `runs_home`):

    runs.json              the runs started, newest first (see `recent_runs`)
    runs/<run id>/
        settings.yaml      the settings file given to the command
        output.txt         everything the command printed
        run.json           what is needed to watch the run again
        cancel             present when a cancel was asked for

`watch_run` gives in one call what a page shows of a run; `cancel_run` cancels it
through the `cancel` file of its run folder, never through a process number;
`running_app_run` says whether a run started this way is still going.
"""

import contextlib
import csv
import json
import os
import re
import secrets
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

import psutil
import yaml

from bigfish_pypeline import batch, outputs
from bigfish_pypeline.config import Config, load_config, save_config

# The program's folder in the user's home folder; HOME_VARIABLE names another one.
HOME_FOLDER_NAME = ".bigfish-pypeline"
HOME_VARIABLE = "BIGFISH_PYPELINE_HOME"
RUNS_LIST_NAME = "runs.json"
RUNS_FOLDER_NAME = "runs"
SETTINGS_NAME = "settings.yaml"
OUTPUT_NAME = "output.txt"
RECORD_NAME = "run.json"
CANCEL_ASKED_NAME = "cancel"

# The most runs kept in runs.json; the folders of older runs are removed.
MAX_RECENT_RUNS = 50
# A run counts as running only while its progress.json says so and is younger than this.
STALE_AFTER_S = 60
LOG_TAIL_LINES = 30
# How much of the start and of the end of a file is read when looking for lines.
READ_LIMIT_BYTES = 64 * 1024
OUTPUT_TAIL_LINES = 40
RUN_FOLDER_PREFIX = "Run folder: "

# How the batch command is started: the Python that runs this program.
BATCH_PROGRAM = (sys.executable, "-m", "bigfish_pypeline.cli")

# States of a run, as `watch_run` gives them.
STARTING = "starting"          # the command is getting ready; there is no run folder yet
RUNNING = "running"
FINISHED = "finished"
CANCELLED = "cancelled"
STOPPED = "stopped"            # the run ended with a problem, or its program was ended
NOT_STARTED = "not_started"    # the command ended before it made a run folder
MISSING = "missing"            # the run folder, or the program's record of the run, is gone
ACTIVE_STATES = (STARTING, RUNNING)
ENDED_STATES = (FINISHED, CANCELLED, STOPPED, NOT_STARTED)

# What `cancel_run` did.
CANCEL_SENT = "sent"           # the `cancel` file is in the run folder
CANCEL_WAITING = "waiting"     # written as soon as the run folder is known
CANCEL_NOT_RUNNING = "not_running"

ENDED_UNEXPECTEDLY_MESSAGE = (
    "The run stopped without finishing: the program running it was ended before the end "
    "of the run (for example when it was closed or the computer was switched off). "
    "The images finished before are in `per_image/` in the run folder; "
    "the combined tables were not made."
)
NOT_UPDATED_MESSAGE = (
    "The run is not running: its progress has not been updated for more than {limit}. "
    "The program running it was probably closed, or the computer was switched off. "
    "The images finished before are in `per_image/` in the run folder; "
    "the combined tables were not made."
)
NO_MESSAGE = "The command ended before the run started, without a message."
RUN_FOLDER_MISSING_MESSAGE = "The run folder {folder} is no longer there."
RECORD_MISSING_MESSAGE = "This run's record in {folder} is no longer there."

# Windows: the run gets a console of its own without a window, in a process group of its
# own, and leaves the job of the program that started it when the system allows.
CREATE_NEW_PROCESS_GROUP = 0x00000200
CREATE_NO_WINDOW = 0x08000000
CREATE_BREAKAWAY_FROM_JOB = 0x01000000

# Processes started by this program, kept so that their end is noted (no process is left
# as a "zombie" while the program goes on) and so that a cancel asked for early is passed on.
_started = {}
_started_lock = threading.Lock()


# ---------------------------------------------------------------------------
# What a page is given
# ---------------------------------------------------------------------------


@dataclass
class RecentRun:
    """One run of the list of runs started, as `recent_runs` gives it.

    run_id: the name of the run's folder in the program's folder; give it to
        `watch_run` and `cancel_run`.
    name: the run name of the settings (`run.name`).
    started: when the run was started, as text (ISO 8601 with the time zone).
    settings_file: the settings file given to the command.
    source: the settings file the run was started from, or None when the
        settings came from the program itself (for example the Optimise page).
    output_folder: the folder in which the run folder is made.
    run_folder: the run folder, once the command has made it, else None.
    run_folder_missing: True when the run folder was made but is no longer there.
    """

    run_id: str
    name: str
    started: str
    settings_file: Path
    source: Path | None
    output_folder: Path | None
    run_folder: Path | None
    run_folder_missing: bool


@dataclass
class RunView:
    """What a page shows of a run, as `watch_run` gives it.

    state: one of STARTING, RUNNING, FINISHED, CANCELLED, STOPPED, NOT_STARTED
        and MISSING.
    message: how the run ended (the runner's last sentence, or the command's
        message for a run that did not start), or why it is shown as stopped
        or missing; None while it is starting or running.
    run_folder: the run folder once known, else None.
    progress: the contents of the run's `progress.json`, or None before the
        first one is written. Keys: status, step ("calibration", "images",
        "end"), n_images, n_finished, in_progress (names), segmenting (a name
        or None), channels ({"done", "failed", "skipped"}: counts),
        calibration ({"total", "finished"}), workers, started, updated,
        seconds (how long the run took, once it has ended; None before), message.
    log_tail: the last lines of `run.log`, each with its time in front, without the
        details Python gives of a problem (see `without_error_details`).
    failures: one dict for each failed channel so far, with "image", "channel"
        (a number) and "reason", in the order the images ended.
    output: the last lines the command printed (its terminal text).
    cancel_asked: True once a cancel was asked for through `cancel_run`.
    """

    run_id: str
    name: str
    state: str
    message: str | None = None
    run_folder: Path | None = None
    progress: dict | None = None
    log_tail: list = field(default_factory=list)
    failures: list = field(default_factory=list)
    output: str = ""
    cancel_asked: bool = False

    @property
    def active(self):
        """True while the run is starting or running."""
        return self.state in ACTIVE_STATES


# ---------------------------------------------------------------------------
# The program's folder
# ---------------------------------------------------------------------------


def runs_home(home=None):
    """The program's folder: `home` when given, else the folder named by the
    BIGFISH_PYPELINE_HOME environment variable, else `~/.bigfish-pypeline`."""
    if home is not None:
        return Path(home).expanduser()
    named = os.environ.get(HOME_VARIABLE, "").strip()
    if named:
        return Path(named).expanduser()
    return Path.home() / HOME_FOLDER_NAME


def _run_folder_of(home, run_id):
    return runs_home(home) / RUNS_FOLDER_NAME / str(run_id)


# A run id as `_new_run_id` makes it; any other is refused, so that a path is never
# built from an id that names another folder.
RUN_ID_PATTERN = re.compile(r"\d{8}-\d{6}-[0-9a-f]{6}")


def _valid_run_id(run_id):
    return isinstance(run_id, str) and RUN_ID_PATTERN.fullmatch(run_id) is not None


def _new_run_id():
    return f"{datetime.now():%Y%m%d-%H%M%S}-{secrets.token_hex(3)}"


def _now_text():
    return datetime.now().astimezone().isoformat(timespec="seconds")


# ---------------------------------------------------------------------------
# Files read and written while another program may be using them
# ---------------------------------------------------------------------------


def _write_replacing(path, text):
    """Write a text file under a temporary name of its own, then put it in place of
    the old one, so that a reader sees the old or the new text, never part of it.

    On Windows a file that another program has open cannot be replaced for a moment,
    so this is tried again for up to a second."""
    path = Path(path)
    descriptor, temporary = tempfile.mkstemp(prefix=path.name + ".", suffix=".tmp", dir=path.parent)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(text)
        end = time.monotonic() + 1
        while True:
            try:
                os.replace(temporary, path)
                break
            except PermissionError:
                if time.monotonic() > end:
                    raise
                time.sleep(0.02)
    except BaseException:
        with contextlib.suppress(OSError):
            os.unlink(temporary)
        raise


def _read_text(path, limit=None, tail=False):
    """The text of a file, or None when it is not there or cannot be read.

    limit: read at most this many bytes, from the start (or from the end with
    `tail`). A file being replaced at that moment is read again (Windows)."""
    for attempt in range(5):
        try:
            with open(path, "rb") as handle:
                if limit is None:
                    data = handle.read()
                elif tail:
                    handle.seek(0, os.SEEK_END)
                    size = handle.tell()
                    handle.seek(max(0, size - limit))
                    data = handle.read()
                    if size > limit:
                        # the first line may be cut: it is left out
                        data = data.partition(b"\n")[2]
                else:
                    data = handle.read(limit)
            return data.decode("utf-8", errors="replace")
        except FileNotFoundError:
            return None
        except PermissionError:
            time.sleep(0.02)
        except OSError:
            return None
    return None


def _read_json(path):
    text = _read_text(path)
    if text is None:
        return None
    try:
        return json.loads(text)
    except ValueError:
        return None


@contextlib.contextmanager
def _locked(path):
    """Hold the lock file `path` for the time of a `with` block, so that two
    programs never change the list of runs at the same time."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a+b") as handle:
        if sys.platform == "win32":
            import msvcrt

            handle.seek(0)
            while True:
                try:
                    msvcrt.locking(handle.fileno(), msvcrt.LK_LOCK, 1)
                    break
                except OSError:
                    # LK_LOCK gives up after about 10 seconds; it is tried again
                    continue
            try:
                yield
            finally:
                handle.seek(0)
                msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)
        else:
            import fcntl

            fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
            try:
                yield
            finally:
                fcntl.flock(handle.fileno(), fcntl.LOCK_UN)


# ---------------------------------------------------------------------------
# The list of runs started
# ---------------------------------------------------------------------------


def _read_runs_list(home):
    """The entries of runs.json; an empty list when it is missing or damaged."""
    data = _read_json(runs_home(home) / RUNS_LIST_NAME)
    if not isinstance(data, dict) or not isinstance(data.get("runs"), list):
        return []
    return [entry for entry in data["runs"] if isinstance(entry, dict) and _valid_run_id(entry.get("run_id"))]


def _update_runs_list(home, change, limit=MAX_RECENT_RUNS):
    """Change the list of runs under the lock: `change` is called with the list
    (newest first) and returns the new list. Entries beyond `limit` are dropped,
    and their folders removed. Returns the new list."""
    home = runs_home(home)
    with _locked(home / (RUNS_LIST_NAME + ".lock")):
        entries = change(_read_runs_list(home))
        kept, dropped = entries[:limit], entries[limit:]
        _write_replacing(home / RUNS_LIST_NAME, json.dumps({"runs": kept}, indent=2) + "\n")
    for entry in dropped:
        if not _valid_run_id(entry.get("run_id")):
            continue
        folder = _run_folder_of(home, entry["run_id"])
        record = _read_json(folder / RECORD_NAME)
        if record is not None and _process_alive(record):
            continue
        shutil.rmtree(folder, ignore_errors=True)
    return kept


def _remember_run(home, entry, limit=MAX_RECENT_RUNS):
    if not _valid_run_id(entry.get("run_id")):
        raise ValueError(f"not a run id: {entry.get('run_id')!r}")

    def add(entries):
        return [entry] + [old for old in entries if old.get("run_id") != entry["run_id"]]

    _update_runs_list(home, add, limit=limit)


def _path_or_none(value):
    return Path(value) if value else None


def recent_runs(home=None):
    """
    The runs started with `start_run`, newest first, as RecentRun.

    The run folder of each is found from what its command printed. A run
    folder that was made but is no longer there has `run_folder_missing`
    set. A missing or damaged list gives an empty list.
    """
    found = []
    for entry in _read_runs_list(home):
        try:
            run_folder = _find_run_folder(_run_folder_of(home, entry["run_id"]))
            found.append(RecentRun(
                run_id=entry["run_id"],
                name=str(entry.get("name", "")),
                started=str(entry.get("started", "")),
                settings_file=Path(entry.get("settings_file", "")),
                source=_path_or_none(entry.get("source")),
                output_folder=_path_or_none(entry.get("output_folder")),
                run_folder=run_folder,
                run_folder_missing=run_folder is not None and not run_folder.is_dir(),
            ))
        except Exception:
            continue
    return found


# ---------------------------------------------------------------------------
# Starting a run
# ---------------------------------------------------------------------------


def _settings_to_save(settings):
    """The Config to give the command, from a Config or a settings file, with
    every folder written as a full path. Raises ConfigError for a settings file
    that cannot be used."""
    if isinstance(settings, Config):
        return settings.with_full_paths()
    return load_config(settings).with_full_paths()


def _detached_options():
    """The options of subprocess.Popen that keep the run going after the
    program that starts it has ended, its window is closed, or Ctrl+C is
    pressed in it."""
    if sys.platform == "win32":
        return {"creationflags": CREATE_NEW_PROCESS_GROUP | CREATE_NO_WINDOW | CREATE_BREAKAWAY_FROM_JOB}
    # A session of its own: no terminal, so neither Ctrl+C nor a closed window reaches it.
    return {"start_new_session": True}


def _start_process(command, folder, output, environment):
    options = _detached_options()
    with open(output, "wb") as output_file:
        arguments = dict(
            cwd=folder, stdin=subprocess.DEVNULL, stdout=output_file, stderr=subprocess.STDOUT,
            env=environment, close_fds=True,
        )
        try:
            return subprocess.Popen(command, **arguments, **options)
        except OSError:
            if sys.platform != "win32":
                raise
            # leaving the job is not allowed everywhere; the run then starts without it
            options["creationflags"] &= ~CREATE_BREAKAWAY_FROM_JOB
            return subprocess.Popen(command, **arguments, **options)


def start_run(settings, home=None, extra_env=None, program=None, limit=MAX_RECENT_RUNS):
    """
    Start `bigfish-pypeline batch` on the settings in a process of its own, and
    add the run to the list of runs started. Returns the run's id, for
    `watch_run` and `cancel_run`.

    settings: a Config, or the path of a settings file. The settings are saved
        with every folder written in full, as `settings.yaml` in the run's
        folder in the program's folder, and that file is given to the command.
        A settings file that cannot be read raises ConfigError, and nothing is
        started.
    home: the program's folder (see `runs_home`).
    extra_env: environment variables added for the command only, for example
        an OMERO session key. They are written in no file.
    program: the command that runs `bigfish-pypeline` (default: the Python
        that runs this program, `-m bigfish_pypeline.cli`); used by the tests.
    limit: the most runs kept in the list.

    The run keeps going when this program ends, when its window is closed and
    when Ctrl+C is pressed in it; only a cancel stops it. Everything the
    command prints goes to `output.txt` in the run's folder in the program's
    folder, so that a run that ends before it has a run folder still gives its
    message (see `watch_run`).
    """
    config = _settings_to_save(settings)
    home = runs_home(home)
    run_id = _new_run_id()
    folder = _run_folder_of(home, run_id)
    folder.mkdir(parents=True)
    settings_file = folder / SETTINGS_NAME

    environment = dict(os.environ)
    environment.update({str(name): str(value) for name, value in (extra_env or {}).items()})
    # What the command prints reaches the file at once, in UTF-8 on every system.
    environment["PYTHONUNBUFFERED"] = "1"
    environment["PYTHONIOENCODING"] = "utf-8"
    command = [*(program or BATCH_PROGRAM), "batch", str(settings_file)]
    try:
        save_config(config, settings_file)
        process = _start_process(command, folder, folder / OUTPUT_NAME, environment)
    except BaseException:
        shutil.rmtree(folder, ignore_errors=True)
        raise
    with _started_lock:
        _started[run_id] = process

    try:
        created = psutil.Process(process.pid).create_time()
    except psutil.Error:
        created = None
    try:
        output_folder = str(outputs.output_root(config))
    except Exception:
        output_folder = None
    record = {
        "run_id": run_id,
        "name": config.run.name,
        "started": _now_text(),
        "settings_file": str(settings_file),
        "source": None if isinstance(settings, Config) else os.path.abspath(Path(settings).expanduser()),
        "output_folder": output_folder,
        "pid": process.pid,
        "process_started": created,
    }
    _write_replacing(folder / RECORD_NAME, json.dumps(record, indent=2) + "\n")
    _remember_run(home, {key: record[key] for key in (
        "run_id", "name", "started", "settings_file", "source", "output_folder")}, limit=limit)
    return run_id


# ---------------------------------------------------------------------------
# Watching a run
# ---------------------------------------------------------------------------


def _process_alive(record):
    """True while the process of a run is running; False once it has ended.
    The time it started is compared too, so that another process given the same
    number later is not taken for it."""
    run_id = record.get("run_id")
    with _started_lock:
        process = _started.get(run_id)
    if process is not None:
        # notes the end of a process this program started
        if process.poll() is not None:
            return False
    pid = record.get("pid")
    if not isinstance(pid, int):
        return False
    try:
        found = psutil.Process(pid)
        if found.status() == psutil.STATUS_ZOMBIE:
            return False
        created = record.get("process_started")
        if created is not None and abs(found.create_time() - float(created)) > 1:
            return False
        return True
    except psutil.AccessDenied:
        return True
    except psutil.Error:
        return False


def _find_run_folder(folder):
    """The run folder named in the command's output in `folder`, or None."""
    for text in (_read_text(folder / OUTPUT_NAME, READ_LIMIT_BYTES),
                 _read_text(folder / OUTPUT_NAME, READ_LIMIT_BYTES, tail=True)):
        if not text:
            continue
        # a last line without its end may still be being written
        for line in text.splitlines(keepends=True):
            if line.startswith(RUN_FOLDER_PREFIX) and line.endswith("\n"):
                path = line[len(RUN_FOLDER_PREFIX):].strip()
                if path:
                    return Path(path)
    return None


# A line of run.log starts with its time; the further lines of the same entry are indented.
_LOG_TIME = re.compile(r"\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2}  ")
_ERROR_DETAILS_START = "Traceback"


def without_error_details(lines):
    """The lines of a `run.log` without the details Python gives of a problem (the entry
    that starts with "Traceback" and the lines under it). The plain line of each problem,
    which the runner writes as an entry of its own, stays, as do the further lines of any
    other entry. Lines before the first time, left from an entry cut off, are dropped."""
    kept = []
    dropping = True
    for line in lines:
        found = _LOG_TIME.match(line)
        if found:
            dropping = line[found.end():].startswith(_ERROR_DETAILS_START)
        if not dropping:
            kept.append(line)
    return kept


def _log_tail(run_folder, n_lines):
    text = _read_text(run_folder / batch.LOG_NAME, READ_LIMIT_BYTES, tail=True)
    if not text or n_lines <= 0:
        return []
    return without_error_details(text.splitlines())[-n_lines:]


def _read_table(path):
    """The text of one table of a run folder, or None."""
    return _read_text(path)


def _failed_rows(text):
    """The failed channels of an images table, as dicts of image, channel and reason."""
    failures = []
    if not text:
        return failures
    try:
        for row in csv.DictReader(text.splitlines()):
            if row.get("status") == "failed":
                try:
                    channel = int(row.get("channel", ""))
                except ValueError:
                    channel = row.get("channel")
                failures.append({"image": row.get("image", ""), "channel": channel,
                                 "reason": row.get("reason", "")})
    except csv.Error:
        pass
    return failures


def _file_identity(path):
    """(time last changed in ns, size) of a file, or None when it is not there."""
    try:
        found = path.stat()
    except OSError:
        return None
    return found.st_mtime_ns, found.st_size


class _HeldFailures:
    """What was already read of the failures of one run folder.

    combined: (identity, failures) of `images.csv` once it was read, else None.
    files: for each `_images.csv` of `per_image/` already read, by name:
        (identity, failures).
    """

    def __init__(self):
        self.combined = None
        self.files = {}

    def in_order(self):
        """The failures of the per-image files held, in the order the images ended."""
        names = sorted(self.files, key=lambda name: (self.files[name][0][0], name))
        return [failure for name in names for failure in self.files[name][1]]

    def count(self):
        return sum(len(entry[1]) for entry in self.files.values())


# The failures read of the last few run folders watched, so that a call reads only
# what is new; the oldest is let go when another run folder is watched.
HELD_RUN_FOLDERS = 4
_held = {}
_held_lock = threading.Lock()


def _held_for(run_folder):
    key = str(run_folder)
    with _held_lock:
        held = _held.pop(key, None) or _HeldFailures()
        _held[key] = held
        while len(_held) > HELD_RUN_FOLDERS:
            del _held[next(iter(_held))]
    return held


def _failures(run_folder, progress=None):
    """
    Failed channels so far, from `images.csv` once it is written, else from the
    `_images.csv` of each image that has ended, in the order they ended.

    What was read before is kept, so that the cost of a call does not grow with
    the number of finished images: no per-image file is read while the number
    of failed channels in `progress` (a dict of progress.json) is 0 or equals the
    number already held. Otherwise `per_image/` is listed once and only the
    files not read before are read. A per-image file is normally written once;
    it is removed or written again only when an image in progress is discarded
    (a cancel, a stop, or a worker that stopped), which is caught by checking
    the files already held when the counts do not agree.
    """
    held = _held_for(run_folder)
    with _held_lock:
        combined = run_folder / "images.csv"
        identity = _file_identity(combined)
        if identity is not None:
            if held.combined is None or held.combined[0] != identity:
                held.combined = (identity, _failed_rows(_read_table(combined)))
                held.files = {}
            return [dict(failure) for failure in held.combined[1]]

        expected = None
        if isinstance(progress, dict) and isinstance(progress.get("channels"), dict):
            expected = progress["channels"].get("failed")
        if isinstance(expected, int) and (expected == 0 or expected == held.count()):
            if expected == 0:
                held.files = {}
            return [dict(failure) for failure in held.in_order()]

        per_image = run_folder / outputs.PER_IMAGE_FOLDER_NAME
        try:
            names = {path.name for path in per_image.glob("*_images.csv")}
        except OSError:
            names = set()
        for name in list(held.files):
            if name not in names:
                del held.files[name]
        for name in sorted(names - set(held.files)):
            path = per_image / name
            identity = _file_identity(path)
            if identity is not None:
                held.files[name] = (identity, _failed_rows(_read_table(path)))
        if isinstance(expected, int) and expected != held.count():
            # a file read before may have been written again
            for name, (identity, _) in list(held.files.items()):
                path = per_image / name
                now = _file_identity(path)
                if now is None:
                    del held.files[name]
                elif now != identity:
                    held.files[name] = (now, _failed_rows(_read_table(path)))
        return [dict(failure) for failure in held.in_order()]


def _run_info(run_folder):
    text = _read_text(run_folder / outputs.RUN_INFO_NAME)
    if text is None:
        return None
    try:
        info = yaml.safe_load(text)
    except yaml.YAMLError:
        return None
    return info if isinstance(info, dict) else None


def _output_tail(folder):
    text = _read_text(folder / OUTPUT_NAME, READ_LIMIT_BYTES, tail=True) or ""
    return "\n".join(text.rstrip().splitlines()[-OUTPUT_TAIL_LINES:])


def _limit_text(seconds):
    if seconds >= 60 and seconds % 60 == 0:
        minutes = int(seconds // 60)
        return "a minute" if minutes == 1 else f"{minutes} minutes"
    return f"{seconds:g} seconds"


def _write_cancel_file(run_folder):
    try:
        (run_folder / batch.CANCEL_NAME).write_text("", encoding="utf-8")
        return True
    except OSError:
        return False


def watch_run(run_id, home=None, stale_after_s=STALE_AFTER_S, log_lines=LOG_TAIL_LINES):
    """
    What a page shows of a run started with `start_run`, as a RunView; meant to
    be called every few seconds. Never raises because a file is being written.

    The state is:
    - STARTING while the command is getting ready (no run folder yet, or no
      progress.json yet);
    - RUNNING only while progress.json says so and was written less than
      `stale_after_s` seconds ago, and the command's process has not ended;
    - FINISHED, CANCELLED or STOPPED once progress.json says so, with the
      runner's message;
    - STOPPED, with a plain message, when the process ended or progress.json
      is older than `stale_after_s` while it still says running (a run whose
      program was ended);
    - NOT_STARTED when the command ended without making a run folder (settings
      refused, output folder not writable, no image usable...): the message is
      what the command printed;
    - MISSING when the run folder, or the run's record, is no longer there.

    A cancel asked for before the run folder was known is written here as
    soon as the folder is known.
    """
    folder = _run_folder_of(home, run_id)
    record = _read_json(folder / RECORD_NAME) if _valid_run_id(run_id) else None
    if record is None:
        return RunView(run_id=str(run_id), name="", state=MISSING,
                       message=RECORD_MISSING_MESSAGE.format(folder=folder))
    view = RunView(run_id=str(run_id), name=str(record.get("name", "")), state=STARTING)
    view.cancel_asked = (folder / CANCEL_ASKED_NAME).exists()
    view.output = _output_tail(folder)
    alive = _process_alive(record)
    run_folder = _find_run_folder(folder)
    view.run_folder = run_folder

    if run_folder is None:
        if not alive:
            # read again: the folder may have been named just before the process ended
            run_folder = view.run_folder = _find_run_folder(folder)
        if run_folder is None:
            if not alive:
                view.state = NOT_STARTED
                view.output = _output_tail(folder)
                view.message = view.output or NO_MESSAGE
            return view

    if not run_folder.is_dir():
        view.state = MISSING
        view.message = RUN_FOLDER_MISSING_MESSAGE.format(folder=run_folder)
        return view

    progress_path = run_folder / batch.PROGRESS_NAME
    progress = _read_json(progress_path)
    try:
        age = time.time() - progress_path.stat().st_mtime
    except OSError:
        age = None
    view.progress = progress
    view.log_tail = _log_tail(run_folder, log_lines)
    view.failures = _failures(run_folder, progress)

    status = progress.get("status") if isinstance(progress, dict) else None
    if status in (FINISHED, CANCELLED, STOPPED):
        view.state = status
        view.message = str(progress.get("message", ""))
    elif status == RUNNING:
        if not alive:
            view.state = STOPPED
            view.message = ENDED_UNEXPECTEDLY_MESSAGE
        elif age is not None and age > stale_after_s:
            view.state = STOPPED
            view.message = NOT_UPDATED_MESSAGE.format(limit=_limit_text(stale_after_s))
        else:
            view.state = RUNNING
    elif not alive:
        # no progress.json: the run ended before its first one
        info = _run_info(run_folder) or {}
        if info.get("status") in (FINISHED, CANCELLED, STOPPED):
            view.state = info["status"]
            view.message = str(info.get("message", ""))
        else:
            view.state = STOPPED
            view.message = view.output or ENDED_UNEXPECTEDLY_MESSAGE

    if view.active and view.cancel_asked and not (run_folder / batch.CANCEL_NAME).exists():
        _write_cancel_file(run_folder)
    return view


def running_app_run(home=None, stale_after_s=STALE_AFTER_S):
    """
    The RunView of a run started with `start_run` on this computer that is
    still starting or running, or None. A page switches its Start button off
    while this is not None. Runs started from the command line are not counted.
    """
    for entry in _read_runs_list(home):
        record = _read_json(_run_folder_of(home, entry["run_id"]) / RECORD_NAME)
        if record is None or not _process_alive(record):
            continue
        view = watch_run(entry["run_id"], home=home, stale_after_s=stale_after_s, log_lines=0)
        if view.active:
            return view
    return None


# ---------------------------------------------------------------------------
# Cancelling a run
# ---------------------------------------------------------------------------


def _pass_on_cancel(home, run_id, record, interval_s=0.5):
    """Write the `cancel` file as soon as the run folder is known, while this
    program runs; `watch_run` does the same when it is called later."""
    folder = _run_folder_of(home, run_id)
    while True:
        run_folder = _find_run_folder(folder)
        if run_folder is not None:
            if run_folder.is_dir():
                _write_cancel_file(run_folder)
            return
        if not _process_alive(record):
            return
        time.sleep(interval_s)


def cancel_run(run_id, home=None):
    """
    Cancel a run started with `start_run`, through the `cancel` file of its run
    folder; the runner notices it within about a second. No process is
    stopped by its number.

    Returns CANCEL_SENT when the file is written, CANCEL_WAITING when the run
    has no run folder yet (the file is written as soon as the folder is known,
    by this program while it runs and by `watch_run`), or CANCEL_NOT_RUNNING
    when the run has already ended.
    """
    if not _valid_run_id(run_id):
        return CANCEL_NOT_RUNNING
    home = runs_home(home)
    folder = _run_folder_of(home, run_id)
    record = _read_json(folder / RECORD_NAME)
    if record is None:
        return CANCEL_NOT_RUNNING
    view = watch_run(run_id, home=home, log_lines=0)
    if not view.active:
        return CANCEL_NOT_RUNNING
    try:
        (folder / CANCEL_ASKED_NAME).write_text(_now_text() + "\n", encoding="utf-8")
    except OSError:
        pass
    if view.run_folder is not None:
        return CANCEL_SENT if _write_cancel_file(view.run_folder) else CANCEL_NOT_RUNNING
    threading.Thread(target=_pass_on_cancel, args=(home, run_id, record), daemon=True,
                     name=f"cancel {run_id}").start()
    return CANCEL_WAITING
