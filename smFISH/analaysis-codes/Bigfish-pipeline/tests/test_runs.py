"""Tests for starting, watching and cancelling a batch run from another program (`runs`).

Runs are made with the real command on small generated images. Runs that must
last are made with a small program that runs the command with the stand-in image
function of the batch tests (`batch_helpers`), and that can wait for a file
before the command starts. No test writes into the real home folder, and every
test ends with no process of its own left.
"""

import hashlib
import json
import os
import signal
import subprocess
import sys
import textwrap
import time
from pathlib import Path

import pandas as pd
import psutil
import pytest
import yaml

from bigfish_pypeline import batch, runs
from bigfish_pypeline.config import ConfigError, apply_overrides, save_config
from test_batch_run import local_config, tiny_images
from test_cli import write_config, write_image

TESTS = Path(__file__).parent
WAIT_S = 90
SECRET = "secret-value-7f3a9c"

# The command with the stand-in image function. With RUNS_TEST_GO set, it waits for
# that file before it starts; with RUNS_TEST_REPORT set, it writes there a checksum
# of RUNS_TEST_SECRET as it found it in its environment.
STAND_IN_COMMAND = textwrap.dedent(
    """
    import functools
    import hashlib
    import os
    import sys
    import time
    from pathlib import Path

    sys.path.insert(0, sys.argv[1])
    from batch_helpers import fake_process_image
    from bigfish_pypeline import batch, cli

    if __name__ == "__main__":
        go = os.environ.get("RUNS_TEST_GO")
        if go:
            end = time.monotonic() + 120
            while not Path(go).exists() and time.monotonic() < end:
                time.sleep(0.05)
        report = os.environ.get("RUNS_TEST_REPORT")
        if report:
            secret = os.environ.get("RUNS_TEST_SECRET", "")
            Path(report).write_text(hashlib.sha256(secret.encode()).hexdigest(), encoding="utf-8")
        cli.run_batch = functools.partial(batch.run_batch, image_function=fake_process_image)
        sys.exit(cli.main(sys.argv[2:]))
    """
)

# A program that starts a run and prints its id. With "wait" it then waits, so that it
# can be interrupted; otherwise it ends at once.
STARTER = textwrap.dedent(
    """
    import json
    import sys
    import time

    from bigfish_pypeline import runs

    if __name__ == "__main__":
        task = json.loads(sys.argv[1])
        run_id = runs.start_run(task["settings"], program=task["program"], extra_env=task["extra_env"])
        print(run_id, flush=True)
        if task["wait"]:
            time.sleep(120)
    """
)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module", autouse=True)
def real_home_untouched():
    """The program's folder in the real home folder is not made or changed by these tests."""
    real = Path.home() / runs.HOME_FOLDER_NAME

    def state():
        if not real.exists():
            return None
        return sorted((str(path), path.stat().st_mtime) for path in real.rglob("*"))

    before = state()
    yield
    assert state() == before


@pytest.fixture(autouse=True)
def home(tmp_path, monkeypatch):
    """The program's folder of each test, given through the environment variable."""
    folder = tmp_path / "home"
    monkeypatch.setenv(runs.HOME_VARIABLE, str(folder))
    return folder


def started_pids(home):
    pids = []
    for record in (home / runs.RUNS_FOLDER_NAME).glob(f"*/{runs.RECORD_NAME}"):
        pid = json.loads(record.read_text(encoding="utf-8")).get("pid")
        if pid:
            pids.append(pid)
    return pids


def own_processes(tmp_path):
    """Running processes whose command line names a file of this test."""
    found = []
    for process in psutil.process_iter(["cmdline"]):
        try:
            if any(str(tmp_path) in part for part in process.info["cmdline"] or []):
                if process.status() != psutil.STATUS_ZOMBIE:
                    found.append(process)
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            continue
    return found


def caffeinate_for(pids):
    found = []
    for process in psutil.process_iter(["name", "cmdline"]):
        try:
            command = process.info["cmdline"] or []
            if process.info["name"] == "caffeinate" and command[-2:-1] == ["-w"] and int(command[-1]) in pids:
                found.append(process)
        except (psutil.NoSuchProcess, psutil.AccessDenied, ValueError):
            continue
    return found


@pytest.fixture(autouse=True)
def no_process_left(tmp_path, home):
    """Every run of a test has ended by the end of the test, with no `caffeinate` left."""
    yield
    pids = started_pids(home)
    end = time.monotonic() + 15
    left = own_processes(tmp_path)
    while left and time.monotonic() < end:
        time.sleep(0.2)
        left = own_processes(tmp_path)
    awake = caffeinate_for(pids)
    for process in left + awake:
        try:
            for child in process.children(recursive=True):
                child.kill()
            process.kill()
        except psutil.NoSuchProcess:
            pass
    assert not left, [process.info["cmdline"] for process in left]
    assert not awake


def stand_in_program(tmp_path):
    script = tmp_path / "scripts" / "stand_in_command.py"
    script.parent.mkdir(exist_ok=True)
    script.write_text(STAND_IN_COMMAND, encoding="utf-8")
    return [sys.executable, str(script), str(TESTS)]


def stand_in_settings(tmp_path, names, workers=1):
    """A settings file for tiny images whose names tell the stand-in what to do."""
    folder = tiny_images(tmp_path / "input", names)
    path = tmp_path / "settings" / "stand_in.yaml"
    path.parent.mkdir(exist_ok=True)
    save_config(local_config(folder, tmp_path / "out", workers=workers), path)
    return path


def wait_for(run_id, states, check=None, seconds=WAIT_S, **arguments):
    """Watch a run until its state is one of `states` (and `check(view)` holds)."""
    end = time.monotonic() + seconds
    while True:
        view = runs.watch_run(run_id, **arguments)
        if view.state in states and (check is None or check(view)):
            return view
        assert time.monotonic() < end, f"state {view.state}, message {view.message}, output:\n{view.output}"
        time.sleep(0.1)


def record(home, run_id):
    return json.loads((home / runs.RUNS_FOLDER_NAME / run_id / runs.RECORD_NAME).read_text(encoding="utf-8"))


def files_holding(text, *folders):
    found = []
    for folder in folders:
        for path in Path(folder).rglob("*"):
            if path.is_file() and text.encode() in path.read_bytes():
                found.append(path)
    return found


def start_from_starter(tmp_path, settings, program=None, extra_env=None, wait=False):
    """Start a run from another program; returns (that program, the run id)."""
    script = tmp_path / "scripts" / "starter.py"
    script.parent.mkdir(exist_ok=True)
    script.write_text(STARTER, encoding="utf-8")
    task = {"settings": str(settings), "program": program, "extra_env": extra_env or {}, "wait": wait}
    starter = subprocess.Popen(
        [sys.executable, str(script), json.dumps(task)], cwd=tmp_path,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, start_new_session=True,
    )
    line = starter.stdout.readline().strip()
    assert line, starter.stderr.read()
    return starter, line


def finished_table(run_folder, name):
    table = pd.read_csv(run_folder / name, keep_default_na=False)
    return table.drop(columns=[column for column in ("runtime_s",) if column in table])


# ---------------------------------------------------------------------------
# A run started this way
# ---------------------------------------------------------------------------


def test_started_run_gives_the_files_of_the_command(tmp_path, home):
    """A run started by a program that ends at once goes on to the end, and gives the
    files of `bigfish-pypeline batch` run directly; its failures and record are shown."""
    folder = tmp_path / "input"
    folder.mkdir()
    for seed, name in enumerate(("a_1", "a_2")):
        write_image(folder / f"{name}.tif", seed=seed)
    damaged = folder / "a_2.tif"
    damaged.write_bytes(damaged.read_bytes()[:3000])
    settings = write_config(tmp_path / "settings.yaml", folder)

    direct = subprocess.run(
        [sys.executable, "-m", "bigfish_pypeline.cli", "batch", str(settings)],
        cwd=tmp_path, capture_output=True, text=True, timeout=WAIT_S,
    )
    assert direct.returncode == 0, direct.stderr
    direct_folder = Path(direct.stdout.splitlines()[0][len("Run folder: "):])

    starter, run_id = start_from_starter(tmp_path, settings)
    assert starter.wait(timeout=WAIT_S) == 0
    view = wait_for(run_id, [runs.FINISHED, runs.STOPPED, runs.NOT_STARTED])
    assert view.state == runs.FINISHED, view.message
    started_folder = view.run_folder
    assert started_folder != direct_folder and started_folder.parent == direct_folder.parent

    # the same files and tables
    def contents(run_folder):
        return sorted(str(path.relative_to(run_folder)) for path in run_folder.rglob("*"))

    assert contents(started_folder) == contents(direct_folder)
    for name in ("images.csv", "spots.csv"):
        pd.testing.assert_frame_equal(finished_table(started_folder, name), finished_table(direct_folder, name))
    assert (started_folder / "run_config.yaml").read_text(encoding="utf-8") == \
        (direct_folder / "run_config.yaml").read_text(encoding="utf-8")

    # what the page shows
    message = "The run finished: 2 images processed; 2 channels failed. " + batch.SEE_TABLES
    assert view.message == message
    assert view.progress["status"] == "finished" and view.progress["n_finished"] == 2
    assert view.log_tail[-1].endswith(message)
    assert 10 < len(view.log_tail) <= runs.LOG_TAIL_LINES
    images = pd.read_csv(started_folder / "images.csv", keep_default_na=False)
    failed = images[images["status"] == "failed"]
    assert view.failures == [
        {"image": "a_2", "channel": int(row.channel), "reason": row.reason} for row in failed.itertuples()
    ]
    assert len(view.failures) == 2
    assert view.output.splitlines()[-1] == message
    assert not view.cancel_asked

    # the program's folder
    run_home = home / runs.RUNS_FOLDER_NAME / run_id
    assert sorted(path.name for path in run_home.iterdir()) == [
        runs.OUTPUT_NAME, runs.RECORD_NAME, runs.SETTINGS_NAME]
    info = yaml.safe_load((started_folder / "run_info.yaml").read_text(encoding="utf-8"))
    assert info["settings_file"] == str(run_home / runs.SETTINGS_NAME)
    assert info["status"] == "finished"
    [recent] = runs.recent_runs()
    assert recent.run_id == run_id
    assert recent.name == "cli_test"
    assert recent.source == settings
    assert recent.settings_file == run_home / runs.SETTINGS_NAME
    assert recent.run_folder == started_folder and not recent.run_folder_missing
    assert recent.output_folder == folder / "bigfish_results"
    assert runs.running_app_run() is None
    assert runs.cancel_run(run_id) == runs.CANCEL_NOT_RUNNING
    assert not (started_folder / batch.CANCEL_NAME).exists()


@pytest.mark.skipif(sys.platform == "win32", reason="Ctrl+C and a closed window are sent as POSIX signals")
def test_run_outlives_an_interrupted_starter(tmp_path, home):
    """Ctrl+C and a closed window reach the program that started the run, not the run.
    The run is shown starting, then running with its failures so far; while it runs no
    other run can start from the app; a cancel ends it."""
    settings = stand_in_settings(tmp_path, ["a_key_in_error", "b_slow"])
    go = tmp_path / "go"
    starter, run_id = start_from_starter(
        tmp_path, settings, program=stand_in_program(tmp_path),
        extra_env={"RUNS_TEST_GO": str(go)}, wait=True,
    )
    os.killpg(starter.pid, signal.SIGINT)
    os.killpg(starter.pid, signal.SIGHUP)
    assert starter.wait(timeout=WAIT_S) != 0

    view = runs.watch_run(run_id)
    assert view.state == runs.STARTING and view.run_folder is None
    assert psutil.pid_exists(record(home, run_id)["pid"])
    assert runs.running_app_run().run_id == run_id

    go.write_text("", encoding="utf-8")
    view = wait_for(run_id, [runs.RUNNING], check=lambda found: len(found.failures) == 2)
    assert view.failures == [
        {"image": "a_key_in_error", "channel": channel,
         "reason": "RuntimeError: the server refused session None"} for channel in (0, 1)
    ]
    assert view.progress["in_progress"] == ["b_slow"]
    assert any("b_slow: started" in line for line in view.log_tail)
    assert runs.running_app_run().run_id == run_id

    assert runs.cancel_run(run_id) == runs.CANCEL_SENT
    view = wait_for(run_id, [runs.CANCELLED, runs.STOPPED, runs.FINISHED])
    assert view.state == runs.CANCELLED
    assert view.message.startswith("The run was cancelled (a `cancel` file was found in the run folder).")
    assert view.cancel_asked
    assert runs.running_app_run() is None


def test_cancel_before_the_run_folder_is_known(tmp_path, home):
    """A cancel asked for while the command is getting ready is written in the run
    folder as soon as it is known, without the run being watched. Extra environment
    variables reach the command and are written in no file."""
    folder = tiny_images(tmp_path / "input", ["a_slow"])
    config = local_config(folder, tmp_path / "out")
    go, report = tmp_path / "go", tmp_path / "report.txt"
    run_id = runs.start_run(config, program=stand_in_program(tmp_path), extra_env={
        "RUNS_TEST_GO": str(go), "RUNS_TEST_REPORT": str(report), "RUNS_TEST_SECRET": SECRET,
    })
    assert runs.cancel_run(run_id) == runs.CANCEL_WAITING
    view = runs.watch_run(run_id)
    assert view.state == runs.STARTING and view.cancel_asked

    go.write_text("", encoding="utf-8")
    end = time.monotonic() + WAIT_S
    progress = None
    while progress is None or progress["status"] == "running":
        assert time.monotonic() < end
        time.sleep(0.1)
        found = list((tmp_path / "out").glob(f"*/{batch.PROGRESS_NAME}"))
        if found:
            progress = json.loads(found[0].read_text(encoding="utf-8"))
    assert progress["status"] == "cancelled"

    view = wait_for(run_id, [runs.CANCELLED])
    assert (view.run_folder / batch.CANCEL_NAME).is_file()
    assert recent_source_is_none(run_id)
    assert report.read_text(encoding="utf-8") == hashlib.sha256(SECRET.encode()).hexdigest()
    assert files_holding(SECRET, home, tmp_path / "out") == []


def recent_source_is_none(run_id):
    [recent] = runs.recent_runs()
    return recent.run_id == run_id and recent.source is None


def test_killed_run_is_shown_as_stopped(tmp_path, home):
    settings = stand_in_settings(tmp_path, ["a_slow"])
    run_id = runs.start_run(settings, program=stand_in_program(tmp_path))
    wait_for(run_id, [runs.RUNNING], check=lambda view: view.progress["in_progress"] == ["a_slow"])
    process = psutil.Process(record(home, run_id)["pid"])
    workers = process.children(recursive=True)
    process.kill()
    for worker in workers:
        try:
            worker.kill()
        except psutil.NoSuchProcess:
            pass
    psutil.wait_procs([process, *workers], timeout=10)

    view = runs.watch_run(run_id)
    assert view.state == runs.STOPPED
    assert view.message == runs.ENDED_UNEXPECTEDLY_MESSAGE
    assert view.progress["status"] == "running"
    assert runs.running_app_run() is None
    assert runs.cancel_run(run_id) == runs.CANCEL_NOT_RUNNING
    assert not (view.run_folder / batch.CANCEL_NAME).exists()


def test_run_that_stops_with_a_problem(tmp_path):
    settings = stand_in_settings(tmp_path, ["a", "b_session_ended"])
    run_id = runs.start_run(settings, program=stand_in_program(tmp_path))
    view = wait_for(run_id, [runs.STOPPED, runs.FINISHED, runs.CANCELLED, runs.NOT_STARTED])
    assert view.state == runs.STOPPED
    assert view.message == batch.OMERO_SESSION_ENDED_MESSAGE
    assert view.progress["status"] == "stopped"


def test_run_that_ends_before_it_starts(tmp_path, home):
    folder = tmp_path / "input"
    folder.mkdir()
    write_image(folder / "a.tif")
    config = apply_overrides(local_config(folder, tmp_path / "out"), filter="no_such_image")
    run_id = runs.start_run(config)
    view = wait_for(run_id, [runs.NOT_STARTED, runs.STOPPED, runs.FINISHED])
    assert view.state == runs.NOT_STARTED
    assert view.run_folder is None and view.progress is None
    lines = view.message.splitlines()
    assert lines[0].startswith("Problem: No images in") and "no_such_image" in lines[0]
    assert lines[-1] == "Nothing was run."
    assert runs.recent_runs()[0].run_folder is None
    assert runs.cancel_run(run_id) == runs.CANCEL_NOT_RUNNING
    assert runs.running_app_run() is None
    assert not (tmp_path / "out").exists()


def test_settings_file_that_cannot_be_read(tmp_path, home):
    settings = tmp_path / "broken.yaml"
    settings.write_text("run: [", encoding="utf-8")
    with pytest.raises(ConfigError):
        runs.start_run(settings)
    assert runs.recent_runs() == []


# ---------------------------------------------------------------------------
# Watching runs recorded earlier, without starting a process
# ---------------------------------------------------------------------------


def recorded_run(home, run_folder, pid=None, created=None, name="earlier"):
    """A run in the program's folder, as `start_run` records it, with its run folder named."""
    run_id = runs._new_run_id()
    folder = home / runs.RUNS_FOLDER_NAME / run_id
    folder.mkdir(parents=True)
    (folder / runs.OUTPUT_NAME).write_text(f"Run folder: {run_folder}\n", encoding="utf-8")
    entry = {"run_id": run_id, "name": name, "started": "2026-12-01T10:00:00+00:00",
             "settings_file": str(folder / runs.SETTINGS_NAME), "source": None, "output_folder": None}
    (folder / runs.RECORD_NAME).write_text(
        json.dumps({**entry, "pid": pid, "process_started": created}), encoding="utf-8")
    runs._remember_run(home, entry)
    return run_id


def test_run_not_updated_for_a_while_is_shown_as_stopped(tmp_path, home):
    """A run counts as running only while its progress.json says so and is recent."""
    run_folder = tmp_path / "out" / "run"
    run_folder.mkdir(parents=True)
    progress = run_folder / batch.PROGRESS_NAME
    progress.write_text(json.dumps({"status": "running", "n_images": 3, "n_finished": 1}), encoding="utf-8")
    this_process = psutil.Process()
    run_id = recorded_run(home, run_folder, pid=this_process.pid, created=this_process.create_time())

    assert runs.watch_run(run_id).state == runs.RUNNING
    assert runs.running_app_run().run_id == run_id
    old = time.time() - 5
    os.utime(progress, (old, old))
    view = runs.watch_run(run_id, stale_after_s=2)
    assert view.state == runs.STOPPED
    assert "has not been updated for more than 2 seconds" in view.message
    assert runs.running_app_run(stale_after_s=2) is None
    assert runs.watch_run(run_id).state == runs.RUNNING
    assert "more than a minute" in runs.NOT_UPDATED_MESSAGE.format(limit=runs._limit_text(60))

    # another process that was given the same number later is not taken for the run
    other = recorded_run(home, run_folder, pid=this_process.pid, created=this_process.create_time() - 100)
    assert runs.watch_run(other).state == runs.STOPPED


def test_run_folder_no_longer_there(tmp_path, home):
    gone = tmp_path / "out" / "deleted_run"
    run_id = recorded_run(home, gone)
    view = runs.watch_run(run_id)
    assert view.state == runs.MISSING
    assert str(gone) in view.message
    [recent] = runs.recent_runs()
    assert recent.run_folder == gone and recent.run_folder_missing

    # the run's record in the program's folder removed by hand
    other = recorded_run(home, gone)
    (home / runs.RUNS_FOLDER_NAME / other / runs.RECORD_NAME).unlink()
    assert runs.watch_run(other).state == runs.MISSING
    assert runs.cancel_run(other) == runs.CANCEL_NOT_RUNNING
    assert [recent.run_id for recent in runs.recent_runs()] == [other, run_id]


def test_progress_file_replaced_while_read(tmp_path, home):
    """Reading never fails while the runner replaces progress.json many times a second."""
    run_folder = tmp_path / "out" / "run"
    (run_folder / "per_image").mkdir(parents=True)
    this_process = psutil.Process()
    run_id = recorded_run(home, run_folder, pid=this_process.pid, created=this_process.create_time())
    script = tmp_path / "replace.py"
    script.write_text(textwrap.dedent(f"""
        import json, time
        from bigfish_pypeline import outputs
        end = time.monotonic() + 3
        number = 0
        while time.monotonic() < end:
            number += 1
            text = json.dumps({{"status": "running", "n_finished": number, "padding": "x" * 50000}})
            outputs.write_text_replacing({str(run_folder / batch.PROGRESS_NAME)!r}, text)
    """), encoding="utf-8")
    writer = subprocess.Popen([sys.executable, str(script)])
    try:
        seen = 0
        while writer.poll() is None:
            view = runs.watch_run(run_id)
            if view.progress is not None:
                assert view.state == runs.RUNNING
                assert len(view.progress["padding"]) == 50000
                seen += 1
    finally:
        writer.wait(timeout=WAIT_S)
    assert writer.returncode == 0
    assert seen > 0


# ---------------------------------------------------------------------------
# The list of runs started
# ---------------------------------------------------------------------------


WRITER = textwrap.dedent(
    """
    import sys
    from pathlib import Path
    from bigfish_pypeline import runs

    if __name__ == "__main__":
        home, writer = Path(sys.argv[1]), int(sys.argv[2])
        for number in range(25):
            run_id = f"20261201-00000{writer}-{number:06x}"
            runs._remember_run(home, {"run_id": run_id, "name": str(writer)}, limit=100)
    """
)


def writer_id(writer, number):
    return f"20261201-00000{writer}-{number:06x}"


def test_two_programs_add_runs_at_once(tmp_path, home):
    script = tmp_path / "writer.py"
    script.write_text(WRITER, encoding="utf-8")
    writers = [subprocess.Popen([sys.executable, str(script), str(home), str(writer)]) for writer in (1, 2)]
    reads = 0
    while any(writer.poll() is None for writer in writers):
        if (home / runs.RUNS_LIST_NAME).exists():
            # never half-written
            data = json.loads((home / runs.RUNS_LIST_NAME).read_text(encoding="utf-8"))
            assert isinstance(data["runs"], list)
            reads += 1
    assert [writer.wait(timeout=WAIT_S) for writer in writers] == [0, 0]
    entries = runs._read_runs_list(home)
    ids = [entry["run_id"] for entry in entries]
    assert sorted(ids) == sorted(writer_id(writer, number) for writer in (1, 2) for number in range(25))
    for writer in (1, 2):
        mine = [run_id for run_id in ids if run_id.startswith(writer_id(writer, 0)[:16])]
        assert mine == [writer_id(writer, number) for number in reversed(range(25))]
    assert reads > 0
    assert not list(home.glob("*.tmp"))


def test_list_is_limited_and_old_folders_removed(tmp_path, home):
    ids = [writer_id(1, number) for number in range(5)]
    for run_id in ids:
        (home / runs.RUNS_FOLDER_NAME / run_id).mkdir(parents=True)
        runs._remember_run(home, {"run_id": run_id, "name": "x"}, limit=3)
    assert [entry["run_id"] for entry in runs._read_runs_list(home)] == ids[:1:-1]
    assert sorted(path.name for path in (home / runs.RUNS_FOLDER_NAME).iterdir()) == ids[2:]


@pytest.mark.parametrize("text", ["{not json", "", "[1, 2]", '{"runs": "none"}', "\x00\xff"])
def test_damaged_list_gives_an_empty_list(home, text):
    home.mkdir()
    (home / runs.RUNS_LIST_NAME).write_text(text, encoding="utf-8", errors="ignore")
    assert runs.recent_runs() == []
    assert runs.running_app_run() is None
    runs._remember_run(home, {"run_id": writer_id(1, 0), "name": "x"})
    assert [entry["run_id"] for entry in runs._read_runs_list(home)] == [writer_id(1, 0)]


def test_missing_list_gives_an_empty_list(home):
    assert runs.recent_runs() == []
    assert runs.running_app_run() is None
    assert not home.exists()


def test_program_folder(tmp_path, monkeypatch):
    assert runs.runs_home(tmp_path / "given") == tmp_path / "given"
    assert runs.runs_home() == tmp_path / "home"
    monkeypatch.delenv(runs.HOME_VARIABLE)
    assert runs.runs_home() == Path.home() / ".bigfish-pypeline"
    monkeypatch.setenv(runs.HOME_VARIABLE, "  ")
    assert runs.runs_home() == Path.home() / ".bigfish-pypeline"


# ---------------------------------------------------------------------------
# Failures read only once
# ---------------------------------------------------------------------------


@pytest.fixture(autouse=True)
def nothing_held():
    runs._held.clear()
    yield
    runs._held.clear()


def write_rows(run_folder, image, statuses, when):
    """An image's `_images.csv` with one row per channel, last changed at `when`."""
    per_image = run_folder / "per_image"
    per_image.mkdir(parents=True, exist_ok=True)
    path = per_image / f"{image}_images.csv"
    lines = ["image,channel,status,reason"] + [
        f"{image},{channel},{status},{'cannot read ' + image if status == 'failed' else ''}"
        for channel, status in enumerate(statuses)
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    os.utime(path, (when, when))
    return path


def failures_read_afresh(run_folder):
    """The failures, read from every file, as a page would find them with nothing held."""
    held = dict(runs._held)
    runs._held.clear()
    try:
        return runs._failures(run_folder)
    finally:
        runs._held.clear()
        runs._held.update(held)


@pytest.fixture
def reads(monkeypatch):
    """The names of the tables read, in order."""
    names = []
    real = runs._read_table

    def counted(path):
        names.append(Path(path).name)
        return real(path)

    monkeypatch.setattr(runs, "_read_table", counted)
    return names


def progress_with(failed):
    return {"status": "running", "channels": {"done": 0, "failed": failed, "skipped": 0}}


def test_failures_not_read_again_when_nothing_new(tmp_path, reads):
    run_folder = tmp_path / "run"
    start = time.time() - 100
    for number, (image, statuses) in enumerate([
        ("e", ["done", "done"]), ("b", ["failed", "done"]), ("c", ["done", "done"]),
        ("a", ["failed", "failed"]), ("d", ["done", "done"]),
    ]):
        write_rows(run_folder, image, statuses, start + number)
    expected = [
        {"image": "b", "channel": 0, "reason": "cannot read b"},
        {"image": "a", "channel": 0, "reason": "cannot read a"},
        {"image": "a", "channel": 1, "reason": "cannot read a"},
    ]
    assert runs._failures(run_folder, progress_with(3)) == expected
    assert len(reads) == 5
    reads.clear()
    assert runs._failures(run_folder, progress_with(3)) == expected
    assert reads == []

    # no failure at all: no per-image file is read
    other = tmp_path / "other"
    for number in range(3):
        write_rows(other, f"x{number}", ["done", "done"], start + number)
    assert runs._failures(other, progress_with(0)) == []
    assert reads == []


def test_only_a_new_failure_is_read(tmp_path, reads):
    run_folder = tmp_path / "run"
    start = time.time() - 100
    write_rows(run_folder, "a", ["failed", "done"], start)
    write_rows(run_folder, "b", ["done", "done"], start + 1)
    first = runs._failures(run_folder, progress_with(1))
    reads.clear()
    write_rows(run_folder, "c", ["done", "failed"], start + 2)
    found = runs._failures(run_folder, progress_with(2))
    assert reads == ["c_images.csv"]
    assert found == first + [{"image": "c", "channel": 1, "reason": "cannot read c"}]
    assert found == failures_read_afresh(run_folder)

    # an image discarded and marked failed again (a worker that stopped) is read again
    reads.clear()
    write_rows(run_folder, "b", ["failed", "failed"], start + 3)
    found = runs._failures(run_folder, progress_with(4))
    assert reads == ["b_images.csv"]
    assert found == failures_read_afresh(run_folder)
    assert [failure["image"] for failure in found] == ["a", "c", "b", "b"]


def test_failures_after_a_restart_and_for_another_run_folder(tmp_path, reads):
    start = time.time() - 100
    first, second = tmp_path / "first", tmp_path / "second"
    write_rows(first, "a", ["failed", "done"], start)
    write_rows(second, "z", ["done", "failed"], start)
    expected_first = runs._failures(first, progress_with(1))
    expected_second = runs._failures(second, progress_with(1))
    assert expected_first != expected_second

    write_rows(first, "b", ["failed", "failed"], start + 1)
    # the app started again in the middle of the run: nothing held
    runs._held.clear()
    reads.clear()
    found = runs._failures(first, progress_with(3))
    assert sorted(reads) == ["a_images.csv", "b_images.csv"]
    assert found == expected_first + [
        {"image": "b", "channel": channel, "reason": "cannot read b"} for channel in (0, 1)]
    assert runs._failures(second, progress_with(1)) == expected_second

    # without progress.json every new file is read once
    assert runs._failures(first, None) == found

    # many run folders watched: only the latest few are held
    for number in range(runs.HELD_RUN_FOLDERS + 2):
        runs._failures(tmp_path / f"many_{number}", progress_with(0))
    assert len(runs._held) == runs.HELD_RUN_FOLDERS


def test_combined_table_read_once(tmp_path, reads):
    run_folder = tmp_path / "run"
    write_rows(run_folder, "a", ["failed", "done"], time.time() - 10)
    (run_folder / "images.csv").write_text(
        "image,channel,status,reason\na,0,failed,cannot read a\na,1,done,\nb,0,failed,gone\n", encoding="utf-8")
    expected = [{"image": "a", "channel": 0, "reason": "cannot read a"},
                {"image": "b", "channel": 0, "reason": "gone"}]
    assert runs._failures(run_folder, progress_with(2)) == expected
    assert reads == ["images.csv"]
    assert runs._failures(run_folder, progress_with(2)) == expected
    assert reads == ["images.csv"]


# ---------------------------------------------------------------------------
# Run ids that come from outside
# ---------------------------------------------------------------------------


def test_run_ids_that_name_other_folders_are_refused(tmp_path, home):
    outside = tmp_path / "outside"
    outside.mkdir()
    (outside / "keep.txt").write_text("kept", encoding="utf-8")
    (home / runs.RUNS_FOLDER_NAME).mkdir(parents=True)
    bad = "../../outside"
    assert (home / runs.RUNS_FOLDER_NAME / bad).resolve() == outside.resolve()
    entries = [{"run_id": bad, "name": "bad"}, {"run_id": writer_id(1, 1), "name": "good"}]
    (home / runs.RUNS_LIST_NAME).write_text(json.dumps({"runs": entries}), encoding="utf-8")
    assert [recent.run_id for recent in runs.recent_runs()] == [writer_id(1, 1)]
    assert runs.watch_run(bad).state == runs.MISSING
    assert runs.cancel_run(bad) == runs.CANCEL_NOT_RUNNING
    with pytest.raises(ValueError):
        runs._remember_run(home, {"run_id": bad, "name": "bad"})

    empty = tmp_path / "empty"
    empty.mkdir()
    run_id = runs.start_run(local_config(empty, tmp_path / "out"), limit=1)
    wait_for(run_id, [runs.NOT_STARTED])
    assert [recent.run_id for recent in runs.recent_runs()] == [run_id]
    assert (outside / "keep.txt").read_text(encoding="utf-8") == "kept"
    assert bad not in (home / runs.RUNS_LIST_NAME).read_text(encoding="utf-8")



def test_log_lines_are_given_without_the_details_of_a_problem(tmp_path):
    """The plain line of a problem stays; Python's own details under "Traceback" do not."""
    stamp = "2026-12-01 19:22:49  "
    under = " " * len(stamp)
    lines = [
        under + 'File "io.py", line 211, in _damaged_file_check',
        under + "ImageReadError: cut off at the start of what was read",
        stamp + "crop_15: image failed: crop_15.tif: the file is damaged or incomplete",
        stamp + "Traceback (most recent call last):",
        under + '  File "io.py", line 202, in _damaged_file_check',
        under + "",
        under + "During handling of the above exception, another exception occurred:",
        under + "Traceback (most recent call last):",
        under + "bigfish_pypeline.io.ImageReadError: crop_15.tif: the file is damaged or incomplete",
        stamp + "crop_15: failed: crop_15.tif: the file is damaged or incomplete",
        stamp + "Images (2), in the order they are processed:",
        under + "1. a.tif",
        under + "2. b.tif",
        stamp + "crop_16: started",
    ]
    kept = [lines[2], *lines[9:]]
    assert runs.without_error_details(lines) == kept
    run_folder = tmp_path / "run"
    run_folder.mkdir()
    (run_folder / batch.LOG_NAME).write_text("\n".join(lines) + "\n", encoding="utf-8")
    assert runs._log_tail(run_folder, 30) == kept
    assert runs._log_tail(run_folder, 2) == kept[-2:]
    assert runs._log_tail(run_folder, 0) == []
