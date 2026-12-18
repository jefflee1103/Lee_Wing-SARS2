"""Tests for the helpers of the app that are not screen: typed paths, the folder dialog, pictures
for display, the results of each step kept for a session, and reading one image at a time.

No dialog is opened and no browser is started: the folder dialog is tested with stand-ins for
its helper process."""

import copy
import gc
import os
import signal
import subprocess
import sys
import textwrap
import threading
import time
import weakref
from pathlib import Path

import numpy as np
import pytest

from bigfish_pypeline import app_tools, folder_dialog
from bigfish_pypeline.app_tools import EarlierStepNeeded, StepResults

# ---------------------------------------------------------------------------
# A typed path
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("text", [
    "/data/images",
    "  /data/images  ",
    '"/data/images"',
    "'/data/images'",
    '  "  /data/images  "  ',
    "“/data/images”",
])
def test_quotes_and_spaces_around_a_path_are_removed(text):
    assert app_tools.typed_path(text) == Path("/data/images")


def test_spaces_and_accents_inside_a_path_are_kept():
    path = app_tools.typed_path('"/données/Équipe Étienne/mes images"')
    assert path == Path("/données/Équipe Étienne/mes images")
    assert app_tools.typed_path("/données/日本語 フォルダ") == Path("/données/日本語 フォルダ")


def test_a_tilde_stands_for_the_home_folder(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("USERPROFILE", str(tmp_path))
    assert app_tools.typed_path("~") == tmp_path
    assert app_tools.typed_path('  "~/my images"') == tmp_path / "my images"


@pytest.mark.parametrize("text", [None, "", "   ", '""', "''", '" "'])
def test_empty_text_gives_no_path(text):
    assert app_tools.typed_path(text) is None


def test_a_path_object_is_accepted(tmp_path):
    assert app_tools.typed_path(tmp_path) == tmp_path


def test_an_existing_folder_with_spaces_and_accents_is_accepted(tmp_path):
    folder = tmp_path / "Équipe Étienne – mes images"
    folder.mkdir()
    for text in (str(folder), f'  "{folder}"  ', f"'{folder}'"):
        check = app_tools.check_folder(text)
        assert check.ok and check.problem is None
        assert check.path == folder


def test_empty_text_is_no_folder_given_not_a_problem_with_the_current_folder():
    for text in ("", "   ", '""', None):
        check = app_tools.check_folder(text)
        assert not check.ok
        assert check.path is None
        assert check.problem == "No folder given."


def test_a_missing_folder_is_named_in_one_sentence(tmp_path):
    check = app_tools.check_folder(f'"{tmp_path / "no such folder"}"')
    assert not check.ok
    assert check.problem == f"The folder `{tmp_path / 'no such folder'}` was not found."
    assert "\n" not in check.problem


def test_a_file_given_for_a_folder_is_said_to_be_a_file(tmp_path):
    file = tmp_path / "image.tif"
    file.write_bytes(b"")
    assert app_tools.check_folder(str(file)).problem == f"`{file}` is a file, not a folder."


def test_an_existing_file_is_accepted(tmp_path):
    file = tmp_path / "Mon image été.tif"
    file.write_bytes(b"")
    check = app_tools.check_file(f' "{file}" ')
    assert check.ok and check.path == file


def test_a_missing_file_or_a_folder_given_for_a_file_is_named(tmp_path):
    assert app_tools.check_file(str(tmp_path / "none.tif")).problem == (
        f"The file `{tmp_path / 'none.tif'}` was not found."
    )
    assert app_tools.check_file(str(tmp_path)).problem == f"`{tmp_path}` is a folder, not a file."
    assert app_tools.check_file("").problem == "No file given."


def test_a_name_that_cannot_exist_is_a_missing_folder_and_not_an_error():
    check = app_tools.check_folder("/" + "x" * 5000)
    assert not check.ok and "was not found" in check.problem
    assert not app_tools.check_folder("/data/with\0null").ok


# ---------------------------------------------------------------------------
# The folder dialog
# ---------------------------------------------------------------------------

CHOOSE_FIRST_ARGUMENT = """
import sys
sys.stdout.buffer.write(sys.argv[1].encode("utf-8") + b"\\n")
"""


@pytest.fixture
def stand_in(tmp_path, monkeypatch):
    """Replace the helper process by a short script; no dialog opens."""
    def use(code, name="stand_in.py"):
        script = tmp_path / name
        script.write_text(textwrap.dedent(code), encoding="utf-8")
        monkeypatch.setattr(
            app_tools, "_helper_command",
            lambda start: [sys.executable, str(script)] + ([str(start)] if start is not None else []),
        )
        return script
    return use


def test_the_folder_chosen_is_returned(stand_in, tmp_path):
    stand_in(CHOOSE_FIRST_ARGUMENT)
    folder = tmp_path / "Équipe Étienne – mes images"
    folder.mkdir()
    answer = app_tools.choose_folder(folder)
    assert answer.available and not answer.cancelled
    assert answer.folder == folder


def test_a_folder_with_spaces_and_accents_comes_back_whole(stand_in):
    stand_in("""
        import sys
        sys.stdout.buffer.write("/Users/Zoë Müller/Données 日本語/mes images ".encode("utf-8") + b"\\n")
    """)
    assert app_tools.choose_folder().folder == Path("/Users/Zoë Müller/Données 日本語/mes images ")


def test_closing_the_dialog_without_a_choice_is_a_cancel(stand_in):
    stand_in("pass")
    answer = app_tools.choose_folder()
    assert answer.cancelled and answer.available and answer.folder is None


def test_the_helper_reporting_no_dialog_gives_its_reason(stand_in):
    stand_in(f"""
        import sys
        print("This Python has no `tkinter`, which the folder dialog needs.", file=sys.stderr)
        sys.exit({folder_dialog.NOT_AVAILABLE})
    """)
    answer = app_tools.choose_folder()
    assert not answer.available and not answer.cancelled and answer.folder is None
    assert answer.reason == "This Python has no `tkinter`, which the folder dialog needs."


@pytest.mark.parametrize("code", [
    "import sys; sys.exit(1)",
    "raise RuntimeError('broken')",
    "import os, signal; os.kill(os.getpid(), signal.SIGKILL)",
])
def test_a_helper_that_fails_is_reported_and_not_raised(stand_in, code):
    if code.startswith("import os, signal") and sys.platform == "win32":
        pytest.skip("no SIGKILL on Windows")
    stand_in(code)
    answer = app_tools.choose_folder()
    assert not answer.available
    assert answer.reason == "The folder dialog stopped unexpectedly."


def test_a_helper_that_cannot_be_started_is_reported_and_not_raised(monkeypatch, tmp_path):
    monkeypatch.setattr(app_tools, "_helper_command", lambda start: [str(tmp_path / "no program")])
    answer = app_tools.choose_folder()
    assert not answer.available
    assert answer.reason.startswith("The folder dialog could not be started")


def test_the_dialog_opens_in_the_start_folder_when_it_exists(stand_in, tmp_path):
    stand_in("""
        import sys
        sys.stdout.buffer.write(("start: " + (sys.argv[1] if len(sys.argv) > 1 else "none")).encode("utf-8") + b"\\n")
    """)
    start = tmp_path / "début"
    start.mkdir()
    assert app_tools.choose_folder(f'"{start}"').folder == Path(f"start: {start}")
    # A start folder that does not exist, or none, is not passed on.
    assert app_tools.choose_folder(tmp_path / "missing").folder == Path("start: none")
    assert app_tools.choose_folder("").folder == Path("start: none")


def _process_alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    return True


def _wait_for_pid(pid_file):
    for _ in range(100):
        if pid_file.exists() and pid_file.read_text():
            return int(pid_file.read_text())
        time.sleep(0.05)
    raise AssertionError("the stand-in did not start")


@pytest.fixture
def sleeping_helper(tmp_path, monkeypatch):
    """A helper that records its process number in a file and then waits."""
    script = tmp_path / "sleeping.py"
    pid_file = tmp_path / "pid.txt"
    script.write_text(
        "import os, time\n"
        f"open({str(pid_file)!r}, 'w').write(str(os.getpid()))\n"
        "time.sleep(60)\n",
        encoding="utf-8",
    )
    monkeypatch.setattr(app_tools, "_helper_command", lambda start: [sys.executable, str(script)])
    return pid_file


@pytest.mark.skipif(sys.platform == "win32", reason="checks the process with a POSIX signal")
def test_no_process_is_left_after_a_timeout(sleeping_helper):
    answer = app_tools.choose_folder(timeout=1)
    assert not answer.available
    pid = _wait_for_pid(sleeping_helper)
    assert not _process_alive(pid)


@pytest.mark.skipif(sys.platform == "win32", reason="needs a POSIX timer signal")
def test_no_process_is_left_when_the_caller_is_interrupted(sleeping_helper):
    def interrupt(signum, frame):
        raise KeyboardInterrupt

    previous = signal.signal(signal.SIGALRM, interrupt)
    signal.setitimer(signal.ITIMER_REAL, 1.0)
    try:
        with pytest.raises(KeyboardInterrupt):
            app_tools.choose_folder()
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)
    pid = _wait_for_pid(sleeping_helper)
    assert not _process_alive(pid)


def test_the_helper_command_runs_the_dialog_module_with_this_python(tmp_path):
    command = app_tools._helper_command(tmp_path / "Mes données", platform="linux")
    assert command[0] == sys.executable
    assert command[command.index("-m") + 1] == "bigfish_pypeline.folder_dialog"
    assert command[-1] == str(tmp_path / "Mes données")
    assert app_tools._helper_command(None, platform="win32")[-1] == "bigfish_pypeline.folder_dialog"


def test_the_dialog_is_not_available_without_tkinter(monkeypatch):
    monkeypatch.setattr(app_tools.folder_dialog, "display_problem", lambda *a, **k: None)
    monkeypatch.setattr(app_tools.importlib.util, "find_spec", lambda name: None)
    assert app_tools.folder_dialog_available("linux") is False


def test_the_dialog_is_available_with_tkinter_and_a_screen(monkeypatch):
    monkeypatch.setattr(app_tools.folder_dialog, "display_problem", lambda *a, **k: None)
    monkeypatch.setattr(app_tools.importlib.util, "find_spec", lambda name: object())
    assert app_tools.folder_dialog_available("linux") is True


def test_the_dialog_is_not_available_without_a_screen(monkeypatch):
    monkeypatch.setattr(app_tools.folder_dialog, "display_problem", lambda *a, **k: "No screen.")
    assert app_tools.folder_dialog_available("linux") is False


# The macOS chooser (`osascript`). No test runs it: stand-ins take its place.


def test_on_macos_the_systems_own_chooser_is_used(tmp_path):
    start = tmp_path / "Équipe Étienne – mes images"
    command = app_tools._helper_command(start, platform="darwin")
    assert command[:2] == ["osascript", "-e"]
    script = command[2]
    assert command[3:] == [str(start)]  # the start folder is an argument, not part of the script
    assert str(start) not in script
    assert app_tools._helper_command(None, platform="darwin") == ["osascript", "-e", script]


def test_the_macos_chooser_asks_no_other_application():
    script = folder_dialog.MAC_SCRIPT
    assert "tell " not in script and "System Events" not in script and "Finder" not in script
    assert script.splitlines()[1].strip() == "activate"
    assert 'choose folder with prompt "Choose a folder" default location (POSIX file (item 1 of argv))' in script
    assert "POSIX path of chosen" in script
    assert "on error number -128" in script  # Cancel


def test_on_macos_the_dialog_is_available_when_osascript_is_there(monkeypatch):
    monkeypatch.setattr(app_tools.shutil, "which", lambda name: "/usr/bin/osascript" if name == "osascript" else None)
    assert app_tools.folder_dialog_available("darwin") is True
    monkeypatch.setattr(app_tools.shutil, "which", lambda name: None)
    assert app_tools.folder_dialog_available("darwin") is False


def test_the_slash_the_macos_chooser_adds_is_dropped(stand_in, tmp_path):
    folder = tmp_path / "Zoë Müller" / "Données 日本語 – mes images"
    folder.mkdir(parents=True)
    stand_in(f"""
        import sys
        sys.stdout.buffer.write({(str(folder) + "/").encode("utf-8")!r} + b"\\n")
    """)
    answer = app_tools.choose_folder()
    assert answer.folder == folder
    assert str(answer.folder) == str(app_tools.typed_path(str(folder)))  # as if typed


def test_cancel_in_the_macos_chooser_is_a_cancel(stand_in):
    stand_in("print()")  # what the script writes after Cancel
    answer = app_tools.choose_folder()
    assert answer.cancelled and answer.available


def test_the_root_folder_keeps_its_slash(stand_in):
    stand_in("print('/')")
    assert app_tools.choose_folder().folder == Path("/")


def test_only_linux_without_a_display_has_no_screen():
    assert folder_dialog.display_problem("linux", {}) is not None
    assert folder_dialog.display_problem("linux", {"DISPLAY": ":0"}) is None
    assert folder_dialog.display_problem("linux", {"WAYLAND_DISPLAY": "wayland-0"}) is None
    assert folder_dialog.display_problem("darwin", {}) is None
    assert folder_dialog.display_problem("win32", {}) is None


def test_the_helper_says_so_when_there_is_no_screen(monkeypatch, capsys):
    monkeypatch.setattr(folder_dialog, "display_problem", lambda *a, **k: "No screen.")
    assert folder_dialog.main([]) == folder_dialog.NOT_AVAILABLE
    assert capsys.readouterr().err.strip() == "No screen."


def test_the_helper_exits_with_the_code_for_a_missing_tkinter(tmp_path):
    """The real helper, with `tkinter` made impossible to import: it ends before any window."""
    code = (
        "import sys, runpy; sys.modules['tkinter'] = None; sys.argv = ['folder_dialog', sys.argv[1]]; "
        "runpy.run_module('bigfish_pypeline.folder_dialog', run_name='__main__')"
    )
    env = {**os.environ, "DISPLAY": ":0"}  # so that only the missing tkinter is in the way on Linux
    done = subprocess.run([sys.executable, "-c", code, str(tmp_path)], capture_output=True, text=True,
                          timeout=60, env=env)
    assert done.returncode == folder_dialog.NOT_AVAILABLE
    assert done.stdout == ""
    assert "tkinter" in done.stderr


def test_the_helper_start_folder_falls_back_to_the_home_folder(tmp_path):
    assert folder_dialog._start_folder(str(tmp_path)) == str(tmp_path)
    assert folder_dialog._start_folder("") == str(Path.home())
    assert folder_dialog._start_folder(str(tmp_path / "missing")) == str(Path.home())


# ---------------------------------------------------------------------------
# Pictures for display
# ---------------------------------------------------------------------------


def test_a_large_picture_is_reduced_to_about_1024_pixels_and_stretched_to_8_bit():
    rng = np.random.default_rng(0)
    picture = rng.integers(0, 4000, size=(3001, 2000), dtype=np.uint16)
    shown = app_tools.picture_for_display(picture)
    assert shown.factor == 3
    assert shown.picture.dtype == np.uint8
    assert shown.picture.shape == (1001, 667)
    assert max(shown.picture.shape) <= 1024
    assert shown.picture.max() == 255


def test_a_small_picture_is_not_reduced():
    picture = np.arange(100 * 80, dtype=np.uint16).reshape(100, 80)
    shown = app_tools.picture_for_display(picture)
    assert shown.factor == 1
    assert shown.picture.shape == (100, 80)


def test_a_single_bright_pixel_survives_the_reduction():
    picture = np.zeros((4000, 4000), dtype=np.uint16)
    picture[1234, 3001] = 4000
    shown = app_tools.picture_for_display(picture)
    assert shown.factor == 4
    assert shown.picture.max() == 255
    assert np.argwhere(shown.picture == 255).tolist() == [[1234 // 4, 3001 // 4]]


def test_the_contrast_comes_from_the_percentiles_of_the_full_picture():
    from bigfish_pypeline import qc

    rng = np.random.default_rng(1)
    picture = rng.normal(100, 10, size=(2500, 2500)).astype(np.float32)
    picture[0, 0] = 1e6  # a few very bright pixels do not wash out the rest
    low, high = qc.display_limits(picture)
    shown = app_tools.picture_for_display(picture)
    assert high < 1000
    assert (shown.picture == 255).sum() > 0 and np.median(shown.picture) > 50


def test_the_picture_given_is_not_changed():
    rng = np.random.default_rng(2)
    picture = rng.integers(0, 60000, size=(2200, 1500), dtype=np.uint16)
    before = picture.copy()
    app_tools.picture_for_display(picture)
    np.testing.assert_array_equal(picture, before)
    assert picture.dtype == np.uint16
    floats = rng.random((1300, 1300)).astype(np.float32)
    before = floats.copy()
    app_tools.picture_for_display(floats)
    np.testing.assert_array_equal(floats, before)


def test_a_flat_or_not_finite_picture_is_shown_without_error():
    assert app_tools.picture_for_display(np.full((50, 50), 7, dtype=np.uint16)).picture.max() == 0
    picture = np.random.default_rng(3).random((60, 60)).astype(np.float32)
    picture[3, 3] = np.nan
    picture[4, 4] = np.inf
    shown = app_tools.picture_for_display(picture)
    assert shown.picture.dtype == np.uint8


def test_a_stack_is_refused_with_a_plain_message():
    with pytest.raises(ValueError, match="2 dimensions"):
        app_tools.picture_for_display(np.zeros((3, 10, 10)))
    with pytest.raises(ValueError, match="empty"):
        app_tools.picture_for_display(np.zeros((0, 10)))


def test_a_position_on_the_reduced_picture_gives_the_middle_of_its_square():
    assert app_tools.full_position((0, 0), 1) == (0.0, 0.0)
    assert app_tools.full_position((0, 0), 4) == (1.5, 1.5)
    assert app_tools.full_position((10, 20), 3) == (31.0, 61.0)


def test_the_last_square_may_be_smaller_and_the_position_stays_in_the_picture():
    # 4001 pixels in squares of 4: the last square holds one pixel, number 4000.
    assert app_tools.full_position((1000, 0), 4, (4001, 4001)) == (4000.0, 1.5)
    assert app_tools.full_position((-1, 5000), 4, (4001, 3000)) == (0.0, 2999.0)


def test_the_two_directions_of_a_position_agree():
    for factor in (1, 2, 3, 5):
        for position in ((0, 0), (7, 11), (123.0, 4)):
            there = app_tools.full_position(position, factor)
            assert app_tools.display_position(there, factor) == pytest.approx(position)


def test_a_click_on_a_spot_gives_the_position_of_the_spot_within_half_a_square():
    picture = np.zeros((3000, 3000), dtype=np.uint16)
    picture[1501, 777] = 4000
    shown = app_tools.picture_for_display(picture)
    clicked = tuple(int(i) for i in np.argwhere(shown.picture == 255)[0])
    y, x = app_tools.full_position(clicked, shown.factor, picture.shape)
    assert abs(y - 1501) <= shown.factor / 2 and abs(x - 777) <= shown.factor / 2


@pytest.mark.parametrize("factor", [0, -1, 1.5])
def test_a_factor_that_is_not_a_whole_number_is_refused(factor):
    with pytest.raises(ValueError, match="whole number"):
        app_tools.full_position((1, 1), factor)
    with pytest.raises(ValueError, match="whole number"):
        app_tools.display_position((1, 1), factor)


def test_the_public_names_in_qc_are_the_ones_the_views_use():
    from bigfish_pypeline import qc

    assert qc.block_maximum is qc._block_maximum
    assert qc.display_limits is qc._display_limits
    assert qc.check_picture_2d is qc._check_picture_2d


# ---------------------------------------------------------------------------
# The results of each step
# ---------------------------------------------------------------------------

STEPS = list(app_tools.OPTIMISE_STEPS)

BASE = {
    "image": {"path": "/data/Mon image.tif", "layout": "CZYX", "voxel_size_yx": 65.0, "modified": 1},
    "channel": {"channel": 2, "assay_type": "smFISH", "wavelengths": {"excitation": 570, "emission": 610}},
    "background": {"method": "rolling_ball", "radius": 5.0},
    "threshold": {"mode": "manual", "value": 12},
    "dense": {"enabled": False},
    "clusters": {"enabled": False, "radius": 350, "min_spots": 4},
    "segmentation": {"method": "cellpose", "diameter": 80},
    "assign": {},
}


class Result:
    """A result that can be told apart from another and found again when it is freed."""

    def __init__(self, step):
        self.step = step


def changed(settings, step, **values):
    settings = copy.deepcopy(settings)
    settings[step].update(values)
    return settings


def fill(results, settings=BASE):
    for step in STEPS:
        results.put(step, settings, Result(step))


@pytest.fixture
def results():
    return StepResults({})


def current_steps(results, settings):
    return {step for step in STEPS if results.has(step, settings)}


def test_a_result_is_given_back_for_the_settings_it_was_made_with(results):
    fill(results)
    for step in STEPS:
        assert results.get(step, BASE).step == step
    assert results.current(BASE) == STEPS


def test_there_is_no_result_before_a_step_has_run(results):
    assert results.get("channel", BASE) is None
    assert results.get("channel", BASE, default="none") == "none"
    assert results.current(BASE) == []
    assert not results.has("image", BASE)


def test_a_changed_setting_makes_the_result_and_every_later_one_unavailable(results):
    fill(results)
    other = changed(BASE, "background", radius=6.0)
    assert results.get("background", other) is None
    for step in ("threshold", "dense", "clusters", "assign"):
        assert results.get(step, other) is None
    # What does not depend on the background stays.
    assert results.get("image", other) is not None
    assert results.get("channel", other) is not None
    assert results.get("segmentation", other) is not None


def test_the_results_are_unavailable_for_the_old_settings_too_once_dropped(results):
    fill(results)
    assert results.get("background", changed(BASE, "background", radius=6.0)) is None
    assert results.get("background", BASE) is None
    assert results.get("channel", BASE) is not None


def test_the_key_does_not_depend_on_the_order_of_a_dictionary(results):
    reordered = copy.deepcopy(BASE)
    reordered["channel"] = {
        "wavelengths": {"emission": 610, "excitation": 570}, "assay_type": "smFISH", "channel": 2,
    }
    for step in STEPS:
        assert results.key(step, BASE) == results.key(step, reordered)
    fill(results)
    assert results.current(reordered) == STEPS


def test_a_whole_number_is_the_same_setting_as_the_same_number_with_a_decimal_point(results):
    other = changed(BASE, "threshold", value=12.0)
    assert results.key("threshold", BASE) == results.key("threshold", other)
    assert results.key("threshold", BASE) != results.key("threshold", changed(BASE, "threshold", value=12.5))


def test_settings_of_every_plain_kind_make_keys(results):
    settings = changed(BASE, "threshold", value=None, flags=[True, False], names=("a", "b"),
                       folder=Path("/data/Équipe"), picks={3, 1, 2}, number=np.float32(0.5),
                       array=np.array([1, 2]))
    twin = changed(BASE, "threshold", value=None, flags=[True, False], names=["a", "b"],
                   folder="/data/Équipe", picks={1, 2, 3}, number=0.5, array=[1, 2])
    assert results.key("threshold", settings) == results.key("threshold", twin)
    assert results.key("threshold", settings) != results.key("threshold", changed(settings, "threshold", flags=[True]))
    assert results.key("threshold", changed(BASE, "threshold", value="1")) != results.key(
        "threshold", changed(BASE, "threshold", value=1))
    assert results.key("threshold", changed(BASE, "threshold", value=True)) != results.key(
        "threshold", changed(BASE, "threshold", value=1))


def test_a_setting_that_cannot_be_compared_is_refused_and_not_guessed(results):
    with pytest.raises(TypeError, match="cannot be used to tell whether a result is up to date"):
        results.key("threshold", changed(BASE, "threshold", value=object()))


def test_settings_must_cover_the_step_and_the_steps_before_it(results):
    partial = {"image": BASE["image"], "channel": BASE["channel"]}
    assert results.key("channel", partial)
    with pytest.raises(ValueError, match="`background`"):
        results.key("threshold", {**partial, "threshold": BASE["threshold"]})
    with pytest.raises(ValueError, match="not a step"):
        results.get("nonsense", BASE)


def test_the_steps_whose_settings_are_not_given_are_left_alone(results):
    fill(results)
    partial = {"image": BASE["image"], "channel": BASE["channel"]}
    assert results.get("channel", partial) is not None
    assert results.current(partial) == ["image", "channel"]
    assert results.get("background", BASE) is not None


# The three problems of the review of Phase 4 (devlog 4.8).

def test_a_changed_assay_type_or_switch_makes_every_later_result_unavailable(results):
    fill(results)
    amplified = changed(BASE, "channel", assay_type="amplified")
    assert current_steps(results, amplified) == {"image", "segmentation"}

    fill(results)
    switched = changed(BASE, "dense", enabled=True)
    assert current_steps(results, switched) == {"image", "channel", "background", "threshold", "segmentation"}

    fill(results)
    clusters_on = changed(BASE, "clusters", enabled=True)
    assert current_steps(results, clusters_on) == {
        "image", "channel", "background", "threshold", "dense", "segmentation"}


def test_a_changed_channel_makes_every_later_result_unavailable(results):
    fill(results)
    other_channel = changed(BASE, "channel", channel=0)
    assert current_steps(results, other_channel) == {"image", "segmentation"}
    for step in ("background", "threshold", "dense", "clusters", "assign"):
        assert results.get(step, other_channel) is None


def test_another_image_makes_every_result_unavailable(results):
    fill(results)
    other_image = changed(BASE, "image", path="/data/Autre image.tif")
    assert current_steps(results, other_image) == set()
    assert results.get("segmentation", other_image) is None
    for step in STEPS:
        assert results.get(step, other_image) is None


def test_the_same_path_with_another_modification_time_is_another_image(results, tmp_path):
    file = tmp_path / "Mon image.tif"
    file.write_bytes(b"1")
    before = app_tools.file_identity(file)
    file.write_bytes(b"22")
    os.utime(file, ns=(1, 1))
    after = app_tools.file_identity(file)
    assert before != after
    assert app_tools.file_identity(tmp_path / "missing.tif") == {
        "path": str(tmp_path / "missing.tif"), "size": None, "modified": None}
    fill(results, {**BASE, "image": before})
    assert current_steps(results, {**BASE, "image": after}) == set()


def test_segmentation_depends_on_the_image_only_and_assignment_on_clusters_and_segmentation(results):
    fill(results)
    assert current_steps(results, changed(BASE, "segmentation", diameter=90)) == {
        "image", "channel", "background", "threshold", "dense", "clusters"}
    fill(results)
    assert current_steps(results, changed(BASE, "clusters", radius=400)) == {
        "image", "channel", "background", "threshold", "dense", "segmentation"}


# Memory

class Large:
    """Stands for a large array; can be freed and watched."""


def test_a_result_out_of_date_is_freed_as_soon_as_it_is_found(results):
    held = {}
    for step in STEPS:
        held[step] = Large()
        results.put(step, BASE, held[step])
    watchers = {step: weakref.ref(value) for step, value in held.items()}
    del held
    gc.collect()
    assert all(watcher() is not None for watcher in watchers.values())

    results.get("background", changed(BASE, "background", radius=9.0))
    gc.collect()
    for step in ("background", "threshold", "dense", "clusters", "assign"):
        assert watchers[step]() is None, step
    for step in ("image", "channel", "segmentation"):
        assert watchers[step]() is not None, step


def test_only_one_result_is_kept_for_each_step(results):
    first = Large()
    results.put("channel", BASE, first)
    watcher = weakref.ref(first)
    del first
    results.put("channel", changed(BASE, "channel", channel=0), Large())
    gc.collect()
    assert watcher() is None
    assert len(results._held) == 1


def test_a_stale_step_is_found_even_when_only_a_later_step_is_asked_about(results):
    fill(results)
    watcher = weakref.ref(results._held["segmentation"][1])
    results.get("channel", changed(BASE, "image", path="/data/another.tif"))
    gc.collect()
    assert watcher() is None
    assert results._held == {}


def test_a_stale_result_is_freed_before_its_replacement_is_computed(results):
    stale = Large()
    results.put("channel", BASE, stale)
    watcher = weakref.ref(stale)
    del stale
    seen = []

    def compute():
        gc.collect()
        seen.append(watcher())
        return Large()

    results.put("image", BASE, Large())
    results.run("channel", changed(BASE, "channel", channel=1), compute)
    assert seen == [None]


def test_putting_the_same_result_again_keeps_the_steps_made_from_it(results):
    fill(results)
    results.put("channel", BASE, Result("channel"))
    assert results.current(BASE) == STEPS


def test_drop_all_frees_everything_and_drop_frees_a_step_and_those_made_from_it(results):
    fill(results)
    results.drop("threshold")
    assert results.current(BASE) == ["image", "channel", "background", "segmentation"]
    watcher = weakref.ref(results._held["image"][1])
    results.drop_all()
    gc.collect()
    assert watcher() is None
    assert results.current(BASE) == []


# Running a step

def test_run_computes_once_and_gives_back_the_kept_result_after(results):
    calls = []

    def compute():
        calls.append(1)
        return Result("image")

    first = results.run("image", BASE, compute)
    assert results.run("image", BASE, compute) is first
    assert results.get("image", BASE) is first
    assert len(calls) == 1
    again = results.run("image", changed(BASE, "image", layout="ZYX"), compute)
    assert again is not first and len(calls) == 2


def test_a_step_that_raises_keeps_nothing(results):
    results.put("image", BASE, Result("image"))

    def fails():
        raise ValueError("The threshold is too low.")

    with pytest.raises(ValueError, match="too low"):
        results.run("channel", BASE, fails)
    assert not results.has("channel", BASE)
    assert results.current(BASE) == ["image"]
    # The old result of the step is not given back after a failed run for other settings.
    results.put("channel", BASE, Result("channel"))
    with pytest.raises(ValueError):
        results.run("channel", changed(BASE, "channel", channel=0), fails)
    assert results.get("channel", BASE) is None


def test_a_step_cannot_run_before_the_step_it_is_made_from(results):
    with pytest.raises(EarlierStepNeeded, match="The channel has not been run with the settings now shown"):
        results.run("background", BASE, lambda: Result("background"))
    results.put("channel", BASE, Result("channel"))
    assert results.run("background", BASE, lambda: Result("background")).step == "background"
    # An earlier step with other settings is as good as none.
    with pytest.raises(EarlierStepNeeded):
        results.run("threshold", changed(BASE, "background", radius=9.0), lambda: Result("threshold"))


def test_cell_assignment_needs_both_clusters_and_segmentation(results):
    for step in ("image", "channel", "background", "threshold", "dense", "clusters"):
        results.put(step, BASE, Result(step))
    with pytest.raises(EarlierStepNeeded, match="Segmentation"):
        results.run("assign", BASE, lambda: Result("assign"))
    results.put("segmentation", BASE, Result("segmentation"))
    assert results.run("assign", BASE, lambda: Result("assign")).step == "assign"


def test_inputs_gives_the_results_the_step_is_made_from(results):
    fill(results)
    found = results.inputs("assign", BASE)
    assert set(found) == {"clusters", "segmentation"}
    assert found["clusters"].step == "clusters"
    assert results.inputs("image", BASE) == {}


def test_the_results_live_in_the_mapping_given(results):
    store = {}
    StepResults(store).put("image", BASE, Result("image"))
    assert StepResults(store).get("image", BASE).step == "image"
    assert StepResults({}).get("image", BASE) is None


def test_steps_that_depend_on_each_other_in_a_circle_or_on_nothing_are_refused():
    with pytest.raises(ValueError, match="circle"):
        StepResults({}, steps={"a": ("b",), "b": ("a",)})
    with pytest.raises(ValueError, match="not a step"):
        StepResults({}, steps={"a": ("missing",)})


def test_other_steps_can_be_declared():
    own = StepResults({}, steps={"open": (), "threshold": ("open",)}, labels={"open": "Opening"})
    settings = {"open": {"path": "a"}, "threshold": {"value": 1}}
    own.put("open", settings, 1)
    own.put("threshold", settings, 2)
    assert own.current(settings) == ["open", "threshold"]
    assert own.current({"open": {"path": "b"}, "threshold": {"value": 1}}) == []


def test_every_step_of_the_optimise_page_is_declared_with_a_label():
    assert set(app_tools.STEP_LABELS) == set(app_tools.OPTIMISE_STEPS)
    assert app_tools.OPTIMISE_STEPS["assign"] == ("clusters", "segmentation")
    assert app_tools.OPTIMISE_STEPS["segmentation"] == ("image",)


# ---------------------------------------------------------------------------
# Reading one image at a time
# ---------------------------------------------------------------------------


def test_only_one_thread_reads_at_a_time():
    inside = 0
    most = 0
    guard = threading.Lock()

    def read():
        nonlocal inside, most
        for _ in range(5):
            with app_tools.image_read_lock:
                with guard:
                    inside += 1
                    most = max(most, inside)
                time.sleep(0.005)
                with guard:
                    inside -= 1

    threads = [threading.Thread(target=read) for _ in range(4)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    assert most == 1


def test_a_read_that_calls_another_read_does_not_wait_for_itself():
    with app_tools.image_read_lock:
        with app_tools.image_read_lock:
            pass


# ---------------------------------------------------------------------------
# In-app folder picker and recent folders
# ---------------------------------------------------------------------------


def test_list_subfolders_sorts_naturally_skips_hidden_and_counts_images(tmp_path):
    (tmp_path / ".hidden").mkdir()
    (tmp_path / "img10").mkdir()
    (tmp_path / "img2").mkdir()
    (tmp_path / "Équipe Étienne").mkdir()
    (tmp_path / "root_a.tif").write_bytes(b"")
    (tmp_path / "root_b.TIF").write_bytes(b"")
    (tmp_path / "notes.txt").write_text("hi", encoding="utf-8")
    (tmp_path / "img2" / "one.tif").write_bytes(b"")
    (tmp_path / "img10" / "a.tif").write_bytes(b"")
    (tmp_path / "img10" / "b.tiff").write_bytes(b"")
    (tmp_path / "img10" / ".hidden.tif").write_bytes(b"")

    listing = app_tools.list_subfolders(tmp_path, extension=".tif")
    assert listing.problem is None
    assert listing.folder == tmp_path.resolve()
    assert listing.parent == tmp_path.resolve().parent
    assert listing.image_count == 2
    assert [(e.name, e.image_count, e.readable) for e in listing.subfolders] == [
        ("img2", 1, True),
        ("img10", 1, True),
        ("Équipe Étienne", 0, True),
    ]

    with_hidden = app_tools.list_subfolders(tmp_path, include_hidden=True)
    assert any(e.name == ".hidden" for e in with_hidden.subfolders)
    assert with_hidden.image_count is None


def test_list_subfolders_handles_missing_and_unreadable_paths(tmp_path):
    missing = app_tools.list_subfolders(tmp_path / "does_not_exist", extension=".tif")
    assert missing.problem is not None
    assert missing.subfolders == []
    assert missing.image_count is None

    locked = tmp_path / "locked"
    locked.mkdir()
    locked.chmod(0o000)
    try:
        if os.geteuid() != 0:
            listing = app_tools.list_subfolders(tmp_path, extension=".tif")
            entry = [e for e in listing.subfolders if e.name == "locked"][0]
            assert not entry.readable
            assert entry.image_count is None
            direct = app_tools.list_subfolders(locked)
            assert direct.problem is not None
    finally:
        locked.chmod(0o755)


def test_folder_shortcuts_returns_existing_home_locations(tmp_path):
    for name in ("Desktop", "Documents"):
        (tmp_path / name).mkdir()
    shortcuts = app_tools.folder_shortcuts(home=tmp_path, platform="linux")
    assert shortcuts[:3] == [("Home", tmp_path), ("Desktop", tmp_path / "Desktop"), ("Documents", tmp_path / "Documents")]


def test_recent_folders_persists_deduplicates_caps_and_filters_missing(tmp_path, monkeypatch):
    from bigfish_pypeline import runs

    home = tmp_path / "program_home"
    monkeypatch.setenv(runs.HOME_VARIABLE, str(home))
    assert app_tools.recent_folders() == []
    assert not home.exists()  # reading never creates the directory

    folders = []
    for i in range(10):
        d = tmp_path / f"folder {i} café"
        d.mkdir()
        folders.append(d)
        app_tools.record_recent_folder(d)

    recents = app_tools.recent_folders()
    assert len(recents) == app_tools.MAX_RECENT_FOLDERS
    assert recents[0] == folders[-1].resolve()
    assert folders[0].resolve() not in recents

    # Re-recording an older folder moves it to the front without duplicating
    app_tools.record_recent_folder(folders[5])
    recents = app_tools.recent_folders()
    assert recents[0] == folders[5].resolve()
    assert len([p for p in recents if p == folders[5].resolve()]) == 1

    # Removing a folder filters it out cleanly
    folders[5].rmdir()
    assert folders[5].resolve() not in app_tools.recent_folders()

    # Corrupt JSON does not crash
    (home / app_tools.RECENT_FOLDERS_NAME).write_text("{bad json", encoding="utf-8")
    assert app_tools.recent_folders() == []


def test_each_kind_of_folder_keeps_its_own_recent_list(tmp_path):
    home = tmp_path / "program_home"
    images, run = tmp_path / "images", tmp_path / "run 1"
    images.mkdir()
    run.mkdir()
    app_tools.record_recent_folder(images, home=home)
    app_tools.record_recent_folder(run, home=home, kind="runs")
    assert app_tools.recent_folders(home=home) == [images.resolve()]
    assert app_tools.recent_folders(home=home, kind="runs") == [run.resolve()]
    assert app_tools.recent_folders(home=home, kind="results") == []
    with pytest.raises(ValueError):
        app_tools.recent_folders(home=home, kind="pictures")


def test_an_old_recent_folders_file_gives_image_folders(tmp_path):
    import json

    home = tmp_path / "program_home"
    home.mkdir()
    old, new = tmp_path / "old", tmp_path / "new"
    old.mkdir()
    new.mkdir()
    store = home / app_tools.RECENT_FOLDERS_NAME
    store.write_text(json.dumps([str(old)]), encoding="utf-8")
    assert app_tools.recent_folders(home=home) == [old]
    assert app_tools.recent_folders(home=home, kind="runs") == []
    app_tools.record_recent_folder(new, home=home, kind="results")
    assert app_tools.recent_folders(home=home) == [old]
    assert app_tools.recent_folders(home=home, kind="results") == [new.resolve()]


@pytest.mark.parametrize("content", ["{bad json", "42", '{"images": "not a list"}', '{"images": [3, ""]}'])
def test_a_damaged_recent_folders_file_gives_no_folders(tmp_path, content):
    home = tmp_path / "program_home"
    home.mkdir()
    (home / app_tools.RECENT_FOLDERS_NAME).write_text(content, encoding="utf-8")
    assert app_tools.recent_folders(home=home) == []
    folder = tmp_path / "images"
    folder.mkdir()
    assert app_tools.record_recent_folder(folder, home=home) == [folder.resolve()]


def test_recent_folder_label_shows_the_path_from_home(tmp_path):
    user_home = Path("/Users/someone")
    assert app_tools.recent_folder_label(user_home / "data" / "exp1" / "images", user_home=user_home) == (
        os.sep.join(["~", "data", "exp1", "images"])
    )
    outside = Path("/Volumes/lab/images")
    assert app_tools.recent_folder_label(outside, user_home=user_home) == str(outside)


def test_a_long_recent_folder_label_keeps_its_last_folders(tmp_path):
    user_home = Path("/Users/someone")
    long_path = user_home / "projects" / "a very long project name" / "microscopy" / "2026-12-01" / "images"
    label = app_tools.recent_folder_label(long_path, limit=30, user_home=user_home)
    assert label == os.sep.join(["…", "microscopy", "2026-12-01", "images"])
    assert len(label) <= 30
    named = user_home / ("x" * 60)
    assert app_tools.recent_folder_label(named, limit=30, user_home=user_home) == os.sep.join(["~", "x" * 60])


def test_a_folder_whose_name_ends_in_a_space_is_kept(tmp_path):
    folder = tmp_path / "images "
    folder.mkdir()
    assert app_tools.typed_path(str(folder)) == folder
    assert app_tools.typed_path(folder) == folder
    assert app_tools.check_folder(str(folder)) == app_tools.PathCheck(folder, None)
    assert app_tools.list_subfolders(folder).folder == folder.resolve()
    # without such a folder, the spaces typed around a path are still removed
    assert app_tools.typed_path(f"  {tmp_path / 'other'}  ") == tmp_path / "other"
