"""Tests for the double-click launchers in `launchers/`.

The macOS launcher is run with bash against stand-ins: a made-up home folder holding a stand-in
Miniforge, whose `conda activate` puts a stand-in `bigfish-pypeline` on the PATH. `HOME`, `PATH`
and `CONDA_EXE` are set by the tests, so the real conda of this computer is never found.
"""

import os
import re
import shlex
import shutil
import stat
import subprocess
from pathlib import Path

import pytest

LAUNCHERS = Path(__file__).resolve().parents[1] / "launchers"
COMMAND_FILE = LAUNCHERS / "bigfish-pypeline.command"
BAT_FILE = LAUNCHERS / "bigfish-pypeline.bat"

ENV = "test-env"
SYSTEM_PATH = "/usr/bin:/bin"

# The places other than the home folder, which the tests point at made-up folders instead.
FIXED_PLACES = ("/opt/homebrew/Caskroom/miniforge/base", "/usr/local/Caskroom/miniforge/base")

OPENING = [
    "Starting bigfish-pypeline. The app will open in your web browser in a moment.",
    "Keep this window open while you use the app. Closing it, or pressing Ctrl+C here, stops the app.",
    "A batch that has already started keeps running after the app stops; "
    "to stop a batch, use Cancel on the Batch page.",
]
NO_CONDA = [
    "Problem: conda was not found on this computer, so the app cannot start.",
    "bigfish-pypeline needs Miniforge, which provides conda. "
    "Download it from https://conda-forge.org/download/",
    "then set up bigfish-pypeline as described under Installation in README.md, "
    "in the bigfish-pypeline folder.",
]
NO_ENV = [
    "Problem: the conda environment {env} was not found, so the app cannot start.",
    "Create it as described under Installation in README.md, in the bigfish-pypeline folder.",
]
NO_COMMAND = [
    "Problem: the conda environment {env} does not hold the bigfish-pypeline command, "
    "so the app cannot start.",
    "Set up the environment again as described under Installation in README.md, "
    "in the bigfish-pypeline folder.",
]
APP_PROBLEM = ["The app stopped because of a problem; the message above says what went wrong."]


# ---------------------------------------------------------------------------
# Stand-ins
# ---------------------------------------------------------------------------


def make_conda(base, env=ENV, with_command=True, executable="condabin/conda"):
    """A stand-in conda installation in `base`; returns the path of its `conda` executable."""
    base = Path(base)
    profile = base / "etc" / "profile.d"
    profile.mkdir(parents=True)
    quoted_base = shlex.quote(str(base))
    (profile / "conda.sh").write_text(
        f"CONDA_STANDIN_BASE={quoted_base}\n"
        "conda() {\n"
        '    if [ "$1" = activate ]; then\n'
        '        if [ -d "$CONDA_STANDIN_BASE/envs/$2" ]; then\n'
        '            export CONDA_PREFIX="$CONDA_STANDIN_BASE/envs/$2"\n'
        '            export PATH="$CONDA_PREFIX/bin:$PATH"\n'
        "            return 0\n"
        "        fi\n"
        '        echo "EnvironmentNameNotFound: $2" >&2\n'
        "        return 1\n"
        "    fi\n"
        "}\n"
    )
    if env is not None:
        bin_folder = base / "envs" / env / "bin"
        bin_folder.mkdir(parents=True)
        if with_command:
            command = bin_folder / "bigfish-pypeline"
            command.write_text(
                "#!/bin/bash\n"
                f"echo {shlex.quote(str(base))} > \"$STANDIN_RECORD\"\n"
                'printf "%s\\n" "$@" >> "$STANDIN_RECORD"\n'
                'exit "${STANDIN_EXIT:-0}"\n'
            )
            command.chmod(0o755)
    conda = base / executable
    conda.parent.mkdir(parents=True, exist_ok=True)
    conda.write_text(
        "#!/bin/bash\n"
        'if [ "$1 $2" = "shell.bash hook" ]; then\n'
        f"    cat {shlex.quote(str(profile / 'conda.sh'))}\n"
        "fi\n"
    )
    conda.chmod(0o755)
    return conda


def launcher_copy(folder, fixed_places):
    """The macOS launcher copied into `folder`, with the fixed places swapped for `fixed_places`."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    text = COMMAND_FILE.read_text()
    for place, replacement in zip(FIXED_PLACES, fixed_places):
        assert place in text
        text = text.replace(place, str(replacement))
    copy = folder / COMMAND_FILE.name
    copy.write_text(text)
    copy.chmod(0o755)
    return copy


class Setup:
    """A made-up home folder, current folder and fixed places, and a way to run the launcher."""

    def __init__(self, root, home_name="home", cwd_name="work", launcher_folder="launcher"):
        self.root = Path(root)
        self.home = self.root / home_name
        self.home.mkdir()
        self.cwd = self.root / cwd_name
        self.cwd.mkdir()
        self.fixed_places = [self.root / "homebrew base", self.root / "intel homebrew base"]
        self.launcher = launcher_copy(self.root / launcher_folder, self.fixed_places)
        self.record = self.root / "record.txt"

    def run(self, *arguments, env=ENV, path=SYSTEM_PATH, conda_exe=None, exit_code=0):
        variables = {
            "HOME": str(self.home),
            "PATH": path,
            "STANDIN_RECORD": str(self.record),
            "STANDIN_EXIT": str(exit_code),
            "BIGFISH_PYPELINE_ENV": env,
        }
        if conda_exe is not None:
            variables["CONDA_EXE"] = str(conda_exe)
        return subprocess.run(
            ["/bin/bash", str(self.launcher), *arguments], cwd=self.cwd, env=variables,
            stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=30,
        )

    def recorded(self):
        """The conda folder the stand-in command came from, and the arguments it was given."""
        lines = self.record.read_text().splitlines()
        return lines[0], lines[1:]


@pytest.fixture
def setup(tmp_path):
    return Setup(tmp_path)


def lines_of(result):
    return [line.strip() for line in (result.stdout + result.stderr).splitlines()]


# ---------------------------------------------------------------------------
# macOS launcher: starting the app
# ---------------------------------------------------------------------------


def test_runs_the_app_with_the_extra_arguments(setup):
    base = setup.home / "miniforge3"
    make_conda(base)
    result = setup.run("--server.port", "8600")
    assert result.returncode == 0, result.stdout + result.stderr
    assert setup.recorded() == (str(base), ["app", "--server.port", "8600"])


def test_prints_the_opening_lines_first(setup):
    make_conda(setup.home / "miniforge3")
    result = setup.run()
    assert result.stdout.splitlines()[:3] == OPENING


def test_spaces_in_the_home_folder_current_folder_and_launcher_folder(tmp_path):
    setup = Setup(tmp_path, home_name="my home", cwd_name="a working folder",
                  launcher_folder="Big FISH tools/launch here")
    base = setup.home / "miniforge3"
    make_conda(base)
    result = setup.run("an argument with spaces")
    assert result.returncode == 0, result.stdout + result.stderr
    assert setup.recorded() == (str(base), ["app", "an argument with spaces"])


@pytest.mark.parametrize("folder", ["miniforge3", "mambaforge", "miniconda3", "anaconda3"])
def test_finds_conda_in_the_home_folder(setup, folder):
    base = setup.home / folder
    make_conda(base)
    result = setup.run()
    assert result.returncode == 0, result.stdout + result.stderr
    assert setup.recorded()[0] == str(base)


@pytest.mark.parametrize("index", [0, 1])
def test_finds_conda_installed_with_homebrew(setup, index):
    base = setup.fixed_places[index]
    make_conda(base)
    result = setup.run()
    assert result.returncode == 0, result.stdout + result.stderr
    assert setup.recorded()[0] == str(base)


def test_miniforge_comes_first(setup):
    make_conda(setup.home / "miniconda3")
    make_conda(setup.home / "miniforge3")
    setup.run()
    assert setup.recorded()[0] == str(setup.home / "miniforge3")


def test_finds_conda_named_by_conda_exe(setup):
    base = setup.root / "some conda"
    conda = make_conda(base, executable="bin/conda")
    result = setup.run(conda_exe=conda)
    assert result.returncode == 0, result.stdout + result.stderr
    assert setup.recorded()[0] == str(base)


def test_finds_conda_on_the_path(setup):
    base = setup.root / "conda on path"
    conda = make_conda(base)
    result = setup.run(path=f"{conda.parent}:{SYSTEM_PATH}")
    assert result.returncode == 0, result.stdout + result.stderr
    assert setup.recorded()[0] == str(base)


def test_finds_conda_on_the_path_without_its_setup_file_beside_it(setup):
    """A `conda` whose folder holds no `etc/profile.d/conda.sh` is asked for its shell set-up."""
    base = setup.root / "conda elsewhere"
    make_conda(base)
    other = setup.root / "other bin"
    other.mkdir()
    conda = other / "conda"
    shutil.copy(base / "condabin" / "conda", conda)
    conda.chmod(0o755)
    result = setup.run(path=f"{other}:{SYSTEM_PATH}")
    assert result.returncode == 0, result.stdout + result.stderr
    assert setup.recorded()[0] == str(base)


def test_the_app_ending_with_a_problem_gives_its_exit_code(setup):
    make_conda(setup.home / "miniforge3")
    result = setup.run(exit_code=3)
    assert result.returncode == 3
    assert APP_PROBLEM[0] in lines_of(result)


# ---------------------------------------------------------------------------
# macOS launcher: problems
# ---------------------------------------------------------------------------


def test_no_conda(setup):
    result = setup.run()
    assert result.returncode != 0
    lines = lines_of(result)
    for line in NO_CONDA:
        assert line in lines
    # Standard input is not a terminal, so the launcher does not wait for Enter.
    assert "Press Enter" not in result.stdout + result.stderr
    assert not setup.record.exists()


def test_environment_missing(setup):
    make_conda(setup.home / "miniforge3", env=None)
    result = setup.run()
    assert result.returncode != 0
    lines = lines_of(result)
    for line in NO_ENV:
        assert line.format(env=ENV) in lines


def test_command_missing(setup):
    make_conda(setup.home / "miniforge3", with_command=False)
    result = setup.run()
    assert result.returncode != 0
    lines = lines_of(result)
    for line in NO_COMMAND:
        assert line.format(env=ENV) in lines


def test_command_on_the_path_outside_the_environment_does_not_count(setup):
    """A `bigfish-pypeline` from another environment is not taken for the one in the environment."""
    make_conda(setup.home / "miniforge3", with_command=False)
    other = setup.root / "other env bin"
    other.mkdir()
    (other / "bigfish-pypeline").write_text("#!/bin/bash\nexit 0\n")
    (other / "bigfish-pypeline").chmod(0o755)
    result = setup.run(path=f"{other}:{SYSTEM_PATH}")
    assert result.returncode != 0
    assert NO_COMMAND[0].format(env=ENV) in lines_of(result)


# ---------------------------------------------------------------------------
# macOS launcher: the file itself
# ---------------------------------------------------------------------------


def test_command_file_is_executable_and_starts_with_a_shell_line():
    assert COMMAND_FILE.stat().st_mode & stat.S_IXUSR
    assert COMMAND_FILE.read_text().startswith("#!/bin/bash\n")
    assert b"\r" not in COMMAND_FILE.read_bytes()


def test_command_file_is_executable_in_git():
    if shutil.which("git") is None:
        pytest.skip("git is not installed")
    listing = subprocess.run(
        ["git", "ls-files", "--stage", COMMAND_FILE.name], cwd=LAUNCHERS,
        capture_output=True, text=True,
    ).stdout
    if not listing:
        pytest.skip("the launcher is not in git yet")
    assert listing.startswith("100755"), listing


def default_env_name():
    match = re.search(r'^ENV_NAME="([^"]+)"$', COMMAND_FILE.read_text(), re.MULTILINE)
    assert match, "the .command file has no ENV_NAME line"
    return match.group(1)


def test_command_file_names_the_environment_in_one_place():
    assert COMMAND_FILE.read_text().count(default_env_name()) == 1


# ---------------------------------------------------------------------------
# Windows launcher
# ---------------------------------------------------------------------------


def test_bat_file():
    """The Windows launcher cannot be run on this computer; it is run on Windows in Phase 7.

    Checked here: Windows line endings throughout, the same environment as the macOS launcher
    named in exactly one place, and the same opening lines and messages.
    """
    data = BAT_FILE.read_bytes()
    assert data.endswith(b"\r\n")
    assert data.count(b"\n") == data.count(b"\r\n")
    assert data.count(b"\r") == data.count(b"\r\n")
    text = data.decode("ascii")
    assert text.count(default_env_name()) == 1
    assert re.search(r'^set "ENV_NAME=' + re.escape(default_env_name()) + '"\r$', text,
                     re.MULTILINE)
    lines = [line.strip() for line in text.splitlines()]
    for line in OPENING + NO_CONDA + NO_ENV + NO_COMMAND + APP_PROBLEM:
        assert "echo " + line.format(env="%ENV_NAME%") in lines
    assert r"%USERPROFILE%\miniforge3" in text
    assert "pause" in lines


def test_git_keeps_the_line_endings():
    attributes = subprocess.run(
        ["git", "check-attr", "eol", BAT_FILE.name, COMMAND_FILE.name], cwd=LAUNCHERS,
        capture_output=True, text=True,
    ).stdout
    assert f"{BAT_FILE.name}: eol: crlf" in attributes
    assert f"{COMMAND_FILE.name}: eol: lf" in attributes
