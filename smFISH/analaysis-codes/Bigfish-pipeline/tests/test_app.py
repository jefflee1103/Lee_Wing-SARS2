"""Tests for the app: its pages, its settings file and the `bigfish-pypeline app` command."""

import os
import signal
import socket
import subprocess
import sys
import time
import tomllib
import urllib.request
from pathlib import Path

import pytest
import streamlit as st
from streamlit.testing.v1 import AppTest

from bigfish_pypeline import cli

APP = Path(__file__).resolve().parents[1] / "app"
PAGES = {
    "optimise": "Optimise",
    "batch": "Batch",
    "results": "Results",
    "help": "Help",
}


pytestmark = pytest.mark.usefixtures("keep_main_module")


# ---------------------------------------------------------------------------
# The pages
# ---------------------------------------------------------------------------


def test_the_app_opens_on_the_optimise_page():
    app = AppTest.from_file(str(APP / "app.py")).run()
    assert not app.exception
    assert [title.value for title in app.title] == ["Optimise"]


@pytest.mark.parametrize("name, title", PAGES.items())
def test_each_page_opens_and_shows_its_title(name, title):
    page = AppTest.from_file(str(APP / "app_pages" / f"{name}.py")).run()
    assert not page.exception
    assert [element.value for element in page.title] == [title]
    assert page.markdown[0].value  # a sentence on what the page is for


@pytest.mark.parametrize("name, title", PAGES.items())
def test_each_navigation_page_switches_cleanly(name, title):
    app = AppTest.from_file(str(APP / "app.py")).run()
    app.switch_page(f"app_pages/{name}.py").run()
    assert not app.exception
    assert [element.value for element in app.title] == [title]


def style_blocks(app):
    return [element.proto.body for element in app.get("html") if "<style>" in element.proto.body]


@pytest.mark.parametrize("name", PAGES)
def test_every_page_gets_the_readable_text_style(name):
    """Captions and selected options are restyled on every page, in both themes."""
    app = AppTest.from_file(str(APP / "app.py")).run()
    app.switch_page(f"app_pages/{name}.py").run()
    assert not app.exception
    [style] = [body for body in style_blocks(app) if "stCaptionContainer" in body]
    # Colours are mixed from the inherited text colour, so the one rule serves the light and the dark theme.
    assert "currentColor 78%" in style
    assert 'button[data-selected="true"]:not(.st-key-opt_tab button)' in style
    assert "stBaseButton-tertiary" in style
    assert "stMarkdownBadge" in style
    # No colours of the background are overridden: only text colours change.
    assert "background" not in style


@pytest.mark.parametrize("name", PAGES)
def test_every_page_gets_the_motion_style(name):
    """The animations are in one style block on every page, with a calm version for reduced motion."""
    app = AppTest.from_file(str(APP / "app.py")).run()
    app.switch_page(f"app_pages/{name}.py").run()
    assert not app.exception
    [style] = [body for body in style_blocks(app) if "@keyframes" in body]
    for mark in ("bf-fwd-a", "bf-fwd-b", "bf-back-a", "bf-back-b"):
        assert f'.stApp:has(.{mark}) [class*="st-key-view_panel_"]' in style
    # Only what has just arrived comes into focus, not the whole panel.
    for mark in ("bf-arrived-a", "bf-arrived-b"):
        assert f'.stApp:has(.{mark}) [class*="st-key-arrival_"]' in style
        assert f'.stApp:has(.{mark}) [class*="st-key-view_panel_"]' not in style
    moving, reduced = style.split("@media (prefers-reduced-motion: reduce)")
    assert "translateX" in moving and "blur" in moving
    assert "bf-fade-a" in reduced and "bf-fade-b" in reduced
    for moving_name in ("animation: bf-fwd", "animation: bf-back", "bf-sharpen", "bf-nudge", "bf-onward"):
        assert moving_name not in reduced
    # The hidden element that carries the marks takes no room on the page.
    assert ".stElementContainer:has(.bf-marks) { display: none; }" in style


@pytest.mark.parametrize("name", ["optimise", "batch"])
def test_a_page_with_views_writes_its_marks(name):
    """A newly opened page has marks for no animation; Optimise has a second element for its step bar."""
    app = AppTest.from_file(str(APP / "app.py")).run()
    app.switch_page(f"app_pages/{name}.py").run()
    assert not app.exception
    marks = [element.proto.body for element in app.get("html") if "bf-marks" in element.proto.body
             and "<style>" not in element.proto.body]
    assert marks == ['<span class="bf-marks"></span>'] * (2 if name == "optimise" else 1)


def test_the_readable_text_style_gives_enough_contrast():
    """The colours the style makes, worked out for each theme of the settings file, reach 4.5:1."""
    config = tomllib.loads((APP / ".streamlit" / "config.toml").read_text(encoding="utf-8"))["theme"]

    def rgb(text):
        text = text.lstrip("#")
        return [int(text[i:i + 2], 16) for i in (0, 2, 4)]

    def mix(first, second, share):
        return [share * a + (1 - share) * b for a, b in zip(first, second)]

    def luminance(colour):
        parts = [value / 255 for value in colour]
        parts = [v / 12.92 if v <= 0.03928 else ((v + 0.055) / 1.055) ** 2.4 for v in parts]
        return 0.2126 * parts[0] + 0.7152 * parts[1] + 0.0722 * parts[2]

    def contrast(first, second):
        high, low = sorted([luminance(first), luminance(second)], reverse=True)
        return (high + 0.05) / (low + 0.05)

    for mode in ("light", "dark"):
        theme = config[mode]
        text = rgb(theme["textColor"])
        primary = rgb(theme["primaryColor"])
        selected = mix(rgb("#bb5a38"), text, 0.6)
        for surface in (theme["backgroundColor"], theme["secondaryBackgroundColor"], theme["sidebar"]["backgroundColor"]):
            background = rgb(surface)
            caption = mix(text, background, 0.78)
            assert 4.5 <= contrast(caption, background) < contrast(text, background), (mode, surface)
            # A selected option sits on the accent colour at 10 % over the background.
            assert contrast(selected, mix(primary, background, 0.1)) >= 4.5, (mode, surface)


# ---------------------------------------------------------------------------
# The settings file
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def settings():
    text = (APP / ".streamlit" / "config.toml").read_text(encoding="utf-8")
    return text, tomllib.loads(text)


def test_the_font_is_inter_from_files_in_the_app_folder(settings):
    _, config = settings
    theme = config["theme"]
    assert theme["font"].split(",")[0].strip() == "Inter"
    faces = theme["fontFaces"]
    assert faces and {face["family"] for face in faces} == {"Inter"}
    assert {face["style"] for face in faces} == {"normal", "italic"}
    for face in faces:
        assert face["weight"] == "100 900"
        # Streamlit serves the `static` folder of the app under `app/static/`.
        assert face["url"].startswith("app/static/")
        assert (APP / face["url"].removeprefix("app/")).is_file(), face["url"]


def test_code_is_shown_in_the_computers_own_fixed_width_font(settings):
    _, config = settings
    assert config["theme"]["codeFont"] == "monospace"


def test_static_serving_is_on_and_usage_statistics_are_off(settings):
    _, config = settings
    assert config["server"]["enableStaticServing"] is True
    assert config["browser"]["gatherUsageStats"] is False


def test_the_deploy_button_and_the_developer_menu_are_left_out(settings):
    _, config = settings
    assert config["client"]["toolbarMode"] == "viewer"


def test_dual_light_and_dark_themes_and_typography_are_configured(settings):
    _, config = settings
    theme = config["theme"]
    assert theme["headingFontSizes"] == ["28px", "20px", "16px", "14px"]
    assert theme["paddingTop"] == "1.5rem"
    assert theme["sidebar"]["paddingTop"] == "1rem"
    for mode in ("light", "dark"):
        variant = theme[mode]
        assert "chartCategoricalColors" in variant
        assert "dataframeHeaderBackgroundColor" in variant
        assert "sidebar" in variant
        for key in ("backgroundColor", "secondaryBackgroundColor", "textColor", "primaryColor", "borderColor"):
            assert key in variant["sidebar"]
            assert key in variant


def test_the_settings_file_names_no_outside_server(settings):
    text, _ = settings
    assert "http" not in text.lower()


def test_the_licence_of_the_font_is_kept_with_it():
    assert (APP / "static" / "Inter" / "LICENSE.txt").is_file()


# ---------------------------------------------------------------------------
# The command: what it starts and what it says
# ---------------------------------------------------------------------------


class StandInProcess:
    """Takes the place of the Streamlit process: records how it was started."""

    started = []
    interrupts = 0
    code = 0

    def __init__(self, command, cwd=None):
        self.command = command
        self.cwd = cwd
        self.waits = 0
        self.terminated = False
        StandInProcess.started.append(self)

    def wait(self, timeout=None):
        self.waits += 1
        if self.waits == 1 and StandInProcess.interrupts:
            raise KeyboardInterrupt
        return StandInProcess.code

    def terminate(self):
        self.terminated = True


@pytest.fixture
def stand_in(monkeypatch):
    StandInProcess.started = []
    StandInProcess.interrupts = 0
    StandInProcess.code = 0
    monkeypatch.setattr(cli.subprocess, "Popen", StandInProcess)
    return StandInProcess


def test_the_command_starts_streamlit_on_the_app_in_its_own_folder(stand_in, capsys):
    assert cli.main(["app"]) == cli.EXIT_OK
    [process] = stand_in.started
    assert process.command[:6] == [sys.executable, "-m", "streamlit", "run", "app.py", "--server.showEmailPrompt=false"]
    assert process.cwd == APP
    assert (process.cwd / "app.py").is_file()
    assert "Ctrl+C" in capsys.readouterr().out


def test_ctrl_c_ends_the_command_quietly(stand_in, capsys):
    stand_in.interrupts = 1
    assert cli.main(["app"]) == cli.EXIT_OK
    captured = capsys.readouterr()
    assert captured.err == ""
    assert not stand_in.started[0].terminated


def test_a_streamlit_that_stops_with_a_problem_is_reported(stand_in, capsys):
    stand_in.code = 2
    assert cli.main(["app"]) == cli.EXIT_PROBLEM
    assert "Problem:" in capsys.readouterr().err


def test_a_missing_app_folder_is_reported_in_one_line(stand_in, monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(cli, "APP_FOLDER", tmp_path / "no app here")
    assert cli.main(["app"]) == cli.EXIT_PROBLEM
    captured = capsys.readouterr()
    assert captured.err.startswith("Problem: the app was not found")
    assert len(captured.err.strip().splitlines()) == 1
    assert "Traceback" not in captured.err
    assert stand_in.started == []


def test_a_missing_streamlit_is_reported_in_one_line(stand_in, monkeypatch, capsys):
    real = cli.importlib.util.find_spec
    monkeypatch.setattr(cli.importlib.util, "find_spec",
                        lambda name, *args: None if name == "streamlit" else real(name, *args))
    assert cli.main(["app"]) == cli.EXIT_PROBLEM
    captured = capsys.readouterr()
    assert captured.err.startswith("Problem: Streamlit is not installed")
    assert len(captured.err.strip().splitlines()) == 1
    assert stand_in.started == []


def test_the_help_lists_the_app_command(capsys):
    assert cli.main([]) == cli.EXIT_OK
    out = capsys.readouterr().out
    assert "{batch,check,app}" in out
    assert "open the app in your web browser" in out


# ---------------------------------------------------------------------------
# The command: a real start
# ---------------------------------------------------------------------------


def free_port():
    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        return probe.getsockname()[1]


def answers(url):
    try:
        with urllib.request.urlopen(url, timeout=2) as reply:
            return reply.status == 200 and reply.read().strip() == b"ok"
    except OSError:
        return False


def test_the_terminal_never_asks_for_an_email_address(tmp_path):
    """Without a credentials file, Streamlit does not stop to ask when the command's options are used."""
    home = tmp_path / "home"
    home.mkdir()
    script = (
        "import sys\n"
        "from streamlit import config\n"
        "from streamlit.runtime.credentials import check_credentials\n"
        "from bigfish_pypeline import cli\n"
        "for option in cli.APP_STREAMLIT_OPTIONS:\n"
        "    key, value = option.removeprefix('--').split('=')\n"
        "    config.set_option(key, value == 'true')\n"
        "config.set_option('server.headless', False)\n"
        "check_credentials()\n"
        "print('no question')\n"
    )
    env = {**os.environ, "HOME": str(home), "USERPROFILE": str(home)}
    result = subprocess.run([sys.executable, "-c", script], env=env, stdin=subprocess.DEVNULL,
                            capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip().endswith("no question")
    assert list(home.iterdir()) == []


@pytest.mark.skipif(sys.platform == "win32", reason="stopped with Ctrl+C as on macOS and Linux")
def test_the_command_starts_the_app_from_another_folder(tmp_path):
    work = tmp_path / "a folder with spaces"
    work.mkdir()
    home = tmp_path / "home"
    home.mkdir()
    port = free_port()
    env = {
        **os.environ,
        "HOME": str(home),
        "STREAMLIT_SERVER_HEADLESS": "true",  # no browser window is opened by the test
        "STREAMLIT_SERVER_PORT": str(port),
        "STREAMLIT_SERVER_ADDRESS": "127.0.0.1",
    }
    process = subprocess.Popen(
        [sys.executable, "-m", "bigfish_pypeline.cli", "app"], cwd=work, env=env,
        stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        start_new_session=True,
    )
    group = process.pid
    try:
        health = f"http://127.0.0.1:{port}/_stcore/health"
        deadline = time.monotonic() + 90
        while not answers(health):
            assert process.poll() is None, process.stdout.read()
            assert time.monotonic() < deadline, "the app did not answer within 90 seconds"
            time.sleep(0.3)
        # The page itself is served too.
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/", timeout=5) as page:
            assert page.status == 200
        # What Ctrl+C in a terminal does: the signal goes to the command and to Streamlit.
        os.killpg(group, signal.SIGINT)
        output, _ = process.communicate(timeout=30)
        assert process.returncode == 0, output
        assert "Traceback" not in output
    finally:
        try:
            os.killpg(group, signal.SIGKILL)
        except ProcessLookupError:
            pass
        process.wait()
    with pytest.raises(ProcessLookupError):
        os.killpg(group, 0)
    assert not answers(f"http://127.0.0.1:{port}/_stcore/health")
    assert list(work.iterdir()) == []
    assert list(home.iterdir()) == []
