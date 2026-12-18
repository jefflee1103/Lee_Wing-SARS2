"""Tests for the Help page of the app, with Streamlit's AppTest."""

import sys
from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from bigfish_pypeline import __version__, outputs, run_results, runs

pytestmark = pytest.mark.usefixtures("keep_main_module")

PAGE = Path(__file__).resolve().parents[1] / "app" / "app_pages" / "help.py"


@pytest.fixture(autouse=True)
def home(tmp_path, monkeypatch):
    folder = tmp_path / "home"
    monkeypatch.setenv(runs.HOME_VARIABLE, str(folder))
    return folder


def all_text(page):
    return "\n".join(element.value for kind in ("markdown", "caption", "subheader")
                     for element in getattr(page, kind))


def test_help_page_shows_the_steps_versions_and_folders(home):
    page = AppTest.from_file(str(PAGE), default_timeout=60).run()
    assert not page.exception
    text = all_text(page)
    for words in ("Optimise", "Send to Batch", "Results", "bigfish_results", "run_config.yaml",
                  "Images can also come from OMERO: choose **OMERO**, log in and give the image ID.",
                  "keeps going when you close this browser tab or the app", run_results.REPOSITORY_LINK, str(home),
                  "your browser saves it in your downloads folder",
                  "check the folder of images and the folder for the results",
                  "a run uses the first that works of: an NVIDIA graphics card, Apple graphics, the processor"):
        assert words in text, words
    versions = page.table[0].value["value"].to_dict()
    assert not any("git" in name for name in versions)
    assert versions["bigfish-pypeline"] == __version__
    assert versions["numpy"] == outputs.package_versions()["numpy"]
    assert not home.exists()


def test_each_output_file_is_named_with_what_it_holds():
    page = AppTest.from_file(str(PAGE), default_timeout=60).run()
    assert not page.exception
    rows = {}
    for line in all_text(page).splitlines():
        cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
        if len(cells) == 2 and cells[0].startswith("`"):
            rows[cells[0].strip("`")] = cells[1]
    names = ["images.csv", "spots.csv", "clusters.csv", "cells.csv", "per_image/", "qc/",
             outputs.RUN_CONFIG_NAME, outputs.RUN_INFO_NAME, "run.log"]
    assert list(rows) == names
    assert all(len(words.split()) >= 6 for words in rows.values()), rows


def test_the_help_text_names_what_the_user_sees_without_jargon():
    page = AppTest.from_file(str(PAGE), default_timeout=60).run()
    text = all_text(page).lower()
    for jargon in ("diagnostics", "context-aware", "environment", "export"):
        assert jargon not in text, jargon
    # Names of buttons and choices as they appear on the other pages.
    pages = "\n".join(path.read_text(encoding="utf-8") for path in PAGE.parent.glob("*.py") if path != PAGE)
    for label in ("Quick run with defaults", "5. Save & batch", "Download YAML", "Start batch", "Cancel batch", "Inspect",
                  "Earlier run"):
        assert label.lower() in text, label
        assert f'"{label}"' in pages or f'": {label}"' in pages or f'"{label} ' in pages, label


def test_the_device_is_found_only_on_a_button_press(monkeypatch):
    calls = []

    def found():
        calls.append(1)
        return run_results.DeviceReport("cpu", "Processor (cpu)", "Cellpose runs on the CPU, chosen automatically.",
                                        ["Segmentation will be slow on the CPU."])

    monkeypatch.setattr(run_results, "cellpose_device", found)
    page = AppTest.from_file(str(PAGE), default_timeout=60).run()
    assert not calls
    page.button(key="help_find_device").click().run()
    assert not page.exception
    assert calls == [1]
    assert page.success[0].value == "Processor (cpu). Cellpose runs on the CPU, chosen automatically."
    assert "Segmentation will be slow on the CPU." in all_text(page)


def test_opening_the_page_does_not_load_pytorch():
    loaded = "torch" in sys.modules
    page = AppTest.from_file(str(PAGE), default_timeout=60).run()
    assert not page.exception
    if not loaded:
        assert "torch" not in sys.modules
