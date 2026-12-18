"""Tests for the marks that tell the style sheet of the app what has just happened on a page."""

import re
from pathlib import Path
from types import SimpleNamespace

import pytest

APP = Path(__file__).resolve().parents[1] / "app"
STEPS = ["image", "spots", "clusters"]


@pytest.fixture
def parts(monkeypatch):
    """`page_parts` with a session of its own, a clock the test sets, and the marks it writes."""
    monkeypatch.syspath_prepend(str(APP))
    import page_parts

    written = []
    clock = SimpleNamespace(now=100.0, monotonic=lambda: clock.now)
    monkeypatch.setattr(page_parts, "st", SimpleNamespace(session_state={}, html=written.append))
    monkeypatch.setattr(page_parts, "time", clock)
    return SimpleNamespace(module=page_parts, written=written, clock=clock)


def marks(parts, **arguments):
    parts.module.motion_marks("optimise", **arguments)
    return set(re.search(r'class="([^"]*)"', parts.written[-1]).group(1).split())


def test_a_page_drawn_for_the_first_time_has_no_animation(parts):
    assert marks(parts, view="image", order=STEPS) == {"bf-marks"}


def test_a_later_step_comes_in_forwards_and_an_earlier_one_backwards(parts):
    marks(parts, view="image", order=STEPS)
    assert marks(parts, view="clusters", order=STEPS) == {"bf-marks", "bf-fwd-b"}
    assert marks(parts, view="spots", order=STEPS) == {"bf-marks", "bf-back-a"}


def test_two_moves_the_same_way_get_different_names_so_that_both_are_played(parts):
    marks(parts, view="image", order=STEPS)
    first = marks(parts, view="spots", order=STEPS)
    second = marks(parts, view="clusters", order=STEPS)
    assert first == {"bf-marks", "bf-fwd-b"}
    assert second == {"bf-marks", "bf-fwd-a"}


def test_the_mark_of_a_move_stays_for_a_short_time_only(parts):
    marks(parts, view="image", order=STEPS)
    marks(parts, view="spots", order=STEPS)
    parts.clock.now += parts.module.MOTION_HOLD / 2
    assert marks(parts, view="spots", order=STEPS) == {"bf-marks", "bf-fwd-b"}
    parts.clock.now += parts.module.MOTION_HOLD
    assert marks(parts, view="spots", order=STEPS) == {"bf-marks"}


def test_an_arrival_is_marked_from_the_first_time_it_is_drawn(parts):
    marks(parts, view="spots", order=STEPS)
    parts.module.arrived("optimise")
    parts.clock.now += 60
    assert marks(parts, view="spots", order=STEPS) == {"bf-marks", "bf-arrived-b", "bf-onward-b"}
    parts.clock.now += parts.module.MOTION_HOLD / 2
    assert marks(parts, view="spots", order=STEPS) == {"bf-marks", "bf-arrived-b", "bf-onward-b"}
    parts.clock.now += parts.module.MOTION_HOLD
    assert marks(parts, view="spots", order=STEPS) == {"bf-marks"}
    assert marks(parts, view="spots", order=STEPS) == {"bf-marks"}


def test_a_second_arrival_gets_the_other_name(parts):
    parts.module.arrived("optimise")
    assert "bf-arrived-b" in marks(parts, view="spots", order=STEPS)
    parts.module.arrived("optimise")
    assert "bf-arrived-a" in marks(parts, view="spots", order=STEPS)


def test_only_the_first_arrival_in_a_view_points_onwards(parts):
    parts.module.arrived("optimise")
    assert "bf-onward-b" in marks(parts, view="spots", order=STEPS)
    parts.module.arrived("optimise")
    assert marks(parts, view="spots", order=STEPS) == {"bf-marks", "bf-arrived-a"}
    parts.module.arrived("optimise")
    assert marks(parts, view="clusters", order=STEPS) == {"bf-marks", "bf-fwd-b", "bf-arrived-b", "bf-onward-b"}


def test_an_arrival_on_one_page_is_not_marked_on_another(parts):
    parts.module.arrived("batch")
    assert marks(parts, view="spots", order=STEPS) == {"bf-marks"}


def test_an_arrival_is_marked_only_in_the_view_where_it_was_first_shown(parts):
    marks(parts, view="spots", order=STEPS)
    parts.module.arrived("optimise")
    assert "bf-arrived-b" in marks(parts, view="spots", order=STEPS)
    assert marks(parts, view="clusters", order=STEPS) == {"bf-marks", "bf-fwd-b"}
    assert "bf-arrived-b" in marks(parts, view="spots", order=STEPS)


def test_the_container_of_an_arrival_gets_a_new_key_with_each_arrival(parts, monkeypatch):
    keys = []
    monkeypatch.setattr(parts.module.st, "container", lambda **arguments: keys.append(arguments), raising=False)
    parts.module.arrival("optimise", "spots")
    parts.module.arrival("optimise", "spots")
    parts.module.arrived("optimise")
    parts.module.arrival("optimise", "spots", border=True)
    parts.module.view_panel("clusters")
    assert keys == [
        {"key": "arrival_spots_0"},
        {"key": "arrival_spots_0"},
        {"key": "arrival_spots_1", "border": True},
        {"key": "view_panel_clusters"},
    ]


def test_finished_steps_are_marked_by_position(parts):
    parts.module.done_marks([1, 3])
    assert 'class="bf-marks bf-done-1 bf-done-3"' in parts.written[-1]
    parts.module.done_marks([])
    assert 'class="bf-marks"' in parts.written[-1]


def test_the_crumbs_of_a_long_path_go_back_one_level_at_a_time(parts):
    path = Path("/a/b/c/d/e")
    crumbs = parts.module._breadcrumbs(path)
    assert crumbs == [("…", Path("/a/b")), ("c", Path("/a/b/c")), ("d", Path("/a/b/c/d")), ("e", path)]
    short = parts.module._breadcrumbs(Path("/a/b"))
    assert short == [("/", Path("/")), ("a", Path("/a")), ("b", Path("/a/b"))]


def test_the_recent_list_of_a_folder_box_gets_a_new_key_after_a_choice(parts, monkeypatch, tmp_path):
    """A new key makes the browser draw the list closed again."""
    monkeypatch.setattr(parts.module.app_tools, "record_recent_folder", lambda *args, **kwargs: None)
    before = parts.module._recent_list_key("results_folder")
    parts.module._pick_recent_folder("results_folder", str(tmp_path), "results_folder_dialog_problem", "runs")
    after = parts.module._recent_list_key("results_folder")
    assert before != after and parts.module._recent_list_key("results_folder") == after
    assert parts.module.st.session_state["results_folder"] == str(tmp_path)
    assert parts.module._recent_list_key("batch_output_folder") == "batch_output_folder_recent_list_0"

    moves = parts.module.st.session_state.get("_picker_moves", 0)
    parts.module._set_picker_dir(str(tmp_path))
    assert parts.module.st.session_state["_picker_moves"] == moves + 1
