"""Screen parts shared by the pages: the folder chooser, the OMERO log-in, figures, and problems
shown plainly."""

import contextlib
import io
import sys
import time
from pathlib import Path

import matplotlib.pyplot as plt
import streamlit as st

from bigfish_pypeline import app_tools, notebook, omero_session
from bigfish_pypeline import config as config_module
from bigfish_pypeline import io as image_io

_PICKER_DIR_KEY = "_folder_picker_dir"
_PICKER_TARGET_KEY = "_folder_picker_target"
_MOTION_KEY = "_motion"
# How long a mark for something that has just happened stays on the page, in seconds. The style
# sheet of the app plays its short animation once in this time; the next rerun after it removes the mark.
MOTION_HOLD = 1.5

# The OMERO log-in form. The server, port and user name are kept for the session; the password
# box is emptied as soon as the form is sent, so that the password is kept nowhere.
OMERO_HOST_KEY = "omero_host"
OMERO_PORT_KEY = "omero_port"
OMERO_USER_KEY = "omero_username"
OMERO_PASSWORD_KEY = "omero_password"
_OMERO_PROBLEM_KEY = "_omero_login_problem"
_OMERO_ENDED_KEY = "_omero_login_ended"
OMERO_ENDED_TEXT = "The OMERO log-in has ended. Log in to OMERO again."


def show_problem(error):
    """A problem with a value or an image, as the package's one plain sentence. An OMERO session
    that has ended brings back the log-in form instead (`omero_ended`)."""
    if isinstance(error, image_io.OmeroSessionEnded):
        omero_ended()
    st.error(notebook.problem_text(error))


def omero_ended():
    """The OMERO session has ended: the app forgets its log-in and the page is drawn again, with
    the log-in form and one sentence saying to log in again."""
    omero_session.forget()
    st.session_state[_OMERO_ENDED_KEY] = OMERO_ENDED_TEXT
    st.rerun()


def _log_in_to_omero():
    state = st.session_state
    password = state.get(OMERO_PASSWORD_KEY) or ""
    state[OMERO_PASSWORD_KEY] = ""
    try:
        omero_session.log_in(state.get(OMERO_USER_KEY), password, state.get(OMERO_HOST_KEY),
                             "" if state.get(OMERO_PORT_KEY) is None else state.get(OMERO_PORT_KEY))
    except omero_session.OmeroLoginError as error:
        state[_OMERO_PROBLEM_KEY] = str(error)
    else:
        state.pop(_OMERO_PROBLEM_KEY, None)
        state.pop(_OMERO_ENDED_KEY, None)
    finally:
        del password


def _log_out_of_omero():
    omero_session.log_out()


def omero_login():
    """The OMERO log-in shared by the pages. Logged out: a form with the server, the port, the
    user name and the password. Logged in: who is logged in to which server, and "Log out".
    Returns the app's log-in (`omero_session.OmeroLogin`), or None when logged out."""
    login = omero_session.current_login()
    if login is not None:
        with st.container(horizontal=True, vertical_alignment="center"):
            st.markdown(f"Logged in to OMERO as **{login.username}** on {login.host}, port {login.port}.")
            st.button("Log out", key="omero_log_out", icon=":material/logout:", on_click=_log_out_of_omero)
        return login

    state = st.session_state
    state.setdefault(OMERO_HOST_KEY, config_module.OMERO_HOST)
    state.setdefault(OMERO_PORT_KEY, config_module.OMERO_PORT)
    state.setdefault(OMERO_USER_KEY, "")
    if state.get(_OMERO_ENDED_KEY):
        st.warning(state[_OMERO_ENDED_KEY])
    with st.form("omero_login_form", border=False):
        host_col, port_col = st.columns([3, 1])
        with host_col:
            st.text_input("OMERO server", key=OMERO_HOST_KEY, persist_state="session")
        with port_col:
            st.number_input("Port", min_value=1, max_value=65535, step=1, key=OMERO_PORT_KEY,
                            persist_state="session")
        user_col, password_col = st.columns(2)
        with user_col:
            st.text_input("User name", key=OMERO_USER_KEY, persist_state="session")
        with password_col:
            st.text_input("Password", type="password", key=OMERO_PASSWORD_KEY,
                          help="Used once to log in, and kept nowhere.")
        st.form_submit_button("Log in", key="omero_log_in", type="primary", icon=":material/login:",
                              on_click=_log_in_to_omero)
    problem = state.pop(_OMERO_PROBLEM_KEY, None)
    if problem:
        st.error(problem)
    return None


def show_figure(figure, name, key, width="stretch", alt=None):
    """Show a matplotlib figure and close it.

    The picture is kept for the session under `name`, so that it is drawn again only when
    `key` changes: `figure` may be the figure, or a function that draws it, which is then
    called only when needed.
    """
    kept = st.session_state.setdefault("_figures", {})
    held = kept.get(name)
    if held is None or held[0] != key:
        drawn = figure() if callable(figure) else figure
        if drawn is None:
            kept.pop(name, None)
            return
        buffer = io.BytesIO()
        drawn.savefig(buffer, format="png", dpi=drawn.dpi, bbox_inches="tight")
        plt.close(drawn)
        held = (key, buffer.getvalue())
        kept[name] = held
    elif not callable(figure) and figure is not None:
        plt.close(figure)
    st.image(held[1], width=width, alt=alt)


def forget_figures(*names):
    """Drop the pictures kept by `show_figure` under these names."""
    kept = st.session_state.setdefault("_figures", {})
    for name in names:
        kept.pop(name, None)


def _initial_picker_dir(current_text) -> Path:
    checked = app_tools.check_folder(current_text)
    if checked.ok and checked.path is not None:
        return checked.path
    if checked.path is not None and checked.path.parent.is_dir():
        return checked.path.parent
    return Path.home()


def _set_picker_dir(path_str: str):
    st.session_state[_PICKER_DIR_KEY] = path_str
    st.session_state["_picker_moves"] = st.session_state.get("_picker_moves", 0) + 1


def _recent_list_key(target_key: str) -> str:
    """The key of the "Recent" list of a folder box. It changes each time a folder is chosen,
    so that the list is drawn closed again after a choice."""
    return f"{target_key}_recent_list_{st.session_state.get(f'{target_key}_recent_choices', 0)}"


def _pick_recent_folder(target_key: str, path_str: str, problem_key: str, kind: str = "images"):
    app_tools.record_recent_folder(path_str, kind=kind)
    st.session_state[target_key] = path_str
    st.session_state.pop(problem_key, None)
    st.session_state[f"{target_key}_recent_choices"] = st.session_state.get(f"{target_key}_recent_choices", 0) + 1


def _record_typed_folder(target_key: str, kind: str):
    app_tools.record_recent_folder(st.session_state.get(target_key), kind=kind)


def _select_picker_folder(target_key: str, path_str: str, problem_key: str, kind: str = "images"):
    _pick_recent_folder(target_key, path_str, problem_key, kind)
    st.session_state["_folder_picker_close"] = True


def _cancel_picker():
    st.session_state["_folder_picker_close"] = True


def _use_system_dialog(target_key: str, start_str: str, problem_key: str, kind: str = "images"):
    result = app_tools.choose_folder(start=start_str or None)
    if result.folder is not None:
        _pick_recent_folder(target_key, str(result.folder), problem_key, kind)
        st.session_state["_folder_picker_close"] = True
    elif not result.available:
        st.session_state[problem_key] = result.reason
        st.session_state["_folder_picker_close"] = True


def _breadcrumbs(path: Path) -> list[tuple[str, Path]]:
    chain = list(reversed([path, *path.parents]))
    if len(chain) <= 4:
        return [(part.name or str(part), part) for part in chain]
    return [("…", chain[-4]), *((part.name or str(part), part) for part in chain[-3:])]


def _count_badge_label(count: int, extension) -> str:
    if isinstance(extension, str) and extension.strip():
        ext = extension.strip()
        noun = "file" if count == 1 else "files"
        return f"{count} {ext} {noun}"
    noun = "image" if count == 1 else "images"
    return f"{count} {noun}"


@st.dialog("Choose a folder", width="medium", icon=":material/folder_open:")
def _folder_picker_dialog(target_key: str, problem_key: str, extension=None, kind: str = "images"):
    if st.session_state.pop("_folder_picker_close", False):
        st.rerun()
    current_dir = Path(st.session_state.get(_PICKER_DIR_KEY) or str(Path.home()))
    listing = app_tools.list_subfolders(current_dir, extension=extension)
    shortcuts = app_tools.folder_shortcuts()
    recents = app_tools.recent_folders(kind=kind)

    with st.container(horizontal=True):
        for idx, (label, shortcut_path) in enumerate(shortcuts):
            st.button(
                label,
                key=f"_picker_short_{idx}",
                icon=":material/home:" if label == "Home" else ":material/folder_special:",
                on_click=_set_picker_dir,
                args=(str(shortcut_path),),
            )
        if recents:
            # The key changes with each move, so that the list is drawn closed again after a choice.
            with st.popover("Recent", icon=":material/history:",
                            key=f"_picker_recent_list_{st.session_state.get('_picker_moves', 0)}"):
                for idx, folder in enumerate(recents):
                    st.button(
                        app_tools.recent_folder_label(folder),
                        key=f"_picker_recent_{idx}",
                        help=str(folder),
                        width="stretch",
                        on_click=_set_picker_dir,
                        args=(str(folder),),
                    )

    with st.container(horizontal=True, vertical_alignment="center"):
        st.button(
            "Up",
            key="_picker_up",
            icon=":material/arrow_upward:",
            disabled=listing.parent is None,
            on_click=_set_picker_dir,
            args=(str(listing.parent) if listing.parent is not None else str(listing.folder),),
        )
        for idx, (crumb_label, crumb_path) in enumerate(_breadcrumbs(listing.folder)):
            is_current = crumb_path == listing.folder
            st.button(
                crumb_label,
                key=f"_picker_crumb_{idx}",
                type="secondary",
                disabled=is_current,
                help=str(crumb_path),
                on_click=_set_picker_dir,
                args=(str(crumb_path),),
            )
        if listing.image_count is not None:
            st.badge(_count_badge_label(listing.image_count, extension), color="blue" if listing.image_count else "gray")

    st.caption(f"Current folder: `{listing.folder}`")

    with st.container(height=320, border=True, gap=None):
        if listing.problem:
            st.warning(listing.problem)
        elif not listing.subfolders:
            st.caption("No subfolders in this folder.")
        else:
            for idx, entry in enumerate(listing.subfolders):
                suffix = f" ({entry.image_count})" if entry.image_count is not None and entry.image_count > 0 else ""
                st.button(
                    f"{entry.name}{suffix}",
                    key=f"_picker_sub_{idx}",
                    icon=":material/folder:",
                    type="tertiary",
                    width="content",
                    disabled=not entry.readable,
                    help=str(entry.path),
                    on_click=_set_picker_dir,
                    args=(str(entry.path),),
                )

    with st.container(horizontal=True, horizontal_alignment="distribute"):
        if app_tools.folder_dialog_available():
            system_label = "Open system Finder…" if sys.platform == "darwin" else "System folder dialog…"
            st.button(
                system_label,
                key="_picker_system_dialog",
                icon=":material/open_in_new:",
                on_click=_use_system_dialog,
                args=(target_key, str(listing.folder), problem_key, kind),
            )
        with st.container(horizontal=True):
            st.button("Cancel", key="_picker_cancel", on_click=_cancel_picker)
            st.button(
                "Select this folder",
                key="_picker_select",
                type="primary",
                icon=":material/check:",
                disabled=listing.problem is not None,
                on_click=_select_picker_folder,
                args=(target_key, str(listing.folder), problem_key, kind),
            )


def _recent_buttons(key, recents, problem_key, kind):
    for idx, folder in enumerate(recents):
        st.button(
            app_tools.recent_folder_label(folder),
            key=f"{key}_recent_{idx}",
            help=str(folder),
            width="stretch",
            on_click=_pick_recent_folder,
            args=(key, str(folder), problem_key, kind),
        )


def folder_chooser(label, key, help=None, narrow=False, extension=None, kind="images"):
    """A text box for a folder, with an instant in-app Browse picker and recent folders.

    `kind` (one of `app_tools.RECENT_KINDS`) names the list of recent folders the box offers
    and adds to: a folder chosen, or typed and confirmed with Enter, goes on that list.
    Returns `app_tools.PathCheck` for the folder given (its `problem` is a plain sentence,
    or None). `narrow` puts the actions under the box, for the sidebar.
    """
    problem_key = f"{key}_dialog_problem"
    st.session_state.setdefault(key, "")
    recents = app_tools.recent_folders(kind=kind)
    typed = dict(
        key=key,
        help=help,
        persist_state="session",
        on_change=_record_typed_folder,
        args=(key, kind),
    )

    if narrow:
        st.text_input(label, placeholder="Type or paste the path of a folder", **typed)
        with st.container(horizontal=True):
            browse_clicked = st.button("Browse", key=f"{key}_browse", icon=":material/folder_open:")
            if recents:
                with st.popover("Recent", icon=":material/history:", key=_recent_list_key(key)):
                    _recent_buttons(key, recents, problem_key, kind)
    else:
        with st.container(horizontal=True, vertical_alignment="bottom"):
            st.text_input(
                label,
                width="stretch",
                placeholder="Type or paste the path of a folder, or press Browse",
                **typed,
            )
            browse_clicked = st.button("Browse", key=f"{key}_browse", icon=":material/folder_open:", width="content")
            if recents:
                with st.popover("Recent", icon=":material/history:", width="content", key=_recent_list_key(key)):
                    _recent_buttons(key, recents, problem_key, kind)

    if browse_clicked:
        st.session_state[_PICKER_DIR_KEY] = str(_initial_picker_dir(st.session_state.get(key)))
        st.session_state[_PICKER_TARGET_KEY] = key
        _folder_picker_dialog(key, problem_key, extension=extension, kind=kind)

    if st.session_state.get(problem_key):
        st.warning(f"{st.session_state[problem_key]} Type the path in the box instead.")
    return app_tools.check_folder(st.session_state.get(key))


@contextlib.contextmanager
def running(label):
    """A box that shows what a step is doing while it runs: `label`, then one line for each
    part, written with the function this gives. On a problem the box says that the step
    stopped, and the problem goes on to the caller."""
    with st.status(f"{label}…", expanded=True) as status:
        try:
            yield st.write
        except BaseException:
            status.update(label=f"{label}: stopped", state="error", expanded=False)
            raise
        status.update(label=f"{label}: done", state="complete", expanded=False)


def readout(key):
    """A row of figures read as one line: the `st.metric` calls inside it sit side by side, each
    as wide as its own text and without a box (styled in `app.py`)."""
    return st.container(key=f"readout_{key}", horizontal=True, gap="large")


def _motion(page):
    return st.session_state.setdefault(_MOTION_KEY, {}).setdefault(page, {})


def arrived(page):
    """Note that something new is about to be shown on `page`: the result of a step that has just
    run, or settings sent from another page. `motion_marks` marks it the next time the page is drawn."""
    state = _motion(page)
    state["arrivals"] = state.get("arrivals", 0) + 1
    state["arrival_shown"] = None
    state["arrival_waiting"] = True


def view_panel(view):
    """The container for the view or step shown. Its key holds `view`, so the browser draws it
    afresh after a change of view, and the animation of `motion_marks` starts with the new content."""
    return st.container(key=f"view_panel_{view}")


def arrival(page, name, **container):
    """A container for what `arrived` announces on `page`. Its key changes with each arrival, so the
    browser draws it afresh and its animation starts when the new content is shown."""
    return st.container(key=f"arrival_{name}_{_motion(page).get('arrivals', 0)}", **container)


def motion_marks(page, view=None, order=()):
    """One hidden element whose class names tell the style sheet in `app.py` what has just
    happened on `page`, so that it can show it with a short animation. Call it before the view is
    drawn: the browser starts an animation when an element that the rule names is first drawn, so
    the marks must be the ones of this run by then.

    `view` is the view or step shown and `order` all of them in order: after a change of view the
    container of `view_panel` comes in from the side the user moved towards. After `arrived` the
    containers of `arrival` come into focus once, in the view where the arrival was first shown; the
    first arrival in each view is also marked `onward`, for the arrow of the "Next" button.

    A mark stays for `MOTION_HOLD`, so that a rerun straight after does not cut the animation. The
    marks alternate between two names (`-a`, `-b`) because a browser plays an animation again on an
    element that stays only when its name changes."""
    now = time.monotonic()
    state = _motion(page)
    classes = ["bf-marks"]

    previous = state.get("view")
    if view != previous and view in order and previous in order:
        state["direction"] = "fwd" if order.index(view) > order.index(previous) else "back"
        state["turns"] = state.get("turns", 0) + 1
        state["turn_at"] = now
    state["view"] = view
    if state.get("turn_at") is not None and now - state["turn_at"] < MOTION_HOLD:
        classes.append(f"bf-{state['direction']}-{'ab'[state['turns'] % 2]}")

    if state.get("arrival_waiting"):
        if state.get("arrival_shown") is None:
            state["arrival_shown"] = now
            state["arrival_view"] = view
            seen = state.setdefault("arrival_views", [])
            state["arrival_first"] = view not in seen
            if view not in seen:
                seen.append(view)
        if now - state["arrival_shown"] >= MOTION_HOLD:
            state["arrival_waiting"] = False
        elif view == state["arrival_view"]:
            name = "ab"[state["arrivals"] % 2]
            classes.append(f"bf-arrived-{name}")
            if state["arrival_first"]:
                classes.append(f"bf-onward-{name}")

    st.html(f'<span class="{" ".join(classes)}"></span>')


def done_marks(done):
    """A second hidden element for the step bar: `done` holds the positions, from 1, of the steps
    that are finished, and the style sheet of the step bar ticks them. Call it once the page knows
    which steps are finished."""
    st.html(f'<span class="{" ".join(["bf-marks", *(f"bf-done-{position}" for position in done)])}"></span>')
