"""Batch page: configure and start a batch over a folder of images or images on OMERO, or watch
the live run.

The settings come from the Optimise page (`app_tools.SEND_TO_BATCH_KEY`), from a settings file
or from the `run_config.yaml` of an earlier run. The batch starts via `runs.start_run` as an
independent process and is watched with `runs.watch_run`. For OMERO images the app's log-in is
handed to the batch; the app lets go of its connection once the run has its run folder or has ended.
"Show results" leaves the run folder under `app_tools.RESULTS_RUN_FOLDER_KEY` for the Results page.
"""

import sys
from pathlib import Path

import pandas as pd
import streamlit as st

APP_FOLDER = str(Path(__file__).resolve().parents[1])
if APP_FOLDER not in sys.path:
    sys.path.insert(0, APP_FOLDER)

import page_parts  # noqa: E402

from bigfish_pypeline import app_tools, io, omero_session, run_results, runs  # noqa: E402
from bigfish_pypeline.config import ConfigError  # noqa: E402

KEEP = "session"
REFRESH_S = 2
LOG_LINES = 15
OTHER_RUN = "__other__"
RESULTS_PAGE = "app_pages/results.py"

BATCH_TABS = {
    "configure": ":material/tune: Configure & start",
    "live": ":material/monitoring: Live / last run",
}
SHORT_SOURCE_WORDS = {
    app_tools.FROM_OPTIMISE: "From Optimise",
    app_tools.FROM_FILE: "Settings file",
    app_tools.FROM_RUN: "Earlier run",
}
STATE_BADGES = {
    runs.STARTING: ("blue", ":material/schedule:"),
    runs.RUNNING: ("blue", ":material/sync:"),
    runs.FINISHED: ("green", ":material/check_circle:"),
    runs.CANCELLED: ("orange", ":material/cancel:"),
    runs.STOPPED: ("red", ":material/error:"),
    runs.NOT_STARTED: ("red", ":material/error:"),
    runs.MISSING: ("gray", ":material/help:"),
}

CANCEL_PENDING_KEY = "batch_cancel_pending"
CANCEL_CONFIRM_TEXT = (
    "**Cancel this batch?** Images already finished are kept and combined into the tables. "
    "Images in progress are stopped and left out, and no new image starts."
)
CANCEL_TEXT = (
    "Cancel asked for. No new image starts, the images in progress are stopped and left out, and the "
    "images already finished are kept and combined into the tables."
)
HANDED_OVER_KEY = "batch_omero_handed_over"
HANDED_OVER_TEXT = "The batch now holds the OMERO log-in: log in again for further OMERO work in the app."
HANDED_OVER_ENDED_TEXT = "This batch ended the OMERO log-in it was given: log in again for further OMERO work in the app."
NOT_STARTED_TEXT = (
    "The batch did not start. The lines below, written by the program, say why: put it right in "
    "**Configure & start** and start the batch again."
)
OPTIMISE_MEMORY_TEXT = (
    "The Optimise page gives its memory back when the batch starts, so the batch may be able to process "
    "more images at once than shown here."
)
OUTLIVES_TEXT = (
    "The batch runs on its own: it keeps going when you close this browser tab or stop the app, and "
    "this page finds it again when the app is next opened. Only Cancel stops it."
)

for _key, _value in {
    "batch_settings_file": "",
    "batch_earlier_run": None,
    "batch_repeat": app_tools.REPEAT_RUN,
    "batch_input_source": app_tools.LOCAL_SOURCE,
    "batch_omero_by": app_tools.BY_IMAGES,
    "batch_dataset_id": None,
    "batch_image_ids": "",
}.items():
    st.session_state.setdefault(_key, _value)


def show_lines(lines, kind=st.error):
    kind("  \n".join(lines))


def go_to_configure():
    st.session_state["batch_tab"] = "configure"


def missing_image_folder(config):
    """Whether the settings name a local image folder that is not there."""
    if config is None or config.run.input.source != app_tools.LOCAL_SOURCE:
        return False
    folder = config.full_input_folder()
    try:
        return folder is not None and not folder.is_dir()
    except OSError:
        return False


def optimise_holds_memory():
    """Whether the Optimise page holds results in memory, which it gives back when a batch starts
    (`app_tools.let_go_of_optimise`)."""
    for key in app_tools.OPTIMISE_HELD_KEYS:
        held = st.session_state.get(key)
        if held is None:
            continue
        if key == "opt_step_results" and isinstance(held, dict) and set(held) <= set(app_tools.OPTIMISE_KEPT_STEPS):
            continue
        return True
    return False


# ---------------------------------------------------------------------------
# Where the settings come from
# ---------------------------------------------------------------------------


def from_optimise(handover):
    st.badge("Sent from Optimise", icon=":material/check_circle:", color="green")
    st.caption(app_tools.handover_note(handover))
    return handover["config"], ("optimise", app_tools.hash_settings(handover)), "sent from the Optimise page"


def from_file():
    st.text_input(
        "Settings file",
        key="batch_settings_file",
        persist_state=KEEP,
        placeholder="Type or paste the path of a settings file (.yaml)",
        help="A settings file (.yaml) saved from the Optimise page or the notebook, or the `run_config.yaml` of an "
        "earlier run.",
    )
    if not (st.session_state["batch_settings_file"] or "").strip():
        st.info("Give the settings file to use.")
        return None, None, None
    loaded = app_tools.load_batch_settings(st.session_state["batch_settings_file"])
    if not loaded.ok:
        show_lines(loaded.problem)
        return None, None, None
    return loaded.config, ("file", app_tools.file_identity(loaded.path)), loaded.path


def earlier_runs():
    """The runs started from the app whose folder holds their settings, newest first."""
    found = []
    for recent in runs.recent_runs():
        if recent.run_folder is not None and (recent.run_folder / "run_config.yaml").is_file():
            found.append(recent)
    return found


def from_run():
    listed = earlier_runs()
    labels = {
        str(recent.run_folder): f"{recent.run_folder.name} (started {run_results.time_text(recent.started)})"
        for recent in listed
    }
    labels[OTHER_RUN] = "Another run folder"
    if st.session_state["batch_earlier_run"] not in labels:
        st.session_state["batch_earlier_run"] = next(iter(labels))
    picked = st.selectbox(
        "Run",
        list(labels),
        key="batch_earlier_run",
        persist_state=KEEP,
        format_func=labels.get,
        help="Runs started from this app, newest first.",
    )
    if picked == OTHER_RUN:
        page_parts.folder_chooser(
            "Run folder",
            "batch_earlier_folder",
            kind="runs",
            help="Folder of an earlier run holding `run_config.yaml`, `run.log` and tables.",
        )
        text = st.session_state["batch_earlier_folder"]
        if not (text or "").strip():
            st.info("Give the folder of the earlier run.")
            return None, None, None
    else:
        text = picked
    loaded = app_tools.load_run_settings(text)
    if not loaded.ok:
        show_lines(loaded.problem)
        return None, None, None
    return loaded.config, ("run", app_tools.file_identity(loaded.path)), loaded.path


def choose_settings(handover):
    """Settings chosen, source kind, repeat flag and plan label."""
    sources = list(app_tools.SETTINGS_SOURCES)
    if handover is None:
        sources.remove(app_tools.FROM_OPTIMISE)
    if st.session_state.get("batch_source") not in sources:
        st.session_state["batch_source"] = sources[0]

    source = st.segmented_control(
        "Settings source",
        sources,
        key="batch_source",
        format_func=SHORT_SOURCE_WORDS.get,
        required=True,
        persist_state=KEEP,
        width="stretch",
    )
    if source == app_tools.FROM_OPTIMISE:
        base, identity, label = from_optimise(handover)
    elif source == app_tools.FROM_FILE:
        base, identity, label = from_file()
        handover = None
    else:
        base, identity, label = from_run()
        handover = None

    repeat = False
    if base is not None and base.resolved is not None and source != app_tools.FROM_OPTIMISE:
        st.segmented_control(
            "These settings list the images of a run",
            list(app_tools.EARLIER_RUN_CHOICES),
            key="batch_repeat",
            format_func=app_tools.EARLIER_RUN_CHOICES.get,
            required=True,
            persist_state=KEEP,
            width="stretch",
            help="Repeat this run keeps the same images and calibrated thresholds; Other images re-lists the folder.",
        )
        repeat = st.session_state["batch_repeat"] == app_tools.REPEAT_RUN

    if base is not None and st.session_state.get("batch_loaded_for") != [source, identity]:
        st.session_state["batch_loaded_for"] = [source, identity]
        values = {**app_tools.batch_values(base, handover), **app_tools.batch_input_values(base, handover)}
        for name, value in values.items():
            st.session_state[f"batch_{name}"] = value
    return base, source, repeat, label


# ---------------------------------------------------------------------------
# Batch settings and the checks before a run
# ---------------------------------------------------------------------------


def uses_omero(base, repeat):
    """Whether the batch is of OMERO images: those of the earlier run for "Repeat this run",
    otherwise as chosen on the page."""
    if repeat:
        return base.run.input.source == app_tools.OMERO_SOURCE
    return st.session_state.get("batch_input_source") == app_tools.OMERO_SOURCE


def omero_images_inputs():
    by = st.segmented_control(
        "OMERO images",
        list(app_tools.OMERO_IMAGE_CHOICES),
        key="batch_omero_by",
        format_func=app_tools.OMERO_IMAGE_CHOICES.get,
        required=True,
        persist_state=KEEP,
    )
    if by == app_tools.BY_DATASET:
        st.number_input(
            "Dataset ID",
            min_value=1,
            step=1,
            key="batch_dataset_id",
            persist_state=KEEP,
            placeholder="The ID shown in OMERO",
            help="Every image of the dataset is analysed.",
        )
    else:
        st.text_input(
            "Image IDs",
            key="batch_image_ids",
            persist_state=KEEP,
            placeholder="For example 5806, 5795",
            help="The IDs OMERO shows for the images, separated by commas or spaces.",
        )


def batch_input_source(base, repeat):
    """Where the images come from: a local folder, or OMERO (the log-in, then a dataset ID or a
    list of image IDs). Returns the app's OMERO log-in for a batch of OMERO images, else None."""
    if repeat:
        n_images = len(base.resolved.images)
        if base.run.input.source == app_tools.OMERO_SOURCE:
            images = "OMERO image" if n_images == 1 else "OMERO images"
            st.markdown(f"**Images:** the {n_images} {images} of the earlier run.")
            return page_parts.omero_login()
        folder = base.full_input_folder()
        images = "image" if n_images == 1 else "images"
        st.markdown(f"**Images:** the {n_images} {images} of the earlier run, in `{folder}`.")
        return None
    kind = st.segmented_control(
        "Images from",
        list(app_tools.INPUT_SOURCES),
        key="batch_input_source",
        format_func=app_tools.INPUT_SOURCES.get,
        required=True,
        persist_state=KEEP,
    )
    if kind == app_tools.OMERO_SOURCE:
        login = page_parts.omero_login()
        if login is not None:
            note = app_tools.other_server_note(base, login)
            if note:
                st.caption(note)
        omero_images_inputs()
        return login
    page_parts.folder_chooser(
        "Folder with your images",
        "batch_input_folder",
        extension=st.session_state.get("batch_extension"),
        help="Only the top level of the folder is searched.",
    )
    filter_col, ext_col = st.columns([3, 1])
    with filter_col:
        st.text_input(
            "Only names containing",
            key="batch_filter",
            persist_state=KEEP,
            help="Only images whose name contains this text are used, such as `exon`. Leave empty for every image.",
        )
    with ext_col:
        st.selectbox("Ending", io.EXTENSIONS, key="batch_extension", persist_state=KEEP)
    return None


def batch_settings_inputs(base, repeat):
    """The batch settings on the page. Returns the app's OMERO log-in for a batch of OMERO
    images, else None."""
    login = batch_input_source(base, repeat)
    output = page_parts.folder_chooser(
        "Folder for the results",
        "batch_output_folder",
        kind="results",
        help=(
            "A new run folder is made inside. Needed for OMERO images."
            if uses_omero(base, repeat)
            else "A new run folder is made inside; empty uses `bigfish_results` next to the images."
        ),
    )
    if (
        (st.session_state["batch_output_folder"] or "").strip()
        and not output.ok
        and output.path is not None
        and not output.path.exists()
    ):
        st.caption("This folder does not exist yet: it is made when the run starts.")
    name_col, workers_col, awake_col = st.columns([2, 1, 1], vertical_alignment="bottom")
    with name_col:
        st.text_input(
            "Run name",
            key="batch_run_name",
            persist_state=KEEP,
            help="Suffix of the run folder name, after date and time.",
        )
    with workers_col:
        st.number_input(
            "Images at once",
            min_value=1,
            step=1,
            key="batch_workers",
            persist_state=KEEP,
            placeholder="Automatic",
            help=(
                "How many images are processed side by side. Leave empty for the app to choose for this "
                "computer and these images. Settings files call this `workers`."
            ),
        )
    with awake_col:
        st.toggle(
            "Keep awake",
            key="batch_keep_awake",
            persist_state=KEEP,
            help="Stops the computer from going to sleep during the run (a laptop still sleeps when its lid is closed).",
        )
    return login


def page_values():
    state = st.session_state
    return {
        name: state.get(f"batch_{name}")
        for name in ("input_folder", "filter", "extension", "output_folder", "run_name", "workers", "keep_awake",
                     "input_source", "omero_by", "dataset_id", "image_ids")
    }


def checked(config, label, login=None):
    """The checks of these settings, made again when they or the folders change. OMERO images are
    checked through the connection of the app's log-in (`login`)."""
    key = app_tools.check_key(config)
    held = st.session_state.get("batch_check")
    if held is None or held[0] != key:
        with st.spinner("Checking settings and images…"):
            held = (key, app_tools.check_batch(config, label, omero_conn=None if login is None else login.conn))
        st.session_state["batch_check"] = held
    return held[1]


def check_again():
    st.session_state.pop("batch_check", None)


def show_images(check):
    if not check.images:
        return
    refused = sum(1 for image in check.images if image["Problem"])
    count = len(check.images)
    title = f"**Images ({count})**, in processing order"
    if refused:
        title += f"; {refused} cannot be used and will be listed as failed"
    st.markdown(title)
    table = pd.DataFrame(check.images)
    if not refused:
        table = table[["Image"]]
    st.dataframe(
        table,
        hide_index=True,
        height=min(35 * (count + 1) + 3, 280),
        alt="Matching images in processing order",
    )


def preflight_card(base, config, config_problem, check, running, login=None, waiting=None):
    ready = config is not None and not config_problem and check is not None and check.ok
    status = app_tools.ready_status(check) if ready else None
    with page_parts.arrival("batch", "checks", border=True):
        with st.container(horizontal=True, vertical_alignment="center"):
            st.subheader("Checks before the run")
            if base is None:
                st.badge("Waiting for settings", color="gray")
            elif waiting and not config_problem:
                st.badge("Waiting for the OMERO log-in", color="gray")
            elif not ready:
                st.badge("Action needed", icon=":material/error:", color="red")
            else:
                icon = ":material/check_circle:" if status.color == "green" else ":material/warning:"
                st.badge(status.badge, icon=icon, color=status.color)

        if config_problem:
            show_lines(config_problem)
        elif check is not None and not check.ok:
            show_lines(check.problem + ([app_tools.FOLDER_NEXT_STEP] if missing_image_folder(config) else []))
        elif waiting:
            st.caption(waiting)

        if ready:
            with page_parts.readout("preflight"):
                st.metric("Matching images", f"{len(check.images):,}", width="content")
                st.metric(
                    "Images at once",
                    str(check.n_workers) if check.n_workers is not None else "—",
                    width="content",
                )
            if status.warning:
                st.warning(status.warning)
            with st.expander("Why this number?", icon=":material/help:"):
                for line in status.why:
                    st.caption(line)
                if optimise_holds_memory():
                    st.caption(OPTIMISE_MEMORY_TEXT)

        if running is not None:
            st.info(
                f"The batch “{running.name}” started from this app is running. Start is off until it ends: "
                "one batch at a time."
            )
        if ready:
            destination = app_tools.destination_line(config, len(check.images))
            if destination:
                st.markdown(destination)
        with st.container(horizontal=True):
            start_clicked = st.button(
                "Start batch",
                key="batch_start",
                type="primary",
                icon=":material/play_arrow:",
                disabled=running is not None or not ready,
            )
            if config is not None:
                st.button(
                    "Check again",
                    key="batch_check_again",
                    type="tertiary",
                    icon=":material/refresh:",
                    on_click=check_again,
                    help="Look again at the image folder and the folder of label images.",
                )
        st.caption(OUTLIVES_TEXT)

        if start_clicked:
            if runs.running_app_run() is not None:
                st.error("A batch started from this app is already running.")
                return
            extra_env = None
            if login is not None:
                try:
                    extra_env = login.hand_over()
                except omero_session.OmeroLoginError as error:
                    st.error(str(error))
                    return
            try:
                run_id = runs.start_run(config, extra_env=extra_env)
            except (ConfigError, OSError) as error:
                if login is not None:
                    login.take_back()
                page_parts.show_problem(error)
                return
            finally:
                extra_env = None
            if login is not None:
                st.session_state[HANDED_OVER_KEY] = run_id
            st.session_state["batch_run_id"] = run_id
            st.session_state["_batch_pending_tab"] = "live"
            app_tools.let_go_of_optimise(st.session_state)
            st.rerun()

        if check is not None:
            show_images(check)

        if config is not None:
            with st.expander("Settings summary", icon=":material/summarize:"):
                for line in app_tools.config_summary(config):
                    st.caption(line)
        if check is not None and check.ok:
            with st.expander("Run plan", icon=":material/description:"):
                st.code("\n".join(check.lines), language=None, wrap_lines=True)


# ---------------------------------------------------------------------------
# Watching a run
# ---------------------------------------------------------------------------


def ask_to_cancel(run_id):
    st.session_state[CANCEL_PENDING_KEY] = run_id


def keep_running():
    st.session_state.pop(CANCEL_PENDING_KEY, None)


def cancel(run_id):
    st.session_state.pop(CANCEL_PENDING_KEY, None)
    st.session_state["batch_cancel_result"] = [run_id, runs.cancel_run(run_id)]


def cancel_controls(run_id):
    """"Cancel batch", then, once pressed, what is kept and lost and the choice to go on."""
    if st.session_state.get(CANCEL_PENDING_KEY) != run_id:
        st.button(
            "Cancel batch",
            key="batch_cancel",
            icon=":material/stop:",
            on_click=ask_to_cancel,
            args=(run_id,),
        )
        return
    st.warning(CANCEL_CONFIRM_TEXT, icon=":material/stop_circle:")
    with st.container(horizontal=True):
        st.button(
            "Cancel the batch",
            key="batch_cancel_confirm",
            icon=":material/stop:",
            on_click=cancel,
            args=(run_id,),
        )
        st.button(
            "Keep running",
            key="batch_cancel_keep",
            type="tertiary",
            on_click=keep_running,
        )


def show_results(run_folder):
    st.session_state[app_tools.RESULTS_RUN_FOLDER_KEY] = str(run_folder)
    st.switch_page(RESULTS_PAGE)


def let_go_of_handed_over(view):
    """Once the run has its run folder or has ended, the batch owns the OMERO session handed to
    it: the app lets go of its connection, without ending the session."""
    if view is None or view.run_folder is not None or not view.active:
        omero_session.release_handed_over()


def show_run(run_id, was_active):
    view = runs.watch_run(run_id, log_lines=LOG_LINES)
    let_go_of_handed_over(view)
    if was_active and not view.active:
        page_parts.arrived("batch")
        st.rerun()
    pending = st.session_state.get(CANCEL_PENDING_KEY)
    if pending is not None and (pending != run_id or not view.active or view.cancel_asked):
        del st.session_state[CANCEL_PENDING_KEY]
    progress = app_tools.run_progress(view)
    prog_dict = view.progress if isinstance(view.progress, dict) else {}
    started = prog_dict.get("started")
    total = prog_dict.get("n_images")
    done = prog_dict.get("n_finished")
    progress_text = f"{done} / {total}" if isinstance(total, int) and isinstance(done, int) else "—"
    workers_val = prog_dict.get("workers")
    workers_text = str(workers_val) if workers_val else "—"
    if view.active:
        time_label, time_value = "Time so far", progress.elapsed
    else:
        time_label, time_value = "Time taken", progress.took

    with page_parts.arrival("batch", "run", border=True):
        color, icon = STATE_BADGES.get(view.state, ("gray", ":material/info:"))
        with st.container(horizontal=True, vertical_alignment="center"):
            st.subheader("Live batch" if view.active else "Last batch")
            st.badge(progress.state, icon=icon, color=color)
        meta = []
        if view.name:
            meta.append(f"Run name: **{view.name}**")
        if started:
            meta.append(f"Started {run_results.time_text(started)}")
        if meta:
            st.caption(" · ".join(meta))
        if st.session_state.get(HANDED_OVER_KEY) == run_id:
            st.caption(HANDED_OVER_TEXT if view.active else HANDED_OVER_ENDED_TEXT)

        with page_parts.readout("run"):
            st.metric("Progress", progress_text, width="content")
            st.metric(
                time_label,
                time_value or "—",
                delta=progress.time_left,
                delta_color="off",
                delta_arrow="off",
                width="content",
                help="The time left is an estimate from the images finished so far." if progress.time_left else None,
            )
            st.metric("Images at once", workers_text, width="content")
            st.metric("Failures", f"{len(view.failures):,}", width="content")

        if view.active:
            if progress.fraction is not None:
                st.progress(progress.fraction, text=progress.finished)
            for line in (progress.calibration, progress.segmenting, progress.in_progress):
                if line:
                    st.caption(line)
            if view.state == runs.STARTING:
                st.caption("Checking images and creating the run folder…")
            if view.cancel_asked:
                st.warning(CANCEL_TEXT)
            else:
                cancel_controls(run_id)
        else:
            message = view.message or ""
            if view.state == runs.FINISHED:
                st.success(message)
            elif view.state == runs.CANCELLED:
                st.warning(message)
            elif view.state == runs.NOT_STARTED:
                st.error(NOT_STARTED_TEXT)
                st.code(view.output or message, language=None, wrap_lines=True)
            else:
                st.error(message)

        if view.run_folder is not None:
            st.caption(f"Run folder: `{view.run_folder}`")

        if (
            not view.active
            and view.run_folder is not None
            and view.run_folder.is_dir()
            and view.state in (runs.FINISHED, runs.CANCELLED, runs.STOPPED)
        ):
            if st.button("Show results", key="batch_show_results", type="primary", icon=":material/analytics:"):
                show_results(view.run_folder)

    if view.failures:
        with st.container(border=True):
            st.markdown(f"**Failed ({len(view.failures)})**")
            st.dataframe(
                pd.DataFrame(view.failures).rename(columns={"image": "Image", "channel": "Channel", "reason": "Reason"}),
                hide_index=True,
                alt="Failed channels during the batch run",
            )

    if view.log_tail:
        with st.container(border=True):
            st.markdown("**Latest lines of the log**")
            st.code("\n".join(view.log_tail), language=None, wrap_lines=True)
            st.caption("The full log is saved as `run.log` in the run folder.")


live_run = st.fragment(show_run, run_every=REFRESH_S)


@st.fragment(run_every=REFRESH_S)
def watch_for_end(run_id):
    """Draws the whole page again once the run `run_id` is no longer the batch running from this
    app; draws nothing. Lets go of a handed-over OMERO log-in as soon as it can."""
    now = runs.running_app_run()
    let_go_of_handed_over(now)
    if now is None or now.run_id != run_id:
        st.rerun()


def run_section(run_id, active):
    if active:
        live_run(run_id, True)
    else:
        show_run(run_id, False)


# ---------------------------------------------------------------------------
# The page
# ---------------------------------------------------------------------------

st.title("Batch")
st.write("Run the settings you chose on every image of a folder or of OMERO, and follow the run.")

running = runs.running_app_run()
let_go_of_handed_over(running)
if running is not None:
    shown_run = st.session_state["batch_run_id"] = running.run_id
else:
    shown_run = st.session_state.get("batch_run_id")
    if shown_run is None:
        recent = runs.recent_runs()
        shown_run = recent[0].run_id if recent else None

handover = st.session_state.get(app_tools.SEND_TO_BATCH_KEY)
new_send = st.session_state.pop(app_tools.NEW_SEND_KEY, False)
if new_send:
    page_parts.arrived("batch")
if handover is not None:
    sent_hash = app_tools.hash_settings(handover)
    if new_send or st.session_state.get("batch_handover_seen") != sent_hash:
        st.session_state["batch_handover_seen"] = sent_hash
        st.session_state["batch_source"] = app_tools.FROM_OPTIMISE
        if running is None:
            st.session_state["batch_tab"] = "configure"

pending_tab = st.session_state.pop("_batch_pending_tab", None)
if pending_tab in BATCH_TABS:
    st.session_state["batch_tab"] = pending_tab
elif "batch_tab" not in st.session_state:
    st.session_state["batch_tab"] = "live" if running is not None else "configure"

active_tab = st.segmented_control(
    "Batch view",
    list(BATCH_TABS),
    key="batch_tab",
    format_func=BATCH_TABS.get,
    required=True,
    persist_state=KEEP,
    label_visibility="collapsed",
    width="content",
)
page_parts.motion_marks("batch", view=active_tab, order=list(BATCH_TABS))

with page_parts.view_panel(active_tab):

    if active_tab == "configure":
        left_col, right_col = st.columns([1.1, 1])
        with left_col:
            with page_parts.arrival("batch", "settings", border=True):
                st.subheader("Configure run")
                base, source, repeat, label = choose_settings(handover)
                config = None
                config_problem = None
                check = None
                login = None
                waiting = None
                if base is not None:
                    login = batch_settings_inputs(base, repeat)
                    if uses_omero(base, repeat) and login is None:
                        waiting = app_tools.OMERO_LOGIN_NEEDED
                    else:
                        try:
                            config = app_tools.batch_page_config(
                                base,
                                page_values(),
                                from_optimise=source == app_tools.FROM_OPTIMISE,
                                repeat=repeat,
                                omero_server=None if login is None else {
                                    "host": login.host, "port": login.port, "username": login.username,
                                },
                            )
                        except ConfigError as error:
                            config_problem = app_tools.problem_lines(error)
                        if config is not None:
                            check = checked(config, label, login)
        with right_col:
            preflight_card(base, config, config_problem, check, running, login, waiting)
        if running is not None:
            watch_for_end(running.run_id)
    else:
        if shown_run is None:
            with st.container():
                st.info("No batch run has been started yet. Choose the settings and the images in "
                        "**Configure & start**, then press **Start batch**.")
                st.button(
                    "Go to Configure & start",
                    key="batch_go_configure",
                    icon=":material/tune:",
                    on_click=go_to_configure,
                )
        else:
            run_section(shown_run, running is not None)
