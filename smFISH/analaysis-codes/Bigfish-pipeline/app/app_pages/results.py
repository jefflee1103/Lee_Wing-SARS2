"""Results page: inspect a batch run, filter its summary table, and explore per-image QC and data.

The run shown is the folder in `st.session_state["results_run_folder"]` (text). The Batch page
writes a run folder there before switching to this page; the run-selector bar updates it too.
Nothing on this page modifies a run folder.
"""

import sys
from pathlib import Path

import pandas as pd
import streamlit as st

APP_FOLDER = str(Path(__file__).resolve().parents[1])
if APP_FOLDER not in sys.path:
    sys.path.insert(0, APP_FOLDER)

import page_parts  # noqa: E402

from bigfish_pypeline import batch, qc, run_results  # noqa: E402

batch.hide_mean_intensity_warning()
KEEP = "session"
RUN_KEY = "results_run_folder"
FIRST_ROWS = 200
STATUS_WORDS = {"done": "Done", "failed": "Failed", "skipped": "Skipped"}
RESULTS_TABS = {
    "overview": ":material/dashboard: Run overview",
    "inspector": ":material/image_search: Image inspector",
}
STATE_BADGE = {
    run_results.FINISHED: ("green", ":material/check_circle:"),
    run_results.CANCELLED: ("orange", ":material/cancel:"),
    run_results.STOPPED: ("red", ":material/error:"),
    run_results.RUNNING: ("blue", ":material/sync:"),
}
DETECTED_HELP = "Spots found with the threshold, before dense regions are split."
SPOTS_HELP = (
    "Spots after decomposition, as in `spots.csv`. Decomposition splits a dense region into the single "
    "spots it holds, so there can be more than Detected spots; with decomposition off the two are the same."
)
SPOTS_LINE = (
    "**Spots** are counted after decomposition, which splits dense regions into single spots, so there "
    "can be more of them than **Detected spots**."
)
PICTURE_WIDTH = {"elbow": 700, "reference_spot": 1000, "final_png": 1000}


@st.cache_data(max_entries=4, show_spinner=False)
def images_table(folder, key):
    return run_results.images_table(folder)


@st.cache_data(max_entries=32, show_spinner=False)
def picture(path, changed):
    return run_results.picture_bytes(path)


def file_changed(path):
    try:
        return Path(path).stat().st_mtime_ns
    except OSError:
        return None


def download(item, key):
    st.download_button(
        f"{item.label}: {item.name} ({item.size_text})",
        data=item.read,
        file_name=item.name,
        key=key,
        on_click="ignore",
    )


def pairs_table(pairs):
    """A list of (label, value) as a one-column table indexed by label, keeping every pair in
    order, also pairs with the same label."""
    return pd.DataFrame({"value": [value for _, value in pairs]}, index=[label for label, _ in pairs])


def show_from_start(folder):
    """When the run shown is not the one shown last, start on Run overview with no status filter,
    on the first table page and the first image."""
    shown = str(folder)
    if st.session_state.get("results_shown_run") == shown:
        return
    st.session_state["results_shown_run"] = shown
    st.session_state["results_tab"] = "overview"
    st.session_state["results_status_filter"] = []
    st.session_state["results_table_page"] = 1
    for key in ("results_image", "results_picture_channel", "results_channel"):
        st.session_state.pop(key, None)


def _inspect_row(image_names):
    click = st.session_state.get("results_inspect_btn")
    if click is None:
        return
    row_index = click["row"] if isinstance(click, dict) else getattr(click, "row", None)
    if row_index is not None and 0 <= row_index < len(image_names):
        st.session_state["results_image"] = image_names[row_index]
        st.session_state["results_tab"] = "inspector"


# ---------------------------------------------------------------------------
# Choosing a run
# ---------------------------------------------------------------------------


def choose_run():
    with st.container(border=True):
        page_parts.folder_chooser(
            "Run folder",
            "results_folder",
            kind="runs",
            help="Folder a batch run made for its results, e.g. `bigfish_results/2026-12-01_1530_my_run`.",
        )
        typed = st.session_state.get("results_folder") or ""
        if typed != st.session_state.get("results_folder_seen", ""):
            st.session_state["results_folder_seen"] = typed
            if typed.strip():
                st.session_state[RUN_KEY] = typed

        choices = run_results.recent_choices()
        if choices:
            labels = [choice.label for choice in choices]
            st.session_state.setdefault("results_recent", labels[0])
            if st.session_state["results_recent"] not in labels:
                st.session_state["results_recent"] = labels[0]
            pick_col, btn_col = st.columns([6, 1], vertical_alignment="bottom")
            with pick_col:
                picked = st.selectbox(
                    "Or a recent run started from this app",
                    labels,
                    key="results_recent",
                    help="Runs started from the Batch page, newest first.",
                )
            choice = choices[labels.index(picked)]
            with btn_col:
                if st.button(
                    "Show",
                    key="results_show_recent",
                    icon=":material/folder_open:",
                    disabled=not choice.usable,
                    width="stretch",
                ):
                    st.session_state[RUN_KEY] = str(choice.folder)
            if not choice.usable:
                st.caption(choice.note)
        else:
            st.caption("No run has been started from this app yet.")


# ---------------------------------------------------------------------------
# Tab 1: Run overview
# ---------------------------------------------------------------------------


def _summary_table(rows):
    """The rows of the summary table as shown, and the labels of their columns."""
    display = rows.copy()
    if "status" in display.columns:
        display["status"] = [[STATUS_WORDS.get(str(value), str(value))] for value in display["status"]]
    col_config = {
        "status": st.column_config.MultiselectColumn(
            "Status",
            options=["Done", "Failed", "Skipped"],
            color=["green", "red", "orange"],
        ),
        "channel": st.column_config.NumberColumn("Ch", format="%d"),
        "threshold": st.column_config.NumberColumn("Threshold", format="%.2f"),
        "n_spots_detected": st.column_config.NumberColumn(
            "Detected spots", format="%d", help=DETECTED_HELP,
        ),
        "n_spots": st.column_config.NumberColumn("Spots", format="%d", help=SPOTS_HELP),
        "n_clusters": st.column_config.NumberColumn("Clusters", format="%d"),
        "n_cells": st.column_config.NumberColumn("Cells", format="%d"),
        "runtime_s": st.column_config.NumberColumn("Runtime (s)", format="%.1f"),
    }
    return display, {k: v for k, v in col_config.items() if k in display.columns}


def _build_overview_table(rows):
    display, col_config = _summary_table(rows)
    image_names = list(rows["image"]) if "image" in rows.columns else []
    if image_names:
        display.insert(0, "inspect", [":material/visibility: Inspect"] * len(display))
        col_config["inspect"] = st.column_config.ButtonColumn(
            "Inspect",
            on_click=_inspect_row,
            args=(image_names,),
            key="results_inspect_btn",
            type="tertiary",
        )
    return display, col_config


def run_overview(folder, summary, table, combined):
    running = summary.state == run_results.RUNNING
    badge_color, badge_icon = STATE_BADGE.get(summary.state, ("gray", ":material/info:"))
    with st.container(horizontal=True, vertical_alignment="center"):
        st.subheader(f"Run: {summary.name}")
        st.badge(summary.state_words, icon=badge_icon, color=badge_color)
        if running:
            st.button("Look again", key="results_refresh", icon=":material/refresh:")

    st.caption(
        f"Run folder: `{summary.folder}` · Started: {summary.started or 'not known'} · "
        f"Ended: {'in progress' if running else summary.ended or 'not known'}"
    )

    alert_fn = {
        run_results.FINISHED: st.success,
        run_results.CANCELLED: st.warning,
        run_results.STOPPED: st.error,
        run_results.RUNNING: st.info,
    }[summary.state]
    if running:
        text = "Still running."
        if summary.in_progress:
            text += f" In progress: {', '.join(summary.in_progress)}."
        alert_fn(text + " Showing files written so far; the Batch page tracks live progress.")
    else:
        alert_fn(summary.message or summary.state_words)

    finished = f"{summary.n_finished} of {summary.n_images}" if summary.n_images is not None else str(summary.n_finished)
    counts = summary.channels
    with page_parts.readout("overview"):
        st.metric("Images finished", finished, width="content")
        st.metric("Channels done", f"{counts['done']:,}", width="content")
        st.metric("Failed / skipped", f"{counts['failed']:,} / {counts['skipped']:,}", width="content")
        st.metric("Time so far" if running else "Duration", summary.duration or "not known", width="content")

    with st.container(border=True):
        st.markdown("**Summary of images and channels**")
        if not combined:
            st.info(
                "The combined tables were not made because the run did not finish. "
                "Showing finished images from `per_image/`."
            )
        if table.empty:
            st.write("No image has finished yet.")
            shown = table
        else:
            statuses = [status for status in STATUS_WORDS if status in set(table.get("status", []))]
            chosen = st.pills(
                "Filter by status",
                statuses,
                selection_mode="multi",
                key="results_status_filter",
                persist_state=KEEP,
                format_func=STATUS_WORDS.get,
            )
            shown = run_results.filter_status(table, chosen)
            _, n_pages = run_results.table_page(shown, 1)
            if not 1 <= st.session_state.get("results_table_page", 1) <= n_pages:
                st.session_state["results_table_page"] = 1
            table_slot = st.empty()
            if n_pages > 1:
                with st.container(horizontal_alignment="right"):
                    page = st.pagination(n_pages, key="results_table_page", persist_state=KEEP)
            else:
                page = 1
            page = min(max(1, page), n_pages)
            rows, _ = run_results.table_page(shown, page)
            st.caption(f"{len(shown):,} of {len(table):,} rows.")
            if "n_spots_detected" in table.columns:
                st.caption(SPOTS_LINE)
            display_rows, col_config = _build_overview_table(rows)
            table_slot.dataframe(
                display_rows,
                column_config=col_config,
                hide_index=True,
                alt="Summary of processed images and channels",
            )

    failed = run_results.failed_rows(table)
    if len(failed):
        with st.expander(f"Why {len(failed)} channel{'' if len(failed) == 1 else 's'} failed", icon=":material/error:", expanded=True):
            st.dataframe(
                failed.head(FIRST_ROWS),
                hide_index=True,
                alt="Failed channels and failure reasons",
            )
            if len(failed) > FIRST_ROWS:
                st.caption(f"First {FIRST_ROWS} of {len(failed):,}; all are in the summary table.")

    files = run_results.run_files(folder)
    if files:
        with st.expander("Downloads (tables, settings and log)", icon=":material/download:"):
            st.caption("Files are read only when clicked.")
            with st.container(horizontal=True):
                for index, item in enumerate(files):
                    download(item, f"results_download_{index}")

    details, versions = run_results.run_details(folder)
    with st.expander("Run details", icon=":material/info:"):
        if not details:
            st.write("The run record (`run_info.yaml`) is missing or cannot be read.")
        else:
            st.table(pairs_table(details), border="horizontal", width="content", alt="Run configuration and timing details")
            if versions:
                st.markdown("**Package versions**")
                st.table(dict(versions), border="horizontal", width="content", alt="Package versions recorded for run")
        calibration = qc.calibration_path(folder)
        if calibration.is_file():
            st.markdown("**Calibrated thresholds**")
            st.image(
                picture(str(calibration), file_changed(calibration)),
                alt="Calibrated threshold distribution across images",
            )

    with st.expander("Log", icon=":material/description:"):
        tail = run_results.log_tail(folder)
        if not tail:
            st.write("The log (`run.log`) is missing.")
        else:
            st.caption(f"Last {run_results.LOG_TAIL_LINES} lines; download full `run.log` above.")
            st.code(tail, language=None)

    return shown


# ---------------------------------------------------------------------------
# Tab 2: Image inspector
# ---------------------------------------------------------------------------


def show_picture(item, image, names_by_channel):
    width = PICTURE_WIDTH.get(item.kind, "stretch")
    alt_text = f"{item.words} for {image}"
    if item.channel is not None:
        alt_text += f", channel {item.channel}"
    if not item.exists:
        st.caption(item.why_missing)
    elif item.kind == "reference_spot":
        page_parts.show_figure(
            lambda: run_results.reference_spot_figure(
                item.path, image, item.channel, names_by_channel.get(item.channel)
            ),
            f"results_reference_{item.channel}",
            (str(item.path), file_changed(item.path)),
            width=width,
            alt=alt_text,
        )
    elif item.kind == "final_html":
        st.caption(
            "Saved as an interactive page: download it below and open it in a browser, "
            "or build the interactive view below."
        )
    else:
        st.image(picture(str(item.path), file_changed(item.path)), width=width, alt=alt_text)


def interactive_view(folder, image, rows):
    with st.container(border=True):
        st.markdown("**Interactive final picture**")
        st.caption("A picture you can zoom into, drawn when you press the button from the saved tables, the cell "
                   "outlines and the image file.")
        source = run_results.image_source(folder, image)
        if source.problem == run_results.OMERO_NOT_YET:
            st.caption(source.problem)
            return
        if not source.readable:
            st.info(source.problem)
            return
        done = rows[rows["status"] == "done"] if "status" in rows else rows
        channels = [int(channel) for channel in done.get("channel", [])]
        if not channels:
            st.info("No channel of this image finished, so there is nothing to draw.")
            return
        if st.session_state.get("results_channel") not in channels:
            st.session_state["results_channel"] = channels[0]
        channel = (
            st.selectbox("Channel", channels, key="results_channel", persist_state=KEEP)
            if len(channels) > 1
            else channels[0]
        )
        key = (str(folder), image, channel, file_changed(source.path))
        held = st.session_state.get("results_final_view")
        if st.button("Build interactive picture", key="results_build_view", icon=":material/visibility:"):
            try:
                with st.spinner("Reading image and drawing overlay…"):
                    figure, notes = run_results.final_view(folder, image, channel)
                held = {"key": key, "figure": figure, "notes": notes}
                st.session_state["results_final_view"] = held
            except Exception as error:
                page_parts.show_problem(error)
                return
        if held is not None and held["key"] == key:
            for note in held["notes"]:
                st.caption(note)
            st.plotly_chart(
                held["figure"],
                key="results_final_chart",
                theme=None,
                config={"scrollZoom": True},
                alt=f"Interactive final QC overlay for {image}, channel {channel}",
            )


def image_inspector(folder, table):
    names = run_results.image_names(table)
    if not names:
        with st.container(border=True):
            st.info("No image matches the current status filter in Run overview.")
        return

    if st.session_state.get("results_image") not in names:
        st.session_state["results_image"] = names[0]
    image = st.selectbox(f"Image ({len(names):,})", names, key="results_image", persist_state=KEEP)
    tables = run_results.image_tables(folder, image)
    rows = tables.get("images")
    if rows is None:
        rows = table[table["image"] == image].reset_index(drop=True)
    display_rows, col_config = _summary_table(rows)
    st.dataframe(display_rows, column_config=col_config, hide_index=True, alt=f"Per-channel summary for {image}")

    with st.container(border=True):
        st.markdown("**QC pictures**")
        pictures = run_results.qc_pictures(folder, image, rows)
        if not pictures:
            st.write("No picture for this image.")
        names_by_channel = {
            int(row["channel"]): (row.get("channel_name") if isinstance(row.get("channel_name"), str) else None)
            for row in rows.to_dict("records")
        }
        off = run_results.settings_off_text(pictures)
        if off:
            st.caption(off)
        pictures = [item for item in pictures if not item.setting_off]
        channels = list(dict.fromkeys(item.channel for item in pictures if item.channel is not None))
        if len(channels) > 1:
            if st.session_state.get("results_picture_channel") not in channels:
                st.session_state["results_picture_channel"] = channels[0]
            shown_channel = st.segmented_control(
                "Pictures of channel",
                channels,
                key="results_picture_channel",
                required=True,
                persist_state=KEEP,
                format_func=lambda ch: f"{ch} ({names_by_channel[ch]})" if names_by_channel.get(ch) else str(ch),
            )
            pictures = [item for item in pictures if item.channel in (None, shown_channel)]
        reasons = {item.why_missing for item in pictures if item.channel is not None}
        if len(reasons) == 1 and None not in reasons and all(not item.exists for item in pictures):
            st.caption(reasons.pop())
            pictures = []
        titles = []
        for item in pictures:
            title = item.words if item.channel is None else f"{item.words}, channel {item.channel}"
            if item.channel is not None and names_by_channel.get(item.channel):
                title += f" ({names_by_channel[item.channel]})"
            titles.append(title)
        tabs = st.tabs(titles) if pictures else []
        for item, tab in zip(pictures, tabs):
            with tab:
                show_picture(item, image, names_by_channel)

    for kind in ("spots", "clusters", "cells"):
        found = tables.get(kind)
        if found is None:
            continue
        with st.expander(f"{kind.capitalize()} ({len(found):,} rows)", icon=":material/table_chart:"):
            st.dataframe(found.head(FIRST_ROWS), hide_index=True, alt=f"{kind.capitalize()} table preview for {image}")
            if len(found) > FIRST_ROWS:
                st.caption(f"First {FIRST_ROWS} of {len(found):,} rows; full table in downloads below.")

    interactive_view(folder, image, rows)

    files = run_results.image_files(folder, image)
    if files:
        with st.expander("Download this image's files", icon=":material/download:"):
            with st.container(horizontal=True):
                for index, item in enumerate(files):
                    download(item, f"results_image_download_{index}")


# ---------------------------------------------------------------------------
# The page
# ---------------------------------------------------------------------------

st.title("Results")
st.write("Look at a batch run, finished or still running: its summary, and the QC pictures and tables of each image.")

choose_run()

chosen = st.session_state.get(RUN_KEY)
if not chosen:
    st.info("Choose a run folder above.")
    st.stop()
check = run_results.check_run_folder(chosen)
if not check.ok:
    st.warning(check.problem)
    st.stop()

folder = check.path
show_from_start(folder)
summary = run_results.run_summary(folder)
table = images_table(str(folder), run_results.table_key(folder))

st.session_state.setdefault("results_tab", "overview")
active_tab = st.segmented_control(
    "Results view",
    list(RESULTS_TABS),
    key="results_tab",
    format_func=RESULTS_TABS.get,
    required=True,
    persist_state=KEEP,
    label_visibility="collapsed",
    width="content",
)
page_parts.motion_marks("results", view=active_tab, order=list(RESULTS_TABS))

with page_parts.view_panel(active_tab):

    if active_tab == "overview":
        run_overview(folder, summary, table, run_results.images_table_from_combined(folder))
    else:
        shown = run_results.filter_status(table, st.session_state.get("results_status_filter") or [])
        image_inspector(folder, shown)
