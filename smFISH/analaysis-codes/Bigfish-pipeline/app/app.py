"""The app: page configuration, top navigation and the page chosen."""

import streamlit as st

st.set_page_config(page_title="Big-FISH pypeline", page_icon=":material/biotech:", layout="wide")

# Readable small text in the light and the dark theme. `currentColor` in a `color` value is the
# colour inherited from the parent, so both rules follow the text colour of the theme in use.
# Captions: the text colour at 78 % instead of Streamlit's 60 % (at least 4.5:1 on every background).
# Selected option of a segmented control or pills, a tertiary button under the mouse, and badges in
# the accent colour (light: #bb5a38, dark: #c96240, set in the badge's own style): clay mixed with the
# text colour, darker than clay in the light theme and lighter in the dark one. The Optimise step bar
# keeps its own style.
GLOBAL_STYLE = """
<style>
[data-testid="stApp"] [data-testid="stCaptionContainer"] {
    opacity: 1;
    color: color-mix(in srgb, currentColor 78%, transparent);
}
[data-testid="stButtonGroup"] button[data-selected="true"]:not(.st-key-opt_tab button),
button[data-testid="stBaseButton-tertiary"]:hover:not(:disabled) {
    color: color-mix(in srgb, #bb5a38 60%, currentColor);
}
.stMarkdownBadge[style*="color: rgb(187, 90, 56)"],
.stMarkdownBadge[style*="color: rgb(201, 98, 64)"] {
    color: color-mix(in srgb, #bb5a38 60%, currentColor) !important;
}
</style>
"""

# A row of figures made with `page_parts.readout`: smaller than Streamlit's metric, with digits of
# equal width, so that the figures read as one line above the picture or table they describe.
# Selected text takes the accent colour instead of the browser's blue.
DETAIL_STYLE = """
<style>
[class*="st-key-readout_"] {
    column-gap: 2.5rem;
}
[class*="st-key-readout_"] [data-testid="stMetricValue"] {
    font-size: 1.5rem;
    font-weight: 600;
    font-variant-numeric: tabular-nums;
}
::selection {
    background-color: color-mix(in srgb, #bb5a38 30%, transparent);
}
</style>
"""

# Motion. `page_parts.motion_marks` writes one hidden element whose class names say what has just
# happened, and the rules below answer each with one short animation:
#   - after a change of step or view, the panel (`page_parts.view_panel`) comes in from the side
#     the user moved towards;
#   - a result that has just arrived (a step has run, settings were sent to Batch, a batch has
#     ended) comes into focus: the containers of `page_parts.arrival`, and nothing else;
#   - the first time a step of Optimise finishes, the arrow of its "Next" button points onwards once.
# Every animation starts from the finished page, so nothing is hidden when a browser plays none.
# With "reduce motion" switched on in the system settings there is a short fade and no movement.
EASE_OUT = "cubic-bezier(0.16, 1, 0.3, 1)"
SOFT_OUT = "cubic-bezier(0.22, 1, 0.36, 1)"
PANEL = '[class*="st-key-view_panel_"]'
ARRIVAL = '[class*="st-key-arrival_"]'
NEXT_ARROW = '[class*="st-key-opt_next_"] [data-testid="stIconMaterial"]'


def motion_style():
    keyframes, moving, reduced = [], [], []
    for name in "ab":
        keyframes.append(f"""
@keyframes bf-fwd-{name} {{ from {{ opacity: 0; transform: translateX(14px); }} }}
@keyframes bf-back-{name} {{ from {{ opacity: 0; transform: translateX(-14px); }} }}
@keyframes bf-clear-{name} {{ from {{ opacity: 0.35; }} }}
@keyframes bf-sharpen-{name} {{ from {{ filter: blur(6px); }} to {{ filter: none; }} }}
@keyframes bf-nudge-{name} {{ 45% {{ transform: translateX(3px); }} }}
@keyframes bf-fade-{name} {{ from {{ opacity: 0.35; }} }}""")
        moving.append(f"""
    .stApp:has(.bf-fwd-{name}) {PANEL} {{ animation: bf-fwd-{name} 240ms {EASE_OUT}; }}
    .stApp:has(.bf-back-{name}) {PANEL} {{ animation: bf-back-{name} 240ms {EASE_OUT}; }}
    .stApp:has(.bf-arrived-{name}) {ARRIVAL} {{
        animation: bf-clear-{name} 200ms {EASE_OUT}, bf-sharpen-{name} 320ms {SOFT_OUT};
    }}
    .stApp:has(.bf-onward-{name}) {NEXT_ARROW} {{ animation: bf-nudge-{name} 400ms ease-in-out 200ms; }}""")
        reduced.append(f"""
    .stApp:has(.bf-fwd-{name}) {PANEL},
    .stApp:has(.bf-back-{name}) {PANEL},
    .stApp:has(.bf-arrived-{name}) {ARRIVAL} {{ animation: bf-fade-{name} 120ms linear; }}""")
    return f"""
<style>
.stElementContainer:has(.bf-marks) {{ display: none; }}
{"".join(keyframes)}
@media (prefers-reduced-motion: no-preference) {{{"".join(moving)}
}}
@media (prefers-reduced-motion: reduce) {{{"".join(reduced)}
}}
</style>
"""


st.html(GLOBAL_STYLE)
st.html(DETAIL_STYLE)
st.html(motion_style())

optimise_page = st.Page(
    "app_pages/optimise.py",
    title="Optimise",
    icon=":material/tune:",
    help="Try settings on one image, inspect spots, clusters and cells, and send tuned settings to Batch.",
)
batch_page = st.Page(
    "app_pages/batch.py",
    title="Batch",
    icon=":material/layers:",
    help="Run tuned settings across all images in a folder, watch progress live, and cancel safely if needed.",
)
results_page = st.Page(
    "app_pages/results.py",
    title="Results",
    icon=":material/analytics:",
    help="Inspect a batch run: summary metrics, filterable tables, QC pictures and downloads.",
)
help_page = st.Page(
    "app_pages/help.py",
    title="Help",
    icon=":material/help:",
    help="Quick start guide, output file layout, installed versions and Cellpose device check.",
)

pg = st.navigation([optimise_page, batch_page, results_page, help_page], position="top")
pg.run()
