"""Help page: quick-start workflow, output file layout, package versions and Cellpose device check."""

import sys
from pathlib import Path

import streamlit as st

APP_FOLDER = str(Path(__file__).resolve().parents[1])
if APP_FOLDER not in sys.path:
    sys.path.insert(0, APP_FOLDER)

from bigfish_pypeline import outputs, run_results  # noqa: E402


@st.cache_data(show_spinner=False)
def versions():
    return run_results.versions()


st.title("Help")
st.write(
    "How to go from one test image to results for a whole folder, what each output file holds, "
    "and which software and device this computer uses."
)

st.subheader("Quick start")
with st.grid(4):
    with st.container():
        st.markdown("#### 1. Optimise")
        st.markdown(
            "Choose an image folder, open an image and pick your FISH channel. "
            "Images can also come from OMERO: choose **OMERO**, log in and give the image ID. "
            "Press **Quick run with defaults**, or go through the five steps and change the settings in the sidebar."
        )
    with st.container():
        st.markdown("#### 2. Batch")
        st.markdown(
            "In **5. Save & batch**, press **Send to Batch**, or **Download YAML** to keep the settings as a file: "
            "your browser saves it in your downloads folder, or asks where to save it. "
            "On the Batch page, check the folder of images and the folder for the results, then press **Start batch**. "
            "The batch keeps going when you close this browser tab or the app: open the Batch page again to follow it, "
            "or press **Cancel batch** to stop it."
        )
    with st.container():
        st.markdown("#### 3. Results")
        st.markdown(
            "Choose a run folder, finished or still running, to see a summary of the run. "
            "Press **Inspect** next to an image to see its QC pictures and tables."
        )
    with st.container():
        st.markdown("#### 4. Output files")
        st.markdown(
            "Each run gets its own folder, named with the date, time and run name, inside the output folder "
            f"you chose, or inside `{outputs.RESULTS_FOLDER_NAME}` next to your images. "
            "The table below says what each file holds."
        )

with st.container():
    st.subheader("What is in a run folder")
    st.markdown(
        """
| File or folder | What it holds |
|---|---|
| `images.csv` | One row per image and channel: whether it finished, the threshold used, and the numbers of spots, clusters and cells. |
| `spots.csv` | One row per spot: its position in pixels and in nm, and the cluster and cell it belongs to. |
| `clusters.csv` | One row per cluster: the position of its centre, its number of spots and the cell it is in. |
| `cells.csv` | One row per cell and channel: its size and position, and its numbers of spots and clusters. |
| `per_image/` | The same four tables for each image on its own, saved as soon as that image is finished. |
| `qc/` | Pictures for checking each image: threshold plot, detected spots, cell outlines and the final overlay. |
| `run_config.yaml` | Every setting and the list of images. Use it on the Batch page to repeat the run. |
| `run_info.yaml` | When and on which computer the run took place, the software versions, and how the run ended. |
| `run.log` | A plain-language record of each image as it was analysed, with any warnings or problems. |
"""
    )

left_col, right_col = st.columns(2)
with left_col:
    with st.container(border=True, height="stretch"):
        st.subheader("Guide & folders")
        st.markdown(
            "How to install the program, and more on each step of the analysis, is on the "
            f"[Big-FISH pypeline repository on GitHub]({run_results.REPOSITORY_LINK})."
        )
        st.markdown("**Reusing runs & settings**")
        st.caption(
            "On the Batch page, choose **Earlier run** to repeat a run with the same images, "
            "or to use its settings on other images. "
            "The app keeps its list of recent folders and of the batches started here in "
            f"`{run_results.programs_folder()}`. Your results are never saved there."
        )

with right_col:
    with st.container(border=True, height="stretch"):
        st.subheader("This computer")
        st.caption("The software versions in use. Each run also records them in its `run_info.yaml`.")
        found_versions = versions()
        st.table(
            dict(found_versions),
            border="horizontal",
            width="content",
            alt="Installed Python and package versions",
        )
        st.caption(
            "Cellpose finds the cells much faster on a graphics card than on the processor. With the device set to "
            "automatic, a run uses the first that works of: an NVIDIA graphics card, Apple graphics, the processor. "
            "The button below finds which one this computer would use, in a few seconds."
        )
        if st.button("Find Cellpose device", key="help_find_device", icon=":material/memory:"):
            with st.spinner("Testing available devices…"):
                st.session_state["help_device"] = run_results.cellpose_device()
        found = st.session_state.get("help_device")
        if found is not None:
            if found.device is None:
                st.badge("No device found", icon=":material/error:", color="red")
                st.error(found.report)
            else:
                st.badge(found.words, icon=":material/check_circle:", color="green")
                st.success(f"{found.words}. {found.report}")
            for warning in found.warnings:
                st.caption(warning)
