# Interim Streamlit UI & UX Update Plan (Phase 5, before Task 5.8)

**Status:** carried out on 2 Dec 2026 (tasks U1 to U6). What was built, what departs from this plan and what the reviews changed afterwards is in `msp-devlog.md`, from the entry "Interim Streamlit UI & UX update" onwards; `msp-spec.md`, section 10, describes the app as it stands. The Streamlit skill named under "Required Reading" is a local folder and is not in git.

This plan covers a focused visual, layout and usability update of the Streamlit app (`app/` and its non-screen helpers in `src/bigfish_pypeline/`) after Tasks 5.1–5.7 and before Task 5.8 (OMERO in the app).

Every decision below was agreed with the user on 2 Dec 2026. No pipeline calculations, output formats or settings schemas change; all numerical outputs, `StepResults` invalidation rules and Optimise → Batch hand-over guarantees stay intact.

---

## Required Reading for the Next Agent

Before editing any Streamlit code or config, read the project's bundled Streamlit skill and its relevant reference files (installed for Streamlit 1.67.0 in `bigfish-msp`):

- **Skill entry point:** [`.agents/skills/developing-with-streamlit/SKILL.md`](../../.agents/skills/developing-with-streamlit/SKILL.md)
- **Key references** (all inside `.agents/skills/developing-with-streamlit/references/`):
  - `theme.md` — `[theme.light]` / `[theme.dark]` / `[theme.light.sidebar]` / `[theme.dark.sidebar]`, `paddingTop` / `paddingBottom`, `headingFontSizes`, `chartCategoricalColors`, `dataframe*` colours.
  - `design.md` — Material Symbols (`:material/icon_name:`), `st.badge`, sentence casing, `st.toast`, replacing `st.divider()` and heavy `st.info()` banners.
  - `layouts.md` — `st.grid`, `st.container(border=True)`, `st.container(horizontal=True)`, `vertical_alignment="bottom"`, `@st.dialog`, `st.popover`.
  - `selection-widgets.md` — `st.segmented_control`, `st.pills`, `st.toggle` vs `st.checkbox`.
  - `data-display.md` — `st.table(..., border="horizontal")`, `st.metric(..., border=True)`, `st.column_config` (`MultiselectColumn`, `ButtonColumn`, `NumberColumn`), `st.pagination`, `alt=`.
  - `multipage-apps.md` — `st.navigation(..., position="top")`, `st.Page` icons and `help`, `app_pages/` directory convention.
  - `performance.md` — `@st.fragment` partial reruns, `@st.cache_data` bounds.
  - `testing.md` — `AppTest` and verifying live runs with `--server.enableAgentApi=true`.
- **Inspect exact 1.67.0 signatures before using any new widget or parameter:**
  ```bash
  conda run -n bigfish-msp streamlit docs st.<command>
  ```
- **Project rules and context:** [`AGENTS.md`](../../AGENTS.md), [`msp-handoff.md`](msp-handoff.md), [`msp-plan.md`](msp-plan.md) (Phase 5).

---

## Goals & Agreed Design Decisions

### 1. Shared Frame, Navigation & Visual Polish (`app/app.py`, `app/.streamlit/config.toml`)

- **Native top navigation:**
  - Replace the manual 4-button row and `st.divider()` in `app/app.py` with `st.navigation(..., position="top")`.
  - Give each `st.Page` a Material Symbols icon and concise `help` tooltip:
    - `Optimise` (`:material/tune:`)
    - `Batch` (`:material/layers:`)
    - `Results` (`:material/analytics:`)
    - `Help` (`:material/help:`)
  - Set `page_icon=":material/biotech:"` in `st.set_page_config`.
  - Rename `app/pages/` to `app/app_pages/` (following `multipage-apps.md` to avoid any clash with Streamlit's legacy `pages/` auto-discovery) and update `st.Page`, `st.switch_page` calls, and app tests accordingly.
- **Theme & typography (`app/.streamlit/config.toml`):**
  - Keep the warm cream & clay identity (`#f4f3ed`, `#bb5a38`) and the self-hosted Inter variable font in `app/static/Inter/` (zero external requests).
  - Add matching light and dark sections (`[theme.light]`, `[theme.light.sidebar]`, `[theme.dark]`, `[theme.dark.sidebar]`) so users can switch to dark mode when inspecting dark fluorescence microscopy images.
    - Choose a warm dark palette that harmonises with the clay accent (e.g. deep warm charcoal `#181715` / `#22201d` main surfaces, `#1e1d1a` sidebar, soft warm off-white text `#ebe9e1`, brighter terracotta/clay accent `#d97757` for legibility on dark surfaces, and complete sidebar contrast tokens per `theme.md`).
    - Check `[client] toolbarMode` in the running browser to ensure the user's Light/Dark theme switch remains reachable while keeping the Deploy button hidden (test `"minimal"` vs `"viewer"`).
  - Tighten page chrome and scale headings down from oversized defaults:
    - `paddingTop = "1.5rem"`, `paddingBottom = "2rem"` on `[theme]`, and tighter `paddingTop = "1rem"` on `[theme.sidebar]`.
    - `baseFontSize = 14`, `headingFontSizes = ["28px", "20px", "16px", "14px"]`, `headingFontWeights = [600, 600, 500, 500]`.
    - `baseRadius = "0.5rem"`, `buttonRadius = "0.5rem"`.
  - Add coordinated data & chart colours:
    - `chartCategoricalColors` matched to the warm palette (clay, teal, amber, slate, plum, olive, muted coral).
    - `dataframeHeaderBackgroundColor`, `dataframeHeaderTextColor`, `dataframeBorderColor` for both light and dark modes.
- **Cross-app visual standards (from `developing-with-streamlit`):**
  - No custom CSS unless genuinely unavoidable; do all styling via `config.toml` and native containers.
  - Use `width="stretch"` / `width="content"` (never deprecated `use_container_width`).
  - Use Material Symbols icons (`:material/...:`) on primary buttons, section headers, expanders, alerts and popovers; no decorative emojis.
  - Use sentence casing for all headings, labels and buttons.
  - Replace horizontal `st.radio(..., horizontal=True)` with `st.segmented_control`.
  - Replace small `st.multiselect` (2–5 options) with `st.pills(..., selection_mode="multi")`.
  - Replace manual page-number inputs with `st.pagination`.
  - Replace single-row summary DataFrames and prose stats with `st.metric(..., border=True)` inside `st.grid(...)`.
  - Replace small static key-value DataFrames with `st.table(..., border="horizontal", width="content")`.
  - Replace most `st.divider()` lines with `st.container(border=True)` cards and clean whitespace.
  - Replace repetitive full-width `st.info(...)` status notices with compact `st.badge(...)` / inline `:green-badge[...]` `:orange-badge[...]` indicators; use `st.toast(...)` for short confirmations (e.g. settings saved).
  - Pass `alt=` on images, charts and tables where Streamlit 1.67 supports it, and `title=` on multi-line alerts where helpful.
  - Keep copy lean: at most one short scannable sentence visible per view; move plot-reading advice and troubleshooting into `st.popover("Guide", icon=":material/help:")` buttons and widget `help=` tooltips.

---

### 2. Instant Folder Picker & Recent Folders (`src/bigfish_pypeline/app_tools.py`, `app/page_parts.py`)

**Problem being solved:** Clicking Browse currently blocks Streamlit while cold-spawning `osascript` (macOS) or `tkinter`, polls every 250 ms with no visual feedback, and reruns the entire page—feeling laggy compared to browser-native uploaders.

- **Non-screen helper additions in `src/bigfish_pypeline/app_tools.py`** (tested without a browser):
  - Fast directory listing helper (`list_subfolders(folder, extension=None)` using `os.scandir`, skipping hidden folders by default, sorted naturally, with a quick count of matching image files per subfolder or for the current folder so biologists can confirm they are in the right folder). Handle permission errors and unreadable paths gracefully.
  - Shortcut roots helper (`folder_shortcuts()` returning existing standard locations: Home, Desktop, Documents, Downloads, plus mounted drives/volumes where relevant).
  - Persisted recent folders store (`recent_folders()`, `record_recent_folder(path)`, capped at e.g. 8 folders, stored atomically in `~/.bigfish-pypeline/recent_folders.json`—or under `BIGFISH_PYPELINE_HOME` for tests, reusing the same program-folder helper as `runs.py`). Filter out folders that no longer exist when listing, or mark them clearly.
- **Screen widget in `app/page_parts.py`:**
  - Keep the direct text/paste input (`folder_chooser`) with cleaned paths (`app_tools.typed_path`).
  - Clicking **Browse** (`:material/folder_open:`) opens an instant in-app **`@st.dialog("Choose a folder", width="medium")`** modal:
    - Top bar: shortcut chips (`Home`, `Desktop`, `Documents`, `Recent`), current path breadcrumb buttons, and an `"Up"` button.
    - Scrollable list of subfolders (inside a fixed-height `st.container(height=320, border=True)`), showing each folder's name and a subtle image count when an `extension` is supplied (e.g. `14 .tif files`).
    - Bottom action bar: **"Select this folder"** (`type="primary"`), **"Cancel"**, and a secondary **"Open system Finder…"** (or **"System folder dialog…"** on Windows/Linux) fallback button that calls the existing `app_tools.choose_folder()` / `folder_dialog.py`.
  - Optionally show recent folders as quick-pick `st.pills` or a compact popover next to the folder box so returning users skip browsing altogether.
  - Selecting a folder records it in `recent_folders.json` and writes it straight into `st.session_state[key]`.

---

### 3. Optimise Page Redesign (`app/app_pages/optimise.py`)

#### A. Five Workflow Tabs (Top Navigation Inside Optimise)

Render a clean `st.segmented_control` (full-width or prominent top bar, stored in `st.session_state["opt_tab"]`) with five freely jumpable tabs:

1. **`1. Image & channel`** (`:material/image:`)
2. **`2. Spots & threshold`** (`:material/blur_on:` or `:material/scatter_plot:`)
3. **`3. Dense & clusters`** (`:material/hub:`)
4. **`4. Cell segmentation`** (`:material/grid_view:` or `:material/select_all:`)
5. **`5. Save & batch`** (`:material/save:`)

- Users can jump freely between tabs in any order; every widget keeps its value via `persist_state="session"`.
- Show a compact completion/state badge on the active tab (e.g. `:green-badge[Up to date]`, `:orange-badge[Needs re-run]`, `:gray-badge[Not run]`) and a **"Next step →"** button at the bottom of Tabs 1–4.
- Leave clean room on Tab 1 for the upcoming local-vs-OMERO source selector in Task 5.8 (e.g. a top `st.segmented_control` slot ready for `Local folder` / `OMERO`).

#### B. Context-Aware Sidebar (Synced to the Active Tab)

The sidebar automatically matches the active tab, keeping 100% of the main pane free for large microscopy pictures and plots:

- **Top strip (always visible in sidebar):**
  - Active image filename (truncated neatly with full name in tooltip/caption) and image size badge.
  - Quick FISH channel switcher (once an image is opened) + compact badges for channels already tuned in `opt_kept_config`, so users always know which channel they are editing and can switch channels from any tab.
- **Middle section (changes with the active tab):**
  - **Tab 1 (`1. Image & channel`):** Brief checklist / status of Image, Layout/Voxels, and Channel, plus quick actions (`Open image`, `Quick run with defaults`).
  - **Tab 2 (`2. Spots & threshold`):**
    - Core controls: Background method (`st.segmented_control`: Rolling ball | Top-hat), Background radius (px), Threshold mode (`st.segmented_control`: Automatic | Manual | Calibrated), Lower limit (or Calibration filter).
    - Single primary **Run spots & threshold** button (`:material/play_arrow:`) — uses `StepResults` so if only Threshold settings changed, Background/LoG is not recomputed.
    - Collapsed `st.expander("Advanced")` holding Microscope type, NA, RI, and Bailout max spots.
  - **Tab 3 (`3. Dense & clusters`):**
    - Core controls: Decomposition toggle, Subpixel fitting toggle, Clusters toggle, Cluster radius (nm), Fewest spots.
    - Single primary **Run dense & clusters** button (`:material/play_arrow:`) — uses `StepResults` so unchanged decomposition/subpixel results are reused when only cluster settings change.
    - Collapsed `st.expander("Advanced")` holding `Alpha`, `Beta`, and per-spot measurement toggles (SNR, LoG intensity).
  - **Tab 4 (`4. Cell segmentation`):**
    - Prominent top toggle: **`Per-cell results`** (`opt_cell_results`) — clearly discoverable instead of hidden in a 6-column row.
    - When on: Source (`st.segmented_control`: Cellpose | Label files), Label folder or Cellpose channel, Z planes (first/last), Cell diameter, Flow threshold, Cell probability, Drop border cells toggle.
    - Single primary **Run segmentation & assign cells** button (`:material/play_arrow:`) — runs Cellpose/label loading (cached by `StepResults`), and automatically runs cell assignment whenever Tab 3 (`clusters`) is current; if Tab 3 has not been run yet, still shows Cellpose QC cleanly and notes that spots will be assigned once Tab 3 runs.
    - Collapsed `st.expander("Advanced")` holding Min/Max cell size, Projection method, Background subtraction/clipping/median/Gaussian pre-treatment, Cellpose model, Device, Normalise, Batch size, Mask steps (`niter`).
  - **Tab 5 (`5. Save & batch`):**
    - Output & QC toggles (`Label image`, `.npz`, Elbow/Detection/Reference/Cellpose/Final QC format) cleanly grouped, plus tuned-channel management (remove a tuned channel).
- **Bottom section (always visible in sidebar):**
  - Collapsed `st.expander("Settings summary", icon=":material/summarize:")` showing `app_tools.config_summary(config)` or the current validation error (auto-highlighted with a warning badge if `config_problem` is non-empty).

#### C. Main Pane Content per Tab

- **Tab 1 (`1. Image & channel`):**
  - Card 1 (`st.container(border=True)`): Folder picker (with new instant Browse dialog + recent folders), name filter & file ending, image selector, and metadata confirmation (Layout, Pixel size x/y, Pixel size z) with **Open image** button.
  - Card 2 (once opened): Channel MIP previews (keep the enlarged 3/16 width-per-channel sizing from the user's 2 Dec review).
  - Card 3 (`st.container(border=True)`): Clean 2-row (max 3–4 columns) FISH channel card: Channel selector, Name, Assay type (`st.segmented_control` or selectbox: smFISH | Amplified FISH), Ex (nm), Em (nm).
  - Primary onboarding action right below: **"Quick run with defaults"** (`:material/bolt:`, runs Background/LoG → Threshold → Dense → Clusters with live `st.status`, then switches to Tab 2 so the user immediately sees their spots!) alongside **"Go to Spots & threshold →"**.
- **Tab 2 (`2. Spots & threshold`) — Two `@st.fragment`-isolated cards:**
  - Compact header row: title + status badge + `st.popover("Guide", icon=":material/help:")` with concise plot-reading tips.
  - **Card 1 (top, `@st.fragment`):**
    - `st.grid(3)` metric cards (`Threshold`, `Spots found`, `Spot radius (px)`), plus bailout warning if triggered.
    - When `mode == "manual"`: Manual threshold slider + **"Use automatic"** button right above the detection plot (preserving the `MANUAL_SPOT_LIMIT` guard so dragging to 0 never freezes on full-size images).
    - Detection plot (first to redraw on slider move), followed by a 2-column row (or compact sub-tabs) for **Elbow plot** and **Histogram** (plus Calibration plot in calibrated mode).
  - **Card 2 (bottom, `@st.fragment`):**
    - **LoG picture & line profile** (keeping the enlarged 5:3 split, 520 px Plotly height, 350 px profile height, drag-to-draw line, zoom-around-line behaviour, and compact 1-line control legend + `Guide` popover).
- **Tab 3 (`3. Dense & clusters`):**
  - Header + status badge + `Guide` popover.
  - `st.grid(4)` metric cards (`Detected spots`, `After decomposition`, `Clusters`, `Spots in clusters`).
  - Reference spot QC (when decomposition is on) and final detection plot with cluster outlines in clean bordered cards.
  - Collapsible / tabbed preview tables (`Spots`, `Clusters`) using `st.dataframe(..., hide_index=True)`.
- **Tab 4 (`4. Cell segmentation`):**
  - If `Per-cell results` is off: clean empty-state card explaining what per-cell analysis adds, with a direct toggle/button to switch it on.
  - If on: Header + status badge + `Guide` popover, `st.grid(3)` metrics (`Cells found`, `Spots in cells`, `Outside cells`), Cellpose 4-panel QC card, and Final QC card (PNG / Interactive toggle + Cells table preview).
- **Tab 5 (`5. Save & batch`):**
  - Tuned channels summary card (showing each channel in `opt_kept_config`, its spot/cell summary if available, and quick remove).
  - Two side-by-side action cards (`st.columns(2)`):
    - **Send to Batch & Export settings:** Primary **"Send to Batch"** (`:material/send:`) button, **Download YAML** (`:material/download:`), and collapsible `"Save YAML to a folder"` option.
    - **Save this image's results:** Output folder picker + **"Save results"** button + saved run summary table.

---

### 4. Batch, Results & Help Redesign (Full-Width, No Sidebar)

#### Batch (`app/app_pages/batch.py`)
- Two tabs via `st.segmented_control` (automatically defaulting to `Live / last run` while a batch is actively running):
  1. **`Configure & start`** (`:material/tune:`): Two-column layout (`[1.1, 1]`):
     - *Left card:* Settings source (`st.segmented_control`: From Optimise | Settings file | Earlier run), repeat-vs-other-images control (when applicable), input folder (new Browse dialog) + filter + ending, output folder, run name, workers, keep-awake toggle.
     - *Right card:* Pre-flight status card (green/red status badge, image count metric, worker suggestion + warning, **Start batch** primary button, **Check again** tertiary button, matching image table, and collapsed `"Settings summary"` & `"Run plan"` expanders).
  2. **`Live / last run`** (`:material/monitoring:`): Existing `@st.fragment(run_every=2)` watcher upgraded with `st.metric` cards (State, Progress, Active workers, Failures), progress bar, Cancel button, clean failures table, log tail in a bordered card, and prominent **"Show results"** (`:material/analytics:`) button once finished.
- Leave a clean slot in the left card for Task 5.8 OMERO dataset/image IDs.

#### Results (`app/app_pages/results.py`)
- Compact top run-selector bar (`st.container(border=True)`): folder picker (new Browse dialog) + recent runs selectbox + **Show** button.
- Two tabs via `st.segmented_control`:
  1. **`Run overview`** (`:material/dashboard:`):
     - Status badge + run message + `st.grid(4)` `st.metric(..., border=True)` cards (`Images finished`, `Channels done`, `Failed / skipped`, `Duration`, plus start/end caption).
     - Status filter using **`st.pills(..., selection_mode="multi")`** + native **`st.pagination`** (replacing `st.number_input`).
     - Summary `st.dataframe` with `column_config`: coloured status badges (`MultiselectColumn`), formatted numbers (`NumberColumn`), and a clickable **`Inspect` `ButtonColumn`** (`:material/visibility:`) on each row that selects that image and switches straight to the `Image inspector` tab.
     - Failed channels alert/expander (only when failures exist), Downloads expander (`st.container(horizontal=True)` or compact grid), Run details using `st.table(..., border="horizontal", width="content")`, and Log expander.
  2. **`Image inspector`** (`:material/image_search:`):
     - Image selector + compact per-image metrics/table.
     - Channel switcher using `st.segmented_control` + QC picture tabs.
     - Per-image tables (`Spots`, `Clusters`, `Cells`) in clean expanders, on-demand Interactive final view card, and per-image downloads.

#### Help (`app/app_pages/help.py`)
- **Quick start:** 4 equal-height cards in `st.grid(4)` (`1. Optimise`, `2. Batch`, `3. Results`, `4. Output files`) with Material Symbols icons, replacing the long numbered text block.
- **Guide & System check:** Two side-by-side cards (`st.columns(2)`):
  - *Left card:* Links to the guide / GitHub + where outputs and program metadata live (`~/.bigfish-pypeline/`).
  - *Right card:* Versions displayed with `st.table(..., border="horizontal", width="content")` + interactive **Find Cellpose device** button and status badge.

---

## Implementation Task Breakdown

Execute on the `msp` branch in order. After each task, run only the tests for touched files and callers (`conda run -n bigfish-msp python -m pytest -n 3 ...`, per `msp-handoff.md`), verify in the running app with the Streamlit Agent API and `playwright-cli` screenshots (outside the repo), record progress in `msp-devlog.md`, and commit cleanly.

| # | Task | Files Touched | Done When |
|---|---|---|---|
| **U1** | **Frame, top nav, `app_pages/` rename & dual light/dark theme** | `app/app.py`, `app/.streamlit/config.toml`, `app/pages/` → `app/app_pages/`, `tests/test_app.py`, `tests/test_app_*.py` (path updates) | Native top nav with icons works on all 4 pages; light and dark themes render cleanly with Inter font, tighter padding, scaled headings and coordinated table/chart colours; `tests/test_app.py` passes. |
| **U2** | **Instant in-app folder picker & recent folders** | `src/bigfish_pypeline/app_tools.py`, `app/page_parts.py`, `tests/test_app_tools.py` | `@st.dialog` browser opens instantly, lists folders with live image counts, shortcuts, breadcrumbs, recent folders persisted under `BIGFISH_PYPELINE_HOME`/`~/.bigfish-pypeline/`, and keeps paste-path + secondary `"Open system Finder…"` fallback; unit tests cover edge cases (spaces, accents, missing/unreadable dirs). |
| **U3** | **Optimise page redesign (5 tabs, synced sidebar, Quick run, fragments)** | `app/app_pages/optimise.py`, `src/bigfish_pypeline/app_tools.py` (if needed), `tests/test_app_optimise.py`, `tests/test_app_optimise_later.py` | All 5 tabs and context-aware sidebar work; parameters persist across tab switches; single Run per tab reuses cached `StepResults`; "Quick run with defaults" runs tabs 2–3 cleanly; Tab 2 Detection/slider card and LoG line-profile card run inside `@st.fragment`; tissue crop & cultured-cell crop results still match `steps.py` / notebook exactly. |
| **U4** | **Batch page redesign** | `app/app_pages/batch.py`, `tests/test_app_batch.py` | `Configure & start` (2-col with pre-flight card) and `Live / last run` tabs work; running batch auto-selects live tab; Optimise → Batch hand-over, cancel, reconnect after refresh, and `bigfish-pypeline batch` equivalence tests pass. |
| **U5** | **Results & Help page redesign** | `app/app_pages/results.py`, `app/app_pages/help.py`, `tests/test_app_results.py`, `tests/test_app_help.py` | Results uses KPI `st.metric` cards, `st.pills` status filter, `st.pagination`, `MultiselectColumn` status badges, clickable `Inspect` `ButtonColumn` jumping to `Image inspector`, and `st.table` details; Help uses 4-card Quick Start grid and `st.table` versions; all Results & Help tests pass. |
| **U6** | **Visual QA pass (light & dark), copy trim & user check-in** | Screenshots outside repo via `playwright-cli`, `docs/modularisation-streamlit-project/msp-devlog.md`, `msp-handoff.md` | Every page checked at desktop width (~1400–1512 px) in both light and dark modes with zero console errors or Streamlit deprecation warnings; user walks through the updated app before proceeding to Task 5.8 (OMERO). |

---

## Verification Checklist (Every Task)

1. **Automated tests:**
   ```bash
   conda run -n bigfish-msp python -m pytest -n 3 tests/test_app.py tests/test_app_tools.py tests/test_app_tools_optimise.py tests/test_app_tools_batch.py tests/test_app_optimise.py tests/test_app_optimise_later.py tests/test_app_batch.py tests/test_app_results.py tests/test_app_help.py
   ```
   (Remember `keep_main_module` fixture in any `AppTest` file, and run tests for changed modules first.)
2. **Live runtime check (no deprecation warnings):**
   - Start headless on a dedicated port outside the repo (`STREAMLIT_SERVER_HEADLESS=true STREAMLIT_SERVER_PORT=8765`, plus `--server.enableAgentApi=true` when using the agent API—never put `enableAgentApi` into `config.toml`).
   - Inspect server stderr/stdout for any Streamlit warnings or deprecations.
   - Capture browser views with local `playwright-cli` from a temporary directory outside the repository (do not add `playwright-cli` to any conda env; stop only the test server PID when done).
3. **Continuity before Task 5.8:**
   - Do not modify `environment.yml` or the `bigfish-pypeline` env.
   - Keep `LocalImage` / input-source boundaries clean on Optimise Tab 1 and Batch `Configure & start` so Task 5.8 (OMERO) plugs in without further layout churn.
   - Update `msp-devlog.md` and `msp-handoff.md` when done; do not push, tag or merge without user confirmation.
