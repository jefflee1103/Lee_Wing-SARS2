# MSP plan

How the work in `msp-spec.md` is carried out: who does what, and the tasks for the current phase. Each phase is planned in detail once the previous one has been merged into `main`, because it depends on that phase's results.

## Models and roles

| Role | Model and effort | Does |
|---|---|---|
| Orchestrator | Fable 5.2, high | Runs the main session. Breaks each phase into tasks, writes a short brief for each, reviews every change, runs the tests itself, compares results with v1, writes the devlog, and brings decisions to the user. |
| Main executor | Opus 5.5, medium | Code that changes results or where mistakes are easy to miss: pipeline steps, batch runner, reference runs, crop selection, label drafts, benchmarks. |
| Routine executor | Sonnet 5.5, high | Well-defined work with a clear check: env file, `pyproject.toml`, test set-up, generated test cases, documentation updates. |
| Explorer | Haiku 5.5 | Searching the repo and the web (spec section 3). |

Sonnet at high effort is enough for well-defined tasks; xhigh adds cost without a clear gain there. A task moves from Sonnet to Opus if its result needs correcting more than once.

**From task 5.3 (user's decision, 1 Dec 2026):** every executor is Opus 5.5 at medium effort, also for the work of the routine executor.

**Starting a session:** `claude --model claude-fable-5-2 --effort high`, or choose the model and effort with `/model` in an open session. The orchestrator starts each executor as a subagent with the model and effort in the table above.

**Rules**

- Each task brief gives the goal, the spec sections, the files involved and the check that shows it is done. Executors get the brief, not the whole conversation.
- The orchestrator reviews the changes and runs the checks itself before committing to `msp`. An executor reporting that tests pass is not taken as proof.
- Executors never push, tag, edit `msp-brief.md`, `msp-spec.md` or this plan, or change the main `bigfish-pypeline` env.
- Results, version numbers, deviations from the spec and benchmark numbers go into `msp-devlog.md`, written by the orchestrator.
- Anything unclear goes to the user.

## Phase 0: Foundations

Done, signed off and merged into `main` on 22 Nov 2026. Results, deviations and the points carried forward are in `msp-devlog.md` (entries 0.1–0.11).

## Phase 1: Package and unified pipeline

Done, signed off and merged into `main` on 22 Nov 2026. Results, deviations and the points carried forward are in `msp-devlog.md` (entries 1.0–1.15). The OMERO check on the lab server was left as a follow-up (see "Waiting on the user" below).

## Phase 2: Cellpose 4 and comparisons

Done, signed off and merged into `main` on 24 Nov 2026. Results, deviations and the points carried forward are in `msp-devlog.md` (entries 2.0–2.8).

## Phase 3: Outputs, logs and QC

Done, signed off and merged into `main` on 26 Nov 2026, except task 3.23 below, which the user asked to have done after the merge: it is done (devlog 3.23), and was merged into `main` and pushed on 26 Nov 2026 after the user's look at the figures. Results, deviations and the points carried forward are in `msp-devlog.md` (entries 3.0–3.22). Four independent reviews were made during the phase (entries 3.12 and 3.19, findings 1–40); all confirmed findings are fixed. The checks left to the user are listed in `msp-handoff.md`.

### 3.23 Planes for the segmentation projection

- Done by Opus 5.5, medium, in `config.py`, `segmentation.py` and `batch.py`, on `msp` after the Phase 3 merge (user's decision, 26 Nov 2026).
- Reason: in cultured cells the lower planes hold the cells spread over the coverslip, where the cell-mask stain of neighbouring cells overlaps into one sheet. Cellpose separates the cells better on a projection of the upper planes only, but the spots in the lower planes still belong in the counts.
- A new setting, `segmentation.z_planes`: the first and last plane of the projection made for Cellpose, counted from 0 like channel numbers, both included. Left empty, every plane is used, as now. Spot detection always uses every plane.
- The settings check refuses a first plane after the last. A plane number beyond an image's planes is found when the run is planned, in the check of every image (devlog 3.21): that image fails with a clear message, and the run stops before it starts when no image can be used. `run.log` and `run_config.yaml` record the planes used; the Cellpose QC figure shows the projection Cellpose received.
- The spec's list of settings gains `z_planes`.
- Checks: a test that the projection uses only the chosen planes; a run of the cultured-cell test kit (`tests/data/culture_DAPI_cellmask_exon_crop.tif`, planes 12–30) whose spot table is the same with and without the setting.
- The user looks at the Cellpose QC figure of the cultured-cell kit, and says when the task is merged into `main`.

## Phase 4: Optimise notebook

Done, signed off and merged into `main` on 1 Dec 2026. Results, deviations and the points carried forward are in `msp-devlog.md` (entries 4.0–4.8). The checks left to the user are listed in `msp-handoff.md`.

## Phase 5: Streamlit app

Planned on 1 Dec 2026. The user agreed the seven proposals below the same day (devlog 5.0).

Spec section 10 (the app), section 4.2 (the `app` command), 4.3 (environment), 5.3 (OMERO session), 6.3 (repeating a run), 7.3 (cancel), section 11, Phase 5, and section 12 (app tests). Brief: H1–H7. The points carried forward are in devlog 1.13 and "OMERO fix" (the session in the batch process), 3.11 (points 1 to 3), 3.18 (points 12 and 13), 3.22 (point 30), 3.23 and 4.8 (points 1 to 5).

**Ground rules for this phase**

- As in Phase 4: each task adds its tests; `image_utils.py`, `omero_tools.py` and the main env stay untouched; executors do not connect to an OMERO server.
- The app holds no pipeline code. A page sets values, calls the functions the notebook and the batch call (`steps.py`, `batch.py`, `config.py`, `qc.py`) and shows the result.
- The tables of the batch must not change: the test kit's tables and the comparisons with v1 pass unchanged after every task that touches code which makes results.
- Tests (user's decision, 1 Dec 2026): after a task, only the tests of the files it changed and of the files that use them, with at most 3 processes. The whole suite is run after a task that changes code which makes results, and at the phase review; the full-size tests at the phase review.
- A result is never shown for settings other than the ones on screen: each step's result is kept under a key that includes the key of the step before it (spec 10.1), so a changed setting, assay type, channel or image clears every later result (devlog 4.8, problems 1 to 3).
- A step that takes time runs when its Run button is pressed, not while a value is being typed.
- One FISH channel with its filtered copies is in memory at a time, as in the notebook (about 5 GB for a full-size channel).
- No page is called done from its tests alone: the orchestrator opens it in a browser and looks at it before the user does.
- Two executors never work in the same file at once.

| # | Task | Done by | Check | User |
|---|---|---|---|---|
| 5.0 | Decisions recorded | Orchestrator | – | Answered: the seven proposals agreed |
| 5.1 | Environment, the `app` command and the frame of the app (`app/`, `cli.py`) | Sonnet 5.5, high | `bigfish-pypeline app` opens four empty pages from any folder; main env unchanged | Done (devlog 5.1) |
| 5.2 | What the pages need that is not screen: paths, folder dialog, pictures for display, the step results kept for a session | Sonnet 5.5, high | Each tested without a browser; the folder dialog opens on the Mac and falls back to a text box | Done (devlog 5.2); whether the dialog opens in front is for the first look |
| 5.3 | Optimise page, first half: input, image information, presets, channel, background and LoG, threshold with its helper | Opus 5.5, medium | The spots shown on the tissue crop are those of `steps.py`; a changed earlier setting clears later results | Done (devlog 5.3); first look made on 1 Dec 2026, its points done (devlog, "The user's first look at the Optimise page") |
| 5.4 | Optimise page, second half: dense regions to measurements, further channels, segmentation, cell assignment, saving, "Send to Batch" | Opus 5.5, medium | The settings and the saved results of one image equal the notebook's for the same values | Done (devlog 5.4) |
| 5.5 | Starting, watching and cancelling a batch from another program (new module `runs.py`) | Opus 5.5, medium | A run started this way equals a command-line run; cancel, a killed run and a refresh are handled | Done (devlog 5.5) |
| 5.6 | Batch page | Opus 5.5, medium | Phase 5 done-when for Optimise → Batch on both test kits | Done (devlog 5.6); the user looked at the app on 2 Dec 2026 and said to go on; a batch of your own images is part of the walk-through (5.11) |
| 5.7 | Results page and Help page | Opus 5.5, medium | A finished run, a cancelled run and a run with failed images are shown correctly | Done (devlog 5.7) |
| U1–U6 | Interim update of the look and layout, with its reviews (section below) | – | No calculation, output table or settings file changed; the tests of the pages pass; every page looked at in a browser | Done on 2 Dec 2026 (devlog, the five entries from "Interim Streamlit UI & UX update") |
| 5.8 | OMERO in the app, and the session handed to the batch | Opus 5.5, medium | Stand-ins for the server: log-in, image by ID, hand-over, no session key or password in any file | Done with stand-ins (devlog 5.8, both halves). Check on the real server, when the VPN allows |
| 5.9 | Launchers (`launchers/`) | Opus 5.5, medium | The `.command` file starts the app on the Mac; a clear message without conda | Done (devlog 5.9). Double-click it once |
| 5.10 | Time and memory with a full-size image | Orchestrator | Each step of the Optimise page, and a batch started with the app open, measured | Done (devlog 5.10): the app needs no more memory than the notebook. Three questions for the review (5.11) |
| 5.11 | Phase review | Orchestrator, then the user | Suite passes; every page looked at in a browser; Phase 5 done-when | Orchestrator's part done (devlog 5.11, 3 Dec 2026). The user: walk through the app on the Mac; answer the questions of the review; sign off; say when to merge |

**Order:** 5.1, then 5.2. Task 5.5 touches the batch runner only and can run beside 5.3. Task 5.4 follows 5.3 in the same file. Task 5.6 needs 5.4 and 5.5; 5.7 can run beside 5.6. Task 5.8 comes after the local route works from end to end (5.6), then 5.9, 5.10 and 5.11.

**Check-ins with the user:** the proposals below; a first look after 5.3, before the rest of the Optimise page is built on its layout; a second look after 5.6 (made on 2 Dec 2026; the batch of the user's own images moved to the walk-through); the walk-through of the phase review (5.11), with a batch of the user's own images started from the app.

**Decisions, agreed by the user as proposed**

1. **Code that is not screen goes in the package.** Starting and watching a batch, the list of recent runs, cleaning a typed path, the folder dialog and the pictures reduced for display can all be tested without a browser. Proposed: they go into `src/bigfish_pypeline/` as new modules, and the files in `app/` hold the pages only. The spec's list of modules (4.1) gains these lines. The other route, helper files inside `app/`, needs the tests to reach into a folder that is not installed, which the review notes of the archived app warn against.
2. **Fonts kept in the repository.** The reference app fetches its code font from Google's servers. Proposed: the Inter font files (open licence, kept with their licence text) go in `app/static/`, and code is shown in the computer's own fixed-width font, so that the app looks the same without an internet connection.
3. **A batch outlives the app.** Proposed: a batch started from the Batch page keeps running when the browser tab is closed or the app is stopped, and the page finds it again when the app is next opened. Only Cancel stops it. The page says so next to the Start button. The other route, stopping the batch with the app, would lose a long run to a closed window.
4. **One batch at a time from the app.** Two batches would compete for memory, and `workers: auto` counts the memory free at the start of each. Proposed: Start is switched off while a batch started from this computer's app is running. The command line stays free to start another.
5. **Memory handed over to the batch.** The Optimise page holds one channel (about 5 GB at full size) and the Cellpose model. Proposed: when a batch starts, the app lets go of both, so that the batch gets the memory for its workers; the Optimise page reads the image again when the user returns to it.
6. **OMERO last, and tested with stand-ins.** Proposed: the local route is built and shown to the user first; OMERO comes in task 5.8. The password is typed into a password box on the page, travels only inside this computer, and is never stored. The executors' tests use stand-ins for the server; the check on the real server is the user's, together with the two checks still open (the batch of Phase 2 and the notebook).
7. **Looking at the pages in a browser.** No executor saw JupyterLab in Phase 4, and the first look found what the tests could not. Proposed: the orchestrator opens each page in a browser with `playwright-cli` from this computer (it is not added to any env) and looks at screenshots before each check-in. These screenshots stay outside the repository; those for the guide are made in Phase 6.

### 5.1 Environment, command and frame

- `streamlit` (conda-forge) and `streamlit-image-coordinates` (pip) are added to `msp-environment.yml` and installed in `bigfish-msp`, both pinned; the versions and anything else the installation changes are recorded in the devlog.
- `bigfish-pypeline app` finds `app/` in the repository folder and starts Streamlit with `app/` as its working folder (spec 4.2). It says plainly what to do when `app/` or Streamlit is missing.
- `app/app.py` with the wide layout and the four pages (`optimise.py`, `batch.py`, `results.py`, `help.py`), empty apart from their titles; `app/.streamlit/config.toml` with the palette of smFISHProbeDesign and Inter (proposal 2). The top button bar and `app/pages/` of this task were replaced on 2 Dec 2026 by Streamlit's own navigation at the top and `app/app_pages/` (see "Interim update of the look and layout" below).
- Checks: the command starts the app from another folder and from a path with spaces; one test for each page that it opens without an error (Streamlit's `AppTest`); the main env and `environment.yml` unchanged.

### 5.2 What the pages need that is not screen

- A typed path is cleaned (quotes and spaces around it removed, `~` expanded) and checked, with a plain message for a folder that does not exist (spec 10.6).
- The folder dialog: a small helper process opens the system's own dialog (`tkinter`) and returns the folder; when `tkinter` is missing or the dialog cannot open, the page shows a text box instead.
- Pictures for display: reduced to about 1,024 px, with percentile contrast; the image itself is never changed (spec 10.1).
- The results of each step kept for a session, each under a key that includes the key of the step before it, extended to segmentation and cell assignment. Taken from the archived app (`hash_payload`, `get_cached_stage_result`) where it fits.
- Reading an image from the app: Streamlit serves each browser tab from its own thread, so reads are made one at a time (devlog 3.18, point 13).
- Checks: each helper tested alone; the dialog tried on the Mac, with a folder whose name has spaces and accents.

### 5.3 Optimise page, first half

- Top of the page: local folder with the folder dialog, filter and the list of matching files; the image information to confirm (layout, voxel sizes; missing values must be entered); channel previews; the two preset choices; the FISH channel.
- Steps as sections that open and close, in pipeline order, each with its settings, a Run button and its figures: background and LoG; threshold.
- The threshold helper (spec 10.2): the LoG picture with values under the pointer; a line profile between two clicked points or typed end points; the histogram with the threshold marked; the spots drawn again as the threshold slider moves. What does not depend on the threshold is worked out once, so that the slider answers quickly on a full-size image; the time is measured in 5.10.
- Sidebar: the settings of the current step and channel, and a short summary of the whole config.
- Calibrated mode as in the notebook: `batch.calibrate_images` over the images whose names contain the filter, with the calibration plot.
- Checks: on the tissue crop, the spots and the threshold shown equal those of `steps.py` for the same values; a changed radius, layout, channel or image clears the threshold result; a value that is refused shows the package's plain message.

### 5.4 Optimise page, second half

- Decomposition with the reference spot, subpixel fitting, clusters and measurements, each left out when switched off; a changed assay type changes the switches (devlog 4.8, problem 1).
- Further channels: the settings of each channel tuned stay in the config; the page shows which channels the config holds and lets the user remove one (`config.remove_channel`; devlog 4.8, point 3).
- Segmentation with Cellpose or label files and the 4-panel figure; every Cellpose setting of the config, with `max_size_fraction` and `z_planes`. The model is loaded once and kept (`batch.cellpose_for`); PyTorch is not loaded first while the thread variables are 1 (devlog 3.11, point 3).
- Cell assignment and the final QC, flat or interactive.
- End of the page: save the settings (download, or to a folder), save this image's results (`batch.save_image_results`), and "Send to Batch".
- Checks: with the kit's values on the tissue crop and on the cultured-cell crop, the settings equal those the notebook saves and the saved results equal the notebook's; with cell results off the segmentation sections are not shown.

### 5.5 Starting, watching and cancelling a batch from another program

- Start: `bigfish-pypeline batch <settings file>` as a separate process that does not end with the app (proposal 3). What it prints goes to a file, so that a run that stops before it has a run folder still gives its message.
- Watch: the run folder of the run just started, `progress.json`, the end of `run.log` and the failures so far. A run counts as running only while `progress.json` says so and is less than a minute old (spec 10.3).
- Cancel: the `cancel` file in the run folder, never a process number.
- Recent runs in `~/.bigfish-pypeline/runs.json`, written so that a half-written file is never read.
- `batch.plan_run` gives the page the list of images, the reason an image cannot be used (devlog 3.22, point 30) and the suggested number of workers with its reason.
- Checks: with the tiny images of the batch tests, a run started this way gives the files of a command-line run; cancel; a run whose process is killed is shown as stopped; two programs reading the recent runs at once; no process left after the tests.

### 5.6 Batch page

- The settings come from the Optimise page, from a settings file, or from the `run_config.yaml` of an earlier run, with "Repeat this run" or "Use these settings on other images" (spec 6.3).
- Batch settings: input folder and filter with the list of matching files, output folder, workers with the suggested value, keep awake.
- The checks of `bigfish-pypeline check` before Start, with their plain messages.
- Start (proposals 3 to 5), then the live view every 2 s: images finished of the total, the image in progress, the end of the log, the table of failures, Cancel.
- After a refresh of the browser, or a new start of the app, the page shows the running batch again.
- Checks: Phase 5 done-when on both test kits: the settings sent from the Optimise page give tables identical to `bigfish-pypeline batch` with the saved settings file; cancel; reconnect after a refresh; a stopped run is not shown as running.

### 5.7 Results page and Help page

- Results: a run folder from the folder dialog or the recent runs; the summary from `images.csv`, filtered by status; the run details of `run_info.yaml`; the log; for each image its QC pictures, the interactive final view built on demand from the tables and the label image when the image itself can still be read, and downloads.
- Help: quick-start steps, the versions of the pipeline and its main packages, the device Cellpose would use, and a link to the guide, which is written in Phase 6.
- Checks: a finished run, a cancelled run, a run with failed images and a run without cells, each from the test kit; a run folder that is not one gives a plain message.

### Interim update of the look and layout (2 Dec 2026)

- Made between tasks 5.7 and 5.8 from its own plan, `msp-interim-streamlit-ui-design-update-plan.md` (tasks U1 to U6), which the user agreed: navigation at the top, a light and a dark theme, the app's own folder chooser with recent folders, the five steps of the Optimise page, two views each for Batch and Results, and the Help page.
- Followed by two independent reviews, a design critique (`msp-app-design-critique-triage.md`) and changes to layout and motion. The devlog has an entry for each.
- Spec section 10 describes the app as it now stands. Where a task above names a section that opens and closes, the folder dialog or the end of the page, read the step, the folder chooser and step 5 of the Optimise page.
- The points left for later are gone through in task 5.11.

### 5.8 OMERO in the app

- Optimise page, step 1: a choice between a local folder and OMERO; log-in with host, port, user name and a password box; an image by its ID; the session is closed when the user logs out and when the app stops.
- The batch command takes over a session handed to it in its environment, never as a password: it keeps the session alive for the length of the run, also after a dropped connection, and closes it at the end (spec 5.3; devlog 1.13 and "OMERO fix"). The user logs in again for further OMERO work in the app, and the page says so.
- Batch page: dataset ID or image IDs in place of the input folder.
- Checks, with stand-ins for the server: the hand-over; the session key in no file, log or record; a session that has ended gives the message to log in again.
- The user checks on the real server: log-in, one image through the Optimise page, and a batch of two images started from the app.

### 5.9 Launchers

- `launchers/bigfish-pypeline.command` (macOS) and `launchers/bigfish-pypeline.bat` (Windows) activate `bigfish-msp` from the default Miniforge location and run `bigfish-pypeline app`; without conda they say where to get it (spec 10.6).
- Checks: the `.command` file on the Mac, from a folder with spaces in its name. The `.bat` file is tried in Phase 7.

### 5.10 Time and memory with a full-size image

- On the full-size test image: the time of each step of the Optimise page, how quickly the threshold slider answers, and the memory the app holds, against the notebook's.
- A batch started from the app with the Optimise page used just before: the number of workers chosen and the time, against the same batch from the command line.
- Results in the devlog. Runs go one at a time (the laptop often has about 4 GB free).
- Done on 3 Dec 2026 (devlog 5.10). The steps of the page take 1 to 14 % longer than the notebook's cells and hold the same memory; a batch from the app takes the time of one from the command line. One defect was found and fixed: the page's results stayed in memory when a batch started.

### 5.11 Phase review

- The orchestrator runs the suite, looks at every page in a browser, uses the app as a new user would (values changed and steps run again, as in devlog 4.8), and writes the review in the devlog.
- The keep-awake tests that failed once each in 4.8: the full text of any failure is kept from now on, and the review says what was seen.
- The points left for later on 2 Dec 2026 (devlog, "Review of the interim update and its fixes" and "Design critique of the app: triage and first fixes"; the triage file, "Left for later"): each is fixed, or the review says why not.
- From 5.10 (devlog 5.10, "Found on the way" and the two points marked for the review), each put to the user:
  - The app answers on every network address of the computer. Should it answer only on the computer it runs on (`[server] address = "localhost"` in `app/.streamlit/config.toml`)?
  - "Save results" reaches 9.4 GB on a full-size image, in the app and in the notebook. Should the app let go of the step results and the Cellpose model before saving (about 6 GB, and the steps are run again afterwards)?
  - A move of the threshold slider takes 3 s on a full-size image. Is that quick enough, or is a faster way of finding the spots again worth its proof that the spots stay the same?
  - After "Open image" the FISH channel box is below the bottom of a small window.
- `streamlit-image-coordinates` is no longer used by the app (devlog, "The records brought up to date"): the user is asked whether it leaves the env.
- The user walks through the app on the Mac: Optimise on an image of their own, a batch of their own images started from it, the results looked at, and a start by double-click.
- The orchestrator's part was done on 3 Dec 2026 (devlog 5.11): 2,256 tests and the 3 full-size tests pass, each point left for later is fixed or has its reason, and every page was looked at in a browser. Open: the walk-through above, the questions listed under "For the user" in that entry, and the sign-off.

## Later phases

Planned in detail when the previous phase is merged. Usual split:

| Phase | Mostly done by |
|---|---|
| 6 Documentation | Sonnet 5.5, high; screenshots with `playwright-cli` |
| 7 Windows and Linux testing | Orchestrator, with the user on the lab machines |
| 8 Main env and release | Orchestrator, on the user's instruction |
