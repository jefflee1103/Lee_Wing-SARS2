# MSP handoff

Where the work stands, for whoever picks it up next. Updated 3 Dec 2026. Details are in `msp-devlog.md`; tasks are in `msp-plan.md`.

## State

- **Phases 0 to 4:** done, signed off, merged into `main` and pushed. Phase 4 (Optimise notebook) was signed off and merged on 1 Dec 2026 (devlog 4.8, at its end). Phase 3 (outputs, logs and QC) was signed off and merged on 26 Nov 2026 (devlog 3.22, at its end). Its record: tasks in devlog 3.1–3.11, three independent reviews in 3.12 (findings 1–28) with their fixes in 3.13–3.17, the review of the phase in 3.18, a fourth review in 3.19 (findings 29–40) with its fixes in 3.20 and 3.21, and the state at sign-off in 3.22.
- **Task 3.23** (the setting `segmentation.z_planes`, planes for the Cellpose projection): done (devlog 3.23). The user looked at the two Cellpose QC figures of the cultured-cell crop, finds planes 12–30 better, and had `msp` merged into `main` and pushed on 26 Nov 2026 (commit `8e56f15`).
- **Phase 4 (Optimise notebook):** planned in `msp-plan.md`; the user agreed its five decisions (devlog 4.0). Tasks 4.1 to 4.7 are done (devlog 4.1 to 4.6): the steps shared with the batch (`steps.py`), starting and changing a config, the views for choosing a threshold, saving one image (`batch.save_image_results`), the whole notebook (`notebooks/bigfish-optimise.ipynb`, steps 1 to 13) and its tests. The user's first look led to changes (devlog, "The user's first look at the notebook"). Task 4.8, the phase review, is written (devlog 4.8, 1 Dec 2026): the user ran the whole notebook in JupyterLab and finds it fine, and the orchestrator's reading as a new user led to six fixes, each with tests (a changed assay type, `None` for a switch, cells showing the image opened before, the channels the settings hold, flat images, a line printed twice). The user signed the phase off on 1 Dec 2026.
- **Phase 5 (Streamlit app):** planned in `msp-plan.md` on 1 Dec 2026, tasks 5.0 to 5.11; the user agreed its seven proposals (devlog 5.0). Tasks 5.1 to 5.7 are done and committed on `msp` (devlog 5.1 to 5.7), with the points of the user's looks at the Optimise page (devlog, "The user's first look at the Optimise page", "The user's second list for the Optimise page" and "The user's second look: first points"). The app goes from one image to the results of a batch: Optimise → "Send to Batch" → Batch (checks, Start, live view, Cancel) → "Show results" → Results. Tasks 5.8 to 5.10 are done as well (devlog 5.8 to 5.10). Of 5.11, the phase review, the orchestrator's part is done (devlog 5.11, 3 Dec 2026): the checks, the points left for later and a look at every page. The user's walk-through, answers and sign-off are to come. Nothing of Phase 5 is pushed.
- **The app as it stands:** `app/app.py` (the frame: navigation at the top, a light and a dark theme, the style rules), `app/app_pages/` (`optimise.py`, `batch.py`, `results.py`, `help.py`) and `app/page_parts.py` (what the pages share on screen: the folder chooser, figures, the line of figures above a picture, the marks for the animations). What is not screen is in the package: `app_tools.py`, `folder_dialog.py`, `runs.py` and `run_results.py`. Spec section 10 describes the pages.
- **Changes to the app after task 5.7, all on 2 Dec 2026 and committed on `msp`.** None changed a calculation, an output table or a settings file; `progress.json` gained the key `seconds` and some lines of the log changed wording.
  - The interim update, tasks `U1` to `U6` (devlog, "Interim Streamlit UI & UX update"; its plan is `msp-interim-streamlit-ui-design-update-plan.md`): navigation at the top, the two themes, the app's own folder chooser with recent folders, the five steps of the Optimise page, the two views of Batch and of Results, the Help page. The step bar of Optimise was made larger after the user's first look (devlog, "The workflow tabs of the Optimise page").
  - Two independent reviews of that update, nine defects fixed (devlog, "Review of the interim update and its fixes").
  - A design critique of the four pages, 16 findings fixed (devlog, "Design critique of the app: triage and first fixes"; `msp-app-design-critique-triage.md` lists what was fixed, what was decided against and what is left).
  - Plainer pages, ticks on the step bar and short animations (devlog, "Layout and motion of the app").
- **Defects and wording of the app left for later:** gone through at the phase review. Devlog 5.11 says for each one whether it was fixed or why not; what is left is either Streamlit's own, a choice made earlier, or a question for the user (listed at the end of that entry). None stops a user.
- **OMERO:** the fix for a dropped connection and for the session key in the terminal is committed and tested with stand-ins for the server only (devlog, "OMERO fix: second try and a clean terminal"). The check on the real server is still to be run by the user.
- **Tests.** At the phase review (3 Dec 2026, devlog 5.11) the whole suite without the full-size image passed: 2,256 tests with 3 processes in 11 min 8 s, and the 3 full-size tests in 2 min 11 s. One test was added after that run (2,257 now), and the tests of the pages were run again. **The whole suite is no longer run after every task** (user's decision, 1 Dec 2026; devlog 5.2): after a task, run only the tests of the files it changed and of the files that use them, with at most 3 processes (`-n 3`). Run the whole suite after a task that changes code which makes results, and at the phase review: `conda run -n bigfish-msp python -m pytest -n 3 -m "not full_image"`, then, at the phase review, `conda run -n bigfish-msp python -m pytest -m full_image` (the full-size tests need about 5 GB each and must not run side by side). Run it in the background and keep its full output in a file. Three tests of the batch runner failed once each in parallel runs on 1 Dec: two keep-awake tests, cause not known (devlog 4.8), and one whose own race is now fixed (devlog 5.1).
- `main` and GitHub hold everything up to commit `122b509` (1 Dec 2026): the whole of Phase 4 with its review. Phase 5 is on `msp` only and is not pushed.

## Next step

**The user's part of task 5.11** (plan 5.11; devlog 5.11, "For the user"):

1. The walk-through on the Mac: Optimise on an image of the user's own, a batch of the user's own images started from it, the results, and a start by double-click of `launchers/bigfish-pypeline.command`.
2. The questions: whether the app should answer only on the computer it runs on (it now answers on every network address, Streamlit's default; one line in `app/.streamlit/config.toml`); whether "Save results" should let go of the step results and the Cellpose model first (9.4 GB against about 6 GB on a full-size image); whether 3 s for a move of the threshold slider on a full-size image is quick enough; whether `streamlit-image-coordinates` leaves the env; the new features F1, F2, F47 and F50 of the design critique; the two "Open image" and "Quick run" buttons on step 1, the scroll position after "Next", and the FISH channel box below the fold.
3. Sign-off of Phase 5, and whether `msp` is merged into `main` and pushed.

When the user reports on the app: do the points raised with a new Opus executor (or directly when it is a few lines), run the tests of the files touched, record them in the devlog and commit. After the sign-off, bring the plan's table and this file up to date and plan Phase 6 (documentation).

**Still open from the second look:**

- A batch of the user's own images started from the Batch page. `~/.bigfish-pypeline` held no list of runs on 2 Dec 2026, so none had been started from the user's copy of the app. It is part of the walk-through of task 5.11, still to come.
- Whether the system's folder dialog on the Mac ("Open system Finder…" in the folder chooser) opens in a normal place, in front of the browser, and returns the folder chosen (devlog, "The user's first look at the Optimise page", "Not verified").
- Not checked by eye (devlog, "Design critique of the app" and "Layout and motion of the app", "Not checked"): the estimate of the time left in a real run, the animations on the Results page and at the end of a batch, the Results pills in the dark theme, Safari and Firefox.

## How the work is run

- The orchestrator briefs each executor (goal, spec sections, files, check), reviews every change, runs the checks itself, commits to `msp` after each task and writes the devlog. Models and effort are in the plan; from task 5.3 every executor is Opus 5.5 at medium effort (user's decision, 1 Dec 2026). No other executors are used. An executor is not continued once its context has grown very large: a new one is started with a full brief (user's decision, 1 Dec 2026).
- The user is asked at each check-in in the plan and whenever something is unclear. Phase 5 check-ins: the proposals (5.0), a first look at the Optimise page (after 5.3), a batch of the user's own images started from the app (after 5.6), the walk-through of the phase review (5.11).
- Nothing is pushed, tagged or merged without asking.
- Cellpose mask quality on the test image is not brought to the user (brief R8).

## Waiting on the user

- **The notebook, not reported on yet** (devlog 4.8, "Not verified"): the calibration over a folder of full-size images, and an OMERO image on the real server. Its time and memory on a full-size image were measured in 5.10.
- **The Mac launcher:** double-click `launchers/bigfish-pypeline.command` in Finder once; say whether the app opens and whether the Terminal window is clear about what to do (devlog 5.9, "Not checked").
- **OMERO in the app on the real server:** log in (also once with a wrong password), one image through the Optimise page with "Save results", a batch of two images started from the app, and the points listed at the end of devlog "5.8 OMERO in the app, first half".
- **OMERO on the real server, on a day with a stable VPN:** rerun `bigfish-pypeline batch ~/bigfish-testdata/phase2/omero/omero_batch.yaml` (images 5806 and 5795, username already set) to see both images finish, the "rejoining" line if the connection drops, and no session key or `WARNING:` lines in the terminal. The rejoining code changed in 3.13 and 3.20; what the server sends for an expired session key could not be checked without it.
- **The Cellpose 4 mask review** on the cultured-cell image in `~/bigfish-testdata/cultured_cells/` (planes 12–30), after task 3.23 and before Phase 8.
- **Manual checks of the Phase 3 review** that the user has not reported on (devlog 3.18 and 3.22): the HTML final QC in a browser, `check` on a settings file with a value out of range and on a folder with a 32-bit image, and the "choices the plan does not settle" in 3.13 to 3.15, 3.20 and 3.21.
- **Manual checks of the Phase 2 review** (devlog 2.8): Cellpose on the test kit, a look at a full-size run folder, and the "choices the spec does not settle" in 2.1, 2.3 and 2.4.
- Optional checks from the Phase 1 review that the user has not reported on: trying `check` and `batch` on the test kit, and reading the "choices the spec does not settle" in devlog 1.2, 1.3, 1.8, 1.9 and 1.10.

## Files outside the repository (this laptop)

| Path | Holds |
|---|---|
| `~/bigfish-testdata/` | The full-size test image; set `BIGFISH_TEST_DATA` to this folder for the `full_image` tests |
| `~/bigfish-testdata/cultured_cells/` | The cultured-cell image for the Cellpose 4 mask review, a substack of planes 12–30, previews, and the scripts that make the substack and the test kit crop |
| `~/bigfish-testdata/reference_v1/` | v1 reference results for the full-size image |
| `~/bigfish-testdata/benchmarks/phase0/` | Phase 0 benchmark scripts and numbers, the pattern for task 2.7 |
| `~/bigfish-testdata/benchmarks/phase2/` | Benchmark scripts, logs and numbers of task 2.7 |
| `~/bigfish-testdata/benchmarks/phase3/` | Benchmark scripts, logs and numbers of task 3.9, and a full-size run folder with every output |
| `~/bigfish-testdata/benchmarks/phase5/` | Scripts, logs and numbers of task 5.10 (the app and the notebook on the full-size image), with the driver that walks through the app in a browser without a window |
| `~/bigfish-testdata/phase3/samples/` | Sample run folders for the user's review, made again on 26 Nov 2026 (devlog 3.18), with the script that makes them |
| `~/bigfish-testdata/phase3/samples_3.14/` | The QC figures changed by task 3.14, drawn from the crop, with the script that makes them |
| `~/bigfish-testdata/phase3/rolling_ball/` | Scripts, logs and tables of the rolling-ball radius comparison (task 3.17), with a copy of the package at commit `25f8270` |
| `~/bigfish-testdata/phase1/` | Full-size runs of Phase 1 and the v1 scripts run in the new env |
| `~/bigfish-testdata/phase2/` | Scripts, tables and logs of the rolling ball comparison (task 2.6) |
| `~/bigfish-testdata/phase2/omero/` | Config and run folder of the real OMERO batch |
| `../bigfish-pypeline-v1` | The v1 code at tag `v1.0`, for comparisons in the main env |
| `~/Documents/Tools/Image-analysis/Segmentation/Cellpose-SAM-AppleM1/cellpose-sam-workbook.ipynb` | The Cellpose-SAM workbook that tasks 2.1–2.3 follow |
| `~/.cellpose/models/cpsam_v2` | The Cellpose model, already downloaded |

## Worth knowing

- Only 8-bit, 12-bit and 16-bit images are read (for a TIFF file, 8, 12 or 16 bits stored per pixel); other pixel types are refused with how to convert them. A TIFF file whose own axes differ from the layout of the run fails (a Fiji hyperstack is always `ZCYX`) (devlog 3.13, 3.20).
- Every image is checked from its header when a run is planned. A run stops before it starts only when no image can be used; an image that cannot be used fails on its own, and `check` lists it (devlog 3.21).
- The final QC shows only the cells of `cells.csv`, and clusters are drawn as outlines (devlog 3.14).
- Cellpose pre-treatment clips after background subtraction, and cluster centres always have decimals (devlog 3.16). Both depart from v1 by the user's decision.
- An executor cut off by a lost connection can be resumed with its context by sending it a message; its edits stay in the working tree.
- Another session may commit to `msp` while executors work (the cultured-cell crop and task 3.23 arrived that way). Read `git log` before rewriting a section of this file or of the plan, and change only the lines that are yours.

- The user reviewed the rolling ball comparison and kept rolling ball as the default for FISH channels (devlog 2.6). It gives about a third more clusters than top-hat on the full-size exon channel, because decomposition places more spots in each bright focus on the rolling ball image.
- OMERO output names leave out a `.tif` or `.tiff` ending (user's decision, devlog): image 5806 gives `5806_20240308_sypN_DAPI_Phal_jim-exon_jim-intron_100x_00001`.
- `bigfish-pypeline batch` does not ask for the OMERO username; it must be in the settings file (`run.input.omero.username`). Only the password is asked for.
- Over the VPN, reading one full-size channel from OMERO took 23 to 50 s, and Cellpose-SAM took about 49 s per full-size image on the Apple GPU.
- To look at the app without opening a browser window: start it with `STREAMLIT_SERVER_HEADLESS=true STREAMLIT_SERVER_PORT=8765 bigfish-pypeline app` from a folder outside the repository, then use `playwright-cli` there (it writes its files into the folder it is run from). Stop the app with Ctrl+C's signal and check that no `streamlit` process is left.
- A running app did not take up a change to `app/page_parts.py` (devlog 5.11, the "Recent" list): stop the app and start it again before looking at a change to the shared parts or to the package.
- To time the app or read its memory on a large image, use the scripts of `~/bigfish-testdata/benchmarks/phase5/` (`run_app_pass.sh`, `drive.py`, `sample_tree.py`; devlog 5.10). An app started in the background by a script does not take Ctrl+C's signal: stop the Streamlit process below it by its number.
- Streamlit keeps the callbacks of a page's widgets, and with them every name of the page run they came from. A page must not hold a large image in a name of its script; the Optimise page's body is a function for this reason (devlog 5.10).
- A test file that uses Streamlit's `AppTest` needs the fixture `keep_main_module` of `tests/test_app.py` (devlog 5.1).
- When stopping an app started for a look, stop that process by its number: the user may have their own `bigfish-pypeline app` open. A running app does not take up a change to `app/page_parts.py`; it has to be started again.
- An app started for a look, and every test, gets a program folder of its own through the environment variable `BIGFISH_PYPELINE_HOME`, so that the user's recent folders and runs in `~/.bigfish-pypeline` are left alone (`program_folder_for_tests` in `tests/conftest.py` does this for the tests).
- `PRODUCT.md` in the repository folder says who the app is for, what it must do and the words it uses. Design reviews of the app read it; `.impeccable/`, where they keep their reports, is not in git.
- To look at the OMERO parts of the app without a server: start the app with a `sitecustomize.py` on `PYTHONPATH` that puts `tests/omero_server.ServerGateway` in place of `omero.gateway.BlitzGateway` (devlog, "5.8 OMERO in the app, second half", "Checked in a browser"). The batch process started from the app inherits it. The file stays outside the repository.
- Do not take a screenshot of the user's screen. Whether a window opens in front is asked of the user.
- The full test suite takes over 5 minutes: run it in the background, so that the user can ask for progress without stopping it.
- `conda run` does not pass typed or piped input: put scripts in files and run those.
- The laptop has 17 GB of memory and often only about 4 GB free. One worker needs about 5 GB for a full-size channel, so full-size runs and benchmarks go one at a time.
- PyTorch 2.14.1 in `bigfish-msp` can use the Apple GPU.
- v1 does not give the same result twice above 2,000 spots, because its reference spot is built from a random sample. The new code fixes the seed, so full-size comparisons with v1 after decomposition are counts within v1's own range (devlog 0.6, 1.14).
- Subpixel positions differ slightly from v1 because of the newer packages, not the new code. The user accepted this; the exact comparison is with `tests/data/reference_v1_new_env/` (devlog 1.5).
- During a batch run the main process sets the thread variables to 1 for the workers. Cellpose on CPU in that process must not be limited by this (plan 2.4).
- Two executors must not work in the same file at once: 2.1 and 2.2 both edit `segmentation.py`, so they were run one after the other.
- Cellpose removes masks larger than a fraction of the image. The user asked for a setting: `segmentation.cellpose.max_size_fraction`, default 0.4 (devlog, "Mask size limit for Cellpose"). It is not in the spec; the notebook (Phase 4) and the app (Phase 5) should offer it with the other Cellpose settings.
- Cellpose 4.2.1.1 loads `cpsam_v2` without an error when given an unknown model name; the package checks the name itself (devlog 2.2).
- Once the main process has rejoined an OMERO session after a drop, nothing keeps the session alive except the reads of the run (devlog, OMERO fix). Keep-alive in the batch process is a Phase 5 point.
- `workers: auto` uses 38 bytes per voxel of one channel for each worker (5.6 GB for a full-size channel), with 2 GB kept free and 3 GB more with Cellpose. With Cellpose on the CPU it leaves 4 cores to Cellpose. With little free memory it runs one worker with a warning. Final figures, agreed by the user (devlog 2.7); checked again in Phase 3 with the QC figures.
