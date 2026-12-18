# Design critique of the app: triage (2 Dec 2026)

A design critique of the four pages of the app (Optimise, Batch, Results, Help) gave 52 findings, numbered F1 to F53 (there is no F42), and a score of 24 out of 40. The critique itself is kept locally in `.impeccable/critique/2026-12-02T11-49-21Z__app.md`, which is not in git. This file records what was done with each finding.

Each finding was checked against the code before any fix. Most were true, but the severities were high: none of the three marked P1 (F1, F2, F3) stops a user. Severities below are the triage's.

The fixes are described in `msp-devlog.md`, under "Design critique of the app: triage and first fixes".

## Fixed

| ID | Finding | What changed |
|---|---|---|
| F3 | Batch: the folder for the results is empty by default and the destination is only in the closed "Run plan". | A line above Start gives the number of images and the folder in which the run folder is made. |
| F4 | Batch: one click on Cancel stops the run and loses the images in progress. | "Cancel batch" first asks, saying what is kept and what is lost, with "Cancel the batch" and "Keep running". |
| F5, F45 | Batch live view: no time so far or time left; the state is shown twice. | "Time so far" with an estimate of the time left once one image has finished, and "Time taken" after the run. The State card is gone; the badge gives the state. |
| F6 | Batch: a green "Ready" badge beside an amber memory warning, with the memory text three times. | One status for the checks: green "Ready to start", or orange "Ready, but may be slow" / "Ready, but memory may run short" with one plain sentence. The numbers sit under "Why this number?". |
| F7 | Batch: "Workers", "worker(s)", "room for 0". | "Workers" is "Images at once" on the page; "room for 0" is "not enough memory available for one at the moment". |
| F10 | Optimise: the cell channel is a number box, the FISH channel a dropdown. | "Channel that shows cells" is a dropdown with the same labels as the FISH channel. |
| F15 | Results: the overview and the image inspector label the same columns differently. | The table in the image inspector has the column labels of the overview. |
| F17 | Results: "Finished. The run finished: 1 image(s) processed." | The state is said once (badge, then the message alone). Real plurals in place of "image(s)", "worker(s)", "channel(s)" on the pages, in the log and in the run messages. |
| F19 | Optimise and Batch: a folder of `.tiff` files looks empty when the ending chosen is `.tif`, with no explanation. | When no image matches, the message says when the folder holds images with the other ending or images that the filter leaves out. |
| F23 | Optimise: the line profile does not show the threshold. | The line profile shows the threshold in use as a dashed line with its value; it follows the manual slider. |
| F27 | "FISH channels in the settings: 2." can be read as a count or as a channel number. | "1 FISH channel in the settings: channel 2." |
| F30 | Recent folders mix image and run folders, show only the last folder name and leave out typed paths. | Recent folders are kept by kind (images, results, run folders, settings, labels), typed folders are remembered, and the buttons show the path from the home folder. |
| F31, F53 | Captions and selected options have a contrast of about 3.4:1 and 3.6:1. | Captions, selected options, link-style buttons on hover and accent badges have a contrast of at least 4.5:1 in both themes (captions 3.4 → 5.5:1 in the light theme). |
| F35 | Help: wording such as "environment diagnostics" and "context-aware sidebar"; file names without a description. | Plain introduction and quick-start cards, and a table of what each file in a run folder holds. |
| F12 | Segmented controls serve both as view switches and as options on the Batch page. | The view switches of Batch and Results are as wide as their labels and sit on the left; option controls still fill their column. (Second pass.) |
| F32 | The blue information boxes do not match the palette. | Notes, confirmations and warnings take the slate, teal and amber of the chart colours, in both themes. (Second pass.) |

Found while fixing, and fixed: the selected step of the Optimise step bar had a contrast of 3.96:1 in the dark theme; its fill is a little darker now (5.2:1 dark, 5.9:1 light).

Found while fixing, and left:

- Help's version table reads "Code version (git commit) … (with changes not yet committed)".
- Three log lines about Cellpose still say "cell(s)" and "thread(s)".
- The memory check before a run may be too cautious straight after "Send to Batch", because Optimise lets go of its memory only at Start. Not confirmed.

## Second pass: layout and motion

A second pass looked at what makes the pages look machine-made, and at motion that helps a user follow the steps. It is described in `msp-devlog.md`, under "Layout and motion of the app".

- Rows of boxed figures are one line of figures above the picture or table they describe.
- A note that stood alone in a box has no box; section headings have no icon.
- The step bar of Optimise ticks the steps whose results match the settings shown.
- A change of step or view, and a result that has just arrived, are each shown by one short animation.

## Decided not to fix

| ID | Finding | Reason |
|---|---|---|
| F1 (plane count) | Batch: images with different numbers of planes pass the checks without a warning. | Images of one experiment often have different numbers of planes, and counts stay correct. A warning would be a false alarm. The pixel-size part is under "Left for later". |
| F8 | Optimise step 1: "Quick run with defaults" is the filled button, "Go to Spots" is plain. | A choice of the interim UI plan: it takes a first-time user straight to spots. The buttons shown twice on step 1 are already on the devlog's later list. |
| F9 | Channels are counted from 0. | Settings files, the command line and the output tables count channels from 0. Counting from 1 in the app alone would make it disagree with its own files. Channel names are shown when the file gives them. |
| F11 | Optimise: the controls of step 1 are in the main area, those of steps 2–5 in the sidebar. | A choice of the interim UI plan: the sidebar keeps the main area free once there are pictures to look at. |
| F13 | The top navigation shifts sideways between pages. | Only Optimise has a sidebar, and this is how Streamlit lays out the top bar. An empty sidebar on the other pages would cost more than the shift. |
| F14 (column names) | The spots, clusters and cells previews show raw column names. | They are the column names of the CSV files that users open in R or Excel. Blanks for −1 and None are under "Left for later". |
| F16 | Results: "No run has been started from this app yet" stays after a run folder is loaded. | The sentence is accurate: it shows only when the app has started no run, and says nothing about the folder loaded. |
| F34 | Help has no glossary or troubleshooting. | These belong in the guide written in Phase 6, which Help links to. |
| F36 | The layout box says "ZCYX". | It reads "ZCYX (11 planes, 3 channels)" with a help line that explains the letters, and settings files use the same letters. |
| F37 ("mps") | The Cellpose device is given as "mps". | It already reads "Apple graphics (mps)". |
| F38 (labels) | "Flow threshold" and "Cell probability" are jargon. | They are Cellpose's own terms, which users need when they read the Cellpose documentation. A link to that documentation is under "Left for later". |

## Left for later

Fair, but not cheap or not part of this pass.

| ID | Triage | Finding and note |
|---|---|---|
| F1 (pixel size) | P2 | Pixel sizes are compared with the settings for each image during the run; the same check could be made before the run starts. |
| F2 | P1–P2 | A browser refresh empties the Optimise page and the settings sent to Batch. Saving a draft and offering to restore it is a new feature, for the user to decide. Batches themselves survive a refresh. |
| F14 (blanks) | P3 | −1 and None in the tables could be shown as blanks. |
| F20 | P3 | "Folder not found" gives no next step. |
| F21 | P3 | When a batch does not start, the command output is shown without a plain sentence above it. |
| F25 | P3 | The spot radius is three numbers without z, y, x. |
| F28 | P2 | "Save & batch" has two filled buttons. |
| F29 | P3 | "my_run" is filled in as the run name. |
| F37 (label) | P3 | "Predicted cell pose" on the Cellpose figure is not explained. |
| F38 (link) | P3 | No link to the Cellpose documentation beside the Cellpose settings. |
| F39, F40 | P3 | "Fewest spots" is unclear; labels wrap in the sidebar. |
| F41 | P3 | Ex and Em on step 1 have no help. |
| F43 | P3 | The empty Live view names "Configure & start" without a button to go there. |
| F47 | Idea | Outcome cards and a per-image outlier chart on Results: a new feature, for the user to decide. |
| F48 | P2 | "Save results" on Optimise does not say where the results go. |
| F49 | P3 | The tables of steps 3 and 4 show only the first five rows. |
| F50 | P3 | No keyboard shortcut to run a step. |
| F52 | P3 | Section headings skip a level. |

## Not checked

These need the app running with data and were not verified.

| ID | Finding |
|---|---|
| F18 | Results: the rise from "Detected" to "Spots" is not explained, and the labels differ from Optimise. |
| F22 | QC figures: small text, default colours, jargon labels. |
| F24 | Optimise: the text under the spot cards repeats the cards. |
| F26 | The elbow plot overflows in the Results inspector and is half width in Optimise. |
| F33 | Step 4: the earlier panel and "Next" stay visible while Cellpose runs. |
| F44 | Dates are written in two formats. |
| F46 | Results: the Recent popover stays open after a choice. |
| F51 | Icon names are read aloud by screen readers. |

The findings under "Left for later" and "Not checked" were gone through at the phase review on 3 Dec 2026: `msp-devlog.md`, entry 5.11, says for each one whether it was fixed or why not.

## How the fixes were checked

The tests of the changed code pass (1,284 tests, without the full-size image). In the running app, with the two test images: F3, F4, F6, F7, F10, F15, F17, F19 (Optimise), F23, F27, F31, F35 and "Time taken" of F5. The estimate of the time left (the run took 19 s) and the labels of the recent-folder buttons are covered by tests only.
