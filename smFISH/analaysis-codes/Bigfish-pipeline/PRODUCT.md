# Product

<!-- impeccable:product-schema 1 -->

## Platform

web

## Users

Biologists in any lab that images RNA by fluorescence in situ hybridisation (smFISH, HCR, RNAscope and similar), most with little coding experience. The Jeff Lee lab at the University of Glasgow is where the tool is made and first used, but outside labs are first-class users, not an afterthought.

The typical user has a folder of 3D multichannel microscopy images (often 100–200 images of 2048 × 2048 × 30, several channels) and wants spot and cluster counts per image, and often per cell. They tune the analysis on one representative image, then run the same settings on the whole set.

## Product Purpose

bigfish-pypeline turns raw RNA-FISH images into spot, cluster and per-cell counts using [Big-FISH](https://github.com/fish-quant/big-fish) for detection and Cellpose for segmentation. It replaces four near-identical notebook variants with one pipeline that the Streamlit app, a notebook and a command-line batch all share.

Success means:

- **No coding needed:** a biologist goes from raw images to a finished batch run without touching code or a terminal beyond launching the app.
- **Trustworthy thresholds:** users can see and justify their spot threshold inside the app (intensity on hover, line profiles, histograms, elbow plots) instead of exporting to ImageJ.
- **Readable outputs:** tables, logs and QC figures are easy to interpret and to match back to each image.
- **Reproducible runs:** the settings behind every run are saved with it and can be repeated, reused on other images, or shared.

## Positioning

Optimise on one image, then hand those exact settings to a batch run in one step ("Send to Batch"), with every choice visible and saved alongside the results. One pipeline covers smFISH, HCR and RNAscope through presets per channel and any number of FISH channels, rather than a separate script per assay.

## Operating Context

- Runs locally on the user's own computer, started from a launcher or `bigfish-pypeline app`; nothing is hosted. Lab laptops (macOS Apple silicon, Windows) and workstations (Windows with an NVIDIA GPU, natively or through WSL2 Ubuntu).
- Installed by downloading the repository and creating a conda environment with Miniforge.
- The app has four pages: **Optimise** (one image, step by step, choosing settings), **Batch** (configure, start, watch and cancel a run), **Results** (read a run folder: summary, per-image QC, downloads) and **Help**.
- Batches run as a separate process and can take a long time; the user may leave and come back, refresh the browser, or check on a run later.
- Images come from local folders or, for Glasgow users on the internal network, from OMERO (macOS and Linux). OMERO passwords are typed only by the user and never stored.
- Users often know ImageJ/Fiji and compare against it.

## Capabilities and Constraints

- Pipeline steps in order: import, image preparation (channel, voxel size, PSF), background subtraction (rolling ball) and LoG filtering, spot detection (manual or automatic threshold), dense-region decomposition, subpixel fitting, clusters, Cellpose segmentation (or pre-made label images), cell assignment, outputs and QC.
- Assay type per channel: smFISH turns decomposition and clusters on; amplified FISH (HCR, RNAscope) turns them off.
- Each run folder holds tables, QC images, a log, progress and the full run config (`run_config.yaml`).
- Terminology users see: "threshold", "spots", "clusters", "MIP", "channel", "preset", "run", "run folder", "Send to Batch". British English throughout.
- Large images are shown downsampled for display only; results always use full resolution.

## Brand Commitments

- Name: **bigfish-pypeline** (command `bigfish-pypeline`).
- Voice: plain, lean British English written for biologists; no software-engineering jargon; link out to good external resources where helpful.
- The app shares its look with the lab's sibling tool smFISHProbeDesign.

## Evidence on Hand

- Test images: a cultured-cell crop and a full-size 4-channel image (`BIGFISH_TEST_DATA`, kept outside git).
- Reference runs of the v1 scripts for comparison, and the development record in `docs/modularisation-streamlit-project/msp-devlog.md`.
- Screenshots for the guide go in `www/screenshots/`.
- No testimonials, publications, user counts or benchmarks against other tools exist; do not invent them.

## Product Principles

1. **Show the evidence for every choice.** A setting that affects counts is shown next to the picture or plot that justifies it.
2. **One path from one image to many.** What is tuned in Optimise is exactly what Batch runs; nothing is retyped.
3. **Every result can be traced and repeated.** Outputs always carry the settings, log and QC that produced them.
4. **Plain words over code.** A biologist with no coding background should never need to read a traceback or edit a file to finish a run.
5. **Never lose work quietly.** Long runs survive a browser refresh, cancel cleanly, and report failures per image in plain language.
