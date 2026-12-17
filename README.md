# T1D_Spatial: MAPS-T1D COMET image analysis

Code for the analysis of **Lunaphore COMET** multiplexed immunofluorescence images of human pancreas, from donors with type 1 diabetes (T1D) and non-diabetic controls (project MAPS-T1D).

The pipeline is a series of numbered Jupyter notebooks. Each notebook reads the results of the one before and writes its own results. This repository holds **code only**: no images, no donor data and no results (see [Data](#data)).

## Contents

- [Study and data](#study-and-data)
- [Repository and folder layout](#repository-and-folder-layout)
- [How to run a notebook](#how-to-run-a-notebook)
- [The pipeline at a glance](#the-pipeline-at-a-glance)
- [Notebooks done (01–04)](#notebooks-done-0104)
- [Decisions that the next notebooks follow](#decisions-that-the-next-notebooks-follow)
- [Next notebooks (05–08)](#next-notebooks-0508)
- [Environment](#environment)
- [Data](#data)

## Study and data

| | |
|---|---|
| Samples | 17 pancreas sections, one per donor |
| Design | child (< 7 years) vs adult (> 20 years) × T1D vs control: 4 child T1D, 5 child control, 4 adult T1D, 4 adult control |
| Imaging | Lunaphore COMET, sequential immunofluorescence: stain, image, elute, repeat |
| Channels | 36 per slide: DAPI, 4 autofluorescence images (cycle 1, before any antibody) and 31 markers in staining cycles 2–18 |
| Images | OME-TIFF, uint16, 0.28 µm per pixel, about 47,500 × 47,400 pixels (about 13 × 13 mm), 8 pyramid levels |
| Staining runs | 5 runs of up to 4 slides (run 5: one slide). The run is a technical batch and is a covariate in every analysis |

**Marker panel** (two markers per cycle, one per filter):

| Cycle | TRITC | Cy5 |
|---|---|---|
| 1 | autofluorescence | autofluorescence |
| 2 | FOXP3 | CD4 |
| 3 | CD8 | CD3 |
| 4 | CD56 | CD163 |
| 5 | HLA-DR | MPO |
| 6 | CD21 | NGFR |
| 7 | CD20 | CD66b |
| 8 | CD31 | Glucagon |
| 9 | CD206 | – |
| 10 | – | – |
| 11 | CD68 | Synaptophysin |
| 12 | Podoplanin | Amylase2A |
| 13 | aSMA | TH |
| 14 | KI67 | ChromograninA |
| 15 | Somatostatin | CK19 |
| 16 | LYVE1 | CD11c |
| 17 | PP | CollagenIV |
| 18 | MECA79 | – |

Cycle 1 also holds DAPI and the FITC and Cy7 autofluorescence images. Cycle 10 has a single marker, Insulin, in the FITC filter.

## Repository and folder layout

The notebooks expect this repository to be the `code/` folder of the project root `~/T1D_Spatial/`:

```
~/T1D_Spatial/
├── code/                       ← this repository: notebooks + comet_utils.py
├── metadata/comet_sample_sheet.csv     donor and slide table (not in the repository)
├── Comet/Raw_files/<slide folder>/     raw OME-TIFFs (not in the repository)
├── config/                     written by 01 (channels.csv, slides.csv) and 02
├── results/<notebook>/         tables, masks and figures of each notebook
└── processed/spatialdata/      one SpatialData zarr store per slide (written by 04)
```

- `comet_utils.py` holds the shared helpers: paths, the channel and slide tables, the `Slide` reader for the OME-TIFF pyramids, the tissue mask, and the background-fit functions used by 02.
- The root can be moved with the environment variable `T1D_ROOT` (used for tests on synthetic data).
- Only notebooks that are part of the final pipeline get a number. One-off checks are not numbered.

To set up a new machine:

```bash
mkdir -p ~/T1D_Spatial
git clone https://github.com/mehdiz98/T1D_Spatial.git ~/T1D_Spatial/code
```

## How to run a notebook

1. Activate the environment: `conda activate maps_t1d` (the notebooks use the Jupyter kernel `maps_t1d`).
2. Every notebook has a `RUN_ALL` switch in its parameter cell:
   - `RUN_ALL = False`: a few test slides; results get the suffix `_TEST`. Always run this first and check the output.
   - `RUN_ALL = True`: all 17 slides.
3. Long runs go in `tmux`, so they continue when the connection closes:

```bash
tmux new -s nb04
conda activate maps_t1d
cd ~/T1D_Spatial/code
jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=-1 04_build_spatialdata.ipynb
# leave tmux: Ctrl+b, then d      come back: tmux attach -t nb04
```

Notebooks 03 and 04 skip slides that are already finished, so a stopped run can simply be started again.

## The pipeline at a glance

| # | Notebook | Status | What it does |
|---|---|---|---|
| 01 | `01_setup` | done, all 17 slides | Channel table, slide table, TIFF header checks, imaging settings |
| 02 | `02_background_model` | done, all 17 slides | Autofluorescence (AF) alignment and AF level; pixel-level AF fit (for QC only) |
| 03 | `03_image_qc` | done, all 17 slides (v2.7) | Artefact masks per block and cycle, carry-over, signal checks, staining-run effects, marker usability |
| 04 | `04_build_spatialdata` | v1.1; test slide converted and checked | One SpatialData zarr store per slide: raw images, QC masks, metadata |
| 05 | segmentation | planned | Nuclei and whole cells with Cellpose-SAM (through Harpy) |
| 06 | features | planned | Per-cell marker and AF intensities, shape, per-cycle quality flags |
| 07 | cell background and marker QC | planned | Per-cell background correction, carry-over removal, non-specific signal filter |
| 08+ | phenotyping and spatial analysis | planned | Cell types, islet composition, immune cells, neighbourhoods, group comparisons |

Note: the header tables of notebooks 01 and 02 still show an older numbering (from before image QC became 03). The table above is the current one.

## Notebooks done (01–04)

### 01 · Setup

Reads only file headers, never pixels (about 1 minute).

- Defines the **channel table**: the 36 channels with marker name, fluorophore, staining cycle, the matching AF channel and quality notes.
- Links the sample sheet to the 17 TIFF files.
- Checks every header: 36 channels, uint16, 0.28 µm per pixel, channel names. Four slides were exported with generic names (`TRITC_Cycle_001`); they are checked by fluorophore and cycle.
- Reads LED current and exposure per channel. All marker cycles use the same settings as the AF cycle of the same filter.
- **Output:** `config/channels.csv`, `config/slides.csv` (read by every later notebook).
- **Result:** all 17 slides pass.

### 02 · Background model

Each marker image holds the antibody signal plus tissue autofluorescence. Cycle 1 imaged the AF alone. About 3.5 minutes per slide.

- **Alignment check:** AF-to-marker offset per staining cycle in tissue windows (phase correlation). Result: alignment is fine; the largest offset is 4 px (1.1 µm) on one slide. No registration between cycles is needed.
- **AF level per slide and filter.** AF is similar on all slides except one (Cy5 about 2.5 × higher).
- **Pixel-level fit** `marker ≈ α · AF + β` on the background floor (10th percentile per AF bin, Theil–Sen line). Result: α is poorly identified (169 of 527 fits at the bound).
- **Decision:** no background subtraction is applied to the images. Background is corrected per cell in 07. 02 is used for QC and display only.
- **Output:** `results/02_background_model/`, `config/background_params.csv`.

### 03 · Image QC

Measures the quality of the raw images. The unit is a **block** of 512 × 512 full-resolution pixels (143 µm); every flag is per block and, where it applies, per staining cycle.

- **Part A** (reads the images, about 8 minutes per slide): tissue mask, not-imaged areas, **glow** (cycle 1), **haze**, **blur**, **tissue loss** and **debris**; saves the block masks and a sample of 2 million tissue pixels with all 36 values.
- **Part B** (from the saved samples, about 25 seconds per slide):
  - **objects** that arrive during the run (bubbles, veils, debris): positive in both filters of a cycle, and "persistent" when present in ≥ 3 consecutive cycles;
  - **antibody carry-over** from one cycle into the next image of the same filter;
  - **non-specific signal**: pixels bright in many unrelated images;
  - **islet signal** of the endocrine markers.
- **Part C** (slide level): staining runs, stainer slots, marker usability per slide, slide recommendations, and one islet panel per slide for each endocrine marker.
- **Output:** `results/03_image_qc/masks/<slide>_qc_blocks.npz` and `<slide>_objects.npz` (used by 04), `samples/`, `report/` (including `marker_usability.csv` and `slide_recommendations.csv`), `figures/`.

### 04 · Build SpatialData

Copies every slide from its OME-TIFF into one **SpatialData** zarr store, `processed/spatialdata/<slide>.zarr`. Segmentation (05), features (06) and all later steps read and write this store.

| Element | Content |
|---|---|
| `raw` | all 36 channels, **unchanged** uint16 values, pieces of 1 × 2048 × 2048, lossless compression, 6 pyramid levels (full resolution, then 2× to 32× smaller for viewing) |
| `qc_blocks` | 03's flags as a small image, one channel per flag, with a scale transformation of 512 so each block lands on the area it describes. `exclude_c01` … `exclude_c18` = the blocks to leave out for the markers of that cycle |
| attributes | donor and slide metadata, the channel table, 03's usability labels, versions and settings |

- **Coordinates:** the system `global` is the full-resolution pixel grid of the TIFF (origin at the top-left corner).
- **Checks:** a smoke test on a crop; after each slide, 36 windows plus the corners and a piece border must be identical to the TIFF (`max_abs_diff = 0`); the QC element must equal 03's masks; every pyramid level must be the exact 2 × 2 average of the level above it.
- A slide is written as `<slide>.partial.zarr` and renamed only after it passes. Finished slides are skipped on a rerun.
- **Test slide:** all checks passed; 162 GB of raw data became 96 GB on disk in 24 minutes. Expected for all 17 slides: about 1.6 TB.
- **Output:** the stores, `results/04_build_spatialdata/manifest.csv` (one row per slide with all checks), `attrs/<slide>.json`, `figures/overview_stores.png`.

Opening a store in a later notebook:

```python
import spatialdata as sd
import comet_utils as cu
sdata = sd.read_zarr(cu.PROCESSED_DIR / "spatialdata" / f"{slide}.zarr")
img = sdata.images["raw"]["scale0"]["image"]          # (c, y, x), lazy: nothing is read yet
insulin = img.sel(c="Insulin")[y0:y1, x0:x1].values    # reads only the pieces of this window
bad_c10 = sdata.images["qc_blocks"].sel(c="exclude_c10").values   # blocks to leave out for cycle-10 markers
meta = sdata.attrs["comet"]                             # donor, group, run, channels, 03 labels
```

Measure on `scale0` only. A cell at full-resolution position (y, x) lies in block (y // 512, x // 512). 03 made blocks only where a whole block fits, so the last few hundred pixel rows and columns of a slide have no block: cells there have no QC flags and are marked "not checked".

## Decisions that the next notebooks follow

These come from 02 and 03 and are fixed unless the imaging platform changes something.

- **All 17 slides are kept.** Artefacts cover 0.45–8.6 % of the tissue per slide (median 2.2 %) and are masked per block and per cycle.
- **Staining runs 1–2 differ from runs 3–5 for technical reasons:**
  - Glucagon failed on all 8 slides of runs 1–2 (0.2–1.8 % islet signal against 29–97 % in runs 3–5);
  - the artefact area is about 3 × higher in runs 1–2.
  - CD31, in the same cycle as Glucagon, works on all slides.
- **Glucagon:** the platform is staining Glucagon again on the run 1–2 slides. If they are made on the same sections, the new images will be registered to the original slide (new DAPI to cycle-1 DAPI) and added as a separate image element of the store. Until then, and as a cross-check, alpha cells are defined by exclusion: Synaptophysin-positive, Insulin-, Somatostatin- and PP-negative.
- **Marker use:**
  - Synaptophysin is the pan-endocrine marker; Chromogranin A is secondary.
  - Insulin and Amylase are not used on one slide where they are unreliable.
  - Amylase is never used inside islets.
- **Synaptophysin → Amylase carry-over** of 5–8 % in every run: subtracted per cell in 07.
- **Non-specific TRITC spots:** cells bright in many unrelated TRITC images are filtered in 07.
- **No background subtraction in the images.** Correction happens per cell in 07.
- **Statistics:** staining run is a covariate in every model; every group result is repeated leaving out one run at a time.

## Next notebooks (05–08)

### 05 · Segmentation

Cellpose-SAM through **Harpy**, on the SpatialData stores, on GPUs.

- **Rule:** the segmentation input must not depend on the staining run. Marker quality differs between runs, so outlines drawn from such markers would make every per-cell value differ by run for a technical reason.
- **Nuclei:** from DAPI only.
- **Whole cells:** the panel has no general membrane marker, so four variants are compared on test crops:
  1. nuclei grown by a fixed distance;
  2. DAPI + autofluorescence (imaged before any antibody, the same on every slide);
  3. DAPI + a "cell body" image built from markers that work on all 17 slides;
  4. all three together.
  The simplest variant that is not clearly worse is chosen.
- **Settings to set explicitly:** the Cellpose model (`cpsam_v2`, with `cpsam` for comparison) and the cell diameter, because Harpy's defaults do not fit Cellpose 4. Normalisation uses fixed values per slide and channel, not per piece.
- **Test run:** 6 slides covering all 5 staining runs, 5 crops each (islet, acinar tissue, duct, immune-rich area, vessel). Checks that need no hand annotation:
  - cell density and size;
  - nuclei per cell;
  - **negative-marker purity** (for example Insulin signal in CD3+ cells);
  - agreement along piece borders;
  - time per piece.
- **Full run:** labels `nuclei` and `cells` written into each slide's store; a manifest per slide.

### 06 · Features

- Per cell: mean raw intensity of every marker and every AF channel in the **nucleus**, the **whole cell** and the **cytoplasm**; nuclear markers (FOXP3, KI67) read in the nucleus.
- Shape and position.
- A quality flag per cell and marker from `exclude_cNN` of the marker's cycle; cells outside the block grid are "not checked".
- Glucagon from the restained images, once they are registered.

### 07 · Cell-level background and marker QC

- Background per slide and marker from marker-negative reference cells, with the cell's own AF as a covariate.
- Subtraction of the Synaptophysin → Amylase carry-over (factor per slide, estimated on unsaturated pixels).
- Filter for cells that are bright in many unrelated TRITC images (non-specific spots).
- Check that the background in negative cells does not differ by age group or staining run.

### 08+ · Phenotyping and spatial analysis

- Cell types: endocrine (beta, alpha, delta, PP), acinar, ductal, endothelial and stromal cells, and immune cells (T, B and NK cells, macrophages, dendritic cells, neutrophils).
- Islet composition, immune cells in and around islets, neutrophil–islet contacts, tertiary lymphoid structures, and spatial neighbourhoods.
- Group comparisons (child vs adult, T1D vs control) with the staining run as a covariate and leave-one-run-out checks. Results that depend on run 4, which holds 3 of the 4 child T1D slides, are reported as such.

### Planned additions

- **Glucagon restain:** registration of the new acquisitions to the original slides (after 04/05).
- **Pilot slides (possible):** two more donors stained with an earlier panel, as their own batch. The pipeline would then read the channel table per panel instead of assuming 36 channels.

## Environment

Conda environment `maps_t1d`, Python 3.12. Versions used (December 2026):

| Package | Version | Used in |
|---|---|---|
| spatialdata | 0.8.0 | 04– |
| zarr | 3.4.1 | 02– |
| dask | 2026.8.0 | 04– |
| xarray | 2026.9.0 | 04– |
| tifffile | 2026.10.15 | all |
| numpy | 2.4.6 | all |
| harpy-analysis | 0.5.2 | 05– |
| cellpose | 4.2.1.1 | 05– |

Also used: pandas, scipy, scikit-image, matplotlib.

## Data

- The images and the donor data come from the **nPOD** programme and are used under its data agreement. They are not part of this repository and must not be committed.
- `.gitignore` blocks images, zarr stores, tables, figures and the project data folders.
- The notebooks here are stored **without outputs**, because executed notebooks contain donor tables and tissue images. Executed copies are kept outside the repository.
