# MS REX — Multispectral Road EXtraction

Unsupervised and weakly supervised road extraction from WorldView-3 8-band pan-sharpened
multispectral (PS-MS) tiles of the SpaceNet 3 Paris dataset (AOI_3_Paris), implemented in MATLAB
with classical image processing: spectral indices, linear discriminants, k-means clustering,
mathematical morphology and the Hough transform.

The project follows a strict development / test protocol: every method and parameter is chosen
on 50 development tiles, and the final configuration is evaluated **once** on the 148 held-out
test tiles.

## Main results (test set, 148 tiles)

Each cue is evaluated at the operating point calibrated on the development tiles, without
post-processing. Mean over tiles ± standard error (from [results/tables/tab_main.tex](results/tables/tab_main.tex)).

| Cue | rF1 | rPrec | rRec | Completeness | Correctness | Quality |
|---|---|---|---|---|---|---|
| −REI | 0.427 ± 0.018 | 0.351 | 0.750 | 0.675 | 0.247 | 0.188 ± 0.011 |
| −NDVI | 0.418 ± 0.016 | 0.319 | 0.781 | 0.695 | 0.221 | 0.179 ± 0.011 |
| Fisher (global) | 0.405 ± 0.017 | 0.324 | 0.798 | 0.707 | 0.206 | 0.156 ± 0.011 |
| **k-means K=16** | **0.472 ± 0.021** | 0.481 | 0.641 | 0.514 | 0.393 | **0.243 ± 0.014** |

- k-means on the globally normalized log-bands is the only cue that beats −NDVI significantly:
  paired ΔrF1 = +0.054 ± 0.016 (106/148 tiles improve), ΔQuality = +0.064 ± 0.014.
- −REI is equivalent to −NDVI; the Fisher discriminant is slightly worse.
- None of the post-processing steps (directional morphology, Hough lines, Hough hybrid) improves
  the relaxed F1 score on the test set ([results/tables/tab_post.tex](results/tables/tab_post.tex)).

## Repository structure

```
ms-rex/
├── startup.m                 Adds src/ and scripts/ to the MATLAB path
├── ms-rex.prj                MATLAB project file (resources/project/ holds its metadata)
├── config/
│   └── attribute_mapping.yaml   Meaning of the SpaceNet 3 road attribute codes
├── data/                     SpaceNet 3 Paris dataset (not versioned, see "Dataset")
├── src/                      Reusable functions
│   ├── metrics/              Features, discriminants and evaluation metrics
│   ├── tiles/                Tile loading, ground truth and mask processing
│   └── utils/                Configuration and generic helpers
├── scripts/
│   ├── data/                 Dataset exploration, audit and dev/test split
│   ├── development/          Development stages (development tiles only)
│   └── final/                Final pipeline, test evaluation, figures and tables
└── results/                  Saved results (.mat), figures and LaTeX tables
    ├── manifest.yaml         Description of every .mat file and of its variables
    ├── figures/
    └── tables/
```

### `src/` functions

| Folder | Function | Purpose |
|---|---|---|
| `utils` | `config` | Project paths and global parameters (`tolerance`, `laneWidth`, `minValidPixels`) |
| | `pixel_size` | Pixel size in meters from the spatial referencing object |
| | `read_geojson` | Road segments and attributes from a SpaceNet GeoJSON file |
| | `assign_clusters` | Nearest-centroid labels, computed in blocks |
| `tiles` | `load_tile` | PS-MS tile, valid-pixel mask, ground truth and centerline |
| | `generate_ground_truth` | Road surface mask (lane-based width) and centerline mask from vector roads |
| | `draw_lines` | Rasterization of line segments |
| | `clean_mask` | Small-component removal, white top-hat, directional closing / opening |
| | `shape_filter` | Connected-component filtering by skeleton length, width and elongation |
| | `hough_lines_mask` | Straight segments detected on the skeleton with the Hough transform |
| | `kmeans_mask` | Final k-means road mask (top-ranked clusters + minimum area) |
| `metrics` | `compute_indices` | Spectral indices (NDVI, REI, …) |
| | `fisher_score`, `fisher_weights` | Fisher linear discriminant on log(A+1) bands |
| | `auc_score` | Rank-based ROC-AUC of a scalar feature |
| | `pixel_metrics` | Pixel-level precision, recall, F1, IoU |
| | `relaxed_metrics` | Relaxed precision / recall / F1 with a distance tolerance |
| | `centerline_metrics` | Completeness, correctness and quality on skeletons |
| | `component_stats` | Statistics of the connected components of a mask |

## Requirements

- MATLAB (developed with R2026b)
- Image Processing Toolbox
- Mapping Toolbox (`readgeoraster`)
- Statistics and Machine Learning Toolbox (`kmeans`, `quantile`, `corr`)

## Dataset

Download the SpaceNet 3 *AOI_3_Paris* training data and place it in `data/` with this layout
(only `PS-MS` and `geojson_roads` are used by the pipeline):

```
data/
├── PS-MS/            SN3_roads_train_AOI_3_Paris_PS-MS_img*.tif   (310 tiles, 8 bands)
├── geojson_roads/    SN3_roads_train_AOI_3_Paris_geojson_roads_img*.geojson
├── MS/  PAN/  PS-RGB/
```

All paths are derived from the project root in [src/utils/config.m](src/utils/config.m), so the
repository can be cloned anywhere.

## How to run

Open MATLAB in the repository root (or open `ms-rex.prj`) and run `startup` once per session.
Every script starts with `clear; close all; clc; c = config();` and reads / writes its files in
`results/`. The scripts must be run in the order below, because each one loads the outputs of
the previous ones; the `results/` folder already contains all outputs, so any step can also be
rerun on its own.

### 1. Data preparation — `scripts/data/`

| Script | Output | Description |
|---|---|---|
| `explore_dataset.m` | — | Inspects the dataset folders and the first tile |
| `test_ground_truth.m` | — | Visual check of the ground truth generation on a few tiles |
| `scan_dataset.m` | `scan_results.mat` | Valid-pixel percentage, number of segments and road attributes of every tile |
| `make_split.m` | `split.mat` | Usable tiles (ground truth and ≥ 95 % valid pixels) split with `rng(42)` into 50 development and 148 test tiles, plus negative (road-free) tiles |

### 2. Development stages — `scripts/development/`

All these scripts use the development tiles (`devIds`) only.

| Script | Output | Description |
|---|---|---|
| `show_indices.m` | — | Displays an RGB composite and the spectral indices of one tile |
| `rank_band_pairs.m` | `band_ranking.mat` | ROC-AUC of the 28 normalized band differences and 5 indices |
| `compute_baseline_threshold.m` | `baseline_results.mat` | Single global threshold on −NDVI, ND(R,N2) and −REI, no post-processing |
| `stage2_search.m` | `stage2_results.mat` | NDVI threshold + directional closing / opening grid search |
| `stage3_search.m` | `stage3_results.mat` | NDVI threshold + white top-hat + directional opening grid search |
| `stage3_features.m` | `stage3_features.mat` | −NDVI vs ND(R,N2) vs −REI at equal fractions of predicted pixels |
| `stage4_shape.m` | `stage4_results.mat` | Shape filtering of connected components |
| `stage5_hough.m` | `stage5_results.mat` | Hough lines alone and as a constraint on the mask (hybrid) |
| `rank_ridge.m` | `ridge_ranking.mat` | Ridge (FIBERMETRIC) features: negligible separability, discarded |
| `rank_lda.m` | `fisher_w.mat` | Fisher discriminant weights on 25 training tiles |
| `stage6_fisher.m` | `stage6_results.mat` | Fisher score vs −NDVI, with and without morphology |
| `stage6_curves.m` | `stage6_curves.mat` | Relaxed precision-recall curves of −NDVI and the Fisher score |
| `kmeans_cue.m` | `kmeans_cue_results.mat` | −NDVI vs Fisher (per-tile / global) vs k-means (K = 6, 10, 16) |

### 3. Final pipeline — `scripts/final/`

| Script | Output | Description |
|---|---|---|
| `final_dev.m` | `final_dev_results.mat` | Refinement of k-means K=16 (number of clusters, post-processing) on the development evaluation tiles |
| `final_test.m` | `final_test_results.mat` | Trains the cues on the 50 development tiles, calibrates their operating points on development tiles only, evaluates them once on the 148 test tiles |
| `error_analysis.m` | `error_analysis_results.mat` | Correlation of the scores with tile descriptors, tercile strata, best / median / worst tiles, pixel-level error profile |
| `make_figures.m` | `results/figures/*.pdf, *.png` | Figures of the report |
| `export_latex_tables.m` | `results/tables/*.tex` | LaTeX (booktabs) tables generated from `final_test_results.mat` |

`final_test.m`, `error_analysis.m` and `make_figures.m` have parameters for a quick run
(`calibrationStep`, `nTest`, `subsetStep`) documented next to their definitions.

## Evaluation

- **Ground truth**: the road surface is obtained by buffering the SpaceNet centerlines with a
  width proportional to the number of lanes (`laneWidth` = 3 m); the centerline is used for the
  topological metrics.
- **Relaxed metrics** (rPrecision, rRecall, rF1): a predicted pixel is correct if it lies within
  `tolerance` = 3 m of the road surface, and a road pixel is found if a prediction lies within
  the same distance.
- **Centerline metrics**: completeness, correctness and quality of the skeleton of the
  prediction against the reference centerline, with the same tolerance (branches shorter than
  20 pixels are pruned).
- **Pixel metrics**: F1 and IoU (baseline only).
- Thresholded cues are compared at **equal fractions of predicted pixels**, so that the
  comparison does not depend on the scale of each feature. All comparisons between cues are
  **paired per tile** and reported as mean difference ± standard error with the number of tiles
  that improve.

## Results files

[results/manifest.yaml](results/manifest.yaml) documents every `.mat` file in `results/`: the
script that generates it, the parameters used and the type, size and meaning of every saved
variable (including table columns and struct fields).