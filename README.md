# histoalign

Automatic, sub-micron alignment of a same-section H&E to the Xenium DAPI image, with an accuracy check in microns that needs no hand-placed landmarks.

On 33 public 10x Xenium sections (15 tissues, human and mouse), histoalign's alignment is closer to the H&E than the one 10x ships on all 33: median nucleus offset **0.26 µm** against 0.63 µm. On the 14 of those sections that also appear in PHARAOH's published benchmark, it is closer than PHARAOH on 13 (0.25 µm against 0.36 µm). Details in [Benchmarks](#benchmarks).

> Status: alpha (0.1.0.dev0). The code is the original `register_he_xenium.py` split into a package; a test checks that it reproduces the script's outputs exactly.

## How it works

1. **global**: low-resolution hematoxylin (colour deconvolution) vs log-scaled DAPI at ~4 µm/px. SIFT + RANSAC, trying the H&E as-is and mirrored; any rotation angle is fitted. Tissue is split into regions: a grid of blocks for one section, or one region per piece for a TMA (layout detected automatically).
2. **refine**: each region gets its own affine by Mattes mutual information at ~1.7 µm/px (SimpleITK), kept only if mutual information and correlation both improve.
3. **report**: one affine is refitted through all accepted regions (outlier blocks dropped) and exported in Xenium Explorer's format, with per-region transforms and every cell centroid in H&E pixels.
4. **qc**: Xenium nucleus centroids are matched to hematoxylin nuclei detected in the H&E (mutual nearest neighbours within 3 µm); the median offset per 200 µm square is the error map. The same check can measure any other alignment (10x's, a manual one).

## Install

```bash
pip install git+https://github.com/murti-abhishek/histoalign
```

Python 3.10 or later. No GPU needed. For development: `pip install -e ".[dev]"`.

## Quick start

```bash
histoalign register --xenium path/to/xenium_outs --he path/to/he.ome.tif --out histoalign_out \
    --reference-alignment path/to/xenium_outs/..._he_imagealignment.csv   # optional: compare with 10x's
```

```python
import histoalign as ha

res = ha.register(xenium="xenium_outs/", he="he.ome.tif", out="histoalign_out")
res.affine_px          # 3x3, H&E level-0 px -> Xenium morphology level-0 px
res.qc["median_um"]    # nucleus-matching error of the exported affine
res.to_explorer_csv("he_imagealignment.csv")
res.add_to_anndata(adata)   # adata.obsm["he_px"]: each cell's position in the H&E

ha.qc("histoalign_out", "10x_he_imagealignment.csv", name="10x")   # measure another alignment the same way
```

Stages cache to `OUT/cache`, so a run can be resumed or split: `histoalign register --stage refine --pieces 0:6 ...` reruns six regions; `--force` recomputes cached ones. `--threads 1` gives bit-for-bit reproducible runs (SimpleITK's multithreaded sampling otherwise varies by about 1 nm).

### TMA slides

With `--layout auto` (the default) a tissue microarray is detected and each core gets its own fit. Cores are named by their place on the array (A1, B4, ...: row letters from the top, column numbers from the left, as the H&E is scanned); `00_core_map.png` shows the names.

```bash
histoalign register --xenium xenium_outs --he tma.ome.tif --out tma_out \
    --core-map cores.csv          # optional: "B4,patient_07" per line; your IDs appear in every output
    # --cores B4,C7 / --exclude-cores A1   pick cores by label or core-map ID
```

Every core is scored by the nucleus check (`qc_final_cores.csv`, `05_core_error_map_final.png`). `core_alignments/<core>_imagealignment.csv` holds each core's transform in Xenium Explorer's format: import the whole-slide H&E with one core's file to view that core at its own alignment, and switch cores by importing another file. The H&E image itself is never resampled.

### Many slides

```bash
histoalign sheet /path/to/xenium_runs samples.csv    # starting sheet: name,xenium,he (fill in the H&E column)
histoalign batch samples.csv --out batch_out          # --check to only validate inputs; reruns resume
```

Any option can be a column of the sheet (`layout`, `he_mpp`, `core_map`, ...). `batch_out/` gets one normal run per sample plus `batch_summary.csv` (one row per slide: accuracy, layout, refinement, run time, flags), `batch_cores.csv` (one row per TMA core) and `BATCH_REPORT.md`.

### Convert an .svs for Xenium Explorer

```bash
histoalign convert slide.svs slide.ome.tif            # JPEG q90, 512 px tiles; --compression lzw for lossless
```

Level 0 keeps the source's size and pixel grid, so an alignment computed on the .svs applies to the OME-TIFF unchanged. The output is checked against the source at random positions.

## Outputs

| File | Contents |
| --- | --- |
| `<he name>_imagealignment.csv` | Exported affine in Xenium Explorer's format (H&E level-0 px → Xenium morphology level-0 px) |
| `he_to_xenium_global_alignment.csv`, `..._um.csv` | Same matrix, numpy layout; and mapping to Xenium µm |
| `per_piece_transforms.json` | Each block's or core's own transform |
| `core_alignments/<core>_imagealignment.csv` | TMA: each core's transform in Xenium Explorer's format |
| `00_core_map.png`, `qc_final_cores.csv`, `05_core_error_map_final.png` | TMA: core names, and the accuracy of every core |
| `cells_in_he_coordinates.parquet` | Every Xenium cell centroid in H&E level-0 px |
| `per_region_alignment_qc.csv` | Per region: refinement accepted, movement, drift from the exported affine, residuals |
| `qc_final.json`, `qc_final_tiles.csv`, `qc_final_regions.csv` | Nucleus-matching error of the exported affine |
| `REPORT.md` | Summary of the run |
| `01_global_overlay.png`, `02_residual_per_region.png`, `03_block_drift_map.png`, `04_residual_map_final.png`, `pieces/` | QC figures |

Coordinates use the pixel-corner convention: pixel (row i, column j) has its centre at x = j + 0.5, y = i + 0.5. Xenium µm = morphology level-0 px × pixel size.

## Compare with a manual alignment

```bash
histoalign compare --manual-dir explorer_alignment/ --reference 10x_he_imagealignment.csv --scripted-out histoalign_out
```

`explorer_alignment/` holds Xenium Explorer's `matrix.csv` and `keypoints.csv`. It reports error at your keypoints (leave-one-out for the manual fit) and agreement between all transforms at every cell.

## Benchmarks

Every alignment is scored with the same nucleus check (see [How it works](#how-it-works), step 4) on the same nuclei. Both benchmarks ship the scripts to rerun them; they download only the public 10x data they need.

### histoalign vs 10x, 33 sections

[`benchmarks/`](benchmarks/README.md): 33 public Xenium sections, 15 tissues, human and mouse, Xenium Onboard Analysis 1.0 to 4.0.

| | histoalign | 10x |
| --- | --- | --- |
| Median of section medians (µm) | 0.26 | 0.63 |
| Median of section p90s (µm) | 0.49 | 1.10 |
| Sections where histoalign is lower | | 33 / 33 |

![benchmark](benchmarks/benchmark_dumbbell.png)

### histoalign vs PHARAOH vs 10x, 14 shared sections

[`benchmarks/comparison/`](benchmarks/comparison/README.md): [PHARAOH](https://github.com/yaosicong1999/PHARAOH)'s own published transforms (PHARAOH 5.0, not re-run) on the 14 sections that both benchmarks share.

| | histoalign | PHARAOH | 10x |
| --- | --- | --- | --- |
| Median of section medians (µm) | 0.25 | 0.36 | 0.55 |
| Median of section p90s (µm) | 0.48 | 0.64 | 1.02 |
| Sections where histoalign is lower | | 13 / 14 | 13 / 14 |

![comparison](benchmarks/comparison/comparison_histoalign_pharaoh_10x.png)

The two exceptions are near ties: breast IDC rep 1, where PHARAOH scores 0.616 µm against histoalign's 0.629 µm, and heart, where 10x scores 0.223 µm against 0.226 µm. The yardstick is histoalign's own nucleus check, not PHARAOH's landmark error, and the margin is about 0.1 µm; see [that README](benchmarks/comparison/README.md) for the method and caveats.

## Tests

```bash
pytest                      # unit tests
HISTOALIGN_TEST_DATA=tests/data/fixture_1mm pytest   # plus end-to-end runs on a real crop
```

`scripts/make_fixture.py` cuts a small Xenium + H&E test dataset from a full run; see `tests/data/README.md`.

## Licence

MIT. See `LICENSE`.
