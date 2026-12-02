# histoalign vs PHARAOH vs 10x

On the 14 public 10x Xenium sections that this benchmark shares with
[PHARAOH](https://github.com/yaosicong1999/PHARAOH)'s published results, histoalign's alignment was closer than
PHARAOH's on 13 and closer than the alignment 10x ships on 13. Median of the per-section medians: histoalign
0.25 µm, PHARAOH 0.36 µm, 10x 0.55 µm (p90: 0.48, 0.64 and 1.02 µm). Run 2026-12-01.

![comparison](comparison_histoalign_pharaoh_10x.png)

| | histoalign | PHARAOH | 10x |
| --- | --- | --- | --- |
| Median of section medians (µm) | 0.25 | 0.36 | 0.55 |
| Median of section p90s (µm) | 0.48 | 0.64 | 1.02 |
| Sections where histoalign is lower | | 13 / 14 | 13 / 14 |

- PHARAOH's median is a median 1.27x histoalign's (range 0.98-1.85x). Wilcoxon signed-rank test over the 14
  sections: p = 0.00024 against PHARAOH and p = 0.00024 against 10x.
- The exceptions are near ties: breast IDC rep 1, PHARAOH 0.616 µm against histoalign 0.629 µm; heart, 10x read on
  pixel centres 0.223 µm against histoalign 0.226 µm.
- PHARAOH's paper reports PHARAOH ahead of VALIS, RegWSI and VoltRon on its own benchmark; those tools were not run
  here.

## How it is measured

- **PHARAOH:** its own final transforms from the manuscript's benchmark (PHARAOH 5.0, default settings), as
  published in its repository under `manuscript_results/pharaoh/xenium_matrix/`; PHARAOH was not re-run. Each was
  matched to a section by comparing it with 10x's matrix (within 1.6 µm on all 12 direct matches). For the two
  breast replicates, PHARAOH's benchmark used the H&E flipped vertically; the flip is undone before scoring. The
  other 11 PHARAOH datasets are different releases or samples from the ones in this benchmark.
- **histoalign and 10x:** the matrices from the 33-section benchmark (`../results/<section>/`).
- **Score:** histoalign's nucleus check (QC v2): Xenium nucleus centroids against hematoxylin nuclei detected in the
  H&E, mutual nearest neighbours within 3 µm, median offset per 200 µm square; squares no better than chance are
  scored as 3 µm. All three alignments are scored on the same nuclei and the same squares, each section as one
  region. PHARAOH's and 10x's matrices are scored read on pixel corners and on pixel centres, and the better
  reading counts; histoalign is scored as exported.
- **Check:** on heart, this scorer reproduces the 33-section benchmark's numbers (histoalign 0.226 µm, 10x 0.247 µm
  on corners and 0.223 µm on centres).

## Caveats

- The yardstick is histoalign's own nucleus check, not PHARAOH's landmark error. It does not use histoalign's
  objective (mutual information on image intensity); PHARAOH's last stage refits on nucleus pairs.
- The margin is small in absolute terms (about 0.1 µm, well below a nucleus).
- PHARAOH's matrices agree with 10x's to a median 0.50 µm and with histoalign's to 0.28 µm
  (`pharaoh_vs_10x_um`, `histoalign_vs_pharaoh_um`).

## Files

- `comparison_histoalign_pharaoh_10x.csv`: one row per section (medians, p90s, both pixel readings for PHARAOH and
  10x, squares at chance, nucleus pairs, agreement between the matrices).
- `comparison_histoalign_pharaoh_10x.png`: the figure.
- `results/<section>.json`: the scorer's full output per section.
- `score.py`, `compare.py`: the scorer and the table/figure script.

## Rerun

```bash
git clone https://github.com/yaosicong1999/PHARAOH /path/to/PHARAOH
pip install -e ../..  remotezip scipy
python score.py --pharaoh /path/to/PHARAOH   # resumable; skips sections in results/
python compare.py
```

`score.py` downloads only each section's H&E and `nucleus_boundaries.parquet` (by HTTP range from `outs.zip`)
into `data/` and deletes them after scoring.
