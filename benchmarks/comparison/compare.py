"""Table and figure from results/*.json (written by score.py): histoalign vs PHARAOH vs 10x, per section.
usage: python compare.py   (writes comparison_histoalign_pharaoh_10x.csv and .png next to this file)"""
import glob
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

HERE = Path(__file__).resolve().parent
NAMES = {"brain_gbm": "Brain, GBM", "breast_5k": "Breast cancer (5K)", "breast_rep1": "Breast IDC, rep 1",
         "breast_rep2": "Breast IDC, rep 2", "cervix_5k": "Cervical cancer (5K)", "crc_io": "Colorectal cancer",
         "heart": "Heart", "liver_cancer": "Liver cancer", "mouse_colon": "Mouse colon", "ovary_5k": "Ovarian cancer (5K)",
         "prostate_5k": "Prostate cancer (5K)", "skin_melanoma_5k": "Melanoma (5K)", "tonsil_flh": "Tonsil, FLH",
         "tonsil_rfh": "Tonsil, RFH"}
rows = []
for f in sorted(glob.glob(str(HERE / "results" / "*.json"))):
    d = json.load(open(f))
    rows.append(dict(section=d["label"], name=NAMES.get(d["label"], d["label"]), pharaoh_dataset=d["pharaoh_dataset"],
                     histoalign_median_um=d["histoalign"]["corner"]["median_um"],
                     histoalign_p90_um=d["histoalign"]["corner"]["p90_um"],
                     pharaoh_median_um=d["pharaoh"]["best"]["median_um"], pharaoh_p90_um=d["pharaoh"]["best"]["p90_um"],
                     pharaoh_median_corner_um=d["pharaoh"]["corner"]["median_um"],
                     tenx_median_um=d["10x"]["best"]["median_um"], tenx_p90_um=d["10x"]["best"]["p90_um"],
                     tenx_median_corner_um=d["10x"]["corner"]["median_um"],
                     squares=d["histoalign"]["corner"]["n_squares"], nucleus_pairs=d["histoalign"]["n_matched"],
                     squares_at_chance_histoalign=d["histoalign"]["corner"]["n_squares_chance"],
                     squares_at_chance_pharaoh=d["pharaoh"]["best"]["n_squares_chance"],
                     squares_at_chance_10x=d["10x"]["best"]["n_squares_chance"],
                     pharaoh_vs_10x_um=d["pharaoh_vs_10x_um"], histoalign_vs_pharaoh_um=d["ours_vs_pharaoh_um"]))
T = pd.DataFrame(rows)
T.to_csv(HERE / "comparison_histoalign_pharaoh_10x.csv", index=False)
h, p, t = T.histoalign_median_um, T.pharaoh_median_um, T.tenx_median_um
print(f"{len(T)} sections; histoalign lower than PHARAOH on {(h < p).sum()}, than 10x on {(h < t).sum()}")
print(f"median of section medians: histoalign {h.median():.3f}, PHARAOH {p.median():.3f}, 10x {t.median():.3f} um; "
      f"PHARAOH/histoalign {(p / h).median():.2f}x; Wilcoxon p {wilcoxon(h, p).pvalue:.2g} (PHARAOH), {wilcoxon(h, t).pvalue:.2g} (10x)")

plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlelocation": "left", "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight"})
T2 = T.sort_values("pharaoh_median_um").reset_index(drop=True)
y = np.arange(len(T2))
fig, ax = plt.subplots(figsize=(7.2, 4.8))
for i, r in T2.iterrows():
    v = (r.histoalign_median_um, r.pharaoh_median_um, r.tenx_median_um)
    ax.plot([min(v), max(v)], [i, i], color="#dcdbd5", lw=1.5, zorder=1)
ax.scatter(T2.histoalign_median_um, y, s=46, color="#2a78d6", zorder=4, label="histoalign", edgecolor="white", lw=0.6)
ax.scatter(T2.pharaoh_median_um, y, s=40, color="#eb6834", zorder=3, label="PHARAOH (published transforms)", marker="D")
ax.scatter(T2.tenx_median_um, y, s=36, color="#8c8b86", zorder=2, label="10x shipped alignment", marker="s")
ax.set_yticks(y, T2.name)
ax.set_xlabel("median misalignment per 200 µm square (µm)")
ax.set_xlim(0.15, 0.92)
ax.margins(y=0.04)
ax.xaxis.grid(True, color="#ecebe7", lw=0.7)
ax.set_axisbelow(True)
ax.set_title(f"histoalign is closer than PHARAOH on {(h < p).sum()} of {len(T)} public Xenium sections", pad=24)
ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3, borderaxespad=0.2, columnspacing=1.2, handletextpad=0.3)
ax.text(0.99, 0.99, "← lower = better", transform=ax.transAxes, ha="right", va="top", fontsize=8, color="#8c8b86")
fig.savefig(HERE / "comparison_histoalign_pharaoh_10x.png")
print("wrote comparison_histoalign_pharaoh_10x.csv and .png")
