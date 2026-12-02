"""Score histoalign, PHARAOH (published transforms) and 10x on the same nucleus check, section by section.

For each matched section: fetch the H&E and the Xenium nucleus outlines only, then run histoalign's nucleus
QC (v2, with the chance control) over the whole section as one region, once per alignment. Every alignment is
scored on the same Xenium nuclei and the same absolute 200 um squares. The pixel-centre reading of a matrix is
a constant shift of every offset, so it is computed from the same squares (as in the 33-section benchmark).
Resumable: results/<label>.json per finished section. Raw data are deleted after each section.

Needs: histoalign's benchmark results (../results: histoalign's and 10x's matrices, pixel sizes), a clone of the
PHARAOH repository (https://github.com/yaosicong1999/PHARAOH; its manuscript_results/ hold the published transforms)
and `pip install remotezip`.

usage: python score.py --pharaoh /path/to/PHARAOH [--only a,b] [--max-minutes N]
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RES = REPO / "benchmarks" / "results"
PH = None  # set from --pharaoh: <PHARAOH clone>/manuscript_results/pharaoh/xenium_matrix
DATA, OUT, LOGS = HERE / "data", HERE / "results", HERE / "logs"
PY = Path(sys.executable)

PAIRS = {  # our label -> PHARAOH dataset name (matched to 10x's matrix within 1.6 um, or mirrored breast)
    "brain_gbm": "human_brain_cancer", "breast_5k": "human_breast_cancer_5k", "cervix_5k": "human_cervical_cancer",
    "crc_io": "human_crc", "heart": "human_heart", "liver_cancer": "human_liver_cancer",
    "ovary_5k": "human_ovarian_cancer", "prostate_5k": "human_prostate_adenocarcinoma",
    "skin_melanoma_5k": "human_skin_melanoma", "tonsil_flh": "human_tonsil_follicular_lymphoid_hyperplasia",
    "tonsil_rfh": "human_tonsil_reactive_follicular_hyperplasia", "mouse_colon": "mouse_colon",
    "breast_rep1": "human_breast_cancer_s1r1", "breast_rep2": "human_breast_cancer_s1r2"}
MIRRORED = {"breast_rep1", "breast_rep2"}  # PHARAOH's benchmark gave these the H&E flipped vertically


def fetch(row, d):
    """H&E + experiment.xenium + nucleus_boundaries.parquet only."""
    code = f"""
import shutil, sys, time
from pathlib import Path
from remotezip import RemoteZip
ver, name, out, he_ver = {row['version']!r}, {row['name']!r}, Path({str(d)!r}), {row['he_version']!r}
base = "https://cf.10xgenomics.com/samples/xenium"
x = out / "xenium"; x.mkdir(parents=True, exist_ok=True)
want = {{"experiment.xenium", "nucleus_boundaries.parquet"}}
for k in range(6):
    try:
        z = RemoteZip(f"{{base}}/{{ver}}/{{name}}/{{name}}_outs.zip"); break
    except Exception as e:
        if k == 5: raise
        time.sleep(30 * (k + 1))
for i in z.infolist():
    p = i.filename.split("/")
    rel = "/".join(p[1:]) if len(p) > 1 and p[0] in ("outs", name, name + "_outs") else i.filename
    if rel in want and not (x / rel).exists():
        with z.open(i) as s, open(str(x / rel) + ".part", "wb") as f:
            shutil.copyfileobj(s, f, 16 << 20)
        Path(str(x / rel) + ".part").replace(x / rel)
z.close()
"""
    subprocess.run([str(PY), "-c", code], check=True)
    he = d / f"{row['name']}_he_image.ome.tif"
    if not he.exists():
        subprocess.run(["curl", "-sSfL", "--retry", "5", "--retry-delay", "10", "-o", str(he) + ".part",
                        f"https://cf.10xgenomics.com/samples/xenium/{row['he_version']}/{row['name']}/{row['name']}_he_image.ome.tif"],
                       check=True)
        Path(str(he) + ".part").replace(he)
    return he


def centre_shift(M, px):
    """Offset change (um) from reading an H&E px -> Xenium px matrix on pixel centres instead of corners."""
    return 0.5 * (np.ones(2) - M[:2, :2] @ np.ones(2)) * px


def summarise(tiles, shift=np.zeros(2), max_um=3.0):
    dx = np.array([t["dx_um"] for t in tiles]) + shift[0]
    dy = np.array([t["dy_um"] for t in tiles]) + shift[1]
    ch = np.array([t["chance"] for t in tiles], bool)
    e = np.hypot(dx, dy)
    e = np.where(ch, np.maximum(e, max_um), e)
    w = np.array([t["n"] for t in tiles], float)
    return dict(median_um=float(np.median(e)), p90_um=float(np.percentile(e, 90)), n_squares=int(len(e)),
                n_squares_chance=int(ch.sum()), systematic_um=float(np.hypot(np.average(dx, weights=w), np.average(dy, weights=w))))


def score_section(lab, row):
    from histoalign.io import Pyramid
    from histoalign.nuclei import QC_VERSION, qc_region_nuclei, xenium_nuclei
    d = DATA / lab
    he = fetch(row, d)
    m = json.loads((RES / lab / "metrics.json").read_text())
    px, mpp = m["xenium_px_um"], m["he_mpp"]
    cache = d / "cache"
    cache.mkdir(exist_ok=True)
    nuc = xenium_nuclei({"xenium": str(d / "xenium"), "xenium_px_um": px}, cache)
    Hp = Pyramid(he, mpp, align="auto", name="H&E")
    ours = np.loadtxt(RES / lab / "he_to_xenium_global_alignment.csv", delimiter=",")
    tenx = np.loadtxt(RES / lab / "10x_he_imagealignment.csv", delimiter=",")
    P = np.array(json.loads((PH / f"{PAIRS[lab]}_dapi_to_he_homography_level0.json").read_text())["homography_3x3"])
    if lab in MIRRORED:  # PHARAOH maps DAPI px -> vertically flipped H&E; undo the flip
        H = Hp.shapes[0][0]
        P = np.array([[1, 0, 0], [0, -1, H - 1], [0, 0, 1.0]]) @ P
    ph = np.linalg.inv(P)  # H&E px -> Xenium px
    ph /= ph[2, 2]
    agree = lambda A, B: float(np.median(np.hypot(*((np.c_[nuc[::50], np.ones(len(nuc[::50]))] @ np.linalg.inv(A).T)[:, :2]
                                                   - (np.c_[nuc[::50], np.ones(len(nuc[::50]))] @ np.linalg.inv(B).T)[:, :2]).T)) * mpp)
    lo, hi = nuc.min(0), nuc.max(0) + 1
    region = dict(kind="piece", id="section", bbox_dapi0=[float(lo[0]), float(lo[1]), float(hi[0]), float(hi[1])])
    out = dict(label=lab, pharaoh_dataset=PAIRS[lab], qc_version=QC_VERSION, xenium_px_um=px, he_mpp=mpp,
               pharaoh_vs_10x_um=agree(ph, tenx), ours_vs_10x_um=agree(ours, tenx), ours_vs_pharaoh_um=agree(ours, ph))
    t0 = time.time()
    for name, M in (("histoalign", ours), ("pharaoh", ph), ("10x", tenx)):
        tiles, s = qc_region_nuclei(Hp, M, region, nuc, px, 200.0)
        out[name] = dict(corner=summarise(tiles), centre=summarise(tiles, centre_shift(M, px)),
                         n_matched=s["n_matched"], n_nuclei=s["n_nuclei"])
        out[name]["best"] = min(out[name]["corner"], out[name]["centre"], key=lambda r: r["median_um"])
        print(f"  {lab} {name}: median {out[name]['corner']['median_um']:.3f} (centre-read "
              f"{out[name]['centre']['median_um']:.3f}) um, {s['n_matched']:,} pairs [{time.time() - t0:.0f}s]", flush=True)
    out["seconds"] = round(time.time() - t0)
    (OUT / f"{lab}.json").write_text(json.dumps(out, indent=1))
    shutil.rmtree(d, ignore_errors=True)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pharaoh", required=True, help="path to a clone of the PHARAOH repository")
    ap.add_argument("--only", default=None)
    ap.add_argument("--max-minutes", type=float, default=110)
    a = ap.parse_args()
    global PH
    PH = Path(a.pharaoh) / "manuscript_results" / "pharaoh" / "xenium_matrix"
    if not PH.is_dir():
        sys.exit(f"no PHARAOH published transforms at {PH}")
    for p in (DATA, OUT, LOGS):
        p.mkdir(exist_ok=True)
    import csv
    rows = {r["label"]: r for r in csv.DictReader(open(REPO / "benchmarks" / "datasets.csv"))}
    labs = [k for k in PAIRS if not a.only or k in a.only.split(",")]
    end = time.time() + a.max_minutes * 60
    for lab in labs:
        if (OUT / f"{lab}.json").exists():
            continue
        if time.time() > end - 15 * 60:
            print("time budget reached; rerun to continue", flush=True)
            return 3
        print(f"{time.strftime('%H:%M:%S')} {lab} ...", flush=True)
        try:
            score_section(lab, rows[lab])
        except Exception as e:
            import traceback
            (LOGS / f"{lab}.err").write_text(traceback.format_exc())
            print(f"  {lab}: FAILED {type(e).__name__}: {e}", flush=True)
    left = [k for k in labs if not (OUT / f"{k}.json").exists()]
    print("ALL DONE" if not left else f"remaining: {left}", flush=True)
    return 0 if not left else 3


if __name__ == "__main__":
    raise SystemExit(main())
