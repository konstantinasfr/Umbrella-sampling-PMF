#!/usr/bin/env python3
"""
plot_overlap_path.py - window histograms and neighbour overlap for one or more PMF runs,
with the part of the path the PMF actually reports (from its zero down to its end) highlighted.
Default layout as check_windows_overlap.py (z along the bottom, high z on the left); -orient v puts z
up the page like the PMF figures.

Same overlap number as check_windows_overlap.py (OVL = shared area of two normalised histograms,
0 = no overlap), on 0.1 A bins. z runs vertically, like the PMF figures, so the panels can sit
next to them.

Windows outside the reported range still go into WHAM, but a gap there only changes the part of
the curve above the zero (or below the end), which is cut off. Those windows and links are drawn
in grey; links inside the range below -warn are drawn in red.

USAGE
  python3 plot_overlap_path.py \
      -windows /path/RUN17/pmf_project/windows /path/RUN19/pmf_project/windows \
      -label "4 ions RUN17" "4 ions RUN19" \
      -zero 39.41 39.77 -end 17.39 17.21 \
      -suffix _wham_5ns.dat -first 1 -last 28 -discard_ps 1000 -out overlap_G12.png

  -zero / -end   z where each PMF starts and stops (zero_at and end_at in convergence_summary.csv)
  -suffix        per-window file (default _wham_5ns.dat; _wham.dat = first 2 ns only)
  -first/-last   window numbers to read (default all)
  -discard_ps    drop the start of every window, ps (1000 = first 1 ns, as in the PMF)
  -csv           also write every link (window i -> i+1, OVL, inside the range or not)
  extra windows  join folders with a comma:  -windows windows,extra/windows
                 (the -first/-last limits apply to the first folder only)
"""

import argparse
import re
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FOLDER = re.compile(r"^window_(\d+)_(-?\d+[._]\d+|-?\d+)A$")
COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#9467bd", "#8c564b", "#d62728"]
GREY = "#b8b8b8"


def read_windows(wdir, suffix, first, last, discard_ps):
    out = []
    for sub in sorted(Path(wdir).iterdir()):
        m = FOLDER.match(sub.name) if sub.is_dir() else None
        if not m:
            continue
        idx = int(m.group(1))
        if (first is not None and idx < first) or (last is not None and idx > last):
            continue
        f = sub / f"{sub.name}{suffix}"
        if not f.is_file():
            print(f"  {sub.name}: no {f.name} - skipped")
            continue
        d = np.loadtxt(f, usecols=(0, 1))
        if discard_ps > 0:
            d = d[d[:, 0] > discard_ps]
        if len(d) == 0:
            print(f"  {sub.name}: nothing left after -discard_ps - skipped")
            continue
        out.append(dict(idx=idx, target=float(m.group(2).replace("_", ".", 1)), z=d[:, 1]))
    out.sort(key=lambda w: w["idx"])
    return out


def ovl(a, b, edges):
    ha, _ = np.histogram(a, edges)
    hb, _ = np.histogram(b, edges)
    return float(np.minimum(ha / ha.sum(), hb / hb.sum()).sum())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-windows", nargs="+", required=True, help="windows folder of each run")
    ap.add_argument("-label", nargs="+", default=None)
    ap.add_argument("-zero", nargs="+", type=float, default=None, help="PMF zero of each run (A)")
    ap.add_argument("-end", nargs="+", type=float, default=None, help="PMF end of each run (A)")
    ap.add_argument("-summary", nargs="+", default=None,
                    help="convergence_summary.csv from pmf_convergence.py: zero and end are read from "
                         "it (columns zero_at, end_at) instead of -zero/-end; one file, or one per run")
    ap.add_argument("-suffix", default="_wham_5ns.dat")
    ap.add_argument("-first", type=int, default=None)
    ap.add_argument("-last", type=int, default=None)
    ap.add_argument("-discard_ps", type=float, default=0.0)
    ap.add_argument("-bin_width", type=float, default=0.1)
    ap.add_argument("-warn", type=float, default=0.05)
    ap.add_argument("-orient", choices=["h", "v"], default="h",
                    help="h: z along the bottom like check_windows_overlap.py (default); v: z up the page like the PMF plots")
    ap.add_argument("-out", default="overlap_path.png")
    ap.add_argument("-csv", default=None)
    a = ap.parse_args()

    n = len(a.windows)
    if a.summary:
        import csv as _csv
        sums = a.summary if len(a.summary) == n else a.summary * n
        zs, es = [], []
        for k, f in enumerate(sums):
            rows = [r for r in _csv.DictReader(open(f)) if r.get("zero_at")]
            if not rows:
                raise SystemExit(f"ERROR: no zero_at/end_at values in {f}")
            labs = sorted({r["label"] for r in rows})
            want = a.label[k] if a.label and len(a.label) == n else None
            pick = [r for r in rows if r["label"] == want] if want in labs else (rows if len(labs) == 1 else None)
            if not pick:
                raise SystemExit(f"ERROR: {f} has runs {labs}; give -label with one of these names")
            zs.append(float(pick[0]["zero_at"])); es.append(float(pick[0]["end_at"]) if pick[0].get("end_at") else None)
            print(f"  {pick[0]['label']}: zero {zs[-1]:.2f}, end "
                  + (f"{es[-1]:.2f}" if es[-1] is not None else "none (down to the last window)") + f"  (from {f})")
        a.zero, a.end = a.zero or zs, a.end or es
    if a.zero is None or a.end is None:
        raise SystemExit("ERROR: give -summary conv/convergence_summary.csv, or -zero and -end")
    labels = a.label or [Path(w).resolve().parent.parent.name for w in a.windows]
    for name, v in (("-label", labels), ("-zero", a.zero), ("-end", a.end)):
        if len(v) != n:
            raise SystemExit(f"ERROR: {name} needs one value per -windows folder ({n})")

    runs = []
    for wdir, lab, z0, z1 in zip(a.windows, labels, a.zero, a.end):
        print(f"=== {lab}  ({wdir})")
        # several folders for one run can be joined with commas, e.g. the original windows
        # plus extra windows added later: windows,extra/windows. Windows are then ordered by
        # where the ion actually sat (mean z, top of the path first), so the links are always
        # between true neighbours even when a window slid away from its centre.
        ws = []
        for k, d in enumerate(wdir.split(",")):
            part = read_windows(d, a.suffix, a.first if k == 0 else None, a.last if k == 0 else None, a.discard_ps)
            for w in part:
                w["src"] = k
            ws += part
        if "," in wdir:
            ws.sort(key=lambda w: -float(w["z"].mean()))
        if len(ws) < 2:
            raise SystemExit(f"ERROR: fewer than 2 windows read in {wdir}")
        lo = min(w["z"].min() for w in ws)
        hi = max(w["z"].max() for w in ws)
        edges = np.arange(np.floor(lo / a.bin_width) * a.bin_width, hi + a.bin_width, a.bin_width)
        if z1 is None:      # no end: the curve runs down to the last window
            z1 = min(float(w["z"].mean()) - 3 * float(w["z"].std()) for w in ws)
        top, bot = max(z0, z1), min(z0, z1)
        for w in ws:
            w["mean"], w["sd"] = float(w["z"].mean()), float(w["z"].std())
            # a window counts if its histogram reaches into the reported range (mean +/- 2 sd)
            w["inside"] = (w["mean"] - 2 * w["sd"] <= top) and (w["mean"] + 2 * w["sd"] >= bot)
        links = []
        for w1, w2 in zip(ws[:-1], ws[1:]):
            o = ovl(w1["z"], w2["z"], edges)
            # The link joins the block of windows above it to the block below. If it is weak, only the
            # height of one block relative to the other is unknown. The stretch that neither window
            # samples well runs from (lower mean + 1 sd) to (upper mean - 1 sd). The link matters for the
            # reported curve only if that stretch reaches into the range: a gap that ends at or above the
            # zero only moves the cut-off part above the zero.
            lo_w, hi_w = sorted([w1, w2], key=lambda w: w["mean"])
            g_lo = lo_w["mean"] + lo_w["sd"]
            g_hi = max(hi_w["mean"] - hi_w["sd"], g_lo)
            inside = (min(g_hi, top) > max(g_lo, bot)) or (bot < 0.5 * (g_lo + g_hi) < top)
            wlab = lambda w: f"x{w['idx']}" if w.get("src", 0) else w["idx"]   # x = extra window
            links.append(dict(i=wlab(w1), j=wlab(w2), zmid=0.5 * (w1["mean"] + w2["mean"]),
                              ovl=o, inside=inside))
        ins = [l for l in links if l["inside"]]
        weak = [l for l in ins if l["ovl"] < a.warn]
        out_weak = [l for l in links if not l["inside"] and l["ovl"] < a.warn]
        print(f"  {len(ws)} windows, PMF range {top:.2f} -> {bot:.2f} A")
        print(f"  links inside the range: {len(ins)}, OVL {min(l['ovl'] for l in ins):.3f}-"
              f"{max(l['ovl'] for l in ins):.3f}; below {a.warn}: "
              + (", ".join(f"{l['i']}->{l['j']} ({l['ovl']:.4f} at {l['zmid']:.2f} A)" for l in weak) or "none"))
        if out_weak:
            print("  weak links outside the range (do not change the reported curve): "
                  + ", ".join(f"{l['i']}->{l['j']} ({l['ovl']:.4f} at {l['zmid']:.2f} A)" for l in out_weak))
        runs.append(dict(label=lab, ws=ws, links=links, edges=edges, top=top, bot=bot))

    zlo = min(min(w["mean"] - 4 * w["sd"] for w in r["ws"]) for r in runs)
    zhi = max(max(w["mean"] + 4 * w["sd"] for w in r["ws"]) for r in runs)
    vert = a.orient == "v"
    if vert:      # z up the page, like the PMF figures: runs side by side
        fig, axes = plt.subplots(1, 2 * n, figsize=(4.6 * n, 7.2), sharey=True,
                                 gridspec_kw=dict(width_ratios=[3, 1.3] * n, wspace=0.08))
        pairs = [(axes[2 * k], axes[2 * k + 1]) for k in range(n)]
    else:         # z along the bottom, high z on the left, like check_windows_overlap.py: runs stacked
        fig, axes = plt.subplots(2 * n, 1, figsize=(12, 4.6 * n), sharex=True,
                                 gridspec_kw=dict(height_ratios=[2, 1] * n, hspace=0.28))
        pairs = [(axes[2 * k], axes[2 * k + 1]) for k in range(n)]

    def zspan(ax, z_a, z_b):
        (ax.axhspan if vert else ax.axvspan)(z_a, z_b, color="0.93", zorder=0)

    def zline(ax, z, ls):
        (ax.axhline if vert else ax.axvline)(z, color="k", ls=ls, lw=0.8)

    for k, r in enumerate(runs):
        axh, axo = pairs[k]
        col = COLORS[k % len(COLORS)]
        cen = 0.5 * (r["edges"][:-1] + r["edges"][1:])
        for i, w in enumerate(r["ws"]):
            h, _ = np.histogram(w["z"], r["edges"])
            h = h / h.sum()
            c = col if w["inside"] else GREY
            al = 0.35 if i % 2 else 0.6
            if vert:
                axh.fill_betweenx(cen, 0, h, color=c, alpha=al, lw=0)
                axh.plot(h, cen, color=c, lw=0.6)
            else:
                axh.fill_between(cen, 0, h, color=c, alpha=al, lw=0)
                axh.plot(cen, h, color=c, lw=0.6)
        for ax in (axh, axo):
            zspan(ax, r["top"], zhi + 5)
            zspan(ax, zlo - 5, r["bot"])
            zline(ax, r["top"], "--")
            zline(ax, r["bot"], ":")
        if vert:
            axh.text(0.97, r["top"], "PMF zero ", ha="right", va="bottom", fontsize=8, transform=axh.get_yaxis_transform())
            axh.text(0.97, r["bot"], "PMF end ", ha="right", va="top", fontsize=8, transform=axh.get_yaxis_transform())
            axh.set_title(r["label"], fontsize=12)
            axh.set_xlabel("fraction of frames")
            axh.set_xlim(left=0)
        else:
            axh.text(r["top"], 0.97, " PMF zero", ha="left", va="top", fontsize=9, transform=axh.get_xaxis_transform())
            axh.text(r["bot"], 0.97, "PMF end ", ha="right", va="top", fontsize=9, transform=axh.get_xaxis_transform())
            axh.set_title(r["label"], fontsize=12, loc="left")
            axh.set_ylabel("fraction of frames")
            axh.set_ylim(bottom=0)
        Lk = r["links"]
        zm = np.array([l["zmid"] for l in Lk])
        ov = np.array([l["ovl"] for l in Lk])
        inside = np.array([l["inside"] for l in Lk])
        good = inside & (ov >= a.warn)
        bad = inside & (ov < a.warn)
        X = (lambda o, z: (o, z)) if vert else (lambda o, z: (z, o))
        axo.plot(*X(ov, zm), color="0.75", lw=0.8, zorder=1)
        axo.scatter(*X(ov[~inside], zm[~inside]), color=GREY, s=18, zorder=2)
        axo.scatter(*X(ov[good], zm[good]), color=col, s=22, zorder=3)
        axo.scatter(*X(ov[bad], zm[bad]), color="#c0392b", s=34, marker="X", zorder=4)
        olim = (0, max(0.3, ov.max() * 1.1))
        if vert:
            axo.axvline(a.warn, color="0.4", ls="--", lw=0.8)
            axo.set_xlim(*olim)
            axo.set_xlabel("overlap with\nnext window")
        else:
            axo.axhline(a.warn, color="0.4", ls="--", lw=0.8)
            axo.set_ylim(*olim)
            axo.set_ylabel("overlap with\nnext window")
    if vert:
        axes[0].set_ylabel("z (Å)")
        axes[0].set_ylim(zlo, zhi)
    else:
        axes[-1].set_xlabel("z-distance (Å)")
        axes[0].set_xlim(zhi, zlo)          # high z on the left, as in check_windows_overlap.py
    fig.suptitle("Window overlap along the reported PMF path (grey: outside the PMF range)", fontsize=12, y=0.995)
    fig.savefig(a.out, dpi=200, bbox_inches="tight")
    print(f"\nwrote {a.out}")

    if a.csv:
        with open(a.csv, "w") as fh:
            fh.write("run,window_i,window_j,z_mid,ovl,inside_pmf_range\n")
            for r in runs:
                for l in r["links"]:
                    fh.write(f"{r['label']},{l['i']},{l['j']},{l['zmid']:.3f},{l['ovl']:.4f},{int(l['inside'])}\n")
        print(f"wrote {a.csv}")


if __name__ == "__main__":
    main()
