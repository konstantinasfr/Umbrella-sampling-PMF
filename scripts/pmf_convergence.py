#!/usr/bin/env python3
"""
pmf_convergence.py  -  is 2 ns per window enough?  Re-runs WHAM on time slices of the windows you
already have (no new simulations) and plots them the way pore_radius.py plots a PMF.

For every project (a pmf_project folder) it
  1. reads the WHAM metadata file (lines "<window file> <centre> <k>"), found automatically or -meta
  2. cuts every window time series by time (rows x DUMPFREQ*dt of pmf_window.in) into
        growing slices: 0-0.4, 0-0.8, 0-1.2, 0-1.6, 0-2.0 ns   (-cuts, starting at -discard, default 0)
        (-halves adds 0-1 and 1-2 ns, reported in the table only)
  3. runs WHAM on every slice with the same settings (the k of the metadata file)
  4. puts every curve on the same zero as pore_radius.py -start radius:1.4: walking down from the
     selectivity filter, the first z where the pore radius of the seed reaches 1.4 A and keeps widening
     for 5 slices. Everything above that point is cropped, as pore_radius.py does.
  5. stops every curve at -end (default HBC-3: 3 A below the run's own HBC; -end res:143,468,792,1117 stops at
     the centre of mass of those residues in each run's own structure; -end none keeps everything)

Everything is found from the project folder, as in pore_radius.py -zref ref:
  topology  <project>/com_4fs.prmtop                  (-prmtop)
  seed      <project>/pmf_start_frames/window_01.rst  (-rst)
  z = 0     centre of the igr2 atoms of <project>/smd/smd_pull.rst, mass-weighted (-pull_rst)
  rings     SF, Glu, Asn/Asp, HBC, G-loop: mean of each residue's lowest atom (-lm-method min)
  radius    largest empty sphere per 0.25 A slice, protein heavy atoms (same as pore_radius.py); used
            only to place the zero, not plotted

Outputs (-out):
  <label>/pmf_<slice>.dat      z, F, error  (F as written by WHAM)
  convergence_summary.csv      F at every ring per slice (after the zero), cavity and below-Asn dG,
                               largest change between the last two slices and between the halves
  window_drift.csv             mean position of every window in the two halves
  convergence.png              one panel per run (all slices) and the final PMFs

USAGE (from the pmf folder)
  python3 pmf_convergence.py \\
      -project G12/202/G12/RUN17/pmf_project G12/202/G12/RUN19/pmf_project \\
      -label "4 ions RUN17" "4 ions RUN19" -wham ~/wham/build/wham -out conv_4ions

  -start  radius:1.4 (default) | radius:min | Glu | SF | <z value>, one or one per project
  -nocrop keep the part above the zero;  -engine python uses the built-in WHAM;  -mc 100 bootstrap errors
WHAM settings: -hist_min/-hist_max (default: window centres -/+ 1 A), -bin_width 0.1, -tol 1e-6, -temp 310.
"""

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

KB = 0.001982923700        # kcal/mol/K, the value Grossfield's wham uses

# ring residues (Amber numbering), as in pore_radius.py
RESIDUES = {
    "g12": dict(SF=[101, 426, 750, 1075], Glu=[99, 424, 748, 1073], Asn=[131, 456, 780, 1105],
                HBC=[139, 464, 788, 1113], Gloop_up=[266, 591, 915, 1240], Gloop_low=[260, 585, 909, 1234]),
    "g2": dict(SF=[100, 428, 756, 1084], Glu=[98, 426, 754, 1082], Asn=[130, 458, 786, 1114],
               HBC=[138, 466, 794, 1122], Gloop_up=[265, 593, 921, 1249], Gloop_low=[259, 587, 915, 1243]),
    "ml": dict(SF=[101, 426, 751, 1076], Glu=[99, 424, 749, 1074], Asn=[131, 456, 781, 1106],
               HBC=[139, 464, 789, 1114], Gloop_up=[266, 592, 916, 1241], Gloop_low=[260, 586, 910, 1235]),
    "gat": dict(SF=[101, 425, 750, 1076], Glu=[98, 422, 747, 1073], Asn=[130, 454, 779, 1105],
                HBC=[138, 462, 787, 1113], Gloop_up=[265, 589, 914, 1240], Gloop_low=[259, 583, 908, 1234]),
}
EXPECTED = {"Glu": ("GLU", "GLH", "GLN"), "Asn": ("ASN", "ASP", "ASH"), "HBC": ("PHE",)}


# ----------------------------------------------------------------------------------- landmarks
def _flag(txt, name):
    m = re.search(r"%FLAG " + name + r"\s*\n%FORMAT\((.*?)\)\s*\n(.*?)(?=%FLAG|\Z)", txt, re.S)
    if m is None:
        raise SystemExit(f"ERROR: %FLAG {name} not in topology")
    fmt, body = m.group(1), m.group(2)
    w = int(re.match(r"\d+[aAiIeEfF](\d+)", fmt).group(1))
    out = []
    for line in body.rstrip("\n").split("\n"):
        for i in range(0, len(line), w):
            f = line[i:i + w]
            if f.strip():
                out.append(f.strip())
    return out


def read_prmtop(path):
    txt = Path(path).read_text()
    return (_flag(txt, "ATOM_NAME"), _flag(txt, "RESIDUE_LABEL"),
            np.array([int(x) for x in _flag(txt, "RESIDUE_POINTER")]),
            np.array([float(x) for x in _flag(txt, "MASS")]))


def read_coords(path, natom):
    """Amber restart, ASCII or NetCDF."""
    raw = Path(path).read_bytes()[:4]
    if raw[:3] in (b"CDF", b"\x89HD"):
        from scipy.io import netcdf_file
        with netcdf_file(str(path), "r", mmap=False) as nc:
            return np.array(nc.variables["coordinates"][:], float).reshape(-1, 3)[:natom]
    lines = Path(path).read_text().splitlines()
    vals = []
    for line in lines[2:2 + (natom + 1) // 2]:
        for i in range(0, len(line), 12):
            f = line[i:i + 12]
            if f.strip():
                vals.append(float(f))
    return np.array(vals[:3 * natom]).reshape(-1, 3)


def landmarks(project, case, prmtop=None, rst=None, pull_rst=None):
    """Ring positions on the pull coordinate (z ring - z reference COM) at the seed. {name: z}, info."""
    project = Path(project)
    prmtop = Path(prmtop) if prmtop else next((p for p in [project / "com_4fs.prmtop", *project.glob("*.prmtop"),
                                                           *project.parent.glob("*.prmtop")] if p.is_file()), None)
    if rst:
        rst = Path(rst)
    else:
        rst = project / "pmf_start_frames" / "window_01.rst"
        if not rst.is_file():                     # no seed kept: any window restart has the same protein
            alt = sorted(project.glob("windows/window_01*/*.ncrst")) + sorted(project.glob("windows/*/*.ncrst"))
            rst = alt[0] if alt else rst
    pull_rst = Path(pull_rst) if pull_rst else next((p for p in [project / "smd" / "smd_pull.rst",
                                                                 project / "smd_pull.rst"] if p.is_file()), None)
    if not (prmtop and prmtop.is_file() and rst.is_file() and pull_rst):
        return None, f"rings not found (prmtop {prmtop}, seed {rst}, pull restraint {pull_rst})", None
    names, labels, ptr, mass = read_prmtop(prmtop)
    xyz = read_coords(rst, len(names))
    m = re.search(r"igr2\s*=\s*([\d,\s]+)", pull_rst.read_text())
    ref = np.array([int(x) for x in m.group(1).replace(",", " ").split()]) - 1
    z_ref = float((xyz[ref, 2] * mass[ref]).sum() / mass[ref].sum())
    ref_res = sorted({int(np.searchsorted(ptr, i + 1, side="right")) for i in ref})
    out, warn = {}, []
    geo = dict(names=names, labels=labels, ptr=ptr, xyz=xyz, z_ref=z_ref, ref_idx=ref, mass=mass)
    for k, resids in RESIDUES[case].items():
        mins = []
        for r in resids:
            lo, hi = ptr[r - 1] - 1, (ptr[r] - 1 if r < len(ptr) else len(names))
            mins.append(xyz[lo:hi, 2].min())
        out[k] = float(np.mean(mins)) - z_ref
        if k in EXPECTED and labels[resids[0] - 1] not in EXPECTED[k]:
            warn.append(f"{k} residue {resids[0]} is {labels[resids[0] - 1]}")
    info = (f"topology {prmtop}\n  seed {rst}\n  reference = igr2 of {pull_rst}: {len(ref)} atoms, residues {ref_res} "
            f"({'/'.join(sorted({labels[r - 1] for r in ref_res}))}), mass-weighted")
    if warn:
        info += "  WARNING check -case: " + "; ".join(warn)
    # pore radius of the seed on the pull coordinate, from the SF down to the lower G-loop
    natom = len(names)
    def centre(resids):
        idx = np.concatenate([np.arange(ptr[r - 1] - 1, ptr[r] - 1 if r < len(ptr) else natom) for r in resids])
        return xyz[idx].mean(axis=0)
    sf_c, hbc_c = centre(RESIDUES[case]["SF"]), centre(RESIDUES[case]["HBC"])
    low_c = centre(RESIDUES[case]["Gloop_low"])
    prot = np.concatenate([np.arange(ptr[r] - 1, ptr[r + 1] - 1 if r + 1 < len(ptr) else natom)
                           for r in range(len(labels)) if labels[r] in AA])
    d = (sf_c - hbc_c) / np.linalg.norm(sf_c - hbc_c)
    zr, rr = pore_profile(xyz, prot, names, low_c[2] - 1.0, sf_c[2] + 1.0, hbc_c, d)
    geo.update(radius_z=zr - z_ref, radius=rr, hbc_rel=hbc_c[2] - z_ref)
    return out, info, geo


# ------------------------------------------------------------------------- pore radius and zero
VDW = {"C": 1.85, "N": 1.75, "O": 1.65, "S": 2.00, "P": 2.10, "H": 1.00}
AA = set("""ALA ARG ASN ASP CYS CYX CYM GLN GLU GLH GLY HIS HIE HID HIP ILE
LEU LYS LYN MET PHE PRO SER THR TRP TYR VAL ASH""".split())


def pore_profile(xyz, prot_idx, names, z_lo, z_hi, axis_p0, axis_d, step=0.25, maxlat=8.0, cutoff=12.0):
    """Largest empty sphere per z slice (absolute z), scanned from the SF down; each slice is started from the
    previous optimum and from the channel axis, the larger sphere within maxlat of the axis wins."""
    from scipy.optimize import minimize
    from scipy.spatial import cKDTree
    P = xyz[prot_idx]
    rad = np.array([VDW.get(names[i][0], 1.85) for i in prot_idx])
    keep = rad > 1.05
    P, rad = P[keep], rad[keep]
    tree = cKDTree(P)

    def neg_radius(xy, z):
        c = np.array([xy[0], xy[1], z])
        idx = tree.query_ball_point(c, cutoff)
        if not idx:
            return -cutoff
        return -float((np.linalg.norm(P[idx] - c, axis=1) - rad[idx]).min())

    axis_xy = lambda z: (axis_p0 + (z - axis_p0[2]) / axis_d[2] * axis_d)[:2]
    zs = np.arange(z_lo, z_hi + 0.5 * step, step)
    opts = dict(xatol=0.05, fatol=0.02, maxiter=300)
    guess, out = axis_xy(zs[-1]), {}
    for z in zs[::-1]:
        a = axis_xy(z)
        best_r, best_xy = -np.inf, a
        for st in (guess, a):
            r_ = minimize(neg_radius, st, args=(z,), method="Nelder-Mead", options=opts)
            if np.linalg.norm(r_.x - a) <= maxlat and -r_.fun > best_r:
                best_r, best_xy = -r_.fun, r_.x
        if not np.isfinite(best_r):
            best_r = -neg_radius(a, z)
        if best_r > 0:
            guess = best_xy
        out[z] = max(best_r, 0.0)
    return zs, np.array([out[z] for z in zs])


def radius_crossing(z, r, thr, run=5):
    """As pore_radius.py: walking down from the constriction, first z where r reaches thr and keeps growing."""
    o = np.argsort(z)
    z, r = np.asarray(z)[o], np.asarray(r)[o]
    j = int(np.argmin(r))
    if j < 2:
        return None
    for k in range(j, -1, -1):
        if r[k] < thr:
            continue
        ok, n = True, 0
        for m in range(k - 1, max(k - 1 - run, -1), -1):
            if r[m] <= r[m + 1]:
                ok = False
                break
            n += 1
        if not ok or n < min(run, k):
            continue
        if k + 1 <= j and r[k + 1] < thr:
            return float(np.interp(thr, [r[k + 1], r[k]], [z[k + 1], z[k]]))
        return float(z[k])
    return None


# --------------------------------------------------------------------------------------- inputs
def read_meta(path):
    """[(window file, centre, k, extra columns)] from a Grossfield metadata file."""
    rows = []
    for line in Path(path).read_text().splitlines():
        s = line.split()
        if not s or s[0].startswith("#") or len(s) < 3:
            continue
        try:
            c, k = float(s[1]), float(s[2])
        except ValueError:
            continue
        f = Path(s[0])
        if not f.is_absolute():
            for base in (Path(path).parent, Path(path).parent.parent, Path.cwd()):
                if (base / f).is_file():
                    f = base / f
                    break
        rows.append((Path(f), c, k, s[3:]))
    return rows


def find_meta(project):
    cands = []
    for p in sorted(Path(project).rglob("*")):
        if not p.is_file() or p.stat().st_size > 2e6 or p.suffix in (".nc", ".rst", ".ncrst", ".png"):
            continue
        try:
            rows = read_meta(p)
        except (UnicodeDecodeError, OSError):
            continue
        if len(rows) >= 5 and sum(r[0].is_file() for r in rows) >= 0.8 * len(rows):
            cands.append((len(rows), p))
    if not cands:
        raise SystemExit(f"ERROR: no WHAM metadata file with existing window files under {project}; pass -meta")
    cands.sort(key=lambda x: (-x[0], len(x[1].parts)))
    if len(cands) > 1:
        print(f"  {len(cands)} metadata files found, using {cands[0][1]} ({cands[0][0]} windows); others: "
              + ", ".join(str(c[1]) for c in cands[1:4]))
    return cands[0][1]


def ns_per_row(project):
    """DUMPFREQ x dt of the umbrella-window input."""
    for p in [Path(project) / "pmf_window.in", *sorted(Path(project).rglob("pmf_window*.in"))]:
        if p.is_file():
            t = p.read_text()
            m1 = re.search(r"DUMPFREQ'\s*,\s*istep1\s*=\s*(\d+)", t)
            m2 = re.search(r"\bdt\s*=\s*([\d.]+)", t)
            if m1 and m2:
                return int(m1.group(1)) * float(m2.group(1)) / 1000.0, p
    return None, None


def read_series(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            s = line.split()
            if len(s) < 2 or s[0][0] in "#@;":
                continue
            try:
                rows.append((float(s[0]), float(s[1])))
            except ValueError:
                continue
    return np.array(rows) if rows else np.empty((0, 2))


# ----------------------------------------------------------------------------------------- WHAM
def wham_python(series, centres, ks, lo, hi, nbins, temp, tol, max_iter=200000):
    """1-D WHAM, harmonic bias 0.5*k*(x-c)^2 as in Grossfield's wham. Returns (z, F)."""
    edges = np.linspace(lo, hi, nbins + 1)
    z = 0.5 * (edges[1:] + edges[:-1])
    beta = 1.0 / (KB * temp)
    n = np.array([np.histogram(s, bins=edges)[0] for s in series], float)
    N = n.sum(axis=1)
    U = 0.5 * np.array(ks)[:, None] * (z[None, :] - np.array(centres)[:, None]) ** 2
    bU = np.exp(-beta * U)
    f = np.zeros(len(series))
    num = n.sum(axis=0)
    for _ in range(max_iter):
        den = (N[:, None] * np.exp(beta * f)[:, None] * bU).sum(axis=0)
        P = np.where(den > 0, num / np.where(den > 0, den, 1), 0)
        fn = -np.log((bU * P[None, :]).sum(axis=1) + 1e-300) / beta
        fn -= fn[0]
        if np.max(np.abs(fn - f)) < tol:
            f = fn
            break
        f = fn
    with np.errstate(divide="ignore"):
        F = -np.log(P) / beta
    F -= np.nanmin(F[np.isfinite(F)])
    return z, F


def run_wham(engine, wham_bin, workdir, files, centres, ks, lo, hi, nbins, temp, tol, mc=0):
    """Writes metadata for the slice files in workdir and runs wham there. Returns (z, F, err)."""
    meta = workdir / "meta.dat"
    with open(meta, "w") as fh:
        for f, c, k in zip(files, centres, ks):
            fh.write(f"{f.name} {c:.6f} {k:.6f}\n")
    out = workdir / "pmf.dat"
    if engine == "python":
        series = [read_series(f)[:, 1] for f in files]
        z, F = wham_python(series, centres, ks, lo, hi, nbins, temp, tol)
        e = np.zeros_like(F)
        with open(out, "w") as fh:
            fh.write("#Coor\tFree\t+/-\n")
            for a, b in zip(z, F):
                fh.write(f"{a:.6f}\t{b:.6f}\t0.0\n")
        return z, F, e
    cmd = [wham_bin, f"{lo}", f"{hi}", f"{nbins}", f"{tol}", f"{temp}", "0", meta.name, out.name]
    if mc:
        cmd += [str(mc), "12345"]
    r = subprocess.run(cmd, cwd=workdir, capture_output=True, text=True)
    (workdir / "wham.log").write_text(r.stdout + r.stderr)
    if r.returncode != 0 or not out.is_file():
        raise SystemExit(f"ERROR: wham failed in {workdir} (see wham.log):\n  {' '.join(cmd)}\n{r.stderr[-800:]}")
    z, F, e = [], [], []
    for line in out.read_text().splitlines():
        if line.startswith("#"):
            continue
        s = line.split()
        try:
            a, b = float(s[0]), float(s[1])
        except (ValueError, IndexError):
            continue
        if np.isfinite(b) and abs(b) < 9e5:
            z.append(a); F.append(b); e.append(float(s[2]) if len(s) > 2 and abs(float(s[2])) < 9e5 else 0.0)
    return np.array(z), np.array(F), np.array(e)


# ----------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-project", nargs="+", required=True, help="pmf_project folder(s)")
    ap.add_argument("-label", nargs="+", default=None)
    ap.add_argument("-meta", nargs="+", default=None, help="metadata file per project (default: found)")
    ap.add_argument("-wham", default=None, help="wham binary (default: wham on PATH, else ~/wham/build/wham)")
    ap.add_argument("-engine", choices=["wham", "python"], default="wham")
    ap.add_argument("-time", choices=["auto", "column", "rows"], default="auto",
                    help="time of each line: from the first column of the window files (ps) or from rows x DUMPFREQ*dt; "
                         "auto uses the column when it is a clean, increasing time in ps")
    ap.add_argument("-ns_per_row", type=float, default=None,
                    help="ns between rows of the window files (default: DUMPFREQ*dt of pmf_window.in)")
    ap.add_argument("-discard", type=float, default=0.0, help="ns dropped at the start of each window")
    ap.add_argument("-cuts", nargs="+", type=float, default=[0.4, 0.8, 1.2, 1.6, 2.0],
                    help="end times (ns) of the growing slices; each starts at -discard")
    ap.add_argument("-radius", action="store_true",
                    help="add a panel with the pore radius of each run's start structure (pmf_start_frames/window_01.rst)")
    ap.add_argument("-allow_short", action="store_true",
                    help="allow slices longer than the shortest window; shorter windows then use all their data")
    ap.add_argument("-halves", action="store_true", help="also run the two halves of the data (0-1 and 1-2 ns)")
    ap.add_argument("-hist_min", type=float, default=None)
    ap.add_argument("-hist_max", type=float, default=None)
    ap.add_argument("-bin_width", type=float, default=0.1)
    ap.add_argument("-bins", type=int, default=None)
    ap.add_argument("-tol", type=float, default=1e-6)
    ap.add_argument("-temp", type=float, default=310.0)
    ap.add_argument("-mc", type=int, default=0, help="Monte-Carlo bootstrap trials for the full slice (wham only)")
    ap.add_argument("-start", "-zero_at", dest="start", nargs="+", default=["radius:1.4"],
                    help="zero of every curve, as pore_radius.py -start: radius:1.4 (default) | radius:min | "
                         "a ring (SF, Glu, Asn, HBC, Gloop_up, Gloop_low) | a z value; one or one per project")
    ap.add_argument("-radius-run", dest="radius_run", type=int, default=5)
    ap.add_argument("-nocrop", action="store_true", help="keep the part of every curve above the zero")
    ap.add_argument("-end", nargs="+", default=["HBC-3"],
                    help="where every curve stops: a ring with an offset in A (HBC-3 = 3 A below the HBC, the default), "
                         "a ring (HBC, Gloop_up, ...), a residue group res:143,468,792,1117 (centre of mass of all "
                         "its atoms in each run's own structure; add @bb for backbone only), a z value, or none; "
                         "one or one per project")
    ap.add_argument("-case", nargs="+", default=["auto"], choices=["auto", "g12", "g2", "ml", "gat"],
                    help="ring residue set, one or one per project (auto: g2 if the path has /G2/, else g12)")
    ap.add_argument("-prmtop", nargs="+", default=None,
                    help="topology per project (default: <project>/com_4fs.prmtop)")
    ap.add_argument("-rst", nargs="+", default=None,
                    help="seed structure per project (default: <project>/pmf_start_frames/window_01.rst)")
    ap.add_argument("-pull_rst", nargs="+", default=None,
                    help="pull restraint with the igr2 reference atoms (default: <project>/smd/smd_pull.rst)")
    ap.add_argument("-mark", nargs="*", default=[], help="extra name=z pairs reported in the summary")
    ap.add_argument("-out", default="pmf_convergence")
    ap.add_argument("-fontscale", type=float, default=1.3)
    a = ap.parse_args()

    labels = a.label or [Path(p).parent.name for p in a.project]
    if len(labels) != len(a.project):
        raise SystemExit("ERROR: one -label per -project")
    wham_bin = os.path.expanduser(a.wham) if a.wham else (shutil.which("wham") or os.path.expanduser("~/wham/build/wham"))
    if Path(wham_bin).is_file():
        wham_bin = str(Path(wham_bin).resolve())        # wham runs inside the slice folders
    elif shutil.which(wham_bin):
        wham_bin = shutil.which(wham_bin)
    elif a.engine == "wham":
        raise SystemExit(f"ERROR: wham binary not found ({wham_bin}); pass -wham or use -engine python")
    marks = {}
    for m in a.mark:
        k, v = m.split("=")
        marks[k] = float(v)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    summary, drift, curves, rings, geos, zeros, ends = [], [], {}, {}, {}, {}, {}
    cases = a.case if len(a.case) == len(a.project) else a.case * len(a.project)
    for pi, (proj, lab) in enumerate(zip(a.project, labels)):
        proj = Path(proj)
        print(f"\n=== {lab}  ({proj})")
        case = cases[pi]
        if case == "auto":
            case = "g2" if re.search(r"(^|/)G2(/|$)", str(proj.resolve())) else "g12"
        pick = lambda lst: (lst[pi] if len(lst) == len(a.project) else lst[0]) if lst else None
        lm, info, geo = landmarks(proj, case, pick(a.prmtop), pick(a.rst), pick(a.pull_rst))
        geos[lab] = geo
        print(f"  rings ({case}): {info}")
        lm = dict(lm or {})
        if lm:
            print("  " + ", ".join(f"{k} {v:.2f}" for k, v in lm.items()) + "  (A on the pull coordinate)")
        lm.update(marks)
        rings[lab] = lm
        meta = Path(a.meta[pi]) if a.meta else find_meta(proj)
        rows = read_meta(meta)
        missing = [r[0] for r in rows if not r[0].is_file()]
        if missing:
            raise SystemExit(f"ERROR: {len(missing)} window files of {meta} not found, e.g. {missing[0]}")
        dt, src = (a.ns_per_row, "-ns_per_row") if a.ns_per_row else ns_per_row(proj)
        if not dt:
            raise SystemExit(f"ERROR: cannot read DUMPFREQ/dt from pmf_window.in in {proj}; pass -ns_per_row")
        data = [read_series(r[0]) for r in rows]
        times, how_t = [], set()
        for d in data:
            t_rows = np.arange(1, len(d) + 1) * dt
            t_ns, h = t_rows, "rows"
            if a.time != "rows" and len(d) > 3:
                c0 = d[:, 0]
                df = np.diff(c0)
                step = float(np.median(df))
                ok = bool(np.all(df > 0)) and 0.5 <= (step / 1000.0) / dt <= 100
                if ok or a.time == "column":
                    t_ns, h = (c0 - c0[0] + step) / 1000.0, "column"
            times.append(t_ns)
            how_t.add(h)
        lens = np.array([t[-1] if len(t) else 0 for t in times])
        print(f"  time of each line from: {'/'.join(sorted(how_t))}" + ("" if how_t == {"column"} else
              f" (rows x {dt * 1e3:.3f} ps)"))
        centres = [r[1] for r in rows]
        ks = [r[2] for r in rows]
        print(f"  metadata {meta}  ({len(rows)} windows, k {sorted(set(ks))})")
        print(f"  {dt * 1e3:.3f} ps per row ({src}); window length {lens.min():.3f}-{lens.max():.3f} ns")
        # each run uses the slices its data allows: a slice longer than the shortest window is skipped,
        # unless -allow_short: then slices go up to the LONGEST window and a shorter window simply
        # contributes all its data (e.g. only windows 10-12 extended to 10 ns, the rest 5 ns)
        t_have = float(lens.max() if a.allow_short else lens.min())
        if a.allow_short and lens.max() - lens.min() > 0.01:
            print(f"  NOTE -allow_short: windows are {lens.min():.2f}-{lens.max():.2f} ns; in slices longer than "
                  f"{lens.min():.2f} ns only the longer windows add data")
        cuts_run = [c for c in a.cuts if c <= t_have + 0.01]
        if len(cuts_run) < len(a.cuts):
            print(f"  NOTE windows are {t_have:.2f} ns: slices to "
                  + ", ".join(f"{c:g}" for c in a.cuts if c > t_have + 0.01) + " ns skipped for this run")
        if not cuts_run:
            raise SystemExit(f"ERROR: windows of {lab} are only {t_have:.2f} ns, shorter than every -cuts value")
        lo = a.hist_min if a.hist_min is not None else min(centres) - 1.0
        hi = a.hist_max if a.hist_max is not None else max(centres) + 1.0
        nb = a.bins or int(round((hi - lo) / a.bin_width))
        print(f"  WHAM {a.engine}: {lo:.3f} to {hi:.3f}, {nb} bins, tol {a.tol}, T {a.temp}")

        cuts = [c for c in cuts_run if c > a.discard + 1e-9]
        if len(cuts) < len(cuts_run):
            print(f"  NOTE slices ending at or before -discard {a.discard:g} ns skipped: "
                  + ", ".join(f"{c:g}" for c in cuts_run if c <= a.discard + 1e-9))
        t_end_run = max(cuts)
        ends[lab] = t_end_run
        slices = [(f"{a.discard:g}-{c:g}ns", a.discard, c, "growing") for c in cuts]
        if a.halves:
            mid = 0.5 * (a.discard + t_end_run)
            slices += [(f"half1_{a.discard:g}-{mid:g}ns", a.discard, mid, "half"),
                       (f"half2_{mid:g}-{t_end_run:g}ns", mid, t_end_run, "half")]
        pdir = out / re.sub(r"[^A-Za-z0-9._-]+", "_", lab)
        pdir.mkdir(exist_ok=True)
        res = {}
        for name, t0, t1, kind in slices:
            wd = pdir / f"work_{name}"
            wd.mkdir(exist_ok=True)
            files = []
            for i, d in enumerate(data):
                sel = (times[i] > t0 + 1e-9) & (times[i] <= t1 + 1e-9)
                f = wd / f"w{i + 1:03d}.dat"
                np.savetxt(f, d[sel], fmt="%.4f")
                files.append(f)
            mc = a.mc if (kind == "growing" and t1 == t_end_run and a.engine == "wham") else 0
            z, F, e = run_wham(a.engine, wham_bin, wd, files, centres, ks, lo, hi, nb, a.temp, a.tol, mc)
            np.savetxt(pdir / f"pmf_{name}.dat", np.column_stack([z, F, e]), fmt="%.5f",
                       header=f"{lab} {name}: windows {t0}-{t1} ns, WHAM {a.engine} {lo} {hi} {nb} {a.tol} {a.temp}\n"
                              f"z F err (F zero as written by WHAM)")
            res[name] = (z, F, e, kind)
            print(f"  {name:<22} {len(z)} bins  -> {pdir / f'pmf_{name}.dat'}")

        # window drift: mean of each window in the two halves
        mid = 0.5 * (a.discard + t_end_run)
        for (f, c, k, _), d, t in zip(rows, data, times):
            s1 = (t > a.discard) & (t <= mid)
            s2 = (t > mid) & (t <= t_end_run + 1e-9)
            m1 = d[s1, 1].mean() if s1.any() else np.nan
            m2 = d[s2, 1].mean() if s2.any() else np.nan
            drift.append(dict(label=lab, window=str(Path(f.parent.name) / f.name), centre=c, mean_half1=f"{m1:.3f}", mean_half2=f"{m2:.3f}",
                              shift=f"{m2 - m1:.3f}", sd=f"{d[s1 | s2, 1].std():.3f}"))

        # zero as pore_radius.py -start
        st = pick(a.start).strip()
        if st.lower().startswith("radius:"):
            if geo is None:
                raise SystemExit(f"ERROR: -start {st} needs the seed structure; {info}")
            zr, rr = geo["radius_z"], geo["radius"]
            above = zr >= geo["hbc_rel"]                   # look for it between the HBC and the SF
            what = st.split(":", 1)[1]
            z0 = None
            if what != "min":
                z0 = radius_crossing(zr[above], rr[above], float(what), run=a.radius_run)
            if z0 is None:
                if what != "min":
                    print(f"  !! radius never reaches {what} A with sustained opening: using the constriction")
                z0 = float(zr[above][np.argmin(rr[above])])
                how = "pore constriction"
            else:
                how = f"pore radius reaches {float(what):.2f} A below the SF"
        elif st in rings[lab]:
            z0, how = float(rings[lab][st]), f"{st} ring"
        else:
            z0, how = float(st), "given z"
        zeros[lab] = (z0, how)
        print(f"  PMF zero at z = {z0:.3f} ({how})" + ("" if a.nocrop else ", curves cropped above it"))
        en = pick(a.end).strip()
        z_end, end_how = None, "no end"
        if en.lower() != "none":
            m_ = re.fullmatch(r"([A-Za-z_]+)\s*([+-]\s*[\d.]+)?", en)
            g_ = re.fullmatch(r"res:([\d,]+)(?:@(bb|all))?", en)
            if g_:
                if geo is None:
                    raise SystemExit(f"ERROR: -end {en} needs the structure of {lab}; {info}")
                resids = [int(x) for x in g_.group(1).split(",") if x]
                natom = len(geo["names"])
                idx = np.concatenate([np.arange(geo["ptr"][r - 1] - 1, geo["ptr"][r] - 1 if r < len(geo["ptr"]) else natom)
                                      for r in resids])
                if g_.group(2) == "bb":
                    idx = np.array([i for i in idx if geo["names"][i] in ("N", "CA", "C", "O")])
                mm = geo["mass"][idx]
                z_end = float((geo["xyz"][idx, 2] * mm).sum() / mm.sum()) - geo["z_ref"]
                nm_ = "/".join(sorted({geo["labels"][r - 1] for r in resids}))
                end_how = (f"centre of mass of residues {','.join(map(str, resids))} ({nm_}, "
                           f"{'backbone' if g_.group(2) == 'bb' else 'all atoms'})")
            elif m_ and m_.group(1) in rings[lab]:
                off = float(m_.group(2).replace(" ", "")) if m_.group(2) else 0.0
                z_end = rings[lab][m_.group(1)] + off
                end_how = f"{abs(off):g} A {'below' if off < 0 else 'above'} the {m_.group(1)}" if off else f"at the {m_.group(1)}"
            else:
                z_end, end_how = float(en), "given z"
            print(f"  PMF end at z = {z_end:.3f} ({end_how}), curves cut below it")
        al = {}
        for name, (z, F, e, kind) in res.items():
            o = np.argsort(z)
            zz, FF, ee = z[o], F[o] - np.interp(z0, z[o], F[o]), e[o]
            if not a.nocrop:
                keep = zz <= z0
                zz, FF, ee = zz[keep], FF[keep], ee[keep]
            if z_end is not None:
                keep = zz >= z_end
                zz, FF, ee = zz[keep], FF[keep], ee[keep]
            al[name] = (zz, FF, ee, kind)
        curves[lab] = al
        grow = [n for n, v in al.items() if v[3] == "growing"]
        zg = np.linspace(max(v[0].min() for v in al.values()), min(v[0].max() for v in al.values()), 400)
        on = lambda n: np.interp(zg, al[n][0], al[n][1])
        d_last = np.max(np.abs(on(grow[-1]) - on(grow[-2]))) if len(grow) > 1 else np.nan
        halves = [n for n, v in al.items() if v[3] == "half"]
        d_half = np.max(np.abs(on(halves[0]) - on(halves[1]))) if len(halves) == 2 else np.nan
        for name, (z, F, e, kind) in al.items():
            sel = z <= z0
            row = dict(label=lab, slice=name, kind=kind, zero_at=f"{z0:.2f}", end_at=f"{z_end:.2f}" if z_end is not None else "",
                       F_max=f"{F[sel].max():.2f}", z_at_max=f"{z[sel][np.argmax(F[sel])]:.2f}",
                       F_at_zmin=f"{F[0]:.2f}", zmin=f"{z[0]:.2f}")
            for mk, mz in rings[lab].items():
                row[f"F_at_{mk}"] = f"{np.interp(mz, z, F):.2f}" if z[0] <= mz <= z[-1] else ""
            g_ = lambda k: np.interp(rings[lab][k], z, F) if k in rings[lab] and z[0] <= rings[lab][k] <= z[-1] else None
            if g_("Glu") is not None and g_("Asn") is not None:
                row["cavity_dG_Glu_to_Asn"] = f"{g_('Asn') - g_('Glu'):.2f}"
            if g_("Asn") is not None and g_("HBC") is not None:
                row["below_Asn_dG_Asn_to_HBC"] = f"{g_('HBC') - g_('Asn'):.2f}"
            if g_("HBC") is not None and z_end is not None and z[0] <= z_end + 0.15:
                row["HBC_to_end_dG"] = f"{F[0] - g_('HBC'):.2f}"
            if g_("HBC") is not None and g_("Gloop_up") is not None:
                row["HBC_to_Gloop_up_dG"] = f"{g_('Gloop_up') - g_('HBC'):.2f}"
            if e.any():
                row["err_at_max"] = f"{e[sel][np.argmax(F[sel])]:.2f}"
            summary.append(row)
        summary.append(dict(label=lab, slice="max |dF| last two growing slices", F_max=f"{d_last:.2f}"))
        if a.halves:
            summary.append(dict(label=lab, slice="max |dF| half1 vs half2", F_max=f"{d_half:.2f}"))
        print(f"  largest change between the last two growing slices: {d_last:.2f} kcal/mol"
              + (f"; between the halves: {d_half:.2f} kcal/mol" if a.halves else ""))

    def write(name, rows):
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with open(out / name, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)
    write("convergence_summary.csv", summary)
    write("window_drift.csv", drift)

    # figure in the style of pore_radius.py: one panel per run (all slices) and the final PMFs
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fs = a.fontscale
    plt.rcParams.update({"font.size": 10 * fs, "axes.labelsize": 13 * fs, "axes.titlesize": 12 * fs,
                         "legend.fontsize": 10 * fs, "xtick.labelsize": 11 * fs, "ytick.labelsize": 11 * fs,
                         "figure.titlesize": 14 * fs})
    base = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b"]
    LM = [("Glu", "Glu", "--"), ("Asn", "Asn/Asp", "-."), ("HBC", "HBC", ":"), ("Gloop_low", "G-loop", ":")]
    n = len(curves)
    has_r = a.radius and any(g is not None for g in geos.values())   # -radius: add the pore-radius panel
    has_fin = n > 1                                 # the "final PMFs together" panel only with 2+ runs
    ncol = n + (1 if has_fin else 0) + (1 if has_r else 0)
    ratios = [1.2] * n + ([1.4] if has_fin else []) + ([1.0] if has_r else [])
    fig, axes = plt.subplots(1, ncol, figsize=(3.4 * sum(ratios) * fs / 1.3 + 1.5, 7.5 * fs / 1.3), sharey=True,
                             gridspec_kw=dict(width_ratios=ratios), squeeze=False)
    axes = axes[0]
    ax_fin = axes[n] if has_fin else None
    ax_r = axes[n + (1 if has_fin else 0)] if has_r else None
    zlo = min(v[0].min() for al in curves.values() for v in al.values())
    zhi = max(zeros[l][0] for l in curves) + (1.5 if not a.nocrop else 4)

    def lines(ax, lab, color, label_it):
        for key, name, ls in LM:
            if key in rings[lab] and zlo <= rings[lab][key] <= zhi:
                ax.axhline(rings[lab][key], color=color, ls=ls, lw=1.0 * fs, alpha=0.7)
                if label_it:
                    ax.annotate(name, xy=(0.98, rings[lab][key]), xycoords=("axes fraction", "data"), ha="right",
                                va="bottom", fontsize=11 * fs, color="#333333", fontweight="bold")

    def band(ax):
        b = [(rings[l]["Glu"], rings[l]["Asn"]) for l in curves if "Glu" in rings[l] and "Asn" in rings[l]]
        if b:
            ax.axhspan(float(np.mean([x[1] for x in b])), float(np.mean([x[0] for x in b])), color="#cfe8d4",
                       alpha=0.7, zorder=0)

    for j, (lab, al) in enumerate(curves.items()):
        ax = axes[j]
        band(ax)
        grow = [k for k, v in al.items() if v[3] == "growing"]
        col = np.array(matplotlib.colors.to_rgb(base[j % len(base)]))
        for i, g in enumerate(grow):
            w = 0.25 + 0.75 * (i + 1) / len(grow)          # light (shortest) -> full colour (all data)
            ax.plot(al[g][1], al[g][0], color=1 - w * (1 - col), lw=1.6 * fs, label=g.replace("ns", " ns"))
        lines(ax, lab, base[j % len(base)], True)
        ax.set_title(lab)
        ax.set_xlabel("PMF (kcal/mol)")
        ax.legend(framealpha=0.85, loc="lower left")
        ax.grid(alpha=0.3)
        full = grow[-1]
        if has_fin:
            ax_fin.plot(al[full][1], al[full][0], color=base[j % len(base)], lw=1.6 * fs,
                        label=f"{lab} ({a.discard:g}-{ends[lab]:g} ns)" if len(set(ends.values())) > 1 else lab)
            lines(ax_fin, lab, base[j % len(base)], j == 0)
        if has_r and geos[lab] is not None:
            g = geos[lab]
            sel = (g["radius_z"] >= zlo - 0.5) & (g["radius_z"] <= zhi + 4)
            ax_r.plot(g["radius"][sel], g["radius_z"][sel], color=base[j % len(base)], lw=1.6 * fs, label=lab)
            lines(ax_r, lab, base[j % len(base)], j == 0)
    if has_fin:
        band(ax_fin)
        if len(set(ends.values())) == 1:
            ax_fin.set_title(f"PMF ({a.discard:g}-{max(ends.values()):g} ns)")
        else:
            ax_fin.set_title("PMF, all data of each run")
        ax_fin.set_xlabel("PMF (kcal/mol)")
        ax_fin.legend(framealpha=0.85, loc="lower left")
        ax_fin.grid(alpha=0.3)
    if has_r:
        band(ax_r)
        ax_r.set_title("Pore radius")
        ax_r.set_xlabel("Pore radius (Å)")
        ax_r.set_xlim(left=0)
        ax_r.grid(alpha=0.3)
    ref_res = None
    for g in geos.values():
        if g is not None:
            ref_res = sorted({int(np.searchsorted(g["ptr"], i + 1, side="right")) for i in g.get("ref_idx", [])})
    axes[0].set_ylabel("z (Å)\ndistance from reference group" + (" " + ",".join(map(str, ref_res)) if ref_res else ""))
    axes[0].set_ylim(zlo - 1, zhi + (3 if has_r else 0))
    fig.suptitle(" / ".join(curves) + " — convergence", fontweight="bold", fontsize=12 * fs)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(out / "convergence.png", dpi=150)
    print(f"\nwrote {out}/convergence_summary.csv, window_drift.csv, convergence.png and the pmf_*.dat files")


if __name__ == "__main__":
    main()
