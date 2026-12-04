#!/usr/bin/env python3
"""
check_gate.py - is the pore open below the Asn/Asp ring in a candidate start frame?

Run BEFORE the pull and the windows, on any frame you might start from.
Uses the same pore-radius code as pmf_convergence.py (keep both files in the same folder).

For each frame it prints the narrowest pore radius between the Asn/Asp ring and 2 A below the HBC,
where it is (relative to the HBC), the radius at the HBC, and OPEN / NARROW / CLOSED.
For reference: G12 f692 (open, ~9 kcal/mol at the HBC) had 2.45 A at the HBC;
               G12 f1287 (narrow, ~21 kcal/mol) had 1.1 A just above the HBC. A bare K+ is ~1.3 A.

USAGE
  python3 check_gate.py -p com_4fs.prmtop -c frame_692.rst frame_1287.rst
  python3 check_gate.py -p com_4fs.prmtop -c frames/*.rst -case g12 -open 2.3 -csv gates.csv -plot gates.png
"""
import argparse
from pathlib import Path

import numpy as np

from pmf_convergence import RESIDUES, AA, read_prmtop, read_coords, pore_profile


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-p", "--prmtop", required=True)
    ap.add_argument("-c", "--frames", nargs="+", required=True, help="restart files (.rst/.rst7/.ncrst)")
    ap.add_argument("-case", default="g12", choices=sorted(RESIDUES))
    ap.add_argument("-open", type=float, default=2.3, help="narrowest radius (A) counted as OPEN (default 2.3)")
    ap.add_argument("-closed", type=float, default=1.5, help="below this the gate counts as CLOSED (default 1.5)")
    ap.add_argument("-csv", default=None)
    ap.add_argument("-plot", default=None, help="png with the radius profile of every frame")
    a = ap.parse_args()

    names, labels, ptr, mass = read_prmtop(a.prmtop)
    natom = len(names)
    R = RESIDUES[a.case]

    def centre(xyz, resids):
        idx = np.concatenate([np.arange(ptr[r - 1] - 1, ptr[r] - 1 if r < len(ptr) else natom) for r in resids])
        return xyz[idx].mean(axis=0)

    prot = np.concatenate([np.arange(ptr[r] - 1, ptr[r + 1] - 1 if r + 1 < len(ptr) else natom)
                           for r in range(len(labels)) if labels[r] in AA])
    rows, profiles = [], []
    print(f"{'frame':<34}{'narrowest':>10}{'at (A from HBC)':>17}{'at HBC':>9}  gate")
    for f in a.frames:
        xyz = read_coords(f, natom)
        sf, hbc, asn = centre(xyz, R["SF"]), centre(xyz, R["HBC"]), centre(xyz, R["Asn"])
        low = centre(xyz, R["Gloop_low"])
        d = (sf - hbc) / np.linalg.norm(sf - hbc)
        z, r = pore_profile(xyz, prot, names, low[2] - 1.0, sf[2] + 1.0, hbc, d)
        zh = z - hbc[2]                                   # relative to the HBC
        za = asn[2] - hbc[2]
        sel = (zh <= za) & (zh >= -2.0)                   # Asn/Asp ring down to 2 A below the HBC
        i = int(np.argmin(r[sel]))
        rmin, zmin = float(r[sel][i]), float(zh[sel][i])
        r_hbc = float(np.interp(0.0, zh[::-1] if zh[0] > zh[-1] else zh, r[::-1] if zh[0] > zh[-1] else r))
        gate = "OPEN" if rmin >= a.open else ("CLOSED" if rmin < a.closed else "NARROW")
        print(f"{Path(f).name:<34}{rmin:10.2f}{zmin:17.1f}{r_hbc:9.2f}  {gate}")
        rows.append(dict(frame=f, narrowest=round(rmin, 3), at_from_hbc=round(zmin, 2), radius_at_hbc=round(r_hbc, 3),
                         gate=gate))
        profiles.append((Path(f).name, zh, r, za))

    if a.csv:
        import csv
        with open(a.csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"wrote {a.csv}")
    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(4.5, 6.5))
        for name, zh, r, za in profiles:
            ax.plot(r, zh, lw=1.5, label=name)
        ax.axhline(0, color="k", ls=":", lw=1); ax.text(0.1, 0.15, "HBC", fontsize=9)
        ax.axhline(np.mean([p[3] for p in profiles]), color="k", ls="-.", lw=1)
        ax.text(0.1, np.mean([p[3] for p in profiles]) + 0.15, "Asn/Asp", fontsize=9)
        ax.axvline(a.open, color="green", ls="--", lw=0.8); ax.axvline(a.closed, color="red", ls="--", lw=0.8)
        ax.set_xlabel("pore radius (Å)"); ax.set_ylabel("z relative to the HBC (Å)"); ax.set_xlim(left=0)
        ax.legend(fontsize=8); ax.grid(alpha=0.3)
        fig.tight_layout(); fig.savefig(a.plot, dpi=200)
        print(f"wrote {a.plot}")


if __name__ == "__main__":
    main()
