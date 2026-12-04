#!/usr/bin/env python3
"""
find_original_frame.py
======================
You know a frame number in the stripped/processed trajectory (protein.nc) and
you need the EQUIVALENT frame in the original production files
(01_Prod1.mdcrd ... 05_Prod5.mdcrd).

Simple arithmetic fails whenever the stripped trajectory was written with a
stride, with an offset, or with a duplicated restart frame at each join. This
script does not assume any mapping -- it fingerprints the reference frame and
searches the originals for the frame that matches.

The fingerprint is a vector of INTERNAL DISTANCES between selected atoms
(default: evenly spaced CA atoms). Internal distances are invariant to
translation, rotation, centering, imaging and wrapping, so they survive
whatever cpptraj did to produce protein.nc -- unlike raw coordinates, which
do not.

USAGE
-----
    # search all five production files
    python3 find_original_frame.py \\
        -ref protein.nc -ref_top protein.prmtop -frame 5733 \\
        -top com_4fs.prmtop \\
        -traj 01_Prod1.mdcrd 02_Prod2.mdcrd 03_Prod3.mdcrd \\
              04_Prod4.mdcrd 05_Prod5.mdcrd

    # only file 5, narrowed to a window around the arithmetic guess
    python3 find_original_frame.py -ref protein.nc -ref_top protein.prmtop \\
        -frame 5733 -top com_4fs.prmtop -traj 05_Prod5.mdcrd \\
        -first 250 -last 350

    # if protein.nc uses the same topology as the originals
    python3 find_original_frame.py -ref protein.nc -frame 5733 \\
        -top com_4fs.prmtop -traj 05_Prod5.mdcrd

NOTE ON INDEXING
----------------
-frame is given in CPPTRAJ convention (1-based), and results are reported the
same way, so you can paste them straight into a trajin line. Use -zero_based
if your frame number came from MDAnalysis (ts.frame) instead.
"""

import argparse
import sys
from pathlib import Path

import numpy as np


def fingerprint(positions):
    """
    Rotation/translation-invariant fingerprint: distances from every selected
    atom to every other, flattened (upper triangle only).
    """
    d = np.linalg.norm(positions[:, None, :] - positions[None, :, :], axis=-1)
    iu = np.triu_indices(len(positions), k=1)
    return d[iu]


def detect_format(path):
    """
    AMBER files named .mdcrd are often actually NetCDF (ioutfm=1). Trust the
    magic bytes, not the extension: NetCDF classic starts with 'CDF', HDF5-
    backed NetCDF-4 starts with the HDF signature.
    """
    with open(path, "rb") as f:
        head = f.read(8)
    if head[:3] == b"CDF" or head[:8] == b"\x89HDF\r\n\x1a\n":
        return "NCDF"
    return None          # let MDAnalysis guess (real ASCII mdcrd, .nc, etc.)


def load(top, traj):
    import MDAnalysis as mda
    fmt = detect_format(traj)
    if fmt:
        return mda.Universe(top, str(traj), format=fmt), fmt
    return mda.Universe(top, str(traj)), "auto"


def pick_atoms(u, selection, n_atoms):
    ag = u.select_atoms(selection)
    if len(ag) == 0:
        raise SystemExit(f"ERROR: selection '{selection}' matched 0 atoms")
    if len(ag) <= n_atoms:
        return ag
    idx = np.linspace(0, len(ag) - 1, n_atoms).astype(int)
    return ag[idx]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-ref", required=True,
                    help="Processed trajectory you have the frame number for "
                         "(e.g. protein.nc)")
    ap.add_argument("-ref_top", default=None,
                    help="Topology for -ref. Defaults to -top if omitted.")
    ap.add_argument("-frame", required=True, type=int,
                    help="Frame number in -ref (1-based, cpptraj convention)")
    ap.add_argument("-zero_based", action="store_true",
                    help="Use if -frame came from MDAnalysis ts.frame (0-based)")
    ap.add_argument("-top", required=True,
                    help="Topology for the original files (e.g. com_4fs.prmtop)")
    ap.add_argument("-traj", nargs="+", required=True,
                    help="Original trajectory files, IN ORDER")
    ap.add_argument("-selection", default="name CA",
                    help="Atoms used for the fingerprint. Must exist in BOTH "
                         "topologies (default: 'name CA')")
    ap.add_argument("-n_atoms", type=int, default=60,
                    help="How many atoms to fingerprint on (default 60 -> 1770 "
                         "pairwise distances)")
    ap.add_argument("-first", type=int, default=None,
                    help="Only search from this frame onward (1-based, per file)")
    ap.add_argument("-last", type=int, default=None,
                    help="Only search up to this frame (1-based, per file)")
    ap.add_argument("-tol", type=float, default=0.05,
                    help="RMS fingerprint difference (A) below which a frame "
                         "counts as a match (default 0.05)")
    args = ap.parse_args()

    try:
        import MDAnalysis as mda
    except ImportError:
        raise SystemExit("ERROR: MDAnalysis required (e.g. `conda activate Amber`).")

    ref_top = args.ref_top or args.top
    ref_frame0 = args.frame if args.zero_based else args.frame - 1

    # ---- reference fingerprint ----
    print(f"Reference: {args.ref}  (topology {ref_top})")
    u_ref, fmt_ref = load(ref_top, args.ref)
    n_ref = len(u_ref.trajectory)
    print(f"  {n_ref} frames  (format: {fmt_ref})")
    if not (0 <= ref_frame0 < n_ref):
        raise SystemExit(f"ERROR: frame {args.frame} is outside {args.ref} "
                         f"(which has {n_ref} frames)")

    ag_ref = pick_atoms(u_ref, args.selection, args.n_atoms)
    print(f"  fingerprint on {len(ag_ref)} atoms matching '{args.selection}'")
    u_ref.trajectory[ref_frame0]
    fp_ref = fingerprint(ag_ref.positions.copy())

    # ---- originals ----
    print(f"\nTopology for originals: {args.top}")
    total_before = 0
    best = dict(score=np.inf)
    second = np.inf
    matches = []

    for path in args.traj:
        p = Path(path)
        if not p.is_file():
            print(f"  {p}: NOT FOUND -- skipped")
            continue

        u, fmt = load(args.top, p)
        n = len(u.trajectory)
        ag = pick_atoms(u, args.selection, args.n_atoms)
        if len(ag) != len(ag_ref):
            raise SystemExit(
                f"ERROR: selection gives {len(ag)} atoms in {p} but "
                f"{len(ag_ref)} in the reference. The two topologies do not "
                f"line up -- pick a -selection present in both, or reduce "
                f"-n_atoms.")

        lo = (args.first - 1) if args.first else 0
        hi = args.last if args.last else n

        print(f"\n  {p.name}: {n} frames (format: {fmt}), "
              f"searching {lo+1}..{min(hi, n)}")
        for i, ts in enumerate(u.trajectory[lo:hi], start=lo):
            fp = fingerprint(ag.positions.copy())
            score = float(np.sqrt(np.mean((fp - fp_ref) ** 2)))
            if score < best["score"]:
                second = best["score"]
                best = dict(score=score, file=p.name, frame_in_file=i + 1,
                            global_frame=total_before + i + 1)
            elif score < second:
                second = score
            if score <= args.tol:
                matches.append((p.name, i + 1, total_before + i + 1, score))

        total_before += n

    print(f"\nTotal frames across originals: {total_before}")

    if best["score"] == np.inf:
        raise SystemExit("ERROR: nothing searched.")

    print("\n" + "=" * 60)
    print("BEST MATCH")
    print("=" * 60)
    print(f"  file:            {best['file']}")
    print(f"  frame IN FILE:   {best['frame_in_file']}   <-- use this in trajin")
    print(f"  frame OVERALL:   {best['global_frame']}")
    print(f"  fingerprint RMS: {best['score']:.6f} A")
    print(f"  next best RMS:   {second:.6f} A")

    if best["score"] > args.tol:
        print(f"\n  WARNING: RMS {best['score']:.4f} is above -tol {args.tol}. "
              f"This may not be the same frame at all. Possible causes: the "
              f"processed trajectory was written with a stride you have not "
              f"accounted for, or these originals are not the ones it came from.")
    elif second < best["score"] * 3:
        print(f"\n  WARNING: the second-best frame scores {second:.6f}, close to "
              f"the best. The fingerprint is not discriminating well -- raise "
              f"-n_atoms or use a selection that moves more between frames.")
    else:
        print("\n  Unambiguous match.")

    if len(matches) > 1:
        print(f"\n  NOTE: {len(matches)} frames fell under -tol:")
        for f, fi, g, s in matches[:10]:
            print(f"    {f} frame {fi} (overall {g}), RMS {s:.6f}")

    print("\nExtract it with:")
    print(f"  cpptraj {args.top} <<EOF")
    print(f"  trajin {best['file']} {best['frame_in_file']} {best['frame_in_file']}")
    print(f"  trajout frame_{args.frame}.rst restart")
    print("  EOF")

    # ---- report the implied mapping, which is the real diagnostic ----
    stride = best["global_frame"] / args.frame if args.frame else 0
    print(f"\nImplied mapping: reference frame {args.frame} -> original frame "
          f"{best['global_frame']}  (ratio {stride:.4f})")
    if abs(stride - round(stride)) < 0.01 and round(stride) > 1:
        print(f"  -> protein.nc looks like it was written with stride "
              f"{round(stride)}. Multiply any reference frame by {round(stride)} "
              f"to get the original.")
    elif abs(stride - 1.0) < 0.01:
        print("  -> 1:1 mapping, no stride. Any mismatch was an off-by-one or "
              "a file-length assumption.")


if __name__ == "__main__":
    main()

'''
python3 find_original_frame.py \
  -ref protein.nc -frame 5377 \
  -top com_4fs.prmtop -traj 05_Prod4.mdcrd
'''