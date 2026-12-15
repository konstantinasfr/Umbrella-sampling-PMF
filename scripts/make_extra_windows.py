#!/usr/bin/env python3
"""
make_extra_windows.py - add umbrella windows to an existing PMF (e.g. G2 RUN14) to close sampling gaps.

Run inside the pmf_project folder of the run. For every new window it
  - copies an existing restraint file and changes only the pulled-ion block (the first &rst):
    centre r2=r3 and force constant rk2=rk3; everything else (igr1, igr2, any other blocks) is kept
  - takes the final restart of a neighbouring window as the starting structure
and writes them into a separate folder (default extra/), with its own pmf_window.in and
run_pmf_local.sh, so the original windows are never touched.

USAGE
  python3 make_extra_windows.py                       # RUN14 defaults below
  python3 make_extra_windows.py -add 39.4:10:3 38.9:10:3 -ns 5 -out extra
     each -add item is  CENTRE:RK2:FROM_WINDOW
"""
import argparse
import glob
import os
import re
import shutil
from pathlib import Path

RUN14 = ["39.4:10:3", "38.9:10:3", "38.4:10:4", "37.3:10:4", "34.4:2.5:8"]


def first_block(text):
    i = text.index("&rst")
    j = text.index("/", i)
    return i, j


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-add", nargs="+", default=RUN14, help="CENTRE:RK2:FROM_WINDOW for each new window")
    ap.add_argument("-ns", type=float, default=5.0, help="ns per new window (default 5)")
    ap.add_argument("-dt", type=float, default=None, help="time step in ps (default: read from pmf_window.in)")
    ap.add_argument("-out", default="extra", help="output folder (default extra/)")
    a = ap.parse_args()

    rst_files = sorted(glob.glob("restraints/window_*.RST"))
    if not rst_files:
        raise SystemExit("ERROR: no restraints/window_*.RST here - run this inside pmf_project/")
    for f in ("pmf_window.in", "run_pmf_local.sh"):
        if not Path(f).is_file():
            raise SystemExit(f"ERROR: {f} not found here")
    template = Path(rst_files[0]).read_text()

    win_in = Path("pmf_window.in").read_text()
    dt = a.dt
    if dt is None:
        m = re.search(r"\bdt\s*=\s*([\d.]+)", win_in)
        dt = float(m.group(1))
    nstlim = int(round(a.ns * 1000 / dt))

    out = Path(a.out)
    if out.exists():
        raise SystemExit(f"ERROR: {out}/ already exists - remove it or use -out another_name")
    (out / "restraints").mkdir(parents=True)
    (out / "pmf_start_frames").mkdir()

    print(f"template restraint : {rst_files[0]}")
    print(f"window length      : {a.ns:g} ns = nstlim {nstlim} at dt {dt}\n")
    print(f"{'new':<6}{'centre':>8}{'rk2':>6}  start structure")
    for k, item in enumerate(a.add, start=1):
        centre, rk, src = item.split(":")
        centre, rk, src = float(centre), float(rk), int(src)
        i, j = first_block(template)
        blk = template[i:j]
        for key, val in (("r2", centre), ("r3", centre), ("rk2", rk), ("rk3", rk)):
            blk, n = re.subn(rf"(?<![\w.]){key}\s*=\s*[-+\d.eE]+", f"{key}={val:.3f}", blk, count=1)
            if n != 1:
                raise SystemExit(f"ERROR: could not find {key}= in the first &rst block of {rst_files[0]}")
        text = template[:i] + blk + template[j:]
        name = f"window_{k:02d}_{centre:.3f}A"
        (out / "restraints" / f"{name}.RST").write_text(text)

        srcdir = sorted(glob.glob(f"windows/window_{src:02d}_*"))
        if not srcdir:
            raise SystemExit(f"ERROR: windows/window_{src:02d}_* not found")
        restarts = [r for r in glob.glob(f"{srcdir[0]}/*.ncrst") + glob.glob(f"{srcdir[0]}/*.rst7")]
        if not restarts:
            raise SystemExit(f"ERROR: no restart (.ncrst) in {srcdir[0]}")
        newest = max(restarts, key=os.path.getmtime)
        shutil.copy2(newest, out / "pmf_start_frames" / f"window_{k:02d}.rst")
        print(f"{k:02d}    {centre:8.3f}{rk:6g}  {newest}")

    new_in = re.sub(r"\bnstlim\s*=\s*\d+", f"nstlim={nstlim}", win_in, count=1)
    if not new_in.endswith("\n"):
        new_in += "\n"
    (out / "pmf_window.in").write_text(new_in)
    shutil.copy2("run_pmf_local.sh", out / "run_pmf_local.sh")
    prm = Path("com_4fs.prmtop").resolve()
    os.symlink(prm, out / "com_4fs.prmtop")

    print(f"\nwrote {out}/restraints/ ({len(a.add)} files), {out}/pmf_start_frames/, "
          f"{out}/pmf_window.in, {out}/run_pmf_local.sh, {out}/com_4fs.prmtop -> {prm}")
    print(f"\nrun:  cd {out} && nohup bash run_pmf_local.sh > windows.log 2>&1 &")
    print("WHAM: k in the metadata = 2 x rk2 (20 for rk2=10, 5 for rk2=2.5)")


if __name__ == "__main__":
    main()
