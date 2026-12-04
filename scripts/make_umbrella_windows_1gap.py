#!/usr/bin/env python3
"""
make_umbrella_windows.py  (v4)

Generates umbrella-sampling restraint files for a K+ ion pulled along z
relative to the centre of mass of a reference group, optionally tethering
one or more OTHER ions near specific residues, and optionally WALLING OFF
intruder ions so they cannot enter the pore from below.

WINDOW SPACING is the input; the window COUNT is derived from it.

Also emits, so these are never carried over stale by hand:
  - smd_pull.rst, with the SAME igr1/igr2 as the windows
  - the nstlim value for smd.in at the requested pull rate

─────────────────────────────────────────────────────────────────────────
HOLD RESTRAINT SYNTAX   (tether an ion NEAR something)

  -hold "ION : TARGET [TARGET ...] [: RADIUS]"

  Flat-bottomed, 3D distance, zero force inside RADIUS.

    -hold "2424: 748 780"                 all atoms of 748 and 780
    -hold "2424: 748@OD1,OD2"             only the coordinating atoms
    -hold "2424: 748 780 : 5.0"           per-ion radius override

  A multi-atom target is reduced to ONE distance, and how matters a lot.
  The default is ir6=0, centre of geometry: a carboxylate target is
  measured to the midpoint between OE1 and OE2, so an ion coordinating one
  oxygen at 2.7 A reads ~3.3 A. Budget for that when choosing RADIUS.

  -hold-ir6 1 switches to r^-6 averaging, which is dominated by the
  nearest atom of the group and so behaves more like a min-distance
  contact criterion. AMBER offers no true minimum. Keep the target group
  small if you use it: with two carboxylate oxygens the r^-6 value lands
  close to the real contact distance, but over all 15 atoms of a glutamate
  the far atoms dilute it badly (4.48 cog / 3.66 r^-6 / 2.68 true min in
  one measured case).

  The dry run prints all three numbers -- cog, r^-6 and the true minimum --
  so you can see which reduction your fence is actually being compared to.

─────────────────────────────────────────────────────────────────────────
BLOCK RESTRAINT SYNTAX   (keep an intruder ion OUT of the pore)

  -block "ION [: GROUP] [: GAP]"

  An EXCLUSION SPHERE: the ion must keep at least GAP Angstrom of plain
  3D distance from GROUP. rk3=0, so there is no penalty for being further
  away -- the ion is free to diffuse off into the cytoplasm and is only
  pushed if it comes closer than GAP. Since it cannot reach the pore
  without approaching GROUP, the sphere keeps it out.

    -block "2419"                                 default gap, vs -ref
    -block "2419 : 6.0"                           6 A sphere, vs -ref
    -block "2419 : 260,585,909,1234@CA : 5.0"     5 A around that ring

  Deliberately a 3D distance rather than a z-wall: with fxyz=0,0,1 it is
  not clear from AMBER's output whether the restrained value is signed or
  a magnitude, and the two possible forms of a z-wall fail in opposite
  directions depending on that. A 3D distance is non-negative either way.

  WHY THIS IS SAFE FOR THE PMF: a restraint that is never touched does
  zero work in every window, and a constant (zero) offset cancels out of
  a free energy difference. Set GAP below the ion's current distance (the
  dry run prints it), then check that column in the .dist afterwards to
  confirm it stayed quiet.

─────────────────────────────────────────────────────────────────────────
USAGE

  # measure first, write nothing
  python3 make_umbrella_windows.py -p com_4fs.prmtop -c frame_5377.rst \
      -ion "resid 2241 and name K+ K" \
      -ref "resid 258 583 907 1232 and name N CA C O" \
      --dry-run

  # four tethered cavity ions + two walled-off intruders
  python3 make_umbrella_windows.py -p com_4fs.prmtop -c frame_5377.rst \
      -ion "resid 2241 and name K+ K" \
      -ref "resid 258 583 907 1232 and name N CA C O" \
      -space 1.0 \
      -hold "2293: 748@OE1,OE2 : 3" \
      -hold "2238: 1073@OE1,OE2 : 3" \
      -hold "2246: 99@OE1,OE2 : 3" \
      -hold "2236: 424@OE1,OE2 : 3" \
      -block "2419" -block "2311"

  # write EVERYTHING for one run into a project folder (layout below)
  python3 make_umbrella_windows_1gap.py -p com_4fs.prmtop -c frame_234.rst \
      -ion "bynum 21567" -ref "resid 143 468 792 1117 and name N CA C O" \
      -end 1.0 -space 1.0 -rate 1.0 -dt 0.004 -window-ns 5 \
      -block-all "260,585,909,1234@CA : 5.0" -block-side any \
      --project pmf_project_5ns

PROJECT MODE (--project DIR)
  Writes, with this run's numbers already filled in:
    DIR/restraints/window_NN_<centre>A.RST    one per window
    DIR/seed/<frame>.rst                      copy of -c (never overwritten)
    DIR/com_4fs.prmtop                        symlink to -p (if not already there)
    DIR/smd/smd_pull.rst                      the pull (+ blocks/holds/drags)
    DIR/smd/pre_equil_2fs.in                  50 ps at 2 fs, DISANG -> window_01
    DIR/smd/continue_3fs.in                   75 ps at 3 fs, DISANG -> window_01
    DIR/smd/smd.in                            nstlim, dt, title, REST card, no jar
    DIR/smd/extract_window.py                 reads field 8 (the pulled distance)
    DIR/smd/run_smd_and_extract.sh            start/end/spacing of THIS grid
    DIR/pmf_window.in                         -window-ns per window at -dt
    DIR/run_pmf_local.sh                      runs all windows
  Then:  cd DIR/smd && bash run_smd_and_extract.sh
         cd DIR && nohup bash run_pmf_local.sh > windows.log 2>&1 &
  Existing files are not overwritten unless --overwrite is given.

NOTES
  - The pull restraint is always written FIRST, then holds, then blocks.
    AMBER appends one DUMPAVE value per restraint in file order, so with
    4 holds and 2 blocks the .dist layout is:
        field 7  = pulled ion z        <- run_wham_auto.py -zcol 7
        field 8  = pulled distance
        fields 9-12  = the four holds
        fields 13-14 = the two walls
  - Hold and block ENERGY never enters the PMF: WHAM reads only the pulled
    ion's z column and only unbiases the pull restraint named in the
    metadata file. The other ions still influence the PMF physically, by
    changing where the pulled ion spends time -- which is exactly why a
    wall that is never touched is preferable to a tether that is.
"""

import argparse
import re
import sys
from pathlib import Path

import numpy as np

try:
    import MDAnalysis as mda
except ImportError:
    raise SystemExit(
        "ERROR: MDAnalysis is required. Activate the env that has it "
        "(e.g. `conda activate Amber`) and try again."
    )


# ─────────────────────────────────────────────────────────────
#  Residue numbering converter (from analysis/converter.py)
# ─────────────────────────────────────────────────────────────

def to_pdb(resid: int, channel_type: str) -> str:
    ct = channel_type.upper().strip()

    if ct == "G2":
        END1, END2, END3, END4 = 328, 656, 984, 1312
        o = 54
        if   resid <= END1: return f"{resid + o}.2a"
        elif resid <= END2: return f"{resid - END1 + o}.2c"
        elif resid <= END3: return f"{resid - END2 + o}.2b"
        elif resid <= END4: return f"{resid - END3 + o}.2d"
    elif ct == "G12":
        END1, END2, END3, END4 = 326, 650, 975, 1300
        o1, o = 42, 54
        if   resid <= END1: return f"{resid + o1}.G1"
        elif resid <= END2: return f"{resid - END1 + o}.2b"
        elif resid <= END3: return f"{resid - END2 + o}.2a"
        elif resid <= END4: return f"{resid - END3 + o}.2c"
    elif ct in ("G12_ML", "ML"):
        END1, END2, END3, END4 = 326, 651, 976, 1300
        o1, o = 42, 53
        if   resid <= END1: return f"{resid + o1}.G1"
        elif resid <= END2: return f"{resid - END1 + 1 + o}.2c"
        elif resid <= END3: return f"{resid - END2 + 1 + o}.2a"
        elif resid <= END4: return f"{resid - END3 + 1 + o}.2b"
    elif ct in ("G12_GAT", "GAT"):
        END1, END2, END3, END4 = 324, 649, 974, 1300
        o1, o = 42, 54
        if   resid <= END1: return f"{resid + o}.2b"
        elif resid <= END2: return f"{resid - END1 + o}.2a"
        elif resid <= END3: return f"{resid - END2 + o}.2c"
        elif resid <= END4: return f"{resid - END3 + o1}.G1"

    return str(resid)


# ─────────────────────────────────────────────────────────────
#  Selection helpers
# ─────────────────────────────────────────────────────────────

# Atom names that can denote a potassium ion. Different builders/force-field
# ports write these differently: tleap/Amber ion libraries often give "K+",
# while CHARMM-GUI-derived and some converted topologies give plain "K".
# MDAnalysis treats "name K+ K" as "either of these names", so listing both
# makes every ion spec work regardless of which convention the prmtop uses.
ION_NAMES = "K+ K"

# Same idea for the -block-all pool, where a residue-name match also helps.
ION_POOL_SELECTION = "name K+ or name K or resname K+ or resname K"


def spec_to_selection(spec: str, is_ion: bool = False) -> str:
    """
      "748"              -> "resid 748"
      "748@OD1,OD2"      -> "resid 748 and name OD1 OD2"
      "2424"   (is_ion)  -> "resid 2424 and name K+ K"
    """
    spec = spec.strip()
    m = re.match(r"^(\d+)(?:@(.+))?$", spec)
    if not m:
        raise SystemExit(
            f"ERROR: could not parse spec '{spec}'.\n"
            f"Expected a residue number, optionally with atom names, "
            f"e.g. '748' or '748@OD1,OD2'.")
    resid, atoms = m.groups()
    if atoms:
        names = " ".join(a.strip() for a in atoms.split(",") if a.strip())
        return f"resid {resid} and name {names}"
    if is_ion:
        return f"resid {resid} and name {ION_NAMES}"
    return f"resid {resid}"


def parse_hold(arg: str, default_r3: float):
    """
    "2424: 748 780"            -> (ion_spec, [target_specs], default_r3)
    "2424: 748 780 : 5.0"      -> (ion_spec, [target_specs], 5.0)
    """
    parts = [p.strip() for p in arg.split(":")]
    if len(parts) == 2:
        ion_spec, targets_str = parts
        r3 = default_r3
    elif len(parts) == 3:
        ion_spec, targets_str, r3_str = parts
        try:
            r3 = float(r3_str)
        except ValueError:
            raise SystemExit(f"ERROR: '{r3_str}' in -hold '{arg}' is not a number.")
    else:
        raise SystemExit(
            f"ERROR: could not parse -hold '{arg}'.\n"
            f"Expected  \"ION : TARGET [TARGET ...] [: RADIUS]\"\n"
            f"e.g.      -hold \"2424: 748 780\"")

    targets = targets_str.split()
    if not targets:
        raise SystemExit(f"ERROR: -hold '{arg}' lists no target residues.")
    return ion_spec, targets, r3


def group_spec_to_selection(spec: str) -> str:
    """
    A multi-residue group, optionally with atom names applied to all of them.

      "260,585,909,1234"       -> "resid 260 585 909 1234"
      "260,585,909,1234@CA"    -> "resid 260 585 909 1234 and name CA"
      "260, 585, 909, 1234@CA" -> same (whitespace tolerated)
    """
    spec = spec.strip()
    atoms = None
    if "@" in spec:
        spec, atom_str = spec.rsplit("@", 1)
        atoms = " ".join(a.strip() for a in atom_str.split(",") if a.strip())
    resids = [r.strip() for r in re.split(r"[,\s]+", spec) if r.strip()]
    for r in resids:
        if not re.fullmatch(r"\d+", r):
            raise SystemExit(
                f"ERROR: '{r}' is not a residue number in group spec '{spec}'.")
    sel = "resid " + " ".join(resids)
    if atoms:
        sel += f" and name {atoms}"
    return sel


def parse_block(arg: str, default_wall: float):
    """
    Returns (ion_spec, group_spec_or_None, wall_value).

      "2419"                              -> ('2419', None, default_wall)
      "2419 : -2.0"                       -> ('2419', None, -2.0)
      "2419 : 260,585,909,1234@CA"        -> ('2419', 'resid 260 ...', default_wall)
      "2419 : 260,585,909,1234@CA : -1.0" -> ('2419', 'resid 260 ...', -1.0)

    With no group, the wall is measured against the pull's -ref group and
    wall_value is an absolute z in that coordinate. With a group, the wall
    is measured against THAT group and wall_value is an OFFSET from it, so
    the wall tracks the protein instead of sitting at a fixed z.
    """
    parts = [p.strip() for p in arg.split(":")]

    def as_number(tok):
        try:
            return float(tok)
        except ValueError:
            return None

    if len(parts) == 1:
        return parts[0], None, default_wall

    if len(parts) == 2:
        n = as_number(parts[1])
        if n is not None:
            return parts[0], None, n
        return parts[0], group_spec_to_selection(parts[1]), default_wall

    if len(parts) == 3:
        n = as_number(parts[2])
        if n is None:
            raise SystemExit(
                f"ERROR: '{parts[2]}' in -block '{arg}' is not a number.")
        return parts[0], group_spec_to_selection(parts[1]), n

    raise SystemExit(
        f"ERROR: could not parse -block '{arg}'.\n"
        f"Expected one of:\n"
        f'  -block "2419"                              wall at the default, '
        f'vs -ref\n'
        f'  -block "2419 : -2.0"                       wall at z=-2.0, vs -ref\n'
        f'  -block "2419 : 260,585,909,1234@CA"        wall AT that group\n'
        f'  -block "2419 : 260,585,909,1234@CA : -1.0" wall 1 A BELOW that group')


def parse_drag(arg: str):
    """
    Returns (ion_spec, to_dz_or_None, frac_or_None).

      "2290"                  -> ('2290', None, None)
      "2290 : -5"             -> ('2290', -5.0, None)
      "2290 : -5 : 0.4"       -> ('2290', -5.0, 0.4)

    A missing target means "put it -drag-below Angstrom BELOW the -ref group",
    i.e. dz = -drag_below. A missing fraction means "derive it from
    -drag-rate", so the ion travels at a chosen speed rather than over a
    guessed slice of the run.
    """
    parts = [p.strip() for p in arg.split(":")]

    def num(tok, what):
        try:
            return float(tok)
        except ValueError:
            raise SystemExit(f"ERROR: '{tok}' in -drag '{arg}' is not a {what}.")

    if len(parts) == 1:
        return parts[0], None, None
    if len(parts) == 2:
        return parts[0], num(parts[1], "number"), None
    if len(parts) == 3:
        frac = num(parts[2], "fraction")
        if not 0 < frac <= 1:
            raise SystemExit(f"ERROR: fraction {frac} in -drag '{arg}' must be "
                             f"between 0 and 1.")
        return parts[0], num(parts[1], "number"), frac
    raise SystemExit(
        f"ERROR: could not parse -drag '{arg}'.\n"
        f'Expected "ION [: FINAL_DZ] [: FRACTION]", e.g.\n'
        f'  -drag "2290"              auto target, auto speed\n'
        f'  -drag "2290 : -5"         explicit target, auto speed\n'
        f'  -drag "2290 : -5 : 0.4"   both explicit')


def select_or_die(u, selection, label, expect_one=False):
    ag = u.select_atoms(selection)
    if len(ag) == 0:
        # Diagnose the failure instead of just reporting it. The usual causes
        # are (a) the resid exists but its atom is named differently, or
        # (b) the resid doesn't exist / isn't an ion at all. Re-select on the
        # resid alone to tell the two apart.
        hint = ""
        m = re.search(r"resid\s+(\d+)", selection)
        if m:
            resid = m.group(1)
            bare = u.select_atoms(f"resid {resid}")
            if len(bare) == 0:
                hint = (f"\n  resid {resid} does not exist in this topology at "
                        f"all -- check the residue number.")
            else:
                found_names = ", ".join(sorted(set(bare.names)))
                found_res = ", ".join(sorted(set(bare.resnames)))
                hint = (f"\n  resid {resid} DOES exist: {len(bare)} atom(s), "
                        f"resname(s) [{found_res}], atom name(s) [{found_names}]."
                        f"\n  The resid is fine but the atom name in the "
                        f"selection doesn't match. If this is an ion, add its "
                        f"name to ION_NAMES near the top of this script "
                        f"(currently '{ION_NAMES}').")
        raise SystemExit(
            f"ERROR: {label} matched 0 atoms:\n  '{selection}'{hint}\n"
            f"An empty group is written as an empty igr= list, which AMBER "
            f"does NOT flag as an error, so refusing to continue.")
    if expect_one and len(ag) != 1:
        names = ", ".join(sorted(set(ag.names)))
        raise SystemExit(
            f"ERROR: {label} matched {len(ag)} atoms, expected exactly 1:\n"
            f"  '{selection}'\n  atom names found: {names}")
    return ag


def describe(ag, channel, label, indent="  "):
    resids = sorted(set(int(r) for r in ag.resids))
    print(f"{indent}{label}: {len(ag)} atom(s), {len(resids)} residue(s)")
    for r in resids:
        sub = ag.select_atoms(f"resid {r}")
        resname = sub.resnames[0] if len(sub) else "?"
        names = ",".join(sorted(set(sub.names)))
        print(f"{indent}   resid {r:>5}  {resname:<4} -> {to_pdb(r, channel):<10} "
              f"[{len(sub)} atoms: {names}]")


def amber_idx(ag):
    """MDAnalysis is 0-based; AMBER igr= is 1-based."""
    return ",".join(map(str, ag.atoms.indices + 1))


# ─────────────────────────────────────────────────────────────
#  Restraint templates
# ─────────────────────────────────────────────────────────────

PULL_BLOCK = """&rst
iat=-1,-1,
r1=-99.0,
r2={rval:.3f},
r3={rval:.3f},
r4=99.0,
rk2={rk2},
rk3={rk3},
iresid=0,
fxyz=0,0,1,
outxyz=1,
igr1={igr1},
igr2={igr2},
/
"""

# Flat-bottomed tether. Free inside r3 (zero force), harmonic beyond it.
# No fxyz -> full 3D distance, which is what a coordination tether needs.
#
# ir6 controls how a MULTI-ATOM target group is reduced to one distance:
#   ir6=0  centre of geometry of the group. For a carboxylate that is the
#          midpoint between OE1 and OE2, so an ion coordinating ONE oxygen
#          at 2.7 A measures ~3.3 A and a 3.0 A fence looks violated even
#          though the ion is in perfect contact.
#   ir6=1  <r^-6>^(-1/6) averaging, which is dominated by the SHORTEST
#          distance in the group -- effectively a min-distance criterion,
#          and the right choice for a coordination tether.
#
# ir6=1 was once unimplemented in pmemd.cuda (fixed by an AMBER14 patch),
# so confirm it takes effect: the reported distance should DROP relative to
# the centre-of-geometry value. If it does not change, ir6 is being ignored
# and you should restrain to a single named atom instead.
HOLD_BLOCK = """&rst
iat=-1,-1,
r1=0.0,
r2=0.0,
r3={r3:.3f},
r4=99.0,
rk2=0.0,
rk3={rk:.3f},
iresid=0,
ir6={ir6},
igr1={igr1},
igr2={igr2},
/
"""

# EXCLUSION SPHERE: the blocked ion must keep at least `gap` Angstrom of
# 3D distance from a reference group sitting in the pore.
#
# Deliberately NO fxyz here. With fxyz=0,0,1 AMBER builds the restrained
# value from the z-component alone, and it is not clear from the output
# whether that value is signed or a magnitude. The two possible forms of a
# z-wall fail in opposite directions depending on that convention:
# a ceiling with negative r3 needs a signed value, a floor on |dz| needs an
# unsigned one, and guessing wrong applies full force for the entire run.
#
# A plain 3D distance is unambiguously non-negative under any convention,
# and it is the same form as the hold blocks, which are known to work. The
# ion cannot reach the pore without approaching the reference ring, so an
# exclusion sphere around that ring keeps it out.
#
# rk3=0 means no penalty for being FURTHER away, so the ion is free to
# diffuse off into the cytoplasm. Zero force anywhere beyond `gap`, which
# is what keeps this restraint out of the PMF.
BLOCK_BLOCK = """&rst
iat=-1,-1,
r1=0.0,
r2={gap:.3f},
r3=9999.0,
r4=9999.0,
rk2={rk:.3f},
rk3=0.0,
iresid=0,
igr1={igr1},
igr2={igr2},
/
"""

# DRAG: a second ramped pull, used to clear an ion out of the way BEFORE the
# pulled ion arrives. Same form as the SMD block, but with its own nstep2 so
# it finishes early and then holds at the final target for the rest of the run.
#
# This block belongs in smd_pull.rst ONLY. Its work is discarded along with
# the rest of the SMD, which is the whole point: the ion is relocated while
# the starting structures are being generated, and the windows then start
# with it already out. In the windows it is replaced by an exclusion sphere
# (-block), which holds it out at zero cost.
DRAG_BLOCK = """&rst
  iat=-1,-1,
  nstep1=1, nstep2={nstep2}, ifvari=1, ninc={ninc},
  r1=-99.0,  r2={r2:.3f},  r3={r2:.3f},  r4=99.0,
  rk2={rk2},   rk3={rk2},
  r1a=-99.0, r2a={r2a:.3f},  r3a={r2a:.3f},  r4a=99.0,
  rk2a={rk2},  rk3a={rk2},
  iresid=0,
  fxyz=0,0,1,
  outxyz=0,
  igr1={igr1},
  igr2={igr2},
/
"""

SMD_BLOCK = """&rst
  iat=-1,-1,
  nstep1=1, nstep2={nstep2}, ifvari=1, ninc={ninc},
  r1=-99.0,  r2={r2:.3f},  r3={r2:.3f},  r4=99.0,
  rk2={rk2},   rk3={rk2},
  r1a=-99.0, r2a={r2a:.3f},  r3a={r2a:.3f},  r4a=99.0,
  rk2a={rk2},  rk3a={rk2},
  iresid=0,
  fxyz=0,0,1,
  outxyz=1,
  igr1={igr1},
  igr2={igr2},
/
"""


# ─────────────────────────────────────────────────────────────
#  Main
# ─────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)

    ap.add_argument("-p", "--prmtop", default="com_4fs.prmtop")
    ap.add_argument("-c", "--restart", required=True,
                    help="Starting frame (.rst) extracted from production")
    ap.add_argument("-ion", required=True,
                    help="MDAnalysis selection for the PULLED ion (must match "
                         "1 atom). Potassium is named 'K+' in some topologies "
                         "and plain 'K' in others, so 'name K+ K' is the safe "
                         "form, e.g. \"resid 2425 and name K+ K\".")
    ap.add_argument("-ref", required=True,
                    help="MDAnalysis selection for the reference group. Add "
                         "'and name N CA C O' for charged/flexible residues.")
    ap.add_argument("-channel", default="G12",
                    choices=["G12", "G2", "G12_ML", "ML", "G12_GAT", "GAT"])

    ap.add_argument("-space", type=float, default=1.0,
                    help="Window spacing in A (default 1.0)")
    ap.add_argument("-end", type=float, default=0.0,
                    help="End of the reaction coordinate (default 0.0)")
    ap.add_argument("-rk2", type=float, default=2.5,
                    help="Window force constant, kcal/mol/A^2 (default 2.5)")

    ap.add_argument("-pull-rk2", type=float, default=1.1, dest="pull_rk2",
                    help="SMD pull force constant (default 1.1)")
    ap.add_argument("-rate", type=float, default=1.0, help="Pull rate, A/ns")
    ap.add_argument("-dt", type=float, default=0.003, help="Timestep, ps")
    ap.add_argument("-temp", type=float, default=303.0, help="Temperature, K")

    ap.add_argument("-hold", action="append", default=[], dest="holds",
                    metavar='"ION: TGT [TGT] [: R]"',
                    help="Tether an ion near residues. Repeat per ion.")
    ap.add_argument("-hold-r3", type=float, default=4.0, dest="hold_r3",
                    help="Default tether radius in A (default 4.0)")
    ap.add_argument("-hold-rk", type=float, default=10.0, dest="hold_rk",
                    help="Tether force constant beyond r3 (default 10.0)")
    ap.add_argument("-hold-ir6", type=int, default=0, choices=[0, 1],
                    dest="hold_ir6",
                    help="How a multi-atom hold target is reduced to one "
                         "distance. 0 (default) = centre of geometry, which for "
                         "a carboxylate is the midpoint between the two oxygens "
                         "and reads ~0.6 A longer than the real contact. "
                         "1 = r^-6 averaging, dominated by the nearest atom, "
                         "closer to a min-distance criterion (keep the target "
                         "group SMALL for this -- the average is diluted by "
                         "every extra atom).")
    ap.add_argument("--no-hold-in-smd", action="store_false", dest="hold_in_smd",
                    default=True,
                    help="Leave the hold blocks OUT of smd_pull.rst.")

    ap.add_argument("-block", action="append", default=[], dest="blocks",
                    metavar='"ION [: WALL_Z]"',
                    help="Exclude an intruder ion from a sphere around a group, "
                         "so it cannot enter the pore. Repeat per ion. Forms: "
                         '-block "2419" (default gap, vs -ref); '
                         '-block "2419 : 6.0" (6 A sphere, vs -ref); '
                         '-block "2419 : 260,585,909,1234@CA" (default gap, that '
                         'group); '
                         '-block "2419 : 260,585,909,1234@CA : 5.0" (5 A sphere '
                         'around that group -- it then tracks the protein)')
    ap.add_argument("-block-all", default=None, dest="block_all",
                    metavar='"GROUP [: GAP]"',
                    help="Block EVERY ion not already named, instead of listing "
                         "them one by one. Same syntax as -block but with no ion: "
                         '-block-all "260,585,909,1234@CA : 5.0". Only ions on '
                         "the side given by -block-side are included, so ions "
                         "already in the cavity are left alone. The pulled ion "
                         "and every -hold ion are always skipped.")
    ap.add_argument("-block-side", default="below",
                    choices=["below", "above", "any"], dest="block_side",
                    help="Which ions -block-all picks up, relative to its group "
                         "along z (default: below -- the cytoplasmic side).")
    ap.add_argument("-block-ion-selection", default=ION_POOL_SELECTION,
                    dest="block_ion_sel",
                    help="MDAnalysis selection for the pool of ions -block-all "
                         f"draws from (default: '{ION_POOL_SELECTION}', which "
                         "catches both the 'K+' and plain 'K' naming "
                         "conventions)")
    ap.add_argument("-block-gap", "-block-wall", type=float, default=5.0,
                    dest="block_wall",
                    help="Radius in A of the exclusion sphere the blocked ion "
                         "must stay outside of (default 5.0). Plain 3D distance. "
                         "Set it BELOW the ion's current distance so the "
                         "restraint starts silent -- the dry run prints that "
                         "distance and the resulting slack.")
    ap.add_argument("-block-rk", type=float, default=10.0, dest="block_rk",
                    help="Force constant applied INSIDE the sphere (default 10.0)")
    ap.add_argument("--no-block-in-smd", action="store_false", dest="block_in_smd",
                    default=True,
                    help="Leave the wall blocks OUT of smd_pull.rst. Default is "
                         "to include them, since an intruder can climb in at any "
                         "point during the pull.")

    ap.add_argument("-drag", action="append", default=[], dest="drags",
                    metavar='"ION [: FINAL_DZ] [: FRACTION]"',
                    help="During the SMD ONLY, ramp an obstructing ion down and "
                         "out of the pore so it is gone before the pulled ion "
                         "gets there. Repeat per ion. FINAL_DZ is where to put "
                         "it (same coordinate as the window centres, default "
                         "-drag-to). FRACTION is how much of the pull to spend "
                         "moving it (default -drag-frac); after that it is held "
                         "at FINAL_DZ. Pair each -drag with a -block so the "
                         "windows keep it out at zero cost.")
    ap.add_argument("-drag-below", type=float, default=5.0, dest="drag_below",
                    help="When -drag gives no target: put the ion this far BELOW "
                         "the -ref group, i.e. dz = -DRAG_BELOW (default 5.0). "
                         "The script checks this clears the ion's block sphere.")
    ap.add_argument("-drag-rate", type=float, default=None, dest="drag_rate",
                    help="When -drag gives no fraction: drag at this speed in "
                         "A/ns and derive the fraction from the distance "
                         "(default: the same rate as the main pull, -rate).")
    ap.add_argument("--no-drag-block", action="store_false", dest="drag_block",
                    default=True,
                    help="Do NOT auto-add an exclusion sphere for each dragged "
                         "ion. By default one is added, since an ion dragged out "
                         "during the SMD would otherwise be free to return "
                         "during a window.")
    ap.add_argument("-drag-rk2", type=float, default=1.1, dest="drag_rk2",
                    help="Force constant for the drag restraints (default 1.1, "
                         "same as the pull)")

    ap.add_argument("-ninc", type=int, default=100,
                    help="Steps between target updates during the pull (default 100)")

    ap.add_argument("-o", "--outdir", default="umbrella_rst_files")
    ap.add_argument("--smd-out", default="smd_pull.rst", dest="smd_out")
    ap.add_argument("--dry-run", action="store_true",
                    help="Measure and report only; write nothing")
    ap.add_argument("--project", default=None,
                    help="Write ALL input files for this run into this folder "
                         "(restraints/, smd/, pmf_window.in, run scripts). "
                         "See PROJECT MODE above.")
    ap.add_argument("-window-ns", type=float, default=5.0, dest="window_ns",
                    help="Length of each umbrella window in ns (project mode, "
                         "default 5)")
    ap.add_argument("-smd-ensemble", choices=["npt", "nvt"], default="npt",
                    dest="smd_ensemble",
                    help="Ensemble of the SMD pull in project mode (default npt, "
                         "semi-isotropic like the windows; the 2 fs / 3 fs "
                         "equilibration is always NVT)")
    ap.add_argument("--overwrite", action="store_true",
                    help="Project mode: replace files that already exist")

    args = ap.parse_args()

    for path, label in [(args.prmtop, "Topology"), (args.restart, "Restart")]:
        if not Path(path).is_file():
            raise SystemExit(f"ERROR: {label} not found: {path}")

    u = mda.Universe(args.prmtop, args.restart, format="RESTRT")
    print(f"Topology : {args.prmtop}")
    print(f"Frame    : {args.restart}")
    print(f"System   : {len(u.atoms)} atoms")

    # ---- pulled ion + reference ----
    print()
    ion = select_or_die(u, args.ion, "Pulled ion", expect_one=True)
    ref = select_or_die(u, args.ref, "Reference group")
    describe(ion, args.channel, "PULLED ION")
    describe(ref, args.channel, "REFERENCE GROUP")

    if not set(ion.atoms.indices).isdisjoint(set(ref.atoms.indices)):
        raise SystemExit("ERROR: the pulled ion is inside the reference group.")

    flexible = set(ref.resnames) & {"GLU", "ASP", "LYS", "ARG", "GLN", "ASN", "MET"}
    if flexible and not (set(ref.names) <= {"N", "CA", "C", "O"}):
        print(f"\n  WARNING: reference contains {sorted(flexible)} including "
              f"side-chain atoms.\n  Charged/flexible side chains reorient toward "
              f"an approaching K+ and drag the COM\n  with them. Consider adding "
              f"'and name N CA C O' to -ref.")

    # ---- measure ----
    ion_z = float(ion.center_of_mass()[2])
    ref_z = float(ref.center_of_mass()[2])
    start_dz = ion_z - ref_z

    print("\n" + "=" * 64)
    print(f"Ion z           = {ion_z:10.3f} A")
    print(f"Reference COM z = {ref_z:10.3f} A")
    print(f"Start dz        = {start_dz:10.3f} A   <-- drives everything below")
    print("=" * 64)

    # ---- windows from spacing ----
    span = abs(start_dz - args.end)
    if span < args.space:
        raise SystemExit(f"ERROR: span {span:.3f} A < spacing {args.space} A.")

    n_windows = int(round(span / args.space)) + 1
    centers = np.linspace(start_dz, args.end, n_windows)
    actual_space = abs(centers[1] - centers[0])

    KB = 0.0019872041
    sigma = np.sqrt(KB * args.temp / (2 * args.rk2))
    sep = actual_space / sigma

    print(f"\nRequested spacing : {args.space:.3f} A")
    print(f"Span              : {span:.3f} A  ({start_dz:.3f} -> {args.end:.3f})")
    print(f"Windows           : {n_windows}")
    print(f"Actual spacing    : {actual_space:.4f} A  (endpoints kept exact)")
    print(f"Theoretical sigma : {sigma:.3f} A at rk2={args.rk2}, T={args.temp} K")
    verdict = ("<-- WARNING: poor overlap expected, reduce -space" if sep > 3.5
               else "<-- marginal, check histograms" if sep > 3.0 else "(good)")
    print(f"Separation        : {sep:.2f} sigma   {verdict}")

    pull_ns = span / args.rate
    nstlim = int(round(pull_ns * 1000 / args.dt))
    print(f"\nFor smd.in     : nstlim={nstlim}   "
          f"({pull_ns:.3f} ns at {args.rate} A/ns, dt={args.dt})")
    print(f"For smd_pull.rst: r2={start_dz:.3f}, r2a={args.end:.3f}, "
          f"rk2={args.pull_rk2}")

    # ---- drags: parse early so each can get an automatic block ----
    drag_specs = []
    if args.drags:
        # the group the auto-block will use: whatever -block-all uses, else -ref
        auto_group = None
        if args.block_all:
            auto_group = args.block_all.split(":")[0].strip()

        for d in args.drags:
            ion_spec, to_dz, frac = parse_drag(d)
            drag_specs.append((d, ion_spec, to_dz, frac))
            if not args.drag_block:
                continue
            already = any(parse_block(b, args.block_wall)[0] == ion_spec
                          for b in args.blocks)
            if already:
                continue
            if auto_group:
                args.blocks.append(f"{ion_spec} : {auto_group} : {args.block_wall}")
            else:
                args.blocks.append(f"{ion_spec} : {args.block_wall}")

    # ---- hold restraints ----
    hold_blocks = []
    used_ion_idx = set(ion.atoms.indices)

    if args.holds:
        print("\n" + "=" * 64)
        print("HOLD RESTRAINTS  (tether an ion near residues)")
        print("=" * 64)

    for h in args.holds:
        ion_spec, target_specs, r3 = parse_hold(h, args.hold_r3)

        hion_sel = spec_to_selection(ion_spec, is_ion=True)
        hion = select_or_die(u, hion_sel, f"Held ion '{ion_spec}'", expect_one=True)

        if set(hion.atoms.indices) & used_ion_idx:
            raise SystemExit(
                f"ERROR: held ion '{ion_spec}' is already in use -- it is either "
                f"the pulled ion or was named in an earlier -hold.")
        used_ion_idx |= set(hion.atoms.indices)

        print(f"\n-hold \"{h}\"   (radius {r3:.2f} A, rk3 {args.hold_rk:.1f})")
        describe(hion, args.channel, "held ion")

        tgroups = []
        for ts in target_specs:
            sel = spec_to_selection(ts)
            ag = select_or_die(u, sel, f"Hold target '{ts}'")
            describe(ag, args.channel, f"target '{ts}'")
            tgroups.append((ts, ag))

        mode = ("r^-6 avg (min-distance-like)" if args.hold_ir6 == 1
                else "centre of geometry")
        print(f"     current ion-to-target distances  [ir6={args.hold_ir6}: "
              f"{mode}]")
        print(f"       {'target':<16} {'cog':>7} {'r^-6':>7} {'min':>7}  status")
        ion_pos = hion.center_of_mass()
        for ts, ag in tgroups:
            per_atom = np.linalg.norm(ag.positions - ion_pos, axis=1)
            d_cog = float(np.linalg.norm(ion_pos - ag.center_of_geometry()))
            d_r6 = float((np.mean(per_atom.astype(float) ** -6.0)) ** (-1.0 / 6.0))
            d_min = float(per_atom.min())
            d_used = d_r6 if args.hold_ir6 == 1 else d_cog
            flag = ("inside" if d_used <= r3
                    else f"OUTSIDE by {d_used - r3:.2f} A")
            print(f"       {ts:<16} {d_cog:7.2f} {d_r6:7.2f} {d_min:7.2f}  {flag}")
            if len(ag) > 1 and args.hold_ir6 == 1 and d_cog > r3 >= d_r6:
                print(f"         -> ir6=1 is what rescues this one: the ion is "
                      f"in contact at")
                print(f"            {d_min:.2f} A but its centre-of-geometry "
                      f"distance is {d_cog:.2f} A.")
            if d_used > r3:
                print(f"         note: the tether will be active from step 1, "
                      f"pulling the ion inward.")

        if len(tgroups) >= 2:
            print(f"     target-to-target geometry:")
            for i in range(len(tgroups)):
                for j in range(i + 1, len(tgroups)):
                    ci = tgroups[i][1].center_of_geometry()
                    cj = tgroups[j][1].center_of_geometry()
                    d = float(np.linalg.norm(ci - cj))
                    limit = 2 * r3
                    status = ("OK" if d < limit * 0.9 else
                              "TIGHT" if d < limit else "IMPOSSIBLE")
                    print(f"       {tgroups[i][0]} <-> {tgroups[j][0]}: "
                          f"{d:6.2f} A  (need < {limit:.1f})  [{status}]")
                    if d >= limit:
                        raise SystemExit(
                            f"\nERROR: targets {tgroups[i][0]} and {tgroups[j][0]} "
                            f"are {d:.2f} A apart but the tether radius is {r3} A, "
                            f"so the two spheres never overlap.\nNo position "
                            f"satisfies both restraints. Use a radius above "
                            f"{d / 2:.2f} A.")

        hi = amber_idx(hion)
        for ts, ag in tgroups:
            hold_blocks.append(HOLD_BLOCK.format(
                r3=r3, rk=args.hold_rk, ir6=args.hold_ir6,
                igr1=hi, igr2=amber_idx(ag)))

    # ---- block (wall) restraints ----
    block_blocks = []
    drag_blocks = []
    printed_block_header = [False]
    n_block_warn = [0]

    if args.blocks:
        print("\n" + "=" * 64)
        print("BLOCK RESTRAINTS  (exclusion sphere: ion stays OUTSIDE it)")
        print("=" * 64)
        print(f"Plain 3D distance (no fxyz), rk3=0 -- zero force anywhere "
              f"outside the\nsphere, so the ion may diffuse freely into the "
              f"cytoplasm. It cannot reach\nthe pore without approaching the "
              f"reference ring.")

    if args.block_all:
        parts = [p.strip() for p in args.block_all.split(":")]
        if len(parts) == 1:
            ba_group, ba_gap = group_spec_to_selection(parts[0]), args.block_wall
        elif len(parts) == 2:
            ba_group, ba_gap = group_spec_to_selection(parts[0]), float(parts[1])
        else:
            raise SystemExit(f"ERROR: could not parse -block-all "
                             f"'{args.block_all}'. Expected \"GROUP [: GAP]\"")

        ba_ag = select_or_die(u, ba_group, "-block-all group")
        ba_z = float(ba_ag.center_of_mass()[2])
        pool = select_or_die(u, args.block_ion_sel, "-block-all ion pool")

        print(f"\n-block-all \"{args.block_all}\"")
        print(f"  pool: {len(pool)} ions matching '{args.block_ion_sel}'")
        print(f"  group COM z = {ba_z:.3f} A; taking ions {args.block_side} it")

        auto, skipped_used, skipped_side = [], 0, 0
        for at in pool:
            if at.index in used_ion_idx:
                skipped_used += 1
                continue
            dz = float(at.position[2]) - ba_z
            if args.block_side == "below" and dz >= 0:
                skipped_side += 1
                continue
            if args.block_side == "above" and dz <= 0:
                skipped_side += 1
                continue
            auto.append(f"{int(at.resid)} : {parts[0]} : {ba_gap}")

        print(f"  -> {len(auto)} blocked, {skipped_used} already in use "
              f"(pulled/held/named), {skipped_side} on the other side")
        args.blocks = list(args.blocks) + auto

    for b in args.blocks:
        ion_spec, group_sel, wall = parse_block(b, args.block_wall)

        bion_sel = spec_to_selection(ion_spec, is_ion=True)
        bion = select_or_die(u, bion_sel, f"Blocked ion '{ion_spec}'",
                             expect_one=True)

        if set(bion.atoms.indices) & used_ion_idx:
            raise SystemExit(
                f"ERROR: blocked ion '{ion_spec}' is already in use -- it is the "
                f"pulled ion, or was named in a -hold, or repeated in -block.")
        used_ion_idx |= set(bion.atoms.indices)

        # which group the wall is measured against
        if group_sel is None:
            wgroup = ref
            wlabel = "-ref (same as the pull)"
            wall_desc = f"{abs(wall):.3f} A sphere around -ref"
        else:
            wgroup = select_or_die(u, group_sel, f"Block group for '{ion_spec}'")
            wlabel = group_sel
            wall_desc = f"{abs(wall):.3f} A sphere around that group"

        wgroup_com = wgroup.center_of_mass()
        bion_com = bion.center_of_mass()
        cur_d = float(np.linalg.norm(bion_com - wgroup_com))
        signed_dz = float(bion_com[2] - wgroup_com[2])
        gap = abs(wall)
        slack = cur_d - gap

        side = "below" if signed_dz < 0 else "above"
        compact = len(args.blocks) > 4

        if compact:
            if not printed_block_header[0]:
                print(f"\n  {'ion':>6} {'dist':>7} {'dz':>8} {'gap':>6} "
                      f"{'slack':>7}  status")
                printed_block_header[0] = True
            st = ("INSIDE" if slack < 0 else "tight" if slack < 1.5 else "ok")
            print(f"  {int(bion.resids[0]):>6} {cur_d:7.2f} {signed_dz:+8.2f} "
                  f"{gap:6.2f} {slack:+7.2f}  {st}")
            if slack < 0:
                n_block_warn[0] += 1
        else:
            print(f"\n-block \"{b}\"   (exclusion sphere {gap:.3f} A, "
                  f"rk2 {args.block_rk:.1f})")
            describe(bion, args.channel, "blocked ion")
            print(f"     excluded from : {wlabel}")
            if group_sel is not None:
                describe(wgroup, args.channel, "reference group", indent="     ")
                print(f"       group COM z = {float(wgroup_com[2]):.3f} A "
                      f"({float(wgroup_com[2]) - ref_z:+.3f} A relative to -ref)")
            print(f"     current 3D distance : {cur_d:8.3f} A   "
                  f"(ion sits {side}, dz = {signed_dz:+.3f})")
            print(f"     restraint           : distance >= {gap:.3f} A   "
                  f"(rk2={args.block_rk}, rk3=0 -> free further out)")

        if compact:
            pass
        elif slack < 0:
            print(f"     STATUS: ALREADY INSIDE THE SPHERE by {abs(slack):.3f} A.")
            print(f"       The restraint fires at step 1 and pushes the ion out. "
                  f"That is real")
            print(f"       work that differs between windows. Use a gap below "
                  f"{cur_d:.3f} A, or")
            print(f"       pick a frame where this ion is further out.")
        else:
            print(f"     STATUS: outside by {slack:.3f} A. Zero force here.")
            if slack < 1.5:
                print(f"       NOTE: under 1.5 A of slack -- it may touch the "
                      f"sphere during a\n       2 ns window. Consider a smaller "
                      f"gap.")

        block_blocks.append(BLOCK_BLOCK.format(
            gap=gap, rk=args.block_rk,
            igr1=amber_idx(bion), igr2=amber_idx(wgroup)))

    if n_block_warn[0]:
        print(f"\n  WARNING: {n_block_warn[0]} blocked ion(s) START INSIDE their "
              f"sphere.\n  Those restraints fire at step 1 and do real work. "
              f"Reduce the gap, or\n  accept that those ions get pushed out "
              f"before the pull begins.")

    # ---- drag restraints (SMD only) ----
    if args.drags:
        print("\n" + "=" * 64)
        print("DRAG RESTRAINTS  (SMD only -- clear the path before the ion "
              "arrives)")
        print("=" * 64)
        print("Written into smd_pull.rst and NOT into the window files. The work\n"
              "done here is discarded with the rest of the SMD; all it does is\n"
              "produce starting structures with these ions already out of the "
              "way.")

    drag_rate = args.drag_rate if args.drag_rate is not None else args.rate

    for d, ion_spec, to_dz, frac in drag_specs:
        dion_sel = spec_to_selection(ion_spec, is_ion=True)
        dion = select_or_die(u, dion_sel, f"Dragged ion '{ion_spec}'",
                             expect_one=True)
        cur_dz = float(dion.center_of_mass()[2]) - ref_z

        auto_target = to_dz is None
        if auto_target:
            to_dz = -abs(args.drag_below)

        travel = cur_dz - to_dz

        auto_frac = frac is None
        if auto_frac:
            if travel <= 0:
                frac = 1.0
            else:
                drag_ns = travel / max(drag_rate, 1e-9)
                total_ns = span / max(args.rate, 1e-9)
                frac = min(1.0, drag_ns / total_ns)

        d_nstep2 = max(1000, int(round(nstlim * frac)))
        drag_ns_actual = d_nstep2 * args.dt / 1000
        rate_actual = abs(travel) / max(drag_ns_actual, 1e-9)
        pulled_at = start_dz + (args.end - start_dz) * frac

        print(f"\n-drag \"{d}\"")
        describe(dion, args.channel, "dragged ion")
        print(f"     from dz {cur_dz:8.3f}  ->  {to_dz:8.3f}   ({-travel:+.2f} A)"
              f"{'   [target auto: ' + f'{args.drag_below:g} A below -ref]' if auto_target else ''}")
        print(f"     over {d_nstep2} steps = {frac*100:.0f}% of the pull "
              f"({drag_ns_actual:.2f} ns), then held"
              f"{'   [from -drag-rate ' + f'{drag_rate:g} A/ns]' if auto_frac else ''}")
        print(f"     rate {rate_actual:.2f} A/ns   (main pull is {args.rate} A/ns)")
        print(f"     when it finishes, the pulled ion is still at "
              f"dz ~ {pulled_at:.1f}, {pulled_at - to_dz:.1f} A above it")

        # does the target clear this ion's own block sphere?
        my_block = [b for b in args.blocks
                    if parse_block(b, args.block_wall)[0] == ion_spec]
        if my_block:
            _, bg_sel, bgap = parse_block(my_block[0], args.block_wall)
            bgroup = ref if bg_sel is None else u.select_atoms(bg_sel)
            bz = float(bgroup.center_of_mass()[2]) - ref_z
            clear = abs(to_dz - bz)
            print(f"     its block sphere is {abs(bgap):.2f} A around a group at "
                  f"dz {bz:+.2f}; the target sits {clear:.2f} A from it")
            if clear < abs(bgap) + 1.5:
                print(f"       WARNING: that leaves under 1.5 A of slack, so the "
                      f"sphere would be\n       straining as soon as the windows "
                      f"start. Drag it further out\n       (-drag-below "
                      f"{abs(bgap) + abs(bz) + 3:.0f}).")
        else:
            print(f"     WARNING: no block for this ion -- it can return during "
                  f"a window.")

        if travel <= 0:
            print(f"     WARNING: the target is ABOVE the ion's current position, "
                  f"so this would\n       drag it further INTO the pore.")
        if rate_actual > 3 * args.rate:
            print(f"     WARNING: {rate_actual:.1f} A/ns is much faster than the "
                  f"pull. It will drag a\n       water shell with it and leave a "
                  f"disturbed channel behind, and those\n       structures become "
                  f"your window starts. Use a larger FRACTION or a\n       "
                  f"nearer target.")
        if pulled_at - to_dz < 10:
            print(f"     WARNING: the pulled ion is within 10 A of the target by "
                  f"the time this\n       finishes. Use a smaller FRACTION so it "
                  f"clears earlier.")

        drag_blocks.append(DRAG_BLOCK.format(
            nstep2=d_nstep2, ninc=args.ninc, r2=cur_dz, r2a=to_dz,
            rk2=args.drag_rk2, igr1=amber_idx(dion), igr2=amber_idx(ref)))

    # ---- summary of restraint ordering ----
    n_extra = len(hold_blocks) + len(block_blocks)
    if n_extra:
        print("\n" + "=" * 64)
        print("RESTRAINT ORDER AND .dist LAYOUT")
        print("=" * 64)
        print(f"  windows : 1 pull + {len(hold_blocks)} hold + "
              f"{len(block_blocks)} block = {1 + n_extra} restraints")
        if drag_blocks:
            print(f"  smd     : the same {1 + n_extra}, plus {len(drag_blocks)} "
                  f"drag = {1 + n_extra + len(drag_blocks)} restraints")
        print(f"  field 7      = pulled ion z      <- run_wham_auto.py -zcol 7")
        print(f"  field 8      = pulled distance")
        f = 9
        for i in range(len(hold_blocks)):
            print(f"  field {f:<6} = hold {i + 1}")
            f += 1
        for i in range(len(block_blocks)):
            print(f"  field {f:<6} = block {i + 1}  <- should stay ABOVE its gap")
            f += 1
        print("\n  After the run, check the block columns. If they never drop "
              "below their\n  gap, those restraints did zero work and cannot "
              "have affected the PMF.")

    # ---- window list ----
    print(f"\nWindow centres ({n_windows}):")
    for i, c in enumerate(centers, start=1):
        print(f"  window_{i:02d}: {c:8.3f} A")

    if args.dry_run:
        print("\n--dry-run: nothing written.")
        return

    # ---- write ----
    igr1, igr2 = amber_idx(ion), amber_idx(ref)
    if args.project:
        proj = Path(args.project)
        (proj / "smd").mkdir(parents=True, exist_ok=True)
        args.outdir = str(proj / "restraints")
        args.smd_out = str(proj / "smd" / "smd_pull.rst")
        if not args.overwrite:
            clash = [q for q in (Path(args.outdir), Path(args.smd_out))
                     if q.exists() and (q.is_file() or any(q.iterdir()))]
            if clash:
                raise SystemExit(
                    "ERROR: project files already exist: "
                    + ", ".join(str(q) for q in clash)
                    + "\n       Use a new --project folder, or add --overwrite.")
    outdir = Path(args.outdir)
    outdir.mkdir(exist_ok=True)

    for i, c in enumerate(centers, start=1):
        text = PULL_BLOCK.format(rval=c, rk2=args.rk2, rk3=args.rk2,
                                 igr1=igr1, igr2=igr2)
        text += "".join(hold_blocks)
        text += "".join(block_blocks)
        (outdir / f"window_{i:02d}_{c:.3f}A.RST").write_text(text)

    print(f"\nWrote {n_windows} window files to {outdir.resolve()}")

    smd_text = SMD_BLOCK.format(r2=start_dz, rk2=args.pull_rk2,
                                r2a=args.end, igr1=igr1, igr2=igr2,
                                nstep2=nstlim, ninc=args.ninc)
    if args.hold_in_smd:
        smd_text += "".join(hold_blocks)
    if args.block_in_smd:
        smd_text += "".join(block_blocks)
    smd_text += "".join(drag_blocks)      # SMD only, never in the windows
    smd_path = Path(args.smd_out)
    smd_path.write_text(smd_text)

    extras = []
    if args.hold_in_smd and hold_blocks:
        extras.append(f"{len(hold_blocks)} hold")
    if args.block_in_smd and block_blocks:
        extras.append(f"{len(block_blocks)} wall")
    if drag_blocks:
        extras.append(f"{len(drag_blocks)} drag")
    print(f"Wrote {smd_path.resolve()}"
          f"{' (with ' + ' + '.join(extras) + ' blocks)' if extras else ''}")

    print(f"\nVerify pull and windows share the same groups:")
    print(f"  grep -h 'igr1=' {smd_path} {outdir}/window_01_*.RST")
    print(f"  grep -c '&rst' {smd_path} {outdir}/window_01_*.RST"
          f"   # expect {1 + n_extra}")
    if args.project:
        write_project(args, start_dz=start_dz, centers=centers,
                      actual_space=actual_space, nstlim=nstlim)
        return

    print("\n" + "=" * 64)
    print("REMAINING MANUAL STEPS in smd.in")
    print("=" * 64)
    print(f"  1. nstlim={nstlim}")
    print( "  2. NO jar=1 line (AMBER refuses it with multiple &rst blocks)")
    print( "  3. add this weight card above the DUMPFREQ card:")
    print( "       &wt type='REST', istep1=0, istep2=1, value1=1.0, value2=1.0 /")
    print(f"  4. update the title line to say {start_dz:.3f} -> {args.end:.3f}")
    print( "\nThen test with a short run before committing to the full pull:")
    print(f"  sed 's/nstep2={nstlim}/nstep2=10000/' {Path(args.smd_out).name} "
          f"> smd_pull_test.rst")
    print( "  (point DISANG at smd_pull_test.rst, set nstlim=10000, run,")
    print( "   then check field 7 of the .dist file sweeps the full range)")


# ─────────────────────────────────────────────────────────────
#  Project mode: every input file for one run
#  (the same files as the hand-made f290/f234 setups, numbers filled in)
# ─────────────────────────────────────────────────────────────

PRE_EQUIL_IN = """Initial gentle equilibration at 2 fs
&cntrl
  imin=0,           ! MD, not minimisation
  irest=0,          ! fresh start: input frame has no velocities
  ntx=1,            ! read coordinates only

  nstlim=25000,     ! 50 ps
  dt=0.002,         ! first rung of the 2 -> 3 fs ramp

  ntc=2,            ! SHAKE on bonds to hydrogen, MD + tutorial
  ntf=2,            ! skip forces for those bonds, MD + tutorial
  tol=0.0000001,    ! SHAKE tolerance, MD + tutorial

  tempi={temp},      ! no input velocities, assign fresh Maxwell-Boltzmann
  temp0={temp},      ! MD + tutorial
  ntt=3,            ! Langevin thermostat, MD + tutorial
  gamma_ln=1.0,     ! collision frequency, MD + tutorial

  ntb=1,            ! NVT: same fixed box as 05_Prod.in
  ntp=0,            ! no barostat

  cut=10.0,         ! MD + tutorial; Lipid17 parameterisation
  iwrap=0,          ! no wrapping, protects the reference COM from box split

  ntpr=1000,        ! energy print frequency, tutorial
  ntwx=1000,        ! trajectory write frequency, tutorial
  ntwr=500000,      ! restart write frequency, tutorial

  ntxo=2,           ! binary restart, carries velocities forward, MD + tutorial
  ioutfm=1,         ! NetCDF trajectory, MD + tutorial

  nmropt=1,         ! enables &wt blocks and DISANG, MD + tutorial
  ig=-1,            ! random Langevin seed, MD + tutorial
/

&wt type='DUMPFREQ', istep1=1000 /
&wt type='END' /

DISANG={hold_rst}
DUMPAVE=pre_equil.dist

&ewald
  skinnb=5,         ! Verlet list skin, MD (04_Hold, 05_Prod)
/
"""

CONTINUE_IN = """Short continuation at 3 fs before SMD
&cntrl
  imin=0,           ! MD, not minimisation
  irest=1,          ! continuation: pre_equil_2fs.ncrst has velocities
  ntx=5,            ! read coordinates and velocities

  nstlim=25000,     ! 75 ps
  dt=0.003,         ! matches 05_Prod.in; requires HMR topology

  ntc=2,            ! SHAKE on bonds to hydrogen, MD + tutorial
  ntf=2,            ! skip forces for those bonds, MD + tutorial
  tol=0.0000001,    ! SHAKE tolerance, MD + tutorial

  temp0={temp},      ! MD + tutorial
  ntt=3,            ! Langevin thermostat, MD + tutorial
  gamma_ln=1.0,     ! collision frequency, MD + tutorial

  ntb=1,            ! NVT: same fixed box as 05_Prod.in
  ntp=0,            ! no barostat

  cut=10.0,         ! MD + tutorial; Lipid17 parameterisation
  iwrap=0,          ! no wrapping, protects the reference COM from box split

  ntpr=1000,        ! energy print frequency, tutorial
  ntwx=1000,        ! trajectory write frequency, tutorial
  ntwr=500000,      ! restart write frequency, tutorial

  ntxo=2,           ! binary restart, carries velocities forward, MD + tutorial
  ioutfm=1,         ! NetCDF trajectory, MD + tutorial

  nmropt=1,         ! enables &wt blocks and DISANG, MD + tutorial
  ig=-1,            ! random Langevin seed, MD + tutorial
/

&wt type='DUMPFREQ', istep1=1000 /
&wt type='END' /

DISANG={hold_rst}
DUMPAVE=continue_3fs.dist

&ewald
  skinnb=5,         ! Verlet list skin, MD (04_Hold, 05_Prod)
/
"""

ENSEMBLE_NPT = """  ntb=2,            ! constant pressure, tutorial
  ntp=3,            ! semi-isotropic, constant surface tension, tutorial
  csurften=3,       ! interfaces normal to z, tutorial
  gamma_ten=0.0,    ! zero applied surface tension, tutorial
  ninterface=2,     ! two water/lipid interfaces, tutorial
"""

ENSEMBLE_NVT = """  ntb=1,            ! NVT: same fixed box as the equilibration
  ntp=0,            ! no barostat
"""

SMD_IN = """SMD pulling K+ {ion_label} from z={z0:.3f} to z={z1:.3f} at {rate:g} A/ns (ref: {ref_label}) - {frame}
&cntrl
  imin=0,           ! MD, not minimisation
  ntx=5,            ! read coordinates and velocities
  irest=1,          ! continuation from continue_3fs.ncrst

  ntc=2,            ! SHAKE on bonds to hydrogen, MD + tutorial
  ntf=2,            ! skip forces for those bonds, MD + tutorial
  tol=0.0000001,    ! SHAKE tolerance, MD + tutorial

  nstlim={nstlim},   ! {pull_ns:.3f} ns = {span:.3f} A at {rate:g} A/ns
  dt={dt},         ! requires HMR topology

  ntt=3,            ! Langevin thermostat, MD + tutorial
  gamma_ln=1.0,     ! collision frequency, MD + tutorial
  temp0={temp},      ! MD + tutorial
  ig=-1,            ! random Langevin seed, MD + tutorial

{ensemble}
  cut=10.0,         ! MD + tutorial; Lipid17 parameterisation
  iwrap=0,          ! no wrapping, protects the reference COM from box split

  ntpr=1000,        ! energy print frequency, tutorial
  ntwx=1000,        ! MUST match DUMPFREQ below - extract_window.py maps
                    ! dist rows onto trajectory frames
  ntwr=50000,       ! restart every {ntwr_ps:.0f} ps

  ioutfm=1,         ! NetCDF trajectory, MD + tutorial
  ntxo=2,           ! binary restart, MD + tutorial

  nmropt=1,         ! enables &wt blocks and DISANG, MD + tutorial
                    ! (no jar: the pull ramps via nstep2/ifvari in smd_pull.rst)
/

&wt type='REST', istep1=0, istep2=1, value1=1.0, value2=1.0 /
&wt type='DUMPFREQ', istep1=1000 /
&wt type='END' /

DISANG=smd_pull.rst
DUMPAVE=smd_pull.dist

&ewald
  skinnb=5,         ! Verlet list skin, MD (04_Hold, 05_Prod)
/
"""

WINDOW_IN = """Umbrella sampling window - GIRK channel in lipid bilayer
&cntrl
  imin=0,           ! MD, not minimisation
  ntx=1,            ! window frames from cpptraj, no velocities (matches tutorial 06_Prod.in)
  irest=0,          ! fresh start, clock from zero
  tempi={temp},      ! assign velocities at target T rather than heating from 0 K

  nstlim={nstlim},   ! {ns:g} ns per window
  dt={dt},         ! requires HMR topology

  ntc=2,            ! SHAKE on bonds to hydrogen, MD + tutorial
  ntf=2,            ! skip forces for those bonds, MD + tutorial
  tol=0.0000001,    ! SHAKE tolerance, MD + tutorial

  temp0={temp},      ! MD + tutorial
  ntt=3,            ! Langevin thermostat, MD + tutorial
  gamma_ln=1.0,     ! collision frequency, MD + tutorial
  ig=-1,            ! random Langevin seed, MD + tutorial

  ntb=2,            ! constant pressure, tutorial
  ntp=3,            ! semi-isotropic, constant surface tension, tutorial
  csurften=3,       ! interfaces normal to z, tutorial
  gamma_ten=0.0,    ! zero applied surface tension, tutorial
  ninterface=2,     ! two water/lipid interfaces, tutorial

  cut=10.0,         ! MD + tutorial; Lipid17 parameterisation
  iwrap=0,          ! no wrapping, protects the reference COM from box split

  ntpr=5000,        ! energy print frequency
  ntwx=1000,        ! {frame_ps:g} ps -> {nframes} frames per window
  ntwr=500000,      ! restart write frequency, tutorial

  ioutfm=1,         ! NetCDF trajectory, MD + tutorial
  ntxo=2,           ! binary restart, MD + tutorial

  nmropt=1,         ! enables &wt blocks and DISANG, MD + tutorial
/

&wt type='DUMPFREQ', istep1=100 /
&wt type='END' /

DISANG=WINDOW_RST
DUMPAVE=WINDOW_DIST

&ewald
  skinnb=5,         ! Verlet list skin, MD (04_Hold, 05_Prod)
/
"""

RUN_SMD_SH = """#!/usr/bin/env bash
# ==========================================================
# run_smd_and_extract.sh   (written by make_umbrella_windows_1gap.py --project)
#   {frame}: pull {ion_label} from {z0:.3f} to {z1:.3f} A, {n} windows {space:.4f} A apart
#
# 1. gentle equilibration at 2 fs   (rebuilds velocities)
# 2. short continuation at 3 fs     (settles the integrator)
# 3. SMD pull                       (generates window starts)
# 4. image the trajectory
# 5. extract one starting structure per window
#
# Run from DIR/smd:   bash run_smd_and_extract.sh
# Steps already done can be skipped:  FROM=5 bash run_smd_and_extract.sh
# ==========================================================

set -euo pipefail

PRMTOP="../com_4fs.prmtop"
START="../seed/{seed}"
FRAMES="../pmf_start_frames"
FROM="${{FROM:-1}}"

# The same grid as ../restraints/ (written together, do not edit by hand)
PULL_START={z0:.3f}
PULL_END={z1:.3f}
PULL_SPACE=-{space:.4f}

# ---------- preflight ----------
for f in pre_equil_2fs.in continue_3fs.in smd.in smd_pull.rst extract_window.py "${{PRMTOP}}" "${{START}}"; do
    [[ -e "$f" ]] || {{ echo "ERROR: missing $f" >&2; exit 1; }}
done

if [[ $FROM -le 1 ]]; then
echo "============================================"
echo "STEP 1: Gentle equilibration at 2 fs"
echo "============================================"
pmemd.cuda -O -i pre_equil_2fs.in -p "${{PRMTOP}}" -c "${{START}}" \\
    -o pre_equil_2fs.out -r pre_equil_2fs.ncrst -x pre_equil_2fs.nc
echo "Step 1 done."
fi

if [[ $FROM -le 2 ]]; then
echo "============================================"
echo "STEP 2: Short continuation at 3 fs"
echo "============================================"
pmemd.cuda -O -i continue_3fs.in -p "${{PRMTOP}}" -c pre_equil_2fs.ncrst \\
    -o continue_3fs.out -r continue_3fs.ncrst -x continue_3fs.nc
echo "Step 2 done."
fi

if [[ $FROM -le 3 ]]; then
echo "============================================"
echo "STEP 3: SMD pull, ${{PULL_START}} -> ${{PULL_END}} A"
echo "============================================"
pmemd.cuda -O -i smd.in -p "${{PRMTOP}}" -c continue_3fs.ncrst \\
    -o smd.out -r smd.ncrst -x smd.nc
echo "SMD done."
awk 'NR==2{{print "  pull started at", $8}} END{{print "  pull ended   at", $8}}' smd_pull.dist
fi

if [[ $FROM -le 4 ]]; then
echo "============================================"
echo "STEP 4: Imaging trajectory"
echo "============================================"
cpptraj "${{PRMTOP}}" <<CPPTRAJ
trajin smd.nc
center :1-1300 mass origin
image center origin familiar
trajout smd_imaged.nc netcdf
run
CPPTRAJ
echo "Imaging done."
fi

echo "============================================"
echo "STEP 5: Extracting frames"
echo "============================================"
rm -f window_[0-9][0-9].rst
python3 extract_window.py -i smd_imaged.nc -p "${{PRMTOP}}" -d smd_pull.dist \\
    -start "${{PULL_START}}" -end "${{PULL_END}}" -space "${{PULL_SPACE}}"

mkdir -p "${{FRAMES}}"
cp window_[0-9][0-9].rst "${{FRAMES}}/"

N_RST=$(ls "${{FRAMES}}"/window_*.rst 2>/dev/null | wc -l)
N_RESTRAINT=$(ls ../restraints/window_*.RST 2>/dev/null | wc -l)
echo
echo "Starting structures : ${{N_RST}}  in ${{FRAMES}}/"
echo "Restraint files     : ${{N_RESTRAINT}}  in ../restraints/"
if [[ "${{N_RST}}" != "${{N_RESTRAINT}}" ]]; then
    echo "WARNING: counts differ -- run_pmf_local.sh will fail or mispair." >&2
fi
echo "Done. Next:  cd .. && nohup bash run_pmf_local.sh > windows.log 2>&1 &"
"""

EXTRACT_WINDOW_PY = r'''#!/usr/bin/env python3

import argparse
import numpy as np
import os
import sys
import os.path
import subprocess

################################################################################
# Extract umbrella-window starting structures from an SMD trajectory
#
# This script:
#   1. reads the SMD distance file
#   2. defines target window centers from start to end using spacing
#   3. finds the SMD frame closest to each target
#   4. writes restart files named window_01.rst, window_02.rst, ...
################################################################################


def main():
    parser = argparse.ArgumentParser(
        description="Extract umbrella window restart files from an SMD trajectory."
    )

    parser.add_argument("-i", required=True, type=str, help="Input trajectory, e.g. smd_imaged.nc")
    parser.add_argument("-p", required=True, type=str, help="Topology file, e.g. ../com_4fs.prmtop")
    parser.add_argument("-d", required=True, type=str, help="Distance file, e.g. smd_pull.dist")
    parser.add_argument("-start", required=True, type=float, help="Starting z-position")
    parser.add_argument("-end", required=True, type=float, help="Ending z-position")
    parser.add_argument("-space", required=True, type=float, help="Window spacing")
    parser.add_argument(
        "-tol",
        default=0.10,
        type=float,
        help="Maximum allowed distance from target value in Å. Default: 0.10 Å",
    )

    args = parser.parse_args()

    prmtop = args.p
    traj = args.i
    dist_file = args.d
    start = args.start
    end = args.end
    space = args.space
    tolerance = args.tol

    # Check files
    for path, label in [
        (prmtop, "Topology"),
        (traj, "Trajectory"),
        (dist_file, "Distance file"),
    ]:
        if not os.path.isfile(path):
            print(f"ERROR: {label} not found: {path}")
            sys.exit(1)

    # Check AMBERHOME
    amberhome = os.getenv("AMBERHOME")
    if amberhome is None:
        print("ERROR: AMBERHOME not set")
        sys.exit(1)

    cpptraj = os.path.join(amberhome, "bin", "cpptraj")
    if not os.path.isfile(cpptraj):
        print(f"ERROR: cpptraj not found at: {cpptraj}")
        sys.exit(1)

    # Make spacing direction consistent with start/end
    if end < start and space > 0:
        space = -space
    elif end > start and space < 0:
        space = -space

    # Load distance file
    # Without jar=1 (needed with several &rst blocks) each DUMPAVE line is
    #   step  x: <x>  y: <y>  z: <z>  <pulled distance>  <block 1> ... <block N>
    # so the pulled distance is field 8 (index 7).
    try:
        dist = np.loadtxt(dist_file, skiprows=1, usecols=(7,))
    except Exception as e:
        print(f"ERROR: Could not read distance file: {dist_file}")
        print(e)
        sys.exit(1)

    if dist.ndim == 0:
        dist = np.array([float(dist)])

    # Generate target points
    # Add half-spacing buffer so the endpoint is included.
    points = np.arange(start, end + space * 0.5, space)

    print("==================================================")
    print("Extracting umbrella starting structures")
    print("==================================================")
    print(f"Trajectory:     {traj}")
    print(f"Topology:       {prmtop}")
    print(f"Distance file:  {dist_file}")
    print(f"Start:          {start:.3f}")
    print(f"End:            {end:.3f}")
    print(f"Spacing:        {space:.4f}")
    print(f"Tolerance:      {tolerance:.3f} Å")
    print(f"Windows:        {len(points)}")
    print("==================================================")

    used_frames = set()

    for i, target in enumerate(points, start=1):
        # Find closest frame to this target
        differences = np.abs(dist - target)
        frame_index = int(np.argmin(differences))
        closest_value = float(dist[frame_index])
        difference = float(differences[frame_index])

        window_name = f"window_{i:02d}.rst"

        if difference > tolerance:
            print(
                f"WARNING window_{i:02d}: target={target:.3f}, "
                f"closest={closest_value:.3f}, diff={difference:.3f} Å > tolerance"
            )
        else:
            print(
                f"window_{i:02d}: target={target:.3f}, "
                f"closest={closest_value:.3f}, diff={difference:.3f} Å, "
                f"frame={frame_index + 1}"
            )

        if frame_index in used_frames:
            print(
                f"  NOTE: frame {frame_index + 1} was already used for another window. "
                f"This can happen if spacing is small or pulling output is sparse."
            )

        used_frames.add(frame_index)

        trajin_file = "frame_extract.trajin"

        with open(trajin_file, "w") as f:
            f.write(f"trajin {traj} {frame_index + 1} {frame_index + 1} 1\n")
            f.write(f"trajout {window_name} restart\n")
            f.write("run\n")

        result = subprocess.run(
            [cpptraj, prmtop],
            stdin=open(trajin_file, "r"),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )

        os.remove(trajin_file)

        if result.returncode != 0:
            print(f"ERROR: cpptraj failed for {window_name}")
            print(result.stdout)
            print(result.stderr)
            sys.exit(1)

    print("==================================================")
    print("Done.")
    print("Created restart files:")
    print("  window_01.rst ... window_%02d.rst" % len(points))
    print("==================================================")


if __name__ == "__main__":
    main()
'''

RUN_PMF_LOCAL_SH = r'''#!/usr/bin/env bash
# ==========================================================
# run_pmf_local.sh
#
# Runs all umbrella sampling windows sequentially on a local GPU.
# Window names are read automatically from restraints/*.RST
#
# RESUMABLE: a window whose .ncrst exists is skipped. pmemd only writes
# that file on successful completion, so a window killed partway through
# has a .out and .nc but no .ncrst, and correctly gets rerun.
#
# Run from the pmf_project directory:
#   export CUDA_VISIBLE_DEVICES=0
#   nohup bash run_pmf_local.sh > windows.log 2>&1 &
# ==========================================================

set -euo pipefail

PRMTOP="com_4fs.prmtop"
INPUT="pmf_window.in"
RESTRAINT_DIR="restraints"
COORDS_DIR="pmf_start_frames"
OUT_BASE="windows"

# ---------- preflight ----------
for f in "${PRMTOP}" "${INPUT}"; do
    [[ -f "$f" ]] || { echo "ERROR: missing $f (run from pmf_project/)" >&2; exit 1; }
done
for d in "${RESTRAINT_DIR}" "${COORDS_DIR}"; do
    [[ -d "$d" ]] || { echo "ERROR: missing directory $d" >&2; exit 1; }
done

# A namelist file with no trailing newline makes pmemd die with
# "Fortran runtime error: End of file" from mdin_ewald_dat.F90.
if [[ -n "$(tail -c 1 "${INPUT}")" ]]; then
    echo "Adding missing trailing newline to ${INPUT}"
    echo >> "${INPUT}"
fi

# Static umbrella restraints. jar=1 would move the target during the window
# and silently invalidate it.
if grep -q "jar=1" "${INPUT}"; then
    echo "ERROR: ${INPUT} contains jar=1. Umbrella windows use a STATIC" >&2
    echo "       restraint -- jar would ramp the target during sampling." >&2
    exit 1
fi

mapfile -t RST_FILES < <(find "${RESTRAINT_DIR}" -maxdepth 1 -type f \
                         -name 'window_*.RST' | sort -V)

if [[ ${#RST_FILES[@]} -eq 0 ]]; then
    echo "ERROR: no restraint files found in ${RESTRAINT_DIR}" >&2
    exit 1
fi

N_COORDS=$(find "${COORDS_DIR}" -maxdepth 1 -type f -name 'window_*.rst' | wc -l)
echo "Restraint files : ${#RST_FILES[@]}"
echo "Start structures: ${N_COORDS}"
if [[ "${#RST_FILES[@]}" != "${N_COORDS}" ]]; then
    echo "ERROR: counts differ. Windows would be paired with the wrong" >&2
    echo "       coordinates. Re-extract or move the extras aside." >&2
    exit 1
fi
echo "GPU             : ${CUDA_VISIBLE_DEVICES:-not set (defaults to 0)}"
echo ""

mkdir -p "${OUT_BASE}"

N_RUN=0
N_SKIP=0
START_ALL=$(date +%s)

for RST_FILE in "${RST_FILES[@]}"; do
    BASENAME=$(basename "${RST_FILE}" .RST)                  # window_01_43.401A
    PREFIX=$(echo "${BASENAME}" | awk -F_ '{print $1"_"$2}') # window_01

    WIN_DIR="${OUT_BASE}/${BASENAME}"
    mkdir -p "${WIN_DIR}"

    # Skip completed windows BEFORE announcing, so the log reads cleanly.
    if [[ -f "${WIN_DIR}/${BASENAME}.ncrst" ]]; then
        echo "Skipping ${BASENAME} -- already finished"
        N_SKIP=$((N_SKIP + 1))
        continue
    fi

    COORDS="${COORDS_DIR}/${PREFIX}.rst"
    if [[ ! -f "${COORDS}" ]]; then
        echo "ERROR: coordinate file not found: ${COORDS}" >&2
        exit 1
    fi

    echo "=============================="
    echo "Running: ${BASENAME}   ($(date '+%H:%M:%S'))"
    echo "=============================="

    TMP_INPUT="${WIN_DIR}/input.in"
    sed "s|WINDOW_RST|${RST_FILE}|g; s|WINDOW_DIST|${WIN_DIR}/${BASENAME}.dist|g" \
        "${INPUT}" > "${TMP_INPUT}"

    START_W=$(date +%s)

    pmemd.cuda \
        -O \
        -i "${TMP_INPUT}" \
        -p "${PRMTOP}" \
        -c "${COORDS}" \
        -o "${WIN_DIR}/${BASENAME}.out" \
        -r "${WIN_DIR}/${BASENAME}.ncrst" \
        -x "${WIN_DIR}/${BASENAME}.nc"

    ELAPSED=$(( $(date +%s) - START_W ))
    NSDAY=$(grep "ns/day" "${WIN_DIR}/${BASENAME}.out" | tail -1 \
            | awk '{print $4}' || echo "?")
    echo "Finished: ${BASENAME}   ${ELAPSED}s   ${NSDAY} ns/day"
    echo ""
    N_RUN=$((N_RUN + 1))
done

TOTAL=$(( $(date +%s) - START_ALL ))
echo "=============================="
echo "Ran ${N_RUN} window(s), skipped ${N_SKIP}, in $((TOTAL / 60)) min."
echo "=============================="
'''


def _put(path, text, overwrite, mode=None):
    path = Path(path)
    if path.exists() and not overwrite:
        print(f"  kept existing  {path}  (use --overwrite to replace)")
        return
    if not text.endswith("\n"):
        text += "\n"          # pmemd needs a newline after the last '/'
    path.write_text(text)
    if mode:
        path.chmod(mode)
    print(f"  wrote          {path}")


def write_project(args, start_dz, centers, actual_space, nstlim):
    import os
    import shutil
    proj = Path(args.project)
    for sub in ("smd", "seed", "pmf_start_frames"):
        (proj / sub).mkdir(parents=True, exist_ok=True)

    seed = Path(args.restart)
    seed_copy = proj / "seed" / seed.name
    if not seed_copy.exists():
        shutil.copy2(seed, seed_copy)
    top_link = proj / "com_4fs.prmtop"
    if not top_link.exists():
        os.symlink(Path(args.prmtop).resolve(), top_link)

    temp = f"{args.temp:.1f}"
    first = sorted((proj / "restraints").glob("window_01_*.RST"))[0].name
    hold = f"../restraints/{first}"
    span = abs(start_dz - args.end)
    pull_ns = span / args.rate
    win_steps = int(round(args.window_ns * 1000 / args.dt))
    frame_ps = 1000 * args.dt
    ov = args.overwrite

    print("\n" + "=" * 64)
    print(f"PROJECT FILES in {proj.resolve()}")
    print("=" * 64)
    _put(proj / "smd" / "pre_equil_2fs.in", PRE_EQUIL_IN.format(temp=temp, hold_rst=hold), ov)
    _put(proj / "smd" / "continue_3fs.in", CONTINUE_IN.format(temp=temp, hold_rst=hold), ov)
    _put(proj / "smd" / "smd.in", SMD_IN.format(
        ion_label=args.ion, ref_label=args.ref, frame=seed.name,
        z0=start_dz, z1=args.end, rate=args.rate, nstlim=nstlim, pull_ns=pull_ns,
        span=span, dt=args.dt, temp=temp, ntwr_ps=50000 * args.dt,
        ensemble=ENSEMBLE_NPT if args.smd_ensemble == "npt" else ENSEMBLE_NVT), ov)
    _put(proj / "smd" / "extract_window.py", EXTRACT_WINDOW_PY, ov)
    _put(proj / "smd" / "run_smd_and_extract.sh", RUN_SMD_SH.format(
        frame=seed.name, ion_label=args.ion, z0=start_dz, z1=args.end,
        n=len(centers), space=actual_space, seed=seed.name), ov, 0o755)
    _put(proj / "pmf_window.in", WINDOW_IN.format(
        temp=temp, nstlim=win_steps, ns=args.window_ns, dt=args.dt,
        frame_ps=frame_ps, nframes=int(round(win_steps / 1000))), ov)
    _put(proj / "run_pmf_local.sh", RUN_PMF_LOCAL_SH, ov, 0o755)

    print(f"\n  pull        : {start_dz:.3f} -> {args.end:.3f} A, nstlim={nstlim} "
          f"({pull_ns:.2f} ns at dt={args.dt}, {args.smd_ensemble.upper()})")
    print(f"  windows     : {len(centers)}, {actual_space:.4f} A apart, "
          f"{args.window_ns:g} ns each (nstlim={win_steps})")
    print(f"  extraction  : -start {start_dz:.3f} -end {args.end:.3f} -space -{actual_space:.4f}")
    print(f"  equilibration holds the ion with {hold}")
    print("\nNEXT")
    print(f"  cd {proj}/smd && bash run_smd_and_extract.sh")
    print(f"  cd {proj} && nohup bash run_pmf_local.sh > windows.log 2>&1 &")
    print("  WHAM: z = field 7 of each window .dist, k = "
          f"{2 * args.rk2:g} in the metadata (2 x rk2)")


if __name__ == "__main__":
    main()