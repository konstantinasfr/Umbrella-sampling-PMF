# Umbrella-sampling PMF for K⁺ leaving the GIRK cavity — step-by-step protocol

This page describes, command by command, how one potential of mean force (PMF) is computed: from
choosing a frame of an unbiased MD trajectory to the converged free-energy profile. It is written
along a real example and grows as the work proceeds.

**Example used on this page:** GIRK1/2 wild type (G12 WT), RUN3, **frame 444**, with **3 K⁺ in the
Glu–Asn cavity** and no other ion in the cavity.

---

## Overview

| Step | What | Status |
|---|---|---|
| 1 | Choose the starting frame in the MD trajectory (VMD) | ✅ |
| 2 | Find which production file holds that frame | ✅ |
| 3 | Extract the frame as an Amber restart (cpptraj) | ✅ |
| 4 | Check the frame (PDB + VMD) | ✅ |
| 5 | Check that the pore is open below the Asn/Asp ring (`check_gate.py`) | next |
| 6 | Restraint files, pull and window inputs (`make_umbrella_windows_1gap.py --project`) | |
| 7 | Equilibration, SMD pull and frame extraction (`run_smd_and_extract.sh`) | |
| 8 | Umbrella windows (`run_pmf_local.sh`) | |
| 9 | WHAM input (`make_wham_input.sh`) | |
| 10 | Convergence and final PMF (`pmf_convergence.py`) | |
| 11 | Window overlap (`plot_overlap_path.py`) | |

---

## Files you need

| File | What it is |
|---|---|
| `com_4fs.prmtop` | topology of the full system (hydrogen-mass repartitioned, 4 fs) |
| `protein.nc` | the whole production run in one file, used to look at the trajectory in VMD |
| `05_Prod1.mdcrd` … `05_Prod5.mdcrd` | the production run as it was written, in 5 parts: these contain the coordinates the starting frame is taken from |
| `find_original_frame.py` | finds which `05_Prod*.mdcrd` file and which frame in it correspond to a frame of `protein.nc` |

---

## Step 1 — Choose the starting frame

Open the trajectory and look for the situation you want to study:

```bash
vmd com_4fs.prmtop protein.nc
```

For this example we want **3 K⁺ in the Glu–Asn cavity and no other ion there**. Frame **444** has this.

Write down the **residue numbers** of the ions (VMD: *Graphics → Representations*, `resname K+`, then
hover or use the *Pick* tool):

| | Residue number(s) |
|---|---|
| Ion to pull | **2179** |
| Ions in the cavity | **1305, 1306, 1307** |

The pulled ion is the one given to the restraint scripts later (`-ion "resid 2179 and name K+ K"`). The cavity ions
are worth recording because they are what makes this a "3-ion" PMF, and their positions are checked later.

> ⚠️ **VMD counts frames from 0, cpptraj from 1.** The frame you see as 444 in VMD is frame 445 for cpptraj.
> Step 2 takes care of this, but always say which convention a frame number uses.

---

## Step 2 — Find which production file holds the frame

`protein.nc` is the whole run in one file, but the coordinates are taken from the original production files,
`05_Prod1.mdcrd` … `05_Prod5.mdcrd`. The run has **6800 frames in total, 1360 in each of the 5 files**, so:

| Frames of `protein.nc` (1-based) | File | Frame inside that file |
|---|---|---|
| 1 – 1360 | `05_Prod1.mdcrd` | N |
| 1361 – 2720 | `05_Prod2.mdcrd` | N − 1360 |
| 2721 – 4080 | `05_Prod3.mdcrd` | N − 2720 |
| 4081 – 5440 | `05_Prod4.mdcrd` | N − 4080 |
| 5441 – 6800 | `05_Prod5.mdcrd` | N − 5440 |

In general: file = ⌈N / 1360⌉, frame inside it = N − 1360 × (file − 1).

Frame 444 is below 1360, so it is in the first file, `05_Prod1.mdcrd`. Confirm it, because a wrong frame means a
wrong starting structure without any error message:

```bash
python3 find_original_frame.py -ref protein.nc -frame 444 -top com_4fs.prmtop -traj 05_Prod1.mdcrd
```

`find_original_frame.py` compares the frame of `protein.nc` with the frames of the `.mdcrd` file and reports the
one that matches. Use the frame number it reports in Step 3.

---

## Step 3 — Extract the frame as an Amber restart

```bash
cpptraj com_4fs.prmtop
```

then, inside cpptraj:

```
trajin 05_Prod1.mdcrd
trajout frame_444.rst restart onlyframes 444
run
```

This writes `frame_444.rst`, the starting structure of the PMF (coordinates of the full system: protein, membrane,
water and all ions).

> If cpptraj names the file `frame_444.rst.444`, rename it to `frame_444.rst`.

---

## Step 4 — Check the frame

Convert it to PDB and open it:

```bash
ambpdb -p com_4fs.prmtop < frame_444.rst > frame_444.pdb
```
```bash
vmd com_4fs.prmtop frame_444.pdb
```

Check that this is the situation chosen in Step 1:

- ion **2179** is where you want to start pulling it;
- ions **1305, 1306, 1307** are in the Glu–Asn cavity;
- no other K⁺ is in the cavity.

---

## Step 5 — Is the pore open? *(next)*

*(to be written)*
