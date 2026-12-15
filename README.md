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
| 5 | Check that the pore is open below the Asn/Asp ring (`check_gate.py`) | ✅ |
| 6 | Restraint files, pull and window inputs (`make_umbrella_windows_1gap.py --project`) | ✅ |
| 7 | Equilibration, SMD pull and frame extraction (`run_smd_and_extract.sh`) | ✅ |
| 8 | Umbrella windows (`run_pmf_local.sh`) | ✅ |
| 9 | WHAM input (`make_wham_input.sh`) | ✅ |
| 10 | Convergence and final PMF (`pmf_convergence.py`) | ✅ |
| 11 | Window overlap (`plot_overlap_path.py`) | ✅ |

---

## Files you need

| File | What it is |
|---|---|
| `com_4fs.prmtop` | topology of the full system (hydrogen-mass repartitioned, 4 fs) |
| `protein.nc` | the whole production run in one file, used to look at the trajectory in VMD |
| `05_Prod1.mdcrd` … `05_Prod5.mdcrd` | the production run as it was written, in 5 parts: these contain the coordinates the starting frame is taken from |
| `find_original_frame.py` | finds which `05_Prod*.mdcrd` file and which frame in it correspond to a frame of `protein.nc` |
| `check_gate.py` | pore radius of a candidate frame: is the gate below the Asn/Asp ring open? |
| `pmf_convergence.py` | convergence and final PMF; `check_gate.py` also needs it in the same folder |
| `make_umbrella_windows_1gap.py` | writes all restraint files, inputs and run scripts of one PMF (`--project`) |
| `make_wham_input.sh` | WHAM input: one file per window and `wham_metadata.dat` |
| `plot_overlap_path.py` | window histograms and the overlap of neighbouring windows |
| `make_extra_windows.py` | adds windows with a stiffer spring where the overlap is missing (Step 12) |

---

## G12 or G2: what changes

The protocol is the same for both channels; only the residue numbers (Amber numbering of each topology) and the
`-case` / `-channel` flags change. Every step below shows the G12 command, followed by the **G2 version** where it
differs. Steps 1–4 and 7–8 are identical.

| | G12 (GIRK1/2) | G2 (GIRK2) |
|---|---|---|
| `-case` (`check_gate.py`, `pmf_convergence.py`) | `g12` | `g2` |
| `-channel` (`make_umbrella_windows_1gap.py`, labels only) | `G12` (default) | `G2` |
| Glu ring | 99, 424, 748, 1073 | 98, 426, 754, 1082 |
| Asn/Asp ring | 131, 456, 780, 1105 | 130, 458, 786, 1114 |
| HBC (Phe) | 139, 464, 788, 1113 | 138, 466, 794, 1122 |
| **Reference = Ser ring, z = 0** (`-ref`, backbone N CA C O) | 143, 468, 792, 1117 | **142, 470, 798, 1126** ⚠️ |
| **G-loop ring for the blocks** (`-block-all`, CA; GIRK2 Met313) | 260, 585, 909, 1234 | **259, 587, 915, 1243** |

> ⚠️ The G2 Ser ring is taken as the residue 4 after each HBC, as in G12 (139 → 143). **Check it before the first
> G2 run:** the script prints the residue names of the reference group under `REFERENCE GROUP`; all four must be
> `SER`. If they are not, find the right residues and change `-ref`.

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

`find_original_frame.py` compares the frame of `protein.nc` with every frame of the `.mdcrd` file (a fingerprint
of 60 Cα atoms) and reports the one that matches. Output for frame 444:

```
Reference: protein.nc  (topology com_4fs.prmtop)
  6800 frames  (format: NCDF)
  fingerprint on 60 atoms matching 'name CA'

  05_Prod1.mdcrd: 1360 frames (format: NCDF), searching 1..1360

============================================================
BEST MATCH
============================================================
  file:            05_Prod1.mdcrd
  frame IN FILE:   444   <-- use this in trajin
  frame OVERALL:   444
  fingerprint RMS: 0.000004 A
  next best RMS:   0.638686 A

  Unambiguous match.

Extract it with:
  cpptraj com_4fs.prmtop <<EOF
  trajin 05_Prod1.mdcrd 444 444
  trajout frame_444.rst restart
  EOF
```

How to read it:

- **`frame IN FILE`** is the number to use in Step 3 (here 444, in `05_Prod1.mdcrd`).
- **`fingerprint RMS` ≈ 0** (here 0.000004 Å) means the frame is exactly the same structure.
- **`next best RMS`** is clearly larger (here 0.64 Å), so no other frame could be confused with it:
  the script says *Unambiguous match*. If the two numbers were close, check the frame by eye before going on.

---

## Step 3 — Extract the frame as an Amber restart

Use the file and the frame from Step 2:

```bash
cpptraj com_4fs.prmtop
```

then, inside cpptraj, type the commands **one at a time** (Enter after each; pasting all lines at once gives
`Error: Illegal occurrence of newline`):

```
trajin 05_Prod1.mdcrd
```
```
trajout frame_444.rst restart onlyframes 444
```
```
run
```
```
exit
```

This writes `frame_444.rst`, the starting structure of the PMF (coordinates of the full system: protein, membrane,
water and all ions).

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

<p align="center"><img src="images/frame_444_vmd.png" alt="Frame 444 in VMD" width="300"></p>

*Frame 444 in VMD. K⁺ ions: pink spheres. Cyan: selectivity filter; yellow: Glu ring; red: Asn/Asp ring;
white: HBC gate (Phe). Three K⁺ sit in the cavity between the Glu and Asn/Asp rings, with no other ion between the
Asn/Asp ring and the HBC.*

---

## Step 5 — Is the pore open below the Asn/Asp ring?

Before spending GPU time on equilibration, pulling and windows, check that the pore of the chosen frame is open
between the Asn/Asp ring and the HBC gate. A frame with a narrow or closed gate gives a very high barrier and
converges slowly: G12 frame 1287 (narrowest radius ~1.1 Å just above the HBC) gave ~21 kcal/mol at the HBC,
G12 frame 692 (open, ~2.45 Å) gave ~9 kcal/mol. A bare K⁺ ion has a radius of ~1.3 Å.

> ⚠️ `check_gate.py` uses the pore-radius code of `pmf_convergence.py`: **both files must be in the same folder**,
> otherwise it stops with `ModuleNotFoundError: No module named 'pmf_convergence'`.

```bash
python3 check_gate.py -p com_4fs.prmtop -c frame_444.rst -case g12 -plot frame_444_gates.png
```

**G2 version** (only `-case` changes):

```bash
python3 check_gate.py -p com_4fs.prmtop -c frame_XXX.rst -case g2 -plot frame_XXX_gates.png
```

Output for frame 444:

```
frame                              narrowest  at (A from HBC)   at HBC  gate
frame_444.rst                           2.34             -1.1     2.44  OPEN
wrote frame_444_gates.png
```

| Column | Meaning |
|---|---|
| `narrowest` | smallest pore radius between the Asn/Asp ring and 2 Å below the HBC (Å) |
| `at (A from HBC)` | where that narrowest point is; 0 = HBC, negative = below it |
| `at HBC` | pore radius at the HBC itself (Å) |
| `gate` | **OPEN** (≥ 2.3 Å), **NARROW** (1.5–2.3 Å) or **CLOSED** (< 1.5 Å) |

<p align="center"><img src="images/frame_444_gates.png" alt="Pore radius of frame 444" width="320"></p>

*Pore radius of frame 444 from the selectivity filter (top) to below the HBC. Dotted line: HBC; dash-dotted line:
Asn/Asp ring; green dashed line: 2.3 Å (open); red dashed line: 1.5 Å (closed).*

**Frame 444:** the cavity is wide (up to ~5 Å at the Asn/Asp ring), and the narrowest point below it is 2.34 Å,
1.1 Å below the HBC (2.44 Å at the HBC itself). The gate is **OPEN**, so this frame is used for the PMF.

Only frames that come out **OPEN** are used. Several candidate frames can be checked at once:

```bash
python3 check_gate.py -p com_4fs.prmtop -c frame_444.rst frame_692.rst frame_1287.rst -case g12 -plot gates.png -csv gates.csv
```

---

## Step 6 — Restraint files, pull and window inputs

One command writes **every input file** of the PMF into a new project folder, with the numbers of this frame already
filled in: the restraint of every window, the pull, the equilibration and pull inputs, the window input and the
two run scripts. Nothing has to be edited by hand.

```bash
python3 make_umbrella_windows_1gap.py -p com_4fs.prmtop -c frame_444.rst -ion "resid 2179 and name K+ K" -ref "resid 143 468 792 1117 and name N CA C O" -end 0.0 -space 1.0 -rate 1.0 -dt 0.004 -window-ns 5 -block-all "260,585,909,1234@CA : 5.0" -block-side any --project pmf_project_5ns
```

**G2 version** (reference = G2 Ser ring, blocks around the G2 G-loop ring, `-channel G2`; the pulled ion is the
residue number of the ion chosen in Step 1 of that G2 run):

```bash
python3 make_umbrella_windows_1gap.py -p com_4fs.prmtop -c frame_XXX.rst -ion "resid <ion> and name K+ K" -ref "resid 142 470 798 1126 and name N CA C O" -channel G2 -end 0.0 -space 1.0 -rate 1.0 -dt 0.004 -window-ns 5 -block-all "259,587,915,1243@CA : 5.0" -block-side any --project pmf_project_5ns
```

> ⚠️ Without `--project` the script only writes `umbrella_rst_files/` and `smd_pull.rst` into the current folder,
> and all other inputs would have to be made by hand. Always give `--project`.

### What every argument means

| Argument | Meaning |
|---|---|
| `-p com_4fs.prmtop` | topology, with hydrogen-mass repartitioning (allows a 4 fs time step) |
| `-c frame_444.rst` | starting frame from Step 3 |
| `-ion "resid 2179 and name K+ K"` | the ion to pull (residue 2179). `name K+ K` accepts both ways potassium can be named in a topology; the selection must match exactly one atom |
| `-ref "resid 143 468 792 1117 and name N CA C O"` | (G2: `142 470 798 1126`) **reference group, z = 0**: backbone atoms of the Ser ring, one Ser per subunit (143 in GIRK1; 468, 792, 1117 in the three GIRK2), 16 atoms, about 4–5 Å below the HBC. Every z on this page is measured from it. Backbone only, because side chains move towards the ion |
| `-end 0.0` | where the pull and the last window end: at the Ser ring (z = 0) |
| `-space 1.0` | distance between neighbouring windows, 1 Å. The start and the end are kept exact, so the real spacing is slightly different (here 0.9943 Å) |
| `-rate 1.0` | pull speed, 1 Å/ns |
| `-dt 0.004` | time step of the pull and the windows, 4 fs |
| `-window-ns 5` | length of every umbrella window, 5 ns |
| `-block-all "260,585,909,1234@CA : 5.0"` | (G2: `259,587,915,1243@CA`) every **other** K⁺ in the box must stay at least 5 Å from the centre of the CA atoms of residues 260, 585, 909, 1234 (the G-loop ring). No ion can come up into the pore from below. These restraints cost nothing as long as no ion touches its sphere, so they do not change the PMF |
| `-block-side any` | apply this to ions on both sides of the G-loop ring. The cavity ions (1305–1307) also get a sphere, but they are ~25 Å from the G-loop ring, so it never acts on them |
| `--project pmf_project_5ns` | write everything into this new folder |

Settings that keep their default value:

| Default | Meaning |
|---|---|
| `-rk2 2.5` | spring of every window (Amber, kcal/mol/Å²): k = 5.0 in the WHAM convention |
| `-pull-rk2 1.1` | spring that drags the ion during the pull |
| `-temp 303` | temperature (K) of the pull and the windows |
| `-smd-ensemble npt` | the pull runs at constant pressure, like the windows |

### What it does

1. Measures where ion 2179 is in `frame_444.rst`, relative to the Ser ring: the **start of the pull**.
2. Places windows every ~1 Å from that start down to `-end` (0.0).
3. Writes one restraint file per window: a harmonic spring that holds the ion at the window centre along z, plus
   the 186 exclusion spheres for the other ions.
4. Writes the pull restraint (`smd_pull.rst`): the same spring centre moves from the start to the end over the pull,
   dragging the ion down. It uses the same atoms as the windows.
5. Works out the length of the pull and of the windows in MD steps, and writes all inputs and run scripts.

### Output for frame 444

```
Window centres (26):
  window_01:   24.858 A
  window_02:   23.864 A
  window_03:   22.870 A
  window_04:   21.875 A
  window_05:   20.881 A
  window_06:   19.887 A
  window_07:   18.892 A
  window_08:   17.898 A
  window_09:   16.904 A
  window_10:   15.909 A
  window_11:   14.915 A
  window_12:   13.921 A
  window_13:   12.926 A
  window_14:   11.932 A
  window_15:   10.938 A
  window_16:    9.943 A
  window_17:    8.949 A
  window_18:    7.955 A
  window_19:    6.960 A
  window_20:    5.966 A
  window_21:    4.972 A
  window_22:    3.977 A
  window_23:    2.983 A
  window_24:    1.989 A
  window_25:    0.994 A
  window_26:    0.000 A

Wrote 26 window files to .../RUN3/pmf_project_5ns/restraints
Wrote .../RUN3/pmf_project_5ns/smd/smd_pull.rst (with 186 wall blocks)

Verify pull and windows share the same groups:
  grep -h 'igr1=' pmf_project_5ns/smd/smd_pull.rst pmf_project_5ns/restraints/window_01_*.RST
  grep -c '&rst' pmf_project_5ns/smd/smd_pull.rst pmf_project_5ns/restraints/window_01_*.RST   # expect 187

================================================================
PROJECT FILES in .../RUN3/pmf_project_5ns
================================================================
  wrote          pmf_project_5ns/smd/pre_equil_2fs.in
  wrote          pmf_project_5ns/smd/continue_3fs.in
  wrote          pmf_project_5ns/smd/smd.in
  wrote          pmf_project_5ns/smd/extract_window.py
  wrote          pmf_project_5ns/smd/run_smd_and_extract.sh
  wrote          pmf_project_5ns/pmf_window.in
  wrote          pmf_project_5ns/run_pmf_local.sh

  pull        : 24.858 -> 0.000 A, nstlim=6214594 (24.86 ns at dt=0.004, NPT)
  windows     : 26, 0.9943 A apart, 5 ns each (nstlim=1250000)
  extraction  : -start 24.858 -end 0.000 -space -0.9943
  equilibration holds the ion with ../restraints/window_01_24.858A.RST
```

### What the numbers mean

| Number | Meaning |
|---|---|
| **24.858 Å** | ion 2179 starts 24.86 Å above the Ser ring: the start of the pull and the centre of window 1 |
| **26 windows, 0.9943 Å apart** | from 24.858 down to 0.000 Å |
| **186 wall blocks** | one exclusion sphere for every other K⁺ in the box |
| **nstlim = 6214594** | length of the pull: 24.86 Å at 1 Å/ns = 24.86 ns, at 4 fs per step |
| **nstlim = 1250000** | length of every window: 5 ns at 4 fs per step |
| **187** | restraints per file: 1 pull + 186 blocks |

### What it wrote

```
pmf_project_5ns/
├── com_4fs.prmtop                  link to the topology
├── seed/frame_444.rst              copy of the starting frame (never overwritten)
├── restraints/
│   └── window_01_24.858A.RST … window_26_0.000A.RST   one per window
├── pmf_start_frames/               empty; filled in Step 7 with one start structure per window
├── pmf_window.in                   input of one umbrella window (5 ns)
├── run_pmf_local.sh                runs all windows (Step 8)
└── smd/
    ├── smd_pull.rst                pull restraint + the 186 blocks
    ├── pre_equil_2fs.in            50 ps at 2 fs, holds the ion at its start
    ├── continue_3fs.in             75 ps at 3 fs, same restraint
    ├── smd.in                      the pull: nstlim 6214594, dt 0.004
    ├── extract_window.py           takes one frame of the pull per window
    └── run_smd_and_extract.sh      runs Step 7
```

### Check

The pull and the windows must use the same ion and the same reference atoms:

```bash
grep -h 'igr1=' pmf_project_5ns/smd/smd_pull.rst pmf_project_5ns/restraints/window_01_*.RST | sort -u | head -3
```

The first `igr1=` line, the pulled ion, must be the same in both files.

```bash
grep -c '&rst' pmf_project_5ns/smd/smd_pull.rst pmf_project_5ns/restraints/window_01_*.RST
```

Both files must show **187**.

---

## Step 7 — Equilibration, pull and window start structures

The umbrella windows need one starting structure each, with the ion already at that window's centre. They come from
a **steered-MD (SMD) pull**: the ion is dragged slowly from its start (24.86 Å) down to the Ser ring (0 Å), and
the frame closest to each window centre is kept. One script, written in Step 6, does all of it.

Run it **inside the `smd` folder** of the project, because it finds its files with relative paths
(`../com_4fs.prmtop`, `../seed/frame_444.rst`, …):

```bash
cd pmf_project_5ns/smd
```

Choose the GPU (here GPU 1; `nvidia-smi` shows which one is free):

```bash
export CUDA_VISIBLE_DEVICES=1
```

Start it in the background, so it keeps running when the terminal is closed, and write everything it prints
to `smd.log`:

```bash
nohup bash run_smd_and_extract.sh > smd.log 2>&1 &
```

Follow it (Ctrl+C stops only the viewing, not the run):

```bash
tail -f smd.log
```

The pull is 24.86 ns long; at ~90 ns/day on one RTX 3090 the whole step takes about **6–7 hours**.

### What the script does

| | Step | Input | What happens | Output |
|---|---|---|---|---|
| 1 | Gentle equilibration | `pre_equil_2fs.in` | 50 ps at 2 fs, starting from `../seed/frame_444.rst`. New velocities at 303 K, fixed box. The ion is held at its start position by the restraint of window 1 (`../restraints/window_01_24.858A.RST`), which also contains the 186 blocks | `pre_equil_2fs.ncrst` |
| 2 | Continuation | `continue_3fs.in` | 75 ps at 3 fs, same restraint, so the system gets used to a longer time step before the pull | `continue_3fs.ncrst` |
| 3 | SMD pull | `smd.in`, `smd_pull.rst` | 6,214,594 steps of 4 fs = 24.86 ns at constant pressure. The spring centre moves from 24.858 to 0.000 Å at 1 Å/ns and drags the ion down; the blocks keep all other ions out of the pore | `smd.nc` (one frame every 4 ps), `smd_pull.dist` (ion position every 4 ps) |
| 4 | Imaging | — | cpptraj centres the protein (`:1-1300`) and puts every molecule back into the box, so the ion and the protein are not split across the periodic boundary | `smd_imaged.nc` |
| 5 | Window start structures | `extract_window.py` | for every window centre (24.858, 23.864, … 0.000 Å) it finds the frame of the pull where the ion is closest to that centre (field 8 of `smd_pull.dist`, the pulled distance) and writes it as a restart file | `window_01.rst … window_26.rst`, copied to `../pmf_start_frames/` |

The pull itself is not used in the PMF; it only makes the starting structures. Its work and its non-equilibrium
character are thrown away with it, and every window then samples at equilibrium (Step 8).

### When it is done

The log ends with:

```
Starting structures : 26  in ../pmf_start_frames/
Restraint files     : 26  in ../restraints/
Done. Next:  cd .. && nohup bash run_pmf_local.sh > windows.log 2>&1 &
```

The two numbers must be equal: window *N* is started from `window_NN.rst` with the restraint file of window *N*.

### Checks

**The pull went all the way.** After step 3 the log prints where the pull started and ended (field 8 of
`smd_pull.dist`); it should be close to 24.86 and 0.00:

```
  pull started at 24.8…
  pull ended   at 0.…
```

**Every window got a close frame.** In step 5, every line should read `window_NN: target=…, closest=…, diff=… Å`.
A line starting with `WARNING` means no frame of the pull was within 0.1 Å of that window centre.

**No blocked ion was pushed.** Fields 9 onward of `smd_pull.dist` are the distances of the other ions to the
G-loop ring. None of them should go below 5 Å (this prints nothing if all is well):

```bash
awk 'NR>1{for(i=9;i<=NF;i++) if($i<5) print "line",NR,"field",i,$i}' smd_pull.dist | head
```

### If something has to be redone

Steps that already finished can be skipped. For example, to redo only the extraction (step 5):

```bash
FROM=5 bash run_smd_and_extract.sh
```

`FROM=4` redoes imaging and extraction; `FROM=3` redoes the pull, imaging and extraction.

---

## Step 8 — Umbrella windows

Every window is an ordinary MD simulation of 5 ns in which a spring holds the ion near that window's centre along z.
Together, the 26 windows sample the whole path from 24.86 Å down to the Ser ring; Step 10 turns them into the PMF.

> ⚠️ Start this only **after Step 7 has finished**: it needs the 26 start structures in `pmf_start_frames/`, which
> Step 7 writes at its very end. Started too early, it stops with `ERROR: counts differ`.

Run it from the **project folder** (one level above `smd`):

```bash
cd pmf_project_5ns
```

Choose the GPU:

```bash
export CUDA_VISIBLE_DEVICES=1
```

Start all windows in the background, with a log:

```bash
nohup bash run_pmf_local.sh > windows.log 2>&1 &
```

Follow it:

```bash
tail -f windows.log
```

26 windows × 5 ns = 130 ns: about **1.5 days** on one RTX 3090 at ~90 ns/day. The windows run one after the other.

### What the script does

1. **Checks** that `com_4fs.prmtop`, `pmf_window.in`, `restraints/` and `pmf_start_frames/` exist, that
   `pmf_window.in` ends with a newline (without it pmemd stops with `Fortran runtime error: End of file`) and has no
   `jar=1` (that would move the spring centre during the window), and that there are as many start structures as
   restraint files, so that every window gets its own start.
2. **For every window**, in the order window_01 … window_26:
   - makes the folder `windows/window_NN_<centre>A/`;
   - writes its input `input.in`: `pmf_window.in` with this window's restraint file and output file filled in;
   - runs it with `pmemd.cuda`, starting from `pmf_start_frames/window_NN.rst`.

`pmf_window.in` (written in Step 6) runs each window for 1,250,000 steps of 4 fs = 5 ns at 303 K and constant
pressure, starts with new velocities (`tempi=303`), and writes the ion position every 100 steps (0.4 ps) and a
trajectory frame every 1000 steps (4 ps).

### What it writes, per window

```
windows/window_01_24.858A/
├── input.in                    the input of this window
├── window_01_24.858A.out       pmemd output (energies, speed in ns/day)
├── window_01_24.858A.nc        trajectory, one frame every 4 ps
├── window_01_24.858A.ncrst     final restart: written only when the window finished
└── window_01_24.858A.dist      ion position every 0.4 ps: the data for the PMF
```

In the `.dist` file, **field 7 is the z of the pulled ion** (used for the PMF), field 8 the restrained distance,
and fields 9 onward the distances of the blocked ions to the G-loop ring.

### Log

For every window the log shows when it started and how long it took:

```
==============================
Running: window_01_24.858A   (14:02:11)
==============================
Finished: window_01_24.858A   4800s   90.0 ns/day
```

and at the end:

```
==============================
Ran 26 window(s), skipped 0, in … min.
==============================
```

### If it stops

The script can simply be started again with the same command. A window whose `.ncrst` exists is skipped
(pmemd writes that file only when the window has finished), and a window that was interrupted is run again from
the start.

To see which windows have finished:

```bash
ls windows/*/*.ncrst | wc -l
```

### Checks

**No blocked ion was pushed** in any window (prints nothing if all is well):

```bash
awk 'NR>1{for(i=9;i<=NF;i++) if($i<5) print FILENAME,"line",NR,"field",i,$i}' windows/*/*.dist | head
```

---

## Step 9 — WHAM input

*(G2: from here on, the only change is `-case g2` in `pmf_convergence.py`.)*

WHAM needs, for every window, a file with the ion position over time, and one list of all windows with their centre
and spring constant. `make_wham_input.sh` makes both from the files of Step 8. Run it in the project folder:

```bash
cd pmf_project_5ns
```
```bash
bash make_wham_input.sh
```

### What it does

For every window that **finished** (it has its `.ncrst`):

1. reads the window's `.dist` file and keeps two columns: **time in ps** (step × 0.004) and **field 7, the z of the
   pulled ion**;
2. writes them to `windows/window_NN_<centre>A/window_NN_<centre>A_wham.dat`;
3. reads the window's centre (`r2`) and spring (`rk2`) from its restraint file and adds one line to
   `wham_metadata.dat`: file, centre, **k = 2 × rk2** (WHAM writes the spring as ½ k (z − z₀)², Amber as
   rk2 (z − z₀)²).

Unfinished windows are left out, and it says so.

### Output (example from another run, G12 frame 1287)

```
  window_01_23.655A        centre   23.655  k   5.0   12499 rows  5.00 ns
  window_02_22.669A        centre   22.669  k   5.0   12499 rows  5.00 ns
  ...
  window_25_0.000A         centre    0.000  k   5.0   12499 rows  5.00 ns
wrote wham_metadata.dat: 25 windows (0 not finished), dt 0.004 ps
```

Check: every window has ~12,500 rows (5 ns at one value every 0.4 ps) and **k 5.0**, and none is "not finished".

---

## Step 10 — Convergence and final PMF

`pmf_convergence.py` runs WHAM several times, on more and more data of every window, and plots the PMF of each.
If the last curves lie on top of each other, the PMF has converged. It also gives the final PMF and its numbers.

```bash
python3 pmf_convergence.py -wham /home/ziyue/wham/build/wham -project . -label "G12 f444" -meta wham_metadata.dat -cuts 1 2 3 4 5 -discard 0 -end none -case g12 -temp 303 -radius -out conv
```

| Argument | Meaning |
|---|---|
| `-wham /home/ziyue/wham/build/wham` | the Grossfield WHAM program (`/usr/bin/wham` on this machine is a different program) |
| `-project .` | the project folder: it finds the topology, the start structure and the reference group (from `smd/smd_pull.rst`) itself |
| `-label "G12 f444"` | name of the run on the plot and in the tables |
| `-meta wham_metadata.dat` | the list of windows from Step 9 |
| `-cuts 1 2 3 4 5` | compute the PMF from 0–1, 0–2, 0–3, 0–4 and 0–5 ns of every window |
| `-discard 0` | where every slice starts: 0 = from the beginning (with `-discard 1` the slices are 1–2 … 1–5 ns) |
| `-end none` | keep the curve down to the last window (the pull ended at the Ser ring) |
| `-case g12` | ring residues of the channel (`g2` for GIRK2) |
| `-temp 303` | temperature (K) |
| `-radius` | add a panel with the pore radius of the start structure |
| `-out conv` | output folder |

The **zero** of every curve is set where the pore radius of the start structure reaches 1.4 Å just below the
selectivity filter, and everything above it is cut off. The Glu, Asn/Asp and HBC rings are found from the
topology and drawn as lines.

### What it writes, in `conv/`

| File | Contents |
|---|---|
| `convergence.png` | the PMF of every slice (light → dark = more data) and the pore radius |
| `convergence_summary.csv` | per slice: zero, F at the Glu, Asn/Asp and HBC rings, cavity ΔG (Glu → Asn/Asp), Asn/Asp → HBC; last line: **largest change between the last two slices** |
| `window_drift.csv` | per window: mean ion position in the first and the second half, the shift between them, and the spread |
| `G12_f444/pmf_<slice>.dat` | the PMF of every slice (z, F, error) |

### How to judge convergence

- **Converged:** the PMF changes by less than **0.3 kcal/mol (≈ 0.5 kT)** anywhere along the path when the last
  nanosecond is added (the last line of `convergence_summary.csv`).
- **The first nanosecond:** if the curves move steadily in one direction from slice to slice, the start of every
  window is still relaxing after the pull. Run again with that part left out and compare:

  ```bash
  python3 pmf_convergence.py -wham /home/ziyue/wham/build/wham -project . -label "G12 f444" -meta wham_metadata.dat -cuts 2 3 4 5 -discard 1 -end none -case g12 -temp 303 -out conv_drop1
  ```

  (`-cuts 3 4 5 -discard 2 -out conv_drop2` leaves out 2 ns.)
- **Drift or noise:** compute the PMF from separate 1 ns blocks. If the values go up and down without a trend, what
  is left is noise; if they keep moving in one direction, the windows are still drifting:

  ```bash
  for b in 1 2 3 4; do python3 pmf_convergence.py -wham /home/ziyue/wham/build/wham -project . -label "G12 f444" -meta wham_metadata.dat -cuts $((b+1)) -discard $b -end none -case g12 -temp 303 -out conv_block_$b; done
  ```
  ```bash
  for b in 1 2 3 4; do grep growing conv_block_$b/convergence_summary.csv | cut -d, -f2,13,16,17; done
  ```

  The printed columns are: slice, F at the HBC, cavity ΔG, Asn/Asp → HBC.
- **A window that moves:** `window_drift.csv` shows windows whose ion moved between the two halves (a large
  `shift`) or that are much wider than ~0.35 Å (`sd`). To see how the ion in one window moved, nanosecond by
  nanosecond (here window 11):

  ```bash
  f=$(ls windows/window_11_*/*_wham.dat); awk '{b=int(($1-0.001)/1000); s[b]+=$2; n[b]++} END{for(i=0;i<5;i++) printf "  %d-%d ns: %.2f\n", i, i+1, s[i]/n[i]}' $f
  ```

  A window that moves only during its first nanoseconds and then stays is still equilibrating; that part is left
  out as equilibration.

---

## Step 11 — Window overlap

Neighbouring windows must overlap, otherwise WHAM cannot connect them. `plot_overlap_path.py` plots the histogram of
every window and the overlap of every pair of neighbours. It needs Step 10 first: it reads the zero and the end of
the curve from `conv/convergence_summary.csv`.

```bash
python3 plot_overlap_path.py -windows windows -label "G12 f444" -summary conv/convergence_summary.csv -suffix _wham.dat -discard_ps 1000 -out overlap.png -csv overlap.csv
```

| Argument | Meaning |
|---|---|
| `-windows windows` | the window folder (several folders can be joined with commas, e.g. `windows,extra/windows`) |
| `-label "G12 f444"` | must be the same label as in Step 10, so the right zero and end are read |
| `-summary conv/convergence_summary.csv` | zero and end of the curve, from Step 10 |
| `-suffix _wham.dat` | the per-window files of Step 9 |
| `-discard_ps 1000` | leave out the first 1000 ps (1 ns) of every window, as in the PMF |
| `-out`, `-csv` | the figure, and a table with the overlap of every pair of neighbours |

### How to read it

- **Overlap (OVL)** = the share of two neighbouring histograms that lies at the same z (0 = none, 1 = identical).
  With windows 1 Å apart and rk2 = 2.5, good windows give **≈ 0.15**.
- Links **below 0.05** inside the reported path are drawn as **red crosses**: the two windows hardly connect there.
- **Grey** = outside the reported range (above the PMF zero or below its end). A gap there does not change the
  reported curve.

If there is a red cross, go to Step 12.

---

## Step 12 — Extra windows where the overlap is missing

*(Example from another run: G12 RUN3 frame 5377, same protocol.)*

### Find the gap

The overlap plot of frame 5377 has one red cross inside the path, between windows 5 and 6 at z ≈ 20.5 Å
(OVL = 0.029). This is at the Glu ring, where the force on the ion is large and the ion is pushed away from the
window centre.

<p align="center"><img src="images/f5377_overlap.png" alt="Window overlap of G12 frame 5377" width="700"></p>

The mean and spread (sd) of every window are in `conv/window_drift.csv`:

| Window | Centre (Å) | Mean z (Å) | sd (Å) | Covers (mean ± sd) |
|---|---|---|---|---|
| 5 | 20.914 | 21.30 | 0.36 | 20.94 – 21.66 |
| 6 | 19.918 | 19.83 | 0.33 | 19.50 – 20.16 |

Nothing covers **20.2 – 20.9 Å**. Two new windows go there, at **20.7** and **20.3 Å**.

### Make the extra windows

In the project folder:

```bash
python3 make_extra_windows.py -add 20.7:10:5 20.3:10:6 -out extra
```

Every `-add` entry is **CENTRE:RK2:FROM_WINDOW**:

| Entry | Centre | rk2 | Starts from |
|---|---|---|---|
| `20.7:10:5` | 20.7 Å | 10 | last frame of window 5 (the closest, above) |
| `20.3:10:6` | 20.3 Å | 10 | last frame of window 6 (the closest, below) |

| Argument | Meaning |
|---|---|
| `-add` | one entry per new window |
| `-out extra` | output folder; the existing windows are not touched |
| `-ns` | window length (default 5 ns) |

**rk2 = 10** (4 × the normal 2.5) holds the ion at the centre even where the force is large, so the window lands in
the gap instead of sliding to a neighbour.

### What it does

- Copies the first restraint file and changes only the centre (`r2`, `r3`) and spring (`rk2`, `rk3`) of the pulled
  ion; the 186 blocking restraints stay the same.
- Takes the newest `.ncrst` of the window named in `FROM_WINDOW` as the start structure.
- Writes `extra/restraints/`, `extra/pmf_start_frames/`, `extra/pmf_window.in`, `extra/run_pmf_local.sh` and a link
  to `com_4fs.prmtop`.

### Output for frame 5377

```
template restraint : restraints/window_01_24.898A.RST
window length      : 5 ns = nstlim 1250000 at dt 0.004

new     centre   rk2  start structure
01      20.700    10  windows/window_05_20.914A/window_05_20.914A.ncrst
02      20.300    10  windows/window_06_19.918A/window_06_19.918A.ncrst

wrote extra/restraints/ (2 files), extra/pmf_start_frames/, extra/pmf_window.in, extra/run_pmf_local.sh, extra/com_4fs.prmtop -> .../com_4fs.prmtop

run:  cd extra && nohup bash run_pmf_local.sh > windows.log 2>&1 &
```

### Run them

Choose the GPU and start them in the background (2 windows × 5 ns, about 3 h on one GPU):

```bash
cd extra
```
```bash
export CUDA_VISIBLE_DEVICES=1
```
```bash
nohup bash run_pmf_local.sh > windows.log 2>&1 &
```

Follow the log (Ctrl+C stops watching, not the job):

```bash
tail -f windows.log
```

### After they finish

Run Steps 9–11 again with both window folders: the WHAM input of `extra/` (its lines have **k = 20**, 2 × rk2 10) is
added to the main one, and the overlap plot reads `-windows windows,extra/windows`. The new windows are labelled
`x1`, `x2` on the plot. The red cross at 20.5 Å should be gone.

---

## Reporting

For every PMF, report:

- the number of K⁺ in the cavity, the start frame, and whether the gate was open (Step 5);
- the window length, how much of every window was left out as equilibration, and the largest change over the last
  nanosecond (Step 10);
- F at the HBC, the cavity ΔG (Glu → Asn/Asp) and Asn/Asp → HBC, with the spread from the 1 ns blocks;
- that all links inside the path overlap (Step 11).
