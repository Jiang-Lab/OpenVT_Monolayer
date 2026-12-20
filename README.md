# OpenVT_Monolayer

Source code for [CompuCell3D](https://compucell3d.org) and [Artistoo](https://artistoo.net)
implementations of the monolayer growth reference model of [OpenVT](https://openvt.org).

## Contents
* [**CompuCell3D**](#compucell3d)
* [**Artistoo**](#artistoo)

## Software license
See [LICENSE](LICENSE).

## Installation & system requirements

## CompuCell3D

The [CompuCell3D projects](CompuCell3D/) implement the OpenVT monolayer benchmark in the Cellular Potts framework. The repository contains four workflows, from tissue relaxation to growth with contact inhibition.

### Projects

| Workflow | Open in CompuCell3D Player | What it does |
| --- | --- | --- |
| Relaxation | [11 cells](CompuCell3D/1_relaxation/RELAXATION/Relaxation11Cells/Relaxation.cc3d) or [11 + 10 cells](CompuCell3D/1_relaxation/RELAXATION/Relaxation11%2B10Cells/Relaxation.cc3d) | Tracks cell positions and tissue width during mechanical relaxation. The [relaxation folder](CompuCell3D/1_relaxation/) also includes tissue-width CSVs for both setups. |
| Growth without inhibition | [Monolayer.cc3d](CompuCell3D/2_no_inhibition/Monolayer_no_inhibition/Monolayer.cc3d) | Runs the baseline with both contact-inhibition thresholds set to zero. Records growth metrics, cell snapshots and the final neighbor-count distribution. |
| Time to 10,000 cells | [Monolayer.cc3d](CompuCell3D/3_time_to_10k/Monolayer_time_to_10k/Monolayer.cc3d) | Records cell-count milestones. The [parameter-sweep runner](CompuCell3D/3_time_to_10k/Monolayer_time_to_10k/run_beta_gamma.sh) saves per-run and per-parameter time-to-target summaries. |
| Growth with inhibition | [Monolayer.cc3d](CompuCell3D/4_inhibition/Monolayer_snapshots_to_10k/Monolayer.cc3d) | Exports time series and snapshots for growth with contact inhibition. The [snapshot sweep runner](CompuCell3D/4_inhibition/Monolayer_snapshots_to_10k/run_beta_gamma.sh) runs separate area-threshold (`beta`) and free-boundary-fraction (`gamma`) sweeps, with the other threshold set to zero. |

### Run a project

1. Install [CompuCell3D](https://compucell3d.org/) with Player. The project descriptors declare format version `4.6.0`. The scripts use the CompuCell3D Python environment; the monolayer models use NumPy, and the no-inhibition variant also imports SciPy.
2. Clone or download the repository. Keep each `.cc3d` file next to its own `Simulation/` directory. The XML defines the simulation configuration, while the Python steppables implement model behavior and record outputs.
3. Open the desired `.cc3d` file in Player and press **Run**. For batch jobs, use Bash and inspect the runner's options with `bash run_multiple.sh --help` or `bash run_beta_gamma.sh --help` from its project folder. The supplied runners contain machine-specific defaults: point the runner at your CompuCell3D executable, the checked-out project and a writable output directory before launching. Use the path flags listed in the help; where no project-path flag is available, update the project path in a local copy of the script.

For example, from the repository root, preview the inhibition sweep without launching simulations:

```bash
bash CompuCell3D/4_inhibition/Monolayer_snapshots_to_10k/run_beta_gamma.sh \
  --project "$PWD/CompuCell3D/4_inhibition/Monolayer_snapshots_to_10k/Monolayer.cc3d" \
  --dry-run
```

The monolayer workflows write `CC3D_5T_Monolayer_Metric_Data.csv` and, depending on the run configuration, cell centroid and cell-property snapshots. When present, `timing.csv` maps snapshot indices to recorded times. The time-to-target workflow also writes `cell_count_milestones.csv`. MCS means Monte Carlo steps.

## Artistoo

```
Artistoo/
├── 1_relaxation/      relax.js                         (cell-relaxation / d90 test)
├── 2_no_inhibition/   monolayer_B0.00_G0.00x1000.js    (beta=0, gamma=0, 1000 cells; + Roman render)
├── 3_time_to_10k/     monolayer_B0.00_G0.00x10000.js   (time to 10,000 cells, sweeps + replicates)
│                      run_sensitivity.sh  run_replicates.sh
└── 4_inhibition/      monolayer_B0.00_G0.00x10000.js   (calibrated beta/gamma, snapshots to 10,000 cells)
                       run_extrapolated.sh
```

---

## 0. One-time setup

```bash
cd ~/.ssh/OpenVT_Monolayer/Artistoo
npm install mersenne-twister canvas minimist
```

Make the scripts executable once: `chmod +x */*.sh`

---

## 1. Relaxation: `1_relaxation/`

```bash
cd 1_relaxation
node relax.js
```

Runs 100 repeats of each of two strip simulations (11 cells; 11 center + 10
boundary cells) and writes three tab-separated CSVs into the current folder:
`average_sim1_11_cells.csv`, `average_sim2_11_center_cells.csv`,
`average_sim2_21_cells.csv`. Time is normalized by 155 MCS, distances by the
cell diameter (10 px). `--x <seed>` changes the base seed.


---

## 2. No inhibition (beta = 0, gamma = 0): `2_no_inhibition/`

```bash
cd 2_no_inhibition
mkdir -p results_1000 && cd results_1000
node ../monolayer_B0.00_G0.00x1000.js
```

Settings are the constants at the top of the file: `TARGET_CELLS`,
`EXPORT_INTERVAL` (snapshot every N MCS, default 155), `INITIAL_VOLUME` (50),
and `CI_PARAMS.beta` / `.gamma` (both 0 here).

### Roman render (area-colored PNG, 300 cells)

```bash
cd 2_no_inhibition
./run_roman_300.sh
```

It patches a temporary copy to stop at 300 cells on an 800x800 lattice, writes
into `results_roman_300/`, and produces `roman_300cells.png` (8000x8000). Tunables
are inside `exportRomanPNG`: `C_MAX` / `C_MIN` (end colors), `CONTRAST_GAMMA`
(0.5; 1.0 = plain linear colormap), `BORDER_WIDTH_PX` (3).

---

## 3. Time to 10,000 cells with inhibition: `3_time_to_10k/`

All scripts write one sub-folder per sim under `results_sensitivity/` and
record finished sims in `completed_sensitivity.txt`, so re-running a script skips
anything already done.

### 3a. Beta and gamma sweeps

```bash
cd 3_time_to_10k
nohup ./run_sensitivity.sh > sensitivity.log 2>&1 &
```

- Beta sweep with gamma = 0 (12 values, including 1.01 and 1.02) and gamma sweep
  with beta = 0 (0.50 to 0.95 in steps of 0.05), 22 sims in total.
- All 22 launch at once, so you need about 22 free cores.
- Folders: `betasweep_B<beta>_G0.0/`, `gammasweep_B0.0_G<gamma>/`.

### 3b. Replicates (both branches)

```bash
./run_replicates.sh            # both branches
./run_replicates.sh beta       # beta only
./run_replicates.sh gamma      # gamma only
```

- 5 replicates per value, at most 24 running at once (batched).
- Gamma list: 0.08, 0.12, 0.16, 0.45, 0.50, 0.55, 0.70, 0.75, 0.80 (45 sims).
- Beta list: edit `BETA_VALS` at the top of the script (defaults are the six
  calibrated betas from `run_extrapolated.sh`, so 30 sims).
- Folders: `gammareplicate_G<gamma>_rep<n>/`, `betareplicate_B<beta>_G0.0_rep<n>/`.
- Each replicate gets a fresh random seed automatically.

Use `nohup ... &` (as above) for anything long, so it survives you closing the terminal.

---

## 4. Snapshots to 10,000 cells at calibrated beta/gamma: `4_inhibition/`

```bash
cd 4_inhibition
nohup ./run_extrapolated.sh > extrapolated.log 2>&1 &
```

Runs 11 sims at once (6 beta with gamma = 0, 5 gamma with beta = 0) using the
beta/gamma values hard-coded at the top of the script, each chosen to hit a target time of
1.1x, 2x, 5x, 10x, 20x and 40x of the baseline tau0 = 13.57. Snapshots are written
every 500 MCS. If you recalibrate, replace the `BETA_VALS` / `GAMMA_VALS` lists with the
output of `plot_and_fit_sensitivity.py`.

---

## What each run writes

Into its own folder:

| File | Contents |
|---|---|
| `snapshot_<n>.csv` | one row per cell: `x,y,r,a,f` (positions and radius divided by R0 = sqrt(50/pi), `a` = actual/target area, `f` = free fraction) |
| `timing.csv` | `index,t`, where `t` = MCS / tau0 and tau0 = 770 MCS |
| `simulation_log.txt` | full log, including every division |
| `final_state_cells_<N>.png`, `roman_<N>cells.png` | only if `canvas` is installed |

`snapshot_0.csv` is taken right after the 50-MCS burn-in (t = 0).


