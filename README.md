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
