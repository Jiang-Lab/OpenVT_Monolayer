from cc3d.cpp.PlayerPython import *
from cc3d import CompuCellSetup
import os
import csv
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import numpy as np
from cc3d.core.PySteppables import *


# ==============================
# CONFIGURATION & PARAMETERS
# ==============================

# Physical parameters
A00: float = 50.0                         # Equilibrium cell area
T: float = 155.0                          # Time scale (MCS)
R: float = np.sqrt(A00 / np.pi)           # Equilibrium cell radius
M: float = 1.0                            # Reference mass scale
tau: float = 5.0 * T                      # Cell cycle duration = 5T = 775 MCS
alpha: float = A00 / tau                  # Linear cell growth rate

# Contact inhibition parameters
beta: float = 1.01
gamma: float = 0.0
contact_inhibition_type: str = "1_AND_2"  # "1", "2", "3" (none), "1_AND_2"

beta = float(os.environ.get("BETA", beta))
gamma = float(os.environ.get("GAMMA", gamma))
rep = int(os.environ.get("REP", "0"))
iteration = int(os.environ.get("ITERATION", "-1"))
run_number: int = int(os.environ.get("RUN", "0"))

SEED: int = int(os.environ.get("K_SEED", "-1"))
if SEED >= 0:
    np.random.seed(SEED)

# Division
USE_STOCHASTIC_DIVISION: bool = True
SIMULATION_MODE: str = "stochastic"
DIVISION_MU: float = 2.0
DIVISION_SIGMA: float = 0.4
DIVISION_EPS: float = 1e-9                
RESAMPLE_X_AT_DIVISION: bool = True     

# Termination
TERMINATION_CELL_COUNT: int = int(os.environ.get("K_CELL_COUNT", "10001"))
MAX_MCS: int = int(os.environ.get("K_MAX_MCS", "1000000"))

# -----------------------------------------------------------------------------
# Output mode
# -----------------------------------------------------------------------------
def _env_int(name: str, default: int) -> int:
    return int(os.environ.get(name, str(default)))

SWEEP_MIN_CELLS: int = _env_int("K_SWEEP_MIN_CELLS", 10000)
_sweep_env = os.environ.get("K_SWEEP_MODE", "auto").strip().lower()
if _sweep_env in ("1", "true", "yes", "on"):
    SWEEP_MODE: bool = True
elif _sweep_env in ("0", "false", "no", "off"):
    SWEEP_MODE = False
else:                                     # "auto"
    SWEEP_MODE = TERMINATION_CELL_COUNT >= SWEEP_MIN_CELLS

if SWEEP_MODE:
    METRIC_EVERY_MCS: int = _env_int("K_METRIC_EVERY", 1000)             # metric CSV rows
    SNAPSHOT_EVERY_CELLS: int = _env_int("K_SNAPSHOT_EVERY_CELLS", 1000) # 0 = off
    SNAPSHOT_EVERY_MCS: int = _env_int("K_SNAPSHOT_EVERY", 0)            # 0 = off
else:
    METRIC_EVERY_MCS = _env_int("K_METRIC_EVERY", 10)
    SNAPSHOT_EVERY_CELLS = _env_int("K_SNAPSHOT_EVERY_CELLS", 0)
    SNAPSHOT_EVERY_MCS = _env_int("K_SNAPSHOT_EVERY", 50)

FINAL_SNAPSHOT: bool = os.environ.get("K_FINAL_SNAPSHOT", "1") == "1"
MILESTONE_EVERY_CELLS: int = _env_int("K_MILESTONE_EVERY", 1000)

ENABLE_VIS_FIELDS: bool = os.environ.get("K_VIS_FIELDS", "0" if SWEEP_MODE else "1") == "1"

INHIBITION_EVERY_MCS: int = max(1, _env_int("K_INHIBITION_EVERY", 1))

# Player plot windows
SHOW_PLOTS: bool = False
SHOW_THEORY_ON_PLOTS: bool = False
RESET_LATTICE_FIELD_EACH_STEP: bool = True

# Run identifier
def _fmt_token(x: float, ndigits: int = 2) -> str:
    return f"{x:.{ndigits}f}".replace('.', 'p')

RUN_TAG: str = f"beta_{_fmt_token(beta)}__gamma_{_fmt_token(gamma)}__rep_{rep:03d}__{SIMULATION_MODE}"

# ==============================
# CELL-LEVEL UTILITIES
# ==============================

def sample_truncated_normal(mu: float = 2.0, sigma: float = 0.4, min_val: float = 1e-12) -> float:
    """Sample from a normal distribution truncated below at min_val."""
    x = np.random.normal(mu, sigma)
    while x <= min_val:
        x = np.random.normal(mu, sigma)
    return x

def compute_relative_area(cell) -> float:
    return float(cell.volume) / A00

def compute_compressed_size(cell) -> float:
    tvol = getattr(cell, "targetVolume", None)
    if tvol is None or tvol <= 0:
        return 0.0
    return float(cell.volume) / float(tvol)

def compute_free_surface_fraction(steppable: SteppableBasePy, cell) -> float:
    free_surface = 0.0
    total_surface = 0.0
    for neighbor, common_surface_area in steppable.get_cell_neighbor_data_list(cell):
        total_surface += common_surface_area
        if neighbor is None:
            free_surface += common_surface_area
    return (free_surface / total_surface) if total_surface > 0.0 else 0.0

def cell_neighbor_summary(steppable: SteppableBasePy, cell) -> Tuple[int, float, float, int]:
    """One pass over a cell's neighbor list: (n_neighbors, free, total, n_medium_entries)."""
    n_nbrs = 0
    free_surface = 0.0
    total_surface = 0.0
    n_free_entries = 0
    for neighbor, common_surface_area in steppable.get_cell_neighbor_data_list(cell):
        total_surface += common_surface_area
        if neighbor is None:
            free_surface += common_surface_area
            n_free_entries += 1
        else:
            n_nbrs += 1
    return n_nbrs, free_surface, total_surface, n_free_entries

def can_cell_grow(rel_area: float, free_frac: float) -> bool:
    if contact_inhibition_type == "1":
        return rel_area >= beta
    if contact_inhibition_type == "2":
        return free_frac >= gamma
    if contact_inhibition_type == "3":
        return True
    if contact_inhibition_type == "1_AND_2":
        return (rel_area >= beta) and (free_frac >= gamma)
    raise ValueError("Invalid contact inhibition type!")

def _pixel_xyz(pt) -> Tuple[int, int, int]:
    """Handle both pixel-tracker return styles (Point3D or PixelTrackerData)."""
    p = pt if hasattr(pt, "x") else pt.pixel
    return p.x, p.y, p.z

# ==============================
# TISSUE-LEVEL UTILITIES
# ==============================

def non_dimensional_area(cell_list: Iterable) -> float:
    total_vol = sum(cell.volume for cell in cell_list)
    return float(total_vol) / (R ** 2)

def compute_center_of_mass(cell_list: Iterable) -> Tuple[float, float]:
    n = len(cell_list)
    if n == 0:
        return 0.0, 0.0
    cx = sum(cell.xCOM for cell in cell_list) / n
    cy = sum(cell.yCOM for cell in cell_list) / n
    return cx, cy

# ==============================
# FILE I/O UTILITIES
# ==============================

@dataclass
class BufferedCSV:
    """CSV writer that flushes after every write."""
    path: Path
    header: List[str]
    fh: Optional[object] = None
    writer: Optional[object] = None
    is_closed: bool = False

    def open(self, mode: str = "w") -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.fh = open(self.path, mode, newline="")
        self.writer = csv.writer(self.fh)
        if mode == "w" and self.header:
            self.writer.writerow(self.header)
            self.fh.flush()

    def append_row(self, row: List) -> None:
        if self.is_closed or self.fh is None or self.writer is None:
            return
        self.writer.writerow(row)
        self.fh.flush()

    def close(self) -> None:
        if self.fh and not self.is_closed:
            try:
                self.fh.close()
            finally:
                self.is_closed = True

# ==============================
# STEPPABLE: INITIALIZATION
# ==============================

class ConstraintInitializerSteppable(SteppableBasePy):
    def __init__(self, frequency: int = 100):
        super().__init__(frequency)

    def start(self) -> None:
        for cell in self.cell_list:
            cell.targetVolume = A00
            cell.lambdaVolume = 2.0
            cell.dict['quiescent'] = False

# ==============================
# STEPPABLE: MITOSIS
# ==============================

class MitosisSteppable(MitosisSteppableBase):
    def __init__(self, frequency: int = 1):
        super().__init__(frequency)

    @staticmethod
    def _draw_threshold(current_target: float, max_tries: int = 1000) -> float:
        """
        Draw X*A00 for a newborn cell. The threshold must lie above the cell's
        starting target volume, otherwise the cell would divide again on the next
        MCS without growing; such draws are rejected and redrawn.
        """
        for _ in range(max_tries):
            X = sample_truncated_normal(mu=DIVISION_MU, sigma=DIVISION_SIGMA, min_val=1e-12)
            thr = X * A00
            if thr > current_target:
                return thr
        return current_target + A00   # practically unreachable safety fallback

    def start(self) -> None:
        for cell in self.cell_list:
            cell.dict['division_threshold'] = self._draw_threshold(float(cell.targetVolume))

    def step(self, mcs: int) -> None:
        # Cell-cycle clock: the noise-free TARGET volume, not the fluctuating pixel volume
        eps = DIVISION_EPS
        cells_to_divide = [cell for cell in self.cell_list
                           if cell.targetVolume >= cell.dict['division_threshold'] - eps]
        for cell in cells_to_divide:
            self.divide_cell_random_orientation(cell)

    def update_attributes(self) -> None:
        # Parent target X*A00 -> X*A00/2; child cloned from it (same target, same dict)
        self.parent_cell.targetVolume /= 2.0
        self.clone_parent_2_child()
        if RESAMPLE_X_AT_DIVISION:
            for c in (self.parent_cell, self.child_cell):
                c.dict['division_threshold'] = self._draw_threshold(float(c.targetVolume))

# ==============================
# STEPPABLE: CONTACT INHIBITION
# ==============================

class ContactInhibitionSteppable(SteppableBasePy):
    def __init__(self, frequency: int = 1):
        super().__init__(frequency)
        self._need_area_check: bool = True
        self._need_free_check: bool = True

    def start(self) -> None:
        for cell in self.cell_list:
            cell.dict['quiescent'] = False

        can_cell_grow(1.0, 1.0)   # validates contact_inhibition_type

        # rel_area >= 0 and free_frac >= 0 always, so a threshold <= 0 never blocks
        # growth: skip those checks (identical results, much faster).
        ci = contact_inhibition_type
        self._need_area_check = ci in ("1", "1_AND_2") and beta > 0.0
        self._need_free_check = ci in ("2", "1_AND_2") and gamma > 0.0

    @staticmethod
    def _apply_growth_quiescence(cell, grow: bool) -> None:
        if grow:
            cell.targetVolume += alpha
            cell.dict['quiescent'] = False
            if cell.type != 1:
                cell.type = 1  # Active
        else:
            cell.dict['quiescent'] = True
            if cell.type != 2:
                cell.type = 2  # Quiescent

    def step(self, mcs: int) -> None:
        need_area = self._need_area_check
        need_free = self._need_free_check
        b, g, a00 = beta, gamma, A00
        recompute = (mcs % INHIBITION_EVERY_MCS == 0)
        for cell in self.cell_list:
            cached = cell.dict.get('grow_ok')
            if recompute or cached is None:
                grow_ok = True
                # if need_area and (float(cell.volume) / a00) < b:
                    # grow_ok = False
                if need_area and (float(cell.volume) / float(cell.targetVolume)) < b:
                    grow_ok = False    
                if grow_ok and need_free and compute_free_surface_fraction(self, cell) < g:
                    grow_ok = False
                cell.dict['grow_ok'] = grow_ok
            else:
                grow_ok = cached
            self._apply_growth_quiescence(cell, grow_ok)

# ==============================
# STEPPABLE: DATA ANALYSIS
# ==============================
# Per-cell record from _collect_cell_stats:
# (cell, x, y, volume, n_neighbors, free_surface, total_surface, n_free_entries, quiescent_raw)

class DataAnalysisSteppable(SteppableBasePy):
    def __init__(self, frequency: int = 10):
        super().__init__(frequency)
        self.file_closed: bool = False

        # Snapshots
        self.snapshot_index: int = 0
        self.snapshot_metadata: List[Tuple[int, int, int]] = []    # (index, MCS, N)
        self._next_snapshot_cells: int = SNAPSHOT_EVERY_CELLS if SNAPSHOT_EVERY_CELLS > 0 else 0
        self._last_snapshot_mcs: int = -10 ** 12
        self._last_metric_mcs: int = -10 ** 12

        # Files
        self.out_dir: Optional[Path] = None
        self.data_csv: Optional[BufferedCSV] = None
        self.hist_csv_path: Optional[Path] = None
        self.centroids_dir: Optional[Path] = None
        self.properties_dir: Optional[Path] = None
        self.final_histogram_data: Dict[int, int] = {}

        # Milestones: 1000, 2000, ..., up to the termination count
        self.milestones_file = None
        self.milestones_writer = None
        self.milestones_reached: set = set()
        step_ = max(1, MILESTONE_EVERY_CELLS)
        self.MILESTONE_CELL_COUNTS = list(range(step_, TERMINATION_CELL_COUNT + 1, step_))

        # Plot windows
        self._plots_enabled = SHOW_PLOTS
        self._theory_on_plots = SHOW_THEORY_ON_PLOTS
        self.cell_number_plot = None
        self.tissue_area_plot = None
        self.tissue_radius_plot = None
        self.boundary_width_plot = None
        self.boundary_roughness_plot = None
        self.quiescent_fraction_plot = None

        self._final_mcs: Optional[int] = None
        self.max_mcs = int(os.environ.get("K_MAX_MCS", str(MAX_MCS)))

        print(f"DataAnalysisSteppable: {'SWEEP' if SWEEP_MODE else 'STANDARD'} output mode | "
              f"stop at N >= {TERMINATION_CELL_COUNT} or MCS {self.max_mcs} | "
              f"metric every {METRIC_EVERY_MCS} MCS | "
              f"snapshots every {SNAPSHOT_EVERY_CELLS or '-'} cells / {SNAPSHOT_EVERY_MCS or '-'} MCS | "
              f"final snapshot {FINAL_SNAPSHOT}")

    # ========== Plot utilities ==========

    @staticmethod
    def _add_point(win, series: str, x: float, y: float) -> None:
        if win is not None:
            win.add_data_point(series, x, y)

    def _new_plot(self, title, ytitle, series, color):
        win = self.add_new_plot_window(
            title=title, x_axis_title='Time (T)', y_axis_title=ytitle,
            x_scale_type='linear', y_scale_type='linear',
            grid=True, config_options={'legend': True})
        win.add_plot(series, style='Lines', color=color, size=2)
        return win

    def _setup_plots(self) -> None:
        if not self._plots_enabled:
            return
        self.cell_number_plot = self._new_plot('Number of Cells (N)', 'Cell Number', "N_simulation", 'red')
        self.tissue_area_plot = self._new_plot('Tissue Area [R^2]', 'Tissue Area', "A_simulation", 'red')
        self.tissue_radius_plot = self._new_plot('Tissue Radius [R]', 'Tissue Radius', "R_simulation", 'red')
        self.boundary_width_plot = self._new_plot('Boundary Width (w)', 'w', "w", 'blue')
        self.boundary_roughness_plot = self._new_plot('Boundary Roughness', 'C/C_circle', "Boundary_roughness", 'purple')
        self.quiescent_fraction_plot = self._new_plot('Quiescent Fraction (q)', 'q', "quiescent_fraction", 'blue')
        if self._theory_on_plots:
            self.cell_number_plot.add_plot("N_theory", style='Lines', color='green', size=2)
            self.tissue_area_plot.add_plot("A_theory", style='Lines', color='green', size=2)
            self.tissue_radius_plot.add_plot("R_theory", style='Lines', color='green', size=2)

    # ========== Output setup ==========

    def _setup_outputs(self) -> None:
        env_out = os.environ.get("K_OUTPUT_DIR", "").strip()
        self.out_dir = Path(env_out) if env_out else (Path(self.output_dir) / RUN_TAG)
        self.out_dir.mkdir(parents=True, exist_ok=True)

        # Snapshot folders are created only when the first snapshot is written
        self.centroids_dir = self.out_dir / f"CC3D_5T_MonolayerGrowth_{TERMINATION_CELL_COUNT}_Centroid_Data"
        self.properties_dir = self.out_dir / f"CC3D_5T_MonolayerGrowth_{TERMINATION_CELL_COUNT}_Data"

        self.data_csv = BufferedCSV(
            path=self.out_dir / "CC3D_5T_Monolayer_Metric_Data.csv",
            header=["MCS", "Time", "N_simulation", "N_theory",
                    "A_simulation", "A_theory", "R_simulation", "R_theory",
                    "QuiescentFraction", "BoundaryWidth", "BoundaryRoughness",
                    "Generation"])                  # Time = MCS/T, Generation = MCS/775
        self.data_csv.open(mode="w")

        self.hist_csv_path = self.out_dir / "CC3D_5T_Monolayer_FinalNeighborHist.csv"

        try:
            self.milestones_file = open(self.out_dir / "cell_count_milestones.csv", "w", newline="")
            self.milestones_writer = csv.writer(self.milestones_file)
            self.milestones_writer.writerow(["cell_count", "MCS", "time", "generation"])
            self.milestones_file.flush()
        except Exception as e:
            print(f"Error opening milestones file: {e}")

    # ========== Milestones ==========

    def _check_and_record_milestones(self, mcs: int, n_cells: int) -> None:
        if self.milestones_writer is None:
            return
        for milestone in self.MILESTONE_CELL_COUNTS:
            if n_cells >= milestone and milestone not in self.milestones_reached:
                self.milestones_reached.add(milestone)
                try:
                    self.milestones_writer.writerow(
                        [milestone, mcs, f"{mcs / T:.10f}", f"{mcs / tau:.10f}"])
                    self.milestones_file.flush()
                except Exception as e:
                    print(f"Error writing milestone {milestone}: {e}")

    # ========== Per-cell statistics (one neighbor-list pass) ==========

    def _collect_cell_stats(self):
        stats = []
        total_vol = 0.0
        sum_x = 0.0
        sum_y = 0.0
        growing = 0
        for cell in self.cell_list:
            n_nbrs, free_s, total_s, n_free = cell_neighbor_summary(self, cell)
            vol = cell.volume
            x, y = cell.xCOM, cell.yCOM
            q_raw = cell.dict.get('quiescent')
            stats.append((cell, x, y, vol, n_nbrs, free_s, total_s, n_free, q_raw))
            total_vol += vol
            sum_x += x
            sum_y += y
            if q_raw is False:
                growing += 1
        return stats, total_vol, sum_x, sum_y, growing

    # ========== Metrics ==========

    @staticmethod
    def _compute_core_metrics(mcs: int, total_vol: float, n_cells: int) -> Dict[str, float]:
        growth_factor = 2.0 ** ((alpha * mcs) / A00)
        A_sim_nd = float(total_vol) / (R ** 2)
        A_theory_nd = A00 * growth_factor / (R ** 2)
        return dict(
            time=mcs / T,
            N_simulation=float(n_cells),
            N_theory=growth_factor,
            A_simulation=A_sim_nd,
            A_theory=A_theory_nd,
            R_simulation=math.sqrt(A_sim_nd / math.pi),
            R_theory=math.sqrt(A_theory_nd / math.pi),
        )

    @staticmethod
    def _compute_boundary_metrics(stats, total_vol: float, sum_x: float, sum_y: float) -> Tuple[float, float]:
        area_px = float(total_vol)
        n = len(stats)
        if area_px <= 0.0 or n == 0:
            return 0.0, 0.0
        cx, cy = sum_x / n, sum_y / n
        radii: List[float] = []
        boundary_len_px = 0.0
        for (_c, x, y, _v, _n, free_s, _t, n_free, _q) in stats:
            if n_free:
                r = math.hypot(x - cx, y - cy)
                radii.extend([r] * n_free)
                boundary_len_px += free_s
        boundary_width = float(np.std(radii)) if radii else 0.0
        circle_perim_px = 2.0 * math.pi * math.sqrt(area_px / math.pi)
        roughness = (boundary_len_px / circle_perim_px) if circle_perim_px > 0.0 else 0.0
        return boundary_width, roughness

    @staticmethod
    def _quiescent_fraction(n: int, growing: int) -> float:
        return 0.0 if n == 0 else 1.0 - (growing / n)

    # ========== Writers ==========

    def _write_metric_row(self, mcs: int, n_cells: int, stats, total_vol, sum_x, sum_y, growing) -> None:
        core = self._compute_core_metrics(mcs, total_vol, n_cells)
        bw, br = self._compute_boundary_metrics(stats, total_vol, sum_x, sum_y)
        q = self._quiescent_fraction(n_cells, growing)
        self.data_csv.append_row([
            mcs, core["time"],
            core["N_simulation"], core["N_theory"],
            core["A_simulation"], core["A_theory"],
            core["R_simulation"], core["R_theory"],
            q, bw, br,
            mcs / tau,
        ])
        self._last_metric_mcs = mcs

        if self._plots_enabled:
            t = core["time"]
            self._add_point(self.cell_number_plot, "N_simulation", t, core["N_simulation"])
            self._add_point(self.tissue_area_plot, "A_simulation", t, core["A_simulation"])
            self._add_point(self.tissue_radius_plot, "R_simulation", t, core["R_simulation"])
            self._add_point(self.boundary_width_plot, "w", t, bw)
            self._add_point(self.boundary_roughness_plot, "Boundary_roughness", t, br)
            self._add_point(self.quiescent_fraction_plot, "quiescent_fraction", t, q)
            if self._theory_on_plots:
                self._add_point(self.cell_number_plot, "N_theory", t, core["N_theory"])
                self._add_point(self.tissue_area_plot, "A_theory", t, core["A_theory"])
                self._add_point(self.tissue_radius_plot, "R_theory", t, core["R_theory"])

    def _write_snapshot(self, mcs: int, n_cells: int, stats) -> None:
        """Per-cell files: centroids (x, y, g, n) and cell data (x, y, r, f, a)."""
        self.centroids_dir.mkdir(parents=True, exist_ok=True)
        self.properties_dir.mkdir(parents=True, exist_ok=True)

        path1 = self.centroids_dir / f"cell_centroids_{self.snapshot_index}.csv"
        path2 = self.properties_dir / f"cell_data_no_inhibition_{self.snapshot_index}.csv"

        rows1, rows2 = [], []
        for (cell, x, y, vol, n, free_s, total_s, _nf, q_raw) in stats:
            g = 0 if q_raw else 1
            radius = math.sqrt(vol / math.pi)
            f = (free_s / total_s) if total_s > 0.0 else 0.0
            a = compute_compressed_size(cell)
            rows1.append([x, y, g, n])
            rows2.append([x, y, radius, f, a])

        with open(path1, "w", newline="") as fh1, open(path2, "w", newline="") as fh2:
            w1, w2 = csv.writer(fh1), csv.writer(fh2)
            w1.writerow(["x", "y", "g", "n"])
            w2.writerow(["x_pos", "y_pos", "radius_i", "f_i", "a_i"])
            w1.writerows(rows1)
            w2.writerows(rows2)

        self.snapshot_metadata.append((self.snapshot_index, int(mcs), int(n_cells)))
        self.snapshot_index += 1
        self._last_snapshot_mcs = mcs
        self._write_timing_csv()          # keep timing.csv current even if the run is killed

    def _write_timing_csv(self) -> None:
        """timing.csv in both snapshot folders: index, MCS, t (generations), t_T, N."""
        if not self.snapshot_metadata:
            return
        rows = [[i, m, f"{m / tau:.10f}", f"{m / T:.10f}", n] for (i, m, n) in self.snapshot_metadata]
        for folder in (self.properties_dir, self.centroids_dir):
            with open(folder / "timing.csv", "w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["index", "MCS", "t", "t_T", "N"])
                w.writerows(rows)

    def _write_final_neighbor_histogram_csv(self) -> None:
        total = sum(self.final_histogram_data.values())
        if total <= 0 or self.hist_csv_path is None:
            return
        with open(self.hist_csv_path, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["Neighbor_Count", "Frequency", "Percentage"])
            for k in sorted(self.final_histogram_data):
                freq = self.final_histogram_data[k]
                w.writerow([k, freq, 100.0 * freq / total])

    # ========== Cleanup ==========

    def _ensure_cleanup(self) -> None:
        if self.file_closed:
            return
        try:
            if self.data_csv:
                self.data_csv.close()
            self._write_final_neighbor_histogram_csv()
            self._write_timing_csv()
        except Exception as e:
            print(f"Warning during data cleanup: {e}")
        finally:
            try:
                if self.milestones_file:
                    self.milestones_file.close()
                    self.milestones_file = None
            except Exception:
                pass
            self.file_closed = True

    # ========== CC3D lifecycle ==========

    def start(self) -> None:
        self._setup_outputs()
        self._setup_plots()
        self._final_mcs = self.simulator.getNumSteps() - 1

    def step(self, mcs: int) -> None:
        """
        Every call (every 10 MCS) only cheap work runs: cell count, milestones and the
        stop conditions. The per-cell neighbor pass runs only when a metric row or a
        snapshot is due.
        """
        if self.file_closed:
            return

        n_cells = len(self.cell_list)
        self._check_and_record_milestones(mcs, n_cells)

        # ---- end of run? ----
        hit_mcs_cap = mcs >= self.max_mcs
        is_final_step = (self._final_mcs is not None and mcs >= self._final_mcs)
        hit_population_stop = n_cells >= TERMINATION_CELL_COUNT
        at_end = hit_mcs_cap or is_final_step or hit_population_stop
        if hit_mcs_cap and not hit_population_stop:
            print(f"Reached K_MAX_MCS limit ({self.max_mcs}) with N = {n_cells}, terminating simulation")

        # ---- what is due now? ----
        metric_due = at_end or (mcs - self._last_metric_mcs >= METRIC_EVERY_MCS)

        snapshot_due = False
        if SNAPSHOT_EVERY_CELLS > 0 and self._next_snapshot_cells > 0 and n_cells >= self._next_snapshot_cells:
            snapshot_due = True
            while self._next_snapshot_cells <= n_cells:          # skip multiples crossed at once
                self._next_snapshot_cells += SNAPSHOT_EVERY_CELLS
        if SNAPSHOT_EVERY_MCS > 0 and (mcs - self._last_snapshot_mcs >= SNAPSHOT_EVERY_MCS):
            snapshot_due = True
        if at_end and FINAL_SNAPSHOT:
            snapshot_due = True
        if snapshot_due and self._last_snapshot_mcs == mcs:
            snapshot_due = False                                   # never twice at one MCS

        # ---- expensive work only when needed ----
        if metric_due or snapshot_due or at_end:
            stats, total_vol, sum_x, sum_y, growing = self._collect_cell_stats()
            if metric_due:
                self._write_metric_row(mcs, n_cells, stats, total_vol, sum_x, sum_y, growing)
            if snapshot_due:
                self._write_snapshot(mcs, n_cells, stats)
            if at_end:
                self.final_histogram_data = {}
                for s_ in stats:
                    self.final_histogram_data[s_[4]] = self.final_histogram_data.get(s_[4], 0) + 1

        if at_end:
            self._ensure_cleanup()
            self.stop_simulation()

    def finish(self) -> None:
        if not self.file_closed:
            self._ensure_cleanup()

# ==============================
# STEPPABLES: VISUALIZATION FIELDS (Player only)
# ==============================

class CellTypeFieldSteppable(SteppableBasePy):
    def __init__(self, frequency: int = 100):
        super().__init__(frequency)
        self.type_field = None
        self._fast_ok: bool = True

    def start(self) -> None:
        self.type_field = self.createScalarFieldPy("myField")

    def _fill_fast(self) -> None:
        self.type_field[:, :, :] = 0.0
        field = self.type_field
        for cell in self.cell_list:
            t = float(cell.type)
            for pt in self.get_cell_pixel_list(cell):
                x, y, z = _pixel_xyz(pt)
                field[x, y, z] = t

    def _fill_slow(self) -> None:
        dim = self.dim
        zmax = dim.z if dim.z > 0 else 1
        for z in range(zmax):
            for y in range(dim.y):
                for x in range(dim.x):
                    cell = self.cellField[x, y, z]
                    self.type_field[x, y, z] = float(cell.type) if cell else 0.0

    def step(self, mcs: int) -> None:
        if not ENABLE_VIS_FIELDS:
            return
        if self._fast_ok:
            try:
                self._fill_fast()
                return
            except Exception as e:
                print(f"CellTypeFieldSteppable: fast fill unavailable ({e}); using lattice loop")
                self._fast_ok = False
        self._fill_slow()


class RelativeAreaFieldSteppable(SteppableBasePy):
    def __init__(self, frequency: int = 10):
        super().__init__(frequency)
        self.rel_area_field = None
        self.compression_field = None

    def start(self):
        self.rel_area_field = self.createScalarFieldCellLevelPy("relArea")
        self.compression_field = self.createScalarFieldCellLevelPy("compression")

    def step(self, mcs):
        if not ENABLE_VIS_FIELDS:
            return
        for cell in self.cell_list:
            ai = compute_compressed_size(cell)
            self.rel_area_field[cell] = float(ai)
            self.compression_field[cell] = float(max(0.0, 1.0 - ai))


class RelativeAreaLatticeFieldSteppable(SteppableBasePy):
    def __init__(self, frequency: int = 50):
        super().__init__(frequency)
        self.vxl_field = None

    def start(self):
        self.vxl_field = self.createScalarFieldPy("relAreaLattice")

    def step(self, mcs):
        if not ENABLE_VIS_FIELDS:
            return
        field = self.vxl_field
        if RESET_LATTICE_FIELD_EACH_STEP:
            try:
                field[:, :, :] = 0.0
            except Exception:
                pass
        for cell in self.cell_list:
            ai = float(compute_compressed_size(cell))
            for pt in self.get_cell_pixel_list(cell):
                x, y, z = _pixel_xyz(pt)
                field[x, y, z] = ai