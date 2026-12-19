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
from scipy.spatial import ConvexHull  

# ==============================
# CONFIGURATION & PARAMETERS
# ==============================

# Physical parameters
A00: float = 50.0                         # Equilibrium cell area
T: float = 155.0                          # Time scale, MCS where w = 9 CD (isolated cell cycle duration)
R: float = np.sqrt(A00 / np.pi)           # Equilibrium cell radius (length scale)
M: float = 1.0                            # Reference mass scale
tau: float = 5.0 * T                      # Cell cycle duration = 5T (in MCS)
alpha: float = A00 / tau                  # Linear cell growth rate


# Contact inhibition parameters
beta: float = 0.0                         # Type 1 threshold (relative area)
gamma: float = 0.0                        # Type 2 threshold (free surface fraction)
contact_inhibition_type: str = "1_AND_2"  # Options: "1", "2", "3", "1_AND_2"


beta = float(os.environ.get("BETA", beta))
gamma = float(os.environ.get("GAMMA", gamma))
rep = int(os.environ.get("REP", "0"))
iteration = int(os.environ.get("ITERATION", "-1"))
run_number: int = int(os.environ.get("RUN", "0"))
USE_STOCHASTIC_DIVISION = os.environ.get("STOCHASTIC", "0").lower() in ("1", "true", "yes") 

# Simulation control
TERMINATION_CELL_COUNT: int = 1000       # Stop simulation at this many cells
CENTROID_SNAPSHOT_FREQUENCY: int = 25    

# Visualization toggles
SHOW_PLOTS: bool = False                  
SHOW_THEORY_ON_PLOTS: bool = False        

# Run identifier
def _fmt_token(x: float, ndigits: int = 2) -> str:
    """Format float for filename (replace . with p)"""
    return f"{x:.{ndigits}f}".replace('.', 'p')

STOCHASTIC_TAG: str = "stochastic" if USE_STOCHASTIC_DIVISION else "deterministic"
RUN_TAG: str = f"beta_{_fmt_token(beta)}__gamma_{_fmt_token(gamma)}__rep_{rep:02d}__{STOCHASTIC_TAG}"

# ==============================
# CELL-LEVEL UTILITIES
# ==============================

def sample_truncated_normal(mu: float = 2.0, sigma: float = 0.4, min_val: float = 1e-12) -> float:
    """Sample from truncated normal distribution (stochastic)"""
    x = np.random.normal(mu, sigma)
    while x <= min_val:
        x = np.random.normal(mu, sigma)
    return x

def get_division_threshold_multiplier(mu: float = 2.0, sigma: float = 0.4, 
                                      min_val: float = 1e-12, stochastic: bool = True) -> float:
    if stochastic:
        return sample_truncated_normal(mu=mu, sigma=sigma, min_val=min_val)
    else:
        return mu  # Deterministic: return fixed value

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

# ==============================
# TISSUE-LEVEL UTILITIES
# ==============================

def non_dimensional_area(cell_list: Iterable) -> float:
    total_vol = sum(cell.volume for cell in cell_list)
    return float(total_vol) / (R ** 2)

def non_dimensional_perimeter_from_area_nd(area_nd: float) -> float:
    return math.sqrt(4.0 * math.pi * area_nd)

def compute_center_of_mass(cell_list: Iterable) -> Tuple[float, float]:
    n = len(cell_list)
    if n == 0:
        return 0.0, 0.0
    cx = sum(cell.xCOM for cell in cell_list) / n
    cy = sum(cell.yCOM for cell in cell_list) / n
    return cx, cy

def boundary_radii_and_length(steppable: SteppableBasePy, cell_list: Iterable, 
                               cx: float, cy: float) -> Tuple[List[float], float]:
    boundary_radii: List[float] = []
    boundary_len = 0.0
    for cell in cell_list:
        for neighbor, common_surface_area in steppable.get_cell_neighbor_data_list(cell):
            if neighbor is None:
                dx = (cell.xCOM - cx)
                dy = (cell.yCOM - cy)
                boundary_radii.append(math.hypot(dx, dy))
                boundary_len += common_surface_area
    boundary_length_nd = boundary_len / R
    return boundary_radii, boundary_length_nd

def boundary_radii_and_length_raw(steppable: SteppableBasePy, cell_list: Iterable,
                                   cx: float, cy: float) -> Tuple[List[float], float]:
    """Compute boundary cell radii and total boundary length (pixels)"""
    boundary_radii: List[float] = []
    boundary_len_px = 0.0
    for cell in cell_list:
        for neighbor, common_surface_area in steppable.get_cell_neighbor_data_list(cell):
            if neighbor is None:
                dx = (cell.xCOM - cx)
                dy = (cell.yCOM - cy)
                boundary_radii.append(math.hypot(dx, dy))
                boundary_len_px += common_surface_area 
    return boundary_radii, boundary_len_px

def compute_neighbor_counts(steppable: SteppableBasePy, cell_list: Iterable) -> List[int]:
    """Compute number of neighbors for each cell"""
    counts: List[int] = []
    for cell in cell_list:
        neighbors = sum(1 for nbr, _ in steppable.get_cell_neighbor_data_list(cell) if nbr)
        counts.append(neighbors)
    return counts

# ==============================
# FILE I/O UTILITIES
# ==============================

@dataclass
class BufferedCSV:
    """Buffered CSV writer for efficient file I/O"""
    path: Path
    header: List[str]
    buffer: List[List[float]]
    fh: Optional[object] = None
    writer: Optional[csv.writer] = None
    is_closed: bool = False

    def open(self, mode: str = "w") -> None:
        """Open CSV file and write header if in write mode"""
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.fh = open(self.path, mode, newline="")
        self.writer = csv.writer(self.fh)
        if mode == "w" and self.header:
            self.writer.writerow(self.header)

    def append_rows(self, rows: List[List[float]]) -> None:
        """Append multiple rows and flush to disk"""
        if self.is_closed or self.fh is None or self.writer is None:
            return
        if rows:
            self.writer.writerows(rows)
            self.fh.flush()

    def append_row(self, row: List[float]) -> None:
        """Append single row and flush to disk"""
        if self.is_closed or self.fh is None or self.writer is None:
            return
        self.writer.writerow(row)
        self.fh.flush()

    def close(self) -> None:
        """Close file handle"""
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

    def start(self) -> None:
        for cell in self.cell_list:
            X = get_division_threshold_multiplier(
                mu=2.0, 
                sigma=0.4, 
                min_val=1e-12, 
                stochastic=USE_STOCHASTIC_DIVISION
            )
            cell.dict['division_threshold'] = X * A00

    def step(self, mcs: int) -> None:
        cells_to_divide = [cell for cell in self.cell_list 
                          if cell.volume >= cell.dict['division_threshold']]
        for cell in cells_to_divide:
            self.divide_cell_random_orientation(cell)

    def update_attributes(self) -> None:
        self.parent_cell.targetVolume /= 2.0
        self.clone_parent_2_child()

# ==============================
# STEPPABLE: CONTACT INHIBITION
# ==============================

class ContactInhibitionSteppable(SteppableBasePy):    
    def __init__(self, frequency: int = 1):
        super().__init__(frequency)
        self._final_mcs: Optional[int] = None

    def start(self) -> None:
        self._final_mcs = self.simulator.getNumSteps() - 1
        for cell in self.cell_list:
            cell.dict['quiescent'] = False

    def _apply_growth_quiescence(self, cell, grow: bool) -> Tuple[int, int]:
        if grow:
            cell.targetVolume += alpha
            cell.dict['quiescent'] = False
            cell.type = 1  # Active
            return 1, 0
        else:
            cell.targetVolume += 0.0
            cell.dict['quiescent'] = True
            cell.type = 2  # Quiescent
            return 0, 1

    def step(self, mcs: int) -> None:
        active_count = 0
        quiescent_count = 0
        for cell in self.cell_list:
            rel_area = compute_relative_area(cell)
            free_frac = compute_free_surface_fraction(self, cell)
            grow_ok = can_cell_grow(rel_area, free_frac)
            a_inc, q_inc = self._apply_growth_quiescence(cell, grow_ok)
            active_count += a_inc
            quiescent_count += q_inc

# ==============================
# STEPPABLE: DATA ANALYSIS
# ==============================

class DataAnalysisSteppable(SteppableBasePy):  
    def __init__(self, frequency: int = 10):
        super().__init__(frequency)
        
        # Data buffers
        self.data_buffer: List[List[float]] = []
        self.final_histogram_data: Dict[int, int] = {}
        self.file_closed: bool = False

        # Snapshot indexing
        self.snapshot_index: int = 0
        self.snapshot_metadata: List[Tuple[int, int, float]] = []  # (index, mcs, time)

        # File handles and paths
        self.data_csv: Optional[BufferedCSV] = None
        self.hist_csv_path: Optional[Path] = None
        self.metadata_csv_path: Optional[Path] = None
        self.metadata_csv_path_data: Optional[Path] = None
        self.metadata_csv_path_centroids: Optional[Path] = None
        self.centroids_dir: Optional[Path] = None
        self.properties_dir: Optional[Path] = None

        # Plot windows
        self.cell_number_plot = None
        self.tissue_area_plot = None
        self.tissue_radius_plot = None
        self.boundary_width_plot = None
        self.boundary_roughness_plot = None
        self.neighbor_histogram = None
        self.quiescent_fraction_plot = None

        # Configuration
        self._plots_enabled = SHOW_PLOTS
        self._theory_on_plots = SHOW_THEORY_ON_PLOTS
        self._final_mcs: Optional[int] = None
        self._last_buffered_mcs: int = -1
        self._last_centroids_mcs: int = -1

    # ========== Plot Utilities ==========
    
    @staticmethod
    def _add_point(win, series: str, x: float, y: float) -> None:
        if win is not None:
            win.add_data_point(series, x, y)

    @staticmethod
    def _add_hist(win, series: str, values: List[int], bins: int = 10) -> None:
        if win is not None:
            win.add_histogram(series, values, number_of_bins=bins)

    # ========== Setup Methods ==========

    def _setup_plots(self) -> None:
        if not self._plots_enabled:
            return

        # Cell number plot
        self.cell_number_plot = self.add_new_plot_window(
            title='Number of Cells (N) Over Time',
            x_axis_title='Time (T)', y_axis_title='Cell Number',
            x_scale_type='linear', y_scale_type='linear',
            grid=True, config_options={'legend': True}
        )
        self.cell_number_plot.add_plot("N_simulation", style='Lines', color='red', size=2)
        if self._theory_on_plots:
            self.cell_number_plot.add_plot("N_theory", style='Lines', color='green', size=2)

        # Tissue area plot
        self.tissue_area_plot = self.add_new_plot_window(
            title='Tissue Area a [R^2] Over Time',
            x_axis_title='Time (T)', y_axis_title='Tissue Area [R^2]',
            x_scale_type='linear', y_scale_type='linear',
            grid=True, config_options={'legend': True}
        )
        self.tissue_area_plot.add_plot("A_simulation", style='Lines', color='red', size=2)
        if self._theory_on_plots:
            self.tissue_area_plot.add_plot("A_theory", style='Lines', color='green', size=2)

        # Tissue radius plot
        self.tissue_radius_plot = self.add_new_plot_window(
            title='Mean Tissue Radius r [R] Over Time',
            x_axis_title='Time (T)', y_axis_title='Tissue Radius [R]',
            x_scale_type='linear', y_scale_type='linear',
            grid=True, config_options={'legend': True}
        )
        self.tissue_radius_plot.add_plot("R_simulation", style='Lines', color='red', size=2)
        if self._theory_on_plots:
            self.tissue_radius_plot.add_plot("R_theory", style='Lines', color='green', size=2)

        # Boundary width plot
        self.boundary_width_plot = self.add_new_plot_window(
            title='Boundary Width (w) Over Time',
            x_axis_title='Time (T)', y_axis_title='Boundary Width (w)',
            x_scale_type='linear', y_scale_type='linear',
            grid=True, config_options={'legend': True}
        )
        self.boundary_width_plot.add_plot("w", style='Lines', color='blue', size=2)

        # Boundary roughness plot
        self.boundary_roughness_plot = self.add_new_plot_window(
            title='Boundary Roughness (C/C_circle) Over Time',
            x_axis_title='Time (T)', y_axis_title='Boundary Roughness',
            x_scale_type='linear', y_scale_type='linear',
            grid=True, config_options={'legend': True}
        )
        self.boundary_roughness_plot.add_plot("Boundary_roughness", style='Lines', color='purple', size=2)

        # Neighbor histogram
        self.neighbor_histogram = self.add_new_plot_window(
            title='Neighbor Distribution',
            x_axis_title='Neighbors', y_axis_title='Frequency',
            x_scale_type='linear', y_scale_type='linear',
            grid=True, config_options={'legend': True}
        )
        self.neighbor_histogram.add_histogram_plot("Neighbors", color='blue', alpha=100)

        # Quiescent fraction plot
        self.quiescent_fraction_plot = self.add_new_plot_window(
            title='Fraction of Quiescent Cells (q) Over Time',
            x_axis_title='Time (T)', y_axis_title='Fraction of Quiescent Cells',
            x_scale_type='linear', y_scale_type='linear',
            grid=True, config_options={'legend': True}
        )
        self.quiescent_fraction_plot.add_plot("quiescent_fraction", style='Lines', color='blue', size=2)

    def _setup_outputs(self) -> None:
        base_out = Path(self.output_dir)
        out_dir = base_out / RUN_TAG
        out_dir.mkdir(parents=True, exist_ok=True)

        # Create subdirectories for different data types
        self.centroids_dir = out_dir / "CC3D_5T_MonolayerGrowth_1000_Centroid_Data"
        self.centroids_dir.mkdir(parents=True, exist_ok=True)
        
        self.properties_dir = out_dir / "CC3D_5T_MonolayerGrowth_1000_Data"
        self.properties_dir.mkdir(parents=True, exist_ok=True)

        # Initialize main data CSV
        data_csv_path = out_dir / f"CC3D_5T_Monolayer_Metric_Data.csv"
        self.data_csv = BufferedCSV(
            path=data_csv_path,
            header=[
                "MCS", "Time", "N_simulation", "N_theory",
                "A_simulation", "A_theory",
                "R_simulation", "R_theory",
                "QuiescentFraction", "BoundaryWidth", "BoundaryRoughness"
            ],
            buffer=[]
        )
        self.data_csv.open(mode="w")
        
        # Set path for neighbor histogram
        self.hist_csv_path = out_dir / f"CC3D_5T_Monolayer_FinalNeighborHist.csv"
        
        self.metadata_csv_path_data = self.properties_dir / "timing.csv"
        self.metadata_csv_path_centroids = self.centroids_dir / "timing.csv"

    # ========== Computation Methods ==========

    def _compute_core_metrics(self, mcs: int) -> Dict[str, float]:
        """Compute core simulation metrics (N, A, R) for current MCS"""
        time = mcs / T
        num_cells = len(self.cell_list)
        N_sim = float(num_cells)
        N_theory = 2.0 ** ((alpha * mcs) / A00)

        A_sim_nd = non_dimensional_area(self.cell_list)
        A_theory_nd = A00 * (2.0 ** ((alpha * mcs) / A00)) / (R ** 2)

        R_sim_nd = math.sqrt(A_sim_nd / math.pi)
        R_theory_nd = math.sqrt(A_theory_nd / math.pi)

        return dict(
            time=time,
            N_simulation=N_sim,
            N_theory=N_theory,
            A_simulation=A_sim_nd,
            A_theory=A_theory_nd,
            R_simulation=R_sim_nd,
            R_theory=R_theory_nd
        )

    def _compute_boundary_metrics(self, _unused_area_nd: float) -> Tuple[float, float]:
        """Compute boundary width and roughness"""
        area_px = float(sum(cell.volume for cell in self.cell_list))
        if area_px <= 0.0:
            return 0.0, 0.0
        
        cx, cy = compute_center_of_mass(self.cell_list)
        radii, boundary_len_px = boundary_radii_and_length_raw(self, self.cell_list, cx, cy)
        
        boundary_width = float(np.std(radii)) if radii else 0.0
        circle_perim_px = 2.0 * math.pi * math.sqrt(area_px / math.pi)
        boundary_roughness = (boundary_len_px / circle_perim_px) if circle_perim_px > 0.0 else 0.0
        
        return boundary_width, boundary_roughness

    def _compute_quiescent_fraction(self) -> float:
        """Compute fraction of quiescent cells"""
        n = len(self.cell_list)
        if n == 0:
            return 0.0
        growing = sum(1 for cell in self.cell_list if cell.dict.get('quiescent') is False)
        return 1.0 - (growing / n)

    # ========== File Writing Methods ==========

    def _write_centroids_snapshot_exact(self, mcs: int) -> None:
        time = mcs / T
        
        # Use snapshot index instead of MCS in filenames
        path1 = self.centroids_dir / f"cell_centroids_{self.snapshot_index}.csv"
        path2 = self.properties_dir / f"cell_data_no_inhibition_{self.snapshot_index}.csv"
        
        # Record metadata
        self.snapshot_metadata.append((self.snapshot_index, time))
        
        with open(path1, "w", newline="") as fh1, open(path2, "w", newline="") as fh2:
            writer1 = csv.writer(fh1)
            writer2 = csv.writer(fh2)
            writer1.writerow(["x", "y", "g", "n"])
            writer2.writerow(["x_pos", "y_pos", "radius_i", "f_i", "a_i"])
            
            for cell in self.cell_list:
                x, y = cell.xCOM, cell.yCOM
                g = 1 if not cell.dict.get('quiescent', False) else 0
                n = sum(1 for nbr, _ in self.get_cell_neighbor_data_list(cell) if nbr)
                radius = math.sqrt(cell.volume / math.pi)
                f = compute_free_surface_fraction(self, cell)
                a = compute_compressed_size(cell)
                
                writer1.writerow([x, y, g, n])
                writer2.writerow([x, y, radius, f, a])
        
        # Increment snapshot index for next snapshot
        self.snapshot_index += 1
        self._last_centroids_mcs = mcs

    def _maybe_write_centroids(self, mcs: int, is_final_step: bool, hit_population_stop: bool) -> None:
        if (mcs % CENTROID_SNAPSHOT_FREQUENCY == 0):
            self._write_centroids_snapshot_exact(mcs)
        elif (is_final_step or hit_population_stop) and (self._last_centroids_mcs != mcs):
            self._write_centroids_snapshot_exact(mcs)

    def _update_neighbor_histogram_plot(self) -> None:
        counts = compute_neighbor_counts(self, self.cell_list)
        if self._plots_enabled:
            self._add_hist(self.neighbor_histogram, "Neighbors", counts, bins=10)
        for c in counts:
            self.final_histogram_data[c] = self.final_histogram_data.get(c, 0) + 1

    def _write_final_neighbor_histogram_csv(self) -> None:
        total_cells = len(self.cell_list)
        if total_cells <= 0 or self.hist_csv_path is None:
            return
        
        with open(self.hist_csv_path, "w", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(["Neighbor_Count", "Frequency", "Percentage", "RUN_TAG"])
            for neighbor_count in sorted(self.final_histogram_data):
                freq = self.final_histogram_data[neighbor_count]
                norm_pct = (freq / total_cells) * 100.0
                writer.writerow([neighbor_count, freq, norm_pct, RUN_TAG])
        self.final_histogram_data.clear()

    def _write_snapshot_metadata_csv(self) -> None:
        if not self.snapshot_metadata:
            return

        metadata_rows = []
        for snap_index, time in self.snapshot_metadata:
            metadata_rows.append([snap_index, f"{time:.10f}"])
        
        # Write to data folder
        if self.metadata_csv_path_data is not None:
            with open(self.metadata_csv_path_data, "w", newline="") as fh:
                writer = csv.writer(fh)
                writer.writerow(["index", "t"])
                writer.writerows(metadata_rows)
        
        # Write to centroids folder
        if self.metadata_csv_path_centroids is not None:
            with open(self.metadata_csv_path_centroids, "w", newline="") as fh:
                writer = csv.writer(fh)
                writer.writerow(["index", "t"])
                writer.writerows(metadata_rows)

    # ========== CC3D Lifecycle Methods ==========

    def start(self) -> None:
        """Initialize outputs and plots at simulation start"""
        self._setup_outputs()
        self._setup_plots()
        self._final_mcs = self.simulator.getNumSteps() - 1
        

    def step(self, mcs: int) -> None:
        """Main data collection and analysis step"""
        if self.file_closed:
            return

        # Compute metrics
        core = self._compute_core_metrics(mcs)
        time = core["time"]

        # Update plots
        if self._plots_enabled:
            self._add_point(self.cell_number_plot, "N_simulation", time, core["N_simulation"])
            self._add_point(self.tissue_area_plot, "A_simulation", time, core["A_simulation"])
            self._add_point(self.tissue_radius_plot, "R_simulation", time, core["R_simulation"])
            
            if self._theory_on_plots:
                self._add_point(self.cell_number_plot, "N_theory", time, core["N_theory"])
                self._add_point(self.tissue_area_plot, "A_theory", time, core["A_theory"])
                self._add_point(self.tissue_radius_plot, "R_theory", time, core["R_theory"])

        # Boundary metrics
        boundary_width, boundary_roughness = self._compute_boundary_metrics(core["A_simulation"])
        if self._plots_enabled:
            self._add_point(self.boundary_width_plot, "w", time, boundary_width)
            self._add_point(self.boundary_roughness_plot, "Boundary_roughness", time, boundary_roughness)

        # Quiescent fraction
        q_frac = self._compute_quiescent_fraction()
        if self._plots_enabled:
            self._add_point(self.quiescent_fraction_plot, "quiescent_fraction", time, q_frac)

        # Neighbor histogram
        self._update_neighbor_histogram_plot()

        # Buffer data
        self.data_buffer.append([
            mcs, time,
            core["N_simulation"], core["N_theory"],
            core["A_simulation"], core["A_theory"],
            core["R_simulation"], core["R_theory"],
            q_frac, boundary_width, boundary_roughness
        ])
        
        
      
        # Check termination conditions
        should_flush_periodic = (mcs % 100 == 0)
        is_final_step = (self._final_mcs is not None and mcs == self._final_mcs)
        hit_population_stop = (len(self.cell_list) >= TERMINATION_CELL_COUNT)

        # Write centroids
        self._maybe_write_centroids(mcs, is_final_step, hit_population_stop)

        # Flush data buffer periodically
        if (should_flush_periodic or is_final_step or hit_population_stop) and not self.file_closed:
            if self.data_buffer:
                self.data_csv.append_rows(self.data_buffer)
                self.data_buffer.clear()

        # Finalize if terminated
        if (is_final_step or hit_population_stop) and not self.file_closed:
            self.data_csv.close()
            self._write_final_neighbor_histogram_csv()
            self._write_snapshot_metadata_csv()
            self.file_closed = True

        self._last_buffered_mcs = mcs

        # Stop simulation if population threshold reached
        if len(self.cell_list) >= TERMINATION_CELL_COUNT:
            self.stop_simulation()
            self.request_screenshot(mcs=mcs, screenshot_label='Cell_Field_CellField_2D_XY_0')
            self.request_screenshot(mcs=mcs, screenshot_label='myField_ScalarField')
            print(f"Termination condition met: N = {TERMINATION_CELL_COUNT} cells.")

    def finish(self) -> None:
        if self.file_closed:
            return

        try:
            final_mcs = int(self.simulator.getStep()) - 1
        except Exception:
            final_mcs = None

        if final_mcs is not None:
            # Write final centroid snapshot if missing
            if self._last_centroids_mcs != final_mcs:
                self._write_centroids_snapshot_exact(final_mcs)
                self.request_screenshot(mcs=final_mcs, screenshot_label='Cell_Field_CellField_2D_XY_0')
                self.request_screenshot(mcs=final_mcs, screenshot_label='myField_ScalarField')

            # Write final data row if missing
            if self._last_buffered_mcs != final_mcs:
                core = self._compute_core_metrics(final_mcs)
                time = core["time"]
                bw, br = self._compute_boundary_metrics(core["A_simulation"])
                qf = self._compute_quiescent_fraction()
                self.data_csv.append_rows([[
                    final_mcs, time,
                    core["N_simulation"], core["N_theory"],
                    core["A_simulation"], core["A_theory"],
                    core["R_simulation"], core["R_theory"],
                    qf, bw, br
                ]])

        # Flush any remaining buffered data
        if self.data_buffer:
            self.data_csv.append_rows(self.data_buffer)
            self.data_buffer.clear()

        # Close files and write metadata
        self.data_csv.close()
        self._write_final_neighbor_histogram_csv()
        self._write_snapshot_metadata_csv()
        self.file_closed = True

# ==============================
# STEPPABLE: VISUALIZATION FIELDS
# ==============================

class CellTypeFieldSteppable(SteppableBasePy):
    def __init__(self, frequency: int = 100):
        super().__init__(frequency)
        self.type_field = None

    def start(self) -> None:
        """Initialize cell type field"""
        self.type_field = self.createScalarFieldPy("myField")

    def step(self, mcs: int) -> None:
        dim = self.dim
        zmax = dim.z if dim.z > 0 else 1
        for z in range(zmax):
            for y in range(dim.y):
                for x in range(dim.x):
                    cell = self.cellField[x, y, z]
                    self.type_field[x, y, z] = float(cell.type) if cell else 0.0

class RelativeAreaFieldSteppable(SteppableBasePy):    
    def __init__(self, frequency: int = 10):
        super().__init__(frequency)
        self.rel_area_field = None      # a_i = volume / targetVolume
        self.compression_field = None   # c_i = max(0, 1 - a_i)

    def start(self):
        self.rel_area_field = self.createScalarFieldCellLevelPy("relArea")
        self.compression_field = self.createScalarFieldCellLevelPy("compression")

    def step(self, mcs):
        for cell in self.cell_list:
            ai = compute_compressed_size(cell)          
            ci = max(0.0, 1.0 - ai)
            self.rel_area_field[cell] = float(ai)
            self.compression_field[cell] = float(ci)


class RelativeAreaLatticeFieldSteppable(SteppableBasePy): 
    def __init__(self, frequency: int = 50):
        super().__init__(frequency)
        self.vxl_field = None

    def start(self):
        self.vxl_field = self.createScalarFieldPy("relAreaLattice")

    def step(self, mcs):
        for cell in self.cell_list:
            ai = compute_compressed_size(cell)          
            for pt in self.get_cell_pixel_list(cell):
                if hasattr(pt, "x"):
                    x, y, z = pt.x, pt.y, pt.z
                else:
                    p = pt.pixel
                    x, y, z = p.x, p.y, p.z
                self.vxl_field[x, y, z] = float(ai)