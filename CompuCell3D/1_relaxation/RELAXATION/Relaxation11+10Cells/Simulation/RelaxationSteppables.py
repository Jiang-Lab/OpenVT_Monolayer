from cc3d.core.PySteppables import *
from pathlib import Path
from dataclasses import dataclass
import csv
import os
from typing import Iterable, List, Optional, Tuple

# =========================================
# Global constants / flags
# =========================================
A00: int = 25
k = int(os.getenv('K_RUN_NUMBER', '1'))

MCS_RECORD_START: int = 500
MCS_RECORD_END: int = 2500
X_OFFSET: float = 150.0           # treat x = 150 as origin
CD_SCALE: float = 10.0            # pixel-to-cell-diameter scaling
TIME_SCALE: float = 159.0          # MCS to "time" conversion
SHOW_PLOTS: bool = False           # Toggle this to False to disable plots for faster execution

# =========================================
# Small utility structures
# =========================================
@dataclass
class CSVHandles:
    """Holds open file handles and writers for CSV outputs."""
    position_file: Optional[object] = None
    tissue_width_file: Optional[object] = None
    inner_width_file: Optional[object] = None
    position_writer: Optional[csv.writer] = None
    tissue_width_writer: Optional[csv.writer] = None
    inner_width_writer: Optional[csv.writer] = None

    def close_all(self):
        """Safely close all open file handles."""
        for fh in (self.position_file, self.tissue_width_file, self.inner_width_file):
            try:
                if fh and not fh.closed:
                    fh.close()
            except Exception:
                pass


# =========================================
# Helper functions (volumes)
# =========================================
def set_volume_params(cell, target: float, lam: float) -> None:
    """Set target volume and lambda for a cell."""
    cell.targetVolume = target
    cell.lambdaVolume = lam


def init_cell_volumes(steppable: SteppableBasePy, base_area: float) -> None:
    """Initialize target volumes/lambdas by cell type."""
    for cell in steppable.cell_list_by_type(steppable.CELL1, steppable.WALL):
        set_volume_params(cell, target=base_area, lam=5.0)
    for cell in steppable.cell_list_by_type(steppable.CELL2):
        set_volume_params(cell, target=2.0 * base_area, lam=2.0)


def double_target_volume_for_types(steppable: SteppableBasePy, *types: int) -> None:
    """Double target volume for all cells of the given types."""
    for cell in steppable.cell_list_by_type(*types):
        cell.targetVolume *= 2.0


# =========================================
# Helper functions (I/O and plots)
# =========================================
def ensure_output_dirs(base_dir: Path, run_id: int) -> Tuple[Path, Path]:
    base_dir.mkdir(parents=True, exist_ok=True)
    centroid_dir = base_dir / f"cell_centroid_data_{run_id}"
    centroid_dir.mkdir(parents=True, exist_ok=True)
    return base_dir, centroid_dir


def create_plot_windows_if_enabled(steppable: SteppableBasePy, enable: bool):
 
    if not enable:
        return None, None

    position_win = steppable.add_new_plot_window(
        title="Position Over Time",
        x_axis_title="Time",
        y_axis_title="Position",
        x_scale_type="linear",
        y_scale_type="linear",
    )

    width_win = steppable.add_new_plot_window(
        title="Tissue Width Over Time",
        x_axis_title="Time",
        y_axis_title="Tissue Width",
        x_scale_type="linear",
        y_scale_type="linear",
    )
    width_win.add_plot("TissueWidth", style="Lines", color="orange", size=2)
    width_win.add_plot("InnerTissueWidth", style="Lines", color="purple", size=2)

    return position_win, width_win


def register_cell_series_if_enabled(steppable: SteppableBasePy, position_win, enable: bool) -> None:
   
    if not enable or position_win is None:
        return
    
    for cell in steppable.cell_list:
        if cell.type == steppable.CELL1:
            position_win.add_plot(f"Cell1_{cell.id}", style="Lines", color="blue", size=2)
        elif cell.type == steppable.WALL:
            position_win.add_plot(f"Wall_{cell.id}", style="Lines", color="red", size=2)
        elif cell.type == steppable.CELL2:
            position_win.add_plot(f"Cell2_{cell.id}", style="Lines", color="green", size=2)


def open_csvs_for_writing(output_dir: Path, run_id: int, cell_ids: Iterable[int]) -> CSVHandles:

    handles = CSVHandles()

    # Open files with run_id in filename
    handles.position_file = open(output_dir / f"Cell_Positions_{run_id}.csv", "w", newline="")
    handles.tissue_width_file = open(output_dir / f"Tissue_Width_{run_id}.csv", "w", newline="")
    handles.inner_width_file = open(output_dir / f"Inner_Tissue_Width_{run_id}.csv", "w", newline="")

    # Create writers
    handles.position_writer = csv.writer(handles.position_file)
    handles.tissue_width_writer = csv.writer(handles.tissue_width_file)
    handles.inner_width_writer = csv.writer(handles.inner_width_file)

    # Write headers
    handles.position_writer.writerow(["MCS"] + [f"Cell_{cid}" for cid in cell_ids])
    handles.tissue_width_writer.writerow(["MCS", "Time", "Tissue_Width"])
    handles.inner_width_writer.writerow(["MCS", "Time", "Inner_Tissue_Width"])

    return handles


# =========================================
# Helper functions (computations)
# =========================================
def compute_tissue_width_cd(x_positions: List[float]) -> float:
    if not x_positions:
        return 0.0
    span = max(x_positions) - min(x_positions)
    return span / CD_SCALE


def compute_inner_tissue_width_cd(sorted_cells: List, keep_margin: int = 5) -> float:
    n = len(sorted_cells)
    if n < (2 * keep_margin + 1):
        return 0.0
    
    inner_cells = sorted_cells[keep_margin:-keep_margin]
    inner_x = [c.xCOM for c in inner_cells]
    if not inner_x:
        return 0.0
    
    return (max(inner_x) - min(inner_x)) / CD_SCALE


def series_prefix_for_type(steppable: SteppableBasePy, cell_type: int) -> str:

    if cell_type == steppable.CELL1:
        return "Cell1"
    if cell_type == steppable.WALL:
        return "Wall"
    if cell_type == steppable.CELL2:
        return "Cell2"
    return f"Type{cell_type}"


def add_point_if_enabled(position_win, series_name: str, t: float, x_val: float, enable: bool) -> None:
    if enable and position_win is not None:
        position_win.add_data_point(series_name, t, x_val)


def write_centroid_snapshot(csv_dir: Path, MCS: int, cells: Iterable, x_offset: float) -> None:
    path = csv_dir / f"cell_centroids_{MCS}.csv"
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["Cell_ID", "x", "y"])
        for cell in cells:
            writer.writerow([cell.id, cell.xCOM - x_offset, cell.yCOM])


# =========================================
# Steppables
# =========================================
class RelaxationSteppable(SteppableBasePy):
    def __init__(self, frequency: int = 1):
        super().__init__(frequency)

    def start(self) -> None:
        """Initialize cell volumes at simulation start."""
        init_cell_volumes(self, base_area=A00)

    def step(self, mcs: int) -> None:
        """Apply mid-simulation growth event."""
        if mcs == 500:
            double_target_volume_for_types(self, self.CELL1, self.WALL)


class PlotSteppable(SteppableBasePy):
    def __init__(self, frequency: int = 10):
        super().__init__(frequency)
        self.x_offset: float = X_OFFSET
        self.position_win = None
        self.width_win = None
        self.csv_handles: Optional[CSVHandles] = None
        self.output_dir_base: Optional[Path] = None
        self.centroid_dir: Optional[Path] = None
        self._plots_enabled: bool = SHOW_PLOTS

    def start(self) -> None:
        
        self.output_dir_base, self.centroid_dir = ensure_output_dirs(Path(self.output_dir), run_id=k)
        self.position_win, self.width_win = create_plot_windows_if_enabled(self, enable=self._plots_enabled)

        register_cell_series_if_enabled(self, self.position_win, enable=self._plots_enabled)

        cell_ids = [cell.id for cell in self.cell_list]
        self.csv_handles = open_csvs_for_writing(self.output_dir_base, run_id=k, cell_ids=cell_ids)

    def _record_one_step(self, mcs: int) -> None:
    
        MCS = mcs - MCS_RECORD_START
        time_val = MCS / TIME_SCALE

        x_positions: List[float] = []
        row = [MCS]  

        for cell in self.cell_list:
            x_adj = cell.xCOM - self.x_offset
            x_positions.append(x_adj)

            # Plot
            prefix = series_prefix_for_type(self, cell.type)
            add_point_if_enabled(self.position_win, f"{prefix}_{cell.id}", time_val, x_adj, enable=self._plots_enabled)

            # CSV row for positions
            row.append(x_adj)

        # Tissue width 
        width_cd = compute_tissue_width_cd(x_positions)
        if self._plots_enabled and self.width_win is not None:
            self.width_win.add_data_point("TissueWidth", time_val, width_cd)
        self.csv_handles.tissue_width_writer.writerow([MCS, time_val, width_cd])


        sorted_cells = sorted(self.cell_list, key=lambda c: c.xCOM)
        inner_width_cd = compute_inner_tissue_width_cd(sorted_cells, keep_margin=5)
        if self._plots_enabled and self.width_win is not None:
            self.width_win.add_data_point("InnerTissueWidth", time_val, inner_width_cd)
        self.csv_handles.inner_width_writer.writerow([MCS, time_val, inner_width_cd])

  
        write_centroid_snapshot(self.centroid_dir, MCS, self.cell_list, self.x_offset)

        # Write positions row to CSV
        self.csv_handles.position_writer.writerow(row)

    def step(self, mcs: int) -> None:
        if mcs < MCS_RECORD_START or mcs > MCS_RECORD_END:
            return

        self._record_one_step(mcs)
        if mcs == MCS_RECORD_END and self.csv_handles:
            self.csv_handles.close_all()

    def finish(self) -> None:
        if self.csv_handles:
            self.csv_handles.close_all()