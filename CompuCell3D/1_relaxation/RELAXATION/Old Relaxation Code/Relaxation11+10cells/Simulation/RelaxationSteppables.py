from cc3d.core.PySteppables import *
import numpy as np
import math
import random
from datetime import datetime
from pathlib import Path
import csv
import os


A00 = 25

class RelaxationSteppable(SteppableBasePy):

    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)
        
    def start(self):

        for cell in self.cell_list_by_type(self.CELL1):
            cell.targetVolume = A00  
            cell.lambdaVolume = 5.0  
            
        for cell in self.cell_list_by_type(self.CELL2):
            cell.targetVolume = 2*A00  
            cell.lambdaVolume = 5.0  

    def step(self, mcs):
        
        if mcs == 500:
            
            for cell in self.cell_list_by_type(self.CELL1):
                cell.targetVolume *= 2.0
            
 
class PlotSteppable(SteppableBasePy):
    def __init__(self, frequency=10):
        SteppableBasePy.__init__(self, frequency)
        self.position_data = []
        self.tissue_width_data = []

    def start(self):
        
        self.output_dir1 = Path(self.output_dir) / "cell_centroid_data"
        os.makedirs(self.output_dir1, exist_ok=True)
        
        self.plot_window = self.add_new_plot_window(
            title="Position Over Time",
            x_axis_title="Time",
            y_axis_title="Position",
            x_scale_type="linear",
            y_scale_type="linear",
            #grid=True
        )
        self.plot_window2 = self.add_new_plot_window(
            title="Tissue Width Over Time",
            x_axis_title="Time ",
            y_axis_title="Tissue Width",
            x_scale_type="linear",
            y_scale_type="linear",
            #grid=True
        )
        for i in range(22):  
            self.plot_window.add_plot(f"Cell1_{i}", style="lines", color="blue", size=2)
            self.plot_window.add_plot(f"Cell2_{i}", style="lines", color="green", size=2)
            
        self.plot_window2.add_plot("TissueWidth", style="Lines", color="gray", size=2)
        
        self.position_file = open(Path(self.output_dir).joinpath("Cell_Positions.csv"), 'w', newline='')
        self.tissue_width_file = open(Path(self.output_dir).joinpath("Tissue_Width.csv"), 'w', newline='')
        
        self.position_writer = csv.writer(self.position_file)
        self.tissue_width_writer = csv.writer(self.tissue_width_file)
        
        self.position_writer.writerow(["Time"] + [f"Cell_{i}" for i in range(22)])
        self.tissue_width_writer.writerow(["MCS","Time", "Tissue_Width"])

    def step(self, mcs):
        
        if mcs >= 500:
            MCS = (mcs-500)
            time = MCS/280
            cell_positions = [MCS]
            
            for cell in self.cell_list_by_type(self.CELL1):
                self.plot_window.add_data_point(f"Cell1_{cell.id}", time, cell.xCOM)
                cell_positions.append(cell.xCOM)
                
            for cell in self.cell_list_by_type(self.CELL2):
                self.plot_window.add_data_point(f"Cell2_{cell.id}", time, cell.xCOM)
                cell_positions.append(cell.xCOM)
                
           
            
            # Calculate the tissue width (difference between max and min xCOM)
            x_positions = [cell.xCOM for cell in self.cell_list]
            print("max position=",max(x_positions), " min position =",min(x_positions)," volume=",cell.volume)
            
            if x_positions:  # Ensure there are cells in the simulation
                tissue_width = max(x_positions) - min(x_positions)
                self.plot_window2.add_data_point("TissueWidth", time, tissue_width)
                self.tissue_width_writer.writerow([MCS,time, tissue_width])
                
            self.position_writer.writerow(cell_positions)    
            
            centroid_file = self.output_dir1 / f"cell_centroids_{MCS}.csv"
            with open(centroid_file, "w", newline="") as f:
                writer = csv.writer(f)
                writer.writerow(["Cell_ID", "x", "y"])
                for cell in self.cell_list:
                    writer.writerow([cell.id, cell.xCOM, cell.yCOM])
            
            
            if mcs == 5500:
                self.position_file.close()
                self.tissue_width_file.close()
