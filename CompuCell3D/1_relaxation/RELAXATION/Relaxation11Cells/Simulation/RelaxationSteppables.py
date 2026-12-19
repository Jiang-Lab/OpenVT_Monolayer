from cc3d.core.PySteppables import *
import numpy as np
import math
import random
from datetime import datetime
from pathlib import Path
import csv
import os

A00 = 25

k = int(os.getenv('K_RUN_NUMBER', '1'))

class RelaxationSteppable(SteppableBasePy):

    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)
        
    def start(self):
        for cell in self.cell_list:
            cell.targetVolume = A00  
            cell.lambdaVolume = 2.0  

    def step(self, mcs):
        
        if mcs == 0:
            
            for cell in self.cell_list:
                cell.targetVolume *=2.0

class PlotSteppable(SteppableBasePy):
    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)
        self.position_data = []
        self.tissue_width_data = []
        self.x_offset = 100  # Treat x=100 as the origin
        
    def start(self):
        
        self.output_dir1 = self.output_dir + f"/cell_centroid_data_{k}" 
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
        self.plot_window2.add_plot("TissueWidth", style="Lines", color="orange", size=2)
        
        for cell in self.cell_list:
            if cell.type == self.CELL:
                self.plot_window.add_plot(f"Cell_{cell.id}", style="Lines", color="blue", size=2)
            elif cell.type == self.WALL:
                self.plot_window.add_plot(f"Wall_{cell.id}", style="Lines", color="red", size=2)

        self.position_file = open(Path(self.output_dir).joinpath(f"Cell_Positions_{k}.csv"), 'w', newline='')
        self.tissue_width_file = open(Path(self.output_dir).joinpath(f"Tissue_Width_{k}.csv"), 'w', newline='')
        
        self.position_writer = csv.writer(self.position_file)
        self.tissue_width_writer = csv.writer(self.tissue_width_file)
        
        self.position_writer.writerow(["MCS"] + [f"Cell_{cell.id}" for cell in self.cell_list])
        self.tissue_width_writer.writerow(["MCS", "Tissue_Width"])

    def step(self, mcs):
        
        if mcs >= 0:
            
            MCS = (mcs-0)
            cell_positions = [MCS]    
            
            x_positions = []
            for cell in self.cell_list:
                x_adjusted = cell.xCOM - self.x_offset
                x_positions.append(x_adjusted)
                
                
                if cell.type == self.CELL:
                    self.plot_window.add_data_point(f"Cell_{cell.id}", MCS, x_adjusted)
                    cell_positions.append(x_adjusted)
                elif cell.type == self.WALL:
                    self.plot_window.add_data_point(f"Wall_{cell.id}", MCS, x_adjusted)
                    cell_positions.append(x_adjusted)
                print(f"CELL ID={cell.id} TYPE={cell.type} xCOM={x_adjusted:.2f} volume={cell.volume}")
                
            # Calculate the tissue width (difference between max and min xCOM)
            x_positions = [cell.xCOM for cell in self.cell_list]
            print("max position=",max(x_positions), " min position =",min(x_positions)," volume=",cell.volume)
            if x_positions:  
                tissue_width = max(x_positions) - min(x_positions)
                self.plot_window2.add_data_point("TissueWidth", MCS, tissue_width)
                self.tissue_width_writer.writerow([MCS, tissue_width])
                
            self.position_writer.writerow(cell_positions)
            
            if mcs % 10 == 0:
                
                centroid_file = os.path.join(self.output_dir1, f"cell_centroids_{MCS}.csv")
                with open(centroid_file, "w", newline="") as f:
                    writer = csv.writer(f)
                    writer.writerow(["Cell_ID", "x", "y"])
                    for cell in self.cell_list:
                        writer.writerow([cell.id, cell.xCOM - self.x_offset, cell.yCOM])

        if mcs == 1000:
            self.position_file.close()
            self.tissue_width_file.close()
        

