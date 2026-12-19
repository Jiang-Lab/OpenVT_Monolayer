from cc3d.cpp.PlayerPython import * 
from cc3d import CompuCellSetup
from cc3d.core.PySteppables import *
import numpy as np
from scipy.optimize import curve_fit



class ConstraintInitializerSteppable(SteppableBasePy):
    def __init__(self,frequency=1):
        SteppableBasePy.__init__(self,frequency)
        #self.track_cell_level_scalar_attribute(field_name='Pressure', attribute_name='Pressure')
        

    def start(self):

        for cell in self.cell_list:

            cell.targetVolume = 25
            cell.lambdaVolume = 20.0
            
            cell.dict['Pressure'] = -cell.pressure
        
    def step(self, mcs):        
    
        if mcs == 500:
            
            for cell in self.cell_list_by_type(self.CELL1):
                cell.targetVolume*=2.0
         
class PlotSteppable(SteppableBasePy):
    def __init__(self, frequency=10):
        SteppableBasePy.__init__(self, frequency)

    def start(self):
        self.plot_window = self.add_new_plot_window(
            title="Position Over Time",
            x_axis_title="Time (hours)",
            y_axis_title="Position",
            x_scale_type="linear",
            y_scale_type="linear",
            #grid=True
        )
        
        self.plot_window2 = self.add_new_plot_window(
            title="Tissue Width Over Time",
            x_axis_title="Time (hours)",
            y_axis_title="Tissue Width",
            x_scale_type="linear",
            y_scale_type="linear",
            #grid=True
        )
        self.plot_window2.add_plot("TissueWidth", style="Lines", color="gray", size=2)
        
        for i in range(21):  # Assuming 10 cells for each type
            self.plot_window.add_plot(f"Cell1_{i}", style="lines", color="blue", size=2)
            self.plot_window.add_plot(f"Cell2_{i}", style="lines", color="green", size=2)

    def step(self, mcs):
        if mcs >=500:
            
            time = (mcs - 500)/50
                
            for cell in self.cell_list_by_type(self.CELL1):
                self.plot_window.add_data_point(f"Cell1_{cell.id}", time, cell.xCOM)
                
            for cell in self.cell_list_by_type(self.CELL2):
                self.plot_window.add_data_point(f"Cell2_{cell.id}", time, cell.xCOM)
                
            # Calculate the tissue width (difference between max and min xCOM)
            x_positions = [cell.xCOM for cell in self.cell_list]
            
            if x_positions:  # Ensure there are cells in the simulation
                tissue_width = max(x_positions) - min(x_positions)
                self.plot_window2.add_data_point("TissueWidth", time, tissue_width)
            
            if mcs == 2500:
                if self.output_dir is not None:
                    output_path = Path(self.output_dir).joinpath("Position"+ ".csv")
                    output_path2 = Path(self.output_dir).joinpath("TissueWidth"+ ".csv")
                    
                    self.plot_window.save_plot_as_data(output_path, CSV_FORMAT)
                    self.plot_window2.save_plot_as_data(output_path2, CSV_FORMAT)
                    
                    png_output_path = Path(self.output_dir).joinpath("Position"  + ".png")
                    png_output_path2 = Path(self.output_dir).joinpath("TissueWidth"  + ".png")

                    # here we specify size of the image saved - default is 400 x 400
                    self.plot_window.save_plot_as_png(png_output_path, 1000, 1000)
                    self.plot_window2.save_plot_as_png(png_output_path2, 1000, 1000)
                   
                    
                    
                    
            
    