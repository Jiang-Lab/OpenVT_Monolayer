
from cc3d import CompuCellSetup
        

from RelaxationSteppables import ConstraintInitializerSteppable

CompuCellSetup.register_steppable(steppable=ConstraintInitializerSteppable(frequency=1))





        
from RelaxationSteppables import PlotSteppable
CompuCellSetup.register_steppable(steppable=PlotSteppable(frequency=10))

CompuCellSetup.run()
