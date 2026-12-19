
from cc3d import CompuCellSetup
        

from RelaxationSteppables import RelaxationSteppable

CompuCellSetup.register_steppable(steppable=RelaxationSteppable(frequency=1))



        
#from RelaxationSteppables import PlotSteppable
#CompuCellSetup.register_steppable(steppable=PlotSteppable(frequency=1))


        
from RelaxationSteppables import PlotSteppable
CompuCellSetup.register_steppable(steppable=PlotSteppable(frequency=10))

CompuCellSetup.run()
