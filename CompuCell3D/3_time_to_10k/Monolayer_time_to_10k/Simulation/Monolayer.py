from cc3d import CompuCellSetup


from MonolayerSteppables import ConstraintInitializerSteppable

CompuCellSetup.register_steppable(steppable=ConstraintInitializerSteppable(frequency=1))


from MonolayerSteppables import ContactInhibitionSteppable

CompuCellSetup.register_steppable(steppable=ContactInhibitionSteppable(frequency=1))


from MonolayerSteppables import MitosisSteppable

CompuCellSetup.register_steppable(steppable=MitosisSteppable(frequency=1))

from MonolayerSteppables import DataAnalysisSteppable
CompuCellSetup.register_steppable(steppable=DataAnalysisSteppable(frequency=10))  


# from MonolayerSteppables import CellTypeFieldSteppable
# CompuCellSetup.register_steppable(steppable=CellTypeFieldSteppable(frequency=100))

# from MonolayerSteppables import RelativeAreaFieldSteppable
# CompuCellSetup.register_steppable(steppable=RelativeAreaFieldSteppable(frequency=100))

# from MonolayerSteppables import RelativeAreaLatticeFieldSteppable
# CompuCellSetup.register_steppable(steppable=RelativeAreaLatticeFieldSteppable(frequency=50))

CompuCellSetup.run()



