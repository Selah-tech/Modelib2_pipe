import sys
sys.path.append("../../../../../python/")
from modlibUtils import *

# Make a local copy of simulation parameters file and modify that copy if necessary
DDfile='DD.txt'
shutil.copy2('../../'+DDfile, '.') 

pf=PolyCrystalFile('../../../MaterialsLibrary/Al.txt');
pf.absoluteTemperature=470;
pf.dislocationMobilityType='default'
#pf.meshFile='../../../MeshLibrary/n10-id1.msh'
#pf.meshFile='../../../MeshLibrary/bicrystal_8188.msh'
pf.meshFile='../../../MeshLibrary/unitCube24.msh'
pf.grain1globalX1=np.array([1,0,0])     # global x1 axis. Overwritten if alignToSlipSystem0=true
pf.grain1globalX3=np.array([0,0,1])    # global x3 axis. Overwritten if alignToSlipSystem0=true
pf.alignToSlipSystem0=0
#pf.boxEdges=np.array([[1,0,0],[0,1,0],[0,0,1]]) # i-throw is the direction of i-th box edge
scale = 1500/((2)**0.5)
pf.boxScaling=np.array([scale,scale,scale]) # must be a vector of integers
pf.X0=np.array([0.0,0.0,0.0]) # Centering unitCube mesh. Mesh nodes X are mapped to x=F*(X-X0)
pf.periodicFaceIDs=np.array([0])

pf.write()

#print(pf.A)
