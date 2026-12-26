import sys; A="<SCRATCH>/areas/analysis/"; sys.path.insert(0,A+"pyvtk")
import numpy as np
from vtkmodules.vtkIOXdmf2 import vtkXdmfReader
from vtkmodules.util.numpy_support import vtk_to_numpy
r=vtkXdmfReader(); r.SetFileName(A+"vtk/two.h5/two_fields.xmf"); r.UpdateInformation()
ts=r.GetOutputInformation(0).Get(__import__("vtkmodules.vtkCommonExecutionModel",fromlist=["x"]).vtkStreamingDemandDrivenPipeline.TIME_STEPS()); print("times",ts)
r.UpdateTimeStep(ts[0]); r.Update(); d=r.GetOutputDataObject(0)
def leaves(o):
    if o.IsA("vtkMultiBlockDataSet"):
        for i in range(o.GetNumberOfBlocks()):
            b=o.GetBlock(i)
            if b is not None: yield from leaves(b)
    else: yield o
for g in leaves(d):
    pd=g.GetPointData(); names=[pd.GetArrayName(i) for i in range(pd.GetNumberOfArrays())]
    c=vtk_to_numpy(pd.GetArray("chi")); k=int(np.argmin(c)); b=pd.GetArray("beta")
    print(g.GetClassName(),"points a side",g.GetDimensions(),"bounds",tuple(round(v,3) for v in g.GetBounds()),"fields",names,"| smallest chi",round(float(c[k]),4),"at",tuple(round(v,3) for v in g.GetPoint(k)),"(hole at 1.1, 0.35, -1.85) | components of beta",b.GetNumberOfComponents())
