# Examples

The examples use the result files in the `test` folder of the repository.

## Results of a parallel simulation

`test/raasch8_16x128_p0.h5` to `_p3.h5` hold a curved strip computed on 4
processors. Merge them into one mesh per cycle:

```bash
h5tovtk test/raasch8_16x128
```

The merged mesh has 4,386 nodes and 2,048 elements. Color it by the `partition`
cell array to see which processor computed each element:

![Merged mesh of the curved strip, colored by the processor of each element](images/parallel_partitions.png)

The 136 nodes on the boundaries between partitions are stored by two or more
processors. Each processor averages the stresses at its nodes over its own
elements, so at those nodes the files disagree. The largest difference in S22
is 0.37, at a node where one processor has 6.54 and the other 6.90; S22 ranges
from -1.7 to 21.5. The merged file has one value per node:

![Merged S22 field on the curved strip](images/parallel_merged_s22.png)

`doc/images/make_images.py` renders the images on this page; open the merged VTU file in
ParaView and color by `partition` or `S22` for the same view.

The same in Python, with a look at the shared nodes:

```python
from oscar import ParallelOscar

with ParallelOscar("test/raasch8_16x128") as model:
    print(model.nProc, model.nodeCount(), model.elemCount())   # 4 4386 2048
    model.setCycle(1)
    s22    = model.getNodeData("S22")
    shared = model.nRanks > 1
    print(shared.sum(), "shared nodes, max S22 there:", s22[shared].max())
```

## Rigid objects

`test/rigid_objects.h5` is a small file with one [rigid object](file-format.md#rigid-objects)
of each type above a flat mesh. The objects move down over 3 cycles:

```bash
h5tovtk test/rigid_objects.h5
```

This writes `rigid_objects_t<cycle>.vtu` with the mesh,
`rigid_objects_rigid_t<cycle>.vtu` with the objects, and `rigid_objects.pvd`,
which shows both in ParaView. Color by the cell array `objectType` to tell the
objects apart:

![A plate, sphere, cylinder, cone, circle and line above a flat mesh](images/rigid_objects.png)

`test/make_rigid_objects.py` writes the file with h5py. Use it as a template to
write rigid objects from another code. To read the objects in Python:

```python
from oscar import oscar

with oscar("test/rigid_objects.h5") as model:
    for obj in model.getRigidObjects():
        print(obj["objectID"], obj["type"], obj["dimensions"])
```

## A result over all cycles

Track the largest displacement in a peel test over the cycles:

```python
import numpy as np
from oscar import oscar

with oscar("test/PeelTest.h5") as model:
    for cycle in range(1, model.cycleCount + 1):
        model.setCycle(cycle)
        u = model.getNodeData("displacements")
        print(f"cycle {cycle:3d}: max |u| = {np.linalg.norm(u, axis=1).max():.4f}")
```

## Results at a group of nodes

Element and node groups select a part of the mesh, for example to follow the
displacement of a loaded edge or to export only some elements:

```python
from oscar import oscar

with oscar("test/pinched8.h5") as model:
    print(model.getNodeGroupNames(), model.getElemGroupNames())
    model.setCycle(model.cycleCount)
    group = model.getNodeGroupNames()[0]
    nodes = model.getNodeGroup(group)
    print(group, model.getNodeData("displacements", nodes).mean(axis=0))
```

## Converting many files

Convert every result file in a folder, writing the VTK files to a subfolder:

```python
import glob
import os
from oscar import convert

os.makedirs("vtk", exist_ok=True)
for name in sorted(glob.glob("*.h5")):
    if "_p" in name and not name.endswith("_p0.h5"):
        continue                                 # parallel results: once
    base = os.path.basename(name).replace("_p0.h5", "").replace(".h5", "")
    cycles = convert(name, outPrefix=f"vtk/{base}")
    print(f"{name}: {len(cycles)} cycles")
```

From the shell, `h5tovtk` does the same for one file at a time:

```bash
for f in *.h5; do h5tovtk "$f" -o vtk; done
```

## A VTK pipeline

`buildGrid` returns a VTK grid in memory, so the results can go straight into
VTK filters. This computes the area of a 2D mesh and the range of S22:

```python
import vtk
from oscar import oscar

with oscar("test/PeelTest.h5") as model:
    grid = model.buildGrid(cycle=10)

quality = vtk.vtkCellSizeFilter()
quality.SetInputData(grid)
quality.Update()
areas = quality.GetOutput().GetCellData().GetArray("Area")
area = sum(areas.GetValue(i) for i in range(areas.GetNumberOfTuples()))
print("area:", area)
print("S22 range:", grid.GetPointData().GetArray("S22").GetRange())
```

## RVE homogenisation

For a set of RVE simulations of a composite with base name `composite`, with
the files listed in the [Python guide](python.md#rve-homogenisation), collect the effective
properties in a JSON file:

```python
import json
from oscar.RVEutils import getConductivity, getCTE, getMechanical

E, G, nu, C = getMechanical("composite", eps=0.01)
properties = {
    "conductivity": getConductivity("composite"),
    "expansion":    getCTE("composite"),
    "E": E, "G": G, "nu": nu,
    "stiffness":    C.tolist(),
}
with open("composite.json", "w") as f:
    json.dump(properties, f, indent=2)
```
