# Python guide

The `oscar` package gives access to the mesh and results in a result file, and
writes VTK files. This page shows the main tasks; the [API reference](api.md)
lists every function and argument.

## Opening a file

```python
from oscar import oscar

with oscar("results.h5") as model:
    print(model)                       # summary of the file
    print(model.cycleCount, "cycles")
    print(model.nodeCount(), "nodes,", model.elemCount(), "elements,",
          model.rank(), "dimensions")
```

The file name may be given with or without `.h5`. Use `with` so that the file
is closed at the end, or call `model.close()`.

## Selecting a cycle

The results belong to a cycle. A file opens at cycle 1; `setCycle` selects
another one:

```python
model.setCycle(5)
print(model.getCycle())                # 5
```

When the mesh is stored per cycle, `setCycle` also loads the mesh and the
groups of that cycle.

## Mesh

```python
coords = model.getCoords()             # all nodes, [nNodes, rank]
xyz    = model.getCoords(10)           # node at position 10
nodes  = model.getElemNodes(0)         # node positions of element 0
ids    = model.getNodeIDs()            # node IDs of the solver
i      = model.getNodeIndex(ids[10])   # position of a node ID: 10
```

Nodes and elements are addressed by their 0-based position in the file. Use
`getNodeIndex` and `getElemIndex` to find the position of a solver ID.

## Results

```python
print(model.nodeDataSets())            # e.g. ['S11', 'S22', 'displacements']
u   = model.getNodeData("displacements")       # [nNodes, rank]
s22 = model.getNodeData("S22", [0, 1, 2])      # three nodes
print(model.elemDataSets())
```

`getNodeData` and `getElemData` take a position, a list of positions or -1
(default) for all. `getMacroFieldData` returns the homogenised quantities of
an RVE simulation.

## Rigid objects

`getRigidObjects` returns the [rigid objects](file-format.md#rigid-objects) of
the active cycle, and `buildRigidGrid` their surfaces as a VTK grid:

```python
for obj in model.getRigidObjects():    # [] if there are none
    print(obj["objectID"], obj["type"], obj["coordinates"], obj["dimensions"])
grid = model.buildRigidGrid()
```

## Groups

```python
print(model.getNodeGroupNames())
fixed = model.getNodeGroup("fixed")    # node positions
print(model.getElemGroupNames())
top   = model.getElemGroup("top")      # element positions; [] if not present
u_top = model.getNodeData("displacements", fixed)
```

## Writing VTK files

`saveAsVTU` writes one VTU file per cycle and a PVD file, like `h5tovtk`:

```python
model.saveAsVTU()                              # results_t<cycle>.vtu, results.pvd
model.saveAsVTU(prefix="vtk/run1", cycles=[1, 5, 10])
model.saveAsVTU(prefix="top", elemGroup="top") # only the elements of 'top'
model.saveAsVTU(prefix="debug", cycles=1, ascii=True)
```

A prefix with a folder, such as `vtk/run1`, needs an existing folder.

`buildGrid` returns the `vtkUnstructuredGrid` of one cycle without writing
it, for use in a VTK pipeline. `writeGrid` writes a grid to a file:

```python
from oscar import writeGrid

grid = model.buildGrid(cycle=5)
print(grid.GetNumberOfPoints(), grid.GetNumberOfCells())
writeGrid(grid, "cycle5.vtu")
```

`saveAsDat` writes the mesh, optionally deformed to a cycle, as an input file
for Dawn (`output="dawn"`, the default) or PyFEM (`output="pyfem"`).

## Parallel simulations

ParallelOscar reads the processor files `results_p<k>.h5` as one model, with
the same methods as the `oscar` class. Shared nodes appear once and results are
merged as described in [How partitions are merged](file-format.md#how-partitions-are-merged):

```python
from oscar import ParallelOscar

with ParallelOscar("results") as model:
    print(model.nProc, "processors")
    model.setCycle(5)
    s22    = model.getNodeData("S22")          # merged
    shared = model.nRanks > 1                  # nodes on partition boundaries
    model.saveAsVTU(prefix="merged")
```

`convert` does the same as `h5tovtk`, for a single file or a parallel
simulation, in any of the output modes:

```python
from oscar import convert

convert("results")                             # merged
convert("results", mode="pvtu", outPrefix="vtk/run1", jobs=4)
convert("results.h5", cycles=[1, 10])
```

## RVE homogenisation

The `oscar.RVEutils` module computes effective material properties from the
`macrofield` data of a set of RVE simulations, one per load case. Each
function takes the base name of the simulations and reads the files below
from the current folder; see the [RVE example](examples.md#rve-homogenisation).

| Function | Reads | Result |
|----------|-------|--------|
| `getConductivity(base)` | `cond_<base>_0.h5` to `_2.h5`, field `thermalCond` | Thermal conductivity in x, y and z. |
| `getCTE(base)` | `cte_<base>.h5`, field `thermalExpansion` | Coefficients of thermal expansion. |
| `getCapacity(base)` | `capac_<base>.h5`, field `specificCapac` | Specific heat capacity. |
| `getDensity(base)` | `capac_<base>.h5`, field `density` | Density. |
| `getMechanical(base, eps)` | `mech_<base>_0.h5` to `_5.h5`, field `stresses` | Young's moduli, shear moduli, Poisson's ratios and the 6×6 stiffness matrix, for an applied strain `eps`. |
