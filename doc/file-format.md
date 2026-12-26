# File format

Oscar reads HDF5 files that hold a mesh and the results of one or more time
steps, called *cycles*. This page describes the layout as Oscar reads it.
Names are case sensitive.

## Structure

```
results.h5
├── attributes: cycleCount, version
├── nodes                      (mesh that is the same in all cycles, optional)
│   ├── coordinates            float  [nNodes, rank]
│   └── nodeIDs                int    [nNodes]
├── elements                   (optional, together with nodes)
│   ├── connectivity           int    [sum of the nodes per element]
│   ├── offsets                int    [nElements]
│   ├── elementIDs             int    [nElements]
│   └── familyIDs              int    [nElements]           (optional)
├── nodeGroups/<name>          int    [n]                   (optional)
├── elementGroups/<name>       int    [n]                   (optional)
├── cycle1
│   ├── attribute: cycle
│   ├── nodes, elements        (when the mesh is stored per cycle; same layout)
│   ├── nodeGroups/<name>      (optional)
│   ├── elementGroups/<name>   (optional)
│   ├── nodeData/<name>        float  [nNodes] or [nNodes, nComponents]
│   ├── elementData/<name>     float  [nElements] or [nElements, nComponents]   (optional)
│   ├── macrofield/<name>      float  scalar or array                          (optional)
│   └── rigidObjects/object<k>                                                 (optional)
│       ├── objectID           int    scalar
│       ├── type               text, as an array of character codes
│       ├── coordinates        float  [nPoints, 3]
│       └── dimensions         float  [nRadii]                                 (optional)
├── cycle2
└── ...
```

## Attributes

| Attribute    | Type   | Required | Meaning |
|--------------|--------|----------|---------|
| `cycleCount` | int    | yes      | Number of cycles: the groups `cycle1` to `cycle<cycleCount>`. |
| `version`    | float  | no       | Format version. Files with a version below 1.0 are rejected. |
| `fileFormat` | string | no       | Format name, `RNDF`. |

Each `cycle<n>` group has an attribute `cycle` with its number.

## Mesh

The mesh is stored at file level when it is the same in all cycles, and in each
cycle group otherwise. Dawn does the first when `constantMesh = true`; PyFEM
always does the second. When both exist, the mesh in the cycle is used.

**nodes**

- `coordinates`: node coordinates, one row per node, with 2 or 3 columns.
- `nodeIDs`: the node IDs of the solver. They need not start at 0 or 1 or be
  contiguous.

**elements**

- `connectivity`: the nodes of all elements one after the other, as 0-based
  positions in `coordinates`, not node IDs.
- `offsets`: the end of each element in `connectivity`, as in VTK. Element `e`
  uses `connectivity[offsets[e-1]:offsets[e]]`, with 0 as the start of the
  first element.
- `elementIDs`: the element IDs of the solver.
- `familyIDs`: the element family, see below; 0 for all elements when absent.

For two quadrilaterals:

```python
connectivity = [0, 1, 4, 3,   # element 0
                1, 2, 5, 4]   # element 1
offsets      = [4, 8]
```

### Element families

The family and the number of nodes decide which VTK cells an element becomes.
Higher-order elements are written with their corner nodes.

| ID | Family    | Nodes per element                       | VTK cells |
|----|-----------|-----------------------------------------|-----------|
| 0  | continuum | 2D: 3, 4, 6, 8, 9; 3D: 4, 5, 6, 8, 16   | triangle, quad, tetra, pyramid, wedge or hexahedron |
| 1  | interface | 2D: 4; 3D: 6, 8                         | two lines, triangles or quads, one per face |
| 2  | surface   | 2D: 2; 3D: 3, 4                         | line, triangle or quad |
| 3  | beam      | 2, 3                                    | line between the end nodes |
| 4  | shell     | 3, 4                                    | triangle or quad |

Elements of family 5 or higher, and node counts not in the table, are skipped;
the converter reports how many.

## Groups

`nodeGroups` and `elementGroups` hold named sets of 0-based positions in the
nodes and elements of the file, not IDs. They are stored at file level or per
cycle; a group in the cycle takes precedence.

## Results

- `nodeData`: one value or row per node. Examples are `displacements`
  `[nNodes, rank]` and the stress components `S11`, `S22`, ... `[nNodes]`. 2D
  displacements are written to VTK as 3D vectors with a zero z component.
- `elementData`: one value or row per element.
- `macrofield`: homogenised quantities of RVE simulations, such as
  `thermalCond`, `stresses` or `density`.

## Rigid objects

`rigidObjects` holds the rigid objects of the contact models of Dawn, in their
position in that cycle. The `type` of an object sets the meaning of its
`coordinates` and `dimensions`:

| `type`             | `objectType` in VTK | `coordinates`                         | `dimensions` |
|--------------------|---------------------|---------------------------------------|--------------|
| `plate`            | 0                   | four corners                          |              |
| `sphere`           | 1                   | centre                                | radius       |
| `cylinder`         | 2                   | two end points of the axis            | radius       |
| `cone`             | 3                   | centre of the base, centre of the top | radius at the base, radius at the top |
| `circle`           | 4                   | centre, in the x-y plane              | radius       |
| `line`             | 5                   | two end points                        |              |

Objects of another type are skipped with a warning. In a parallel simulation
the file of every process holds all objects; Oscar uses those of process 0.

## Parallel simulations

In a parallel simulation each process writes its part of the mesh to its own
file:

```
results_p0.h5     process 0
results_p1.h5     process 1
...
results_p<N>.h5   process N
```

Each file has the layout above, for the elements of one partition:

- `connectivity` holds positions in the nodes of the same file.
- `nodeIDs` and `elementIDs` are global: the same node has the same ID in
  every file.
- A node on the boundary between partitions is stored in every partition that
  uses it, with the same coordinates and displacements.
- Nodal values that the solver averages from its elements, such as stresses,
  are averaged over the elements of the own partition only. At boundary nodes
  they differ between partitions.
- Groups hold positions in the own file and are only stored in the partitions
  that have members.

### How partitions are merged

Oscar's `merge` mode, the default of `h5tovtk`, and the ParallelOscar class
combine the partitions as follows:

- Nodes are matched on `nodeIDs` and sorted by ID.
- Elements are matched on `elementIDs` and sorted by ID. An element stored in
  more than one partition is kept once, from the lowest process number.
- At a shared node, each partition's value is weighted by the number of its
  elements that contain the node. This gives the result of a serial run when
  the solver averages element contributions with equal weights, and leaves
  continuous fields such as displacements unchanged.
- Groups are combined and refer to the merged nodes and elements.

A merged VTU file has four extra arrays: `nodeID` and `nRanks`, the number of
partitions that hold the node, per point; `elementID` and `partition`, the
process number, per cell.
