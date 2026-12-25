Data Structure
==============

Oscar HDF5 File Format
----------------------

Oscar reads the HDF5 result files of a finite element simulation. A file holds
a mesh and the results of one or more time steps, called cycles. This section
specifies the layout as Oscar reads it; names are case sensitive.

File Structure Overview
~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: text

    simulation.h5
    │
    ├── attributes: cycleCount, version
    │
    ├── nodes                      (optional: mesh that is the same in all cycles)
    │   ├── coordinates            float  [nNodes, rank]
    │   └── nodeIDs                int    [nNodes]
    ├── elements                   (optional, together with nodes)
    │   ├── connectivity           int    [sum of nodes per element]
    │   ├── offsets                int    [nElements]
    │   ├── elementIDs             int    [nElements]
    │   └── familyIDs              int    [nElements]   (optional)
    ├── nodeGroups/<name>          int    [n]           (optional)
    ├── elementGroups/<name>       int    [n]           (optional)
    │
    ├── cycle1
    │   ├── attribute: cycle
    │   ├── nodes, elements        (when the mesh is stored per cycle; same layout)
    │   ├── nodeGroups/<name>      (optional)
    │   ├── elementGroups/<name>   (optional)
    │   ├── nodeData/<name>        float  [nNodes] or [nNodes, nComponents]
    │   ├── elementData/<name>     float  [nElements] or [nElements, nComponents]   (optional)
    │   └── macrofield/<name>      float  scalar or array                           (optional)
    ├── cycle2
    └── ...

File Attributes
~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 18 12 12 58

   * - Attribute
     - Type
     - Required
     - Meaning
   * - ``cycleCount``
     - int
     - yes
     - Number of cycles. The cycles are the groups ``cycle1`` to ``cycle<cycleCount>``.
   * - ``version``
     - float
     - no
     - Format version. Files with a version below 1.0 are rejected.
   * - ``fileFormat``
     - string
     - no
     - Format name, ``RNDF``. Only checked by ``versionCheck``; the sample files do not have it.

Each ``cycle<n>`` group has an attribute ``cycle`` with its number.

Mesh
~~~~

The mesh is stored at file level when it is the same in all cycles, and in each
cycle group otherwise. When both exist, the file level mesh is used.

**nodes**

* ``coordinates``: node coordinates, shape ``[nNodes, rank]`` with rank 2 or 3.
* ``nodeIDs``: node IDs as used by the solver. They need not start at 0 or 1 or
  be contiguous.

**elements**

* ``connectivity``: the nodes of all elements one after the other, as 0-based
  indices into ``coordinates`` (not node IDs).
* ``offsets``: the end of each element in ``connectivity`` (exclusive), as in
  VTK. Element ``e`` uses ``connectivity[offsets[e-1]:offsets[e]]``, with 0 as
  the start of element 0.
* ``elementIDs``: element IDs as used by the solver.
* ``familyIDs`` (optional): element family, 0 when absent.

.. code-block:: python

    connectivity = [0, 1, 4, 3,   # element 0: quad
                    1, 2, 5, 4]   # element 1: quad
    offsets      = [4, 8]

**Element families**

The family and the number of nodes decide how an element is written to VTK.
Higher order elements are written with their corner nodes.

.. list-table::
   :header-rows: 1
   :widths: 10 14 26 50

   * - ID
     - Family
     - Nodes per element
     - VTK cells
   * - 0
     - continuum
     - 2D: 3, 4, 6, 8, 9; 3D: 4, 5, 6, 8, 16
     - triangle, quad, tetra, pyramid, wedge or hexahedron. Other node counts are skipped.
   * - 1
     - interface
     - 2D: 4; 3D: 6, 8
     - two lines, triangles or quads, one per face
   * - 2
     - surface
     - 2D: 2; 3D: 3, 4
     - line, triangle or quad
   * - 3
     - beam
     - 2, 3
     - line between the end nodes
   * - 4
     - shell
     - 3, 4
     - triangle or quad

Elements with a family ID of 5 or higher are not written.

Groups
~~~~~~

``nodeGroups`` and ``elementGroups`` hold named sets of 0-based indices into
the nodes and elements of the file (not IDs). They are stored at file level or
per cycle; a cycle level group takes precedence.

Field Data
~~~~~~~~~~

* ``nodeData``: one value or row per node, for example ``displacements``
  ``[nNodes, rank]`` and stress components ``S11``, ``S22``, ... ``[nNodes]``.
  2D displacements are written to VTK as 3D vectors with a zero z component.
* ``elementData``: one value or row per element.
* ``macrofield``: homogenised quantities of RVE simulations, such as
  ``thermalCond``, ``stresses`` or ``density``; read with ``getMacroFieldData``.

.. _parallel-files:

Multi-Processor Files
~~~~~~~~~~~~~~~~~~~~~~

For parallel simulations, data is distributed across multiple files:

.. code-block:: text

    simulation_p0.h5  ← Processor 0 partition
    simulation_p1.h5  ← Processor 1 partition
    simulation_p2.h5  ← Processor 2 partition
    ...
    simulation_pN.h5  ← Processor N partition

Each file has the same structure as a single file, with the elements of one
partition:

* ``connectivity`` holds local, 0-based node indices of the file.
* ``nodeIDs`` and ``elementIDs`` hold global IDs, the same in every file.
* Nodes on a partition boundary are stored in every partition that uses them.
  Their coordinates and displacements are equal in all files.
* Nodal values that the solver averages from elements, such as stresses, are
  averaged over the elements of the own partition only, so they differ
  between partitions at boundary nodes.
* Node and element groups hold local 0-based indices and are only present in
  the partitions that have members.

``ParallelOscar`` and ``h5tovtk`` merge the partitions as follows:

* Nodes are matched on ``nodeIDs`` and ordered by ID.
* Elements are matched on ``elementIDs`` and ordered by ID. An element stored
  in more than one partition is kept once, from the lowest rank.
* At a shared node each partition's value is weighted by the number of its
  elements that contain the node. This gives the same result as a serial run
  when the solver averages element contributions with equal weights, and
  leaves continuous fields such as displacements unchanged.
* Groups are merged and refer to the merged nodes and elements.

Merged VTU files have four extra arrays: ``nodeID`` and ``nRanks`` (number of
partitions that hold the node, more than 1 on boundaries) per point, and
``elementID`` and ``partition`` (rank) per cell.

Data Access Pattern
~~~~~~~~~~~~~~~~~~~

The oscar class provides a unified interface to access this hierarchical structure:

.. code-block:: text

    oscar Object
    │
    ├── File Management
    │   ├── prefix: Base filename
    │   ├── cycleCount: Total cycles
    │   └── cycle: Current active cycle
    │
    ├── Mesh Access
    │   ├── coordinates, connectivity, offsets, familyIDs
    │   ├── getCoords(nodeID)
    │   └── getElemNodes(elemID)
    │
    ├── Group Access
    │   ├── getNodeGroupNames()
    │   ├── getNodeGroup(name)
    │   ├── getElemGroupNames()
    │   └── getElemGroup(name)
    │
    ├── Data Access
    │   ├── nodeDataSets()
    │   ├── elemDataSets()
    │   ├── getNodeData(label, nodeID)
    │   ├── getElemData(label, elemID)
    │   └── getMacroFieldData(label)
    │
    └── Export
        ├── buildGrid()
        ├── saveAsVTU()
        └── saveAsDat()

``ParallelOscar`` offers the same interface for the partition files of a
parallel simulation.

Workflow Diagram
~~~~~~~~~~~~~~~~

.. code-block:: text

    ┌─────────────────┐
    │   HDF5 File     │
    │  (simulation.h5)│
    └────────┬────────┘
             │
             │ open
             ▼
    ┌─────────────────┐
    │  oscar Object   │
    │                 │
    │  setCycle(n)    │◄─── Select time step
    └────────┬────────┘
             │
             ├─────► getCoords()          ─► Node coordinates
             │
             ├─────► getNodeData(label)   ─► Field data at nodes
             │
             ├─────► getElemData(label)   ─► Field data at elements
             │
             ├─────► getNodeGroup(name)   ─► Node groups
             │
             ├─────► getElemGroup(name)   ─► Element groups
             │
             └─────► saveAsVTU()          ─► Export to VTK format
                     └─► .vtu files
                     └─► .pvd file

Memory Layout
~~~~~~~~~~~~~

**Efficient Data Storage:**

.. code-block:: text

    Node Coordinates (2D Example):
    ┌──────────┬──────────┐
    │    X     │    Y     │
    ├──────────┼──────────┤
    │  0.0     │   0.0    │  ← Node 0
    │  1.0     │   0.0    │  ← Node 1
    │  1.0     │   1.0    │  ← Node 2
    │  0.0     │   1.0    │  ← Node 3
    └──────────┴──────────┘
    
    Element Connectivity (Flat Array):
    ┌───┬───┬───┬───┬───┬───┬───┬───┐
    │ 0 │ 1 │ 2 │ 3 │ 1 │ 4 │ 5 │ 2 │
    └───┴───┴───┴───┴───┴───┴───┴───┘
      └─────────┘   └─────────────┘
        Element 0      Element 1
    
    Offsets Array:
    ┌───┬───┐
    │ 4 │ 8 │  ← Element boundaries
    └───┴───┘
    
    Field Data (Displacement, 2D):
    ┌──────────┬──────────┐
    │   U_X    │   U_Y    │
    ├──────────┼──────────┤
    │  0.001   │  0.002   │  ← Node 0
    │  0.003   │  0.001   │  ← Node 1
    │  0.004   │  0.005   │  ← Node 2
    └──────────┴──────────┘

Type Definitions
~~~~~~~~~~~~~~~~

The oscar package uses the following data types:

* **Coordinates**: ``numpy.ndarray`` of shape ``(n, 2)`` or ``(n, 3)``
* **Connectivity**: flat ``numpy.ndarray`` of 0-based node indices with an offsets array
* **Field Data**: ``numpy.ndarray`` of shape ``(n_entities, n_components)``
* **Node/Element IDs**: ``numpy.ndarray`` or ``list[int]``
* **Groups**: ``numpy.ndarray`` of 0-based node or element indices
