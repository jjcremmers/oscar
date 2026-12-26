# Changelog

All notable changes to Oscar are listed here. From 2026.12 on, versions
are named after the year and month of the release (`YYYY.MM`); earlier
versions used semantic versioning.

## [Unreleased]

### Added

- The rigid objects of the contact models of Dawn (`rigidObjects`) are read
  with `getRigidObjects` and converted to `<prefix>_rigid_t<cycle>.vtu`, which
  the PVD file lists next to the mesh. `test/rigid_objects.h5` is a sample
  with one object of each type.

### Changed

- Faster conversion: 2.3 to 3.8 times faster on a mesh of 216,000
  hexahedra; see `benchmarks/README.md`.
  - VTU files are compressed with zlib level 1 instead of 5, which halves
    the write time; files are 0.5 to 10 % larger.
  - Building VTK cells no longer sorts the elements, and a mesh of one
    element kind takes a shortcut.
  - `saveAsDat` writes blocks of rows at once; the output is unchanged.
  - Node fields of parallel simulations are merged without `np.add.at`, and
    a mesh stored per cycle is merged again only when it changes.
  - On Linux, `-j` starts its worker processes with fork, so they do not
    import VTK again.
- `getNodeIndex` and `getElemIndex` keep a sorted copy of the IDs: a lookup
  took about 0.6 s on a mesh of 227,000 nodes and now takes microseconds.
  They also accept a list of IDs and return an array.
- `getElemGroup('all')` returns a NumPy array instead of a list.
- `benchmarks/benchmark.py` times the main operations on a large synthetic
  model and compares two versions.

- The documentation is written in Markdown and built with Sphinx and MyST; the
  API reference is generated with Doxygen from the docstrings. It is
  published on GitHub Pages with the official Pages actions on every push to
  `main`; pull requests build it without publishing.
- The documentation introduces Dawn and PyFEM as codes that write the files
  Oscar reads, and has new pages for the `h5tovtk` command and the Python API.

### Fixed

- A file whose mesh is stored per cycle can be used right after opening:
  `oscar()` now starts at cycle 1 and loads its mesh and groups. Before,
  `nodeCount()`, `getCoords()` and the groups failed until `setCycle()` was
  called.
- The file-format page said that a mesh at file level takes precedence over a
  mesh in a cycle; it is the other way round.
- The parallel example misstated the peak S22 value next to the largest
  difference between partitions.

## [2026.12] - 2026-12-24

### Added

- Parallel results: `ParallelOscar` reads the partition files
  `<prefix>_p<k>.h5` of a parallel simulation as one model, matched on global
  node and element IDs. Node fields at shared nodes are weighted by the number
  of elements of each partition that contain the node.
- `convert` and `convertParallel` write VTU output in three modes: `merge`
  (one mesh per cycle, default), `pvtu` (one piece per processor plus a
  `.pvtu` file, without seams) and `pieces` (the partitions as stored).
- Merged VTU files have `nodeID`, `nRanks`, `elementID` and `partition` arrays.
- `h5tovtk` options: `--mode`, `--outdir`, `--jobs`, `--ascii`, `--group`, and
  cycle lists and ranges such as `-c 1,5,10-20`. Input can be given as
  `simulation`, `simulation.h5` or `simulation_p0.h5`.
- `oscar.buildGrid` returns the `vtkUnstructuredGrid` of a cycle; `writeGrid`,
  `buildCells`, `cellLayout`, `assembleGrid` and `writePVTU` in `VTKutils`.
- Export of a single element group with `saveAsVTU(elemGroup=...)`.
- Support for the `familyIDs` element families: continuum, interface,
  surface, beam and shell.
- `oscar` objects can be closed with `close()` or used in a `with` block.
- Regression tests for every supported element type, the converters, the
  parallel reader and the command-line tool.

### Changed

- VTU files are written as zlib compressed binary by default, about 3 times
  smaller; ASCII is available with `ascii=True` or `--ascii`.
- Grids are built with NumPy arrays instead of one element at a time, about
  5 times faster for large meshes. Points are stored in double precision.
- `h5tovtk` merges the files of a parallel run into one mesh by default. Use
  `--mode pieces` for the previous output, one file per processor.
- PVD files refer to the VTU files by name, relative to the PVD file, and give
  each processor its own part in `pieces` mode.
- `saveAsVTU` returns the cycles it wrote and has a `pvd` option.
- Packaging uses `pyproject.toml`; numpy is a declared dependency and the
  version is defined in `oscar.__version__`.
- Python 3.10 or newer is required; CI tests Python 3.10 to 3.13.

### Fixed

- Vector node fields other than `displacements` were written with the array
  of the previous field.
- Element data did not match the number of cells when interface elements or
  unsupported elements were present.
- `convertToVTU` and `convertToDat` passed the cycles as the `verbose`
  argument; `convertToDat` ignored the cycles.
- 6-node 3D interface elements and 16-node hexahedra raised errors.
- `saveAsDat` wrote the element lines of both formats incorrectly and accepted
  unknown formats.
- `RVEutils.getFileName` failed without a prefix.
- Node group lookups failed when the groups were stored at another level
  than the nodes.
- `getCoords`, `getNodeData` and `getElemData` failed for arrays of indices.
- A VTU file that could not be written was not reported.
- A missing processor file stopped the conversion without an error.

### Removed

- The `bin/h5tovtk` script; the `h5tovtk` command is installed with the
  package.
- The `quarantine` directory with old code.
- `saveModes` now raises `NotImplementedError`; it never worked.

## [1.3.1] - 2024-12-30

- Documentation with Sphinx, published on GitHub Pages.

## [1.2.9] - 2024-12-29

- Maintenance release.

## [1.2.1] - 2024-08-31

- Faster conversion by building the element node array first.

## [1.2.0] - 2024-08-24

- Support for reduced files with a mesh that is the same in all cycles.

## [1.1.0] - 2024-03-03

- Options for the output of multiple processors.

## [1.0.1] - 2024-01-03

- Phase field data can be processed.

## [1.0.0] - 2023-11-26

- First full release.

## [0.9.9] - 2023-10-08

## [0.9.8] - 2023-05-19
