# The h5tovtk command

`h5tovtk` converts a result file, or the files of a parallel simulation, to
VTK unstructured grid files (`.vtu`) and a ParaView time series (`.pvd`).

```
h5tovtk [-h] [-c CYCLES] [-p PREFIX] [-o OUTDIR] [-g GROUP]
        [-m {merge,pvtu,pieces}] [-j N] [-a] [-v] filename
```

## Input

`filename` is one of:

- a result file, with or without `.h5`: `results.h5` or `results`;
- the name of a parallel simulation without the processor number: `results`
  for `results_p0.h5`, `results_p1.h5`, ...;
- any of the processor files, such as `results_p0.h5`.

When both `results.h5` and `results_p0.h5` exist, the processor files are
used. All processor files from `_p0` up must be present; a missing number is
an error.

## Options

| Option | Meaning |
|--------|---------|
| `-c`, `--cycle CYCLES` | Cycles to convert: a number, a list and ranges such as `1,5,10-20`. Default: all cycles. |
| `-p`, `--prefix PREFIX` | Name of the output files. Default: the name of the input. |
| `-o`, `--outdir OUTDIR` | Folder for the output files, created when needed. Default: the current folder. |
| `-g`, `--group GROUP` | Write only the elements of this element group. All nodes and node fields are still written. |
| `-m`, `--mode MODE` | Output for parallel simulations: `merge` (default), `pvtu` or `pieces`; see below. |
| `-j`, `--jobs N` | Convert cycles in N processes at the same time. Default: 1. |
| `-a`, `--ascii` | Write readable ASCII files instead of compressed binary. |
| `-v`, `--verbose` | Print progress and the full error message when a conversion fails. |
| `-h`, `--help` | Show the options and examples. |

## Output files

For a result file `results.h5`:

| File | Content |
|------|---------|
| `results_t<cycle>.vtu` | Mesh and results of one cycle. |
| `results_rigid_t<cycle>.vtu` | Surfaces of the [rigid objects](file-format.md#rigid-objects) of one cycle; only when the cycle has them. |
| `results.pvd` | The time series of all VTU files, for ParaView. |

Open the `.pvd` file to see the mesh and the rigid objects together. The objects
are in their current position and their `displacements` are zero, so *Warp By
Vector* with a scale factor of 1 shows both in the deformed state. The cell
arrays `objectID` and `objectType` tell the objects apart. A cylinder is always
drawn with closed ends.

The VTU files are zlib-compressed binary (level 1), which is several times
smaller and faster to load than ASCII. Use `--ascii` when you want to read the files in a
text editor.

### Parallel simulations

`--mode` selects how the processor files are written:

| Mode | Files per cycle | Use |
|------|-----------------|-----|
| `merge` (default) | `results_t<cycle>.vtu` | One mesh without duplicated nodes. Node fields are averaged at partition boundaries; see [How partitions are merged](file-format.md#how-partitions-are-merged). |
| `pvtu` | `results_p<k>_t<cycle>.vtu` per processor and `results_t<cycle>.pvtu` | One piece per processor that ParaView opens as one dataset and can load in parallel. Node fields are merged, so there are no seams. |
| `pieces` | `results_p<k>_t<cycle>.vtu` per processor | The processor files as stored, each a separate part in the PVD file. Use this to inspect the raw output of each processor. |

In every mode `results.pvd` holds the time series, and the rigid objects are
written once per cycle, to `results_rigid_t<cycle>.vtu`.

## Examples

```bash
h5tovtk results.h5                    # all cycles
h5tovtk results -c 5                  # cycle 5
h5tovtk results -c 1,5,10-20          # cycles 1, 5 and 10 to 20
h5tovtk results -p run1 -o vtk        # vtk/run1_t<cycle>.vtu and vtk/run1.pvd
h5tovtk results -g boundary           # only the elements of group 'boundary'
h5tovtk results --mode pvtu           # parallel results as pieces + .pvtu
h5tovtk results -j 4                  # 4 processes
```

## Performance

Each cycle is converted independently, so `-j` converts several cycles at the
same time. On Linux the extra processes start at once and `-j 4` converts
about 2.5 to 3.5 times faster than one process; beyond 4 processes reading and
writing the files limits the gain. On macOS and Windows each process needs
about a second to start, so `-j` pays off only for many cycles. Each process
holds one cycle in memory.

For large meshes, convert a range of cycles at a time with `-c`, and use
`--mode pvtu` so that ParaView can read the pieces in parallel.

## Errors

| Message | Cause |
|---------|-------|
| `Error: File 'results.h5' not found` | There is no result file or processor file with this name. |
| `Partition files of 'results' are incomplete: ranks [1] are missing.` | The processor files do not run from `_p0` to the highest number without gaps. |
| `Cycles [999] do not exist; the file has cycles 1 to 27.` | A cycle in `-c` is not in the file. |
| `Skipped 80 elements without a VTK representation` | Elements whose family or node count has no VTK cell; see [Element families](file-format.md#element-families). This is a warning: the other elements are written. |

Errors other than a missing file are printed after `Error during conversion:`.
The exit status is then 1. Add `-v` to see where the error occurred.
