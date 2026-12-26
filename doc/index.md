# Oscar

```{toctree}
:hidden:
:maxdepth: 2

getting-started
file-format
h5tovtk
python
examples
api
```

Oscar reads the HDF5 result files of finite element simulations and converts
them to VTK files that you can open in [ParaView](https://www.paraview.org/).
It handles a single result file and the per-processor files of a parallel
simulation, which it merges into one mesh, and the rigid objects of contact
analyses. You can also read the mesh and the
results directly in Python.

## Codes that write these files

Oscar reads the HDF5 layout described in [File format](file-format.md). Two
finite element codes write it:

- **[Dawn](https://github.com/jjcremmers/dawn)** is a finite and discrete
  element program for research and education in computational mechanics. Its
  [HDF5Writer module](https://jorisremmers.com/dawn/latest/modules/hdf5writer.html)
  writes `<prefix>.h5`. In a parallel run, such as `dawn -np 4`, each process
  writes its own file, `<prefix>_p0.h5` to `<prefix>_p3.h5`, and Oscar merges
  them.

  ```text
  h5 = { type = "HDF5Writer"; prefix = "results"; };
  ```

- **[PyFEM](https://github.com/jjcremmers/PyFEM)** is a Python finite element
  code for education and research in computational solid mechanics. It
  accompanies the book *Non-Linear Finite Element Analysis of Solids and
  Structures* (de Borst, Crisfield, Remmers and Verhoosel, Wiley, 2012). Its
  [HDF5Writer output module](https://github.com/jjcremmers/PyFEM/blob/main/doc/io/HDF5Writer.md)
  writes `<prefix>.h5`, with the mesh stored in every cycle.

Results of other codes can be converted too when they are written in the same
layout.

## Quick start

```bash
pip install git+https://github.com/jjcremmers/oscar.git

h5tovtk results.h5      # one file:            results_t<cycle>.vtu + results.pvd
h5tovtk results         # results_p<k>.h5:     merged into one mesh per cycle
```

Open `results.pvd` in ParaView to step through the cycles. In Python:

```python
from oscar import oscar

with oscar("results.h5") as model:
    model.setCycle(5)
    u = model.getNodeData("displacements")
```

## Contents

- [Getting started](getting-started.md): installation and a first conversion.
- [File format](file-format.md): the HDF5 layout that Oscar reads, including
  rigid objects, and parallel files and how they are merged.
- [The h5tovtk command](h5tovtk.md): all options of the command-line tool.
- [Python guide](python.md): reading results and writing VTK files from Python.
- [Examples](examples.md): parallel results, rigid objects, analysis over cycles, batch
  conversion and RVE homogenisation.
- [API reference](api.md): every module, class and function, generated from
  the source code with Doxygen.

Oscar is developed at <https://github.com/jjcremmers/oscar> under the MIT
license.
