# Oscar

[![Python CI](https://github.com/jjcremmers/oscar/actions/workflows/ci.yml/badge.svg)](https://github.com/jjcremmers/oscar/actions/workflows/ci.yml)
[![documentation](https://github.com/jjcremmers/oscar/actions/workflows/documentation.yml/badge.svg)](https://jjcremmers.github.io/oscar/)

Oscar reads the HDF5 result files of finite element simulations and converts
them to VTK files for ParaView. It handles single files and the per-processor
files of parallel simulations, which it merges into one mesh.

## Installation

```bash
pip install git+https://github.com/jjcremmers/oscar.git
```

Oscar needs Python 3.10 or newer, h5py, numpy and vtk. The PyPI package named
`oscar` is a different project.

## Quick start

Convert all cycles of a result file to `simulation_t<cycle>.vtu` files and a
`simulation.pvd` time series for ParaView:

```bash
h5tovtk simulation.h5
```

The files of a parallel run, `simulation_p0.h5`, `simulation_p1.h5`, ..., are
detected and merged into one mesh per cycle:

```bash
h5tovtk simulation                      # merged mesh (default)
h5tovtk simulation --mode pvtu -j 4     # one piece per processor, 4 processes
h5tovtk simulation -c 1,5,10-20 -o out  # selected cycles into out/
```

Read results in Python:

```python
from oscar import oscar, ParallelOscar

with oscar("simulation.h5") as model:
    model.setCycle(5)
    displacements = model.getDisplacements(-1)
    model.saveAsVTU(cycles=[5])

with ParallelOscar("simulation") as model:      # simulation_p<k>.h5
    print(model.nProc, model.nodeCount(), model.elemCount())
```

## Documentation

The documentation at <https://jjcremmers.github.io/oscar/> covers the file
format, the command-line tool, the Python API and examples.

## Development

```bash
git clone https://github.com/jjcremmers/oscar.git
cd oscar
pip install -e ".[test]"
python -m unittest discover -s test -p "test*.py"
```

Changes are listed in [CHANGELOG.md](CHANGELOG.md).

## License

MIT, see [LICENSE.txt](LICENSE.txt).
