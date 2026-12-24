# Getting started

## Installation

Oscar needs Python 3.10 or newer. pip installs the other requirements, h5py,
numpy and vtk, automatically.

```bash
pip install git+https://github.com/jjcremmers/oscar.git
```

This installs the `oscar` Python package and the `h5tovtk` command. Oscar is
not on PyPI: the PyPI package named `oscar` is a different project, so
`pip install oscar` does not install this package.

To keep Oscar apart from other packages, install it in a virtual environment:

```bash
python -m venv oscar-env
source oscar-env/bin/activate        # Windows: oscar-env\Scripts\activate
pip install git+https://github.com/jjcremmers/oscar.git
```

With conda, create the environment with `conda create -n oscar-env python=3.12`
and `conda activate oscar-env`, and install with the same pip command.

To upgrade, add `--upgrade` to the pip command.

Check the installation:

```bash
python -c "import oscar; print(oscar.__version__)"
h5tovtk --help
```

## A first conversion

Convert all cycles of a result file:

```bash
h5tovtk results.h5
```

This writes `results_t1.vtu`, `results_t2.vtu`, ... with the mesh and results
of each cycle, and `results.pvd`, which lists them as a time series. The input
can also be given without the extension, as `results`.

For a parallel simulation, give the name without the processor number. Oscar
finds `results_p0.h5`, `results_p1.h5`, ... and merges them into one mesh per
cycle:

```bash
h5tovtk results
```

The output files have the same names as for a single file. The
[h5tovtk page](h5tovtk.md) describes the other output modes and all options.

## Opening the results in ParaView

1. Start ParaView and choose **File > Open**.
2. Select `results.pvd` and click **Apply** in the Properties panel.
3. Choose a field, such as `displacements` or `S22`, in the toolbar to color
   the mesh. Use the time controls to step through the cycles.

To show the deformed shape, add a **Warp By Vector** filter on
`displacements`.

## Troubleshooting

**`h5tovtk: command not found`.** The directory where pip installs scripts is
not on your `PATH`. Run the tool as a module instead, `python -m oscar.cli`,
with the same arguments, or add the directory to `PATH`.

**`ImportError` or a syntax error on import.** Check that `python --version`
is 3.10 or newer.

**Permission denied when writing.** Write the output to another folder with
`-o`, for example `h5tovtk results.h5 -o ~/vtk`.

## Development

Clone the repository and install it in editable mode, so that changes to the
source take effect without reinstalling:

```bash
git clone https://github.com/jjcremmers/oscar.git
cd oscar
pip install -e ".[test]"
python -m unittest discover -s test -p "test*.py"
```

The documentation is built with [Sphinx](https://www.sphinx-doc.org/) from
the Markdown files in `doc/`, read with
[MyST](https://myst-parser.readthedocs.io/). Sphinx runs
[Doxygen](https://www.doxygen.nl/) to generate the API reference from the
docstrings in `oscar/`, so Doxygen must be installed as well:

```bash
sudo apt install doxygen               # or your system's package manager
pip install sphinx myst-parser sphinx-rtd-theme
sphinx-build -W --keep-going doc build/docs/html
```

Open `build/docs/html/index.html` to read the result. Pushes to `main`
publish the documentation on GitHub Pages.

`benchmarks/benchmark.py` times the main operations on a large synthetic
model; see `benchmarks/README.md` for how to compare two versions.
