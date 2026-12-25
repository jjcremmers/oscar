Installation
============

Oscar is a Python package for reading and converting Finite Element HDF5 files in the NDF format.

Requirements
------------

* Python 3.10 or newer (tested with 3.10 to 3.13)
* h5py >= 3.6
* numpy
* vtk >= 9.2

pip installs the dependencies automatically.

Installation from GitHub
------------------------

Install the latest version directly from GitHub::

    pip install git+https://github.com/jjcremmers/oscar.git

This installs the package and its dependencies, and makes the ``h5tovtk``
command-line tool available.

.. note::

   Oscar is not on PyPI. The PyPI package named ``oscar`` is a different
   project, so ``pip install oscar`` does not install this package.

Installation from Source
------------------------

For development, clone the repository and install it in editable mode::

    git clone https://github.com/jjcremmers/oscar.git
    cd oscar
    pip install -e ".[test]"

Changes to the source code then take effect without reinstalling. The
``[test]`` extra installs ``coverage`` for the test suite.

Run the tests from the repository root::

    python -m unittest discover -s test -p "test*.py"

Build the documentation::

    pip install sphinx sphinx_rtd_theme
    sphinx-build -W doc _build

Verifying Installation
----------------------

Check the installed version and the command-line tool:

.. code-block:: bash

    python -c "import oscar; print(oscar.__version__)"
    h5tovtk --help

Input files can be given as ``simulation`` or ``simulation.h5``.

Troubleshooting
---------------

**Command not found:**

If ``h5tovtk`` is not found after installation:

1. Ensure your Python scripts directory is in your PATH
2. Check that the package is installed: ``pip show oscar``
3. Run the tool as a module instead: ``python -m oscar.cli --help``

**ImportError:**

1. Check your Python version: ``python --version`` (must be 3.10 or newer)
2. Reinstall: ``pip install --force-reinstall git+https://github.com/jjcremmers/oscar.git``

**Permission errors:**

Install in a virtual environment (below), or for your user only with
``pip install --user git+https://github.com/jjcremmers/oscar.git``.

Using Virtual Environments
---------------------------

A virtual environment avoids conflicts with other packages.

**Using venv:**

.. code-block:: bash

    python -m venv oscar-env
    source oscar-env/bin/activate        # Windows: oscar-env\Scripts\activate
    pip install git+https://github.com/jjcremmers/oscar.git

**Using conda:**

.. code-block:: bash

    conda create -n oscar-env python=3.12
    conda activate oscar-env
    pip install git+https://github.com/jjcremmers/oscar.git

Upgrading
---------

To upgrade to the latest version::

    pip install --upgrade git+https://github.com/jjcremmers/oscar.git
