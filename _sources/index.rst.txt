.. Oscar documentation master file, created by
   sphinx-quickstart on Mon Dec 30 12:05:32 2024.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

Oscar documentation
===================

Oscar is a Python package for reading and converting Finite Element HDF5 files in the NDF format. 
It provides tools for extracting simulation data and converting it to VTK formats for visualization.

For installation instructions, see :doc:`install`.

.. toctree::
   :maxdepth: 2
   :caption: Contents:

   about
   install
   api
   examples

Command-Line Interface
======================

h5tovtk - HDF5 to VTU Converter
--------------------------------

The ``h5tovtk`` command-line tool converts Oscar HDF5 files to VTK Unstructured Grid (VTU) format
for visualization in ParaView or other VTK-compatible software.

For detailed usage examples, see :doc:`examples`.

Basic Usage
~~~~~~~~~~~

Convert an entire HDF5 file (all cycles)::

    h5tovtk simulation.h5

The command will create:

* Individual VTU files for each time step: ``simulation_t1.vtu``, ``simulation_t2.vtu``, etc.
* A PVD file for time series animation: ``simulation.pvd``

Command-Line Options
~~~~~~~~~~~~~~~~~~~~

.. code-block:: text

    usage: h5tovtk [-h] [-c CYCLES] [-p PREFIX] [-o OUTDIR] [-g GROUP]
                   [-m {merge,pvtu,pieces}] [-j N] [-a] [-v] filename

    positional arguments:
      filename              HDF5 file name (with or without .h5 extension)

    optional arguments:
      -h, --help            show this help message and exit
      -c CYCLES, --cycle CYCLES
                            Cycles to convert, e.g. 5 or 1,5,10-20 (default: all cycles)
      -p PREFIX, --prefix PREFIX
                            Output prefix for VTU files (default: use input filename)
      -o OUTDIR, --outdir OUTDIR
                            Output directory, created if needed (default: current directory)
      -g GROUP, --group GROUP
                            Element group to export (default: all elements)
      -m {merge,pvtu,pieces}, --mode {merge,pvtu,pieces}
                            Output for multi-processor files (default: merge)
      -j N, --jobs N        Number of processes that convert cycles in parallel (default: 1)
      -a, --ascii           Write ASCII VTU files (default: compressed binary)
      -v, --verbose         Increase output verbosity

Output Files
~~~~~~~~~~~~

The converter creates the following output files:

**VTU Files**
  Individual unstructured grid files for each time step. Format: ``<prefix>_t<cycle>.vtu``

  The data is stored as zlib compressed binary by default. Use ``--ascii`` for
  human readable files, for example when debugging.
  
  Example: ``simulation_t1.vtu``, ``simulation_t2.vtu``, etc.

**PVD Files**
  ParaView Data files that reference all VTU files and provide time step information.
  Format: ``<prefix>.pvd``
  
  Example: ``simulation.pvd``

**Multi-processor outputs**
  The partition files ``<prefix>_p<k>.h5`` of a parallel simulation are
  detected automatically. The ``--mode`` option selects the output:

  * ``merge`` (default): ``<prefix>_t<cycle>.vtu``, one file per cycle with
    the partitions merged into one mesh.
  * ``pvtu``: ``<prefix>_p<k>_t<cycle>.vtu`` per partition and
    ``<prefix>_t<cycle>.pvtu``, which ParaView opens as one dataset.
  * ``pieces``: ``<prefix>_p<k>_t<cycle>.vtu`` per partition as stored in the
    files, each a separate part in the PVD file.

  In every mode ``<prefix>.pvd`` holds the time series. See
  :ref:`parallel-files` for how partitions are merged.

Opening in ParaView
~~~~~~~~~~~~~~~~~~~

After conversion, open the PVD file in ParaView:

1. Launch ParaView
2. File → Open → Select the ``.pvd`` file
3. Click "Apply" in the Properties panel
4. Use the time controls to animate through cycles

The PVD file automatically loads all time steps and provides proper time information
for animation and analysis.

Error Handling
~~~~~~~~~~~~~~

**File not found:**

.. code-block:: text

    Error: File 'simulation.h5' not found

Ensure the file path is correct and the file exists.

**Invalid HDF5 format:**

.. code-block:: text

    Error during conversion: ...

The file may not be a valid Oscar HDF5 file. Check that the file format is 'RNDF'
and version is at least 1.0.

**Cycle out of range:**

If you specify a cycle number that doesn't exist in the file, the conversion will fail.
Use ``-v`` flag for more detailed error information.

Troubleshooting
~~~~~~~~~~~~~~~

**Command not found after installation:**

If ``h5tovtk`` is not found after installation, ensure:

1. The package is properly installed: ``pip list | grep oscar``
2. Your Python scripts directory is in PATH
3. Try reinstalling: ``pip install --force-reinstall oscar``

**Permission errors:**

If you get permission errors when writing output files:

1. Check write permissions in the current directory
2. Try running from a different directory
3. Specify an output prefix in a writable location: ``-p /tmp/results``

**Memory issues with large files:**

For very large HDF5 files:

* Convert specific cycles instead of all at once, e.g. ``-c 1-10``
* Use ``--mode pvtu`` for multi-processor files, so that ParaView can load
  the pieces in parallel
* Ensure adequate RAM is available; each ``--jobs`` process holds one cycle

Python API
~~~~~~~~~~

The CLI uses the ``convert`` function, which uses the ``oscar`` and
``ParallelOscar`` classes. For programmatic access, use the Python API directly:

.. code-block:: python

    from oscar import oscar
    
    # Open HDF5 file
    h5file = oscar('simulation.h5')
    
    # Convert all cycles
    h5file.saveAsVTU()
    
    # Convert specific cycles
    h5file.saveAsVTU(cycles=[1, 5, 10])
    
    # Custom output prefix
    h5file.saveAsVTU(prefix='results')

    # Export only a single element group
    h5file.saveAsVTU(prefix='boundary', elemGroup='boundary')

The ``elemGroup`` argument filters cells only. All points and point-data arrays
remain present in the output VTU file.

For complete API documentation, see :doc:`api`.

Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
