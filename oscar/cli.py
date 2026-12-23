#!/usr/bin/env python
"""
Command-line interface for Oscar HDF5 to VTU conversion.

This module provides CLI tools to convert Oscar HDF5 files to VTK Unstructured
Grid (VTU) format for visualization in ParaView or other VTK-compatible software.
Results of parallel simulations (``<prefix>_p<k>.h5``) are detected
automatically and merged into one mesh by default.
"""

import argparse
import os
import sys

from .parallel import convert, detectInput, MODES


def parseCycles( text : str ):
    """Parse a cycle selection such as ``5``, ``1,5,10-20`` or ``all``.

    Returns:
        list[int] or None: The cycles, or None for all cycles.

    Raises:
        argparse.ArgumentTypeError: If the text is not a valid selection.
    """

    text = text.strip().lower()

    if text in ( 'all' , '-1' ):
        return None

    cycles = []

    try:
        for item in text.split(','):
            item = item.strip()
            if '-' in item:
                first, last = ( int(x) for x in item.split('-') )
                if last < first:
                    raise ValueError
                cycles.extend( range( first , last + 1 ) )
            else:
                cycles.append( int(item) )
    except ValueError:
        raise argparse.ArgumentTypeError(
            f"invalid cycle selection '{text}'; use e.g. 5, 1,5,10-20 or all" )

    return sorted( set( cycles ) )


def main():
    """Main CLI entry point for h5tovtk converter.

    Parses command-line arguments and converts Oscar HDF5 files to VTU format.
    Supports both single files and multi-processor outputs with automatic
    prefix detection.

    Usage:
        h5tovtk <filename> [options]

    Examples:
        # Convert entire file
        h5tovtk simulation.h5

        # Convert specific cycles
        h5tovtk simulation.h5 -c 1,5,10-20

        # Merge multi-processor files into one mesh per cycle
        h5tovtk simulation

        # Parallel pieces with a .pvtu file per cycle, 4 processes
        h5tovtk simulation --mode pvtu -j 4
    """

    parser = argparse.ArgumentParser(
        description='h5tovtk: A tool to convert Oscar H5 files to VTK files',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='''
Examples:
  %(prog)s simulation.h5              Convert all cycles
  %(prog)s simulation.h5 -c 5         Convert cycle 5
  %(prog)s simulation -c 1,5,10-20    Convert cycles 1, 5 and 10 to 20
  %(prog)s simulation_p0.h5           Merge multi-processor files
  %(prog)s simulation --mode pvtu     One piece per processor and a .pvtu file
  %(prog)s simulation -o results -j 4 Write to results/ using 4 processes
  %(prog)s simulation -a              Write ASCII instead of binary VTU
  %(prog)s simulation -v              Verbose output

Modes for multi-processor files:
  merge   one VTU file per cycle with the merged mesh (default)
  pvtu    one VTU piece per processor plus a .pvtu file per cycle; node
          fields are merged, so there are no seams between pieces
  pieces  the processor files as stored, as separate parts in the PVD file
        '''
    )

    parser.add_argument('filename',
                        help='HDF5 file name (with or without .h5 extension)')

    parser.add_argument('-c', '--cycle',
                        type=parseCycles,
                        default=None,
                        metavar='CYCLES',
                        help='Cycles to convert, e.g. 5 or 1,5,10-20 (default: all cycles)')

    parser.add_argument('-p', '--prefix',
                        type=str,
                        default=None,
                        help='Output prefix for VTU files (default: use input filename)')

    parser.add_argument('-o', '--outdir',
                        type=str,
                        default=None,
                        help='Output directory, created if needed (default: current directory)')

    parser.add_argument('-g', '--group',
                        type=str,
                        default='all',
                        help='Element group to export (default: all elements)')

    parser.add_argument('-m', '--mode',
                        choices=MODES,
                        default='merge',
                        help='Output for multi-processor files (default: merge)')

    parser.add_argument('-j', '--jobs',
                        type=int,
                        default=1,
                        metavar='N',
                        help='Number of processes that convert cycles in parallel (default: 1)')

    parser.add_argument('-a', '--ascii',
                        help='Write ASCII VTU files (default: compressed binary)',
                        action='store_true')

    parser.add_argument('-v', '--verbose',
                        help='Increase output verbosity',
                        action='store_true')

    args = parser.parse_args()

    if args.jobs < 1:
        parser.error("--jobs must be 1 or more")

    try:
        source, nProc = detectInput( args.filename )

        if nProc == 0 and not os.path.exists( source ):
            print(f"Error: File '{source}' not found", file=sys.stderr)
            sys.exit(1)

        if args.verbose:
            if nProc > 0:
                print(f"Processing multi-processor files with prefix '{source}' "
                      f"for {nProc} processors, mode '{args.mode}'")
            else:
                print(f"Processing file: {source}")

        prefix = args.prefix

        if prefix is None:
            prefix = os.path.basename( source[:-3] if nProc == 0 else source )

        if args.outdir is not None:
            os.makedirs( args.outdir , exist_ok=True )
            prefix = os.path.join( args.outdir , prefix )

        cycles = convert( args.filename ,
                          cycles    = -1 if args.cycle is None else args.cycle ,
                          mode      = args.mode ,
                          outPrefix = prefix ,
                          elemGroup = args.group ,
                          ascii     = args.ascii ,
                          jobs      = args.jobs )

        if args.verbose:
            print(f"Successfully converted {len(cycles)} cycle(s)")
            print("Conversion complete!")

    except FileNotFoundError as e:
        print(f"Error: File not found - {e}", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"Error during conversion: {e}", file=sys.stderr)
        if args.verbose:
            import traceback
            traceback.print_exc()
        sys.exit(1)


if __name__ == '__main__':
    main()
