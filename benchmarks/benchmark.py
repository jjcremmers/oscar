"""Benchmark of the main operations of Oscar on a large synthetic model.

Writes a structured hexahedral mesh to a temporary folder, once as a single
result file and once split over partitions as a parallel simulation would
write it, and times reading, grid building, VTU writing, merging and the DAT
export. Run from the repository root:

    python benchmarks/benchmark.py                     # default size
    python benchmarks/benchmark.py --size 40 --cycles 3 --parts 4
    python benchmarks/benchmark.py --json after.json --compare before.json
    python benchmarks/benchmark.py --cycles 12 --only convert

--json saves the timings; --compare prints them next to an earlier run, for
example one made with an older version of Oscar on PYTHONPATH.
"""

import argparse
import contextlib
import io
import json
import os
import platform
import shutil
import sys
import tempfile
import time

import h5py
import numpy as np

import oscar as oscarPackage
from oscar import oscar, ParallelOscar, convert, writeGrid

FIELDS = ( "S11" , "S22" , "S33" , "S12" , "S13" , "S23" )


#-------------------------------------------------------------------------------
#  Synthetic model
#-------------------------------------------------------------------------------

def hexMesh( n ):
    """Coordinates and connectivity of an n x n x n hexahedral mesh."""
    m = n + 1
    i, j, k = np.meshgrid( np.arange(m) , np.arange(m) , np.arange(m) , indexing="ij" )
    coords = np.column_stack( ( i.ravel() , j.ravel() , k.ravel() ) ).astype( np.float64 ) / n
    node = lambda a, b, c : ( a * m + b ) * m + c
    a, b, c = np.meshgrid( np.arange(n) , np.arange(n) , np.arange(n) , indexing="ij" )
    a, b, c = a.ravel() , b.ravel() , c.ravel()
    conn = np.column_stack( ( node(a,b,c)     , node(a+1,b,c)     , node(a+1,b+1,c)   , node(a,b+1,c) ,
                              node(a,b,c+1)   , node(a+1,b,c+1)   , node(a+1,b+1,c+1) , node(a,b+1,c+1) ) )
    return coords , conn , a


def nodeFields( coords , cycle ):
    x, y, z = coords.T
    u = np.column_stack( ( 1e-3 * cycle * x * y , 1e-3 * cycle * z , 1e-3 * cycle * x ) )
    s = { name : np.sin( ( k + 1 ) * x + cycle ) * np.cos( y + k * z )
          for k, name in enumerate( FIELDS ) }
    return u , s


def writeFile( fileName , coords , conn , nodeIDs , elemIDs , cycles , groups ,
               perturb = 0.0 ):
    nElem = len( conn )
    with h5py.File( fileName , "w" ) as f:
        f.attrs["cycleCount"] = cycles
        f.attrs["version"]    = 1.0
        f["nodes/coordinates"]    = coords
        f["nodes/nodeIDs"]        = nodeIDs
        f["elements/connectivity"] = conn.ravel()
        f["elements/offsets"]     = 8 * np.arange( 1 , nElem + 1 )
        f["elements/elementIDs"]  = elemIDs
        f["elements/familyIDs"]   = np.zeros( nElem , dtype=int )
        for name, members in groups.items():
            f["nodeGroups/" + name] = members
        f["elementGroups/half"] = np.arange( 0 , nElem , 2 )
        for c in range( 1 , cycles + 1 ):
            g = f.create_group( "cycle%d" % c )
            g.attrs["cycle"] = c
            u, s = nodeFields( coords , c )
            g["nodeData/displacements"] = u
            for name, values in s.items():
                g["nodeData/" + name] = values + perturb
            g["elementData/damage"] = np.linspace( 0 , 1 , nElem )


def makeModel( folder , n , cycles , parts ):
    coords, conn, slab = hexMesh( n )
    nNodes = len( coords )
    nodeIDs = np.arange( 1 , nNodes + 1 )
    elemIDs = np.arange( 1 , len( conn ) + 1 )
    left = np.flatnonzero( coords[:,0] == 0.0 )
    writeFile( os.path.join( folder , "model.h5" ) , coords , conn , nodeIDs ,
               elemIDs , cycles , { "left" : left } )
    # Partitions: slabs in x; the nodes on the boundaries are stored twice.
    owner = np.minimum( slab * parts // n , parts - 1 )
    for k in range( parts ):
        elems  = np.flatnonzero( owner == k )
        used   = np.unique( conn[elems] )
        local  = np.full( nNodes , -1 )
        local[used] = np.arange( len( used ) )
        partLeft = local[ np.intersect1d( left , used ) ]
        writeFile( os.path.join( folder , "model_p%d.h5" % k ) , coords[used] ,
                   local[ conn[elems] ] , nodeIDs[used] , elemIDs[elems] , cycles ,
                   { "left" : partLeft } if len( partLeft ) else {} ,
                   perturb = 1e-3 * k )
    return nNodes , len( conn )


#-------------------------------------------------------------------------------
#  Timing
#-------------------------------------------------------------------------------

def timed( function , repeat = 3 , budget = 2.0 ):
    """Smallest wall time of up to repeat calls, in seconds. Calls are
    repeated only while the total stays below budget seconds, so that slow
    steps run once. Output is suppressed."""
    best  = float( "inf" )
    spent = 0.0
    for _ in range( repeat ):
        with contextlib.redirect_stdout( io.StringIO() ):
            start = time.perf_counter()
            function()
            elapsed = time.perf_counter() - start
        best   = min( best , elapsed )
        spent += elapsed
        if spent + elapsed > budget:
            break
    return best


def run( folder , cycles , parts , jobs , only = None ):
    single   = os.path.join( folder , "model.h5" )
    parallel = os.path.join( folder , "model" )
    out      = os.path.join( folder , "out" )
    os.makedirs( out , exist_ok=True )
    results  = {}

    def record( name , function ):
        if only and not any( word in name for word in only ):
            return
        results[name] = timed( function )
        print( f"  {name:42s} {results[name]:8.3f} s" , flush=True )

    def readAll():
        with oscar( single ) as model:
            for c in range( 1 , cycles + 1 ):
                model.setCycle( c )
                for label in model.nodeDataSets():
                    np.asarray( model.getNodeData( label ) )
    record( "single: read all node fields" , readAll )

    def buildAll():
        with oscar( single ) as model:
            for c in range( 1 , cycles + 1 ):
                model.buildGrid( cycle=c )
    record( "single: buildGrid, all cycles" , buildAll )

    with oscar( single ) as model:
        grid = model.buildGrid( cycle=1 )
    record( "writeGrid, one cycle" , lambda : writeGrid( grid , os.path.join( out , "w.vtu" ) ) )
    if os.path.exists( os.path.join( out , "w.vtu" ) ):
        results["VTU size, one cycle (MB)"] = os.path.getsize( os.path.join( out , "w.vtu" ) ) / 1e6
        print( f"  {'VTU size, one cycle (MB)':42s} {results['VTU size, one cycle (MB)']:8.1f}" )

    def saveAll():
        with oscar( single ) as model:
            model.saveAsVTU( prefix=os.path.join( out , "single" ) )
    record( "single: saveAsVTU, all cycles" , saveAll )

    def saveGroup():
        with oscar( single ) as model:
            model.saveAsVTU( prefix=os.path.join( out , "half" ) , elemGroup="half" )
    record( "single: saveAsVTU, element group" , saveGroup )

    def lookups():
        with oscar( single ) as model:
            ids = model.getNodeIDs()
            eids = model.getElemIDs()
            for i in np.linspace( 0 , len( ids ) - 1 , 200 ).astype( int ):
                model.getNodeIndex( int( ids[i] ) )
            for i in np.linspace( 0 , len( eids ) - 1 , 200 ).astype( int ):
                model.getElemIndex( int( eids[i] ) )
    record( "single: 200 + 200 ID lookups" , lookups )

    def dat( output ):
        with oscar( single ) as model:
            model.saveAsDat( os.path.join( out , "model_%s.dat" % output ) ,
                             cycle=1 , output=output )
    record( "single: saveAsDat (dawn)" , lambda : dat( "dawn" ) )
    record( "single: saveAsDat (pyfem)" , lambda : dat( "pyfem" ) )

    def openParallel():
        with ParallelOscar( parallel ) as model:
            pass
    record( f"parallel: open and merge mesh ({parts} parts)" , openParallel )

    def mergeFields():
        with ParallelOscar( parallel ) as model:
            for c in range( 1 , cycles + 1 ):
                model.setCycle( c )
                for label in model.nodeDataSets():
                    model.getNodeData( label )
    record( "parallel: merge all node fields" , mergeFields )

    for mode in ( "merge" , "pvtu" , "pieces" ):
        record( f"parallel: convert, {mode}" ,
                lambda : convert( parallel , mode=mode , outPrefix=os.path.join( out , mode ) ) )

    for j in jobs:
        record( f"parallel: convert, merge, -j {j}" ,
                lambda : convert( parallel , jobs=j , outPrefix=os.path.join( out , "j%d" % j ) ) )
    return results


#-------------------------------------------------------------------------------
#  Main
#-------------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser( description=__doc__.split("\n")[0] )
    parser.add_argument( "--size" , type=int , default=60 ,
                         help="elements per side of the cube mesh (default 60)" )
    parser.add_argument( "--cycles" , type=int , default=4 , help="number of cycles (default 4)" )
    parser.add_argument( "--parts" , type=int , default=8 , help="number of partitions (default 8)" )
    parser.add_argument( "--jobs" , type=int , nargs="*" , default=[ 2 , 4 ] ,
                         help="process counts for convert -j (default 2 4)" )
    parser.add_argument( "--json" , help="save the timings to this file" )
    parser.add_argument( "--compare" , help="show the timings of an earlier --json file" )
    parser.add_argument( "--keep" , help="write the model to this folder and keep it" )
    parser.add_argument( "--only" , nargs="+" ,
                         help="run only the steps whose name contains one of these words" )
    args = parser.parse_args()

    folder = args.keep or tempfile.mkdtemp( prefix="oscar-bench-" )
    os.makedirs( folder , exist_ok=True )
    try:
        start = time.perf_counter()
        nNodes, nElems = makeModel( folder , args.size , args.cycles , args.parts )
        print( f"Oscar {oscarPackage.__version__} from {os.path.dirname( oscarPackage.__file__ )}" )
        print( f"Model: {nNodes:,} nodes, {nElems:,} hexahedra, {args.cycles} cycles, "
               f"{args.parts} partitions (written in {time.perf_counter() - start:.1f} s)" )
        results = run( folder , args.cycles , args.parts , args.jobs , args.only )
    finally:
        if not args.keep:
            shutil.rmtree( folder , ignore_errors=True )

    info = { "version" : oscarPackage.__version__ , "python" : platform.python_version() ,
             "machine" : platform.machine() , "cpus" : os.cpu_count() ,
             "size" : args.size , "cycles" : args.cycles , "parts" : args.parts ,
             "nodes" : nNodes , "elements" : nElems , "results" : results }
    if args.json:
        with open( args.json , "w" ) as f:
            json.dump( info , f , indent=2 )
    if args.compare:
        with open( args.compare ) as f:
            before = json.load( f )
        print( f"\n{'':44s} {'before':>9s} {'after':>9s} {'speed-up':>9s}" )
        for name, after in results.items():
            old = before["results"].get( name )
            if old is None:
                continue
            ratio = f"{old / after:8.1f}x" if "MB" not in name and after > 0 else ""
            print( f"  {name:42s} {old:9.3f} {after:9.3f} {ratio:>9s}" )


if __name__ == "__main__":
    sys.exit( main() )
