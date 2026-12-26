"""Read and convert the HDF5 output of parallel simulations.

A parallel simulation writes one file per processor, ``<prefix>_p<k>.h5``.
Each file holds the elements of one partition, with connectivity in local
node indices and global node and element IDs. Nodes on partition boundaries
appear in more than one file.

:class:`ParallelOscar` merges the partitions on their global IDs and offers
the same interface as :class:`oscar.oscar.oscar`, so a parallel result can be
converted, inspected or written like a single file. :func:`convertParallel`
and :func:`convert` write VTU output in one of three modes:

``merge``
    One VTU file per cycle with the merged mesh (default).
``pvtu``
    One VTU piece per partition and a ``.pvtu`` file per cycle that ParaView
    opens as one dataset. Node fields are merged, so there are no seams.
``pieces``
    The partitions as they are stored, one VTU file per partition, listed
    as separate parts in the PVD file. Useful to inspect the partitioning.

  (c) Joris Remmers (2021-2026)

"""

import multiprocessing
import os
import re
import sys
import threading
import warnings
from concurrent.futures import ProcessPoolExecutor

import h5py
import numpy as np

from .oscar import oscar, writePVD, PVDfileName, familySummary, printSummary, _selectsAll
from .VTKutils import assembleGrid, writeGrid, writePVTU
from .rigidObjects import hasRigidObjects

__all__ = [ "ParallelOscar" , "convert" , "convertParallel" ,
            "findPartitionFiles" , "detectInput" , "MODES" ]

MODES = ( "merge" , "pvtu" , "pieces" )

#-------------------------------------------------------------------------------
#  File discovery
#-------------------------------------------------------------------------------

def findPartitionFiles( prefix : str ) -> list:
    """Return the partition files ``<prefix>_p<k>.h5``, ordered by rank.

    Args:
        prefix (str): Path and name of the simulation without ``_p<k>.h5``.

    Returns:
        list[str]: File names for ranks 0 to N-1.

    Raises:
        FileNotFoundError: If there are no partition files.
        ValueError: If one or more ranks between 0 and the highest rank are
            missing.

    Examples:
        >>> findPartitionFiles('results/simulation')
        ['results/simulation_p0.h5', 'results/simulation_p1.h5']
    """

    directory = os.path.dirname( prefix )
    pattern   = re.compile( re.escape( os.path.basename( prefix ) ) + r'_p(\d+)\.h5$' )

    ranks = {}

    for name in os.listdir( directory or '.' ):
        match = pattern.match( name )
        if match:
            ranks[ int( match.group(1) ) ] = os.path.join( directory , name )

    if not ranks:
        raise FileNotFoundError(f"No partition files '{prefix}_p<k>.h5' found.")

    missing = sorted( set( range( max(ranks) + 1 ) ) - set( ranks ) )

    if missing:
        raise ValueError(f"Partition files of '{prefix}' are incomplete: "
                         f"ranks {missing} are missing.")

    return [ ranks[k] for k in range( len(ranks) ) ]

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

def detectInput( fileName : str ):
    """Decide whether a name refers to a single file or to partition files.

    Accepts ``simulation``, ``simulation.h5`` and ``simulation_p0.h5``.
    Partition files take precedence when both kinds exist.

    Args:
        fileName (str): Name given by the user.

    Returns:
        tuple: ``(name, nProc)``: the prefix of the partition files and their
            number, or the name of the single file (with ``.h5``) and 0.
    """

    name = fileName[:-3] if fileName.lower().endswith('.h5') else fileName

    candidates = [ name ]

    match = re.match( r'^(.*)_p\d+$' , name )

    if match:
        candidates.append( match.group(1) )

    for prefix in candidates:
        if os.path.exists( prefix + '_p0.h5' ):
            return prefix , len( findPartitionFiles( prefix ) )

    return name + '.h5' , 0

#-------------------------------------------------------------------------------
#  ParallelOscar
#-------------------------------------------------------------------------------

class ParallelOscar( oscar ):

    '''
    Read the partition files of a parallel simulation as one merged model.

    Nodes are matched on their global node IDs and elements on their global
    element IDs. An element that appears in more than one partition (a ghost
    or overlap element) is kept once, from the lowest rank. Merged elements
    are ordered by element ID and merged nodes by node ID.

    Node fields are combined at partition boundaries by weighting each
    partition's value by the number of its elements that contain the node.
    This reproduces a serial run when the solver averages element
    contributions to nodes with equal weights. Fields that are already
    continuous, such as displacements, are unchanged.

    Node and element groups are merged over all partitions. As in a single
    file, they hold 0-based indices, here into the merged nodes and elements.

    Args:
        prefix (str): Name of the simulation: ``simulation``,
            ``simulation.h5`` or ``simulation_p0.h5``.
        verbose (bool, optional): Print informational messages.

    Raises:
        FileNotFoundError: If there are no partition files.
        ValueError: If partitions are missing or do not have the same number
            of cycles.

    Examples:
        >>> with ParallelOscar('simulation') as model:
        ...     print(model.nProc, model.nodeCount(), model.elemCount())
        ...     model.saveAsVTU(cycles=[1, 2])
    '''

    def __init__( self , prefix : str , verbose : bool = False ):

        name, nProc = detectInput( prefix )

        if nProc == 0:
            raise FileNotFoundError(f"No partition files '{name[:-3]}_p<k>.h5' found.")

        self.files   = findPartitionFiles( name )
        self.parts   = [ oscar( fileName ) for fileName in self.files ]
        self.nProc   = len( self.parts )
        self.verbose = verbose
        self.f       = None

        self.prefix  = os.path.basename( name )
        self.fileDir = os.path.dirname( name )

        counts = { int( part.cycleCount ) for part in self.parts }

        if len( counts ) != 1:
            self.close()
            raise ValueError(f"Partitions of '{name}' have different numbers "
                             f"of cycles: {sorted(counts)}.")

        self.cycleCount = counts.pop()

        # The mesh is merged once if every partition stores it at file level,
        # otherwise again in every cycle.

        self._staticMesh = all( 'nodes' in part.f and 'elements' in part.f
                                for part in self.parts )
        self._meshBuilt  = False

        self.setCycle( 1 )

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

    def close( self ) -> None:
        """Close all partition files."""

        for part in self.parts:
            part.close()

    def __str__( self ) -> str:
        return ( "Parallel file set with %d partitions and %d datasets (cycles)."
                 % ( self.nProc , self.cycleCount ) )

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

    def setCycle( self , iCyc : int ) -> None:
        """Set the active cycle in all partitions and merge its mesh."""

        for part in self.parts:
            part.setCycle( iCyc )

        self.cycle = int( iCyc )
        self.data  = self.parts[0].data

        if not self._meshBuilt or ( not self._staticMesh and not self._sameMesh() ):
            self._mergeMesh()

        self._nodeCache = {}
        self._elemCache = {}

        if self.verbose:
            print("opened cycle %d in %d partitions." % ( self.cycle , self.nProc ))

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

    def _meshArrays( self ) -> list:
        """The mesh arrays of the active cycle in every partition."""
        return [ ( np.asarray( part.getNodeIDs() ) , np.asarray( part.getCoords() ) ,
                   np.asarray( part.connectivity ) , np.asarray( part.offsets ) ,
                   np.asarray( part.getElemIDs() ) , np.asarray( part.familyIDs ) )
                 for part in self.parts ]

    def _sameMesh( self ) -> bool:
        """True if the partitions store the same mesh as when it was last
        merged. Meshes that are stored per cycle are often the same in every
        cycle; comparing them is much cheaper than merging them again."""
        current = self._meshArrays()
        same = all( np.array_equal( a , b )
                    for old, new in zip( self._mergedArrays , current )
                    for a, b in zip( old , new ) )
        self._mergedArrays = current
        return same

    def _mergeMesh( self ) -> None:
        """Merge the nodes and elements of the active cycle."""

        parts = self.parts

        # -- Nodes: one merged node per global node ID.

        localIDs   = [ np.asarray( part.getNodeIDs() ) for part in parts ]
        sizes      = [ len(ids) for ids in localIDs ]
        uniq, inv  = np.unique( np.concatenate( localIDs ) , return_inverse=True )

        self.nodeIDs      = uniq
        self.localToGlobal = np.split( inv , np.cumsum( sizes )[:-1] )
        self.nRanks       = np.bincount( inv , minlength=len(uniq) )
        # True if no file stores a node ID twice, so that each local node is
        # another merged node; checked by marking, which needs no sort.
        mark = np.zeros( len(uniq) , dtype=bool )
        self._uniqueLocalNodes = True
        for g in self.localToGlobal:
            mark[:] = False
            mark[g] = True
            self._uniqueLocalNodes &= int( np.count_nonzero( mark ) ) == len( g )

        nNodes = len( uniq )
        coords = None
        assigned = np.zeros( nNodes , dtype=bool )
        maxDiff  = 0.0

        for part, g in zip( parts , self.localToGlobal ):
            crd = np.asarray( part.getCoords() , dtype=np.float64 )

            if coords is None:
                coords = np.zeros( ( nNodes , crd.shape[1] ) )

            shared = assigned[g]

            if shared.any():
                maxDiff = max( maxDiff , float( np.abs( coords[g[shared]] - crd[shared] ).max() ) )

            coords[g]   = crd
            assigned[g] = True

        scale = max( 1.0 , float( np.abs( coords ).max() ) ) if nNodes else 1.0

        if maxDiff > 1e-8 * scale:
            warnings.warn(f"Coordinates of shared nodes differ between partitions "
                          f"by up to {maxDiff:.3e}.")

        self.coordinates = coords

        # -- Elements: one merged element per global element ID, from the
        #    lowest rank that holds it, ordered by element ID.

        elemIDs  = [ np.asarray( part.getElemIDs() ) for part in parts ]
        nElems   = [ len(ids) for ids in elemIDs ]

        elemRank  = np.concatenate( [ np.full( n , k ) for k, n in enumerate(nElems) ] )
        elemLocal = np.concatenate( [ np.arange( n ) for n in nElems ] )

        uniqE, first = np.unique( np.concatenate( elemIDs ) , return_index=True )

        self.elementIDs    = uniqE
        self.elemPartition = elemRank[first]
        self.elemLocal     = elemLocal[first]
        self._elemSelect   = first

        # Map every local element, also a dropped duplicate, on its merged element.
        self.localElemToMerged = [ np.searchsorted( uniqE , ids ) for ids in elemIDs ]

        # Connectivity in merged node indices.

        globalConn = []
        starts     = []
        lengths    = []
        connStart  = 0

        for part, g in zip( parts , self.localToGlobal ):
            conn = np.asarray( part.connectivity , dtype=np.int64 )
            off  = np.concatenate( ( [0] , np.asarray( part.offsets , dtype=np.int64 ) ) )

            globalConn.append( g[conn] )
            starts.append    ( connStart + off[:-1] )
            lengths.append   ( np.diff( off ) )
            connStart += len( conn )

        globalConn = np.concatenate( globalConn )
        starts     = np.concatenate( starts )[first]
        lengths    = np.concatenate( lengths )[first]

        offsets = np.cumsum( lengths )
        gather  = np.repeat( starts - np.concatenate( ( [0] , offsets[:-1] ) ) , lengths ) + \
                  np.arange( offsets[-1] if len(offsets) else 0 )

        self.connectivity = globalConn[gather]
        self.offsets      = offsets
        self.familyIDs    = np.concatenate( [ np.asarray( part.familyIDs ) for part in parts ] )[first]

        # -- Weight of each local node: the number of kept elements of its
        #    partition that contain it.

        self.kept    = []
        self.weights = []

        for k, part in enumerate( parts ):
            kept = np.zeros( nElems[k] , dtype=bool )
            kept[ self.elemLocal[ self.elemPartition == k ] ] = True

            off  = np.concatenate( ( [0] , np.asarray( part.offsets , dtype=np.int64 ) ) )
            conn = np.asarray( part.connectivity , dtype=np.int64 )
            owner = np.repeat( np.arange( nElems[k] ) , np.diff( off ) )

            self.kept.append   ( kept )
            self.weights.append( np.bincount( conn[ kept[owner] ] , minlength=sizes[k] ).astype(float) )

        self._meshBuilt   = True
        self._weightCache = {}
        if not self._staticMesh:
            self._mergedArrays = self._meshArrays()

#-------------------------------------------------------------------------------
#  Node data
#-------------------------------------------------------------------------------

    def nodeDataSets( self ) -> list[str]:
        """Names of the node fields in any partition."""

        return sorted( { label for part in self.parts for label in part.nodeDataSets() } )

    def getNodeData( self , label : str , nodeID : int = -1 ):
        """Merged values of a node field.

        Args:
            label (str): Name of the field.
            nodeID (int or list, optional): Merged node index or indices; -1
                (default) for all nodes.

        Returns:
            numpy.ndarray: Field values.

        Raises:
            KeyError: If no partition has the field.
        """

        if label not in self._nodeCache:
            self._nodeCache[label] = self._mergeNodeField( label )

        data = self._nodeCache[label]

        return data if _selectsAll( nodeID ) else data[nodeID]

    def _mergeNodeField( self , label : str ):

        nNodes = len( self.nodeIDs )
        ranks  = tuple( k for k, part in enumerate( self.parts )
                        if label in part.nodeDataSets() )

        if not ranks:
            raise KeyError(f"Node field '{label}' not found in any partition.")

        data  = [ np.asarray( self.parts[k].getNodeData( label ) , dtype=np.float64 ) for k in ranks ]
        shape = ( nNodes , ) + data[0].shape[1:]
        width = int( np.prod( shape[1:] ) )
        data  = [ d.reshape( len( d ) , width ) for d in data ]

        wsum, count, isolated = self._fieldWeights( ranks )

        total = self._sumOnNodes( ranks , [ d * self.weights[k][:,None]
                                            for k, d in zip( ranks , data ) ] , width )
        with np.errstate( invalid="ignore" , divide="ignore" ):
            result = total / wsum[:,None]

        # Nodes that are not part of any element fall back to a plain mean;
        # nodes without a value stay NaN.
        if isolated.any():
            plain = self._sumOnNodes( ranks , data , width )
            result[isolated] = plain[isolated] / count[isolated,None]

        return result.reshape( shape )

    def _sumOnNodes( self , ranks , values , width ):
        """Sum per merged node of local values of the partitions in ranks."""
        nNodes = len( self.nodeIDs )
        total  = np.zeros( ( nNodes , width ) )
        for k, v in zip( ranks , values ):
            g = self.localToGlobal[k]
            if self._uniqueLocalNodes:
                total[g] += v              # each local node is another merged node
            else:
                for c in range( width ):   # a file that stores a node ID twice
                    total[:,c] += np.bincount( g , weights=v[:,c] , minlength=nNodes )
        return total

    def _fieldWeights( self , ranks ):
        """Sum of the weights, number of values and isolated nodes (in no
        element, but with a value) per merged node, for a field stored in
        the partitions in ranks. Cached until the mesh is merged again."""
        if ranks not in self._weightCache:
            ones  = [ np.ones( ( len( self.weights[k] ) , 1 ) ) for k in ranks ]
            wsum  = self._sumOnNodes( ranks , [ self.weights[k][:,None] for k in ranks ] , 1 )[:,0]
            count = self._sumOnNodes( ranks , ones , 1 )[:,0]
            self._weightCache[ranks] = ( wsum , count , ( wsum == 0 ) & ( count > 0 ) )
        return self._weightCache[ranks]

#-------------------------------------------------------------------------------
#  Element data
#-------------------------------------------------------------------------------

    def elemDataSets( self ) -> list[str]:
        """Names of the element fields in any partition."""

        return sorted( { label for part in self.parts for label in part.elemDataSets() } )

    def getElemData( self , label : str , elemID : int = -1 ):
        """Values of an element field for the merged elements.

        Partitions without the field contribute NaN values.
        """

        if label not in self._elemCache:
            self._elemCache[label] = self._mergeElemField( label )

        data = self._elemCache[label]

        return data if _selectsAll( elemID ) else data[elemID]

    def _mergeElemField( self , label : str ):

        chunks = [ np.asarray( part.getElemData( label ) , dtype=np.float64 )
                   if label in part.elemDataSets() else None for part in self.parts ]

        known = [ c for c in chunks if c is not None ]

        if not known:
            raise KeyError(f"Element field '{label}' not found in any partition.")

        tail = known[0].shape[1:]

        for k, part in enumerate( self.parts ):
            if chunks[k] is None:
                chunks[k] = np.full( ( len( self.kept[k] ) , ) + tail , np.nan )

        return np.concatenate( chunks )[ self._elemSelect ]

#-------------------------------------------------------------------------------
#  IDs and groups
#-------------------------------------------------------------------------------

    def getNodeIDs( self ):
        """Global node IDs of the merged nodes."""
        return self.nodeIDs

    def getElemIDs( self ):
        """Global element IDs of the merged elements."""
        return self.elementIDs

    def getNodeIndex( self , nodeID : int ) -> int:
        """Merged index of a global node ID."""
        return _indexOf( self.nodeIDs , nodeID , "node" )

    def getElemIndex( self , elemID : int ) -> int:
        """Merged index of a global element ID."""
        return _indexOf( self.elementIDs , elemID , "element" )

    def getElemGroupNames( self ) -> list[str]:
        """Names of the element groups in any partition."""
        return sorted( { name for part in self.parts for name in part.getElemGroupNames() } )

    def getElemGroup( self , name : str = "all" ):
        """Merged element indices of an element group ('all' for all elements)."""

        if name == "all":
            return list( range( self.elemCount() ) )

        members = [ self.localElemToMerged[k][ np.asarray( part.getElemGroup( name ) , dtype=np.int64 ) ]
                    for k, part in enumerate( self.parts ) ]

        return np.unique( np.concatenate( members ) ).astype( np.int64 )

    def getNodeGroupNames( self ) -> list[str]:
        """Names of the node groups in any partition."""
        return sorted( { name for part in self.parts for name in part.getNodeGroupNames() } )

    def getNodeGroup( self , name : str ):
        """Merged node indices of a node group.

        Raises:
            KeyError: If no partition has the group.
        """

        members = [ g[ np.asarray( part.getNodeGroup( name ) , dtype=np.int64 ) ]
                    for part, g in zip( self.parts , self.localToGlobal )
                    if name in part.getNodeGroupNames() ]

        if not members:
            raise KeyError(f"Node group '{name}' not found in any partition.")

        return np.unique( np.concatenate( members ) ).astype( np.int64 )

    def getMacroFieldData( self , label : str ):
        """Macroscopic field data, taken from the first partition."""
        return self.parts[0].getMacroFieldData( label )

    def particleCount( self , particleGroup : str = 'all' ) -> int:
        raise NotImplementedError("Particles are not supported for parallel files.")

#-------------------------------------------------------------------------------
#  Extra arrays for VTU output
#-------------------------------------------------------------------------------

    def _extraNodeData( self ) -> dict:
        return { "nodeID" : self.nodeIDs , "nRanks" : self.nRanks }

    def _extraElemData( self , elemIDs ) -> dict:
        return { "elementID" : self.elementIDs[elemIDs] ,
                 "partition" : self.elemPartition[elemIDs] }

#-------------------------------------------------------------------------------
#  Pieces
#-------------------------------------------------------------------------------

    def buildPieceGrid( self , k : int , elemGroup : str = 'all' , merged : bool = True ):
        """Build the grid of one partition in the active cycle.

        Args:
            k (int): Rank of the partition.
            elemGroup (str, optional): Element group to include ('all' by default).
            merged (bool, optional): If True (default), use the merged node
                fields, leave out duplicate elements and add global IDs, so
                that the pieces fit together without seams. If False, write
                the partition as it is stored in its file.

        Returns:
            tuple: ``(grid, elemCount, nSkipped)`` as in ``saveAsVTU``.
        """

        part = self.parts[k]

        if not merged:
            return part._buildGrid( part.getElemGroup( elemGroup ) )

        # Elements of rank k in the merged group, in merged (element ID) order.

        mergedElems = np.asarray( self.getElemGroup( elemGroup ) , dtype=np.int64 )
        mergedElems = mergedElems[ self.elemPartition[mergedElems] == k ]
        localElems  = self.elemLocal[mergedElems]

        g = self.localToGlobal[k]

        nodeData = [ ( label , self._paddedNodeData( label )[g] ) for label in self.nodeDataSets() ]
        nodeData.append( ( "nRanks" , self.nRanks[g] ) )

        elemData = [ ( label , self.getElemData( label )[mergedElems] ) for label in self.elemDataSets() ]
        elemData.append( ( "elementID" , self.elementIDs[mergedElems] ) )
        elemData.append( ( "partition" , np.full( len( mergedElems ) , k ) ) )

        grid, cellsPerElem = assembleGrid( part.getCoords3() , part.connectivity , part.offsets ,
                                           part.familyIDs , localElems , part.rank() ,
                                           nodeData , elemData , globalNodeIds = self.nodeIDs[g] )

        elemCount, nSkipped = familySummary( np.asarray( part.familyIDs )[localElems] , cellsPerElem )

        return grid , elemCount , nSkipped

#-------------------------------------------------------------------------------
#  Helpers
#-------------------------------------------------------------------------------

def _indexOf( ids , value , kind : str ) -> int:

    i = int( np.searchsorted( ids , value ) )

    if i >= len( ids ) or ids[i] != value:
        raise ValueError(f"{kind} ID {value} not found.")

    return i

def _resolveCycles( cycles , cycleCount : int ) -> list:

    if cycles is None or ( isinstance( cycles , (int, np.integer) ) and cycles == -1 ):
        return list( range( 1 , cycleCount + 1 ) )

    if isinstance( cycles , (int, np.integer) ):
        cycles = [ cycles ]

    cycles = [ int(c) for c in cycles ]
    bad    = [ c for c in cycles if c < 1 or c > cycleCount ]

    if bad:
        raise ValueError(f"Cycles {bad} do not exist; the file has cycles 1 to {cycleCount}.")

    return cycles

#-------------------------------------------------------------------------------
#  Conversion
#-------------------------------------------------------------------------------

def _poolContext():
    """Start method for the worker processes of convert.

    'fork' on Linux when the process runs a single thread: the workers
    inherit the imported modules and start at once, instead of spending about
    a second importing VTK. Otherwise 'spawn', which is safe on every
    platform and with threads (fork is unsafe on macOS and with threads).
    """
    if sys.platform.startswith( "linux" ) and threading.active_count() == 1:
        return multiprocessing.get_context( "fork" )
    return multiprocessing.get_context( "spawn" )


def _convertChunk( source : str , nProc : int , mode : str , cycles : list ,
                   outPrefix : str , elemGroup : str , ascii : bool ) -> list:
    """Convert some cycles without writing the PVD file.

    Runs in the calling process or in a worker process.

    Returns:
        list: The cycles that were written.
    """

    if nProc == 0:
        with oscar( source ) as model:
            return model.saveAsVTU( prefix=outPrefix , cycles=cycles , elemGroup=elemGroup ,
                                    ascii=ascii , pvd=False )

    with ParallelOscar( source ) as model:
        if mode == "merge":
            return model.saveAsVTU( prefix=outPrefix , cycles=cycles , elemGroup=elemGroup ,
                                    ascii=ascii , pvd=False )

        written = []
        base    = os.path.basename( outPrefix )

        for iCyc in cycles:
            model.setCycle( iCyc )

            pieces = [ model.buildPieceGrid( k , elemGroup , merged = ( mode == "pvtu" ) )
                       for k in range( model.nProc ) ]

            if sum( grid.GetNumberOfCells() for grid, _, _ in pieces ) == 0 and \
               len( model.getElemGroup( elemGroup ) ) == 0:
                continue

            elemCount = np.sum( [ count for _, count, _ in pieces ] , axis=0 ).tolist()
            printSummary( elemCount , sum( skipped for _, _, skipped in pieces ) )

            for k, ( grid, _, _ ) in enumerate( pieces ):
                writeGrid( grid , PVDfileName( outPrefix , iCyc , k ) , ascii=ascii )

            if mode == "pvtu":
                writePVTU( PVDfileName( outPrefix , iCyc , extension="pvtu" ) ,
                           [ PVDfileName( base , iCyc , k ) for k in range( model.nProc ) ] ,
                           pieces[0][0] )

            # Every partition file holds all rigid objects; write them once.
            model._writeRigidObjects( outPrefix , ascii )

            written.append( int( iCyc ) )

        return written

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

def convert( fileName : str , cycles = -1 , mode : str = "merge" ,
             outPrefix : str = None , elemGroup : str = 'all' ,
             ascii : bool = False , jobs : int = 1 ) -> list:
    """Convert a single file or the partition files of a simulation to VTU.

    Writes ``<outPrefix>_t<cycle>.vtu`` per cycle (``merge`` mode or a single
    file), ``<outPrefix>_p<k>_t<cycle>.vtu`` per partition (``pvtu`` and
    ``pieces``) plus ``<outPrefix>_t<cycle>.pvtu`` (``pvtu``), and
    ``<outPrefix>.pvd`` for the time series. Rigid objects are written to
    ``<outPrefix>_rigid_t<cycle>.vtu`` in every mode.

    Args:
        fileName (str): ``simulation``, ``simulation.h5`` or ``simulation_p0.h5``.
            Partition files are used when they exist.
        cycles (int or list, optional): Cycle(s) to convert; -1 (default) for all.
        mode (str, optional): 'merge' (default), 'pvtu' or 'pieces'. Ignored
            for a single file.
        outPrefix (str, optional): Path and name of the output files. Default:
            the name of the simulation, in the working directory.
        elemGroup (str, optional): Element group to export ('all' by default).
        ascii (bool, optional): Write ASCII instead of compressed binary VTU.
        jobs (int, optional): Number of processes that convert cycles in
            parallel. Default 1.

    Returns:
        list: The cycles that were written.

    Raises:
        ValueError: For an unknown mode or a cycle that does not exist.
        FileNotFoundError: If the input does not exist.

    Examples:
        >>> convert('simulation')                      # merged output
        >>> convert('simulation', mode='pvtu', jobs=4)
        >>> convert('simulation_p0.h5', cycles=[1, 10], outPrefix='out/sim')
    """

    if mode not in MODES:
        raise ValueError(f"Unknown mode '{mode}'; use one of {', '.join(MODES)}.")

    source, nProc = detectInput( fileName )

    if nProc == 0 and not os.path.exists( source ):
        raise FileNotFoundError(f"File '{source}' not found.")

    # Only the number of cycles is needed here: read it from the files
    # instead of opening (and merging) the model.
    files  = [ source ] if nProc == 0 else findPartitionFiles( source )
    counts = set()
    for fn in files:
        with h5py.File( fn , 'r' ) as f:
            counts.add( int( f.attrs['cycleCount'] ) )
    if len( counts ) != 1:
        raise ValueError(f"Partitions of '{source}' have different numbers "
                         f"of cycles: {sorted(counts)}.")
    cycleCount = counts.pop()
    name       = os.path.basename( source[:-3] if nProc == 0 else source )

    if outPrefix is None:
        outPrefix = name

    cycles = _resolveCycles( cycles , cycleCount )
    jobs   = max( 1 , min( int(jobs) , len(cycles) ) )

    args = ( source , nProc , mode )
    rest = ( outPrefix , elemGroup , ascii )

    if jobs == 1:
        written = _convertChunk( *args , cycles , *rest )
    else:
        chunks  = [ cycles[i::jobs] for i in range(jobs) ]

        with ProcessPoolExecutor( max_workers=jobs , mp_context=_poolContext() ) as pool:
            results = list( pool.map( _convertChunk , *zip( *[ args + ( chunk , ) + rest
                                                                for chunk in chunks ] ) ) )
        written = sorted( c for result in results for c in result )

    with h5py.File( files[0] , 'r' ) as f:
        rigidCycles = [ c for c in written if hasRigidObjects( f["cycle"+str(c)] ) ]

    if nProc > 0 and mode == "pieces":
        writePVD( outPrefix , written , nProc , rigidCycles=rigidCycles )
    elif nProc > 0 and mode == "pvtu":
        writePVD( outPrefix , written , extension="pvtu" , rigidCycles=rigidCycles )
    else:
        writePVD( outPrefix , written , rigidCycles=rigidCycles )

    return written

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

def convertParallel( prefix : str , cycles = -1 , mode : str = "merge" ,
                     outPrefix : str = None , elemGroup : str = 'all' ,
                     ascii : bool = False , jobs : int = 1 ) -> list:
    """Convert the partition files of a parallel simulation to VTU.

    Same as :func:`convert`, but raises an error when there are no partition
    files instead of converting a single file.

    Raises:
        FileNotFoundError: If there are no partition files.
    """

    _, nProc = detectInput( prefix )

    if nProc == 0:
        raise FileNotFoundError(f"No partition files found for '{prefix}'.")

    return convert( prefix , cycles , mode , outPrefix , elemGroup , ascii , jobs )
