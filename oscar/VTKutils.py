"""A set of classes and functions to read and transform hdf5 files in the NDF
    file format.

  (c) Joris Remmers (2021-2024)

"""

import numpy as np

import vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray

#-------------------------------------------------------------------------------
#  Element to VTK cell mapping
#-------------------------------------------------------------------------------

#: Number of supported element families (0 continuum, 1 interface, 2 surface,
#: 3 beam, 4 shell). Elements with a higher family ID are not exported.
FAMILY_COUNT = 5

_TRI   = vtk.VTK_TRIANGLE
_QUAD  = vtk.VTK_QUAD
_LINE  = vtk.VTK_LINE

# (family, rank, number of nodes) -> list of (VTK cell type, local node indices).
# Higher order elements are represented by their corner nodes; an interface
# element by one cell per face. Families 3 and 4 do not depend on the rank,
# which is stored as None.

_LAYOUTS = {
    (0, 2, 3):  [(_TRI,  (0, 1, 2))],
    (0, 2, 4):  [(_QUAD, (0, 1, 2, 3))],
    (0, 2, 6):  [(_TRI,  (0, 2, 4))],
    (0, 2, 8):  [(_QUAD, (0, 2, 4, 6))],
    (0, 2, 9):  [(_QUAD, (0, 2, 4, 6))],
    (0, 3, 4):  [(vtk.VTK_TETRA,      (0, 1, 2, 3))],
    (0, 3, 5):  [(vtk.VTK_PYRAMID,    (0, 1, 2, 3, 4))],
    (0, 3, 6):  [(vtk.VTK_WEDGE,      (0, 1, 2, 3, 4, 5))],
    (0, 3, 8):  [(vtk.VTK_HEXAHEDRON, (0, 1, 2, 3, 4, 5, 6, 7))],
    (0, 3, 16): [(vtk.VTK_HEXAHEDRON, (0, 2, 4, 6, 8, 10, 12, 14))],
    (1, 2, 4):  [(_LINE, (0, 1)), (_LINE, (2, 3))],
    (1, 3, 6):  [(_TRI,  (0, 1, 2)), (_TRI, (3, 4, 5))],
    (1, 3, 8):  [(_QUAD, (0, 1, 2, 3)), (_QUAD, (4, 5, 6, 7))],
    (2, 2, 2):  [(_LINE, (0, 1))],
    (2, 3, 3):  [(_TRI,  (0, 1, 2))],
    (2, 3, 4):  [(_QUAD, (0, 1, 2, 3))],
    (3, None, 2): [(_LINE, (0, 1))],
    (3, None, 3): [(_LINE, (0, 2))],
    (4, None, 3): [(_TRI,  (0, 1, 2))],
    (4, None, 4): [(_QUAD, (0, 1, 2, 3))],
}

def cellLayout( family : int , rank : int , nNod : int , strict : bool = False ) -> list:

    '''
    Return the VTK cells that represent an element of a given kind.

    Args:
        family (int): Element family: 0 continuum, 1 interface, 2 surface,
            3 beam, 4 shell.
        rank (int): Spatial dimension (2 or 3).
        nNod (int): Number of nodes of the element.
        strict (bool, optional): If True, raise for continuum elements that
            have no VTK representation. If False (default), skip them.

    Returns:
        list: One ``(vtkCellType, nodeIndices)`` tuple per VTK cell, where
            ``nodeIndices`` are positions in the element's node list. An empty
            list means the element is skipped.

    Raises:
        NotImplementedError: If the element cannot be represented and it is
            not a skippable case.

    Examples:
        >>> cellLayout(1, 2, 4)   # 2D interface element: two lines
        [(3, (0, 1)), (3, (2, 3))]
    '''

    family = int(family)
    rank   = int(rank)
    nNod   = int(nNod)

    if family in (3, 4):
        key = (family, None, nNod)
    else:
        key = (family, rank, nNod)

    if key in _LAYOUTS:
        return _LAYOUTS[key]

    if family == 0:
        if rank not in (2, 3):
            raise NotImplementedError('Only 2D and 3D continuum elements.')
        if strict:
            if rank == 2:
                raise NotImplementedError('Only 3, 4, 6, 8, 9 node continuum elements in 2D.')
            raise NotImplementedError('Only 4, 5, 6, 8 and 16 node continuum elements in 3D.')
        return []
    elif family == 1:
        if rank == 2:
            raise NotImplementedError('Only 4 node interface elements in 2D.')
        elif rank == 3:
            raise NotImplementedError('Only 6 and 8 node interface elements in 3D.')
        raise NotImplementedError('Only 2D and 3D interface elements.')
    elif family == 2:
        if rank == 3:
            raise NotImplementedError('Only 3 and 4 node surface elements in 3D.')
        return []
    elif family == 3:
        raise NotImplementedError('Only 2 and 3 node beam elements.')
    elif family == 4:
        raise NotImplementedError('Only 3 and 4 node shell elements.')

    return []

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

def setCellNodes( cell , elemNodes ):

    '''
    Set the point ids of a VTK cell.

    Args:
        cell: VTK cell object (e.g. ``vtk.vtkQuad()``).
        elemNodes (list): Node indices, in VTK ordering.
    '''

    for i,inod in enumerate(elemNodes):
        cell.GetPointIds().SetId(i,int(inod))

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

def insertElement( grid , elemNodes : list , rank : int ,
                   family : int , strict : bool = False ) -> int:

    '''
    Insert the VTK cell(s) that represent one finite element.

    The element is mapped on VTK cells with :func:`cellLayout`. For whole
    meshes, :func:`buildCells` does the same for all elements at once and is
    much faster.

    Args:
        grid: ``vtkUnstructuredGrid`` to which the cell(s) are added.
        elemNodes (list): Node indices of the element.
        rank (int): Spatial dimension (2 or 3).
        family (int): Element family: 0 continuum, 1 interface, 2 surface,
            3 beam, 4 shell.
        strict (bool, optional): If True, raise for continuum elements that
            have no VTK representation. If False (default), skip them.

    Returns:
        int: Number of cells added to the grid (0, 1 or 2).

    Raises:
        NotImplementedError: If the element cannot be represented and it is
            not a skippable case.
    '''

    elemNodes = np.asarray(elemNodes)

    layout = cellLayout( family , rank , len(elemNodes) , strict )

    for cellType, idx in layout:
        nodes = [ int(n) for n in elemNodes[list(idx)] ]
        grid.InsertNextCell( cellType , len(nodes) , nodes )

    return len(layout)

#-------------------------------------------------------------------------------
#  buildCells
#-------------------------------------------------------------------------------

def buildCells( connectivity , offsets , familyIDs , elemIndices , rank : int ,
                strict : bool = False ):

    '''
    Convert elements to VTK cell arrays in one vectorised pass.

    Elements are mapped on cells with :func:`cellLayout`. The cells keep the
    order of ``elemIndices``; the cells of an element that is stored as two
    cells (interface elements) are consecutive.

    Args:
        connectivity (array): Flat array of node indices of all elements.
        offsets (array): End offset of each element in ``connectivity``.
        familyIDs (array): Family ID of each element.
        elemIndices (array): Indices of the elements to convert.
        rank (int): Spatial dimension (2 or 3).
        strict (bool, optional): Passed to :func:`cellLayout`.

    Returns:
        tuple: ``(cellTypes, cellOffsets, cellConnectivity, cellsPerElem)``:
            the VTK type of every cell (uint8), the start of every cell in
            ``cellConnectivity`` plus its total length (int64, one more entry
            than there are cells), the node indices of all cells (int64), and
            the number of cells created for each element in ``elemIndices``.
    '''

    connectivity = np.asarray(connectivity, dtype=np.int64)
    allOffsets   = np.concatenate(([0], np.asarray(offsets, dtype=np.int64)))
    familyIDs    = np.asarray(familyIDs).astype(np.int64, copy=False)
    elemIndices  = np.asarray(elemIndices, dtype=np.int64).reshape(-1)
    nElem        = len(elemIndices)

    empty = ( np.zeros(0, dtype=np.uint8) , np.zeros(1, dtype=np.int64) ,
              np.zeros(0, dtype=np.int64) , np.zeros(nElem, dtype=np.int64) )

    if nElem == 0:
        return empty

    starts = allOffsets[elemIndices]
    nNods  = allOffsets[elemIndices + 1] - starts
    fams   = familyIDs[elemIndices]

    # The kinds of element, (family, node count), found with a count over a
    # small integer key instead of a sort.

    width  = int(nNods.max()) + 1
    keys   = fams * width + nNods
    combos = [ divmod(int(key), width) for key in np.flatnonzero(np.bincount(keys)) ]

    # Fast path: one kind of element, each stored as one cell.

    if len(combos) == 1:
        fam, nNod = combos[0]
        layout = cellLayout( fam , rank , nNod , strict ) if fam < FAMILY_COUNT else []
        if not layout:
            return empty
        if len(layout) == 1:
            cellType, idx = layout[0]
            idx = np.asarray(idx, dtype=np.int64)
            if len(idx) == nNod and np.array_equal(idx, np.arange(nNod)) and \
               np.array_equal(elemIndices, np.arange(len(allOffsets) - 1)):
                nodes = connectivity
            else:
                nodes = connectivity[ starts[:,None] + idx[None,:] ].reshape(-1)
            return ( np.full(nElem, cellType, dtype=np.uint8) ,
                     len(idx) * np.arange(nElem + 1, dtype=np.int64) ,
                     nodes , np.ones(nElem, dtype=np.int64) )

    # General case: collect the cells per kind of element and per cell of the
    # element (sub = 0, or 1 for the second cell of an interface element).

    chunks = []   # (positions in elemIndices, sub, cell type, node indices)

    for fam, nNod in combos:
        if fam >= FAMILY_COUNT:
            continue

        layout = cellLayout( fam , rank , nNod , strict )

        if not layout:
            continue

        pos = np.flatnonzero( keys == fam * width + nNod )

        for sub, (cellType, idx) in enumerate(layout):
            chunks.append( ( pos , sub , cellType , np.asarray(idx, dtype=np.int64) ) )

    if not chunks:
        return empty

    # Place every cell directly: the cells of element i start at
    # firstCell[i], in the order of their sub number, so no sort is needed.

    cellsPerElem = np.zeros(nElem, dtype=np.int64)
    for pos, _, _, _ in chunks:
        cellsPerElem[pos] += 1

    firstCell = np.concatenate(([0], np.cumsum(cellsPerElem)[:-1]))
    nCells    = int(cellsPerElem.sum())
    types     = np.zeros(nCells, dtype=np.uint8)
    sizes     = np.zeros(nCells, dtype=np.int64)
    cellIDs   = []

    for pos, sub, cellType, idx in chunks:
        ids = firstCell[pos] + sub
        types[ids] = cellType
        sizes[ids] = len(idx)
        cellIDs.append(ids)

    cellOffsets = np.concatenate(([0], np.cumsum(sizes)))
    cellConn    = np.empty(cellOffsets[-1], dtype=np.int64)

    for ( pos , sub , cellType , idx ) , ids in zip(chunks, cellIDs):
        dest = cellOffsets[ids][:,None] + np.arange(len(idx))[None,:]
        cellConn[dest] = connectivity[ starts[pos][:,None] + idx[None,:] ]

    return types , cellOffsets , cellConn , cellsPerElem

#-------------------------------------------------------------------------------
#  Grid helpers
#-------------------------------------------------------------------------------

def setGridCells( grid , cellTypes , cellOffsets , cellConnectivity ) -> None:

    '''
    Set the cells of a ``vtkUnstructuredGrid`` from the arrays of :func:`buildCells`.
    '''

    cells = vtk.vtkCellArray()
    cells.SetData( numpy_to_vtkIdTypeArray( np.ascontiguousarray(cellOffsets, dtype=np.int64), deep=True ),
                   numpy_to_vtkIdTypeArray( np.ascontiguousarray(cellConnectivity, dtype=np.int64), deep=True ) )

    types = numpy_to_vtk( np.ascontiguousarray(cellTypes, dtype=np.uint8), deep=True,
                          array_type=vtk.VTK_UNSIGNED_CHAR )

    grid.SetCells( types , cells )

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

def toVTKArray( name : str , data ):

    '''
    Convert a 1D or 2D numpy array to a named ``vtkDoubleArray``.

    Args:
        name (str): Array name.
        data (array): Values, shape ``(n,)`` or ``(n, components)``.

    Returns:
        vtkDoubleArray: Deep copy of the data.
    '''

    data = np.ascontiguousarray( data , dtype=np.float64 )

    array = numpy_to_vtk( data , deep=True , array_type=vtk.VTK_DOUBLE )
    array.SetName( name )

    return array

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

def toVTKIdArray( name : str , data ):

    '''
    Convert a 1D integer numpy array to a named ``vtkIdTypeArray``.

    Args:
        name (str): Array name.
        data (array): Integer values, shape ``(n,)``.

    Returns:
        vtkIdTypeArray: Deep copy of the data.
    '''

    array = numpy_to_vtkIdTypeArray( np.ascontiguousarray( data , dtype=np.int64 ) , deep=True )
    array.SetName( name )

    return array

#-------------------------------------------------------------------------------
#  assembleGrid
#-------------------------------------------------------------------------------

def _toArray( name , data ):

    data = np.asarray( data )

    if data.dtype.kind in 'iu' and data.ndim == 1:
        return toVTKIdArray( name , data )

    return toVTKArray( name , data )

def assembleGrid( coords3 , connectivity , offsets , familyIDs , elemIndices ,
                  rank : int , nodeData = () , elemData = () ,
                  globalNodeIds = None ):

    '''
    Build a ``vtkUnstructuredGrid`` from mesh arrays and field data.

    Args:
        coords3 (array): Node coordinates, shape ``(nNodes, 3)``.
        connectivity (array): Flat array of node indices of all elements.
        offsets (array): End offset of each element in ``connectivity``.
        familyIDs (array): Family ID of each element.
        elemIndices (array): Indices of the elements to include.
        rank (int): Spatial dimension (2 or 3).
        nodeData (iterable, optional): ``(name, values)`` pairs with one value
            (or row) per node.
        elemData (iterable, optional): ``(name, values)`` pairs with one value
            (or row) per element in ``elemIndices``. Values are repeated for
            elements that are stored as more than one cell and dropped for
            skipped elements, so that each array has one value per cell.
        globalNodeIds (array, optional): Global ID of every node. Stored as the
            ``GlobalNodeIds`` point array and marked as the global IDs of the
            grid, which ParaView uses to match nodes between pieces.

    Returns:
        tuple: ``(grid, cellsPerElem)``: the grid and the number of cells
            created for each element in ``elemIndices``.

    Integer arrays are stored as ``vtkIdTypeArray``, all others as
    ``vtkDoubleArray``.
    '''

    grid = vtk.vtkUnstructuredGrid()

    points = vtk.vtkPoints()
    points.SetData( toVTKArray( "Points" , coords3 ) )
    grid.SetPoints( points )

    cellTypes, cellOffsets, cellConn, cellsPerElem = \
        buildCells( connectivity , offsets , familyIDs , elemIndices , rank )

    setGridCells( grid , cellTypes , cellOffsets , cellConn )

    for name, values in nodeData:
        grid.GetPointData().AddArray( _toArray( name , values ) )

    if globalNodeIds is not None:
        grid.GetPointData().SetGlobalIds( toVTKIdArray( "GlobalNodeIds" , globalNodeIds ) )

    for name, values in elemData:
        values = np.repeat( np.asarray( values ) , cellsPerElem , axis=0 )
        grid.GetCellData().AddArray( _toArray( name , values ) )

    return grid , cellsPerElem

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

def writeGrid( grid , fileName : str , ascii : bool = False ) -> None:

    '''
    Write a ``vtkUnstructuredGrid`` to a VTU file.

    Args:
        grid: ``vtkUnstructuredGrid`` to write.
        fileName (str): Output file name, normally ending in ``.vtu``.
        ascii (bool, optional): If True, write human readable ASCII data.
            If False (default), write zlib compressed binary data (level 1),
            which is smaller and faster to read.

    Raises:
        RuntimeError: If the file cannot be written.
    '''

    writer = vtk.vtkXMLUnstructuredGridWriter()
    writer.SetFileName( fileName )
    writer.SetInputData( grid )

    if ascii:
        writer.SetDataModeToAscii()
    else:
        writer.SetDataModeToAppended()
        writer.EncodeAppendedDataOff()
        writer.SetCompressorTypeToZLib()
        # Level 1 writes about twice as fast as VTK's default level 5; on
        # result files the output is 0.5 to 10 % larger.
        writer.SetCompressionLevel( 1 )

    # Write() returns 1 even when the file cannot be created; the error code
    # tells whether it succeeded.

    writer.Write()

    if writer.GetErrorCode() != 0:
        reason = vtk.vtkErrorCode.GetStringFromErrorCode( writer.GetErrorCode() )
        raise RuntimeError(f"writeGrid: could not write '{fileName}': {reason}.")

#-------------------------------------------------------------------------------
#  writePVTU
#-------------------------------------------------------------------------------

_XML_TYPES = {
    vtk.VTK_DOUBLE        : "Float64",
    vtk.VTK_FLOAT         : "Float32",
    vtk.VTK_ID_TYPE       : "Int%d" % ( 8 * vtk.vtkIdTypeArray().GetDataTypeSize() ),
    vtk.VTK_LONG_LONG     : "Int64",
    vtk.VTK_INT           : "Int32",
    vtk.VTK_UNSIGNED_CHAR : "UInt8",
}

def _pDataArrays( dsa , tag : str , indent : str ) -> str:

    attrs = ""
    globalIds = dsa.GetGlobalIds()

    if globalIds is not None and globalIds.GetName():
        attrs = ' GlobalIds="%s"' % globalIds.GetName()

    lines = [ indent + "<%s%s>" % ( tag , attrs ) ]

    for i in range( dsa.GetNumberOfArrays() ):
        array = dsa.GetAbstractArray(i)
        lines.append( indent + '  <PDataArray type="%s" Name="%s" NumberOfComponents="%d"/>'
                      % ( _XML_TYPES[array.GetDataType()] , array.GetName() ,
                          array.GetNumberOfComponents() ) )

    lines.append( indent + "</%s>" % tag )

    return "\n".join( lines )

def writePVTU( fileName : str , pieceFiles : list , grid ) -> None:

    '''
    Write a parallel VTU (``.pvtu``) file that combines VTU pieces.

    ParaView opens the ``.pvtu`` file as one dataset made of the pieces.

    Args:
        fileName (str): Output file name, normally ending in ``.pvtu``.
        pieceFiles (list): File names of the pieces, relative to the
            directory of ``fileName``.
        grid: One of the pieces (``vtkUnstructuredGrid``); its arrays describe
            the arrays of all pieces.
    '''

    points = grid.GetPoints().GetData()

    lines = [ '<?xml version="1.0"?>' ,
              '<VTKFile type="PUnstructuredGrid" version="0.1" byte_order="LittleEndian">' ,
              '  <PUnstructuredGrid GhostLevel="0">' ,
              _pDataArrays( grid.GetPointData() , "PPointData" , "    " ) ,
              _pDataArrays( grid.GetCellData()  , "PCellData"  , "    " ) ,
              '    <PPoints>' ,
              '      <PDataArray type="%s" NumberOfComponents="3"/>' % _XML_TYPES[points.GetDataType()] ,
              '    </PPoints>' ]

    for piece in pieceFiles:
        lines.append( '    <Piece Source="%s"/>' % piece )

    lines += [ '  </PUnstructuredGrid>' , '</VTKFile>' , '' ]

    with open( fileName , 'w' ) as f:
        f.write( "\n".join( lines ) )
