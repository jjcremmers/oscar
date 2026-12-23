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
    familyIDs    = np.asarray(familyIDs)
    elemIndices  = np.asarray(elemIndices, dtype=np.int64).reshape(-1)

    starts = allOffsets[elemIndices]
    nNods  = allOffsets[elemIndices + 1] - starts
    fams   = familyIDs[elemIndices].astype(np.int64)

    # Collect the cells per (family, node count) combination.

    chunkPos   = []   # position of the element in elemIndices
    chunkSub   = []   # number of the cell within the element (0 or 1)
    chunkType  = []
    chunkSize  = []
    chunkNodes = []

    if len(elemIndices) > 0:
        combos = np.unique( np.stack((fams, nNods), axis=1) , axis=0 )
    else:
        combos = []

    for fam, nNod in combos:
        if fam >= FAMILY_COUNT:
            continue

        layout = cellLayout( fam , rank , nNod , strict )

        if not layout:
            continue

        pos = np.nonzero( (fams == fam) & (nNods == nNod) )[0]

        for sub, (cellType, idx) in enumerate(layout):
            idx   = np.asarray(idx, dtype=np.int64)
            nodes = connectivity[ starts[pos][:,None] + idx[None,:] ]

            chunkPos.append  ( pos )
            chunkSub.append  ( np.full(len(pos), sub, dtype=np.int64) )
            chunkType.append ( np.full(len(pos), cellType, dtype=np.uint8) )
            chunkSize.append ( np.full(len(pos), len(idx), dtype=np.int64) )
            chunkNodes.append( nodes.reshape(-1) )

    if not chunkPos:
        return ( np.zeros(0, dtype=np.uint8) , np.zeros(1, dtype=np.int64) ,
                 np.zeros(0, dtype=np.int64) , np.zeros(len(elemIndices), dtype=np.int64) )

    pos   = np.concatenate(chunkPos)
    sub   = np.concatenate(chunkSub)
    types = np.concatenate(chunkType)
    sizes = np.concatenate(chunkSize)
    nodes = np.concatenate(chunkNodes)

    # Put the cells in element order. Each cell is a run of 'sizes' entries
    # in 'nodes'; gather the runs in the new order.

    oldStarts = np.concatenate(([0], np.cumsum(sizes)[:-1]))

    order = np.lexsort((sub, pos))

    sizes = sizes[order]
    types = types[order]

    cellOffsets = np.concatenate(([0], np.cumsum(sizes)))

    gather = np.repeat( oldStarts[order] - cellOffsets[:-1] , sizes ) + \
             np.arange( cellOffsets[-1] )

    cellsPerElem = np.bincount( pos , minlength=len(elemIndices) ).astype(np.int64)

    return types , cellOffsets , nodes[gather] , cellsPerElem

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

def writeGrid( grid , fileName : str , ascii : bool = False ) -> None:

    '''
    Write a ``vtkUnstructuredGrid`` to a VTU file.

    Args:
        grid: ``vtkUnstructuredGrid`` to write.
        fileName (str): Output file name, normally ending in ``.vtu``.
        ascii (bool, optional): If True, write human readable ASCII data.
            If False (default), write zlib compressed binary data, which is
            smaller and faster to read.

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

    # Write() returns 1 even when the file cannot be created; the error code
    # tells whether it succeeded.

    writer.Write()

    if writer.GetErrorCode() != 0:
        reason = vtk.vtkErrorCode.GetStringFromErrorCode( writer.GetErrorCode() )
        raise RuntimeError(f"writeGrid: could not write '{fileName}': {reason}.")
