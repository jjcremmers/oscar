"""A set of classes and functions to read and transform hdf5 files in the NDF
    file format.

  (c) Joris Remmers (2021-2024)

"""

import numpy as np

import vtk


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

def _addCell( grid , cellType : int , nodes ) -> int:

    '''
    Insert a single cell of the given VTK type and return 1.
    '''

    nodes = [int(n) for n in nodes]
    grid.InsertNextCell( cellType , len(nodes) , nodes )

    return 1

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

def insertElement( grid , elemNodes : list , rank : int ,
                   family : int , strict : bool = False ) -> int:

    '''
    Insert the VTK cell(s) that represent one finite element.

    The element is mapped on a VTK cell based on its family, the spatial
    dimension (rank) and the number of nodes. Higher order elements are
    represented by their corner nodes. An interface element is represented by
    two cells, one for each face.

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

    nNod = len(elemNodes)

    if family == 0:   # Continuum
        if rank == 2:
            if nNod == 3:
                return _addCell( grid , vtk.VTK_TRIANGLE , elemNodes )
            elif nNod == 4:
                return _addCell( grid , vtk.VTK_QUAD , elemNodes )
            elif nNod == 6:
                return _addCell( grid , vtk.VTK_TRIANGLE , elemNodes[0:6:2] )
            elif nNod == 8 or nNod == 9:
                return _addCell( grid , vtk.VTK_QUAD , elemNodes[0:8:2] )
            elif strict:
                raise NotImplementedError('Only 3, 4, 6, 8, 9 node continuum elements in 2D.')
            return 0
        elif rank == 3:
            if nNod == 4:
                return _addCell( grid , vtk.VTK_TETRA , elemNodes )
            elif nNod == 5:
                return _addCell( grid , vtk.VTK_PYRAMID , elemNodes )
            elif nNod == 6:
                return _addCell( grid , vtk.VTK_WEDGE , elemNodes )
            elif nNod == 8:
                return _addCell( grid , vtk.VTK_HEXAHEDRON , elemNodes )
            elif nNod == 16:
                corners = np.concatenate( ( elemNodes[0:8:2] , elemNodes[8:16:2] ) )
                return _addCell( grid , vtk.VTK_HEXAHEDRON , corners )
            elif strict:
                raise NotImplementedError('Only 4, 5, 6, 8 and 16 node continuum elements in 3D.')
            return 0
        else:
            raise NotImplementedError('Only 2D and 3D continuum elements.')
    elif family == 1:   # Interface: one cell per face
        if rank == 2:
            if nNod == 4:
                _addCell( grid , vtk.VTK_LINE , elemNodes[0:2] )
                _addCell( grid , vtk.VTK_LINE , elemNodes[2:] )
                return 2
            else:
                raise NotImplementedError('Only 4 node interface elements in 2D.')
        elif rank == 3:
            if nNod == 6:
                _addCell( grid , vtk.VTK_TRIANGLE , elemNodes[0:3] )
                _addCell( grid , vtk.VTK_TRIANGLE , elemNodes[3:] )
                return 2
            elif nNod == 8:
                _addCell( grid , vtk.VTK_QUAD , elemNodes[0:4] )
                _addCell( grid , vtk.VTK_QUAD , elemNodes[4:] )
                return 2
            else:
                raise NotImplementedError('Only 6 and 8 node interface elements in 3D.')
        else:
            raise NotImplementedError('Only 2D and 3D interface elements.')
    elif family == 2:   # Surface
        if rank == 2:
            if nNod == 2:
                return _addCell( grid , vtk.VTK_LINE , elemNodes )
            return 0
        elif rank == 3:
            if nNod == 3:
                return _addCell( grid , vtk.VTK_TRIANGLE , elemNodes )
            elif nNod == 4:
                return _addCell( grid , vtk.VTK_QUAD , elemNodes )
            else:
                raise NotImplementedError('Only 3 and 4 node surface elements in 3D.')
        return 0
    elif family == 3:   # Beam
        if nNod == 2:
            return _addCell( grid , vtk.VTK_LINE , elemNodes )
        elif nNod == 3:
            return _addCell( grid , vtk.VTK_LINE , [ elemNodes[0] , elemNodes[2] ] )
        else:
            raise NotImplementedError('Only 2 and 3 node beam elements.')
    elif family == 4:   # Shell
        if nNod == 3:
            return _addCell( grid , vtk.VTK_TRIANGLE , elemNodes )
        elif nNod == 4:
            return _addCell( grid , vtk.VTK_QUAD , elemNodes )
        else:
            raise NotImplementedError('Only 3 and 4 node shell elements.')

    return 0
