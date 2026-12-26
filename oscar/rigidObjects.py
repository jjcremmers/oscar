"""Read the rigid objects of a cycle and convert them to VTK surfaces.

Dawn writes the rigid objects of its contact models in the group
``cycle<n>/rigidObjects``. An object is stored as a type, a few points and its
radii; this module makes the surface that ParaView shows.

  (c) Joris Remmers (2026)

"""

import warnings

import numpy as np
import vtk

from .VTKutils import setGridCells, toVTKArray, toVTKIdArray

__all__ = [ "RIGID_TYPES" , "hasRigidObjects" , "readRigidObjects" , "rigidObjectsGrid" ]

#: Object types. The position in the list is the value of ``objectType`` in the
#: VTU files, which is the same as in the files of the VTKWriter of Dawn.
RIGID_TYPES = [ "plate" , "sphere" , "cylinder" , "cone" , "circle" , "line" ]

_SEGMENTS = 48        # number of cells along a full circle

_CELL_TYPES = { 2 : vtk.VTK_LINE , 3 : vtk.VTK_TRIANGLE , 4 : vtk.VTK_QUAD }

#-------------------------------------------------------------------------------
#  Reading
#-------------------------------------------------------------------------------

def hasRigidObjects( data ) -> bool:
    """True if the HDF5 group of a cycle holds one or more rigid objects."""

    return 'rigidObjects' in data and len( data['rigidObjects'] ) > 0

def readRigidObjects( data ) -> list:
    """Read the rigid objects from the HDF5 group of a cycle.

    Args:
        data: HDF5 group ``cycle<n>``.

    Returns:
        list[dict]: One dictionary per object, ordered by ``objectID``, with
            the keys ``objectID`` (int), ``type`` (str), ``coordinates``
            (array ``[nPoints, 3]``) and ``dimensions`` (array with the radii;
            empty for a plate and a line).
    """

    if not hasRigidObjects( data ):
        return []

    objects = []

    for group in data['rigidObjects'].values():
        dims = group['dimensions'][:] if 'dimensions' in group else np.zeros( 0 )

        objects.append( { "objectID"    : int( group['objectID'][()] ) ,
                          "type"        : _toText( group['type'][()] ) ,
                          "coordinates" : group['coordinates'][:] ,
                          "dimensions"  : dims } )

    return sorted( objects , key = lambda obj : obj["objectID"] )

def _toText( value ) -> str:
    """Text of a string dataset; Dawn stores an array of character codes."""

    if isinstance( value , str ):
        return value

    return bytes( value ).decode()

#-------------------------------------------------------------------------------
#  Surfaces
#-------------------------------------------------------------------------------

def _circle() -> tuple:
    """Cosine and sine of the points on a circle."""

    angle = 2.0 * np.pi * np.arange( _SEGMENTS ) / _SEGMENTS

    return np.cos( angle ) , np.sin( angle )

def _revolve( centres , radii , axis ) -> tuple:
    """Surface of revolution through rings with the given centres and radii.

    The rings are ordered along the unit vector ``axis``. A ring with radius
    zero is a single point. The normals of the cells point outwards.
    """

    # Unit vectors a and b perpendicular to the axis; a x b = axis.

    a  = np.eye( 3 )[ np.argmin( np.abs( axis ) ) ]
    a  = a - np.dot( a , axis ) * axis
    a /= np.linalg.norm( a )
    b  = np.cross( axis , a )

    cos, sin = _circle()
    circle   = np.outer( cos , a ) + np.outer( sin , b )

    points = []
    rings  = []
    count  = 0

    for centre, radius in zip( centres , radii ):
        ring = centre + radius * circle if radius > 0.0 else np.reshape( centre , (1,3) )
        points.append( ring )
        rings .append( range( count , count + len(ring) ) )
        count += len(ring)

    cells = []

    for low, high in zip( rings[:-1] , rings[1:] ):
        for i in range( _SEGMENTS ):
            j = ( i + 1 ) % _SEGMENTS
            if len(low) == 1:
                cells.append( [ low[0] , high[j] , high[i] ] )
            elif len(high) == 1:
                cells.append( [ low[i] , low[j] , high[0] ] )
            else:
                cells.append( [ low[i] , low[j] , high[j] , high[i] ] )

    return np.vstack( points ) , cells

def _tube( ends , r1 : float , r2 : float ) -> tuple:
    """Closed surface of a (truncated) cone between two points."""

    centres = [ ends[0] , ends[1] ]
    radii   = [ r1 , r2 ]

    if r1 > 0.0:
        centres.insert( 0 , ends[0] )
        radii  .insert( 0 , 0.0 )
    if r2 > 0.0:
        centres.append( ends[1] )
        radii  .append( 0.0 )

    axis = ends[1] - ends[0]

    return _revolve( centres , radii , axis / np.linalg.norm( axis ) )

def _surface( obj : dict ) -> tuple:
    """Points ``[n, 3]`` and cells (lists of point indices) of an object."""

    kind = obj["type"]
    x    = np.asarray( obj["coordinates"] , dtype=np.float64 )
    dims = obj["dimensions"]

    if kind == "plate":
        return x , [ [ 0 , 1 , 2 , 3 ] ]

    if kind == "line":
        return x , [ [ 0 , 1 ] ]

    if kind == "cylinder":
        return _tube( x , dims[0] , dims[0] )

    if kind == "cone":
        return _tube( x , dims[0] , dims[1] )

    if kind == "sphere":
        axis   = np.array( [ 0.0 , 0.0 , 1.0 ] )
        angle  = np.linspace( 0.0 , np.pi , _SEGMENTS // 2 + 1 )
        radii  = dims[0] * np.sin( angle )
        radii[[0,-1]] = 0.0
        return _revolve( x[0] - dims[0] * np.outer( np.cos( angle ) , axis ) , radii , axis )

    # A circle is an object of a 2D model, in the x-y plane.

    cos, sin = _circle()
    points   = x[0] + dims[0] * np.column_stack( ( cos , sin , np.zeros( _SEGMENTS ) ) )

    return points , [ [ i , ( i + 1 ) % _SEGMENTS ] for i in range( _SEGMENTS ) ]

#-------------------------------------------------------------------------------
#  Grid
#-------------------------------------------------------------------------------

def rigidObjectsGrid( objects : list ):
    """Build a VTK grid with the surfaces of rigid objects.

    The points are in the current position of the objects. The point array
    ``displacements`` is zero, so that the *Warp By Vector* filter in ParaView
    can be used on the mesh and the objects together. The cell arrays are
    ``objectID`` and ``objectType``, the position in :data:`RIGID_TYPES`.

    Args:
        objects (list[dict]): Objects as returned by :func:`readRigidObjects`.
            Objects of an unknown type are skipped with a warning.

    Returns:
        vtkUnstructuredGrid: The grid.
    """

    points = [ np.zeros( ( 0 , 3 ) ) ]
    cells  = []
    ids    = []
    types  = []
    count  = 0

    for obj in objects:
        if obj["type"] not in RIGID_TYPES:
            warnings.warn(f"Skipped rigid object {obj['objectID']} of unknown "
                          f"type '{obj['type']}'.")
            continue

        x, objCells = _surface( obj )

        points.append( x )
        cells += [ [ count + p for p in cell ] for cell in objCells ]
        ids   += [ obj["objectID"] ] * len( objCells )
        types += [ RIGID_TYPES.index( obj["type"] ) ] * len( objCells )
        count += len( x )

    points = np.vstack( points )
    sizes  = [ len(cell) for cell in cells ]

    grid = vtk.vtkUnstructuredGrid()

    vtkPoints = vtk.vtkPoints()
    vtkPoints.SetData( toVTKArray( "Points" , points ) )
    grid.SetPoints( vtkPoints )

    setGridCells( grid , [ _CELL_TYPES[n] for n in sizes ] ,
                  np.concatenate( ( [0] , np.cumsum( sizes , dtype=np.int64 ) ) ) ,
                  np.array( [ p for cell in cells for p in cell ] , dtype=np.int64 ) )

    grid.GetPointData().AddArray( toVTKArray( "displacements" , np.zeros_like( points ) ) )
    grid.GetCellData().AddArray( toVTKIdArray( "objectID" , ids ) )
    grid.GetCellData().AddArray( toVTKIdArray( "objectType" , types ) )

    return grid
