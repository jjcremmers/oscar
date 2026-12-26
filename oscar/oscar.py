"""A set of classes and functions to read and transform hdf5 files in the NDF 
    file format.

  (c) Joris Remmers (2021-2023)
  
"""

import h5py
import os
import shutil
import vtk
import numpy as np
    
from .VTKutils import insertElement, assembleGrid, writeGrid
from .rigidObjects import hasRigidObjects, readRigidObjects, rigidObjectsGrid

familyNames = ["continuum", "interface", "surface", "beam", "shell"]

def apply_rainbow_color_map(mapper):
    """Apply a rainbow color map to a VTK mapper.
    
    Creates and applies a rainbow-style lookup table that maps scalar values
    from blue to red (hue range 0.0 to 0.8).
    
    Args:
        mapper: VTK mapper object to which the color map will be applied.
        
    Returns:
        None
        
    Examples:
        >>> mapper = vtk.vtkDataSetMapper()
        >>> mapper.SetInputData(grid)
        >>> apply_rainbow_color_map(mapper)
    """
    rng = mapper.GetScalarRange()

    lookup_table = vtk.vtkLookupTable()
    lookup_table.SetNumberOfTableValues(256)
    lookup_table.Build()
    lookup_table.SetTableRange(rng[0],rng[1])  # Set the range of data values
    lookup_table.SetHueRange(0.0, 0.8)  # Map color hue from blue to red
    mapper.SetLookupTable(lookup_table)
 
#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
   
def versionCheck( f ):
    """Check if the file is a valid oscar HDF5 file.
    
    Verifies that the file format is 'RNDF' and the version is at least 1.0.
    
    Args:
        f: HDF5 file object to check.
        
    Returns:
        None
        
    Raises:
        RuntimeError: If the file format is not 'RNDF' or version is less than 1.0.
        
    Examples:
        >>> import h5py
        >>> f = h5py.File('simulation.h5', 'r')
        >>> versionCheck(f)
    """
  
    if f.attrs['fileFormat'] != 'RNDF':
        print("Error")
        raise RuntimeError
  
    if f.attrs['version'] < 1.0:
        print("Error2")
        raise RuntimeError
    
#-------------------------------------------------------------------------------
#  convertToVTU
#-------------------------------------------------------------------------------

def convertToVTU( fileName , cycles = -1 , elemGroup : str = 'all' ):
    """Convert an oscar HDF5 file to VTU format.
    
    Converts the specified oscar .h5 file to VTU (VTK Unstructured Grid) format.
    The VTU files are written to disk with the pattern fileName_t<cycle>.vtu and
    a PVD file is created for visualization.
    
    Args:
        fileName (str): The name of the h5 file (with or without .h5 extension).
        cycles (int or list, optional): List or integer of cycle numbers to convert.
            If -1 (default), all cycles are converted.
        elemGroup (str, optional): Name of the element group to export. If 'all'
            (default), all elements are exported. The VTU output always contains
            the full node set; this option only filters the exported cells.
                     
    Returns:
        None
        
    Examples:
        >>> # Convert all cycles
        >>> convertToVTU('simulation.h5')
        
        >>> # Convert specific cycles
        >>> convertToVTU('simulation.h5', cycles=[1, 5, 10])

        >>> # Convert only elements in a specific group
        >>> convertToVTU('simulation.h5', elemGroup='boundary')
        
        >>> # Convert single cycle
        >>> convertToVTU('simulation', cycles=3)
    """
    
    oscarFile = oscar( fileName )

    oscarFile.saveAsVTU(cycles=cycles, elemGroup=elemGroup)
  
#-------------------------------------------------------------------------------
#  convertToDat
#-------------------------------------------------------------------------------

def convertToDat( fileName , cycles = -1 ):
    """Convert an oscar HDF5 file to Dawn DAT format.
    
    Converts the specified oscar .h5 file to Dawn DAT format.

    Args:
        fileName (str): The name of the h5 file (with or without .h5 extension).
        cycles (int or list, optional): Cycle number(s) to convert.
            If -1 (default), the undeformed mesh is written to <prefix>.dat.
            If an integer, the deformed mesh of that cycle is written to
            <prefix>.dat. If a list, one file <prefix>_t<cycle>.dat is
            written per cycle.

    Returns:
        None

    Examples:
        >>> # Write the undeformed mesh
        >>> convertToDat('simulation.h5')

        >>> # Write the deformed mesh of cycle 10
        >>> convertToDat('simulation.h5', cycles=10)

        >>> # Write specific cycles to separate files
        >>> convertToDat('simulation', cycles=[1, 10, 20])
    """

    oscarFile = oscar( fileName )

    if isinstance( cycles , (int, np.integer) ):
        oscarFile.saveAsDat( cycle = int(cycles) )
    else:
        for iCyc in cycles:
            oscarFile.saveAsDat( fileName = oscarFile.prefix + "_t" + str(iCyc) + ".dat",
                                 cycle    = int(iCyc) )
  
#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
    
def writePVD( prefix , cycles , nProc = 1 , extension : str = "vtu" , rigidCycles = () ):
    """Write a ParaView Data (PVD) file for a collection of VTU files.
    
    Creates a PVD file that references multiple VTU files for time series
    visualization in ParaView. Supports both serial and parallel (multi-processor)
    data files.
    
    Args:
        prefix (str): Prefix for the PVD filename and referenced VTU files.
        cycles (list): List of cycle (timestep) numbers to include.
        nProc (int, optional): Number of processors. If > 1, includes files from
            multiple processors, each as its own part. Default is 1.
        extension (str, optional): Extension of the referenced files, 'vtu'
            (default) or 'pvtu'.
        rigidCycles (list, optional): Cycles that also have a file with rigid
            objects, <prefix>_rigid_t<cycle>.vtu, which is added as the last part.
            
    Returns:
        None
        
    Raises:
        RuntimeError: If nProc < 1.
        
    Examples:
        >>> # Serial simulation
        >>> writePVD('results', [1, 2, 3, 4, 5])
        
        >>> # Parallel simulation with 4 processors
        >>> writePVD('parallel_results', [1, 2, 3], nProc=4)
    """
    
    if nProc < 1:
        print("writePVD: number of processros should by 1 or more.")
        raise RuntimeError    
    
    # The VTU files are written next to the PVD file. ParaView resolves the
    # file names relative to the PVD file, so only the base names are stored.

    base = os.path.basename( prefix )

    with open(prefix+".pvd", 'w') as pvdfile:

        pvdfile.write("<VTKFile byte_order='LittleEndian' ")
        pvdfile.write("type='Collection' version='0.1'>\n")
        pvdfile.write("  <Collection>\n")
      
        for iCyc in cycles:
            if nProc == 1:
                pvdfile.write("    <DataSet file='"+PVDfileName( base , iCyc , extension=extension )+"' ")
                pvdfile.write("groups='' part='0' timestep='"+str(iCyc)+"'/>\n")
            else:
                for iProc in range(nProc):
                    pvdfile.write("    <DataSet file='" + 
                                    PVDfileName( base , iCyc , iProc , extension )+"' ")
                    pvdfile.write("groups='' part='"+str(iProc)+"' timestep='"+str(iCyc)+"'/>\n")

            if iCyc in rigidCycles:
                pvdfile.write("    <DataSet file='"+PVDfileName( base+"_rigid" , iCyc )+"' ")
                pvdfile.write("groups='' part='"+str(nProc)+"' timestep='"+str(iCyc)+"'/>\n")
                     
        pvdfile.write("  </Collection>\n")
        pvdfile.write("</VTKFile>\n")
    
    
#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------


def PVDfileName( prefix : str , iCyc :int , iProc : int = -1 , extension : str = "vtu" ) -> str:
    """Generate a VTU filename for use in PVD files.
    
    Creates a standardized filename for VTU files based on prefix, cycle number,
    and optionally processor number.
    
    Args:
        prefix (str): Filename prefix.
        iCyc (int): Cycle (timestep) number.
        iProc (int, optional): Processor number. If -1 (default), creates a
            serial filename. Otherwise creates a parallel filename.
        extension (str, optional): File extension, 'vtu' (default) or 'pvtu'.
            
    Returns:
        str: Formatted VTU filename.
        
    Examples:
        >>> # Serial filename
        >>> PVDfileName('simulation', 5)
        'simulation_t5.vtu'
        
        >>> # Parallel filename for processor 2
        >>> PVDfileName('simulation', 5, iProc=2)
        'simulation_p2_t5.vtu'
    """
    
    if iProc == -1:
        return prefix + "_t" + str(iCyc) + "." + extension
    else:
        return prefix + "_p" + str(iProc) + "_t" + str(iCyc) + "." + extension
            
            
#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------


def _selectsAll( index ) -> bool:
    """True if an index argument is the integer -1, meaning 'all'.

    Lists and arrays of indices are never 'all', also when they hold -1.
    """

    return isinstance( index , (int, np.integer) ) and index == -1

def familySummary( families , cellsPerElem ):
    """Count the exported elements per family and the skipped elements.

    Args:
        families (array): Family ID of each element.
        cellsPerElem (array): Number of VTK cells created for each element.

    Returns:
        tuple: ``(elemCount, nSkipped)``.
    """

    families  = np.asarray( families )
    exported  = np.asarray( cellsPerElem ) > 0
    elemCount = [ int( np.sum( exported & ( families == f ) ) )
                  for f in range(len(familyNames)) ]

    return elemCount , int( np.sum( ~exported ) )

def printSummary( elemCount , nSkipped ) -> None:
    """Print the element counts returned by :func:`familySummary`."""

    for ec,name in zip(elemCount,familyNames):
        if ec > 0:
            print(f"Stored {ec:d} {name:s} elements")

    if nSkipped > 0:
        print(f"Skipped {nSkipped:d} elements without a VTK representation")

#-------------------------------------------------------------------------------
#  Text output helpers for saveAsDat
#-------------------------------------------------------------------------------

def _formatRows( fmt : str , rows ) -> str:
    """Format the rows of a 2D array with one format string per row, in one
    string operation."""
    rows = np.asarray( rows )
    if rows.size == 0:
        return ""
    return ( fmt * len( rows ) ) % tuple( rows.ravel().tolist() )


def _formatElements( head : str , connectivity , offsets , elemIndices ) -> str:
    """One line per element: ``head % number`` followed by its nodes.

    Elements are numbered 0, 1, ... in the order of elemIndices. Runs of
    elements with the same number of nodes are formatted together.
    """
    elemIndices = np.asarray( elemIndices , dtype=np.int64 )
    if len( elemIndices ) == 0:
        return ""
    starts = offsets[elemIndices]
    nNods  = offsets[elemIndices + 1] - starts
    breaks = np.flatnonzero( np.diff( nNods ) ) + 1
    bounds = np.concatenate( ( [0] , breaks , [len( elemIndices )] ) )
    parts  = []
    for a, b in zip( bounds[:-1] , bounds[1:] ):
        n     = int( nNods[a] )
        nodes = connectivity[ starts[a:b,None] + np.arange( n )[None,:] ]
        rows  = np.hstack( ( np.arange( a , b )[:,None] , nodes ) )
        parts.append( _formatRows( head + "  %d" * n + " ;\n" , rows ) )
    return "".join( parts )


def _formatGroup( members ) -> str:
    """Group members as `` %d``, with a line break after every tenth."""
    members = np.asarray( members , dtype=np.int64 ).ravel().tolist()
    full    = len( members ) // 10 * 10
    return ( ( " %d" * 10 + "\n" ) * ( full // 10 ) % tuple( members[:full] ) +
             " %d" * ( len( members ) - full ) % tuple( members[full:] ) )


#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------


class oscar():

    '''
    A class to read and access data in the HDF file format. sdd
            
    Args: 
        
        fileName(str): filename May be with or without the extension .h5
        verbose(bool): verbose flag.            
    '''  

    def __init__( self , fileName : str , verbose : bool = False ):
        """Initialize an oscar object for reading HDF5 NDF files.
        
        Opens the specified HDF5 file and initializes data structures for
        accessing mesh, nodes, elements, and simulation results.
        
        Args:
            fileName (str): Path to the HDF5 file (with or without .h5 extension).
            verbose (bool, optional): If True, prints informational messages.
                Default is False.
                
        Raises:
            RuntimeError: If the file version is less than 1.0.
            
        Examples:
            >>> # Open a file silently
            >>> oscarFile = oscar('simulation.h5')
            
            >>> # Open with verbose output
            >>> oscarFile = oscar('simulation', verbose=True)
        """
            
        if not fileName.endswith('.h5'):
            fileName += '.h5'
      
        tempPrefix = fileName.split('.h5')[0]
        self.prefix = tempPrefix.split('/')[-1]

        self.fileDir = fileName.split(self.prefix)[0]
      
        self.f = h5py.File( fileName, 'r')
    
        self.verbose = verbose
    
        if 'cycleCount' in self.f.attrs.keys():  
            if self.verbose:
                print("Single file with %d datasets (cycles)"
                       %self.f.attrs['cycleCount'] )
            self.cycle = -1
            self.data = self.f["cycle1"]      
        else:
            self.cycle = 1
            self.data = self.f["cycle1"]
      
        if 'version' in self.f.attrs.keys():
            if self.f.attrs['version'] < 1.0:
                print("Error2")
                raise RuntimeError  
      
        self.cycleCount = self.f.attrs['cycleCount']   
        
        if 'elements' in self.f.keys():
            self.connectivity = self.f['elements']['connectivity'][:]
            self.offsets      = self.f['elements']['offsets'][:]

            if 'familyIDs' in self.f['elements'].keys():
                self.familyIDs = self.f['elements']['familyIDs'][:]
            else:
                self.familyIDs = np.zeros(len(self.offsets), dtype=int)
                                
        if 'nodes' in self.f.keys():
            self.coordinates  = self.f['nodes']['coordinates']

        # Start at cycle 1, which also loads a mesh that is stored per cycle.
        self.setCycle( 1 )

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

    def close( self ) -> None:
        """Close the HDF5 file.

        Examples:
            >>> with oscar('simulation.h5') as oscarFile:
            ...     oscarFile.saveAsVTU()
        """

        self.f.close()

    def __enter__( self ):
        return self

    def __exit__( self , *args ):
        self.close()

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
      
    def __str__( self ) -> str:
        """Return a string representation of the oscar object.
        
        Provides a summary of the file contents, specifically the number
        of datasets (cycles) in the file.
        
        Returns:
            str: Description of the file contents.
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> print(oscarFile)
            Single file with 10 datasets (cycles).
        """
   
        if 'cycleCount' in self.f.attrs.keys():  
            return "Single file with %d datasets (cycles)." %self.f.attrs['cycleCount']
      
#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
      
    def setCycle( self , iCyc : int ):
        """Set the active cycle for data access.
        
        Changes the active cycle (timestep) from which data will be read.
        Updates internal data structures to point to the specified cycle.
        
        Args:
            iCyc (int): Cycle ID number to activate.
            
        Returns:
            None
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> oscarFile.setCycle(5)
            >>> # Now all data access is from cycle 5
        """
    
        self.cycle = iCyc
        self.data = self.f["cycle"+str(self.cycle)]
        
        if 'elements' in self.data.keys():
            self.connectivity = self.data['elements']['connectivity'][:]
            self.offsets      = self.data['elements']['offsets'][:]

            if 'familyIDs' in self.data['elements'].keys():
                self.familyIDs = self.data['elements']['familyIDs'][:]
            else:
                self.familyIDs = np.zeros(len(self.offsets), dtype=int)
                                    
        if 'nodes' in self.data.keys():
            self.coordinates  = self.data['nodes']['coordinates']                  

        if self.verbose:
            print("opened cycle %d." %self.cycle)
    
#-------------------------------------------------------------------------------
#  getCoords
#-------------------------------------------------------------------------------
    
    def getCoords( self , nodeID : int = -1 ):
        """Get the coordinates of specified node(s).
        
        Retrieves spatial coordinates for one or more nodes.
        
        Args:
            nodeID (int or list, optional): Node ID(s) according to internal numbering.
                If -1 (default), returns coordinates of all nodes.
                
        Returns:
            numpy.ndarray: Node coordinates. Shape is (n_nodes, n_dimensions) for
                multiple nodes or (n_dimensions,) for a single node.
                
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> # Get all coordinates
            >>> all_coords = oscarFile.getCoords()
            >>> # Get single node coordinates
            >>> node_coord = oscarFile.getCoords(5)
            >>> # Get multiple nodes
            >>> nodes_coord = oscarFile.getCoords([0, 5, 10])
        """
      
        if _selectsAll( nodeID ):
            return self.coordinates[:]
        else:
            return self.coordinates[nodeID]

#-------------------------------------------------------------------------------
#  getCoords3
#-------------------------------------------------------------------------------
      
    def getCoords3( self ):
        """Get node coordinates in 3D format.
        
        Returns the coordinates always in 3D format, padding with zeros if
        the problem is 2D (rank equals 2).
        
        Args:
            None
            
        Returns:
            numpy.ndarray: Node coordinates with shape (n_nodes, 3).
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> # For 2D problems, z-coordinate will be padded with zeros
            >>> coords_3d = oscarFile.getCoords3()
            >>> print(coords_3d.shape)  # (n_nodes, 3)
        """
              
        if self.coordinates.shape[1] == 2:
            data = np.zeros(shape=(self.coordinates.shape[0],3))
            data[:,:2] = self.coordinates
            return data
        else:
            return self.coordinates[:]

#-------------------------------------------------------------------------------
#  getCycle
#-------------------------------------------------------------------------------
      
    def getCycle( self ) -> int:
        """Get the current active cycle number.
        
        Returns:
            int: The currently active cycle ID.
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> oscarFile.setCycle(3)
            >>> current = oscarFile.getCycle()
            >>> print(current)  # 3
        """
    
        return self.cycle  
      
#-------------------------------------------------------------------------------
#  getElemNodes
#-------------------------------------------------------------------------------
      
    def getElemNodes( self , elemID : int ) -> list:
        """Get the node connectivity for a specified element.
        
        Args:
            elemID (int): Element ID number.
            
        Returns:
            list: List of node IDs that form the element.
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> nodes = oscarFile.getElemNodes(10)
            >>> print(nodes)  # [23, 45, 67, 89] for a quad element
        """
   
        if elemID == 0:
            start = 0
        else:
            start = self.offsets[elemID - 1]

        end = self.offsets[elemID]

        return self.connectivity[start:end]           

#-------------------------------------------------------------------------------
#  getElemNodeCount
#-------------------------------------------------------------------------------

    def getElemNodeCount( self , elemID : int ) -> int:
        """Get the number of nodes in a specified element.
        
        Args:
            elemID (int): Element ID number.
            
        Returns:
            int: Number of nodes in the element.
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> n_nodes = oscarFile.getElemNodeCount(10)
            >>> print(n_nodes)  # 4 for quad, 8 for hex, etc.
        """
    
        if elemID == 0:
            return self.offsets[0]
        
        return self.offsets[elemID] - self.offsets[elemID - 1]

#-------------------------------------------------------------------------------
#  getElemGroupNames
#-------------------------------------------------------------------------------
    
    def getElemGroupNames( self ) -> list:
        """Get the names of all element groups in the dataset.
        
        Returns:
            list: List of element group names as strings.
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> groups = oscarFile.getElemGroupNames()
            >>> print(groups)  # ['domain', 'boundary', 'interface']
        """
        
        if 'elementGroups' in self.data.keys():    
            return list(self.data['elementGroups'].keys())
        elif 'elementGroups' in self.f.keys():
            return list(self.f['elementGroups'].keys())
        else:
            return []

#-------------------------------------------------------------------------------
#  getElemGroup
#-------------------------------------------------------------------------------
    
    def getElemGroup( self , name : str = "all" ):
        """Get the elements that belong to an element group.
        
        Args:
            name (str, optional): Name of the element group. If "all" (default),
                returns all elements.
                
        Returns:
            numpy.ndarray: 0-based indices of the elements in the group. An
                empty list if the requested group does not exist.
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> # Get all elements
            >>> all_elems = oscarFile.getElemGroup()
            >>> # Get specific group
            >>> boundary_elems = oscarFile.getElemGroup('boundary')
            >>> # Missing groups return an empty list
            >>> missing = oscarFile.getElemGroup('does-not-exist')
            >>> print(missing)
            []
        """

        if name == "all":
            return np.arange( self.elemCount("all") )

        if 'elementGroups' in self.data.keys() and name in self.data['elementGroups'].keys():
            return self.data['elementGroups'][name][:]

        if 'elementGroups' in self.f.keys() and name in self.f['elementGroups'].keys():
            return self.f['elementGroups'][name][:]

        return []
    

#-------------------------------------------------------------------------------
#  elemCount
#-------------------------------------------------------------------------------
            
    def elemCount( self , elemGroup : str = "all" ) -> int:
        """Get the number of elements in the dataset or a specific group.
        
        Args:
            elemGroup (str, optional): Name of an element group. If "all" (default),
                returns the total number of elements in the dataset.
                
        Returns:
            int: Number of elements in the dataset or group.
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> total = oscarFile.elemCount()
            >>> print(f"Total elements: {total}")
            >>> boundary_count = oscarFile.elemCount('boundary')
        """
    
        if elemGroup == 'all':
            return len(self.offsets)
        else:
            return len(self.getElemGroup(elemGroup))

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
      
    def getElemIndex( self , elemID ):
        """Get the internal index for a specified element ID.
        
        Converts an element ID to its internal storage index in the HDF5 file.
        
        Args:
            elemID (int or list): Element ID or list of element IDs.
            
        Returns:
            int or numpy.ndarray: Index of the element, or an array of
                indices for a list of IDs.

        Raises:
            ValueError: If an ID is not in the file.
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> index = oscarFile.getElemIndex(100)
            >>> print(index)  # Internal index for element 100
        """
    
        if 'elements' in self.f.keys():    
            grp = self.f['elements']
        else:
            grp = self.data['elements']
            
        return self._lookup( grp['elementIDs'] , elemID , "element" )

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

    def getElemIDs( self ) -> list[int]:
        """Get all element IDs in the dataset.
        
        Returns:
            list[int]: Array of all element IDs.
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> elem_ids = oscarFile.getElemIDs()
            >>> print(f"First 5 elements: {elem_ids[:5]}")
        """
 
        if 'elements' in self.f.keys():        
            grp = self.f['elements']
        else:
            grp = self.data['elements']
                        
        return grp['elementIDs'][:]

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

    def nodeCount( self , nodeGroup : str = 'all' ) -> int:
        """Get the number of nodes in the dataset or a specific group.
        
        Args:
            nodeGroup (str, optional): Node group name. If 'all' (default),
                returns the total number of nodes in the dataset.
                
        Returns:
            int: Number of nodes in the dataset or group.
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> total_nodes = oscarFile.nodeCount()
            >>> print(f"Total nodes: {total_nodes}")
            >>> fixed_nodes = oscarFile.nodeCount('fixed')
        """
    
        if nodeGroup == 'all':
            return self.coordinates.shape[0]
        else:
            return len(self.getNodeGroup(nodeGroup))
            
#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
      
#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
      
    def getNodeIndex( self , nodeID ):
        """Get the internal index for a specified node ID.
        
        Converts a node ID to its internal storage index in the HDF5 file.
        
        Args:
            nodeID (int or list): The node ID. Can be an integer or a list.
            
        Returns:
            int or numpy.ndarray: Index of the node, or an array of indices
                for a list of IDs.

        Raises:
            ValueError: If an ID is not in the file.
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> index = oscarFile.getNodeIndex(250)
            >>> print(index)  # Internal index for node 250
        """

        if 'nodes' in self.f.keys():                           
            grp = self.f['nodes']
        else:
            grp = self.data['nodes'] 
                                   
        return self._lookup( grp['nodeIDs'] , nodeID , "node" )

    def _lookup( self , dataset , ids , kind : str ):
        """Positions of one or more IDs in an ID dataset.

        A sorted copy of the dataset is kept per kind ('node' or 'element')
        until a dataset of another cycle is searched, so that repeated
        lookups do not read the dataset again.

        Raises:
            ValueError: If an ID is not in the dataset.
        """
        if not hasattr( self , "_lookupCache" ):
            self._lookupCache = {}
        name, sortedIDs, order = self._lookupCache.get( kind , ( None , None , None ) )
        if name != dataset.name:
            values = dataset[:]
            order  = np.argsort( values , kind="stable" )
            sortedIDs = values[order]
            self._lookupCache[kind] = ( dataset.name , sortedIDs , order )
        query = np.asarray( ids )
        pos   = np.minimum( np.searchsorted( sortedIDs , query ) , max( len( sortedIDs ) - 1 , 0 ) )
        found = len( sortedIDs ) > 0 and np.all( sortedIDs[pos] == query )
        if not found:
            missing = np.ravel( query )[ ~np.isin( np.ravel( query ) , sortedIDs ) ]
            raise ValueError(f"{kind} ID {missing[0]} not found.")
        result = order[pos]
        return int( result ) if query.ndim == 0 else result

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
    
    def getNodeIDs( self ) -> list[int]:
        """Get all node IDs in the dataset.
        
        Returns:
            list[int]: Array of all node IDs.
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> node_ids = oscarFile.getNodeIDs()
            >>> print(f"First 10 nodes: {node_ids[:10]}")
        """

        if 'nodes' in self.f.keys():                           
            grp = self.f['nodes']                
        else:
            grp = self.data['nodes']
            
        return grp['nodeIDs'][:]

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
      
    def getNodeGroupNames( self ) -> list[str]:
        """Get the names of all node groups in the dataset.
        
        Returns:
            list[str]: List of node group names.
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> groups = oscarFile.getNodeGroupNames()
            >>> print(groups)  # ['fixed', 'loaded', 'free']
        """
    
        grp = self._nodeGroups()

        return [] if grp is None else list(grp.keys())

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
    
    def getNodeGroup( self , name : str ) -> list[int]:
        """Get node IDs belonging to a specified node group.
        
        Args:
            name (str): Name of the node group.
            
        Returns:
            list[int]: Array of node IDs in the group.
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> fixed_nodes = oscarFile.getNodeGroup('fixed')
            >>> print(f"Fixed nodes: {fixed_nodes}")
        """

        grp = self._nodeGroups()

        if grp is None:
            raise KeyError(f"No node groups in this file (asked for '{name}').")
            
        return grp[name][:]

    def _nodeGroups( self ):
        """Return the nodeGroups HDF5 group of the active cycle, the file
        level one, or None."""

        if 'nodeGroups' in self.data.keys():
            return self.data['nodeGroups']
        if 'nodeGroups' in self.f.keys():
            return self.f['nodeGroups']
        return None

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
                         
    def rank( self ) -> int:
        """Get the spatial dimension of the problem.
        
        Returns:
            int: Number of spatial dimensions (2 for 2D, 3 for 3D).
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> dim = oscarFile.rank()
            >>> print(f"Problem dimension: {dim}D")
        """
  
        return self.coordinates.shape[1]    

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

    def nodeDataSets( self ) -> list[str]:
        """Get the names of all available node data fields.
        
        Returns:
            list[str]: List of node data field names (e.g., 'displacements', 'S22').
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> oscarFile.setCycle(5)
            >>> datasets = oscarFile.nodeDataSets()
            >>> print(datasets)  # ['displacements', 'S11', 'S22', 'S12']
        """
    
        grp = self.data['nodeData']
        return list(grp.keys())
    
#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
    
    def elemDataSets( self ) -> list[str]:
        """Get the names of all available element data fields.
        
        Returns:
            list[str]: List of element data field names, or empty list if none exist.
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> oscarFile.setCycle(3)
            >>> datasets = oscarFile.elemDataSets()
            >>> print(datasets)  # ['stress', 'strain', 'damage']
        """
    
        if 'elementData' in self.data.keys():
            grp = self.data['elementData']
            return list(grp.keys())
        else:
            return []

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
      
    def getDisplacements( self , nodeID : int ):
        """Get displacement values for specified node(s).
        
        Convenience method that calls getNodeData with label='displacements'.
        
        Args:
            nodeID (int or list): Node number(s). Can be an integer, list, or -1
                for all nodes.
                
        Returns:
            numpy.ndarray: Displacement values.
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> oscarFile.setCycle(10)
            >>> # Get all displacements
            >>> all_disp = oscarFile.getDisplacements(-1)
            >>> # Get single node displacement
            >>> node_disp = oscarFile.getDisplacements(5)
            >>> print(node_disp)  # [0.001, -0.002]
        """       
    
        return self.getNodeData( 'displacements' , nodeID )

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
    
    def getNodeData( self , label : str , nodeID : int =-1 ) ->list:
        """Get data values for specified node(s) from a named dataset.
        
        Args:
            label (str): Name of the node dataset (e.g., 'displacements', 'S22').
            nodeID (int or list, optional): Node number(s). Can be an integer,
                list, or -1 (default) for all nodes.
                
        Returns:
            numpy.ndarray: Data values. For scalar data, shape is (n_nodes,) or scalar.
                For vector data, shape is (n_nodes, n_components) or (n_components,).
                
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> oscarFile.setCycle(5)
            >>> # Get stress S22 for all nodes
            >>> stress = oscarFile.getNodeData('S22')
            >>> # Get displacement for specific nodes
            >>> disp = oscarFile.getNodeData('displacements', [0, 10, 20])
        """
    
        grp  = self.data['nodeData']
        dset = grp[label]
    
        if _selectsAll( nodeID ):
          return dset
        else:
            if dset.ndim == 1:
                return dset[nodeID]
            else:
                return dset[nodeID,:]
         
#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------      

    def getElemData( self , label : str , elemID : int=-1 ) -> list:
        """Get data values for specified element(s) from a named dataset.
        
        Args:
            label (str): Name of the element dataset.
            elemID (int or list, optional): Element number(s). Can be an integer,
                list, or -1 (default) for all elements.
                
        Returns:
            numpy.ndarray: Data values. For scalar data, shape is (n_elements,) or scalar.
                For vector data, shape is (n_elements, n_components) or (n_components,).
                
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> oscarFile.setCycle(3)
            >>> # Get strain for all elements
            >>> strain = oscarFile.getElemData('strain')
            >>> # Get damage for specific element
            >>> damage = oscarFile.getElemData('damage', 25)
        """
    
        grp  = self.data['elementData']
        dset = grp[label]
    
        if _selectsAll( elemID ):
            return dset
        else:
            if dset.ndim == 1:
                return dset[elemID]
            else:
                return dset[elemID,:]   

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------      

    def getMacroFieldData( self , label :str ) -> list:
        """Get macroscopic field data for a specified label.
        
        Args:
            label (str): Name of the macrofield dataset.
            
        Returns:
            numpy.ndarray: Macrofield data values.
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> oscarFile.setCycle(5)
            >>> macro_stress = oscarFile.getMacroFieldData('stress')
            >>> print(macro_stress)
        """
    
        grp  = self.data['macrofield']
        return grp[label][:]
         
#-------------------------------------------------------------------------------
#  Rigid objects
#-------------------------------------------------------------------------------

    def getRigidObjects( self ) -> list:
        """Get the rigid objects of the active cycle.

        Returns:
            list[dict]: One dictionary per object, ordered by ``objectID``,
                with the keys ``objectID``, ``type``, ``coordinates`` and
                ``dimensions``. An empty list if the cycle has no objects.

        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> for obj in oscarFile.getRigidObjects():
            ...     print(obj['objectID'], obj['type'], obj['dimensions'])
            0 cylinder [0.095]
        """

        return readRigidObjects( self.data )

    def buildRigidGrid( self ):
        """Build a VTK grid with the surfaces of the rigid objects of the
        active cycle, in their current position.

        Returns:
            vtkUnstructuredGrid: The grid; it is empty if the cycle has no
                rigid objects.
        """

        return rigidObjectsGrid( self.getRigidObjects() )

    def _writeRigidObjects( self , prefix : str , ascii : bool ) -> bool:
        """Write <prefix>_rigid_t<cycle>.vtu for the active cycle.

        Returns:
            bool: False if the cycle has no rigid objects and no file is written.
        """

        if not hasRigidObjects( self.data ):
            return False

        writeGrid( self.buildRigidGrid() , PVDfileName( prefix+"_rigid" , self.cycle ) , ascii=ascii )

        return True

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
      
    def particleCount( self , particleGroup : str  = 'all' ) -> int:
        """Get the number of particles in the dataset or a specific group.
        
        Args:
            particleGroup (str, optional): Particle group name. If 'all' (default),
                returns the total number of particles.
                
        Returns:
            int: Number of particles in the dataset or group.
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> oscarFile.setCycle(10)
            >>> total_particles = oscarFile.particleCount()
            >>> active_particles = oscarFile.particleCount('active')
        """
    
        if particleGroup == 'all':
            grp = self.data['particles']
            return grp['position'].shape[0]
        else:
            grp = self.data['particleGroups']
            return len(grp[particleGroup])        

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
      
    def buildGrid( self , cycle : int = None , elemGroup : str = 'all' ):
        """Build a VTK unstructured grid of the mesh and data of one cycle.

        The grid contains all nodes and node data, and the cells and cell data
        of the elements in ``elemGroup``. It is built in memory and can be
        written with :func:`oscar.VTKutils.writeGrid` or used directly in VTK
        pipelines.

        Args:
            cycle (int, optional): Cycle to use. If None (default), the active
                cycle is used, or cycle 1 when no cycle has been activated.
            elemGroup (str, optional): Name of the element group to include.
                If 'all' (default), all elements are included.

        Returns:
            vtkUnstructuredGrid: The grid.

        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> grid = oscarFile.buildGrid(cycle=5)
            >>> print(grid.GetNumberOfCells())
        """

        if cycle is not None:
            self.setCycle( cycle )
        elif self.cycle < 1:
            self.setCycle( 1 )

        grid, _, _ = self._buildGrid( self.getElemGroup( elemGroup ) )

        return grid

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

    def _buildGrid( self , elemIDs ):
        """Build the grid of the active cycle for the given element indices.

        Returns:
            tuple: ``(grid, elemCount, nSkipped)``: the grid, the number of
                exported elements per family and the number of elements
                without a VTK representation.
        """

        elemIDs = np.asarray( elemIDs , dtype=np.int64 ).reshape(-1)

        nodeData = [ ( label , self._paddedNodeData( label ) )
                     for label in self.nodeDataSets() ]
        nodeData += list( self._extraNodeData().items() )

        elemData = [ ( label , np.asarray( self.getElemData( label ) , dtype=np.float64 )[elemIDs] )
                     for label in self.elemDataSets() ]
        elemData += list( self._extraElemData( elemIDs ).items() )

        grid, cellsPerElem = assembleGrid( self.getCoords3() , self.connectivity ,
                                           self.offsets , self.familyIDs , elemIDs ,
                                           self.rank() , nodeData , elemData )

        elemCount, nSkipped = familySummary( np.asarray( self.familyIDs )[elemIDs] ,
                                             cellsPerElem )

        return grid , elemCount , nSkipped

    def _paddedNodeData( self , label : str ):
        """Node data as float64; 2D displacements are padded to 3D vectors."""

        data = np.asarray( self.getNodeData( label ) , dtype=np.float64 )

        if label == "displacements" and data.ndim == 2 and data.shape[1] == 2:
            data = np.hstack( ( data , np.zeros( (data.shape[0],1) ) ) )

        return data

    def _extraNodeData( self ) -> dict:
        """Extra point arrays for VTU output; none for a single file."""
        return {}

    def _extraElemData( self , elemIDs ) -> dict:
        """Extra cell arrays for VTU output; none for a single file."""
        return {}

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
      
    def saveAsVTU( self , prefix : str = 'None' , cycles : int = -1 ,
                   elemGroup : str = 'all' , ascii : bool = False ,
                   pvd : bool = True ):
        """Export data to VTK Unstructured Grid (VTU) format.
        
        Creates VTU files for visualization in ParaView or other VTK-compatible
        software. Also generates a PVD file for time series visualization.
        The rigid objects of a cycle, if any, are written to
        <prefix>_rigid_t<cycle>.vtu, which is also listed in the PVD file.
        
        Args:
            prefix (str, optional): Prefix for output filenames. If 'None' (default),
                uses the prefix of the original HDF5 file.
            cycles (int or list, optional): Cycle number(s) to export. Can be an
                integer, list, or -1 (default) to export all cycles.
            elemGroup (str, optional): Name of the element group to export. If
                'all' (default), all elements are exported. All mesh nodes and
                node data are still written to the VTU file; only the elements
                are filtered.
            ascii (bool, optional): If True, write ASCII data. If False
                (default), write zlib compressed binary data.
            pvd (bool, optional): If True (default), also write <prefix>.pvd.
                
        Returns:
            list: Cycle numbers for which a VTU file was written. Cycles in
                which ``elemGroup`` has no elements are left out.
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> # Export all cycles
            >>> oscarFile.saveAsVTU()
            >>> # Export specific cycles with custom prefix
            >>> oscarFile.saveAsVTU(prefix='results', cycles=[1, 5, 10])

            >>> # Export only a single element group
            >>> oscarFile.saveAsVTU(prefix='boundary', elemGroup='boundary')
            >>> # Missing groups produce no VTU files for that cycle
            >>> oscarFile.saveAsVTU(prefix='missing', elemGroup='does-not-exist')
            >>> # Export single cycle as readable ASCII
            >>> oscarFile.saveAsVTU(cycles=3, ascii=True)
        """
    
        if prefix == 'None':
            prefix = self.prefix
    
        if isinstance( cycles , (int, np.integer) ):
            if cycles == -1:
                cycles = np.arange(1,self.cycleCount+1)
            else:
                cycles = [cycles]  

        plotCycles  = []
        rigidCycles = []
      
        for iCyc in cycles:
            self.setCycle( iCyc )

            elemIDs = self.getElemGroup( elemGroup )

            if len(elemIDs) == 0:
                continue

            plotCycles.append(iCyc)

            grid, elemCount, nSkipped = self._buildGrid( elemIDs )

            printSummary( elemCount , nSkipped )

            writeGrid( grid , prefix+'_t'+str(iCyc)+".vtu" , ascii=ascii )

            if self._writeRigidObjects( prefix , ascii ):
                rigidCycles.append(iCyc)

        if pvd:                                     
            writePVD( prefix , plotCycles , rigidCycles=rigidCycles )
        
        return [ int(c) for c in plotCycles ]

#-------------------------------------------------------------------------------
#  saveAsDat
#-------------------------------------------------------------------------------
    
    def saveAsDat( self , fileName : str = 'None' , cycle : int = -1 , output : str = "dawn") -> None:
        """Export data to Dawn DAT format.
        
        Creates a text-based DAT file containing mesh and simulation data.
        
        Args:
            fileName (str, optional): Output filename. If 'None' (default), uses
                the prefix of the HDF5 file. Extension .dat is added if not present.
            cycle (int, optional): Cycle number to export. If -1 (default),
                exports undeformed configuration from cycle 1.
            output (str, optional): Output format type. Either 'dawn' or 'pyfem'.
                Default is 'dawn'.
                
        Returns:
            None
            
        Examples:
            >>> oscarFile = oscar('simulation.h5')
            >>> # Export undeformed mesh
            >>> oscarFile.saveAsDat('mesh.dat')
            >>> # Export deformed configuration at cycle 10
            >>> oscarFile.saveAsDat('deformed.dat', cycle=10)
            >>> # Export in PyFEM format
            >>> oscarFile.saveAsDat('model.dat', cycle=5, output='pyfem')
        """
    
        if output not in ( 'dawn' , 'pyfem' ):
            raise ValueError(f"saveAsDat: unknown output format '{output}', "
                              "use 'dawn' or 'pyfem'.")

        if fileName == 'None':
            fileName = self.prefix + '.dat'

        deformed = True
        
        if cycle == -1:
            deformed = False
            cycle = 1
    
        self.setCycle( cycle )

        # Keep the stored precision, so that the sum is the same as before.
        coordinates = np.asarray( self.getCoords() )
        if deformed:
            coordinates = coordinates + np.asarray( self.getNodeData( "displacements" ) )

        connectivity = np.asarray( self.connectivity , dtype=np.int64 )
        offsets      = np.concatenate( ( [0] , np.asarray( self.offsets , dtype=np.int64 ) ) )

        with open( fileName , 'w' ) as datFile:

            datFile.write("<Nodes>\n")
            nodeIDs = np.arange( len( coordinates ) )[:,None]
            datFile.write( _formatRows( "  %d" + "  %e" * coordinates.shape[1] + " ;\n" ,
                                        np.hstack( ( nodeIDs , coordinates ) ) ) )
            datFile.write("</Nodes>\n\n")

            datFile.write("<Elements>\n\n")
            if output == 'dawn':
                datFile.write( _formatElements( "  %d" , connectivity , offsets ,
                                                np.arange( len( offsets ) - 1 ) ) )
            elif output == 'pyfem':
                datFile.write( _formatElements( "  %d all" , connectivity , offsets ,
                                                np.asarray( self.getElemGroup( 'all' ) ) ) )
            datFile.write("</Elements>\n")

            for grp in self.getNodeGroupNames():
                datFile.write("<NodeGroup name = '%s'>\n  {" %grp)
                datFile.write( _formatGroup( self.getNodeGroup( grp ) ) )
                datFile.write(" }\n</NodeGroup>\n\n")

            if output == 'dawn':
                for grp in self.getElemGroupNames():
                    datFile.write("<ElementGroup name = '%s'>\n  {" %grp)
                    datFile.write( _formatGroup( self.getElemGroup( grp ) ) )
                    datFile.write(" }\n</ElementGroup>\n\n")
  
#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
      
    def saveModes( self , prefix : str = 'None' ) -> None:
        """Export mode shapes to VTU format (not implemented).

        The storage of mode shapes in the HDF5 file is not specified yet, so
        this method cannot be used. It is kept as a placeholder for the API.

        Args:
            prefix (str, optional): Prefix for output filenames.

        Raises:
            NotImplementedError: Always.
        """

        raise NotImplementedError("saveModes is not implemented: the layout "
                                  "of mode shape data in the HDF5 file is not "
                                  "specified yet.")
