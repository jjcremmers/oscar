"""Regression tests for bugs fixed in the VTU and DAT converters.

Most tests use a small synthetic HDF5 file that combines features the sample
files lack: vector node fields other than displacements, element data,
interface elements and an element type without a VTK representation.
"""

import contextlib
import io
import os
import tempfile
import unittest

import h5py
import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy

from oscar.oscar import oscar, convertToVTU, convertToDat
from oscar.VTKutils import insertElement
from oscar.RVEutils import getFileName

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


@contextlib.contextmanager
def working_directory(path):
    """Temporarily change the working directory."""
    old = os.getcwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(old)


def read_vtu(path):
    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(path)
    reader.Update()
    return reader.GetOutput()


# Synthetic 2D model: two quads, one interface element (stored as two lines)
# and one 2-node continuum element, which has no VTK representation in 2D.
COORDS = np.array([[0., 0.], [1., 0.], [2., 0.],
                   [0., 1.], [1., 1.], [2., 1.]])
ELEMENTS = [([0, 1, 4, 3], 0), ([1, 2, 5, 4], 0), ([0, 1, 3, 4], 1), ([0, 1], 0)]
DAMAGE = np.array([0.1, 0.2, 0.3, 0.4])
STRESS = np.arange(12, dtype=float).reshape(4, 3)
VELOCITIES = np.arange(12, dtype=float).reshape(6, 2) + 100.
FLUX = np.arange(18, dtype=float).reshape(6, 3) + 200.


def write_synthetic_h5(path, cycles=2):
    with h5py.File(path, "w") as f:
        f.attrs["cycleCount"] = cycles
        f.attrs["version"] = 1.0
        for iCyc in range(1, cycles + 1):
            c = f.create_group(f"cycle{iCyc}")
            c.attrs["cycle"] = iCyc
            c["nodes/coordinates"] = COORDS
            c["nodes/nodeIDs"] = np.arange(1, len(COORDS) + 1)
            c["elements/connectivity"] = np.concatenate([e[0] for e in ELEMENTS])
            c["elements/offsets"] = np.cumsum([len(e[0]) for e in ELEMENTS])
            c["elements/elementIDs"] = np.arange(1, len(ELEMENTS) + 1)
            c["elements/familyIDs"] = np.array([e[1] for e in ELEMENTS])
            c["nodeData/displacements"] = 0.01 * iCyc * COORDS
            c["nodeData/velocities"] = VELOCITIES
            c["nodeData/flux"] = FLUX
            c["nodeData/temperature"] = np.linspace(0., 1., len(COORDS))
            c["elementData/damage"] = DAMAGE
            c["elementData/stress"] = STRESS
            c["elementGroups/quads"] = np.array([0, 1])
            c["nodeGroups/left"] = np.array([0, 3])


class SyntheticFileTestCase(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.h5path = os.path.join(self.tmp.name, "synthetic.h5")
        write_synthetic_h5(self.h5path)
        self.prefix = os.path.join(self.tmp.name, "out")

    def save(self, **kwargs):
        h5 = oscar(self.h5path)
        self.addCleanup(h5.f.close)
        with contextlib.redirect_stdout(io.StringIO()):
            h5.saveAsVTU(prefix=self.prefix, cycles=1, **kwargs)
        return read_vtu(self.prefix + "_t1.vtu")


class NodeDataTesting(SyntheticFileTestCase):

    def test_every_node_field_is_written_once(self):
        pd = self.save().GetPointData()
        names = sorted(pd.GetArrayName(i) for i in range(pd.GetNumberOfArrays()))
        self.assertEqual(names, ["displacements", "flux", "temperature", "velocities"])

    def test_vector_node_fields_keep_their_values(self):
        pd = self.save().GetPointData()
        np.testing.assert_allclose(vtk_to_numpy(pd.GetArray("velocities")), VELOCITIES)
        np.testing.assert_allclose(vtk_to_numpy(pd.GetArray("flux")), FLUX)

    def test_2d_displacements_are_padded_to_3d(self):
        disp = vtk_to_numpy(self.save().GetPointData().GetArray("displacements"))
        self.assertEqual(disp.shape, (6, 3))
        np.testing.assert_allclose(disp[:, 2], 0.)


class CellDataTesting(SyntheticFileTestCase):

    def test_cell_data_matches_cell_count(self):
        grid = self.save()
        # 2 quads + 2 lines for the interface; the 2-node element is skipped.
        self.assertEqual(grid.GetNumberOfCells(), 4)
        damage = vtk_to_numpy(grid.GetCellData().GetArray("damage"))
        np.testing.assert_allclose(damage, [0.1, 0.2, 0.3, 0.3])

    def test_vector_cell_data(self):
        stress = vtk_to_numpy(self.save().GetCellData().GetArray("stress"))
        np.testing.assert_allclose(stress, STRESS[[0, 1, 2, 2]])

    def test_cell_types(self):
        grid = self.save()
        types = [grid.GetCellType(i) for i in range(grid.GetNumberOfCells())]
        self.assertEqual(types, [vtk.VTK_QUAD, vtk.VTK_QUAD, vtk.VTK_LINE, vtk.VTK_LINE])

    def test_element_group_with_cell_data(self):
        grid = self.save(elemGroup="quads")
        self.assertEqual(grid.GetNumberOfCells(), 2)
        damage = vtk_to_numpy(grid.GetCellData().GetArray("damage"))
        np.testing.assert_allclose(damage, [0.1, 0.2])


class InterfaceSampleTesting(unittest.TestCase):
    """PeelTest.h5 mixes continuum and 2D interface elements."""

    def test_interface_elements_give_two_cells(self):
        h5path = os.path.join(SCRIPT_DIR, "PeelTest.h5")
        h5 = oscar(h5path)
        self.addCleanup(h5.f.close)
        h5.setCycle(1)
        nInterface = int(np.sum(h5.familyIDs == 1))
        nContinuum = int(np.sum(h5.familyIDs == 0))

        with tempfile.TemporaryDirectory() as tmp:
            prefix = os.path.join(tmp, "peel")
            with contextlib.redirect_stdout(io.StringIO()):
                h5.saveAsVTU(prefix=prefix, cycles=1)
            grid = read_vtu(prefix + "_t1.vtu")

        self.assertGreater(nInterface, 0)
        self.assertEqual(grid.GetNumberOfCells(), nContinuum + 2 * nInterface)


class PerCycleMeshTesting(unittest.TestCase):
    """A mesh stored per cycle is available right after opening the file."""

    def test_mesh_and_groups_without_setCycle(self):
        h5 = oscar(os.path.join(SCRIPT_DIR, "pinched8.h5"))
        self.addCleanup(h5.f.close)
        self.assertNotIn("nodes", h5.f.keys())
        self.assertEqual(h5.getCycle(), 1)
        self.assertEqual(h5.nodeCount(), 578)
        self.assertEqual(h5.elemCount(), 256)
        self.assertIn("loadx", h5.getNodeGroupNames())
        self.assertEqual(len(h5.getCoords()), 578)


class ConvertFunctionTesting(SyntheticFileTestCase):

    def test_convertToVTU_is_not_verbose(self):
        out = io.StringIO()
        with working_directory(self.tmp.name), contextlib.redirect_stdout(out):
            convertToVTU(self.h5path, cycles=1)
        self.assertNotIn("opened cycle", out.getvalue())
        self.assertTrue(os.path.exists(os.path.join(self.tmp.name, "synthetic_t1.vtu")))

    def test_convertToDat_single_cycle_is_deformed(self):
        with working_directory(self.tmp.name):
            convertToDat(self.h5path)
            undeformed = open("synthetic.dat").read()
            convertToDat(self.h5path, cycles=2)
            deformed = open("synthetic.dat").read()
        self.assertNotEqual(undeformed, deformed)

    def test_convertToDat_list_of_cycles(self):
        with working_directory(self.tmp.name):
            convertToDat(self.h5path, cycles=[1, 2])
            self.assertTrue(os.path.exists("synthetic_t1.dat"))
            self.assertTrue(os.path.exists("synthetic_t2.dat"))


class SaveAsDatTesting(SyntheticFileTestCase):

    def element_lines(self, output):
        h5 = oscar(self.h5path)
        self.addCleanup(h5.f.close)
        datfile = os.path.join(self.tmp.name, f"{output}.dat")
        h5.saveAsDat(fileName=datfile, output=output)
        text = open(datfile).read()
        block = text.split("<Elements>")[1].split("</Elements>")[0]
        return [line.split() for line in block.splitlines() if line.strip()]

    def test_dawn_one_line_per_element(self):
        lines = self.element_lines("dawn")
        self.assertEqual(len(lines), len(ELEMENTS))
        for line, (nodes, _) in zip(lines, ELEMENTS):
            self.assertEqual(line[-1], ";")
            self.assertEqual([int(n) for n in line[1:-1]], nodes)

    def test_pyfem_one_line_per_element(self):
        lines = self.element_lines("pyfem")
        self.assertEqual(len(lines), len(ELEMENTS))
        for k, (line, (nodes, _)) in enumerate(zip(lines, ELEMENTS)):
            self.assertEqual(line[:2], [str(k), "all"])
            self.assertEqual(line[-1], ";")
            self.assertEqual([int(n) for n in line[2:-1]], nodes)

    def test_unknown_output_raises(self):
        h5 = oscar(self.h5path)
        self.addCleanup(h5.f.close)
        with self.assertRaises(ValueError):
            h5.saveAsDat(fileName=os.path.join(self.tmp.name, "x.dat"), output="abaqus")

    def test_saveModes_not_implemented(self):
        h5 = oscar(self.h5path)
        self.addCleanup(h5.f.close)
        with self.assertRaises(NotImplementedError):
            h5.saveModes()


class InsertElementTesting(unittest.TestCase):

    # (family, rank, number of nodes) -> expected VTK cell types
    CASES = {
        (0, 2, 3): [vtk.VTK_TRIANGLE],
        (0, 2, 4): [vtk.VTK_QUAD],
        (0, 2, 6): [vtk.VTK_TRIANGLE],
        (0, 2, 8): [vtk.VTK_QUAD],
        (0, 2, 9): [vtk.VTK_QUAD],
        (0, 3, 4): [vtk.VTK_TETRA],
        (0, 3, 5): [vtk.VTK_PYRAMID],
        (0, 3, 6): [vtk.VTK_WEDGE],
        (0, 3, 8): [vtk.VTK_HEXAHEDRON],
        (0, 3, 16): [vtk.VTK_HEXAHEDRON],
        (1, 2, 4): [vtk.VTK_LINE, vtk.VTK_LINE],
        (1, 3, 6): [vtk.VTK_TRIANGLE, vtk.VTK_TRIANGLE],
        (1, 3, 8): [vtk.VTK_QUAD, vtk.VTK_QUAD],
        (2, 2, 2): [vtk.VTK_LINE],
        (2, 3, 3): [vtk.VTK_TRIANGLE],
        (2, 3, 4): [vtk.VTK_QUAD],
        (3, 3, 2): [vtk.VTK_LINE],
        (3, 3, 3): [vtk.VTK_LINE],
        (4, 3, 3): [vtk.VTK_TRIANGLE],
        (4, 3, 4): [vtk.VTK_QUAD],
    }

    def new_grid(self, nPoints=16):
        grid = vtk.vtkUnstructuredGrid()
        points = vtk.vtkPoints()
        for i in range(nPoints):
            points.InsertNextPoint(float(i), 0., 0.)
        grid.SetPoints(points)
        return grid

    def test_all_supported_elements(self):
        for (family, rank, nNod), expected in self.CASES.items():
            with self.subTest(family=family, rank=rank, nNod=nNod):
                grid = self.new_grid()
                nodes = np.arange(nNod)
                count = insertElement(grid, nodes, rank, family)
                self.assertEqual(count, len(expected))
                types = [grid.GetCellType(i) for i in range(grid.GetNumberOfCells())]
                self.assertEqual(types, expected)

    def test_16_node_hex_uses_corner_nodes(self):
        grid = self.new_grid()
        insertElement(grid, np.arange(16), 3, 0)
        ids = grid.GetCell(0).GetPointIds()
        self.assertEqual([ids.GetId(i) for i in range(8)], [0, 2, 4, 6, 8, 10, 12, 14])

    def test_unsupported_continuum_is_skipped(self):
        for rank, nNod in [(2, 2), (3, 7)]:
            with self.subTest(rank=rank, nNod=nNod):
                grid = self.new_grid()
                self.assertEqual(insertElement(grid, np.arange(nNod), rank, 0), 0)
                self.assertEqual(grid.GetNumberOfCells(), 0)

    def test_unsupported_continuum_strict_raises(self):
        for rank, nNod in [(2, 2), (3, 7)]:
            with self.subTest(rank=rank, nNod=nNod):
                with self.assertRaises(NotImplementedError):
                    insertElement(self.new_grid(), np.arange(nNod), rank, 0, strict=True)

    def test_unsupported_rank_raises(self):
        with self.assertRaises(NotImplementedError):
            insertElement(self.new_grid(), np.arange(2), 1, 0)


class GetFileNameTesting(unittest.TestCase):

    def test_without_prefix(self):
        self.assertEqual(getFileName("mydata"), "mydata.h5")
        self.assertEqual(getFileName("mydata.h5"), "mydata.h5")

    def test_with_prefix(self):
        self.assertEqual(getFileName("mydata", prefix="sim"), "sim_mydata.h5")
        self.assertEqual(getFileName("sim_mydata.h5", prefix="sim"), "sim_mydata.h5")


if __name__ == '__main__':
    unittest.main()
