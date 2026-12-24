"""Tests for the vectorised VTU writer: buildCells, buildGrid and writeGrid."""

import contextlib
import io
import os
import sys
import tempfile
import unittest
from unittest import mock

import h5py
import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy

from oscar import cli
from oscar.oscar import oscar
from oscar.VTKutils import (buildCells, cellLayout, insertElement, setGridCells,
                            writeGrid)


def read_vtu(path):
    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(path)
    reader.Update()
    return reader.GetOutput()


def cell_nodes(grid, i):
    ids = grid.GetCell(i).GetPointIds()
    return [ids.GetId(j) for j in range(ids.GetNumberOfIds())]


# One element of every supported kind, per rank: (family, number of nodes).
# Each list ends with elements that are not exported: a 2-node continuum
# element (no VTK representation) and an element of an unknown family.
ELEMENTS = {
    2: [(0, 3), (1, 4), (0, 4), (2, 2), (0, 6), (0, 8), (0, 9), (0, 2), (7, 4)],
    3: [(0, 4), (1, 6), (0, 5), (0, 6), (2, 3), (0, 8), (1, 8), (0, 16), (2, 4),
        (3, 2), (3, 3), (4, 3), (4, 4), (0, 2), (7, 4)],
}


def write_all_elements_h5(path, rank):
    """Write a file in which every element has its own nodes."""
    elems = ELEMENTS[rank]
    nNodes = sum(n for _, n in elems)
    rng = np.random.default_rng(rank)
    with h5py.File(path, "w") as f:
        f.attrs["cycleCount"] = 1
        f.attrs["version"] = 1.0
        c = f.create_group("cycle1")
        c["nodes/coordinates"] = rng.random((nNodes, rank))
        c["nodes/nodeIDs"] = np.arange(1, nNodes + 1)
        c["elements/connectivity"] = np.arange(nNodes)
        c["elements/offsets"] = np.cumsum([n for _, n in elems])
        c["elements/elementIDs"] = np.arange(1, len(elems) + 1)
        c["elements/familyIDs"] = np.array([fam for fam, _ in elems])
        c["nodeData/displacements"] = rng.random((nNodes, rank))
        c["nodeData/temperature"] = rng.random(nNodes)
        c["elementData/elemIndex"] = np.arange(len(elems), dtype=float)
        c["elementData/vector"] = np.stack([np.arange(len(elems))] * 3, axis=1).astype(float)


def expected_cells(rank):
    """Cell types, cell nodes and source element per cell, in output order."""
    types, nodes, source = [], [], []
    start = 0
    for iElem, (fam, nNod) in enumerate(ELEMENTS[rank]):
        layout = cellLayout(fam, rank, nNod) if fam < 5 else []
        for cellType, idx in layout:
            types.append(cellType)
            nodes.append([start + i for i in idx])
            source.append(iElem)
        start += nNod
    return types, nodes, source


class ReadBackTesting(unittest.TestCase):
    """Write every element kind to VTU, read it back and check the cells."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def convert(self, rank, ascii=False):
        h5path = os.path.join(self.tmp.name, f"elements{rank}d.h5")
        if not os.path.exists(h5path):
            write_all_elements_h5(h5path, rank)
        h5 = oscar(h5path)
        self.addCleanup(h5.f.close)
        prefix = os.path.join(self.tmp.name, f"elements{rank}d")
        with contextlib.redirect_stdout(io.StringIO()) as out:
            h5.saveAsVTU(prefix=prefix, cycles=1, ascii=ascii)
        return read_vtu(prefix + "_t1.vtu"), out.getvalue()

    def check_rank(self, rank):
        grid, out = self.convert(rank)
        types, nodes, source = expected_cells(rank)

        self.assertEqual(grid.GetNumberOfCells(), len(types))
        self.assertEqual([grid.GetCellType(i) for i in range(len(types))], types)
        for i, expected in enumerate(nodes):
            self.assertEqual(cell_nodes(grid, i), expected, f"cell {i}")

        elemIndex = vtk_to_numpy(grid.GetCellData().GetArray("elemIndex"))
        np.testing.assert_array_equal(elemIndex, source)
        vector = vtk_to_numpy(grid.GetCellData().GetArray("vector"))
        np.testing.assert_array_equal(vector, np.stack([source] * 3, axis=1))

        # The 2-node continuum element and the unknown family are skipped.
        self.assertIn("Skipped 2 elements", out)

    def test_all_2d_elements(self):
        self.check_rank(2)

    def test_all_3d_elements(self):
        self.check_rank(3)

    def test_points_and_node_data(self):
        grid, _ = self.convert(2)
        h5 = oscar(os.path.join(self.tmp.name, "elements2d.h5"))
        self.addCleanup(h5.f.close)
        h5.setCycle(1)

        points = vtk_to_numpy(grid.GetPoints().GetData())
        self.assertEqual(points.dtype, np.float64)
        np.testing.assert_array_equal(points, h5.getCoords3())

        disp = vtk_to_numpy(grid.GetPointData().GetArray("displacements"))
        np.testing.assert_array_equal(disp[:, :2], h5.getDisplacements(-1))
        np.testing.assert_array_equal(disp[:, 2], 0.)

        temperature = vtk_to_numpy(grid.GetPointData().GetArray("temperature"))
        np.testing.assert_array_equal(temperature, h5.getNodeData("temperature"))

    def test_ascii_and_binary_hold_the_same_data(self):
        binary, _ = self.convert(3, ascii=False)
        binaryText = open(os.path.join(self.tmp.name, "elements3d_t1.vtu"), "rb").read()
        ascii, _ = self.convert(3, ascii=True)
        asciiText = open(os.path.join(self.tmp.name, "elements3d_t1.vtu"), "rb").read()

        self.assertIn(b'format="appended"', binaryText)
        self.assertIn(b'vtkZLibDataCompressor', binaryText)
        self.assertIn(b'format="ascii"', asciiText)
        self.assertNotIn(b'format="appended"', asciiText)

        for get in ("GetPointData", "GetCellData"):
            a, b = getattr(binary, get)(), getattr(ascii, get)()
            self.assertEqual(a.GetNumberOfArrays(), b.GetNumberOfArrays())
            for i in range(a.GetNumberOfArrays()):
                np.testing.assert_array_equal(vtk_to_numpy(a.GetArray(i)),
                                              vtk_to_numpy(b.GetArray(a.GetArrayName(i))))
        np.testing.assert_array_equal(vtk_to_numpy(binary.GetPoints().GetData()),
                                      vtk_to_numpy(ascii.GetPoints().GetData()))


class BuildCellsTesting(unittest.TestCase):

    def mesh(self, rank, repeats=5, seed=0):
        """Random mix of all element kinds of a rank."""
        rng = np.random.default_rng(seed)
        kinds = ELEMENTS[rank] * repeats
        order = rng.permutation(len(kinds))
        kinds = [kinds[i] for i in order]
        sizes = np.array([n for _, n in kinds])
        connectivity = rng.integers(0, 50, sizes.sum())
        return connectivity, np.cumsum(sizes), np.array([fam for fam, _ in kinds])

    def reference(self, connectivity, offsets, families, elemIndices, rank):
        """Build the cells one element at a time with insertElement."""
        grid = vtk.vtkUnstructuredGrid()
        points = vtk.vtkPoints()
        points.SetNumberOfPoints(50)
        grid.SetPoints(points)
        allOffsets = np.concatenate(([0], offsets))
        counts = []
        for e in elemIndices:
            if families[e] >= 5:
                counts.append(0)
                continue
            nodes = connectivity[allOffsets[e]:allOffsets[e + 1]]
            counts.append(insertElement(grid, nodes, rank, families[e]))
        return grid, counts

    def test_matches_insertElement(self):
        for rank in (2, 3):
            connectivity, offsets, families = self.mesh(rank)
            # A shuffled subset checks that the order of elemIndices is kept.
            rng = np.random.default_rng(rank)
            elemIndices = rng.permutation(len(offsets))[: len(offsets) // 2 + 3]

            with self.subTest(rank=rank):
                refGrid, refCounts = self.reference(connectivity, offsets, families,
                                                    elemIndices, rank)
                types, cellOffsets, cellConn, counts = buildCells(
                    connectivity, offsets, families, elemIndices, rank)

                grid = vtk.vtkUnstructuredGrid()
                grid.SetPoints(refGrid.GetPoints())
                setGridCells(grid, types, cellOffsets, cellConn)

                np.testing.assert_array_equal(counts, refCounts)
                self.assertEqual(grid.GetNumberOfCells(), refGrid.GetNumberOfCells())
                for i in range(grid.GetNumberOfCells()):
                    self.assertEqual(grid.GetCellType(i), refGrid.GetCellType(i))
                    self.assertEqual(cell_nodes(grid, i), cell_nodes(refGrid, i))

    def test_single_kind_matches_insertElement(self):
        """One kind of element takes a shortcut; check it for each kind, for
        all elements and for a shuffled subset."""
        rng = np.random.default_rng(7)
        for rank in (2, 3):
            for fam, nNod in ELEMENTS[rank]:
                nElem = 6
                connectivity = rng.integers(0, 50, nElem * nNod)
                offsets = nNod * np.arange(1, nElem + 1)
                families = np.full(nElem, fam)
                for elemIndices in (np.arange(nElem), rng.permutation(nElem)[:4]):
                    with self.subTest(rank=rank, family=fam, nodes=nNod,
                                      subset=len(elemIndices)):
                        refGrid, refCounts = self.reference(connectivity, offsets,
                                                            families, elemIndices, rank)
                        types, cellOffsets, cellConn, counts = buildCells(
                            connectivity, offsets, families, elemIndices, rank)
                        grid = vtk.vtkUnstructuredGrid()
                        grid.SetPoints(refGrid.GetPoints())
                        setGridCells(grid, types, cellOffsets, cellConn)
                        np.testing.assert_array_equal(counts, refCounts)
                        self.assertEqual(grid.GetNumberOfCells(), refGrid.GetNumberOfCells())
                        for i in range(grid.GetNumberOfCells()):
                            self.assertEqual(grid.GetCellType(i), refGrid.GetCellType(i))
                            self.assertEqual(cell_nodes(grid, i), cell_nodes(refGrid, i))

    def test_no_elements(self):
        types, cellOffsets, cellConn, counts = buildCells([0, 1, 2, 3], [4], [0], [], 2)
        self.assertEqual(len(types), 0)
        np.testing.assert_array_equal(cellOffsets, [0])
        self.assertEqual(len(cellConn), 0)
        self.assertEqual(len(counts), 0)

    def test_strict_raises(self):
        with self.assertRaises(NotImplementedError):
            buildCells([0, 1], [2], [0], [0], 2, strict=True)


class BuildGridTesting(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.h5path = os.path.join(self.tmp.name, "elements3d.h5")
        write_all_elements_h5(self.h5path, 3)

    def test_buildGrid_without_cycle(self):
        h5 = oscar(self.h5path)
        self.addCleanup(h5.f.close)
        grid = h5.buildGrid()
        self.assertEqual(grid.GetNumberOfCells(), len(expected_cells(3)[0]))
        self.assertEqual(h5.getCycle(), 1)

    def test_buildGrid_missing_group(self):
        h5 = oscar(self.h5path)
        self.addCleanup(h5.f.close)
        grid = h5.buildGrid(cycle=1, elemGroup="does-not-exist")
        self.assertEqual(grid.GetNumberOfCells(), 0)
        self.assertEqual(grid.GetNumberOfPoints(), h5.nodeCount())

    def test_writeGrid_bad_path_raises(self):
        h5 = oscar(self.h5path)
        self.addCleanup(h5.f.close)
        grid = h5.buildGrid(cycle=1)
        badPath = os.path.join(self.tmp.name, "missing-dir", "x.vtu")
        vtk.vtkObject.GlobalWarningDisplayOff()
        try:
            with self.assertRaises(RuntimeError):
                writeGrid(grid, badPath)
        finally:
            vtk.vtkObject.GlobalWarningDisplayOn()


class PVDPathTesting(unittest.TestCase):

    def test_pvd_refers_to_files_next_to_it(self):
        with tempfile.TemporaryDirectory() as tmp:
            os.mkdir(os.path.join(tmp, "out"))
            h5 = oscar(os.path.join(os.path.dirname(os.path.abspath(__file__)), "test.h5"))
            self.addCleanup(h5.f.close)
            prefix = os.path.join(tmp, "out", "sim")
            with contextlib.redirect_stdout(io.StringIO()):
                h5.saveAsVTU(prefix=prefix, cycles=1)
            content = open(prefix + ".pvd").read()
            self.assertIn("file='sim_t1.vtu'", content)
            self.assertTrue(os.path.exists(os.path.join(tmp, "out", "sim_t1.vtu")))


class CLITesting(unittest.TestCase):

    def run_cli(self, *args):
        test_file = os.path.join(os.path.dirname(os.path.abspath(__file__)), "test.h5")
        with tempfile.TemporaryDirectory() as tmp:
            old = os.getcwd()
            os.chdir(tmp)
            try:
                with mock.patch.object(sys, "argv", ["h5tovtk", test_file, *args]), \
                     contextlib.redirect_stdout(io.StringIO()):
                    cli.main()
                return open("test_t1.vtu", "rb").read()
            finally:
                os.chdir(old)

    def test_default_is_binary(self):
        self.assertIn(b'format="appended"', self.run_cli())

    def test_ascii_flag(self):
        self.assertIn(b'format="ascii"', self.run_cli("--ascii"))


if __name__ == '__main__':
    unittest.main()
