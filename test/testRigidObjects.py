"""Tests for reading rigid objects and writing them to VTU."""

import contextlib
import io
import os
import tempfile
import unittest
import xml.etree.ElementTree as ET

import h5py
import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy

from oscar import RIGID_TYPES, convert, oscar, rigidObjectsGrid

SAMPLE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "rigid_objects.h5")

# type, coordinates, dimensions
OBJECTS = [
    ("plate", [[0, 0, 0], [2, 0, 0], [2, 3, 0], [0, 3, 0]], None),
    ("sphere", [[1, 2, 3]], [0.5]),
    ("cylinder", [[0, -1, 0], [0, 1, 0]], [0.25]),
    ("cone", [[0, 0, 0], [1, 1, 1]], [0.5, 0.2]),
    ("circle", [[1, 1, 0]], [0.5]),
    ("line", [[0, 0, 0], [1, 1, 0]], None),
]


def write_h5(path, rank=0):
    """Two elements over two cycles; only cycle 2 has rigid objects."""
    with h5py.File(path, "w") as f:
        f.attrs["cycleCount"] = 2
        f.attrs["version"] = 1.0
        f["nodes/coordinates"] = np.array([[rank, 0, 0], [rank + 1, 0, 0]], dtype=float)
        f["nodes/nodeIDs"] = np.array([rank, rank + 1])
        f["elements/connectivity"] = np.array([0, 1])
        f["elements/offsets"] = np.array([2])
        f["elements/elementIDs"] = np.array([rank])
        f["elements/familyIDs"] = np.array([3])
        for c in (1, 2):
            f["cycle%d/nodeData/displacements" % c] = np.zeros((2, 3))
        # 'object10' sorts before 'object2' by name
        for i, (kind, crd, dims) in enumerate(OBJECTS * 2):
            g = f.create_group("cycle2/rigidObjects/object%d" % i)
            g["objectID"] = i
            g["coordinates"] = np.array(crd, dtype=float)
            if dims is not None:
                g["dimensions"] = np.array(dims)
            dset = g.create_dataset("type", (), dtype=h5py.vlen_dtype(np.int8))
            dset[()] = np.frombuffer(kind.encode(), dtype=np.int8)


def make(kind, crd, dims=()):
    return {"objectID": 0, "type": kind, "coordinates": np.array(crd, dtype=float),
            "dimensions": np.array(dims, dtype=float)}


def volume_and_area(grid):
    """Signed volume (positive: normals point outwards) and area."""
    volume = area = 0.0
    x = vtk_to_numpy(grid.GetPoints().GetData())
    for i in range(grid.GetNumberOfCells()):
        ids = grid.GetCell(i).GetPointIds()
        p = x[[ids.GetId(j) for j in range(ids.GetNumberOfIds())]]
        for k in range(1, len(p) - 1):
            n = 0.5 * np.cross(p[k] - p[0], p[k + 1] - p[0])
            volume += np.dot(p[0], n) / 3
            area += np.linalg.norm(n)
    return volume, area


class SurfaceTesting(unittest.TestCase):

    def check(self, obj, volume, area):
        v, a = volume_and_area(rigidObjectsGrid([obj]))
        self.assertAlmostEqual(v / volume, 1, delta=0.01)
        self.assertAlmostEqual(a / area, 1, delta=0.01)

    def test_sphere(self):
        self.check(make("sphere", [[1, 2, 3]], [0.5]), np.pi / 6, np.pi)

    def test_cylinder(self):
        for end in ([0, 2, 0], [2, 0, 0], [0, 0, -2], [1, 1, np.sqrt(2)]):
            with self.subTest(end=end):
                self.check(make("cylinder", [[0, 0, 0], end], [0.25]),
                           np.pi / 8, 2 * np.pi * (0.25 * 2 + 0.25**2))

    def test_cone(self):
        for r1, r2 in ((0.5, 0.2), (0.5, 0.0), (0.0, 0.5)):
            with self.subTest(r1=r1, r2=r2):
                self.check(make("cone", [[1, 0, 0], [1, 0, 2]], [r1, r2]),
                           2 * np.pi / 3 * (r1**2 + r1 * r2 + r2**2),
                           np.pi * (r1**2 + r2**2 + (r1 + r2) * np.hypot(2, r1 - r2)))

    def test_circle_and_line(self):
        grid = rigidObjectsGrid([make("circle", [[1, 1, 0]], [0.5])])
        x = vtk_to_numpy(grid.GetPoints().GetData())
        np.testing.assert_allclose(np.linalg.norm(x - [1, 1, 0], axis=1), 0.5)
        grid = rigidObjectsGrid([make("line", [[0, 0, 0], [1, 1, 0]])])
        self.assertEqual(grid.GetCellType(0), vtk.VTK_LINE)

    def test_unknown_type_is_skipped(self):
        with self.assertWarns(UserWarning):
            grid = rigidObjectsGrid([make("torus", [[0, 0, 0]])])
        self.assertEqual(grid.GetNumberOfCells(), 0)


class FileTesting(unittest.TestCase):

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = tmp.name

    def path(self, name):
        return os.path.join(self.tmp, name)

    def check_output(self, prefix, meshFiles):
        """The PVD file lists existing files only; cycle 2 has the objects."""
        items = [(d.get("timestep"), d.get("part"), d.get("file"))
                 for d in ET.parse(self.path(prefix + ".pvd")).iter("DataSet")]
        expected = []
        for c in (1, 2):
            names = [n % c for n in meshFiles]
            if c == 2:
                names.append(prefix + "_rigid_t2.vtu")
            expected += [(str(c), str(k), n) for k, n in enumerate(names)]
        self.assertEqual(items, expected)
        for _, _, name in items:
            self.assertTrue(os.path.exists(self.path(name)), name)
        self.assertFalse(os.path.exists(self.path(prefix + "_rigid_t1.vtu")))

        reader = vtk.vtkXMLUnstructuredGridReader()
        reader.SetFileName(self.path(prefix + "_rigid_t2.vtu"))
        reader.Update()
        cells = reader.GetOutput().GetCellData()
        ids = vtk_to_numpy(cells.GetArray("objectID"))
        types = vtk_to_numpy(cells.GetArray("objectType"))
        self.assertEqual(sorted(set(ids)), list(range(12)))
        np.testing.assert_array_equal(types, ids % 6)

    def test_read(self):
        write_h5(self.path("run.h5"))
        with oscar(self.path("run.h5")) as model:
            self.assertEqual(model.getRigidObjects(), [])
            model.setCycle(2)
            objects = model.getRigidObjects()
        self.assertEqual([o["objectID"] for o in objects], list(range(12)))
        self.assertEqual([o["type"] for o in objects], [o[0] for o in OBJECTS] * 2)
        np.testing.assert_array_equal(objects[3]["dimensions"], [0.5, 0.2])
        self.assertEqual(len(objects[0]["dimensions"]), 0)

    def test_sample_file(self):
        with oscar(SAMPLE) as model:
            self.assertEqual([o["type"] for o in model.getRigidObjects()], RIGID_TYPES)
            self.assertEqual(model.buildGrid().GetNumberOfCells(), 6)
            for c in (1, 2, 3):
                model.setCycle(c)
                grid = model.buildRigidGrid()
                types = vtk_to_numpy(grid.GetCellData().GetArray("objectType"))
                self.assertEqual(set(types), set(range(6)))
                # The top of the sphere is the highest point.
                self.assertAlmostEqual(grid.GetBounds()[5], 1.4 - 0.25 * (c - 1))

    def test_single_file(self):
        write_h5(self.path("run.h5"))
        with contextlib.redirect_stdout(io.StringIO()):
            with oscar(self.path("run.h5")) as model:
                model.saveAsVTU(self.path("a"))
            convert(self.path("run"), outPrefix=self.path("b"))
            convert(self.path("run"), outPrefix=self.path("c"), jobs=2)
        for prefix in "abc":
            with self.subTest(prefix=prefix):
                self.check_output(prefix, [prefix + "_t%d.vtu"])

    def test_parallel_modes(self):
        for k in (0, 1):
            write_h5(self.path("par_p%d.h5" % k), rank=k)
        files = {"merge": ["merge_t%d.vtu"], "pvtu": ["pvtu_t%d.pvtu"],
                 "pieces": ["pieces_p0_t%d.vtu", "pieces_p1_t%d.vtu"]}
        for mode, names in files.items():
            with self.subTest(mode=mode):
                with contextlib.redirect_stdout(io.StringIO()):
                    convert(self.path("par"), mode=mode, outPrefix=self.path(mode))
                self.check_output(mode, names)


if __name__ == '__main__':
    unittest.main()
