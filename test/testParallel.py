"""Tests for reading and converting the output of parallel simulations.

Most tests split a synthetic serial model into partition files the way a
parallel solver writes them: local connectivity, global node and element
IDs, shared nodes on partition boundaries and nodal values averaged over the
elements of the own partition only. Merging the partitions must then give
the same result as converting the serial file.
"""

import argparse
import contextlib
import io
import os
import sys
import tempfile
import threading
import unittest
from unittest import mock

import h5py
import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy

from oscar import cli
from oscar.oscar import oscar
from oscar.parallel import (ParallelOscar, convert, convertParallel, detectInput,
                            findPartitionFiles, _poolContext)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

NX, NY = 6, 3            # quads in x and y
CYCLES = 2


def read_vtu(path, parallel=False):
    reader = vtk.vtkXMLPUnstructuredGridReader() if parallel else vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(path)
    reader.Update()
    return reader.GetOutput()


def quiet():
    return contextlib.redirect_stdout(io.StringIO())


class Model:
    """A structured 2D quad mesh with non-contiguous global IDs."""

    def __init__(self):
        i, j = np.meshgrid(np.arange(NX + 1), np.arange(NY + 1))
        self.coords = np.stack([i.ravel(), j.ravel()], axis=1).astype(float)
        self.nodeIDs = 100 + 3 * np.arange(len(self.coords))

        elems = []
        for jj in range(NY):
            for ii in range(NX):
                n0 = jj * (NX + 1) + ii
                elems.append([n0, n0 + 1, n0 + NX + 2, n0 + NX + 1])
        self.elems = np.array(elems)
        self.elemIDs = 1000 + 7 * np.arange(len(elems))
        self.col = np.tile(np.arange(NX), NY)
        self.row = np.repeat(np.arange(NY), NX)

        self.elemGroups = {"top": np.nonzero(self.row == NY - 1)[0],
                           "left": np.nonzero(self.col == 0)[0]}
        self.nodeGroups = {"bottom": np.nonzero(self.coords[:, 1] == 0)[0]}

    def elemValue(self, cycle):
        return np.sin(np.arange(len(self.elems))) + cycle

    def nodalMean(self, elemIndices, cycle):
        """Nodal values as a solver writes them: the mean over the given elements."""
        total = np.zeros(len(self.coords))
        count = np.zeros(len(self.coords))
        values = self.elemValue(cycle)
        for e in elemIndices:
            total[self.elems[e]] += values[e]
            count[self.elems[e]] += 1
        with np.errstate(invalid="ignore"):
            return total / count

    def displacements(self, cycle):
        return self.coords * np.array([0.01, 0.02]) * cycle

    def write(self, path, elemIndices, static):
        """Write the elements 'elemIndices' with their nodes to one file."""
        nodes = np.unique(self.elems[elemIndices])
        local = np.full(len(self.coords), -1)
        local[nodes] = np.arange(len(nodes))

        with h5py.File(path, "w") as f:
            f.attrs["cycleCount"] = CYCLES
            f.attrs["version"] = 1.0
            mesh = f if static else None
            for cycle in range(1, CYCLES + 1):
                c = f.create_group(f"cycle{cycle}")
                target = mesh if mesh is not None else c
                if mesh is None or cycle == 1:
                    target["nodes/coordinates"] = self.coords[nodes]
                    target["nodes/nodeIDs"] = self.nodeIDs[nodes]
                    target["elements/connectivity"] = local[self.elems[elemIndices]].ravel()
                    target["elements/offsets"] = 4 * np.arange(1, len(elemIndices) + 1)
                    target["elements/elementIDs"] = self.elemIDs[elemIndices]
                c["nodeData/S"] = self.nodalMean(elemIndices, cycle)[nodes]
                c["nodeData/displacements"] = self.displacements(cycle)[nodes]
                c["elementData/damage"] = self.elemValue(cycle)[elemIndices]
                c.create_group("elementGroups")
                for name, members in self.elemGroups.items():
                    pos = np.nonzero(np.isin(elemIndices, members))[0]
                    if len(pos):
                        c["elementGroups/" + name] = pos
                c.create_group("nodeGroups")
                for name, members in self.nodeGroups.items():
                    mine = local[np.intersect1d(members, nodes)]
                    if len(mine):
                        c["nodeGroups/" + name] = np.sort(mine)

    def partitions(self, nParts=3):
        """Element indices per partition: blocks of columns."""
        part = self.col * nParts // NX
        return [np.nonzero(part == k)[0] for k in range(nParts)]


class ParallelTestCase(unittest.TestCase):

    static = True

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.model = Model()
        self.serial = os.path.join(self.tmp.name, "model.h5")
        self.prefix = os.path.join(self.tmp.name, "model")
        self.model.write(self.serial, np.arange(len(self.model.elems)), self.static)
        for k, elems in enumerate(self.model.partitions()):
            self.model.write(f"{self.prefix}_p{k}.h5", elems, self.static)

    def open_parallel(self):
        model = ParallelOscar(self.prefix)
        self.addCleanup(model.close)
        return model

    def open_serial(self):
        model = oscar(self.serial)
        self.addCleanup(model.close)
        return model


class MergeMatchesSerialTesting(ParallelTestCase):

    def test_mesh(self):
        par, ser = self.open_parallel(), self.open_serial()
        for cycle in (1, 2):
            par.setCycle(cycle)
            ser.setCycle(cycle)
            np.testing.assert_array_equal(par.getCoords(), ser.getCoords())
            np.testing.assert_array_equal(par.getNodeIDs(), ser.getNodeIDs())
            np.testing.assert_array_equal(par.getElemIDs(), ser.getElemIDs())
            np.testing.assert_array_equal(par.connectivity, ser.connectivity)
            np.testing.assert_array_equal(par.offsets, ser.offsets)

    def test_node_and_element_fields(self):
        par, ser = self.open_parallel(), self.open_serial()
        for cycle in (1, 2):
            par.setCycle(cycle)
            ser.setCycle(cycle)
            # The partitions' own nodal means differ from serial at the boundaries ...
            g = par.localToGlobal[0]
            own = np.asarray(par.parts[0].getNodeData("S"))
            self.assertGreater(np.abs(own - np.asarray(ser.getNodeData("S"))[g]).max(), 1e-3)
            # ... the element-count weighted merge restores the serial values.
            np.testing.assert_allclose(par.getNodeData("S"), ser.getNodeData("S"), rtol=1e-14)
            np.testing.assert_allclose(par.getDisplacements(-1), ser.getDisplacements(-1), rtol=1e-14)
            np.testing.assert_array_equal(par.getElemData("damage"), ser.getElemData("damage"))

    def test_groups(self):
        par, ser = self.open_parallel(), self.open_serial()
        self.assertEqual(par.getElemGroupNames(), ser.getElemGroupNames())
        self.assertEqual(par.getNodeGroupNames(), ser.getNodeGroupNames())
        for name in ser.getElemGroupNames():
            np.testing.assert_array_equal(par.getElemGroup(name), ser.getElemGroup(name))
            self.assertEqual(par.elemCount(name), ser.elemCount(name))
        np.testing.assert_array_equal(par.getNodeGroup("bottom"), ser.getNodeGroup("bottom"))
        self.assertEqual(par.nodeCount("bottom"), NX + 1)

    def test_vtu_matches_serial_vtu(self):
        out = self.tmp.name
        with quiet():
            convert(self.serial, outPrefix=os.path.join(out, "serial"))
            convert(self.prefix, outPrefix=os.path.join(out, "merged"))
        for cycle in (1, 2):
            a = read_vtu(os.path.join(out, f"serial_t{cycle}.vtu"))
            b = read_vtu(os.path.join(out, f"merged_t{cycle}.vtu"))
            np.testing.assert_array_equal(vtk_to_numpy(a.GetPoints().GetData()),
                                          vtk_to_numpy(b.GetPoints().GetData()))
            np.testing.assert_array_equal(vtk_to_numpy(a.GetCells().GetConnectivityArray()),
                                          vtk_to_numpy(b.GetCells().GetConnectivityArray()))
            for name in ("S", "displacements"):
                np.testing.assert_allclose(vtk_to_numpy(b.GetPointData().GetArray(name)),
                                           vtk_to_numpy(a.GetPointData().GetArray(name)), rtol=1e-14)
            np.testing.assert_array_equal(vtk_to_numpy(b.GetCellData().GetArray("damage")),
                                          vtk_to_numpy(a.GetCellData().GetArray("damage")))

    def test_diagnostic_arrays(self):
        with quiet():
            convert(self.prefix, cycles=1, outPrefix=os.path.join(self.tmp.name, "m"))
        grid = read_vtu(os.path.join(self.tmp.name, "m_t1.vtu"))
        pd, cd = grid.GetPointData(), grid.GetCellData()
        np.testing.assert_array_equal(vtk_to_numpy(pd.GetArray("nodeID")), self.model.nodeIDs)
        np.testing.assert_array_equal(vtk_to_numpy(cd.GetArray("elementID")), self.model.elemIDs)
        expected = self.model.col * 3 // NX
        np.testing.assert_array_equal(vtk_to_numpy(cd.GetArray("partition")), expected)
        # Two column boundaries with NY + 1 shared nodes each.
        nRanks = vtk_to_numpy(pd.GetArray("nRanks"))
        self.assertEqual(int(np.sum(nRanks > 1)), 2 * (NY + 1))

    def test_element_group_export(self):
        with quiet():
            convert(self.prefix, outPrefix=os.path.join(self.tmp.name, "top"), elemGroup="top")
        grid = read_vtu(os.path.join(self.tmp.name, "top_t1.vtu"))
        self.assertEqual(grid.GetNumberOfCells(), NX)
        np.testing.assert_array_equal(vtk_to_numpy(grid.GetCellData().GetArray("elementID")),
                                      self.model.elemIDs[self.model.elemGroups["top"]])


class MergePathsTesting(ParallelTestCase):

    def test_bincount_path_gives_the_same_fields(self):
        """Files that store a node ID twice are summed with bincount; on
        files without duplicates that must give the same result."""
        par = self.open_parallel()
        self.assertTrue(par._uniqueLocalNodes)
        fast = {label: par.getNodeData(label) for label in par.nodeDataSets()}
        par._uniqueLocalNodes = False
        par._weightCache = {}
        par._nodeCache = {}
        for label, values in fast.items():
            np.testing.assert_allclose(par.getNodeData(label), values, rtol=1e-14)


class PerCycleMeshTesting(MergeMatchesSerialTesting):
    """The same checks with the mesh stored in every cycle."""
    static = False

    def test_unchanged_mesh_is_not_merged_again(self):
        par = self.open_parallel()
        merged = par.connectivity
        par.setCycle(2)
        self.assertIs(par.connectivity, merged)

    def test_changed_mesh_is_merged_again(self):
        # Move one node of partition 0 in cycle 2, in every file that has it.
        nodeID = self.model.nodeIDs[0]
        for k in range(3):
            with h5py.File(f"{self.prefix}_p{k}.h5", "r+") as f:
                ids = f["cycle2/nodes/nodeIDs"][:]
                if nodeID in ids:
                    f["cycle2/nodes/coordinates"][int(np.flatnonzero(ids == nodeID)[0]), 0] = -5.0
        par = self.open_parallel()
        self.assertEqual(par.getCoords(par.getNodeIndex(nodeID))[0], 0.0)
        par.setCycle(2)
        self.assertEqual(par.getCoords(par.getNodeIndex(nodeID))[0], -5.0)
        par.setCycle(1)
        self.assertEqual(par.getCoords(par.getNodeIndex(nodeID))[0], 0.0)


class ModesTesting(ParallelTestCase):

    def test_pvtu(self):
        out = os.path.join(self.tmp.name, "pv")
        with quiet():
            written = convert(self.prefix, mode="pvtu", outPrefix=out)
        self.assertEqual(written, [1, 2])
        ser = self.open_serial()
        ser.setCycle(2)
        grid = read_vtu(out + "_t2.pvtu", parallel=True)
        self.assertEqual(grid.GetNumberOfCells(), NX * NY)
        self.assertEqual(grid.GetPointData().GetGlobalIds().GetName(), "GlobalNodeIds")
        ids = vtk_to_numpy(grid.GetPointData().GetArray("GlobalNodeIds"))
        S = vtk_to_numpy(grid.GetPointData().GetArray("S"))
        serialIndex = np.searchsorted(self.model.nodeIDs, ids)
        np.testing.assert_allclose(S, np.asarray(ser.getNodeData("S"))[serialIndex], rtol=1e-14)
        pvd = open(out + ".pvd").read()
        self.assertIn("file='pv_t1.pvtu'", pvd)
        self.assertIn("file='pv_t2.pvtu'", pvd)

    def test_pieces(self):
        out = os.path.join(self.tmp.name, "pc")
        with quiet():
            convert(self.prefix, mode="pieces", outPrefix=out, cycles=1)
        pvd = open(out + ".pvd").read()
        for k in range(3):
            self.assertIn(f"file='pc_p{k}_t1.vtu' groups='' part='{k}'", pvd)
            piece = read_vtu(f"{out}_p{k}_t1.vtu")
            self.assertEqual(piece.GetNumberOfCells(), NY * NX // 3)
            # The pieces keep the partition's own nodal values.
            part = oscar(f"{self.prefix}_p{k}.h5")
            self.addCleanup(part.close)
            part.setCycle(1)
            np.testing.assert_array_equal(vtk_to_numpy(piece.GetPointData().GetArray("S")),
                                          part.getNodeData("S"))

    def test_unknown_mode(self):
        with self.assertRaises(ValueError):
            convert(self.prefix, mode="blocks")

    def test_jobs_give_the_same_output(self):
        one = os.path.join(self.tmp.name, "one")
        two = os.path.join(self.tmp.name, "two")
        with quiet():
            self.assertEqual(convert(self.prefix, outPrefix=one), [1, 2])
            self.assertEqual(convert(self.prefix, outPrefix=two, jobs=2), [1, 2])
        for cycle in (1, 2):
            a = read_vtu(f"{one}_t{cycle}.vtu")
            b = read_vtu(f"{two}_t{cycle}.vtu")
            np.testing.assert_array_equal(vtk_to_numpy(a.GetPointData().GetArray("S")),
                                          vtk_to_numpy(b.GetPointData().GetArray("S")))
        self.assertEqual(open(one + ".pvd").read().replace("one_", "two_"),
                         open(two + ".pvd").read())

    def test_jobs_with_threads_use_spawn(self):
        """With another thread running, the workers are spawned, not forked;
        the output is the same."""
        one = os.path.join(self.tmp.name, "one")
        two = os.path.join(self.tmp.name, "two")
        stop = threading.Event()
        thread = threading.Thread(target=stop.wait)
        thread.start()
        try:
            self.assertEqual(_poolContext().get_start_method(), "spawn")
            with quiet():
                self.assertEqual(convert(self.prefix, outPrefix=one), [1, 2])
                self.assertEqual(convert(self.prefix, outPrefix=two, jobs=2), [1, 2])
        finally:
            stop.set()
            thread.join()
        b = read_vtu(f"{two}_t2.vtu")
        a = read_vtu(f"{one}_t2.vtu")
        np.testing.assert_array_equal(vtk_to_numpy(a.GetPointData().GetArray("S")),
                                      vtk_to_numpy(b.GetPointData().GetArray("S")))

    @unittest.skipUnless(sys.platform.startswith("linux"), "fork is only used on Linux")
    def test_fork_on_linux(self):
        self.assertEqual(_poolContext().get_start_method(), "fork")

    def test_bad_cycle(self):
        with self.assertRaises(ValueError):
            convert(self.prefix, cycles=[3])


class GhostElementTesting(ParallelTestCase):

    def setUp(self):
        super().setUp()
        # Partition 1 also holds the last element of partition 0.
        parts = self.model.partitions()
        ghost = parts[0][-1]
        self.ghostID = self.model.elemIDs[ghost]
        self.model.write(f"{self.prefix}_p1.h5", np.sort(np.append(parts[1], ghost)), self.static)

    def test_duplicate_kept_once_from_lowest_rank(self):
        par = self.open_parallel()
        self.assertEqual(par.elemCount(), NX * NY)
        np.testing.assert_array_equal(par.getElemIDs(), self.model.elemIDs)
        index = par.getElemIndex(self.ghostID)
        self.assertEqual(par.elemPartition[index], 0)


class FileHandlingTesting(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def touch(self, name):
        open(os.path.join(self.tmp.name, name), "w").close()

    def test_numeric_rank_order(self):
        for k in range(12):
            self.touch(f"sim_p{k}.h5")
        self.touch("sim_p3_extra.h5")
        self.touch("other_p0.h5")
        files = findPartitionFiles(os.path.join(self.tmp.name, "sim"))
        self.assertEqual([os.path.basename(f) for f in files], [f"sim_p{k}.h5" for k in range(12)])

    def test_missing_rank(self):
        for k in (0, 1, 3):
            self.touch(f"sim_p{k}.h5")
        with self.assertRaisesRegex(ValueError, r"\[2\]"):
            findPartitionFiles(os.path.join(self.tmp.name, "sim"))

    def test_detect_input(self):
        for k in range(2):
            self.touch(f"par_p{k}.h5")
        self.touch("ser.h5")
        par = os.path.join(self.tmp.name, "par")
        ser = os.path.join(self.tmp.name, "ser")
        for name in (par, par + ".h5", par + "_p0.h5", par + "_p1"):
            self.assertEqual(detectInput(name), (par, 2), name)
        self.assertEqual(detectInput(ser), (ser + ".h5", 0))
        self.assertEqual(detectInput(ser + ".h5"), (ser + ".h5", 0))

    def test_convertParallel_needs_partitions(self):
        with self.assertRaises(FileNotFoundError):
            convertParallel(os.path.join(SCRIPT_DIR, "pinched8"))

    def test_different_cycle_counts(self):
        model = Model()
        prefix = os.path.join(self.tmp.name, "m")
        for k, elems in enumerate(model.partitions()):
            model.write(f"{prefix}_p{k}.h5", elems, True)
        with h5py.File(f"{prefix}_p2.h5", "a") as f:
            f.attrs["cycleCount"] = 1
        with self.assertRaisesRegex(ValueError, "different numbers of cycles"):
            ParallelOscar(prefix)


class RaaschSampleTesting(unittest.TestCase):
    """The 4-partition sample in the test directory."""

    @classmethod
    def setUpClass(cls):
        cls.model = ParallelOscar(os.path.join(SCRIPT_DIR, "raasch8_16x128"))

    @classmethod
    def tearDownClass(cls):
        cls.model.close()

    def test_counts(self):
        self.assertEqual(self.model.nProc, 4)
        self.assertEqual(self.model.nodeCount(), 4386)
        self.assertEqual(self.model.elemCount(), 2048)
        self.assertEqual(int(np.sum(self.model.nRanks > 1)), 136)
        self.assertIn("4 partitions", str(self.model))

    def test_connectivity_in_range(self):
        conn = self.model.connectivity
        self.assertEqual(conn.min(), 0)
        self.assertEqual(conn.max(), self.model.nodeCount() - 1)

    def test_displacements_continuous(self):
        merged = self.model.getDisplacements(-1)
        for part, g in zip(self.model.parts, self.model.localToGlobal):
            np.testing.assert_allclose(merged[g], part.getDisplacements(-1), rtol=1e-14, atol=0)

    def test_stress_weighted_by_element_count(self):
        merged = self.model.getNodeData("S22")
        total = np.zeros(self.model.nodeCount())
        weight = np.zeros(self.model.nodeCount())
        for part, g in zip(self.model.parts, self.model.localToGlobal):
            w = np.bincount(np.asarray(part.connectivity), minlength=len(g))
            np.add.at(total, g, w * np.asarray(part.getNodeData("S22")))
            np.add.at(weight, g, w)
        np.testing.assert_allclose(merged, total / weight, rtol=1e-14)

    def test_node_groups(self):
        self.assertEqual(self.model.getNodeGroupNames(), ["x0", "x1", "y0", "y1"])
        x0 = self.model.getNodeGroup("x0")
        self.assertEqual(len(x0), 17)
        # The group nodes lie on one line, as 0-based node indices should.
        spread = np.ptp(self.model.getCoords(x0), axis=0)
        np.testing.assert_allclose(spread[:2], 0.0, atol=1e-12)


class CLITesting(unittest.TestCase):

    def run_cli(self, *args):
        with mock.patch.object(sys, "argv", ["h5tovtk", *args]), quiet():
            cli.main()

    def test_parse_cycles(self):
        self.assertEqual(cli.parseCycles("5"), [5])
        self.assertEqual(cli.parseCycles("1,5,10-12"), [1, 5, 10, 11, 12])
        self.assertEqual(cli.parseCycles("3, 1-2"), [1, 2, 3])
        self.assertIsNone(cli.parseCycles("all"))
        self.assertIsNone(cli.parseCycles("-1"))
        for bad in ("a", "5-3", "1,,2"):
            with self.assertRaises(argparse.ArgumentTypeError):
                cli.parseCycles(bad)

    def test_parallel_outdir_prefix_and_mode(self):
        with tempfile.TemporaryDirectory() as tmp:
            outdir = os.path.join(tmp, "new", "dir")
            self.run_cli(os.path.join(SCRIPT_DIR, "raasch8_16x128_p0.h5"),
                         "-o", outdir, "-p", "shell", "-m", "pieces")
            names = sorted(os.listdir(outdir))
            self.assertEqual(names, ["shell.pvd"] + [f"shell_p{k}_t1.vtu" for k in range(4)])

    def test_serial_cycle_selection(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.run_cli(os.path.join(SCRIPT_DIR, "pinched8.h5"), "-o", tmp, "-c", "2,4-5")
            names = sorted(f for f in os.listdir(tmp) if f.endswith(".vtu"))
            self.assertEqual(names, ["pinched8_t2.vtu", "pinched8_t4.vtu", "pinched8_t5.vtu"])

    def test_merge_is_default(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.run_cli(os.path.join(SCRIPT_DIR, "raasch8_16x128"), "-o", tmp)
            self.assertEqual(sorted(os.listdir(tmp)), ["raasch8_16x128.pvd", "raasch8_16x128_t1.vtu"])


class SingleFileTesting(unittest.TestCase):

    def test_saveAsVTU_returns_written_cycles_and_skips_pvd(self):
        with tempfile.TemporaryDirectory() as tmp, oscar(os.path.join(SCRIPT_DIR, "pinched8.h5")) as h5:
            with quiet():
                written = h5.saveAsVTU(prefix=os.path.join(tmp, "p"), cycles=[2, 3], pvd=False)
            self.assertEqual(written, [2, 3])
            self.assertFalse(os.path.exists(os.path.join(tmp, "p.pvd")))

    def test_index_arrays(self):
        with oscar(os.path.join(SCRIPT_DIR, "pinched8.h5")) as h5:
            h5.setCycle(1)
            group = h5.getNodeGroup("x0")
            self.assertEqual(h5.getCoords(group).shape, (len(group), 3))
            self.assertEqual(h5.getNodeData("S11", group).shape, (len(group),))
            self.assertEqual(h5.getDisplacements(np.array([0, 1])).shape, (2, 3))

    def test_node_groups_absent(self):
        with oscar(os.path.join(SCRIPT_DIR, "PeelTest.h5")) as h5:
            h5.setCycle(1)
            self.assertEqual(h5.getNodeGroupNames(), [])


if __name__ == '__main__':
    unittest.main()
