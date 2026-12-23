"""Convert the pinched8 sample files to VTU and check the result."""

import contextlib
import io
import os
import tempfile
import unittest

import vtk

from oscar import oscar

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


class PinchedVTUTesting(unittest.TestCase):

    def convert(self, name, cycle=1):
        h5file = oscar(os.path.join(SCRIPT_DIR, name + ".h5"))
        self.addCleanup(h5file.f.close)

        with tempfile.TemporaryDirectory() as tmp:
            prefix = os.path.join(tmp, name)
            with contextlib.redirect_stdout(io.StringIO()):
                h5file.saveAsVTU(prefix, cycles=cycle)

            self.assertTrue(os.path.exists(prefix + ".pvd"))

            reader = vtk.vtkXMLUnstructuredGridReader()
            reader.SetFileName(prefix + "_t%d.vtu" % cycle)
            reader.Update()
            return reader.GetOutput()

    def test_full_reduced_and_stateonly_files(self):
        for name in ["pinched8", "pinched8_reduced", "pinched8_stateonly"]:
            with self.subTest(name=name):
                grid = self.convert(name, cycle=5)
                self.assertEqual(grid.GetNumberOfPoints(), 578)
                self.assertEqual(grid.GetNumberOfCells(), 256)
                self.assertIsNotNone(grid.GetPointData().GetArray("displacements"))


if __name__ == '__main__':
    unittest.main()
