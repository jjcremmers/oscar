"""Render the example images of the documentation.

Converts the 4-partition sample test/raasch8_16x128_p*.h5 to a merged VTU file
and renders it with VTK, and renders the objects of test/rigid_objects.h5. Run from the repository root:

    python doc/images/make_images.py
"""

import contextlib
import io
import os
import sys
import tempfile

import vtk

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

from oscar import RIGID_TYPES, convert, oscar  # noqa: E402

SAMPLE = os.path.join(ROOT, "test", "raasch8_16x128")
RIGID_SAMPLE = os.path.join(ROOT, "test", "rigid_objects.h5")
OUTDIR = os.path.dirname(os.path.abspath(__file__))
SIZE = (900, 520)
PARTITION_COLORS = [(0.12, 0.47, 0.71), (1.0, 0.50, 0.05), (0.17, 0.63, 0.17), (0.84, 0.15, 0.16)]
RIGID_COLORS = PARTITION_COLORS + [(0.58, 0.40, 0.74), (0.55, 0.34, 0.29)]


def read(path):
    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(path)
    reader.Update()
    return reader.GetOutput()


def partition_lut(n):
    lut = vtk.vtkLookupTable()
    lut.SetNumberOfTableValues(n)
    for i in range(n):
        lut.SetTableValue(i, *PARTITION_COLORS[i % len(PARTITION_COLORS)], 1.0)
        lut.SetAnnotation(vtk.vtkVariant(i), f"rank {i}")
    lut.SetTableRange(0, n - 1)
    lut.IndexedLookupOn()
    lut.Build()
    return lut


def field_lut(scalar_range):
    lut = vtk.vtkLookupTable()
    lut.SetHueRange(0.667, 0.0)
    lut.SetNumberOfTableValues(256)
    lut.SetTableRange(*scalar_range)
    lut.Build()
    return lut


def actor(grid, array, cell, lut):
    geometry = vtk.vtkDataSetSurfaceFilter()
    geometry.SetInputData(grid)
    mapper = vtk.vtkDataSetMapper()
    mapper.SetInputConnection(geometry.GetOutputPort())
    if cell:
        mapper.SetScalarModeToUseCellFieldData()
    else:
        mapper.SetScalarModeToUsePointFieldData()
    mapper.SelectColorArray(array)
    mapper.SetLookupTable(lut)
    mapper.UseLookupTableScalarRangeOn()
    mapper.ScalarVisibilityOn()
    a = vtk.vtkActor()
    a.SetMapper(mapper)
    a.GetProperty().EdgeVisibilityOn()
    a.GetProperty().SetEdgeColor(0.35, 0.35, 0.35)
    a.GetProperty().SetLineWidth(0.4)
    return a


def scalar_bar(lut, title):
    bar = vtk.vtkScalarBarActor()
    bar.SetLookupTable(lut)
    bar.SetTitle(title)
    bar.SetNumberOfLabels(5)
    bar.SetOrientationToHorizontal()
    bar.SetPosition(0.2, 0.06)
    bar.SetWidth(0.6)
    bar.SetHeight(0.14)
    bar.SetBarRatio(0.3)
    bar.UnconstrainedFontSizeOn()
    for prop, size in ((bar.GetTitleTextProperty(), 18), (bar.GetLabelTextProperty(), 15),
                       (bar.GetAnnotationTextProperty(), 15)):
        prop.SetColor(0.1, 0.1, 0.1)
        prop.SetFontSize(size)
        prop.ShadowOff()
        prop.ItalicOff()
        prop.BoldOff()
    return bar


def render(a, bar, title, fileName, elevation=50):
    renderer = vtk.vtkRenderer()
    renderer.SetBackground(1, 1, 1)
    renderer.AddActor(a)
    renderer.AddViewProp(bar)

    lights = vtk.vtkLightKit()
    lights.AddLightsToRenderer(renderer)

    text = vtk.vtkTextActor()
    text.SetInput(title)
    text.GetTextProperty().SetFontSize(22)
    text.GetTextProperty().SetColor(0.1, 0.1, 0.1)
    text.SetPosition(15, SIZE[1] - 40)
    renderer.AddViewProp(text)

    renderer.ResetCamera()
    camera = renderer.GetActiveCamera()
    camera.Elevation(elevation)
    camera.Zoom(1.3)
    renderer.ResetCameraClippingRange()

    window = vtk.vtkRenderWindow()
    window.SetOffScreenRendering(1)
    window.SetSize(*SIZE)
    window.AddRenderer(renderer)
    window.Render()

    image = vtk.vtkWindowToImageFilter()
    image.SetInput(window)
    image.Update()
    writer = vtk.vtkPNGWriter()
    writer.SetFileName(os.path.join(OUTDIR, fileName))
    writer.SetInputConnection(image.GetOutputPort())
    writer.Write()
    print("wrote", os.path.join(OUTDIR, fileName))


def render_rigid_objects():
    with oscar(RIGID_SAMPLE) as model:
        mesh, objects = model.buildGrid(), model.buildRigidGrid()

    lut = vtk.vtkLookupTable()
    lut.SetNumberOfTableValues(len(RIGID_TYPES))
    for i, name in enumerate(RIGID_TYPES):
        lut.SetTableValue(i, *RIGID_COLORS[i], 1.0)
        lut.SetAnnotation(vtk.vtkVariant(i), name)
    lut.IndexedLookupOn()
    lut.Build()

    solids = actor(objects, "objectType", True, lut)
    solids.GetProperty().EdgeVisibilityOff()
    solids.GetProperty().SetLineWidth(4)

    ground = actor(mesh, "", True, lut)
    ground.GetMapper().ScalarVisibilityOff()
    ground.GetProperty().SetColor(0.85, 0.85, 0.85)

    both = vtk.vtkAssembly()
    both.AddPart(ground)
    both.AddPart(solids)
    both.RotateX(-65)
    render(both, scalar_bar(lut, "objectType"),
           "One rigid object of each type, colored by 'objectType'", "rigid_objects.png",
           elevation=0)


def main():
    with tempfile.TemporaryDirectory() as tmp:
        with contextlib.redirect_stdout(io.StringIO()):
            convert(SAMPLE, mode="merge", outPrefix=os.path.join(tmp, "merged"))
        merged = read(os.path.join(tmp, "merged_t1.vtu"))

    lut = partition_lut(4)
    render(actor(merged, "partition", True, lut), scalar_bar(lut, "partition"),
           "Merged mesh of 4 partition files, colored by 'partition'",
           "parallel_partitions.png")

    s22 = merged.GetPointData().GetArray("S22").GetRange()
    lut = field_lut(s22)
    render(actor(merged, "S22", False, lut), scalar_bar(lut, "S22"),
           "Merged S22 field, continuous across partition boundaries",
           "parallel_merged_s22.png")

    render_rigid_objects()


if __name__ == "__main__":
    main()
