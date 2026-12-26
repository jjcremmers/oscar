"""Write rigid_objects.h5: a small result file with one rigid object of each type.

The file has the layout that Dawn writes: a flat mesh of 6 x 1 shell elements
and, above it, a plate, sphere, cylinder, cone, circle and line. In each of the
3 cycles the objects are 0.25 lower. Run from any folder:

    python test/make_rigid_objects.py
"""

import os

import h5py
import numpy as np

FILENAME = os.path.join(os.path.dirname(os.path.abspath(__file__)), "rigid_objects.h5")

# type, coordinates, dimensions (radii); a plate and a line have no dimensions
OBJECTS = [
    ("plate",    [[0.1, 0.1, 1], [0.9, 0.1, 1], [0.9, 0.9, 1], [0.1, 0.9, 1]], None),
    ("sphere",   [[1.5, 0.5, 1]], [0.4]),
    ("cylinder", [[2.5, 0.1, 1], [2.5, 0.9, 1]], [0.3]),
    ("cone",     [[3.5, 0.5, 0.7], [3.5, 0.5, 1.3]], [0.4, 0.15]),
    ("circle",   [[4.5, 0.5, 1]], [0.4]),
    ("line",     [[5.1, 0.1, 1], [5.9, 0.9, 1]], None),
]


def write(fileName=FILENAME):
    nCycles, nElem = 3, 6
    x = np.arange(nElem + 1.0)
    coordinates = np.array([[xi, yi, 0.0] for yi in (0.0, 1.0) for xi in x])
    first = np.arange(nElem)
    connectivity = np.column_stack((first, first + 1, first + nElem + 2, first + nElem + 1))

    with h5py.File(fileName, "w") as f:
        f.attrs["version"] = 1.0
        f.attrs["cycleCount"] = nCycles
        f["nodes/coordinates"] = coordinates
        f["nodes/nodeIDs"] = np.arange(1, len(coordinates) + 1)
        f["elements/connectivity"] = connectivity.ravel()
        f["elements/offsets"] = 4 * np.arange(1, nElem + 1)
        f["elements/elementIDs"] = np.arange(1, nElem + 1)
        f["elements/familyIDs"] = np.full(nElem, 4)

        for c in range(1, nCycles + 1):
            cycle = f.create_group(f"cycle{c}")
            cycle.attrs["cycle"] = c
            cycle["nodeData/displacements"] = np.zeros_like(coordinates)

            for i, (kind, points, radii) in enumerate(OBJECTS):
                group = cycle.create_group(f"rigidObjects/object{i}")
                group["objectID"] = i
                group["coordinates"] = np.array(points) - [0, 0, 0.25 * (c - 1)]
                if radii is not None:
                    group["dimensions"] = np.array(radii)
                # Text is stored as an array of character codes, as Dawn does.
                text = group.create_dataset("type", (), dtype=h5py.vlen_dtype(np.int8))
                text[()] = np.frombuffer(kind.encode(), dtype=np.int8)


if __name__ == "__main__":
    write()
    print("wrote", FILENAME)
