# Benchmarks

`benchmark.py` times the main operations of Oscar on a synthetic model: a
cube of hexahedra, written once as a single result file and once split over
partitions as a parallel simulation writes it. The model is written to a
temporary folder and removed afterwards.

```bash
python benchmarks/benchmark.py                          # 60³ elements, 4 cycles, 8 partitions
python benchmarks/benchmark.py --size 40 --cycles 3 --parts 4
python benchmarks/benchmark.py --cycles 12 --only convert --jobs 2 4 8
```

To compare two versions, save the timings of one with `--json` and show them
next to the other with `--compare`. Put the older version first on
`PYTHONPATH`, for example after `git worktree add ../oscar-old <tag>`:

```bash
PYTHONPATH=../oscar-old python benchmarks/benchmark.py --json before.json
python benchmarks/benchmark.py --compare before.json
```

Steps that take less than about a second are run three times and the
shortest time is reported.

## Results

Oscar 2026.12 (before) and the performance work that follows it (after), on
a 16-core x86-64 machine under WSL 2 with Python 3.12, VTK 9.5, h5py 3.15 and
NumPy 2.4. Times in seconds.

Model of 226,981 nodes and 216,000 hexahedra, 4 cycles, 8 partitions:

| Step | Before | After | Speed-up |
|------|-------:|------:|---------:|
| single: buildGrid, all cycles | 0.712 | 0.156 | 4.5× |
| writeGrid, one cycle | 0.392 | 0.169 | 2.3× |
| single: saveAsVTU, all cycles | 2.319 | 0.821 | 2.8× |
| single: saveAsVTU, element group | 1.581 | 0.645 | 2.5× |
| single: 200 + 200 ID lookups | 244.376 | 0.036 | 6,878× |
| single: saveAsDat (dawn) | 1.447 | 0.397 | 3.6× |
| single: saveAsDat (pyfem) | 1.362 | 0.399 | 3.4× |
| parallel: open and merge mesh | 0.070 | 0.064 | 1.1× |
| parallel: merge all node fields | 0.388 | 0.203 | 1.9× |
| parallel: convert, merge | 3.417 | 1.140 | 3.0× |
| parallel: convert, pvtu | 3.572 | 1.577 | 2.3× |
| parallel: convert, pieces | 2.703 | 0.942 | 2.9× |
| parallel: convert, merge, -j 2 | 2.721 | 0.841 | 3.2× |
| parallel: convert, merge, -j 4 | 2.144 | 0.568 | 3.8× |

A VTU file of one cycle is 6.9 MB instead of 6.2 MB, because of the lower
compression level. On the result files in `test/` the difference is 0.5 to
10 %.

The same model with 12 cycles:

| Step | Before | After | Speed-up |
|------|-------:|------:|---------:|
| parallel: convert, merge | 9.426 | 3.605 | 2.6× |
| parallel: convert, pvtu | 10.317 | 4.840 | 2.1× |
| parallel: convert, pieces | 7.538 | 3.117 | 2.4× |
| parallel: convert, merge, -j 2 | 5.852 | 2.305 | 2.5× |
| parallel: convert, merge, -j 4 | 3.990 | 1.502 | 2.7× |
| parallel: convert, merge, -j 8 | 3.162 | 1.448 | 2.2× |

## What changed

- `getNodeIndex` and `getElemIndex` read the whole ID list and searched it in
  Python on every call. They now keep a sorted copy and search it.
- `buildCells` no longer sorts: it finds the element kinds with a count and
  places every cell directly. A mesh of one element kind, the usual case,
  takes a shortcut.
- VTU files are written with zlib level 1 instead of VTK's default level 5,
  which halves the write time.
- `saveAsDat` formats blocks of rows at once instead of writing every number
  separately. The output is byte for byte the same.
- Merging node fields of a parallel simulation adds the values of each
  partition directly instead of with `np.add.at`, and computes the weights
  once per mesh.
- A mesh that is stored per cycle is merged again only when it changes.
- `convert` reads the number of cycles from the files instead of opening and
  merging the model first.
- On Linux, `-j` starts its workers with fork, so they do not import VTK
  again; that took about a second per worker. With threads running, and on
  other platforms, the workers are still spawned.

Writing the compressed VTU files now takes about three quarters of the
conversion time.
