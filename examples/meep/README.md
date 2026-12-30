# Same projected Y, different edge derivatives

The seed splitter meets its straight leads exactly. Repeating the edge
weights or adding the fixed leads gives the same projected image to
roundoff. The derivative of the **sum of projected weights** with respect
to the free input-edge weight at `[x, y] = [0, 27]` changes by a factor of 2.17.

| Exterior used during filtering | Autograd | Backward difference |
| --- | ---: | ---: |
| Repeat the edge | 1.11703028 | 1.11703028 |
| Hold the leads fixed | 0.51458398 | 0.51458398 |

With the default nonperiodic `conic_filter`, perturbing the edge also
perturbs its exterior copies. In the second case, four extra samples on
each side place those copies outside the cone. The exterior contains a
fixed input guide, two fixed output guides and cladding. We crop back to
the original window before projecting. The script checks that the two
gradients agree everywhere off the outermost row and column of the seed.

This distinction matters when the edge weights can move. Meep's
[mode converter](https://github.com/NanoComp/meep/blob/966045650032154107a380480422ce4f6c24ced0/python/examples/adjoint_optimization/mode_converter.py#L65-L152)
fixes a border **inside** the design region. Here we keep that border free
and change only the exterior. Each weight is independent in this check.
For a tied mirror pair, add the two derivatives.

## Run

Run the example from this directory with Meep's Python adjoint package
and Autograd installed.

```sh
python port_edges.py
```

We tested the unmodified upstream
[filters.py](https://github.com/NanoComp/meep/blob/966045650032154107a380480422ce4f6c24ced0/python/adjoint/filters.py)
directly with Python 3.12, Autograd 1.9.1, NumPy 2.6.0 and SciPy 1.18.1.
To repeat that check with a local checkout of the linked revision, point
Python at its `python/adjoint` directory.

```sh
python -c "import sys; sys.path.insert(0, '/path/to/meep/python/adjoint'); import filters, port_edges; port_edges.check(filters)"
```

The array has 32 × 63 samples in x, y order at 32 nm pitch. Meep counts
both endpoints, so each filter span is the distance between the first
and last sample centres. The cone radius is 120 nm, with β = 12 and η = 0.5
for `tanh_projection`. A second-order backward difference with step 0.0001
keeps the perturbed weight within [0, 1].

As a separate check, we re-filter the [saved binary mask](../../data/mask.csv).
Its edges differ from the leads. The projections differ by more than
10⁻¹² at 191 samples, all in the first or last three columns. At a cutoff
of 0.5, 12 binary decisions change. This extra pass only tests the material
mapping. No Meep field solve or optical sensitivity calculation was run.
