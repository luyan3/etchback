"""Local Tidy3D 2.13.0 grid check. Run python examples/tidy3d/check_mask.py data from Etchback."""
import csv
import sys
from pathlib import Path

import numpy as np
import tidy3d as td

PITCH = 0.032  # um
LO, HI = 1.44**2, 2.80**2
TOL = 1e-10


def make_sim(mask, refine, method):
    """Use the original 32 nm data for every query. Rows increase toward +y."""
    ny, nx = mask.shape

    def axis(n):
        return (np.arange(n) + 0.5 - n / 2) * PITCH

    eps = td.SpatialDataArray(
        np.where(mask.T[:, :, None], HI, LO),
        coords=dict(x=axis(nx), y=axis(ny), z=[0.0]),
    )
    h = PITCH / refine
    return td.Simulation(
        size=(nx * PITCH, ny * PITCH, h),  # one auxiliary z cell
        medium=td.CustomMedium(permittivity=eps, interp_method=method),
        grid_spec=td.GridSpec.uniform(dl=h),
        boundary_spec=td.BoundarySpec.all_sides(boundary=td.Periodic()),
        subpixel=False, run_time=1e-12,
    )


def sample(mask, refine, method):
    ny, nx = mask.shape
    sim = make_sim(mask, refine, method)
    out = sim.epsilon_on_grid(sim.grid, coord_key="centers", freq=td.C_0 / 1.55)
    assert out.dims == ("x", "y", "z") and out.shape == (nx*refine, ny*refine, 1)
    for coord, n in ((out.x, nx), (out.y, ny)):
        edges = np.linspace(-n * PITCH / 2, n * PITCH / 2, n * refine + 1)
        np.testing.assert_allclose(coord, (edges[1:] + edges[:-1]) / 2, atol=TOL, rtol=0)
    np.testing.assert_allclose(out.z, [0.0], atol=TOL)
    np.testing.assert_allclose(out.values.imag, 0, atol=TOL)
    return out.transpose("y", "x", "z").values[:, :, 0].real


def main(data):
    mask = np.loadtxt(data / "mask.csv", delimiter=",")
    assert mask.shape == (63, 32) and np.isin(mask, [0, 1]).all() and mask.sum() == 780
    with (data / "edits.csv").open(newline="") as f:
        edits = sorted(csv.DictReader(f), key=lambda e: -float(e["delta_T"]))
    edited = mask.copy()
    for rank in (1, 4):
        e = edits[rank - 1]
        edited[[int(e["row"]), int(e["mirror_row"])], int(e["column"])] = int(e["new_density"])
    assert np.argwhere(mask != edited).tolist() == [[13, 18], [28, 3], [34, 3], [49, 18]]
    assert edited.sum() == 776

    # A y reflection is invisible on both symmetric masks. Probe a single corner pixel.
    probe = mask.copy()
    probe[1, 2] = 1
    for refine in (1, 2):
        pitch_nm = 32 // refine
        for interp in ("nearest", "linear"):
            base, pair = (sample(m, refine, interp) for m in (mask, edited))
            gray = []
            for m, eps in ((mask, base), (edited, pair)):
                ref = m.repeat(refine, axis=0).repeat(refine, axis=1)
                gray.append(int(((eps > LO + TOL) & (eps < HI - TOL)).sum()))
                np.testing.assert_array_equal(eps > (LO + HI) / 2, ref)
                if interp == "nearest" or refine == 1:
                    np.testing.assert_allclose(eps, LO + (HI - LO) * ref, atol=TOL, rtol=0)
            if interp == "nearest":
                marked = sample(probe, refine, interp)
                rows, cols = np.where(abs(marked - base) > TOL)
                assert len(rows) == refine**2
                assert (rows // refine == 1).all() and (cols // refine == 2).all()
            changed = np.count_nonzero(abs(base - pair) > TOL)
            area = (base - pair).sum() * pitch_nm**2 / (HI - LO)
            np.testing.assert_allclose(area, 4096, rtol=0, atol=1e-8)
            if interp == "linear" and refine == 2:
                assert gray == [712, 744] and changed == 64
            else:
                assert gray == [0, 0] and changed == 4 * refine**2
            print(f"{pitch_nm} nm {interp:7s} gray={gray} changed={changed} area={area:.3f} nm^2")


if __name__ == "__main__":
    print("Tidy3D", td.__version__, "local cell-center permittivity only")
    main(Path(sys.argv[1] if len(sys.argv) > 1 else "data"))
