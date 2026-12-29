import base64
import csv
import json
from pathlib import Path

import numpy as np
import pytest
from threadpoolctl import threadpool_limits

from etchback import Splitter, seed_mask
from etchback.export import export

DATA = Path(__file__).resolve().parents[1] / "data"


def test_archive_rejects_existing_directory(tmp_path):
    with pytest.raises(FileExistsError, match="already exists"):
        export(tmp_path)


def test_atlas_matches_tabular_data_and_geometry():
    script = (DATA / "run.js").read_text(encoding="utf-8")
    data = json.loads(script.removeprefix("window.ETCHBACK=").strip().removesuffix(";"))
    with (DATA / "history.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == len(data["frames"]) == 82
    assert len(data["edits"]) == 1024
    assert data["checks"] == json.loads((DATA / "checks.json").read_text())
    assert data["checks"]["maxEditError"] < 1e-10
    assert data["checks"]["gradient"]["relativeError"] < 1e-6
    for row, frame in zip(rows, data["frames"]):
        assert float(row["T"]) == frame["T"]
        assert len(base64.b64decode(frame["density"])) == 32 * 63
        assert len(base64.b64decode(frame["gradient"])) == 32 * 63
        for key in ("real", "imag"):
            assert len(base64.b64decode(frame[key])) == data["meta"]["nx"] * data["meta"]["ny"]
    mask = np.loadtxt(DATA / "mask.csv", delimiter=",")
    pixels = np.frombuffer(base64.b64decode(data["frames"][-1]["density"]), dtype=np.uint8)
    np.testing.assert_array_equal(pixels.reshape(mask.shape) / 255, mask)


@pytest.mark.parametrize("refine", [1, 2])
def test_saved_binary_mask_independently_beats_seed_on_two_grids(refine):
    with threadpool_limits(limits=1):
        solver = Splitter(refine=refine)
        mask = np.loadtxt(DATA / "mask.csv", delimiter=",")
        assert np.isin(mask, [0, 1]).all()
        np.testing.assert_array_equal(mask, mask[::-1])
        trans = []
        for density in (seed_mask(), mask):
            rho = density.repeat(refine, axis=0).repeat(refine, axis=1)
            trans.append(solver.solve(rho, adjoint=False).transmission)
        assert trans[1] > 0.96
        assert trans[1] > trans[0] + 0.19
        results = json.loads((DATA / "checks.json").read_text())["sweep"]
        match = next(
            r for r in results if r["wavelength_nm"] == 1550 and r["grid_nm"] == 32 / refine
        )
        np.testing.assert_allclose(trans, [match["seed_T"], match["final_T"]], atol=1e-8)
