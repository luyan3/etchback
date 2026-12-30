"""Run `python examples/pair_edits.py` to regenerate data/pairs.csv at 1550 nm."""

import csv
import sys
from itertools import combinations
from pathlib import Path
from typing import NamedTuple

import numpy as np
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
sys.path.insert(0, str(ROOT / "src"))
from etchback import Splitter


class Edit(NamedTuple):
    row: int
    col: int
    mirror: int
    new: int


def main():
    mask = np.loadtxt(DATA / "mask.csv", delimiter=",")
    # Keep the original 32 nm ranking on both grids. Ranks start at one.
    with (DATA / "edits.csv").open(encoding="utf-8", newline="") as f:
        ranked = sorted(csv.DictReader(f), key=lambda d: -float(d["delta_T"]))[:12]
    keys = ("row", "column", "mirror_row", "new_density")
    edits = [Edit(*(int(d[k]) for k in keys)) for d in ranked]
    with (DATA / "spectrum.csv").open(encoding="utf-8", newline="") as f:
        baseline = {
            float(d["grid_nm"]): float(d["final_T"])
            for d in csv.DictReader(f)
            if float(d["wavelength_nm"]) == 1550
        }

    def solve(solver, *changes):
        # Apply each edit on the original mask. Subdivision preserves its physical area.
        layout = mask.copy()
        for e in changes:
            layout[[e.row, e.mirror], e.col] = e.new
        n = solver.refine
        refined = layout.repeat(n, axis=0).repeat(n, axis=1)
        return solver.solve(refined, adjoint=False).transmission

    rows = []
    with threadpool_limits(limits=1):
        for grid in (32, 16):
            solver = Splitter(wavelength_um=1.55, refine=32 // grid)
            t0 = solve(solver)
            singles = [solve(solver, e) for e in edits]
            np.testing.assert_allclose(t0, baseline[grid], rtol=0, atol=1e-10)
            if grid == 32:
                expected = [float(d["T"]) for d in ranked]
                np.testing.assert_allclose(singles, expected, rtol=0, atol=1e-10)
            for i, j in combinations(range(len(edits)), 2):
                a, b = edits[i], edits[j]
                tab = solve(solver, a, b)
                rows.append((grid, i + 1, j + 1, *a, *b, t0, singles[i], singles[j], tab))
            print(f"Finished {grid} nm grid", flush=True)

    with (DATA / "pairs.csv").open("w", encoding="utf-8", newline="") as f:
        f.write(
            "grid_nm,rank_a,rank_b,row_a,col_a,mirror_a,new_a,"
            "row_b,col_b,mirror_b,new_b,t0,ta,tb,tab\n"
        )
        writer = csv.writer(f, lineterminator="\n")
        writer.writerows(sorted(rows, key=lambda row: row[1:3]))


if __name__ == "__main__":
    main()
