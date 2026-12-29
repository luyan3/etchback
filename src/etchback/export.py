"""Rebuild the offline atlas from actual accepted optimization steps."""

from __future__ import annotations

import base64
import csv
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from threadpoolctl import threadpool_limits

from .design import MaterialMap, optimize
from .probe import linear_edits, mirrored_edits
from .solver import N_CLAD, N_CORE, Splitter


def _csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _quantized(a):
    values = np.rint(255 * np.clip(a, 0, 1)).astype(np.uint8)
    return base64.b64encode(values.tobytes()).decode("ascii")


def _signed(a, scale):
    codes = 128 + np.rint(127 * a / scale)
    return base64.b64encode(codes.astype(np.uint8).tobytes()).decode("ascii")


def _state(solver, frames):
    """Display copies only. Keep all metrics and validation at solver precision."""
    x, y = solver.source_x + 2, solver.y0 - 4
    cut = np.s_[y:-y, x:-x]
    height, width = solver.fixed[cut].shape
    scale = max(np.abs(f.solution.field[cut]).max() for f in frames)
    meta = {
        "nx": width,
        "ny": height,
        "x": solver.x0 - x,
        "y": solver.y0 - y,
        "width": solver.shape[1],
        "height": solver.shape[0],
        "pitchNm": solver.h * 1000,
        "wavelengthNm": solver.wavelength_um * 1000,
        "incidentScale": float(scale / solver.in_mode.phi.max()),
        "fixed": _quantized(solver.fixed[cut]),
        "ports": [solver.probe_l - x, solver.probe_r - x],
        "nCore": N_CORE,
        "nClad": N_CLAD,
    }
    history, visuals = [], []
    for number, frame in enumerate(frames):
        sol = frame.solution
        field = sol.field[cut]
        grad_scale = np.abs(sol.gradient).max()
        row = {
            "frame": number,
            "stage": frame.stage,
            "beta": frame.beta,
            "T": sol.transmission,
            "R": sol.reflection,
            "incident": sol.incident,
            "gray": float(4 * np.mean(frame.density * (1 - frame.density))),
        }
        history.append(row)
        visuals.append(
            {
                **row,
                "density": _quantized(frame.density),
                "real": _signed(field.real, scale),
                "imag": _signed(field.imag, scale),
                "gradient": _signed(sol.gradient, grad_scale),
                "gradScale": float(grad_scale),
            }
        )
    return {"meta": meta, "frames": visuals}, history


def gradient_check(solver):
    """Check the composed derivative through mirror, filter and projection."""
    material = MaterialMap(solver)
    rng = np.random.default_rng(23)
    v = rng.uniform(0.25, 0.75, np.prod(material.shape))
    direction = rng.normal(size=v.shape)
    step = 1e-5
    density, pullback = material.project(v, 3)
    gradient = pullback(solver.solve(density).gradient)

    def objective(x):
        rho, _ = material.project(x, 3)
        return solver.solve(rho, adjoint=False).transmission

    adjoint = float(gradient @ direction)
    numeric = (objective(v + step * direction) - objective(v - step * direction)) / (2 * step)
    return {
        "step": step,
        "adjoint": adjoint,
        "finiteDifference": numeric,
        "relativeError": abs(adjoint - numeric) / max(abs(adjoint), abs(numeric), 1e-14),
    }


def _performance(solver, seed, final, filtered):
    reference = Splitter(straight=True)
    straight = reference.solve(reference.straight_guide(), adjoint=False)
    check = {
        "gradient": gradient_check(solver),
        "straight": {"T": straight.transmission, "R": straight.reflection},
        "reverseT": solver.solve(final, adjoint=False, reverse=True).transmission,
        "thickerPmlT": Splitter(absorber=24).solve(final, adjoint=False).transmission,
        "threshold": [],
        "sweep": [],
    }
    for level in (0.42, 0.45, 0.48, 0.50, 0.52, 0.55, 0.58):
        t = solver.solve((filtered >= level).astype(float), adjoint=False).transmission
        check["threshold"].append({"threshold": level, "T": t})
    for refine, wavelengths in [(1, range(1500, 1601, 5)), (2, (1500, 1550, 1600))]:
        for wave in wavelengths:
            trial = Splitter(wave / 1000, refine=refine)
            row = {"wavelength_nm": wave, "grid_nm": trial.h * 1000}
            for name, density in [("seed", seed), ("final", final)]:
                subdivided = density.repeat(refine, 0).repeat(refine, 1)
                result = trial.solve(subdivided, adjoint=False)
                row[name + "_T"] = result.transmission
                row[name + "_R"] = result.reflection
            check["sweep"].append(row)
    return check


def _probe(solver, frame):
    mask, solution = frame.density, frame.solution
    exact = mirrored_edits(solver, mask)
    estimate = linear_edits(mask, solution.gradient)
    rows = []
    for index, t in enumerate(exact):
        y, x = divmod(index, mask.shape[1])
        rows.append(
            {
                "row": y,
                "column": x,
                "mirror_row": len(mask) - 1 - y,
                "new_density": int(1 - mask[y, x]),
                "T": float(t),
                "delta_T": float(t - solution.transmission),
                "linear_delta_T": float(estimate[index]),
            }
        )
    errors = []
    for index in (0, np.argmax(exact), np.argmin(exact), len(exact) - 1):
        edited = mask.copy()
        y, x = divmod(index, mask.shape[1])
        edited[y, x] = edited[-1 - y, x] = 1 - mask[y, x]
        direct = solver.solve(edited, adjoint=False).transmission
        errors.append(abs(direct - exact[index]))
    return rows, float(max(errors))


def _pack(data):
    """Pack the existing 8-bit display planes losslessly, channel by channel."""
    packed = bytearray()
    for key in ("density", "real", "imag", "gradient"):
        width = data["meta"]["nx" if key in ("real", "imag") else "width"]
        previous = 0
        for frame in data["frames"]:
            codes = np.frombuffer(base64.b64decode(frame.pop(key)), dtype=np.uint8)
            rows = codes.reshape(-1, width)
            if not np.array_equal(rows, rows[::-1]):
                raise ValueError("Symmetric replay requires mirror-symmetric display planes")
            half = rows[: (len(rows) + 1) // 2]
            packed.extend((half - previous).tobytes())
            previous = half
    data["images"] = base64.b64encode(gzip.compress(packed, mtime=0)).decode("ascii")
    payload = json.dumps(data, separators=(",", ":"), allow_nan=False)
    return "window.ETCHBACK=" + payload + ";\n"


def _run(folder, archive, callback):
    solver = Splitter()
    frames, filtered = optimize(solver, callback=callback)
    data, history = _state(solver, frames)
    seed, final = frames[0].density, frames[-1].density
    checks = _performance(solver, seed, final, filtered)
    probes, error = _probe(solver, frames[-1])
    checks["maxEditError"] = error
    data.update(checks=checks, edits=probes)
    _csv(folder / "history.csv", history)
    _csv(folder / "spectrum.csv", checks["sweep"])
    _csv(folder / "edits.csv", probes)
    np.savetxt(folder / "mask.csv", final, delimiter=",", fmt="%d")
    (folder / "checks.json").write_text(
        json.dumps(checks, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    (folder / "film.js").write_text(_pack(data), encoding="utf-8")
    if archive:
        np.savez_compressed(
            folder / "fields.npz",
            filtered=filtered,
            density=np.stack([f.density for f in frames]),
            field=np.stack([f.solution.field for f in frames]),
            gradient=np.stack([f.solution.gradient for f in frames]),
        )
    return history


def export(output: Path | str, *, archive=False, callback=None):
    """Write a fresh run. BLAS is limited to one thread throughout."""
    output = Path(output)
    if output.exists():
        raise FileExistsError(f"{output} already exists. Choose a new folder.")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as stage, threadpool_limits(limits=1):
        bundle = Path(stage) / "run"
        bundle.mkdir()
        history = _run(bundle, archive, callback)
        bundle.rename(output)
    return history
