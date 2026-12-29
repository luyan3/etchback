import argparse
from pathlib import Path

from .export import export


def main():
    parser = argparse.ArgumentParser(description="Solve a splitter and rebuild the field atlas.")
    parser.add_argument("--out", type=Path, required=True, help="new directory for simulation data")
    parser.add_argument("--archive", action="store_true", help="include full-precision fields.npz")
    args = parser.parse_args()

    def report(step, frame):
        if frame.stage != "projected" or step % 10 == 0:
            print(
                f"{step:3d}  {frame.stage:10s}  T = {frame.solution.transmission:.6f}", flush=True
            )
        if frame.stage == "binary":
            print("Checking wavelength sweep, refined mesh and local edits...", flush=True)

    try:
        history = export(args.out, archive=args.archive, callback=report)
    except (OSError, ValueError, RuntimeError) as exc:
        parser.error(str(exc))
    print(f"Wrote {len(history)} frames to {args.out}")


if __name__ == "__main__":
    main()
