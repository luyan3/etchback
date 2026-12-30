# Etchback

[Open the field atlas](https://luyan3.github.io/etchback/?lang=en) · [中文交互页面](https://luyan3.github.io/etchback/?lang=zh) · [中文指南](docs/zh-CN.md) · [Derivation](docs/method.md) · [8 photonics labs · 硅光实验手册](https://luyan3.github.io/mzi-studio/labs/#etchback)

A 1 × 2 splitter has just **1.024 µm** to turn one guide into two. Etchback starts from a straight-sided Y, runs a discrete adjoint optimization, then measures the resulting binary mask on two grids.

At 1,550 nm, simulated power in the forward even output mode rose from **76.65% to 97.19%**. The calculation uses a two-dimensional scalar model of a silicon photonic device. The numbers describe this model and geometry.

[![Etchback showing the final electric field, projected transmission and a filmstrip of actual designs](docs/atlas.png)](https://luyan3.github.io/etchback/?lang=en)

## Try three experiments

1. **Replay the design.** Drag across the filmstrip or use the arrow keys on its slider. The first dip in transmission occurs when the binary Y passes through the density filter. Later frames sharpen the material boundary. The last jump is the hard threshold.
2. **Reveal the starting mask.** Select *Compare seed* and move the divider. Switch between electric field, intensity, density and sensitivity. *Phase* cycles the complex monochromatic field. Each design frame is a separate steady-state solve.
3. **Test a pixel.** Pick a cell in either map. Its mirror is flipped too, except on the centreline. Each edit starts from the unmodified final mask. Try *Sign reversal* to see when a derivative predicts the wrong direction for a full material change.

The readout below uses column 7 and rows 28 and 34, counting from zero. Removing those core cells gives a linear prediction of **+0.0391 percentage points**. The finite edit gives **−0.0286 percentage points**. Across all 1,024 independent edits, the two predictions differ in sign in 90 cases. Another 96 edits raise transmission in the discrete model, so the shipped binary mask still has room for improvement.

![Mirrored pixel test showing different signs for the gradient and finite material change](docs/probe-example.png)

[Compare all 66 pairs](https://luyan3.github.io/etchback/pairs/?lang=en) · [两处改动叠加后，透射率为什么反而下降？](https://luyan3.github.io/etchback/pairs/?lang=zh) · [Discuss the results](https://github.com/luyan3/etchback/issues/1)

The 12 best individual edits on the 32 nm grid each improve transmission on both grids. Combine them two at a time and 27 of 66 pairs fall below the original on the 32 nm grid, rising to 43 on the 16 nm grid. These counts are specific to the selected edits and this 1,550 nm model. After installation, run `python examples/pair_edits.py` to regenerate [pairs.csv](data/pairs.csv) by solving the original, singles and pairs on both grids.

## Reproduce the run

From the repository root in a Python 3.10+ environment, run

```sh
python -m pip install ".[test]"
python -m pytest -q
python -m etchback --out runs/local --archive
```

The CLI uses one BLAS thread. On the development CPU the full run took about 15 seconds, including the 16 nm grid checks and all pixel tests. Choose a fresh output directory. Drop `--archive` to omit the full-precision field arrays. The checked-in data used Python 3.12.10, NumPy 2.6.0, SciPy 1.18.1 and threadpoolctl 3.8.0. Different numerical libraries can change line-search decisions and thresholded pixels.

Open `index.html` directly in a recent browser with native gzip decompression (`DecompressionStream`). No build, network connection or background service is needed. To inspect a new run offline, copy `index.html`, `style.css`, `plots.js`, `atlas.js`, `time/` and `assets/` into a fresh folder and put your output directory beside them under the name `data/`.

### Solve one mask

```python
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from etchback import Splitter, seed_mask

mask = np.loadtxt(Path("data/mask.csv"), delimiter=",")
with threadpool_limits(limits=1):
    solver = Splitter(wavelength_um=1.55)
    baseline = solver.solve(seed_mask(), adjoint=False)
    result = solver.solve(mask)
    print(f"Seed {baseline.transmission:.4%}, final {result.transmission:.4%}")
    print(result.field.shape)  # (139, 164) complex field including absorbers
    print(result.gradient.shape)  # (63, 32) physical pixel derivatives dT/dρ
```

## Checks on the saved design

Only the 1,550 nm point on the 32 nm grid enters the optimization. The refined solve subdivides every pixel into four, holding physical geometry fixed. Both masks use the same guides and projection planes on each grid.

| Vacuum wavelength | Grid spacing | Binary Y | Optimized binary mask |
| --- | ---: | ---: | ---: |
| 1,500 nm | 32 nm | 77.72% | 95.69% |
| 1,500 nm | 16 nm | 77.13% | 95.96% |
| 1,550 nm | 32 nm | 76.65% | 97.19% |
| 1,550 nm | 16 nm | 76.08% | 97.10% |
| 1,600 nm | 32 nm | 75.59% | 96.29% |
| 1,600 nm | 16 nm | 75.03% | 96.02% |

The straight-guide control gives $|T-1|<3\times10^{-10}$. Reversing the ports changes final $T$ by $2.44\times10^{-6}$ or less. Thickening the absorbing layers from 18 to 24 cells changes it by less than $7\times10^{-6}$. The composed adjoint directional derivative agrees with a centred finite difference to a relative error of $8.42\times10^{-9}$ or less. Direct re-solves of four selected finite edits agree with the low-rank updates to within $7\times10^{-15}$ in $T$.

**Limits.** This is a scalar effective-index calculation with fixed indices 2.80 and 1.44. Symmetry enforces equal contributions to the target even mode. The model does not resolve vertical leakage, vector polarization, material dispersion or process tolerances. The filter smooths density but guarantees no minimum line width or gap. A foundry implementation would require stack-specific modelling, fabrication constraints and independent verification.

## Cross-check with Wavecut

[Run the time-domain check](https://luyan3.github.io/etchback/?lang=en#wavecut) with the same 32 nm grid, indices, launch and probe positions at 1,550 nm. The atlas above replays the saved frequency-domain solutions. The time-domain check starts from zero field and solves Maxwell's equations in 2D in your browser. Choose **Edited** to test the pixel selected above, or switch to the seed, final mask or straight guide. The image samples the same optical phase once per cycle.

The [Yee kernel](time/yee.js) is bundled from [Wavecut](https://github.com/luyan3/wavecut) so you can also run the comparison offline. From the repository root, `node time/compare.cjs` reconstructs the Y, loads `data/mask.csv`, and checks six cases. To use the kernel from a sibling checkout instead, run `node time/compare.cjs ../wavecut/yee.js`.

| Power in the forward target mode | Frequency domain | Yee, 80 steps per cycle | Yee, 160 steps per cycle |
| --- | ---: | ---: | ---: |
| Straight guide | 1.00000000 | 0.99999997 | 1.00000002 |
| Binary Y | 0.76650787 | 0.76641687 | 0.76648022 |
| Final binary mask | 0.97187807 | 0.97189198 | 0.97188537 |

After 24 carrier periods, the script demodulates three consecutive 16-period windows. The table uses the last one. The last two windows agree within 7 × 10⁻⁸ in transmission. The directional projection uses Wavecut’s peak-normalized modes and their power ratio. The two output rails share one even mode. The input monitor stays within 7 × 10⁻⁷ of unit launch power.

At 160 steps per cycle the largest absolute transmission difference between solvers is 2.77 × 10⁻⁵. The time update, absorbers and outer boundaries differ. This checks the shared two-dimensional discretization at one wavelength. It does not establish spatial convergence or predict fabricated performance.

## Check mask interpolation in Tidy3D

The [local grid check](examples/tidy3d/check_mask.py) samples the original 32 nm mask and [edits 1 + 4](https://luyan3.github.io/etchback/pairs/?grid=16&pair=1-4) with a Tidy3D `CustomMedium`. Run these optional examples from the repository root. They query permittivity locally without submitting a simulation.

```sh
uv run --no-project --python 3.12 --with tidy3d==2.13.0 python examples/tidy3d/check_mask.py data
uv run --no-project --python 3.12 --with tidy3d==2.13.0 python examples/tidy3d/yee_probe.py data
```

At 16 nm, nearest-neighbor and linear interpolation give the same thresholded mask and the same contrast-weighted removed area of 4,096 nm². The actual cell-center samples differ. With linear interpolation, 712 samples on the original mask and 744 after the edits have intermediate permittivity. Nearest-neighbor interpolation gives only the two input values.

The [second script](examples/tidy3d/yee_probe.py) compares each interior `Ex` interface with the midpoint of the two input y coordinates. On the 32 nm grid, 57 of 128 positions fell just above the midpoint in a local Tidy3D 2.13.0 run. Those same 57 picked the upper neighbor with `nearest`. The other 71 picked the lower one. The script reports the offsets so you can check the result on your machine.

Both checks use one auxiliary z cell and periodic boundaries. They only sample permittivity locally. Whether the [solver handles those nominal ties the same way](https://github.com/flexcompute/tidy3d/discussions/3401#discussioncomment-20908300) is still open.

## Filter the design edges with Meep

The [filter example](examples/meep) compares extending the edge samples with adding fixed waveguide leads. Both give the same projected Y at the starting point. Perturb a free input-edge weight and the derivative of the projected sum differs by a factor of 2.17. This check uses the Python filter module alone.

## Files to inspect

| File | What it contains |
| --- | --- |
| [history.csv](data/history.csv) | 82 states including the seed, 6 projection changes, 74 accepted optimization steps and the final binary cut |
| [mask.csv](data/mask.csv) | Headerless 63 × 32 core mask, with row 0 at the top and column 0 facing the input |
| [edits.csv](data/edits.csv) | Exact and linear changes for 1,024 independent mirror-preserving edits, in fractions of incident power |
| [spectrum.csv](data/spectrum.csv) | Mode transmission and reflection for both masks across wavelengths and grid sizes |
| [checks.json](data/checks.json) | Derivative, reciprocal excitation, straight guide, absorber, threshold and wavelength checks |
| [film.js](data/film.js) | Numerical metrics retain solver precision. The 8-bit display planes store the top half and centre row of each symmetric image, with frame differences compressed using gzip. |
| `fields.npz` | Optional local archive containing full-precision `field`, `density` and `gradient` by frame, plus the final pre-threshold `filtered` array |

The [method note](docs/method.md) derives the mode normalization, discrete adjoint and finite pixel updates. The [tests](tests/test_physics.py) exercise the adjoint in both propagation directions and through the mirror, filter and projection.

## License

[MIT](LICENSE) © 2026 luyan3.
