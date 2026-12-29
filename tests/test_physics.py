import numpy as np
import pytest
from threadpoolctl import threadpool_limits

from etchback import MaterialMap, Splitter, linear_edits, mirrored_edits, optimize, seed_mask
from etchback.solver import CONTRAST, N_CLAD


@pytest.fixture(scope="module", autouse=True)
def serial_blas():
    with threadpool_limits(limits=1):
        yield


@pytest.fixture(scope="module")
def solver():
    return Splitter()


def test_discrete_port_eigenproblem(solver):
    kh = 2 * np.pi * solver.h / solver.wavelength_um
    for mode, rail in [(solver.in_mode, solver.left), (solver.out_mode, solver.right)]:
        phi = mode.phi
        d2 = np.diff(np.pad(phi, 1), n=2)
        residual = d2 + (kh**2 * (N_CLAD**2 + CONTRAST * rail) - 4 * np.sin(mode.q / 2) ** 2) * phi
        assert np.linalg.norm(residual) < 1e-12
        assert phi @ phi == pytest.approx(1)
        np.testing.assert_allclose(phi, phi[::-1], atol=1e-14)


def test_mode_probe_separates_counterpropagating_fields(solver):
    m = solver.in_mode
    phase = np.exp(1j * m.q * (np.arange(solver.nx) - solver.probe_l))
    a, b = 0.51 + 0.6j, -0.23 + 0.11j
    field = m.phi[:, None] * (a * phase + b * np.conj(phase))
    assert solver._probe(m, solver.probe_l, 1) @ field.ravel() == pytest.approx(a)
    assert solver._probe(m, solver.probe_l, -1) @ field.ravel() == pytest.approx(b)


@pytest.mark.parametrize("wave", [1.50, 1.55, 1.60])
def test_straight_calibration(wave):
    device = Splitter(wave, straight=True)
    sol = device.solve(device.straight_guide(), adjoint=False)
    assert sol.gradient is None
    assert sol.incident == pytest.approx(1, abs=1e-7)
    assert sol.transmission == pytest.approx(1, abs=1e-7)
    assert sol.reflection < 1e-7


def test_reciprocity_and_even_field(solver):
    density = seed_mask()
    sol = solver.solve(density)
    rev = solver.solve(density, reverse=True, adjoint=False)
    assert 0.76 < sol.transmission < 0.78
    assert sol.reflection + sol.transmission < 1.0001
    assert sol.transmission == pytest.approx(rev.transmission, abs=3e-5)
    np.testing.assert_allclose(sol.field, sol.field[::-1], atol=1e-11)


@pytest.mark.parametrize("reverse", [False, True])
def test_physical_density_adjoint_on_asymmetric_device(solver, reverse):
    rng = np.random.default_rng(91)
    rho = rng.uniform(0.25, 0.75, solver.shape)
    solution = solver.solve(rho, reverse=reverse)
    maximum = np.unravel_index(np.argmax(abs(solution.gradient)), solver.shape)
    pixel = np.zeros(solver.shape)
    pixel[maximum] = 1.0

    def objective(x):
        return solver.solve(x, adjoint=False, reverse=reverse).transmission

    for direction in [pixel, rng.normal(size=solver.shape)]:
        step = 1e-5
        numeric = (objective(rho + step * direction) - objective(rho - step * direction)) / (
            2 * step
        )
        exact = np.sum(solution.gradient * direction)
        assert abs(exact) > 1e-7
        assert numeric == pytest.approx(exact, rel=2e-6, abs=5e-10)


@pytest.mark.parametrize("beta", [1, 6, 24])
def test_mirror_filter_projection_and_adjoint(solver, beta):
    material = MaterialMap(solver)
    rng = np.random.default_rng(211)
    v = rng.uniform(0.2, 0.8, np.prod(material.shape))
    direction = rng.normal(size=v.shape)
    direction[-material.shape[1] :] *= 1.3  # include the unpaired centreline
    density, pullback = material.project(v, beta)
    np.testing.assert_allclose(density, density[::-1], atol=1e-13)
    result = solver.solve(density)
    exact = pullback(result.gradient) @ direction

    def objective(variables):
        rho, _ = material.project(variables, beta)
        return solver.solve(rho, adjoint=False).transmission

    step = 1e-6
    numeric = (objective(v + step * direction) - objective(v - step * direction)) / (2 * step)
    assert abs(exact) > 1e-6
    assert numeric == pytest.approx(exact, rel=4e-6, abs=5e-9)


def test_exact_finite_edits_and_first_order_prediction(solver):
    mask = seed_mask().astype(np.uint8)
    gradient = solver.solve(mask).gradient
    predicted = linear_edits(mask, gradient)
    indices = np.array([0, 449, 530, 987, 1007, 1023])
    after = mirrored_edits(solver, mask, indices=indices)
    for index, updated in zip(indices, after):
        y, x = divmod(index, solver.shape[1])
        edited = mask.astype(float)
        edited[y, x] = edited[-1 - y, x] = 1 - mask[y, x]
        assert predicted[index] == pytest.approx(np.sum((edited - mask) * gradient))
        assert updated == pytest.approx(solver.solve(edited, adjoint=False).transmission, abs=2e-12)


def test_real_optimization_makes_progress(solver):
    frames, filtered = optimize(solver, schedule=[(1, 8)])
    assert frames[0].stage == "seed" and frames[-1].stage == "binary"
    assert all(f.stage == "projected" for f in frames[1:-1])
    assert frames[-2].solution.transmission > frames[0].solution.transmission + 0.1
    np.testing.assert_array_equal(frames[-1].density, filtered >= 0.5)


def test_invalid_parameters(solver):
    for key, value in [("refine", 0), ("absorber", 1), ("wavelength_um", np.nan)]:
        with pytest.raises(ValueError):
            Splitter(**{key: value})
    for density in [np.zeros((3, 2)), np.full(solver.shape, 1.2), np.full(solver.shape, np.nan)]:
        with pytest.raises(ValueError, match="density"):
            solver.solve(density)
    asymmetric = seed_mask()
    asymmetric[0, 0] = 1.0
    with pytest.raises(ValueError, match="mirror"):
        mirrored_edits(solver, asymmetric)
    with pytest.raises(ValueError, match="filter radius"):
        MaterialMap(solver, radius_um=0)
    with pytest.raises(ValueError, match="beta"):
        MaterialMap(solver).project(np.zeros(1024), beta=-1)
