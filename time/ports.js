// Port projection for the Etchback geometry using the Wavecut Yee solver.
"use strict";
function compareSolvers({Grid, mode}) {
  const dx = .032, wavelength = 1.55, pml = 18;
  const eps = core => core ? 2.80 ** 2 : 1.44 ** 2;

  function setup(kind, steps, mask) {
    // Etchback's 128 × 103 non-PML nodes span 127 × 102 intervals.
    const grid = new Grid({
      width: 127 * dx, height: 102 * dx, launch: 5 * dx, dx, wavelength, pml,
      S: wavelength / (steps * dx), // exact integer number of samples per carrier period
      eps(x, y) {
        const col = Math.round(x / dx) - 48, offset = Math.round(y / dx);
        const d = Math.abs(offset);
        if (col < 0 || kind === "straight") return eps(d <= 4);
        if (col >= 32) return eps(Math.abs(d - 18) <= 4);
        if (kind === "seed") return eps(Math.abs(d - Math.round(18 * col / 31)) <= 4);
        return eps(d <= 31 && mask[31 - offset][col]);
      }
    });
    if (grid.nx !== 164 || grid.ny !== 139) throw new Error("Expected a 164 × 139 grid");
    const xi = pml + 18, xo = grid.nx - 1 - xi;
    const right = Array.from({length: grid.ny}, (_, j) => grid.eps[j * grid.nx + xo]);
    return {grid, xi, xo, out: mode(right, grid.omega, grid.S)};
  }

  function port(grid, x, m) {
    // Wavecut's eigenvectors have unit *peak*. The coefficient of a unit
    // incident mode is (u.E)/(u.u), with power given by m.power.
    const norm = m.u.reduce((sum, u) => sum + u * u, 0);
    let re = 0, im = 0, dRe = 0, dIm = 0;
    return {
      sample(cos, sin) {
        let e = 0, delta = 0;
        const {field, nx, ny} = grid;
        for (let j = 0, k = x; j < ny; j++, k += nx) {
          e += m.u[j] * field[k];
          delta += m.u[j] * (field[k + 1] - field[k - 1]);
        }
        re += cos * e; im += sin * e;
        dRe += cos * delta; dIm += sin * delta;
      },
      power(samples, sign) {
        // Recover the exp(-i omega t) phasor and split the two travelling
        // components as E/2 ± [E(x+h) - E(x-h)] / (4 i sin q).
        const f = sign / (4 * Math.sin(m.q)), a = 2 / (samples * norm);
        return a * a * ((re / 2 + f * dIm) ** 2 + (im / 2 - f * dRe) ** 2);
      }
    };
  }

  // Yield after each carrier period. The browser and Node use identical steps.
  function* propagate({grid, xi, xo, out}, steps) {
    const results = [];
    for (let period = 1; period <= 24; period++) {
      for (let n = 0; n < steps; n++) grid.step();
      yield {period, results};
    }
    for (let n = 0; n < 3; n++) {
      const left = port(grid, xi, grid.mode), right = port(grid, xo, out);
      const samples = 16 * steps;
      for (let k = 0; k < samples; k++) {
        grid.step();
        const phase = grid.tick * grid.omega;
        const cos = Math.cos(phase), sin = Math.sin(phase);
        left.sample(cos, sin);
        right.sample(cos, sin);
        if (k + 1 === samples) {
          // One forward supermode covers both rails. Normalize to the unit
          // launch, keeping measured incident power as a separate diagnostic.
          results.push({
            T: right.power(samples, 1) * out.power / grid.mode.power,
            R: left.power(samples, -1), incident: left.power(samples, 1)
          });
        }
        if ((k + 1) % steps === 0) yield {period: grid.tick / steps, results};
      }
    }
  }
  return {setup, propagate};
}
if (typeof module !== "undefined" && module.exports) module.exports = compareSolvers;
