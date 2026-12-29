"use strict";
// Run from Etchback: node time/compare.cjs [optional/path/to/wavecut/yee.js]
const fs = require("node:fs");
const path = require("node:path");
const assert = require("node:assert/strict");
const root = path.join(__dirname, "..");
const kernel = process.argv[2] ? path.resolve(process.argv[2]) : "./yee.js";
const {setup, propagate} = require("./ports.js")(require(kernel));
const read = name => fs.readFileSync(path.join(root, "data", name), "utf8");
const mask = read("mask.csv").trim().split(/\r?\n/).map(row => row.split(",").map(Number));
if (mask.length !== 63 || mask.some(r => r.length !== 32 || r.some(v => v !== 0 && v !== 1)))
  throw new Error("Expected a binary 63 by 32 mask");
const checks = JSON.parse(read("checks.json"));
const ref = checks.sweep.find(row => row.wavelength_nm === 1550 && row.grid_nm === 32);
const target = {straight: checks.straight, seed: {T: ref.seed_T, R: ref.seed_R},
                final: {T: ref.final_T, R: ref.final_R}};

function solve(kind, steps) {
  const device = setup(kind, steps, mask);
  let windows;
  for (const frame of propagate(device, steps)) windows = frame.results;
  return windows;
}

console.log("device,steps_per_cycle,T24_40,T40_56,T56_72,R56_72,input56_72,FDFD_T,FDFD_R,abs_delta_T");
for (const steps of [80, 160]) {
  for (const kind of ["straight", "seed", "final"]) {
    const [early, middle, last] = solve(kind, steps);
    const reference = target[kind];
    const dT = Math.abs(last.T - reference.T);
    const data = [early.T, middle.T, last.T, last.R, last.incident, reference.T, reference.R, dT];
    console.log([kind, steps, ...data.map(x => x.toPrecision(10))].join(","));
    // Regression tolerances for these fixtures, not numerical error bounds.
    assert.ok(Math.abs(last.incident - 1) < 1e-5, "input mode normalization");
    assert.ok(Math.abs(middle.T - last.T) < 1e-5, "late windows disagree");
    assert.ok(dT < (kind === "straight" ? 1e-5 : 2e-4), "transmission mismatch");
    assert.ok(Math.abs(last.R - reference.R) < 5e-5, "reflection mismatch");
  }
}
