/* One fresh time-domain solve, split at the optical periods for responsive UI. */
function timeBench(data, translate) {
  "use strict";
  const el = id => document.getElementById(id);
  const {setup, propagate} = compareSolvers(yeeKernel());
  const canvas = el("yee"), ctx = canvas.getContext("2d");
  const run = el("runTime"), select = el("sample"), steps = el("steps");
  const mask = data.frames.at(-1).density;
  const percent = v => (100 * v).toFixed(5) + "%";
  const t = translate;
  let selected, device, iterator, period, reference, T, handle;
  let running = false;

  function label() {
    el("edited").textContent = t("Edited", "改动后") + " (" + selected.column + ", " + selected.row + ")";
    run.textContent = running ? t("Pause", "暂停") :
      period === 72 ? t("Run again", "重新计算") :
      period ? t("Continue", "继续") : t("Run FDTD", "开始计算");
    el("period").textContent = period + " / 72 " + t("cycles", "周期");
    el("elapsed").value = period;
    el("elapsed").setAttribute("aria-label",t("Cycles simulated", "已计算周期"));
    const text = period ? t("Electric field, sampled once per cycle", "电场，每周期采样一次") :
      t("Core mask, 32 nm per cell", "芯层掩膜，每格 32 nm");
    el("phaseNote").textContent = text;
    canvas.setAttribute("aria-label", select.selectedOptions[0].textContent + " · " + text);
    el("stationary").textContent = percent(reference);
    el("transient").textContent = period === 72 ? percent(T) : "—";
    el("difference").textContent = period === 72 ?
      (100 * Math.abs(reference - T)).toFixed(5) + t(" pp", " 个百分点") : "—";
  }

  function render() {
    const {field, eps, nx, ct, pml} = device.grid;
    ctx.fillStyle = "#e9eeeb";
    ctx.fillRect(0, 0, canvas.width, canvas.height);
    ctx.beginPath();
    for (let y = 0; y < 84; y++) {
      let k = (ct + 42 - y) * nx + pml;
      for (let x = 0; x < 128; x++, k++) {
        const core = eps[k] > 5;
        if (period) {
          ctx.fillStyle = field[k] > 0 ? "#c01854" : "#173fa5";
          ctx.globalAlpha = Math.min(1, Math.abs(field[k]) / 1.25);
          ctx.fillRect(x * 5, y * 5, 5, 5);
          if (core !== (eps[k - nx] > 5)) {
            ctx.moveTo(x * 5, y * 5 + 5);
            ctx.lineTo(x * 5 + 5, y * 5 + 5);
          }
          if (core !== (eps[k + 1] > 5)) {
            ctx.moveTo(x * 5 + 5, y * 5);
            ctx.lineTo(x * 5 + 5, y * 5 + 5);
          }
        } else if (core) {
          ctx.fillStyle = "#1a3e4b";
          ctx.fillRect(x * 5, y * 5, 5, 5);
        }
      }
    }
    ctx.globalAlpha = 1;
    ctx.strokeStyle = "#182b32";
    ctx.lineWidth = 1.3;
    ctx.stroke();
    label();
  }

  function reset() {
    cancelAnimationFrame(handle);
    running = false;
    const geometry = select.value;
    const binary = Array.from({length: 63}, (_, j) =>
      Array.from(mask.slice(j * 32, (j + 1) * 32), x => x / 255));
    if (geometry === "edit") {
      for (const j of [selected.row, selected.mirror_row])
        binary[j][selected.column] = selected.new_density;
    }
    reference = {
      straight: data.checks.straight.T, seed: data.frames[0].T,
      final: data.frames.at(-1).T, edit: selected.T
    }[geometry];
    device = setup(geometry, +steps.value, binary);
    iterator = propagate(device, +steps.value);
    period = 0;
    render();
  }

  function advance() {
    const frame = iterator.next().value;
    period = frame.period;
    if (period === 72) {
      running = false;
      T = frame.results[2].T;
    } else {
      handle = requestAnimationFrame(advance);
    }
    render();
  }
  run.onclick = () => {
    if (period === 72) reset();
    running = !running;
    if (running) handle = requestAnimationFrame(advance);
    else cancelAnimationFrame(handle);
    label();
  };
  steps.onchange = select.onchange = reset;
  return function update(edit) {
    const changed = edit !== selected;
    selected = edit;
    if (!device || (changed && select.value === "edit")) reset();
    else label();
  };
}
