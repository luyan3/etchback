// Reconstruct the 8-bit display arrays. Mirror rows only after integrating
// the changes over time. Uint8 arithmetic wraps in the same way as NumPy.
async function unpackAtlas({images, meta, frames}) {
  const bytes = Uint8Array.from(atob(images), c => c.charCodeAt(0));
  const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
  const deltas = new Uint8Array(await new Response(stream).arrayBuffer());
  let offset = 0;
  for (const key of ['density', 'real', 'imag', 'gradient']) {
    const field = key === 'real' || key === 'imag';
    const w = field ? meta.nx : meta.width;
    const h = field ? meta.ny : meta.height;
    const size = w * Math.ceil(h / 2);
    const half = new Uint8Array(size);
    for (const frame of frames) {
      for (let i = 0; i < size; i++) half[i] += deltas[offset++];
      const plane = frame[key] = new Uint8Array(w * h);
      plane.set(half);
      for (let i = 0; i < Math.floor(h / 2); i++)
        plane.set(half.subarray(i * w, (i + 1) * w), (h - 1 - i) * w);
    }
  }
  if (offset !== deltas.length) throw new Error("Unexpected field payload length");
}

(async () => {
  'use strict';
  const $ = id => document.getElementById(id);
  const all = selector => [...document.querySelectorAll(selector)];
  const data = window.ETCHBACK;
  await unpackAtlas(data);
  document.querySelector("main").hidden = false;
  const {frames, edits, checks, meta} = data;
  const last = frames.length - 1;
  const requested = new URLSearchParams(location.search).get('lang');
  let zh = requested ? requested === 'zh' : navigator.language.startsWith('zh');
  const t = (en, cn) => zh ? cn : en;
  const plates = makePlates(data,t);
  const updateCheck = timeBench(data,t);
  const pct = n => (100*n).toFixed(2)+'%';
  const signed = (n,places=2) => (n>0?'+':n<0?'−':'')+Math.abs(100*n).toFixed(places);
  const pp = () => t(' pp',' 个百分点');
  let current=last, mode='field', phase=0;
  let edges=true, compare=false, phaseRunning=false;
  let movie=0, phaseHandle=0;
  const best = edits.reduce((a,b)=>a.delta_T>b.delta_T?a:b);
  const worst = edits.reduce((a,b)=>a.delta_T<b.delta_T?a:b);
  const reversal = edits.filter(e=>e.delta_T*e.linear_delta_T<0).sort((a,b)=>
    Math.abs(b.delta_T*b.linear_delta_T)-Math.abs(a.delta_T*a.linear_delta_T))[0];
  let editIndex = edits.indexOf(reversal || worst);
  const ranges = [$('scrub'),$('traceRange')];
  for (const range of ranges) range.max=last;

  function describe() {
    updateCheck(edits[editIndex]);
    const frame = frames[current];
    const descriptions = {
      field: t('Red and blue mark opposite signs of the electric field. Select Phase to see a cycle at 1,550 nm.',
               '红、蓝代表电场的正负。点“相位”可以查看 1550 nm 单色场在一个周期内的变化。'),
      power: t('The intensity is |E|² relative to the peak incident intensity. Use the mode projection to read transmitted power.',
               '图中是相对入射峰值归一化的 |E|²。右侧透射率来自输出端的模式投影。'),
      mask: t('Dark pixels are the high-index core. Intermediate shades interpolate permittivity during optimization. The last frame applies a hard threshold.',
              '深色表示高折射率芯层。中间帧按灰度插值介电常数，最后一帧用 0.5 阈值转成二值掩膜。'),
      gradient: t('Red means a local rise in density would increase transmission to first order. Blue predicts a decrease. Try a finite change in Pixel test.',
                  '红色区域增大材料密度，线性近似下透射率会提高。蓝色区域则相反。试试“改一个像素”，看看整格翻转会怎样。')
    };
    const cap = {
      field:'Re(E) / E₀',
      power:'|E|² / E₀²',
      mask:t('Density ρ','材料密度 ρ'),
      gradient:'∂T / ∂ρ  (×10⁻³)',
      probe:'32 nm × 32 nm'
    };
    $('legend').textContent = cap[mode];
    $('caption').textContent = compare ?
      t('Drag the divider. The left side stays on the initial Y junction. The right side follows the selected frame.',
        '拖动分界线。左侧固定显示初始 Y 形分束器，右侧显示所选帧。') : descriptions[mode] || '';
    $('stage').textContent = frame.stage==='seed' ? t('Initial Y junction','初始 Y 形分束器') :
      frame.stage==='binary' ? t('Final binary mask','最终二值掩膜') :
      t('Projected density, β = ','投影密度，β = ')+frame.beta;
    $('transmission').textContent = pct(frame.T);
    $('reflection').textContent = pct(frame.R);
    $('gain').textContent = signed(frame.T-frames[0].T)+pp();
    $('gain').style.color = frame.T<frames[0].T?'var(--rose)':'var(--green)';
    $('counter').textContent = String(current).padStart(2,'0')+' / '+last;
    $('prev').disabled = current===0;
    $('next').disabled = current===last;
    $('playhead').style.left = 100*current/last+'%';
    for(const range of ranges) {
      range.value = current;
      range.setAttribute('aria-valuetext', t('Frame ','第 ')+current+t(', transmission ',' 帧，透射率 ')+pct(frame.T));
    }
    if (mode==='probe') {
      const selected = edits[editIndex];
      $('delta').textContent = signed(selected.delta_T,4);
      $('delta').style.color = selected.delta_T<0 ? 'var(--blue)':'var(--rose)';
      $('prediction').textContent = signed(selected.linear_delta_T,4)+pp();
      $('after').textContent = pct(selected.T);
      const rows = selected.row===selected.mirror_row ? selected.row : selected.row+' / '+selected.mirror_row;
      const action = selected.new_density ? t('Add core','填入芯层') : t('Remove core','去除芯层');
      $('selectedCell').textContent = action+t(' at x = ','，x = ')+selected.column+t(', y = ','，y = ')+rows;
    }
  }
  function draw() {
    if (mode==='probe') plates.probe(editIndex);
    else plates.field(current,mode,phase,edges,compare?Number($('cut').value)/100:0);
    if (!$('cursor').hidden) inspectPixel();
  }
  function refresh() {
    const probe = mode==='probe';
    for(const b of all('[data-mode]')) b.setAttribute('aria-pressed',String(b.dataset.mode===mode));
    $('fieldPlate').classList.toggle('is-probe',probe);
    $('diagram').tabIndex = probe?0:-1;
    $('diagram').setAttribute('role',probe?'application':'img');
    $('diagram').setAttribute('aria-label',probe?
      t('Mirrored pixel edit. Move with arrow keys.','镜像像素改动，用方向键移动'):
      document.querySelector('[data-mode][aria-pressed="true"]').textContent);
    $('readout').hidden = $('normalTools').hidden = probe;
    $('editReadout').hidden = $('probeTools').hidden = !probe;
    $('oscillate').hidden = mode!=='field';
    $('edges').hidden = mode==='mask';
    $('surprise').hidden = !reversal;
    $('oscillate').setAttribute('aria-pressed',String(phaseRunning));
    $('edges').setAttribute('aria-pressed',String(edges));
    $('compare').setAttribute('aria-pressed',String(compare));
    $('cut').hidden = !compare || probe;
    describe();
    draw();
    if (!probe) plates.history(current);
  }
  function showFrame(index) {
    current = Math.max(0,Math.min(last,index));
    if (mode==='probe') mode='field';
    refresh();
  }
  function cyclePhase(time) {
    phase = time*Math.PI/2200;
    draw();
    if (phaseRunning) phaseHandle=requestAnimationFrame(cyclePhase);
  }
  function setPhase(on) {
    cancelAnimationFrame(phaseHandle);
    phaseRunning=on;
    if (on) phaseHandle=requestAnimationFrame(cyclePhase);
    else phase=0;
    refresh();
  }
  function playLabel() {
    const button=$('play');
    button.querySelector('path').setAttribute('d',movie?'M3 2H9V20H3ZM13 2H19V20H13Z':'M3 2L20 11L3 20Z');
    button.querySelector('span').textContent = movie?t('Pause','暂停') :
      current===last?t('Replay','重播'):t('Play','播放');
  }
  function pause() {
    clearInterval(movie);
    movie=0;
    playLabel();
  }
  function seek(frame) {
    pause();
    showFrame(frame);
    playLabel();
  }
  function toggleMovie() {
    if (movie) return pause();
    if (current===last) showFrame(0);
    movie=setInterval(()=>{
      showFrame(current+1);
      if (current===last) pause();
    },135);
    playLabel();
  }
  function selectMode(next) {
    if (next==='probe') {
      pause();
      current=last;
      compare=false;
      playLabel();
    }
    mode=next;
    setPhase(false);
  }
  function language() {
    document.documentElement.lang = zh?'zh-CN':'en';
    document.title = 'Etchback — '+t('Waveguide splitter','波导分束器');
    for (const element of all('[data-en]')) element.textContent = zh?element.dataset.zh:element.dataset.en;
    $('language').textContent = t('中文','English');
    $('prev').setAttribute('aria-label',t('Previous frame','上一帧'));
    $('next').setAttribute('aria-label',t('Next frame','下一帧'));
    $('cut').setAttribute('aria-label',t('Seed comparison divider','初始版图对比分界线'));
    for (const range of ranges) range.setAttribute('aria-label',t('Design frame','迭代帧'));
    $('history').setAttribute('aria-label',t('Even-mode transmission by frame','各帧的偶模透射率'));
    $('spectrum').setAttribute('aria-label',t('Even-mode transmission from 1500 to 1600 nm','1500 至 1600 nm 的偶模透射率'));
    const fine = checks.sweep.find(x=>x.grid_nm===16 && x.wavelength_nm===1550);
    const g = checks.gradient.relativeError.toExponential(2);
    $('checks').textContent=t(
      'At 1,550 nm the 16 nm grid gives '+pct(fine.seed_T)+' for the seed and '+pct(fine.final_T)+' for the final mask. The relative error of a directional adjoint derivative against a centered difference was '+g+'.',
      '1550 nm 下，16 nm 网格复算的初始和最终透射率分别为 '+pct(fine.seed_T)+' 和 '+pct(fine.final_T)+'。一次方向导数检验中，伴随法与中心差分的相对偏差为 '+g+'。');
    playLabel();
    refresh();
    plates.spectrum();
    plates.film();
  }
  for (const button of all('[data-mode]')) button.onclick=()=>selectMode(button.dataset.mode);
  $('oscillate').onclick=()=>setPhase(!phaseRunning);
  $('edges').onclick=()=>{ edges=!edges; refresh(); };
  $('compare').onclick=()=>{
    compare=!compare;
    if(compare && !current) seek(last);
    refresh();
  };
  $('cut').oninput=draw;
  $('play').onclick=toggleMovie;
  $('next').onclick=()=>seek(current+1);
  $('prev').onclick=()=>seek(current-1);
  for(const range of ranges) range.oninput=()=>seek(Number(range.value));
  $('language').onclick=()=>{zh=!zh; language();};
  for (const [id, choice] of [['best',best],['worst',worst],['surprise',reversal]]) {
    $(id).onclick=()=>{editIndex=edits.indexOf(choice);refresh();};
  }
  const plate=$('diagram');
  let px=0, py=0;
  function inspectPixel() {
    const tip=$('cursor');
    if(mode==='probe' || compare) { tip.hidden=true; return; }
    const frame=frames[current];
    const {width,height}=plate.getBoundingClientRect();
    const x=Math.floor(px*meta.nx/width), y=Math.floor(py*meta.ny/height);
    if(x<0 || x>=meta.nx || y<0 || y>=meta.ny) { tip.hidden=true; return; }
    const j=x+y*meta.nx, k=(y-meta.y)*meta.width+(x-meta.x);
    const dx=(x+.5-meta.nx/2)*meta.pitchNm, dy=(meta.ny/2-y-.5)*meta.pitchNm;
    const re=(frame.real[j]-128)*meta.incidentScale/127;
    const im=(frame.imag[j]-128)*meta.incidentScale/127;
    const inside=x>=meta.x && x<meta.x+meta.width && y>=meta.y && y<meta.y+meta.height;
    let value=t('Fixed region','固定区域');
    if(mode==='field') value='Re(E) / E₀ ≈ '+(re*Math.cos(phase)+im*Math.sin(phase)).toFixed(2);
    if(mode==='power') value='|E|² / E₀² ≈ '+(re*re+im*im).toFixed(2);
    if(mode==='mask' && inside) value='ρ ≈ '+(frame.density[k]/255).toFixed(2);
    if(mode==='gradient' && inside) value='∂T / ∂ρ ≈ '+((frame.gradient[k]-128)*frame.gradScale/127).toExponential(2);
    tip.textContent='('+dx+', '+dy+') nm\n'+value;
    tip.hidden=false;
    tip.style.left=Math.max(0,px+(px>width/2 ? -tip.offsetWidth-12:12))+'px';
    tip.style.top=Math.max(0,py+(py>height/2 ? -tip.offsetHeight-12:12))+'px';
  }
  function point(e) {
    if (mode!=='probe') return;
    const r=plate.getBoundingClientRect();
    const index=plates.probePick(e.clientX-r.left,e.clientY-r.top,r.width,r.height);
    if (index>=0 && index!==editIndex) {
      editIndex=index;
      describe();
      draw();
    }
  }
  plate.onpointerdown=e=>{
    if (mode==='probe') { plate.setPointerCapture(e.pointerId); point(e); }
    else {px=e.offsetX; py=e.offsetY; inspectPixel();}
  };
  plate.onpointermove=e=>{
    if (plate.hasPointerCapture(e.pointerId)) point(e);
    else if (mode!=='probe') {px=e.offsetX; py=e.offsetY; inspectPixel();}
  };
  plate.onpointerleave=()=>{$('cursor').hidden=true;};
  plate.onkeydown=e=>{
    if(mode!=='probe') return;
    const delta = {ArrowLeft:-1, ArrowRight:1, ArrowUp:-meta.width, ArrowDown:meta.width}[e.key];
    if(delta===undefined) return;
    e.preventDefault();
    if ((delta===1 && editIndex%meta.width===meta.width-1) ||
        (delta===-1 && editIndex%meta.width===0) ||
        editIndex+delta<0 || editIndex+delta>=edits.length) return;
    editIndex+=delta;
    refresh();
  };
  document.addEventListener('visibilitychange',()=>{
    if (document.hidden) { pause(); setPhase(false); }
  });
  window.addEventListener('resize',()=>{
    refresh(); plates.film(); plates.spectrum();
  });
  language();
  $('loading').hidden = true;
  if (location.hash === '#wavecut' || location.hash === '#verification')
    $(location.hash.slice(1)).scrollIntoView();
})().catch(error => {
  document.querySelector('main').hidden = true;
  document.querySelector('#loading p').textContent =
    'Could not load the fields. Reload in a recent browser.　无法读取光场，请用新版浏览器刷新重试。';
  console.error(error);
});
