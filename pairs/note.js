"use strict";
const $ = id => document.getElementById(id);
const url = new URL(location.href);
let zh = url.searchParams.has("lang") ? url.searchParams.get("lang")==="zh" : navigator.language.startsWith("zh");
let grid = url.searchParams.get("grid")==="16" ? 16 : 32;
let pair = url.searchParams.get("pair") || "1-2";
const pick = (en, cn) => zh ? cn : en;
const pp = n => (n >= 0 ? "+" : "−") + Math.abs(n*100).toFixed(5);
const sign = n => n >= 0 ? "plus" : "minus";
const notes = [
  ["wavecut","Wavecut","Follow a pulse around a microring.","追踪光脉冲在微环里一圈圈传播。","?device=ring&source=pulse"],
  ["mzi-studio","MZI Studio","Steer light between six ports with phase shifters.","调节相位，把光送往六个端口中的一个。"],
  ["fringe-lab","FringeLab","Reconstruct a spectrum from interferometer readings.","从干涉仪的读数还原光谱。"],
  ["picoupon","picoupon","Look at the 180 nm gap on a test layout.","在测试版图上放大查看 180 nm 的耦合间隙。"],
  ["ringtrace","RingTrace","Inspect a microring fit one sample at a time.","逐点检查微环谐振谷的拟合残差。"],
  ["roundtrip-lle","Roundtrip","Sweep the detuning of a Kerr microcomb.","扫描失谐量，观察克尔微梳的变化。"],
  ["pairfold","Pairfold","Compare photons from one ring and two independent rings.","比较同一个微环和两个独立微环产生的光子的干涉。"]
];
let data, cells;
const texts = Array.from(document.querySelectorAll("[data-zh]"), el => [el, el.textContent]);
function language() {
  document.documentElement.lang = zh ? "zh-CN" : "en";
  document.title = pick("Two good edits can make a worse splitter | Etchback","单独改都能增透，一起改呢？ | Etchback");
  $("lang").textContent = pick("中文","English");
  for (const [el,en] of texts) el.textContent = pick(en,el.dataset.zh);
  $("matrix").setAttribute("aria-label",pick("66 pairs, by edit rank","按改动排名选择 66 个组合"));
  $("experiments").innerHTML = notes.map(([slug,name,en,cn,q=""]) =>
    '<p><a href="https://luyan3.github.io/'+slug+'/'+q+'">'+name+'</a><span>'+pick(en,cn)+'</span>'+
    '<a aria-label="'+name+' on GitHub" href="https://github.com/luyan3/'+slug+'">GitHub</a></p>').join("");
}

function locationForSelection() {
  url.searchParams.set("lang",zh ? "zh" : "en");
  url.searchParams.set("grid",grid);
  url.searchParams.set("pair",pair);
  history.replaceState(null,"",url);
}
function markMask(row) {
  const cut = [row.row_a,row.mirror_a,row.row_b,row.mirror_b].map((y,i) =>
    '<rect x="'+(i<2 ? row.col_a : row.col_b)+'" y="'+y+'" width="1" height="1" fill="#ff802e" stroke="#ffffff" stroke-width=".12"/>');
  $("cuts").innerHTML = cut.join("");
  const label = [row.row_a+"/"+row.mirror_a+", "+row.col_a, row.row_b+"/"+row.mirror_b+", "+row.col_b].join(" · ");
  $("mask").setAttribute("aria-label",pick("Mask edits (rows, column), zero-based ","掩膜改动（行，列），从 0 计数 ")+label);
}
function update() {
  const rows = data.filter(row => row.grid_nm===grid);
  const current = rows.find(r => r.key===pair) || rows[0];
  pair = current.key;
  const {rank_a:a, rank_b:b, t0, ta, tb, tab} = current;
  $("coarse").setAttribute("aria-pressed",grid===32);
  $("fine").setAttribute("aria-pressed",grid===16);
  const lower = rows.filter(r => r.tab < r.t0).length;
  $("counter").textContent = pick(lower+" of 66 pairs reduce transmission","66 组中有 "+lower+" 组透射率下降");
  for (const row of rows) {
    const button = cells.get(row.key);
    const gain = row.tab - row.t0;
    const level = Math.min(1,Math.abs(gain)/0.00076);
    button.textContent = gain>0 ? "+" : "−";
    button.style.backgroundColor = "rgba("+(gain>0 ? "17,112,141" : "209,75,33")+","+(0.23+0.77*level)+")";
    button.style.color = level>.52 ? "#fff" : "#12292f";
    button.setAttribute("aria-pressed",row===current);
    button.title = row.rank_a+" + "+row.rank_b+"  ΔT "+pp(gain)+pick(" pp"," 个百分点");
    button.setAttribute("aria-label",button.title);
  }
  markMask(current);
  $("pair").textContent = pick("Edits ","组合 ")+a+" + "+b;
  $("original").textContent = pick("Original transmission ","原版透射率 ")+(100*t0).toFixed(5)+"%";
  const stats = [[pick("Edit ","单改 ")+a, ta-t0],[pick("Edit ","单改 ")+b,tb-t0],
    [pick("Sum of gains","两项之和"),ta+tb-2*t0],[pick("Solved together","一起改动"),tab-t0]];
  $("bars").innerHTML = stats.map(([label,n])=>{
    const width = Math.abs(n)*100/.15*50;
    const left = n>0 ? 50 : 50-width;
    return '<div class="stat">'+label+'<b class="'+sign(n)+'">'+pp(n)+'</b></div>'+
      '<div class="scale"><i class="'+sign(n)+'" style="left:'+left+'%;width:'+width+'%"></i></div>';
  }).join("");
  $("outcome").textContent = pick("After both edits ","合改后透射率 ")+(100*tab).toFixed(5)+"%";
  $("copy").textContent = pick("Copy link to this pair","复制当前组合链接");
  locationForSelection();
}
function build(rows,mask) {
  const names=rows.shift().split(",");
  data = rows.map(line=>{
    const v=line.split(",").map(Number);
    const r=Object.fromEntries(names.map((key,i)=>[key,v[i]]));
    r.key=r.rank_a+"-"+r.rank_b;
    return r;
  });
  if (data.length!==132 || mask.length!==63) throw Error("Invalid data");
  const fill = mask.map((line,y)=>line.split(",").map((v,x)=>
    v==="1" ? "M"+x+" "+y+"h1v1h-1z" : "").join("")).join("");
  $("mask").innerHTML='<path fill="#153d4b" d="'+fill+'"/><g id="cuts"></g>';
  cells=new Map();
  const place=(el,row,col)=>{
    el.style.gridRow=row;
    el.style.gridColumn=col;
    $("matrix").append(el);
  };
  for(let i=1;i<=11;i++){
    const l=document.createElement("span"), t=document.createElement("span");
    l.textContent=i;
    t.textContent=i+1;
    place(l,i+1,1);
    place(t,1,i+1);
  }
  for (const row of data.filter(r=>r.grid_nm===32)) {
    const btn=document.createElement("button");
    btn.onclick=()=>{pair=row.key; update();};
    btn.onkeydown=e=>{
      const key=e.key;
      if (!["ArrowLeft","ArrowRight","ArrowUp","ArrowDown"].includes(key)) return;
      e.preventDefault();
      const i=row.rank_a+(key==="ArrowDown")-(key==="ArrowUp");
      const j=row.rank_b+(key==="ArrowRight")-(key==="ArrowLeft");
      cells.get(i+"-"+j)?.focus();
    };
    cells.set(row.key,btn);
    place(btn,row.rank_a+1,row.rank_b);
  }
  $("coarse").onclick=()=>{grid=32;update();};
  $("fine").onclick=()=>{grid=16;update();};
  $("flip").onclick=()=>{pair="1-4";grid=grid===32?16:32;update();};
  $("copy").onclick=async()=>{
    const current=location.href;
    try {
      await navigator.clipboard.writeText(current);
      if(current===location.href) $("copy").textContent=pick("Link copied","链接已复制");
    } catch {window.prompt(pick("Copy this link","请复制链接"),current);}
  };
  $("notice").hidden=true;
  $("experiment").hidden=false;
  update();
}
$("lang").onclick=()=>{zh=!zh; language();if(data)update();};
language();
async function lines(name){
  const res=await fetch("../data/"+name+".csv");
  if(!res.ok) throw Error(name);
  return (await res.text()).trim().split(/\r?\n/);
}
Promise.all([lines("pairs"),lines("mask")]).then(([rows,mask])=>build(rows,mask)).catch(()=>{
  $("notice").innerHTML=pick("Could not load the CSV files. ","未能加载 CSV 数据。")+
  '<a href="https://luyan3.github.io/etchback/pairs/">'+pick("Open the hosted experiment","打开在线实验")+'</a>';
});
