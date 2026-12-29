// Offline canvas renderer. The solver writes arrays in top-to-bottom row order.
function makePlates({meta: m, frames, edits, checks}, text) {
  const ink = '#182b32', muted = '#55666a', green = '#1b6a5b';
  const rose = '#ad275a', blue = '#264f9b';
  const paper = [233, 238, 235], core = [26, 62, 75];
  const positive = [192, 24, 84], negative = [23, 63, 165];
  const decode = s => Uint8Array.from(atob(s), c => c.charCodeAt(0));
  const guide = decode(m.fixed);
  const {nx, ny, width: w, height: h} = m;
  const tile = document.createElement('canvas');
  tile.width = nx;
  tile.height = ny;
  const source = tile.getContext('2d');
  const picture = source.createImageData(nx, ny);
  const density = guide.slice();
  const last = frames.length - 1;
  for (const frame of frames) {
    for (const key of ['density', 'real', 'imag', 'gradient']) frame[key] = decode(frame[key]);
  }
  const maxEdit = Math.max(...edits.map(e => Math.abs(e.delta_T)));

  function sheet(id) {
    const canvas = document.getElementById(id);
    const {width, height} = canvas.getBoundingClientRect();
    const scale = Math.min(3, Math.max(1.5, window.devicePixelRatio || 1));
    const a = Math.round(width * scale), b = Math.round(height * scale);
    if (canvas.width !== a || canvas.height !== b) {
      canvas.width = a;
      canvas.height = b;
    }
    const ctx = canvas.getContext('2d');
    ctx.setTransform(a / width, 0, 0, b / height, 0, 0);
    ctx.clearRect(0, 0, width, height);
    return {ctx, width, height};
  }

  function label(ctx, value, x, y, align='left', fill=ink, size=13, weight=450) {
    ctx.fillStyle = fill;
    ctx.font = weight + ' ' + size + 'px Bahnschrift, "Segoe UI", "Microsoft YaHei", sans-serif';
    ctx.textAlign = align;
    ctx.textBaseline = 'middle';
    ctx.fillText(value, x, y);
  }
  function line(ctx, x, y, toX, toY, color=ink, weight=1) {
    ctx.beginPath();
    ctx.moveTo(x, y);
    ctx.lineTo(toX, toY);
    ctx.lineWidth = weight;
    ctx.strokeStyle = color;
    ctx.stroke();
  }
  function dot(ctx, x, y, color, size, fill=color) {
    ctx.beginPath();
    ctx.arc(x, y, size, 0, Math.PI * 2);
    ctx.lineWidth = 1.6;
    ctx.strokeStyle = color;
    ctx.fillStyle = fill;
    ctx.fill();
    ctx.stroke();
  }
  function paint(data, i, endpoint, t) {
    for (let c=0; c<3; c++) data[i*4+c] = paper[c] + (endpoint[c]-paper[c])*t;
    data[i*4+3] = 255;
  }
  function embed(frame) {
    for (let j=0; j<h; j++) {
      density.set(frame.density.subarray(j*w,(j+1)*w), (m.y+j)*nx+m.x);
    }
  }
  function outline(ctx, d, color) {
    ctx.beginPath();
    for (let y=0; y<ny; y++) for (let x=0; x<nx; x++) {
      const i = y*nx+x;
      if (density[i] < 128) continue;
      if (x>0 && density[i-1] < 128) {
        ctx.moveTo(x*d,y*d); ctx.lineTo(x*d,(y+1)*d);
      }
      if (x<nx-1 && density[i+1] < 128) {
        ctx.moveTo((x+1)*d,y*d); ctx.lineTo((x+1)*d,(y+1)*d);
      }
      if (density[i-nx] < 128) {
        ctx.moveTo(x*d,y*d); ctx.lineTo((x+1)*d,y*d);
      }
      if (density[i+nx] < 128) {
        ctx.moveTo(x*d,(y+1)*d); ctx.lineTo((x+1)*d,(y+1)*d);
      }
    }
    ctx.lineCap = 'square';
    ctx.strokeStyle = color;
    ctx.lineWidth = d<4 ? 0.72 : 1.15;
    ctx.stroke();
    ctx.lineCap = 'butt';
  }
  function drawFrame(ctx, d, frame, view, phase, edges, gradScale) {
    const a = Math.cos(phase), b = Math.sin(phase);
    const data = picture.data;
    embed(frame);
    for (let i=0; i<density.length; i++) {
      const re = (frame.real[i]-128)/127, im = (frame.imag[i]-128)/127;
      if (view === 'field') {
        const v = re*a + im*b;
        paint(data, i, v>0 ? positive : negative, Math.min(1,Math.abs(v))**0.78);
      } else if (view === 'power') {
        paint(data, i, core, Math.min(1,re*re+im*im)**0.55);
      } else if (view === 'mask') {
        paint(data, i, core, density[i]/255);
      } else {
        const y = Math.floor(i/nx)-m.y, x = i%nx-m.x;
        if (x>=0 && y>=0 && x<w && y<h) {
          const v = (frame.gradient[y*w+x]-128)/127 * frame.gradScale/gradScale;
          paint(data, i, v>0 ? positive : negative, Math.abs(v)**0.65);
        } else paint(data,i,core,0.12*density[i]/255);
      }
    }
    source.putImageData(picture,0,0);
    ctx.imageSmoothingEnabled = view==='field' || view==='power';
    ctx.drawImage(tile,0,0,nx*d,ny*d);
    if (edges && view!=='mask') outline(ctx,d,'rgba(24,43,50,.67)');
  }
  function scale(ctx, view, width, height, limit) {
    const small = width<500, pad = small ? 10 : 20;
    const size = small ? 10 : 13;
    const y = height - pad - 3;
    const d = width/nx;
    const bar = d*500/m.pitchNm;
    line(ctx,pad,y,pad+bar,y,ink,small?2:3);
    label(ctx,'500 nm',pad,y-12,'left',ink,size);
    const diverges = view==='field' || view==='gradient';
    const span = small?60:104;
    const right = width-pad-(small?35:55), left = right-span;
    for (let i=0; i<15; i++) {
      const v = diverges ? i/7-1 : i/14;
      const end = diverges ? (v>0 ? positive : negative) : core;
      const power = {field:.78, power:.55, mask:1, gradient:.65}[view];
      const rgb = end.map((x,c)=>Math.round(paper[c]+(x-paper[c])*Math.abs(v)**power));
      ctx.fillStyle = 'rgb('+rgb.join(',')+')';
      ctx.fillRect(left+i*span/15,y-7,span/15+.3,9);
    }
    label(ctx,diverges?'−'+limit:'0',left-5,y-2,'right',ink,size);
    label(ctx,diverges?'+'+limit:limit,right+4,y-2,'left',ink,size);
    if (diverges) label(ctx,'0',(left+right)/2,y-15,'center',muted,size-1);
  }
  function field(index, view, phase, edges, cut) {
    const {ctx, width, height} = sheet('diagram');
    const d = width/nx, frame = frames[index];
    const gradScale = cut ? Math.max(frame.gradScale,frames[0].gradScale) : frame.gradScale;
    drawFrame(ctx,d,frame,view,phase,edges,gradScale);
    const small = width<500, pad = small ? 10 : 20;
    const size = small ? 10 : 13;
    if (cut) {
      const here = width*cut;
      ctx.save(); ctx.beginPath(); ctx.rect(0,0,here,height); ctx.clip();
      drawFrame(ctx,d,frames[0],view,phase,edges,gradScale);
      ctx.restore();
      line(ctx,here,0,here,height,'white',4);
      line(ctx,here,0,here,height,ink,1.7);
      const y = height/2;
      dot(ctx,here,y,ink,14,ink);
      for (const dir of [-1,1]) {
        line(ctx,here+dir*4,y-4,here+dir*8,y,'white',1.7);
        line(ctx,here+dir*4,y+4,here+dir*8,y,'white',1.7);
      }
      label(ctx,text('Seed','初始'),pad,pad+3,'left',ink,size);
      label(ctx,text('Frame ','帧 ')+index,width-pad,pad+3,'right',ink,size);
    } else {
      const l = m.x*d, r = (m.x+w)*d;
      const y = pad+3;
      ctx.setLineDash([3,5]);
      for (const x of [l,r]) line(ctx,x,y-5,x,height-pad-7,'#808e8d',.8);
      ctx.setLineDash([]);
      const gap = small ? 28 : 42;
      line(ctx,l,y,width/2-gap,y,muted);
      line(ctx,r,y,width/2+gap,y,muted);
      label(ctx,'1.024 µm',width/2,y,'center',ink,size);
      label(ctx,'1550 nm',pad,y,'left',ink,size);
      label(ctx,text('32 nm grid','32 nm 网格'),width-pad,y,'right',ink,size);
      // Entrance/exit measurement planes, with both paths of the even mode.
      const ys = [ny/2, ny/2-18, ny/2+18];
      for (let i=0; i<3; i++) {
        const x = (m.ports[i?1:0]+.5)*d;
        for (const side of [-1,1]) {
          line(ctx,x,(ys[i]+side*5)*d,x,(ys[i]+side*6.4)*d,ink,1.4);
        }
      }
    }
    const cap = {
      field:m.incidentScale.toFixed(2), power:(m.incidentScale**2).toFixed(2),
      mask:'1', gradient:(gradScale*1000).toFixed(2)
    };
    scale(ctx,view,width,height,cap[view]);
  }

  function probeBoxes(width,height) {
    const tip = width<500 ? 22 : 38;
    const d = (height-2*tip)/h;
    const left = [width*.26-w*d/2, width*.74-w*d/2];
    return {tip,d,left};
  }
  function probePick(x,y,width,height) {
    const {tip,d,left} = probeBoxes(width,height);
    const row = Math.floor((y-tip)/d);
    const col = Math.floor((x-left[x<width/2?0:1])/d);
    if (row<0 || row>=h || col<0 || col>=w) return -1;
    return Math.min(row,h-1-row)*w+col;
  }
  function probe(index) {
    const {ctx,width,height} = sheet('diagram');
    const {tip,d,left} = probeBoxes(width,height);
    const selected = edits[index], mask = frames[last].density;
    const size = width<500 ? 11 : 15;
    for (const [k,x] of left.entries()) {
      label(ctx,k ? text('Transmission change','透射率变化') : text('Edited mask','改动后的掩膜'), x+w*d/2, tip*.5,'center',ink,size);
      for (let i=0; i<h; i++) for (let j=0; j<w; j++) {
        const n = Math.min(i,h-i-1)*w+j;
        const v = edits[n].delta_T;
        if (!k) {
          const bit = n===index ? selected.new_density : mask[i*w+j]/255;
          ctx.fillStyle = bit ? '#1a3e4b' : '#fafbf9';
        } else {
          const end = v>0 ? positive : negative;
          const rgb = end.map((c,b)=>Math.round(250+(c-250)*Math.sqrt(Math.abs(v)/maxEdit)));
          ctx.fillStyle = 'rgb('+rgb.join(',')+')';
        }
        ctx.fillRect(x+j*d,tip+i*d,d+.1,d+.1);
      }
      const centerY = tip+(h/2)*d;
      ctx.setLineDash([4,4]);
      line(ctx,x-8,centerY,x+w*d+8,centerY,'#7e8e8f',.75);
      ctx.setLineDash([]);
      for (const y of new Set([selected.row,selected.mirror_row])) {
        const cx = x+(selected.column+.5)*d, cy = tip+(y+.5)*d;
        ctx.strokeStyle='white'; ctx.lineWidth=3.5;
        ctx.strokeRect(cx-d*.88,cy-d*.88,d*1.76,d*1.76);
        ctx.strokeStyle=ink; ctx.lineWidth=1.8;
        ctx.strokeRect(cx-d*.88,cy-d*.88,d*1.76,d*1.76);
      }
    }
    label(ctx,'32 × 63',width*.26,height-tip*.45,'center',muted,size-1);
    label(ctx,text('Loss','降低'),width*.74-12,height-tip*.45,'right',blue,size-1,600);
    label(ctx,text('Gain','增加'),width*.74+12,height-tip*.45,'left',rose,size-1,600);
  }

  function film() {
    const {ctx,width,height} = sheet('film');
    ctx.fillStyle = '#243333'; ctx.fillRect(0,0,width,height);
    const count = Math.max(5,Math.round(width/(height*.86)));
    const step = width/count;
    const hole = Math.max(3, Math.min(5, height/18));
    const gap = Math.max(8,Math.round(height*.13));
    for (let i=0; i<count; i++) {
      const start = i*step;
      const k = Math.round(last*i/(count-1));
      const frame = frames[k];
      embed(frame);
      for (let j=0; j<density.length; j++) paint(picture.data,j,core,density[j]/255);
      source.putImageData(picture,0,0);
      const dx = start+1.75, dw = step-3.5, dh = height-2*gap;
      const cw = dh>0 ? dw/dh*ny : nx;
      ctx.drawImage(tile,(nx-cw)/2,0,cw,ny,dx,gap,dw,dh);
      ctx.fillStyle='#f7f8f4';
      for(let n=0; n<4; n++) {
        const here = start+step*(n+.5)/4 - hole*.7;
        ctx.fillRect(here,(gap-hole)*.5,hole*1.4,hole);
        ctx.fillRect(here,height-(gap+hole)*.5,hole*1.4,hole);
      }
    }
  }
  function history(index) {
    const {ctx,width,height}=sheet('history');
    const pad=7, top=10, base=height-22;
    const left = width<230 ? 25 : 35;
    const x=i=>left+(width-left-pad)*i/last, y=t=>top+(1-t)*(base-top)/.4;
    for (const value of [1,.8,.6]) {
      line(ctx,left,y(value),width-pad,y(value),'#ced7d2');
      label(ctx,Math.round(100*value)+'%',left-4,y(value),'right',muted,width<230?9:11);
    }
    document.getElementById('traceRange').style.cssText=
      'left:'+left+'px;width:'+(width-left-pad)+'px';
    ctx.beginPath();
    frames.forEach((f,i)=>ctx.lineTo(x(i),y(f.T)));
    ctx.strokeStyle=green; ctx.lineWidth=2; ctx.stroke();
    line(ctx,x(index),base,x(index),y(frames[index].T),ink);
    dot(ctx,x(index),y(frames[index].T),green,4);
    const labelSize = width<190 ? 10 : 12;
    label(ctx,text('Seed','初始')+' '+(100*frames[0].T).toFixed(2)+'%',pad,height-6,'left',muted,labelSize);
    label(ctx,text('Final','最终')+' '+(100*frames[last].T).toFixed(2)+'%',width-pad,height-6,'right',muted,labelSize);
  }
  function spectrum() {
    const {ctx,width,height}=sheet('spectrum');
    const l=42, r=width-16, top=15, base=height-33;
    const x=v=>l+(r-l)*(v-1500)/100, y=v=>base-(base-top)*(v-.7)/.3;
    for (const value of [.7,.8,.9,1]) {
      line(ctx,l,y(value),r,y(value),'#ced7d2');
      label(ctx,Math.round(100*value)+'%',l-8,y(value),'right',muted,12);
    }
    for (const wave of [1500,1525,1550,1575,1600]) label(ctx,wave,x(wave),base+19,'center',muted,12);
    label(ctx,'nm',l-8,base+19,'right',muted,12);
    for (const [key,title,color] of [['seed_T',text('Seed','初始'),blue],['final_T',text('Final','最终'),green]]) {
      ctx.beginPath();
      for (const p of checks.sweep.filter(row=>row.grid_nm===32)) ctx.lineTo(x(p.wavelength_nm),y(p[key]));
      ctx.strokeStyle=color; ctx.lineWidth=2; ctx.stroke();
      for (const p of checks.sweep.filter(row=>row.grid_nm===16)) dot(ctx,x(p.wavelength_nm),y(p[key]),color,4,'#f7f8f4');
      label(ctx,title,l+17,y(key==='seed_T'?.81:.92),'left',color,14,600);
    }
  }
  return {field, probe, probePick, film, history, spectrum};
}
