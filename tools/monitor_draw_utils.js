"use strict"; //every variable need to be defined
const draw = {
  start: 0,
  data: 1,
  heartbeat: 2,
  points: 3,
  style: 4,
  circle: 5,
  limit: 6,
  fig: 7,
  name: 8,
  title: 9,
  xlabel: 10,
  ylabel: 11,
  zlim: 12,
  legend: 13,
  xylog: 14,
  figfn: 15,
  pause: 16,
  resume: 17,
  final: 18,
  float: 19,
  frame: 20,
  single: 21,
  udpport: 22,
  init: 23,
  pid: 24,
  zlog: 25,
  path: 26,
  exename: 27,
  dx:28,
  end: 100,
  entry: 9999
};
let byteFloat = 4;

function linspace(start, stop, length) {
  if (stop === undefined) {
    stop = start;
    start = 0;
  }
  if (length === undefined) length = Math.round(stop - start);
  const step = (length == 1) ? 1 : (stop - start) / (length - 1);
  const arr = Array(length);
  for (let i = 0; i < length; i++) {
    arr[i] = start + i * step;
  }

  return arr;
}
function arange(start, stop, step) {
  if (stop === undefined) {
    stop = start;
    start = 0;
  }
  if (step === undefined) {
    step = 1;
  }

  const length = Math.max(Math.ceil((stop - start) / step), 0);
  const arr = Array(length);

  for (let i = 0; i < length; i++) {
    arr[i] = start + i * step;
  }

  return arr;
}
function mkRGB(val) {
  const r = (val >> 16) & 0xFF;
  const g = (val >> 8) & 0xFF;
  const b = val & 0xFF;
  return `rgb(${r},${g},${b})`;
}
function mkCircle(cir) {
  const cx = cir[0];
  const cy = cir[1];
  const radius = cir[2];
  const color = cir[3];
  const np = 128;
  const x = new Float32Array(np + 1);
  const y = new Float32Array(np + 1);
  const dt = Math.PI * 2. / np;
  for (let i = 0; i < np; i++) {
    const angle = dt * i;
    x[i] = Math.cos(angle) * radius + cx;
    y[i] = Math.sin(angle) * radius + cy;
  }
  x[np] = x[0];
  y[np] = y[0];
  return { x, y, mode: 'lines', color: mkRGB(color), showlegend: false };
}
function mkCircles(cirs) {
  const ncir = cirs.length >> 2;
  const traces = [];
  for (let i = 0; i < ncir; i++) {
    traces.push(mkCircle(cirs.slice(i * 4, i * 4 + 4)));
  }
  return traces;
}
function reshapeTo2D(p, nx, ny) {
  const res = []
  for (let iy = 0; iy < ny; iy++) {
    res.push(p.slice(iy * nx, (iy + 1) * nx));
  }
  //console.log(`reshapeTo2D nx=${nx} ny=${ny} res[0].length=${res[0].length} res.length=${res.length}`)
  return res;
}
function dataViewToHex(view) {
    const hex = [];
    for (let i = 0; i < view.byteLength; i++) {
        const byte = view.getUint8(i);       // get byte
        hex.push(byte.toString(16).padStart(2, '0')); // convert to hex
    }
    return hex.join(' ');
}
function maybeDecompress(buffer) {
  const data=new Uint8Array(buffer, 0);// Uint8Array
  const isZstd =
    data.length >= 4 &&
    data[0] === 0x28 &&
    data[1] === 0xB5 &&
    data[2] === 0x2F &&
    data[3] === 0xFD;
  if (isZstd) {
    const decompressed=ZstdStream.decompress(data); //do not use ZstdSimple which gives wrong length
    //console.log(now(), "compressed", originalSize, data.length, decompressed.byteOffset, decompressed.byteLength)
    return decompressed.buffer.slice(decompressed.byteOffset, decompressed.byteOffset + decompressed.byteLength);
  } else {
    //console.log(now(), "not compressed");
    return buffer;
  }
}
//Parse one drawing message (a page) received from the scheduler into a drawData object. The buffer may be zstd
//compressed (maybeDecompress). The format matches aos/draw.c and listen_draw() in tools/drawdaemon_io.c: a sequence
//of DRAW_ENTRY, payload length, command, and payload (little endian). Floating point arrays use byteFloat bytes per
//element (draw.float), which persists across messages. Parsing stops at draw.end; unknown commands are skipped
//using the payload length. Errors are logged and the data parsed so far is returned.
function procBuffer(rawBuffer) {
  //rawBuffer may be compressed.
  //console.log("Got ArrayBuffer data with bytes ", wsBuf.byteLength);
  const wsBuf=maybeDecompress(rawBuffer);
  const wsView = new DataView(wsBuf);
  //console.log(now(), wsView, dataViewToHex(wsView));
  var buf = { pos: 0, cmd: 0 };
  var drawData = {};
  function getKey() {
    Object.keys(draw).find(key => draw[key] === buf.cmd)
  }
  function getInt() {
    let v = wsView.getInt32(buf.pos, true); buf.pos += 4;
    return v;
  }
  function getByteArray(e = -1) {
    const nx = e > -1 ? e : getInt();
    let v;
    try {
      v = new Uint8Array(wsBuf, buf.pos, nx); buf.pos += nx;
    } catch (err) {
      console.log(err, getKey(), wsBuf.byteLength, buf.pos, nx, e);
    }
    return v;
  }
  function getIntArray(e = -1) {
    const nx = e > -1 ? e : getInt();
    const newBuffer = wsBuf.slice(buf.pos, buf.pos + nx * 4); buf.pos += nx * 4;
    const v = new Int32Array(newBuffer);
    return v;
  }
  function getFloatArray(e = -1) {
    const nx = e > -1 ? e : getInt();
    const newBuffer = wsBuf.slice(buf.pos, buf.pos + nx * byteFloat); buf.pos += nx * byteFloat;
    let v;
    try {
      if (byteFloat == 4) {//use slice to avoid byteoffset alignment error.
        v = new Float32Array(newBuffer);
      } else if (byteFloat == 8) {
        v = new Float64Array(newBuffer);
      }
    } catch (error) {
      console.log(getKey(buf.cmd), "newFloatArray fails with", error,
        newBuffer, newBuffer.byteLength, buf.pos, nx, byteFloat, wsBuf.byteLength);
    }
    return v;
  }
  function getStr() {
    return String.fromCharCode.apply(null, getByteArray().slice(0, -1)).trim();//drop terminating \0
  }
  let len;
  try{
  while (buf.pos < wsBuf.byteLength) {
    buf.cmd = getInt()
    switch (buf.cmd) {
      case draw.entry:
        len = getInt();//length
        break;
      case draw.frame:
        buf.pos += 16;//skip 4 ints. obsoleted
        break;
      case draw.start://
        break;
      case draw.data: {
        let nx = getInt();
        let ny = getInt();
        drawData.data = reshapeTo2D(getFloatArray(nx * ny), nx, ny);
      } break;
      case draw.heartbeat:
        break;
      case draw.points: {
        let nx = getInt();
        let ny = getInt();
        let square = getInt();
        if (!drawData.pts) {
          drawData.pts = [];
        }
        drawData.pts.push({ p: getFloatArray(nx * ny), nx: nx, ny: ny, square: square });
      } break;
      case draw.style:
        drawData.style = getIntArray();
        break;
      case draw.circle: {
        const nc = getInt()
        drawData.circle = getFloatArray(4 * nc);
      } break;
      case draw.limit:
        drawData.limit = getFloatArray(4);
        drawData.limitManual = 1;
        break;
      case draw.fig:
        drawData.fig = getStr();
        break;
      case draw.name:
        drawData.name = getStr();
        break;
      case draw.title:
        drawData.title = getStr();
        break;
      case draw.xlabel:
        drawData.xlabel = getStr();
        break;
      case draw.ylabel:
        drawData.ylabel = getStr();
        break;
      case draw.zlim:
        drawData.zlim = getFloatArray(2);
        drawData.zlimManual = 1;
        drawData.zlogLast = 0;
        break;
      case draw.legend:
        drawData.legend = []
        for (let il = 0; il < drawData.pts.length; il++) {
          drawData.legend.push(getStr());
        }
        break;
      case draw.xylog:
        drawData.xylog = getByteArray(2);
        break;
      case draw.final:
        //console.log("DRAW_FINAL");
        drawData.final=1;
        break;
      case draw.float:
        byteFloat = getInt();
        //console.log("byteFloat is", byteFloat);
        break;
      case draw.udpport:
        getInt();//ignored
        console.log("UDP is not supported");
        break;
      case draw.init:
        //console.log("draw.init");
        break;
      case draw.pid:
        drawData.pid = getInt();
        break;
      case draw.zlog:
        drawData.zlog = getInt();
        break;
      case draw.path:
        drawData.path = getStr();
        break;
      case draw.exename:
        drawData.exename = getStr();
        break;
      case draw.dx:
        const ndx = getInt()
        drawData.dx=getFloatArray(ndx)
        break;
      case draw.end:
        //console.log(`drawData (${wsBuf.byteLength} bytes):`, drawData)
        //start making plot
        return drawData;
      default:
        console.warn("unknown command", buf.cmd);
        buf.pos += len;//skip its payload
    }//switch
  }//while
  }catch (error) {
  console.log(now(), "error", error, wsBuf, buf);
  }
  return drawData;
}//function procbuffer
//Make the x and y values of a line plot with x spacing dx. If cumPlot is set, y is replaced by its cumulative root
//mean square starting from cumStart (a fraction of the length if less than 1, otherwise an index).
function makeCumu(y, dx, cumStart, cumPlot){
  if(cumPlot){
    if(cumStart<0){
      cumStart=0; 
    }else if (cumStart<1) {
      cumStart=Math.round(cumStart*y.length);
    }else {
      cumStart=Math.round(cumStart);
    }
    if(cumStart>y.length) cumStart=y.length;//avoid negative array size
    let y2;
    if (byteFloat == 4) {//use slice to avoid byteoffset alignment error.
      y2 = new Float32Array(y.length-cumStart);
    } else if (byteFloat == 8) {
      y2 = new Float64Array(y.length-cumStart);
    }
    let cum=0;
    for(let i=0; i<y2.length; i++){
      cum=cum+y[i+cumStart]**2;
      y2[i]=Math.sqrt(cum/(i+1));
    }
    const x2=Array.from({length:y2.length}, (_, index)=>dx*(cumStart+index));
    return {x:x2,y:y2};
  }else{
    const x2=Array.from({length:y.length}, (_, index)=>dx*(index));
    return {x:x2,y:y};
  }
}
  
//Automatic color limits (also in tools/drawdaemon_io.c, clim_update). To avoid changing the color bar often, the
//limits stay fixed while the data fit. They widen at once when a frame exceeds them, and narrow only when the
//range of the recent frames has become much smaller. They are the recent range with a margin, rounded outwards.
const CLIM_PLO=0.005; //lower percentile of the data range
const CLIM_PHI=0.995; //upper percentile of the data range. A few outlier pixels are shown saturated.
const CLIM_NSAMPLE=4096; //number of pixels sampled to compute the percentiles
const CLIM_PAD=0.1; //margin added on each side of the recent range, as a fraction of its width
const CLIM_OVER=0.05; //the limits widen when a frame exceeds them by more than this fraction of the width
const CLIM_SHRINK=0.6; //the limits narrow when the recent range needs less than this fraction of the width
const CLIM_NBIN=16; //maximum number of time bins of the recent ranges
const CLIM_NMIN=4; //the recent range covers at least this number of bins (frames, if they are slow)
/**
 * The CLIM_PLO and CLIM_PHI percentiles of the finite values of a 2-d array, using up to CLIM_NSAMPLE samples.
 * Returns [lo, hi] with lo<hi, or null if there is no finite value.
 */
function climRange(data) {
  const ny = data.length;
  const nx = ny ? data[0].length : 0;
  const stride = Math.max(1, Math.ceil(nx * ny / CLIM_NSAMPLE));
  const v = [];
  for (let i = 0; i < nx * ny; i += stride) {
    const x = data[Math.floor(i / nx)][i % nx];
    if (Number.isFinite(x)) v.push(x);
  }
  if (!v.length) return null;
  v.sort((a, b) => a - b);
  let lo = v[Math.floor(CLIM_PLO * (v.length - 1))];
  let hi = v[Math.ceil(CLIM_PHI * (v.length - 1))];
  if (!(hi > lo)) {//all equal (or nearly): use the full range, or a small range around the value
    lo = v[0]; hi = v[v.length - 1];
    if (!(hi > lo)) {
      const d = Math.abs(lo) * 1e-3 || 1e-6;
      lo -= d; hi += d;
    }
  }
  return [lo, hi];
}
/**Round the limits outwards to a step that is 1% to 10% of the width.*/
function climRound(lim) {
  const w = lim[1] - lim[0];
  const step = Math.pow(10, Math.floor(Math.log10(w)) - 1);
  return [Math.floor(lim[0] / step) * step, Math.ceil(lim[1] / step) * step];
}
/**
 * Update the automatic color limits of a plot (state in layout.climState) with a new frame and return the
 * limits to display. The recent range is that of the frames in the last tau seconds (or of the last frame if
 * tau is 0). A frame that is plotted again (e.g., when switching pages) does not change the state.
 */
function updateclim(data, layout, tau, drawData) {
  const st = layout.climState || (layout.climState = {});
  if (st.drawData === drawData && st.display) return st.display;
  st.drawData = drawData;
  if (!(tau >= 0)) tau = 3;//e.g., the input is empty
  const r = climRange(data);
  if (!r) return st.display || [null, null];
  const t = performance.now() / 1000;
  const shape = data.length + 'x' + data[0].length;
  if (!st.display || st.shape !== shape) {//first frame, or different data: start over
    st.shape = shape;
    st.bins = [];
    st.display = null;
  }
  //record the range in time bins of tau/(CLIM_NBIN/2)
  const bins = st.bins;
  const last = bins[bins.length - 1];
  if (last && t - last.t0 < tau * 2 / CLIM_NBIN) {
    last.t1 = t;
    last.lo = Math.min(last.lo, r[0]);
    last.hi = Math.max(last.hi, r[1]);
  } else {
    bins.push({ t0: t, t1: t, lo: r[0], hi: r[1] });
    if (bins.length > CLIM_NBIN) bins.shift();
  }
  const env = [r[0], r[1]];//the recent range
  if (tau > 0) {
    bins.forEach((b, i) => {
      if (t - b.t1 <= tau || i >= bins.length - CLIM_NMIN) {
        env[0] = Math.min(env[0], b.lo);
        env[1] = Math.max(env[1], b.hi);
      }
    });
  }
  const pad = CLIM_PAD * (env[1] - env[0]);
  const target = climRound([env[0] - pad, env[1] + pad]);
  const d = st.display;
  const w = d ? d[1] - d[0] : 0;
  if (!d || r[0] < d[0] - CLIM_OVER * w || r[1] > d[1] + CLIM_OVER * w || target[1] - target[0] < CLIM_SHRINK * w) {
    st.display = target;
  }
  return st.display;
}
//Convert a parsed drawData into plotly traces and update layout (title, axis labels, log scale, aspect ratio).
//An image becomes a heatmap with manual (zlim) or automatic (updateclim) color limits, optionally in log scale.
//Points with ny==2 are x-y pairs (markers if square), others are lines versus index times dx (or xRange), which may
//be cumulative (makeCumu). Circles are added as closed lines. Returns the array of traces.
//Position {x, y, len} (paper units) of the colorbar of each layout, next to the plot area (see adjustSide())
const colorbarX=new WeakMap();
const SIDE_GAP=0.01;//gap between the plot area and the colorbar or legend, in paper units
const COLORBAR_PX=90;//width of the colorbar with its tick labels, in pixels
//Keep the title centered on the plot area and the colorbar and legend next to it,
//which square pixels shrink toward the left (constraintoward), instead of at the
//full width. Called after each draw and resize; changes only what moved.
function adjustSide(gd, layout) {
  const fl=gd && gd._fullLayout;
  if(!fl || !fl.xaxis || !gd.data || !layout) return;
  const d=fl.xaxis.domain;
  const dy=fl.yaxis?fl.yaxis.domain:[0, 1];
  const x=d[1]+SIDE_GAP;
  const pw=(fl._size && fl._size.w>0)?fl._size.w:1;//plot width in pixels (paper units are fractions of it)
  const cb={x: x, y: dy[1], len: dy[1]-dy[0]};//as tall as the plot area
  colorbarX.set(layout, cb);
  let xlegend=x;
  for(let i=0; i<gd.data.length; i++){
    const tr=gd.data[i];
    if(tr.type==='heatmap'){
      const c=tr.colorbar||{};
      const moved=(v, v0)=>(v0===undefined || Math.abs(v-v0)>0.002);
      if(moved(cb.x, c.x) || moved(cb.y, c.y) || moved(cb.len, c.len)){
        Plotly.restyle(gd, {'colorbar.x': cb.x, 'colorbar.y': cb.y, 'colorbar.len': cb.len}, [i]);
      }
      if(tr.showscale!==false) xlegend=x+COLORBAR_PX/pw;//legend after the colorbar
    }
  }
  const upd={};
  const xtitle=(d[0]+d[1])/2;
  if(layout.title && Math.abs((layout.title.x===undefined?0.5:layout.title.x)-xtitle)>0.002) upd['title.x']=xtitle;
  if(!layout.legend || layout.legend.x===undefined || Math.abs(layout.legend.x-xlegend)>0.002) upd['legend.x']=xlegend;
  if(Object.keys(upd).length) Plotly.relayout(gd, upd);
}
//Plotly writes the plot area that square pixels shrink (constrain: 'domain') back
//into the layout, from which the next plot would shrink further: start from the full one.
function fullDomain(layout) {
  if(layout && layout.xaxis) layout.xaxis.domain=[0, 1];
  if(layout && layout.yaxis) layout.yaxis.domain=[0, 1];
}
//Parts of all plots hidden from the Options menu: {title, legend, colorbar, xlabel, ylabel}
function makeTraces(drawData, layout, hide) {
  hide=hide||{};
  Object.assign(layout.title, {'text':(!hide.title && 'title' in drawData?drawData['title']:""),
    xref: 'paper', xanchor: 'center', //centered on the plot area (adjustSide)
    yref: 'paper', y: 1, yanchor: 'bottom', pad: {b: 8}})//just above the plot area
  if(!layout.legend) layout.legend={xanchor: 'left'};
  layout.showlegend=!hide.legend;
  Object.assign(layout.xaxis, { showgrid: true, showline: true, mirror: true, ticks: "inside", zeroline: false, 
      type: ('xylog' in drawData && drawData.xylog[0]==='y'.charCodeAt(0))?'log':'linear', 
      title: {'text':(!hide.xlabel && 'xlabel' in drawData?drawData['xlabel']:"")}, 
    });
  Object.assign(layout.yaxis, { showgrid: true, showline: true, mirror: true, ticks: "inside", zeroline: false,
      type: ('xylog' in drawData && drawData.xylog[1]==='y'.charCodeAt(0))?'log':'linear', 
      title: {'text':(!hide.ylabel && 'ylabel' in drawData?drawData['ylabel']:"")}, 
    });
  Object.assign(layout.margin.autoexpand, drawData.data?false:true)
  let traces = [];
  let square = 0;
  //let ratio = 1;
  if (drawData.data) {
    const nx = drawData.data[0].length;
    const ny = drawData.data.length;
    if(nx && ny){
      square = (nx>1 && ny>1)?1:2;
      let zdata=drawData.data;
      let zmin, zmax;
      if(drawData.zlim && drawData.zlimManual) {
        zmin=drawData.zlim[0];
        zmax=drawData.zlim[1];
        if(zmin<zmax){
          zdata=zdata.map(row => row.map(val => (val>zmax)?zmax:(val<zmin?zmin:val)));
        }
      }      
      if(drawData.zlog) {
        zdata=zdata.map(row => row.map(val => (val>0)?Math.log10(val):null));
        if(zmin!=null) zmin=zmin>0?Math.log10(zmin):null
        if(zmax!=null) zmax=zmax>0?Math.log10(zmax):null
      }
      if(zmin==null || zmax==null || !(zmin<zmax)){//automatic limits (0 is a valid limit)
        [zmin, zmax] = updateclim(zdata, layout, drawData.climTau, drawData);
      }
      const cb=colorbarX.get(layout)||{x: 1.02, y: 1, len: 1};
      let trace={z: zdata, type: 'heatmap', colorscale: 'Jet', showlegend: false, zmin: zmin, zmax: zmax, showscale: !hide.colorbar,
        colorbar: {x: cb.x, xanchor: 'left', xpad: 0, y: cb.y, yanchor: 'top', len: cb.len, lenmode: 'fraction', ypad: 0}};
      if (drawData.limit) {
        const x = linspace(drawData.limit[0], drawData.limit[1], nx)
        const y = linspace(drawData.limit[2], drawData.limit[3], ny)
        //ratio=(drawData.limit[3]-drawData.limit[2])/(drawData.limit[1]-drawData.limit[0]);
        trace={x,y,...trace}
      }else{
        //ratio=ny/nx
      }
      traces.push(trace);
    }
  } else if (drawData.pts) {
    const showlegend = drawData.pts.length > 1 ? 1 : 0;
    traces = traces.concat(drawData.pts.map((pts, ipts) => {
      const extra={name: drawData.legend ? drawData.legend[ipts] : "", showlegend};
      if (pts.ny == 2) {
        if (pts.square){
         square = (square==1||pts.nx>1)?1:2;
        }
        return {
          x: pts.p.slice(0, pts.nx), y: pts.p.slice(pts.nx, 2 * pts.nx), 
          mode: square?"markers":"lines", marker: { symbol: 'x' }, ...extra
        }
      } else{
        let dx=1;
        if(drawData.xRange){
         dx=drawData.xRange/pts.nx
        }else if(drawData.dx){
          if(drawData.dx.length==1){
            dx=drawData.dx[0]
          }else if(drawData.dx.length==drawData.pts.length){
            dx=drawData.dx[ipts]
          }
        }
        return { ...makeCumu(pts.p, dx, drawData.cumStart, drawData.cumPlot), mode: "lines",  ...extra}
      }
    }));
  }
  if (drawData.circle) {
    traces = traces.concat(mkCircles(drawData.circle));
  }
  if (square) {
    if(square==1){//shrink domain, toward the top left: the title, colorbar, and legend follow it (adjustSide)
      layout.xaxis.constrain='domain';
      layout.yaxis.constrain='domain';
      layout.xaxis.constraintoward='left';
      layout.yaxis.constraintoward='top';
    }else{//adjust range
      layout.xaxis.constrain='range';
      layout.yaxis.constrain='range';
      layout.xaxis.constraintoward=null;
      layout.yaxis.constraintoward=null;
    }
    layout.yaxis.scaleanchor='x';
    layout.yaxis.scaleratio =1;//1 for square pixels
  }else{//free
    layout.xaxis.constrain=null;
    layout.yaxis.constrain=null;
    layout.xaxis.constraintoward=null;
    layout.yaxis.constraintoward=null;
    layout.yaxis.scaleanchor=null;
    layout.yaxis.scaleratio =null;
  }
  fullDomain(layout);
  //Margins: room for the title and the colorbar only when shown
  layout.margin.t=hide.title?20:40;
  layout.margin.r=(drawData.data && !hide.colorbar)?90:30;
  return traces;
}
window.procBuffer=procBuffer;
window.makeTraces=makeTraces;
window.adjustSide=adjustSide;
window.fullDomain=fullDomain;

