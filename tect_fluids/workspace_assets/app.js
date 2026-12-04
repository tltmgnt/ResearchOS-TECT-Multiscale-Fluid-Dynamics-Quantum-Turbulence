"use strict";
const el=id=>document.getElementById(id);
const select=el("case"),file=el("file"),run=el("run"),download=el("download");
let result=null;
const colors=["#7cd5db","#e7b86f","#c2a5f2"];
const ns="http://www.w3.org/2000/svg";
function svg(tag,attrs,text){
  const e=document.createElementNS(ns,tag);
  for(const [k,v] of Object.entries(attrs))e.setAttribute(k,String(v));
  if(text!==undefined)e.textContent=text;
  return e;
}
function clear(){
  stopPlayback();el("sequence-panel").hidden=true;result=null;el("field-panel").hidden=true;download.disabled=true;el("name").textContent="—";el("checks").textContent="—";
  el("plots").replaceChildren();el("limits").replaceChildren();el("report").textContent="No result.";
}
function chart(c){
  const section=document.createElement("section");section.className="plot";
  const title=document.createElement("h3");title.textContent=c.title;section.append(title);
  const s=svg("svg",{viewBox:"0 0 620 250",role:"img","aria-label":c.title+"; "+c.x+" versus "+c.y});
  const pts=c.series.flatMap(a=>a.points).filter(p=>p.every(Number.isFinite));
  if(!pts.length){section.append(document.createTextNode("No resolved values."));return section;}
  let xmin=Math.min(...pts.map(p=>p[0])),xmax=Math.max(...pts.map(p=>p[0])),ymin=Math.min(...pts.map(p=>p[1])),ymax=Math.max(...pts.map(p=>p[1]));
  if(xmin===xmax){xmin-=.5;xmax+=.5}if(ymin===ymax){const d=Math.max(.01,Math.abs(ymin)*.1);ymin-=d;ymax+=d}
  const X=x=>72+(x-xmin)/(xmax-xmin)*520,Y=y=>198-(y-ymin)/(ymax-ymin)*165;
  for(let i=0;i<=4;i++){
    const y=ymin+(ymax-ymin)*i/4,x=xmin+(xmax-xmin)*i/4;
    s.append(svg("line",{x1:72,y1:Y(y),x2:592,y2:Y(y),stroke:"#314657"}));
    s.append(svg("text",{x:64,y:Y(y)+4,fill:"#b7cbd7","font-size":11,"text-anchor":"end"},y.toPrecision(3)));
    s.append(svg("text",{x:X(x),y:216,fill:"#b7cbd7","font-size":11,"text-anchor":"middle"},x.toPrecision(3)));
  }
  s.append(svg("path",{d:"M72 33 V198 H592",stroke:"#9bb1bf",fill:"none"}));
  s.append(svg("text",{x:330,y:242,fill:"#c6d6df","font-size":12,"text-anchor":"middle"},c.x));
  s.append(svg("text",{x:72,y:19,fill:"#c6d6df","font-size":12},c.y));
  const legend=document.createElement("div");legend.className="legend";
  c.series.forEach((a,i)=>{
    const col=colors[i%colors.length],valid=a.points.filter(p=>p.every(Number.isFinite)).sort((a,b)=>a[0]-b[0]);
    if(valid.length)s.append(svg("polyline",{points:valid.map(p=>X(p[0])+","+Y(p[1])).join(" "),stroke:col,"stroke-width":2.3,fill:"none"}));
    valid.forEach(p=>s.append(svg("circle",{cx:X(p[0]),cy:Y(p[1]),r:2.4,fill:col})));
    const l=document.createElement("span");l.textContent=["● ","◆ ","▲ "][i%3]+a.label;legend.append(l);
  });
  section.append(s,legend);return section;
}
function display(r){
  result=r;el("name").textContent=r.title;el("checks").textContent=r.software_status;
  el("plots").replaceChildren(...r.charts.map(chart));
  el("limits").replaceChildren(...(r.report.limitations||[]).map(x=>{const li=document.createElement("li");li.textContent=x;return li}));
  el("report").textContent=JSON.stringify(r,null,2);download.disabled=false;
  if(r.report.field_preview){el("field-panel").hidden=false;drawField();}
  if(r.visualization||r.case==="filaments")initSequence();
}
function selection(){
  clear();file.disabled=!["measurement","geometry"].includes(select.value);file.value="";
  el("status").textContent="Ready.";
}
select.addEventListener("change",selection);
run.addEventListener("click",async()=>{
  clear();run.disabled=true;select.disabled=true;file.disabled=true;el("status").textContent="Computing reference diagnostics…";
  try{
    const payload={case:select.value};
    if(["measurement","geometry"].includes(payload.case)&&file.files.length){
      const f=file.files[0];if(f.size>8*1024*1024)throw Error("Measurement file too large.");
      payload.measurement=JSON.parse(await f.text());
    }
    const response=await fetch("/api/analyze",{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(payload)});
    const data=await response.json();if(!response.ok)throw Error(data.error||"Analysis failed.");
    display(data);el("status").textContent="Analysis complete. Empirical validation remains outstanding.";
  }catch(e){el("status").textContent=String(e.message||e)}
  finally{run.disabled=false;select.disabled=false;file.disabled=!["measurement","geometry"].includes(select.value)}
});
download.addEventListener("click",()=>{
  if(!result)return;
  const url=URL.createObjectURL(new Blob([JSON.stringify(result,null,2)+"\n"],{type:"application/json"}));
  const a=document.createElement("a");a.href=url;a.download="fluid-"+result.case+"-report.json";a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);
});
(async()=>{try{
  const response=await fetch("/api/cases");if(!response.ok)throw Error("Could not load models.");
  const rows=await response.json();rows.forEach(r=>{const o=document.createElement("option");o.value=r.id;o.textContent=r.title;select.append(o)});
  selection();run.disabled=false;
}catch(e){el("status").textContent=String(e.message||e)}})();

function drawField(){
  const f=result?.report.field_preview;if(!f)return;
  const q=el("quantity").value,values=f[q],n=f.shape[0];
  const axis=Number(el("axis").value),slice=Number(el("slice").value);
  const angle=Number(el("rotation").value)*Math.PI/180,threshold=Number(el("threshold").value)/100;
  const lo=Math.min(...values),hi=Math.max(...values),peak=Math.max(Math.abs(lo),Math.abs(hi));
  const color=v=>{
    if(q==="q"){const t=peak?Math.min(1,Math.abs(v)/peak):0;return v<0?"rgb("+Math.round(32+40*t)+","+Math.round(48+100*t)+","+Math.round(65+190*t)+")":"rgb("+Math.round(32+220*t)+","+Math.round(48+105*t)+","+Math.round(65-30*t)+")";}
    const t=hi>lo?(v-lo)/(hi-lo):0;return "rgb("+Math.round(20+220*t)+","+Math.round(45+160*t)+","+Math.round(80+60*t)+")";
  };
  const index=(x,y,z)=>(x*n+y)*n+z;
  const canvas=el("slice-view"),ctx=canvas.getContext("2d"),cell=canvas.width/n;
  ctx.clearRect(0,0,canvas.width,canvas.height);
  const axes=[0,1,2].filter(a=>a!==axis);
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){
    const p=[0,0,0];p[axis]=slice;p[axes[0]]=i;p[axes[1]]=j;
    ctx.fillStyle=color(values[index(...p)]);ctx.fillRect(i*cell,(n-1-j)*cell,cell,cell);
  }
  const vol=el("volume-view"),vctx=vol.getContext("2d");
  vctx.fillStyle="#0b1621";vctx.fillRect(0,0,vol.width,vol.height);
  const pts=[];
  for(let x=0;x<n;x++)for(let y=0;y<n;y++)for(let z=0;z<n;z++){
    const val=values[index(x,y,z)];if(peak===0||Math.abs(val)<threshold*peak)continue;
    const a=(x-(n-1)/2)/(n-1),b=(y-(n-1)/2)/(n-1),c=(z-(n-1)/2)/(n-1);
    const xx=a*Math.cos(angle)-b*Math.sin(angle),depth=a*Math.sin(angle)+b*Math.cos(angle);
    pts.push({x:vol.width/2+xx*210,y:vol.height/2-c*210+depth*90,depth,val});
  }
  pts.sort((a,b)=>a.depth-b.depth);
  for(const p of pts){vctx.fillStyle=color(p.val);vctx.globalAlpha=.7;vctx.beginPath();vctx.arc(p.x,p.y,2.5,0,Math.PI*2);vctx.fill();}
  vctx.globalAlpha=1;
  el("field-info").textContent="Slice normal "+["x","y","z"][axis]+" at "+f.coordinates[slice].toFixed(3)+"; horizontal "+["x","y","z"][axes[0]]+", vertical "+["x","y","z"][axes[1]]+" (up). Range "+lo.toPrecision(4)+" to "+hi.toPrecision(4)+"; "+pts.length+" projected samples above or at magnitude threshold "+(threshold*peak).toPrecision(4)+".";
}
for(const id of ["quantity","axis","slice","rotation","threshold"])el(id).addEventListener("input",drawField);
(async()=>{try{
  const response=await fetch("/api/evidence");if(!response.ok)throw Error("Evidence request failed");
  const e=await response.json();
  if(!e.available){el("evidence-status").textContent="No bundle selected. Start with --study-bundle PATH to inspect an existing unified study.";return;}
  el("evidence-status").textContent="File and case fingerprints match. "+e.ledger_entries+" recorded ledger entries; "+e.evidence_records+" uncertain zero-weight evidence records. Recorded replay: "+(e.recorded_replay_matches?"matches":"not confirmed")+". No new replay or source authentication performed.";
  const table=document.createElement("table"),head=document.createElement("tr");
  for(const label of ["Analysis","Software","Claim","Fingerprint"]){const th=document.createElement("th");th.textContent=label;head.append(th);}
  table.append(head);
  for(const c of e.cases){const tr=document.createElement("tr");for(const v of [c.id,c.software_status,c.claim_state,c.report_sha256.slice(0,12)]){const td=document.createElement("td");td.textContent=v;tr.append(td);}table.append(tr);}
  el("evidence-rows").append(table);
}catch(err){el("evidence-status").textContent=String(err.message||err);}})();

let sequenceTimer=null;
function stopPlayback(){
  if(sequenceTimer!==null){clearInterval(sequenceTimer);sequenceTimer=null;}
  el("play-frames").textContent="Play recorded frames";
}
function sequenceFrames(){return result?.visualization?.frames||(result?.case==="filaments"?result.report.snapshots:[]);}
function initSequence(){
  stopPlayback();
  const frames=sequenceFrames(),fil=result.case==="filaments";
  el("sequence-panel").hidden=false;el("frame").max=String(frames.length-1);el("frame").value="0";
  el("play-frames").disabled=frames.length<2;
  for(const id of ["seq-quantity","iso-level","seq-axis","seq-slice"])el(id).parentElement.hidden=fil;
  el("seq-slice-view").hidden=fil;
  drawSequence();
}
function drawSequence(){
  const frames=sequenceFrames();if(!frames.length)return;
  const i=Number(el("frame").value),f=frames[i],fil=result.case==="filaments";
  const az=Number(el("azimuth").value),elev=Number(el("elevation").value);
  const canvas=el("seq-view"),ctx=canvas.getContext("2d");
  ctx.fillStyle="#0b1621";ctx.fillRect(0,0,canvas.width,canvas.height);
  const scale=Math.min(canvas.width,canvas.height)*.53;
  const view=p=>{const [x,y,z]=FluidVolume.project(p,az,elev);return [canvas.width/2+scale*x,canvas.height/2-scale*y,z];};
  function line(a,b,color,width){ctx.strokeStyle=color;ctx.lineWidth=width;ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.stroke();}
  const boxCorners=Array.from({length:8},(_,j)=>[j&1,(j>>1)&1,(j>>2)&1]);
  for(let j=0;j<8;j++)for(const k of [1,2,4])if(!(j&k))line(view(boxCorners[j]),view(boxCorners[j|k]),"#53697a",1);
  el("frame-spectrum").replaceChildren();
  if(fil){
    const {center,span}=FluidVolume.bounds(frames);
    const seg=[];
    f.filaments.forEach((loop,k)=>{
      const pts=loop.map(p=>view(p.map((v,j)=>(v-center[j])/span+.5)));
      pts.forEach((a,j)=>{const b=pts[(j+1)%pts.length];seg.push({a,b,depth:(a[2]+b[2])/2,color:colors[k%colors.length]});});
    });
    seg.sort((a,b)=>a.depth-b.depth).forEach(s=>line(s.a,s.b,s.color,2.8));
    el("seq-info").textContent="Frame "+(i+1)+"/"+frames.length+" · t="+f.time.toPrecision(4)+" · "+f.filaments.length+" closed centerlines · Gauss link estimates: "+(f.links.map(l=>l.estimate.toPrecision(4)).join(", ")||"not applicable")+" · common bounding cube side "+span.toPrecision(4)+".";
    return;
  }
  const key=el("seq-quantity").value,n=f.shape[0],values=f[key],range=result.visualization.global_ranges[key];
  const peak=Math.max(Math.abs(range[0]),Math.abs(range[1]));
  el("iso-level").min=key==="q"?"-100":"0";
  if(key!=="q"&&Number(el("iso-level").value)<0)el("iso-level").value="40";
  const level=peak*Number(el("iso-level").value)/100;
  const triangles=FluidVolume.isoSurface(values,n,level);
  const projected=triangles.map(t=>t.map(view));
  projected.sort((a,b)=>a.reduce((s,p)=>s+p[2],0)-b.reduce((s,p)=>s+p[2],0));
  for(const t of projected){
    const area=Math.abs((t[1][0]-t[0][0])*(t[2][1]-t[0][1])-(t[1][1]-t[0][1])*(t[2][0]-t[0][0]));
    const light=Math.min(1,area/100);
    ctx.fillStyle=key==="q"&&level<0?"rgb("+Math.round(48+30*light)+","+Math.round(90+70*light)+","+Math.round(165+70*light)+")":"rgb("+Math.round(50+100*light)+","+Math.round(130+70*light)+","+Math.round(145+60*light)+")";
    ctx.beginPath();ctx.moveTo(t[0][0],t[0][1]);ctx.lineTo(t[1][0],t[1][1]);ctx.lineTo(t[2][0],t[2][1]);ctx.closePath();ctx.fill();
  }
  const sc=el("seq-slice-view"),sx=sc.getContext("2d");
  const axis=Number(el("seq-axis").value),axes=[0,1,2].filter(a=>a!==axis);
  el("seq-slice").max=String(n-1);
  const slice=Math.min(n-1,Number(el("seq-slice").value));el("seq-slice").value=String(slice);
  const color=v=>{
    const q=peak?Math.abs(v)/peak:0;
    if(key==="q"&&v<0)return "rgb("+Math.round(24+35*q)+","+Math.round(35+90*q)+","+Math.round(50+205*q)+")";
    return "rgb("+Math.round(24+220*q)+","+Math.round(35+155*q)+","+Math.round(50+45*q)+")";
  };
  const cell=sc.width/n;
  for(let a=0;a<n;a++)for(let b=0;b<n;b++){
    const p=[0,0,0];p[axis]=slice;p[axes[0]]=a;p[axes[1]]=b;
    sx.fillStyle=color(values[(p[0]*n+p[1])*n+p[2]]);sx.fillRect(a*cell,(n-1-b)*cell,cell,cell);
  }
  el("seq-info").textContent="Frame "+(i+1)+"/"+frames.length+" · t="+f.time.toPrecision(4)+" · solver "+f.source_grid+"³, preview "+n+"³ · level "+level.toPrecision(4)+" · "+triangles.length+" triangles · global range ["+range.map(x=>x.toPrecision(4)).join(", ")+"] · slice "+["x","y","z"][axis]+"="+f.coordinates[slice].toPrecision(4)+", horizontal "+["x","y","z"][axes[0]]+", vertical "+["x","y","z"][axes[1]]+".";
  const match=result.report.snapshots.find(s=>Math.abs(s.time-f.time)<1e-12);
  if(match){
    el("frame-spectrum").append(chart({title:"Shell energy — matching diagnostic snapshot",x:"Wavenumber",y:"Dimensionless energy",series:[{label:"Energy",points:match.shells.map(s=>[s.k,s.energy])}]}));
  }else el("frame-spectrum").textContent="No stored shell diagnostic at this accepted frame; no interpolation applied.";
}
for(const id of ["frame","seq-quantity","iso-level","seq-axis","seq-slice","azimuth","elevation"])el(id).addEventListener("input",drawSequence);
el("play-frames").addEventListener("click",()=>{
  if(sequenceTimer!==null){stopPlayback();return;}
  if(sequenceFrames().length<2)return;
  el("play-frames").textContent="Pause playback";
  sequenceTimer=setInterval(()=>{const f=el("frame"),n=sequenceFrames().length;if(!n){stopPlayback();return;}f.value=String((Number(f.value)+1)%n);drawSequence();},800);
});
