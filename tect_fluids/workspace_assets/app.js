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
  result=null;el("field-panel").hidden=true;download.disabled=true;el("name").textContent="—";el("checks").textContent="—";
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
