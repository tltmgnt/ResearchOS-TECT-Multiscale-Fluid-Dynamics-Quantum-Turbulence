"use strict";
const assert=require("node:assert/strict");
const {isoSurface,project,bounds}=require("../tect_fluids/workspace_assets/volume.js");
const n=4;
const constant=Array(n**3).fill(1);
assert.equal(isoSurface(constant,n,0).length,0);
assert.equal(isoSurface(constant,n,2).length,0);
assert.equal(isoSurface(constant,n,1).length,0);
const field=Array.from({length:n**3},(_,i)=>Math.sin(2*Math.PI*Math.floor(i/n**2)/n));
const triangles=isoSurface(field,n,.5);
assert.ok(triangles.length>0);
let area=0;
for(const tri of triangles){
  for(const p of tri){
    assert.ok(p.every(v=>Number.isFinite(v)&&v>=0&&v<=1));
    assert.ok(Math.abs(p[0]-.125)<1e-12||Math.abs(p[0]-.375)<1e-12);
  }
  const a=tri[1].map((v,i)=>v-tri[0][i]),b=tri[2].map((v,i)=>v-tri[0][i]);
  area+=Math.hypot(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])/2;
}
assert.ok(Math.abs(area-2)<1e-12);
assert.throws(()=>isoSurface([NaN],n,0));
assert.throws(()=>isoSurface(constant,17,0));
assert.deepEqual(project([.5,.5,.5],90,45),[0,0,0]);
assert.ok(Math.abs(Math.hypot(...project([1,1,1],35,25))-Math.sqrt(.75))<1e-12);
assert.deepEqual(bounds([{filaments:[[[0,0,0],[1,2,3]]]},{filaments:[[[4,0,0]]]}]),{center:[2,1,1.5],span:4});
console.log("Volume geometry checks passed");
