"use strict";
// Pure bounded periodic marching tetrahedra and orthographic projection.
(function(root){
  const corners=[[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1],[1,0,1],[1,1,1],[0,1,1]];
  const tets=[[0,1,2,6],[0,2,3,6],[0,3,7,6],[0,7,4,6],[0,4,5,6],[0,5,1,6]];
  function isoSurface(values,n,level){
    if(!Number.isInteger(n)||n<2||n>16||values.length!==n**3||!Number.isFinite(level)||!values.every(Number.isFinite))
      throw Error("Invalid sampled scalar grid");
    const at=(x,y,z)=>values[((x%n)*n+y%n)*n+z%n];
    const out=[];
    const add=(a,b,c)=>{
      const u=b.map((x,i)=>x-a[i]),v=c.map((x,i)=>x-a[i]);
      const cross=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];
      if(Math.hypot(...cross)>1e-12)out.push([a,b,c]);
    };
    for(let x=0;x<n;x++)for(let y=0;y<n;y++)for(let z=0;z<n;z++){
      const p=corners.map(c=>[(x+c[0])/n,(y+c[1])/n,(z+c[2])/n]);
      const v=corners.map(c=>at(x+c[0],y+c[1],z+c[2]));
      if(v.every(a=>a>=level)||v.every(a=>a<level))continue;
      const edge=(i,j)=>{
        const f=(level-v[i])/(v[j]-v[i]);
        return p[i].map((a,k)=>a+f*(p[j][k]-a));
      };
      for(const tet of tets){
        const a=tet.filter(i=>v[i]>=level),b=tet.filter(i=>v[i]<level);
        if(a.length===0||b.length===0)continue;
        if(a.length===1)add(...b.map(i=>edge(a[0],i)));
        else if(b.length===1)add(...a.map(i=>edge(i,b[0])));
        else{
          const p0=edge(a[0],b[0]),p1=edge(a[0],b[1]),p2=edge(a[1],b[0]),p3=edge(a[1],b[1]);
          add(p0,p1,p2);add(p1,p3,p2);
        }
      }
    }
    return out;
  }
  function project(p,azimuth,elevation){
    const [x,y,z]=p.map(a=>a-.5),a=azimuth*Math.PI/180,b=elevation*Math.PI/180;
    const u=x*Math.cos(a)-y*Math.sin(a),v=x*Math.sin(a)+y*Math.cos(a);
    return [u,z*Math.cos(b)-v*Math.sin(b),v*Math.cos(b)+z*Math.sin(b)];
  }
  function bounds(frames){
    const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
    for(const f of frames)for(const loop of f.filaments)for(const p of loop)
      for(let k=0;k<3;k++){lo[k]=Math.min(lo[k],p[k]);hi[k]=Math.max(hi[k],p[k]);}
    const center=lo.map((a,k)=>(a+hi[k])/2);
    const span=Math.max(...hi.map((a,k)=>a-lo[k]),1e-12);
    return {center,span};
  }
  const api={isoSurface,project,bounds};
  if(typeof module!=="undefined"&&module.exports)module.exports=api;
  else root.FluidVolume=api;
})(typeof globalThis!=="undefined"?globalThis:this);
