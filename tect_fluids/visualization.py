"""Bounded visualization samples of actual accepted 3D solver states."""
import numpy as np

QUANTITIES=("speed","vorticity","q")

def sample(model,u,t):
    # Sample after computing derivatives on the original solver grid.
    n=model.n;stride=2 if n in (24,32) else 1
    sl=(slice(None,None,stride),)*3
    v=model.real(u);w=model.real(model.curl(u))
    g=np.array([[model.real(1j*model.k[j]*u[i]) for j in range(3)] for i in range(3)])
    q=-.5*np.einsum("ijxyz,jixyz->xyz",g,g)
    m=n//stride
    return {"time":float(t),"source_grid":n,"stride":stride,"shape":[m,m,m],"axis_order":"xyz",
            "coordinates":(2*np.pi*np.arange(0,n,stride)/n).tolist(),
            "speed":np.linalg.norm(v,axis=0)[sl].ravel().tolist(),
            "vorticity":np.linalg.norm(w,axis=0)[sl].ravel().tolist(),
            "q":q[sl].ravel().tolist()}

class Capture:
    """Initial and first accepted states at/after eight equally spaced targets."""
    def __init__(self,duration):
        self.duration=duration;self.next=0;self.frames=[]
    def __call__(self,model,u,t):
        if self.next>8 or t+1e-12<self.duration*self.next/8:return
        self.frames.append(sample(model,u,t))
        while self.next<=8 and t+1e-12>=self.duration*self.next/8:self.next+=1
    def report(self):
        if not self.frames or abs(self.frames[-1]["time"]-self.duration)>1e-10:
            raise ArithmeticError("visualization missed final state")
        ranges={}
        for key in QUANTITIES:
            ranges[key]=[min(min(f[key]) for f in self.frames),max(max(f[key]) for f in self.frames)]
        return {"schema_version":1,"kind":"periodic_scalar_sequence","frames":self.frames,
                "global_ranges":ranges,"domain_period":float(2*np.pi),
                "scope":"Computed accepted states, bounded sampled grids; no temporal interpolation or certified surface topology"}
