"""Shared float64 CPU backend, counted derivatives and physical output processing."""
from dataclasses import dataclass, field
from time import perf_counter
import numpy as np
from .model import Reference
from .program import word, normalize
from .algebra import C, HALF, ONE, W1, W0

@dataclass
class Counters:
    gradients: list=field(default_factory=lambda:[0,0,0])
    hvps: list=field(default_factory=lambda:[0,0,0])
    reference_gradients: int=0
    A_flows: int=0
    drifts: int=0
    kicks: int=0
    physical_outputs: int=0
    original_energy_evaluations: int=0

class ForceCache:
    def __init__(self,model,ref,counters): self.m=model; self.r=ref; self.c=counters; self.clear()
    def clear(self): self.g={}
    def gradient(self,k,q):
        if k not in self.g:
            if k==3: self.g[k]=self.r.gradient(q); self.c.reference_gradients+=1
            else: self.g[k]=self.m.gradient(k,q); self.c.gradients[k]+=1
        return self.g[k]
    def full(self,q): return sum(self.gradient(k,q) for k in range(3))
    def hg(self,q):
        v=self.full(q)/self.m.mass
        self.c.hvps=[x+1 for x in self.c.hvps]
        return sum(self.m.hvp(k,q,v) for k in range(3))

def baseline_word(name):
    k=tuple([HALF]*3+[C()])
    base=[('K',k),('A',ONE),('K',k)]
    if name=='verlet': return normalize(base)
    if name=='yoshida4':
        return normalize([(kind,v*w if kind=='A' else tuple(z*w for z in v)) for w in (W1,W0,W1) for kind,v in base])
    raise ValueError(name)

def processor_word(h,omega,kind,inverse=False):
    """Exact source-defined GMDA core42 processor words (P2/P4 labels)."""
    if not kind: return []
    kappa=.0013744643306093218/2
    s=omega*h*h; t=kappa*h*h/omega
    if kind==2: ops=[('D',s),('U',t),('D',-s),('U',-t)]
    elif kind==4:
        s/=np.sqrt(2); t/=np.sqrt(2)
        ops=[('D',s),('U',t),('D',-s),('U',-t),('D',-s),('U',-t),('D',s),('U',t)]
    else: raise ValueError(kind)
    return [(k,-v) for k,v in reversed(ops)] if inverse else ops

class Prepared:
    def __init__(self,model,method,h,literal=False):
        self.m=model; self.h=h; self.method=method; self.processor=0
        self.r=Reference(model,method.reference,method.fast) if not isinstance(method,str) else Reference(model,'zero',())
        if not isinstance(method,str): ops=word(method) if literal else normalize(word(method))
        elif method in ('verlet','yoshida4'): ops=baseline_word(method)
        elif method in ('chin4a','sc05','p2','p4'):
            if method=='chin4a':
                self.ops=[('G',(h/6,0.)),('D',h/2),('G',(2*h/3,h**3/36)),('D',h/2),('G',(h/6,0.))]
            else:
                t0=.14232647378725444; t1=.5-t0
                v1=1/(6*(1-2*t0)**2); v2=1-2*v1
                u0=(1-1/(1-2*t0)+1/(6*(1-2*t0)**3))/12
                self.ops=[('D',t0*h),('G',(v1*h,0.)),('D',t1*h),('G',(v2*h,2*u0*h**3)),('D',t1*h),('G',(v1*h,0.)),('D',t0*h)]
            self.processor=int(method[-1]) if method in ('p2','p4') else 0
            # Generic-chain adaptation of a fixed dimensional scale; not the molecular trace heuristic.
            self.omega=float(np.sqrt(np.max(np.linalg.eigvalsh(model.hessian0((0,1,2))/np.sqrt(model.mass[:,None]*model.mass[None,:]))))) if self.processor else 1.
            return
        else: raise ValueError(method)
        self.ops=[]
        for kind,v in ops:
            if kind=='A':
                t=float(v)*h
                self.ops.append(('B',self.r.flow_matrices(t)) if self.r.blocks else ('D',t))
            else: self.ops.append(('K',tuple(float(z)*h for z in v)))

    def process(self,q,p,cache,inverse=False):
        for k,t in processor_word(self.h,self.omega,self.processor,inverse):
            if k=='D': q+=t*p/self.m.mass; cache.clear(); cache.c.drifts+=1
            else: p-=t*cache.hg(q); cache.c.kicks+=1

    def step(self,q,p,cache):
        for kind,v in self.ops:
            if kind=='D': q+=v*p/self.m.mass; cache.clear(); cache.c.drifts+=1
            elif kind=='B':
                for ix,B,D,E,F in v:
                    x=q[ix].copy(); y=p[ix].copy()
                    q[ix]=B@x+D@y; p[ix]=E@x+F@y
                cache.clear(); cache.c.A_flows+=1
            elif kind=='K':
                for k,t in enumerate(v):
                    if t: p-=t*cache.gradient(k,q)
                cache.c.kicks+=1
            else:
                t,fg=v; g=cache.full(q)
                p-=t*g
                if fg: p+=fg*cache.hg(q)
                cache.c.kicks+=1

def integrate(model,method,h,T,output_dt,sink=None,literal=False):
    """Clock includes reference build, schedule lowering, all maps and physical output.

    Optional sink writes final output inside the primary production timer. Compilation/search
    of the symbolic candidate library is outside; numerical lowering is conservatively inside.
    """
    start=perf_counter(); prepared=Prepared(model,method,h,literal)
    prep=perf_counter()-start
    n=round(T/abs(h)); stride=round(output_dt/abs(h))
    if n<1 or stride<1 or abs(n*abs(h)-T)>1e-9 or abs(stride*abs(h)-output_dt)>1e-9 or n%stride: raise ValueError('Step/output times must divide frozen horizon')
    c=Counters(); cache=ForceCache(model,prepared.r,c)
    q=model.q0.copy(); p=model.p0.copy()
    states=[]; energies=[]; failure=None
    def output(initial=False):
        x=q.copy(); y=p.copy()
        if not initial and prepared.processor:
            cc=ForceCache(model,prepared.r,c); prepared.process(x,y,cc,True)
        states.append(np.r_[x,y]); energies.append(model.energy(x,y))
        c.physical_outputs+=1; c.original_energy_evaluations+=1
    output(True)
    if prepared.processor: prepared.process(q,p,cache)
    with np.errstate(over='ignore',invalid='ignore'):
        for i in range(n):
            prepared.step(q,p,cache)
            if not np.isfinite(q).all() or not np.isfinite(p).all() or np.max(np.abs(q))>1e8 or np.max(np.abs(p))>1e10:
                failure={'step':i+1,'time':(i+1)*abs(h),'kind':'nonfinite_or_divergence'}; break
            if (i+1)%stride==0: output()
    states=np.asarray(states); energies=np.asarray(energies)
    if sink is not None:
        with open(sink,'wb') as f:
            np.savez(f,states=states,energies=energies,times=np.arange(len(states))*output_dt)
            f.flush()
            __import__('os').fsync(f.fileno())
    elapsed=perf_counter()-start
    return {'states':states,'energies':energies,'failure':failure,'wall_s':elapsed,'preparation_s':prep,'counters':c.__dict__}
