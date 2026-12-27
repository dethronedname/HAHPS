"""Frozen 3D oscillator chain. All derivatives include full registered potentials."""
from dataclasses import dataclass
import numpy as np

@dataclass
class Chain:
    n: int=8
    seed: int=1701
    nonlinear: bool=True
    def __post_init__(self):
        self.d=3*self.n
        self.mass=np.tile(np.array([1.,1.2,.8]),self.n)
        self.omega=np.tile(np.array([2.,5.,12.]),self.n)
        self.diag=self.mass*self.omega**2
        self.i,self.j=np.triu_indices(self.n,1)
        self.weights=0.3/(1+(self.j-self.i))**2
        rng=np.random.default_rng(self.seed)
        self.q0=rng.normal(0,.2,self.d)
        self.p0=rng.normal(0,.3,self.d)

    def potential(self,k,q):
        x=q.reshape(self.n,3)
        if k==0: return .5*np.dot(self.diag*q,q)
        if k==1:
            z=x[1:]-x[:-1]
            return float(np.sum(1.5*z*z+(.4*z**4 if self.nonlinear else 0)))
        z=x[self.i]-x[self.j]
        return float(np.sum(self.weights[:,None]*(1-np.cos(z) if self.nonlinear else .5*z*z)))

    def gradient(self,k,q):
        if k==0: return self.diag*q
        x=q.reshape(self.n,3); g=np.zeros_like(x)
        if k==1:
            z=x[1:]-x[:-1]; f=3*z+(1.6*z**3 if self.nonlinear else 0)
            g[1:]+=f; g[:-1]-=f
        else:
            z=x[self.i]-x[self.j]
            f=self.weights[:,None]*(np.sin(z) if self.nonlinear else z)
            np.add.at(g,self.i,f); np.add.at(g,self.j,-f)
        return g.ravel()

    def hvp(self,k,q,v):
        if k==0: return self.diag*v
        x=q.reshape(self.n,3); z=v.reshape(self.n,3); out=np.zeros_like(x)
        if k==1:
            dx=x[1:]-x[:-1]; dz=z[1:]-z[:-1]
            f=(3+(4.8*dx*dx if self.nonlinear else 0))*dz
            out[1:]+=f; out[:-1]-=f
        else:
            f=self.weights[:,None]*(np.cos(x[self.i]-x[self.j]) if self.nonlinear else 1)*(z[self.i]-z[self.j])
            np.add.at(out,self.i,f); np.add.at(out,self.j,-f)
        return out.ravel()

    def hessian0(self,indices):
        eye=np.eye(self.d); q=np.zeros(self.d)
        return sum(np.column_stack([self.hvp(k,q,v) for v in eye]) for k in indices)

    def energy(self,q,p): return .5*np.dot(p/self.mass,p)+sum(self.potential(k,q) for k in range(3))

    def rhs(self,t,z):
        q,p=np.split(z,2)
        return np.r_[p/self.mass,-sum(self.gradient(k,q) for k in range(3))]

class Reference:
    """V0=1/2 q^T K q at fixed q*=0; no moving center or refit."""
    def __init__(self,model,name,fast):
        self.model=model; self.name=name; self.blocks=[]
        if name=='zero': return
        atoms=int(name[1]); strength=.5 if name.endswith('half') else 1.
        H=model.hessian0(fast)
        for begin in range(0,model.d,3*atoms):
            ix=np.arange(begin,min(begin+3*atoms,model.d))
            K=strength*H[np.ix_(ix,ix)]
            s=np.sqrt(model.mass[ix]); L=K/s[:,None]/s[None,:]
            lam,U=np.linalg.eigh(L)
            if lam.min() < -1e-11: raise ValueError('Reference must be PSD')
            self.blocks.append((ix,K,s,U,np.sqrt(np.maximum(lam,0))))

    def gradient(self,q):
        g=np.zeros_like(q)
        for ix,K,_,_,_ in self.blocks: g[ix]=K@q[ix]
        return g

    def flow_matrices(self,t):
        out=[]
        for ix,K,s,U,w in self.blocks:
            co=np.cos(w*t); si=t*np.sinc(w*t/np.pi)
            B=(U*co)@U.T; D=(U*si)@U.T; E=(U*(-w*w*si))@U.T
            out.append((ix,B*s[None,:]/s[:,None],D/s[:,None]/s[None,:],E*s[:,None]*s[None,:],B*s[:,None]/s[None,:]))
        return out
