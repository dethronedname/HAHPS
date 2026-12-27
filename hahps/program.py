"""Typed program descriptors and sound, deliberately incomplete equivalence rules."""
from dataclasses import dataclass, asdict
from fractions import Fraction
from itertools import permutations, product
import hashlib, json
from .algebra import C, ONE, HALF, W1, W0

PRIMITIVES = {
 'A': {'object':'exact subflow','hamiltonian':'T+V0','domain':'R^(2d)', 'structure':['symplectic','reversible'], 'order':'exact', 'requirement':'fixed PSD quadratic blocks <=12 Cartesian DOF'},
 'R1': {'object':'exact subflow','hamiltonian':'sum_F Vi - V0','domain':'R^(2d)', 'structure':['symplectic','reversible'],'order':'exact','requirement':'full original F gradients plus reference subtraction'},
 'R2': {'object':'exact subflow','hamiltonian':'sum_S Vi','domain':'R^(2d)','structure':['symplectic','reversible'],'order':'exact','requirement':'full original S gradients'},
 'S2': {'object':'approximate map','order':2,'requirement':'symmetric exact-subflow composition'},
 'Y4': {'object':'approximate map','order':4,'requirement':'triple composition of self-adjoint order-two map; smooth unconstrained H'},
}

@dataclass(frozen=True)
class Candidate:
    reference: str
    fast: tuple
    tree: tuple
    m: int
    order: int
    def descriptor(self): return asdict(self)

def trees():
    for a,b,c in permutations(('A','R1','R2')):
        yield ((a,b),c)
        yield (a,(b,c))

def enumerate_candidates():
    refs=['zero']+[f'b{b}s{s}' for b in (1,2,3,4) for s in ('half','full')]
    for r,mask,t,m,o in product(refs,range(1,7),list(trees()),(1,2,4),(2,4)):
        yield Candidate(r,tuple(i for i in range(3) if mask & (1<<i)),t,m,o)

def word(c):
    """Chronological word; unique non-root internal node has m subcycles."""
    def emit(node,dt,root=False):
        if isinstance(node,str):
            if node=='A': return [('A',dt)]
            v=[C() for _ in range(4)]
            indices=c.fast if node=='R1' else tuple(i for i in range(3) if i not in c.fast)
            for i in indices: v[i]=dt
            if node=='R1' and c.reference!='zero': v[3]=-dt
            return [('K',tuple(v))]
        n=1 if root else c.m
        h=dt*C(Fraction(1,n))
        return (emit(node[0],h*HALF)+emit(node[1],h)+emit(node[0],h*HALF))*n
    out=[]
    for w in ((ONE,) if c.order==2 else (W1,W0,W1)):
        out.extend(emit(c.tree,w,True))
    return out

def normalize(ops):
    out=[]
    for kind,v in ops:
        if out and out[-1][0]==kind:
            old=out.pop()[1]
            v=old+v if kind=='A' else tuple(x+y for x,y in zip(old,v))
        nonzero=bool(v) if kind=='A' else any(v)
        if nonzero: out.append((kind,v))
    return tuple(out)

def canonical(c):
    ops=normalize(word(c))
    # V0 is built from sum_F Hessians: its identity includes F even if adjacent
    # R1/R2 kicks algebraically erase the visible F/S labels in the word.
    ref=('zero',) if c.reference=='zero' else (c.reference,c.fast)
    return (ref,tuple((k,v.key() if k=='A' else tuple(x.key() for x in v)) for k,v in ops))

def identity(c): return hashlib.sha256(repr(canonical(c)).encode()).hexdigest()[:20]

def library():
    groups={}
    for c in enumerate_candidates():
        key=canonical(c)
        groups.setdefault(key,[]).append(c)
    return {identity(v[0]):v for v in groups.values()}

def dump_library(path):
    lib=library()
    rows=[{'id':k,'representative':v[0].descriptor(),'multiplicity':len(v),'aliases':[x.descriptor() for x in v]} for k,v in lib.items()]
    path.write_text(json.dumps({'raw':3888,'unique':len(lib),'classes':rows,'rules':['adjacent exact same-A flows merge','all adjacent potential kicks commute and merge componentwise','exact algebraic zero removal'],'limitation':'sound word equivalence; no claim of complete mathematical equivalence'},indent=2))
    return lib
