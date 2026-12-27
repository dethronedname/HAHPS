"""Exact Q(2**(1/3)) coefficients. No tolerance-based mathematical deduplication."""
from dataclasses import dataclass
from fractions import Fraction as F

@dataclass(frozen=True)
class C:
    a: F = F(0)
    b: F = F(0)
    c: F = F(0)

    def __post_init__(self):
        for x in ('a','b','c'): object.__setattr__(self, x, F(getattr(self,x)))
    def __add__(self, y):
        y = y if isinstance(y,C) else C(y)
        return C(self.a+y.a,self.b+y.b,self.c+y.c)
    __radd__ = __add__
    def __neg__(self): return C(-self.a,-self.b,-self.c)
    def __sub__(self,y): return self + -y if isinstance(y,C) else self+C(-y)
    def __mul__(self,y):
        y = y if isinstance(y,C) else C(y)
        v = [F(0)]*5
        for i,x in enumerate((self.a,self.b,self.c)):
            for j,z in enumerate((y.a,y.b,y.c)): v[i+j] += x*z
        return C(v[0]+2*v[3],v[1]+2*v[4],v[2])
    __rmul__ = __mul__
    def __float__(self):
        r=2**(1/3)
        return float(self.a)+float(self.b)*r+float(self.c)*r*r
    def key(self): return tuple(str(x) for x in (self.a,self.b,self.c))
    def __bool__(self): return bool(self.a or self.b or self.c)

ONE=C(1)
HALF=C(F(1,2))
W1=C(F(2,3),F(1,3),F(1,6))
W0=ONE-2*W1
