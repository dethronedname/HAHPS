"""Portable extract of the R42 grammar and R43 two-batch proposal code.

The development records are external. This module never runs a simulation or
queries a language model. Each task uses its own prior with deterministic RNG.
"""
import itertools
import random

DEV = (26123011, 26123013)
EXCLUDED = frozenset(("W04", "X04", "X14", "W24"))
ids = sorted("".join(x) for x in itertools.product("WXH", "0123", "46")
             if "".join(x) not in EXCLUDED)


def rank(z):return (z['mean'],z['score'],z['id'])
def choose(records):
 good=sorted([r for r in records if r['passed']],key=rank)
 return good[0]['id']if good else None
def auto(h,ix,j,pa):
 rng=random.Random([431611,431613][ix])
 if h=='manual':return [['W14','X24'],['W34','X34']][j-1]
 if h=='uniform':return rng.sample(ids,4)[(j-1)*2:j*2]
 assert h=='evolution'
 key=str(DEV[ix])
 def mutate(par,allowed):
  ans=[]
  for step in [1,2,3]:
   subset=[x for x in allowed if sum(a!=b for a,b in zip(par,x))==step]
   ans+=rng.sample(subset,min(len(subset),2-len(ans)))
   if len(ans)==2:return ans
 first=mutate('W24',ids)
 if j==1:return first
 return mutate(choose(pa['prior'][key])or'W24',pa['remaining'][key])
