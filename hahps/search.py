"""Proposal-only policies. Shared evaluator/cache lives in the runner."""
import random

class RandomWithoutReplacement:
    def __init__(self,ids,seed):
        self.ids=list(ids); random.Random(seed).shuffle(self.ids)
    def propose(self,history): return self.ids.pop() if self.ids else None

class Evolution:
    """Discrete tournament selection + descriptor mutation, without replacement."""
    def __init__(self,lib,seed,initial=4):
        self.lib=lib; self.rng=random.Random(seed); self.unseen=set(lib); self.initial=initial
    def propose(self,history):
        if not self.unseen: return None
        # history entries (candidate_id, scalar feedback); evaluator/tiers identical across policies.
        valid=[(k,v) for k,v in history if k in self.lib]
        if len(valid)<self.initial: key=self.rng.choice(sorted(self.unseen))
        else:
            parent=min(self.rng.sample(valid,min(3,len(valid))),key=lambda x:x[1])[0]
            a=self.lib[parent][0]
            def distance(key):
                b=self.lib[key][0]
                return sum((a.reference!=b.reference,a.fast!=b.fast,a.tree!=b.tree,a.m!=b.m,a.order!=b.order))
            near=[k for k in sorted(self.unseen) if distance(k)==1]
            key=self.rng.choice(near or sorted(self.unseen))
        self.unseen.remove(key); return key

class ExternalAI:
    """No API access or keys. A legitimate caller may submit library IDs with provenance."""
    def __init__(self,callback): self.callback=callback
    def propose(self,history):
        if self.callback is None: raise RuntimeError('AI unavailable: no authorized model channel')
        return self.callback(history)

def anytime_trace(policy,oracle,budget,initial_feedback=()):
    history=list(initial_feedback); seen={k for k,v in history}; trace=[]
    for step in range(budget):
        key=policy.propose(history)
        if key is None: break
        if key in seen: raise ValueError('Repeated proposal violates shared without-replacement contract')
        seen.add(key); score=oracle(key); history.append((key,score))
        trace.append({'evaluation':step+1,'id':key,'score':score,'best':min(x[1] for x in history)})
    return trace
