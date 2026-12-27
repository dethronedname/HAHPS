"""Proposal-only smoke tests. Mock feedback is never a timing measurement."""
import unittest
from hahps.r43 import DEV, ids, auto, choose


class SearchProtocol(unittest.TestCase):
    def test_protocol(self):
        self.assertEqual(len(ids), 20)
        self.assertNotIn("W24", ids)
        for policy in ("uniform", "manual", "evolution"):
            for i, seed in enumerate(DEV):
                first = auto(policy, i, 1, {})
                if policy == "manual":
                    self.assertEqual(first, ["W14", "X24"])
                past = [dict(id=k, passed=(j==1), mean=0.5+j, score=0.1)
                        for j,k in enumerate(first)]
                self.assertEqual(choose(past), first[1])
                packet = dict(prior={str(seed): past},
                              remaining={str(seed): [k for k in ids if k not in first]})
                second = auto(policy, i, 2, packet)
                self.assertEqual(len(set(first + second)), 4)
                self.assertLessEqual(set(first + second), set(ids))
                if policy == "evolution":
                    for item in first:
                        self.assertEqual(sum(a!=b for a,b in zip(item,"W24")),1)

    def test_veto(self):
        self.assertIsNone(choose([dict(id="X24", passed=False, mean=0.0)]))
        self.assertEqual(choose([dict(id=k, passed=True, mean=2, score=.15)
                                 for k in ("X24","W14")]), "W14")
