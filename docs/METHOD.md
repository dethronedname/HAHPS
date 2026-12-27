# What the source implements

## Program construction

The executable example is an unconstrained chain. In [program.py](../hahps/program.py), a candidate specifies a reference quadratic, a fast subset of three potential terms, a binary composition tree, an inner subcycle count and a nominal order.

The three subflows use the kinetic energy plus the reference potential, the fast potential minus that reference, and the remaining slow potential. Reference subtraction preserves the intended Hamiltonian. A symmetric composition can be used directly or as the building block of a fourth-order triple composition. Formal order alone gives no stability or accuracy guarantee for a particular step.

There are nine reference choices, six nontrivial fast subsets, twelve ordered trees, three inner counts and two orders. The normalizer merges consecutive identical reference flows and consecutive potential kicks and removes exact zeros. Reference identity retains the fast subset when the reference depends on it. These rules find some equivalences and can miss others.

| Source | Scope |
| --- | --- |
| [algebra](../hahps/algebra.py), [program](../hahps/program.py) | Exact coefficient arithmetic, word construction, canonical representation and IDs |
| [model](../hahps/model.py), [engine](../hahps/engine.py) | Small chain, quadratic reference flows, candidate and baseline integration |
| [search](../hahps/search.py), [r43](../hahps/r43.py) | Proposal interfaces and a separate historical two-batch proposal example. Development records and external proposal services are excluded. |
| [smoke](../smoke.py) | Seed 43, four evaluations, step 0.025, horizon 0.4, sample interval 0.2. The objective is the maximum absolute sampled energy change. |
| [core tests](../tests/test_hahps.py), [proposal tests](../tests/test_r43.py) | Numerical and algebraic checks, reversibility, known-method convergence on toy systems and proposal behavior |
| [kernel](../local/j/kernel.py), [kernel tests](../local/j/test_j.py) | Separate constrained step interface with a manufactured load. The chain search does not invoke a molecular backend. |

## An example with the supplied library

Run this from the project root in the same environment as the tests.

```python
from hahps.program import library

classes = library()
print(sum(len(group) for group in classes.values()), len(classes))
```

The expected output is `3888 2440`. For a complete evaluation with finite scores, run `python -B smoke.py`. Running the chain cannot recreate the molecular measurements in the [evidence tables](EVIDENCE.md).
