# Claim-to-file map

[Replay code](../replay.py) · [Method and tests](METHOD.md) · [Provenance](../NOTICE.md)

## R237–241 · Short-time orientational memory

| Question | Included evidence | Replay check |
| --- | --- | --- |
| Are the integrals reproducible? | [120 curves](../data/curves.json), [box ledger](../data/panel.csv) | Integrate every curve. Check all five arms, strata and box IDs. |
| Does pairing matter? | [Group means](../data/integrals.csv), [paired contrasts](../data/paired.csv) | Recompute means, all ten arm contrasts per group and both standard errors. The primary mode also matches the percentile bounds. |
| Which methods qualify at a given tolerance? | [27 archived decisions](../data/gates.csv) | Recompute reference agreement, the paired screen and the extra precision screen for every group, tolerance and candidate. |
| What was cheapest? | [Box ledger](../data/panel.csv) | Compare within each box and check two clocks. Report timing scopes separately. |

### Design and observable

Each of 24 independently prepared cubic boxes contained one OPLS-AA dimethyl ether molecule and 213 rigid SPC waters in a 1.86206 nm cube. Batches A and B each had three template strata with four boxes each. The preparation used 2 ps at 300 K with velocity rescaling in GROMACS and then reassigned tangent velocities. This short preparation does not establish equilibrium.

Five configurations shared the initial state within each box. A separate research backend propagated 1.08 ps at constant volume and energy (NVE), with 271 output frames spaced by 4 fs. T used full force every 1 fs. J used 1 fs outer forces with two solute substeps and constrained water half-drifts. F, Q and R used full forces at 0.5, 0.25 and 0.125 fs respectively. Q and R are finite-step references.

The archived unit dipole axis u was the normalized sum of the two minimum-image O–H vectors. For each lag t the correlation was

```text
C2(t) = mean((3 (u(s) · u(s+t))² - 1) / 2)
I     = sum over 250 intervals of 2 fs × (C2(t) + C2(t + 4 fs))
```

The mean combined all waters and 21 origins s from 0 to 80 fs in 4 fs steps. The JSON key concatenates the decimal box seed and arm letter. Each array has 251 values at 0 through 1,000 fs. The panel records I in fs, batch, layer (template), arm and the available timing measurements. The independent unit is the box. Neither waters nor time origins count as additional independent boxes. C2 is invariant to axis reversal and the integral covers only the first picosecond. It cannot establish a full relaxation time, spectrum or equilibrium property.

### Uncertainty and decisions

For A, B and pooled AB in that order, sample four whole boxes with replacement in each batch × template stratum, keeping the five arms together. Use 20,000 replicates per group and linear 2.5th and 97.5th percentiles. The primary analysis uses NumPy PCG64 seed 237241 with stratum-major draws. The independent standard-library check uses seed 2410237 and replicate-major draws. The streams produce slightly different intervals and agree on the 27 decisions. Only four boxes per stratum limit interval reliability.

For a scalar or paired difference with stratum sample variances v, the reported standard error is sqrt(sum(4v)) / number of boxes. The independent-arm comparison combines the two marginal standard errors in quadrature. This counterfactual calculation requires no extra trajectories. For T minus R the pooled mean difference is −0.146 fs, with paired standard error 1.869 fs versus 8.042 fs under independence.

The paired screen requires the entire Q−R interval and both candidate-minus-reference intervals to lie in [−b, b]. The additional precision screen also requires both the candidate mean interval half-width and the half-width of the envelope of Q and R mean intervals to be at most b. These are sensitivity checks, with no joint confidence guarantee. A dash means unresolved.

| b (fs) | Paired A | Paired B | Paired AB | Precision A or B individually | Precision AB |
| ---: | --- | --- | --- | --- | --- |
| 1 | — | — | — | — | — |
| 5 | F | F | T J F | — | — |
| 10 | T J F | T J F | T J F | — | T J F |

Pooled means in T, J, F, Q, R order were 429.707, 430.853, 429.699, 429.695 and 429.853 fs. At b = 10 fs the primary pooled reference half-width was 9.628 fs, while 1.96 times the R standard error alone was 11.265 fs. The result depends on the uncertainty convention. No application-specific tolerance was established.

### Timing scope

One warm, single-thread, double-precision measurement per priced arm and box. QPC is wall time in seconds and RAW is a second clock check. The recorded T/J/F means were 2.258/2.382/4.149 s in A and 2.235/2.414/4.127 s in B. A counted input reading, list construction, forces and output through file sync and close, excluding additional diagnostics. B also counted main-node energies, diagnostics, raw moments and persistence. A has no Q/R times. B has them, but only T/J/F were priced throughout. The 24/24 result compares within boxes. Combining these timing scopes into one benchmark would be misleading.

## R222–226 · Two separate delivery requests

| Evidence | Role |
| --- | --- |
| [labels](../data/labels.csv) | 18 primary-tolerance rows. Recheck each archived velocity error bracket against its budget and retain physical and 8 ps audit flags A and E8 as supplied. |
| [clocks](../data/clocks.csv) | 18 measured delivery times in seconds from two opposite execution orders. Average QPC over the two scenes for each box and arm. RAW is a consistency check. |
| [route](../data/route.csv) | Six archived lookup decisions. Check eligibility and charge a measured lookup fee for each independent request. The lookup library and training records are excluded. |

One ethanol in 94 methanols, OPLS-AA, three independent boxes and one held-out chemical combination. V10 used full velocity Verlet at 0.4 fs. M12 and M16 used leapfrog multiple time stepping at 1/3 and 1/4 fs with nonbonded and PME updates every two steps. The primary tolerance was 0.25% of the relevant 300 K thermal velocity scale.

- S measured the RMS ethanol all-atom vector velocity error, with budget 5.667616 m/s.
- L measured the RMS methanol C–O radial velocity error, with budget 1.507426 m/s.

Labels used 4 through 80 fs at 4 fs intervals, with 1/30 and 1/60 fs reference steps. The lo and hi bounds reflect finite-reference sensitivity. They are not statistical confidence limits. All three methods passed S, only M16 passed L. The physical checks are archived inputs. The replay cannot redo force, constraint or energy audits. The velocity labels do not certify accuracy over the 8 ps delivery.

Each timed 8 ps delivery included initialization, input preparation, execution, extraction, projection, writing 2,001 synchronized frames, sync and hashing. The following sums use the same underlying times for each policy, across all three boxes.

| Cost comparison | Seconds |
| --- | ---: |
| Two separate orders, fixed M16 twice | 101.09606190 |
| S on M12 and L on M16 before lookup fees | 89.80130150 |
| Existing library lookup fees for six requests | 0.01073588 |
| Two separate orders with lookup | 89.81203738 |
| One joint order per box satisfying both targets with M16 | 50.54803095 |

The reduction is 100 × (1 − 89.81203738 / 101.09606190) = 11.1617%. This pricing excludes building the historical library, original box preparation, warm-up and separate validation work. A hard-coded choice per target achieved the same gross route without the lookup fees. The joint task has zero saving. This small retrospective price comparison does not establish a general selector advantage.
