# HAHPS

**Hardware-Aware Hamiltonian Program Synthesis** · Retired research prototype · `r241`

HAHPS explored how to compare integration programs when a scientific observable, a numerical tolerance and the cost of delivering the output all matter. This snapshot preserves the prototype and two experiments that show why the comparison matters.

## Replay the evidence

From the project root, use Python 3.10 or later. This command needs only the standard library. It checks the file manifest, integrates 120 archived dipole correlation curves, repeats the stratified uncertainty analysis and reconstructs a separate delivery-cost comparison.

```sh
python -I -S -B replay.py
```

Look for `All 27 decision rows agree` and the final `PASS`. No network, GROMACS installation, model service, raw trajectory or original research directory is needed. The replay starts from **archived numerical outputs**. It cannot test the original forces, regenerate coordinates or benchmark a machine.

## Run the prototype

With NumPy and SciPy available as specified in [requirements.txt](requirements.txt), run a deterministic chain example, reproduce the original bootstrap intervals, or run all checks including the example and tests.

```sh
python -B smoke.py
python -B replay.py --primary
python -B verify.py
```

The example enumerates 3,888 program descriptions, groups them into 2,440 classes using conservative algebraic rules and evaluates four representatives. [Method notes](docs/METHOD.md) explain the search and the separate [T/J stepping interface](local/j/README.md). A validated molecular backend would be needed for a physical simulation.

## What survived the comparisons?

| Question | Archived result | What changes the answer? |
| --- | --- | --- |
| Which configuration cost least for the water dipole observable? | T was cheapest in 24 of 24 boxes among the three candidates timed throughout. | At 5 fs tolerance only F met the paired screen in each batch separately. Pooling the boxes admitted all three. At 1 fs even the two fine references were unresolved. |
| Did choosing a configuration by requested output reduce cost? | With an existing lookup library, two separately requested deliveries cost 89.812 s versus 101.096 s with fixed M16, a reduction of 11.16% across three boxes. | Library construction was excluded. A single joint delivery used M16 in either case, with no saving. A fixed rule per target also made the same choices. |

These observations provide no evidence of a general MD speedup, a new physical mechanism or superiority of a particular search policy. The experiments used different molecules, objectives and timing protocols.

See the [claim-to-file map](docs/EVIDENCE.md) for definitions and qualifications, the [release record](RELEASE.md) for verification and omissions, and [provenance and rights](NOTICE.md) for permissions.

## License

Copyright © 2026 Zhengxiao Yang. The project source and tests use the [MIT license](LICENSE). The numerical data and documentation use [CC BY 4.0](LICENSE-DATA-DOCS.md). See the [scope of each license](NOTICE.md).

## Citation

Zhengxiao Yang. *HAHPS: Hardware-Aware Hamiltonian Program Synthesis*, archival research release `r241`. Specify the experiment and tolerance alongside the [software citation](CITATION.cff). The core module retains its historical version `0.1.0`.
