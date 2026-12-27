# Provenance and rights

## HAHPS materials

This release includes project-authored Python research source, tests, descriptions, replay code and selected numerical outputs from the project's experiments. The small chain code retains the v0.1 API. The R42–43 proposal code and R151–156 step maps are portable project extracts. The included correlation curves, summary rows and timing data are project measurements. Their source and selection are recorded in the [release record](RELEASE.md).

Copyright © 2026 Zhengxiao Yang.

- The [MIT license](LICENSE) covers all project Python files, including bundled tests and replay scripts, as well as `requirements.txt` and `.gitattributes`.
- [CC BY 4.0](LICENSE-DATA-DOCS.md) covers original HAHPS data, standalone documentation and release metadata. This includes README files, method and evidence notes, the numerical ledgers and curves, and the project-authored text in this notice.
- License texts and third-party materials retain their own terms. These grants do not relicense cited software or external research. No affiliation or endorsement is implied.

## Software used in the archived experiments

The historical records identify **GROMACS 2023.3**, CPU double precision. A preserved version record reports `2023.3-Ubuntu_2023.3_1ubuntu3`, thread-MPI, OpenMP enabled, GPU disabled and SSE4.1. The R222–226 stock-run checks required version 2023.3, double precision, one MPI thread, one OpenMP thread and SIMD 4×2. Its recorded executable SHA-256 was `cf6d7bd91955348be0f11b35b1680be94ee6b3d66dd32081c55390d0a82b7097`. These records do not establish a single identical binary for every historical run. R237–241 used GROMACS for preparation and a separate research backend for propagation.

GROMACS is copyright © 1991 onward by the GROMACS Authors and project initiators Erik Lindahl, Berk Hess and David van der Spoel. The [upstream source notice](https://raw.githubusercontent.com/gromacs/gromacs/v2023.3/src/gromacs/utility/binaryinformation.cpp) specifies the GNU Lesser General Public License, version 2.1 or later. See [upstream license text](https://raw.githubusercontent.com/gromacs/gromacs/v2023.3/COPYING), [2023.3 source release](https://doi.org/10.5281/zenodo.10017686) and [Abraham et al., SoftwareX (2015)](https://doi.org/10.1016/j.softx.2015.06.001).

No GROMACS source, binary, modified backend, native patch, force-field distribution, starting structure or third-party parameter table is included. SPC and OPLS-AA identify historical model choices only. NumPy and SciPy are separate dependencies for the examples, tests and primary-interval check. They are not redistributed here.
