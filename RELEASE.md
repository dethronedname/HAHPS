# Archival release r241

This is a selected scientific record of a retired project. The archive version is separate from the original package API. The source example and numerical replay are independent entry points. The release tag is `r241`. The project is retired.

## Evidence lineage

| Source | Selection and verification |
| --- | --- |
| Project snapshot | The 13 original Python and dependency files match the tracked source bytes after normalizing line endings to LF. The explanations, replay and release checks were prepared for this release. |
| R237–241 evidence ZIP | SHA-256 `cce0c5f611fed12ca60b45e704fceaf054196435b087fd9bb0fcdcc16f9baddd`. ZIP integrity and all 27 entries in its internal digest table were checked before selection. The ZIP is excluded. |
| R237–241 rows | The complete numerical curves and gate table were preserved. Panel, integrals and paired tables retain only the columns used here. Preparation records showed 24 distinct initial box, position, velocity and thermostat seed identities. Those original records and raw trajectories are excluded. |
| R222–226 ledger | The source manifest hash `fefaf7308735e6ec59ab751512304e677e65fa1fd9c026a2ff5c6d927884deea` matched the R241 historical index. Selection verified each input digest. Clocks use the race phase, labels use fraction 0.0025, and the route joins the corresponding prior choices with their recorded per-box computation charges. |
| Version evidence | The archived GROMACS version record matched SHA-256 `94c7b7ee251923c0cb369b26b08d5767a47dbd6ed88820d4f3134bebf4fe6f4f`. See [NOTICE](NOTICE.md) for scope. |

R241 reanalyzed previously measured data. Earlier curves and some results had already been seen. Locking the numerical analysis before recomputing integrals does not make it a blinded new experiment. The December final verification was a Python standard-library replay of tables and ledgers. Neither that verification nor this package regenerates trajectories or timings.

## Local acceptance procedure

Use LF text files as supplied. [SHA256SUMS](SHA256SUMS) contains every release file except itself. Each line records a hexadecimal SHA-256, two spaces and the relative path. Preserve an independently trusted digest of that manifest to check its authenticity. File checks alone do not authenticate authorship.

| Command | Expected result |
| --- | --- |
| `python -I -S -B replay.py` | File integrity, 120 integrated curves, 27 decisions, two-order cost and joint control, using the standard library |
| `python -B replay.py --primary` | Also match the 15 mean intervals, 30 paired intervals and all decision widths within 0.000001 fs of the archived decimal tables |
| `python -B verify.py` | Both replays, 13 chain and proposal tests, 2 step-map tests, four finite example evaluations and final PASS |

Review environment: Windows, Python 3.12.12, NumPy 2.3.5, SciPy 1.16.3. The basic replay requires none of these third-party packages. No generated caches, installation artifacts, build logs, external datasets or version-control metadata belong to this file set.
