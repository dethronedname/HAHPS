# T and J stepping maps

Run `python -B -m unittest discover -s local/j -v` from the project root. The tests use a manufactured spring, external forces, unequal masses and a linear constraint. They check impulses, projection order, reversal, endpoint reuse and energy requests.

[trajectory](kernel.py) takes a provider, emits node zero and yields synchronized full-step coordinates and velocities. The first three atoms per water form triplets followed by one solute. Units are nm, ps, atomic mass units and kJ/mol. Treat yielded arrays as read-only. The default step is 0.001 ps. The default energy stride requests potential energy at multiples of four steps including zero.

- The provider's endpoint returns half the **total** force on all atoms and half the listed force on the solute from the same evaluation. Listed forces are already included once in the total. A requested potential is returned in full.
- The midpoint callback returns half the solute's listed force. In the research model this group included unconstrained bonds, angles, torsions and explicit scaled 1–4 terms. Ordinary nonbonded interactions and PME stayed at the endpoints.
- Drifts return constrained positions and the displacement divided by the interval. Projection uses the mass metric at the supplied positions. The provider handles periodic images, force evaluation, lists and constraints.

T uses one constrained full-force velocity-Verlet step. J uses two projected half-drifts for water and two constrained solute half-steps. Each outer kick weights external forces by h/2 and listed forces by h/4. Two more listed h/4 kicks straddle the solute midpoint projection. N steps need N+1 endpoint evaluations and, for J, N additional listed evaluations.

This callback implementation was extracted from the project's R151–156 research maps. The [test provider](test_j.py) is an executable example. It cannot replace a molecular force field, periodic solver, nonlinear constraint solver, trajectory writer or timing harness.
