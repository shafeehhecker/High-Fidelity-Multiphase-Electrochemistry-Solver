# HFMES: High-Fidelity Multiphase-Electrochemistry Solver

Fully coupled, implicit Doyle-Fuller-Newman (pseudo-2D) Li-ion cell solver in dependency-free Rust.

**Phases:** spherical solid particles (one per electrode node), porous-medium electrolyte
(concentrated-solution theory), electrode solid matrix. They are coupled through Butler-Volmer kinetics
with a second-order surface concentration.

**Numerics:** conservative finite volumes in x and r, so Li and salt are conserved to round-off. Time
stepping is variable-step BDF1/BDF2 with local error control. Newton is modified, using a banded
Jacobian from grouped forward differences (`kl+ku+1` residual evaluations) and a banded pivoted LU.
The applied current is a bordered unknown, giving constant-current, constant-voltage and constant-power
control with the same machinery. Initialisation is a consistent DAE solve with adaptive continuation in current.

```
cargo run --release -- --mode cycle --c-rate 1 --out cycle.csv --profiles prof.csv
cargo test --release
```

Library use: see `Simulation::run_segment` with `Segment`/`Control` (`src/sim.rs`).

## Verified (tests/validation.rs)
Banded Jacobian vs dense central FD (and no coupling outside the band); rest is a steady state with
OCV = U_p - U_n; Li and salt conservation plus coulomb counting; C/20 capacity vs electrode window;
temporal convergence of at least 2nd order; CC-CV; discharge/charge reversibility; depletion reporting.

## Limits to know about
* Isothermal, constant-parameter, no degradation (SEI, plating), no particle-concentration-dependent
  diffusivity, no hysteresis. The default parameters are Chen2020-style (LG M50), typed from memory:
  check them against the source before quantitative use.
* The run stops with `ElectrolyteDepleted` when c_e < 5 mol/m^3 because the model is invalid past that
  point. With these parameters that happens at about 3C.
* Jacobians are finite-difference, not analytic or AD.
