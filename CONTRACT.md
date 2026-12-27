# CONTRACT — mpc-certified
Agent-facing contract. If behaviour and this file disagree, that is a bug.

## Inputs
Discrete (A,B), horizon, diagonal Q/R >0, box bounds; state x0.
## Outputs
Input sequence + Certificate{kkt_residual, max_violation, objective, iterations, certified}.
## Invariants (tested)
Bounds never violated (>1e-12). Far state saturates first input. Closed loop double integrator |x|<0.01 in 200 steps. Unconstrained solve certified (kkt<1e-6).
## Refusals / errors
No errors; certified=false is the refusal — caller must check it.
## Determinism
No randomness except caller-seeded; no I/O; no clock. Same inputs, same outputs,
cross-architecture to printed precision.
