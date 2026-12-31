# CONTRACT — mpc-certified
Agent-facing contract. If behaviour and this file disagree, that is a bug.

## Inputs
Discrete (A,B), horizon, diagonal Q/R >0, box bounds; state x0.
## Outputs
Input sequence + Certificate{kkt_residual, max_violation, objective, iterations, certified}.
The solution also carries the initial state `x0` that `verify` needs.
## Invariants (tested)
Bounds never violated (>1e-12). Far state saturates first input. Closed loop double integrator |x|<0.01 in 200 steps. Unconstrained solve certified (kkt<1e-6).
`verify` accepts an honest solve and rejects a forged `certified=true` flag.
## Refusals / errors
`solve` returns no error; `certified=false` is the solver refusal — caller must check it.
`verify` returns `Err` when the stored certificate disagrees with the residual recomputed from the problem and the returned inputs, including a forged `certified=true` flag.
## Determinism
No randomness except caller-seeded; no I/O; no clock. Same inputs, same outputs,
cross-architecture to printed precision.
