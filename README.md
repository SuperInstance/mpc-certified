# mpc-certified — receding-horizon control that certifies its own solve

Condensed-QP MPC for discrete linear systems with box input constraints, FISTA projected-gradient solver, and a certificate on every solution: KKT gradient-mapping residual, max constraint violation, objective, iterations. `certified` is checkable.

Status: 0.1.0, MIT, zero dependencies, `#![forbid(unsafe_code)]`. Not yet on
crates.io at first push; the publish sequencer enqueues it and the manifest
version will match the registry when it lands. GitHub is canonical meanwhile.

## Why this exists (the negative space)
do-mpc/CasADi and ModelPredictiveControl.jl own this elsewhere; crates.io `model-predictive-control` had zero hits at scouting and `mpc-core` was already taken by another author. Embedded Rust control needs the small core with stated guarantees, not a CasADi port.

## API guide
`Mpc::new(sys, horizon, q_diag, r_diag, u_min, u_max)`, `solve(x0)`, `solve_warm(x0, warm)`, `step(x) -> (next, Solution)`. Adjoint gradient, power-iteration Lipschitz constant.

Run the proving ground: `cargo run --example proving` — deterministic numbers,
identical (to printed precision) on aarch64 and x86_64; see
`docs/PROVING-GROUND.md` for the measured verdict.

## Honest limitations
Linear dynamics, diagonal Q/R, box input constraints only — no state constraints, no nonlinear MPC, no offset-free/disturbance model. FISTA iteration count grows when R is tiny relative to Q (ill-conditioned condensed Hessian); the certificate tells you when it has not converged instead of pretending.

## Near-miss routing — when NOT to use this
Need nonlinear MPC or state constraints? CasADi-class tooling. Need just LQR? Solve Riccati — MPC with inactive constraints approximates it at higher cost. Need trajectory optimisation offline? Direct collocation.

## Goes with
`dcp-core` (convex modelling sibling), `sindy-core` (identify the model first), `system-dynamics-core` (simulate the plant), `deadband-primitive` (don't actuate inside the band), `linear-budget` (actuation budget).

## Help improve
Issues and PRs welcome, especially: a failing case with numbers, a sharper
theorem statement, or a fixture from your domain. If a claim in this README
does not reproduce, that is a bug in the README or the code — say which.

## References
Mayne et al., constrained MPC stability (2000); Beck & Teboulle, FISTA (2009); Rawlings, Mayne & Diehl, *Model Predictive Control* (2017). Scouting: TRENDING-SCOUT #14.
