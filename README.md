# mpc-certified — receding-horizon control with a checkable solve

Condensed-QP MPC for discrete linear systems with box input constraints, FISTA projected-gradient solver, and a certificate on every solution: KKT gradient-mapping residual, max constraint violation, objective, iterations.

`certified` is checkable. `verify(problem, solution)` recomputes the gradient-mapping residual and the box violation from the problem and the returned inputs. It returns an error when `certified` is true and that recomputed residual misses the bar `kkt < 1e-6` and `violation <= 1e-12`, and when the stored residual disagrees with the recomputation.

Status: 0.1.1, MIT, zero dependencies, `#![forbid(unsafe_code)]`. Published to crates.io; 0.1.0 and 0.1.1 are live. This tree is the 0.1.1 source.

## Why this exists (the negative space)
do-mpc/CasADi and ModelPredictiveControl.jl own this elsewhere; crates.io `model-predictive-control` had zero hits at scouting and `mpc-core` was already taken by another author. Embedded Rust control needs the small core with stated guarantees, not a CasADi port.

## API guide
`Mpc::new(sys, horizon, q_diag, r_diag, u_min, u_max)`, `solve(x0)`, `solve_warm(x0, warm)`, `step(x) -> (next, Solution)`, `verify(problem, solution)`. Adjoint gradient, power-iteration Lipschitz constant.

Run the proving ground: `cargo run --example proving` — deterministic numbers,
identical (to printed precision) on aarch64 and x86_64; see
`docs/PROVING-GROUND.md` for the measured verdict.

## Honest limitations
Linear dynamics, diagonal Q/R, box input constraints only — no state constraints, no nonlinear MPC, no offset-free/disturbance model. FISTA iteration count grows when R is tiny relative to Q (ill-conditioned condensed Hessian); the certificate tells you when it has not converged instead of pretending.

`verify` checks the returned inputs against the same problem the solver used. It does not prove that the power-iteration Lipschitz estimate is an upper bound, and it does not make `step` refuse an uncertified solve.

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

## License

MIT OR Apache-2.0, at your option. See `LICENSE-MIT` and `LICENSE-APACHE`.
