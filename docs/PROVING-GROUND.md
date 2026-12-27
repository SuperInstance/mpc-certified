# Proving ground — mpc-certified

Measured 2026-12-27, `cargo run --example proving`, local x86_64; cross-arch checksum parity Thor aarch64 = ProArt x86_64 recorded in synergy NOTES sixth-C.

Double integrator x0=5, |u|<=2: first u=-2 (saturated), KKT residual 1.6e-7, violation 0, objective 150.892496; closed loop stabilises |x|<0.01. Iteration count high (~4.6k FISTA, ill-conditioned R=0.01) — certificate is the honest part; warm starts advised. Verdict: constraints+certificate hold, solver speed is the limitation.
