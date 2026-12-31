# mpc-certified 0.1.1 — PRE-REGISTRATION

Written before the first 0.1.1 test run. The 0.1.0 tarball has been fetched. No 0.1.1 solve has been run. The kill below is not re-tuned after the run.

## Source pin

- crates.io tarball `mpc-certified-0.1.0.crate`
- sha256 `21702a308263e0cf21b5f1bdf0b5b257f19a94bbc178ac2e0e6655cd6fbb3109`
- vcs `98adc7aa9cf0470e5f9ede0d26417c6f4d75cedd`

## What verify must do

`verify(problem, solution)` recomputes the gradient-mapping residual and the box violation from the problem, the solution's initial state, and the returned inputs. It does not trust the stored residual.

Thresholds stay the published 0.1.0 thresholds:

- KKT accept bar: recomputed kkt `< 1e-6`
- violation accept bar: recomputed violation `<= 1e-12`

`verify` returns `Err` when `certified == true` and the recomputed residual fails either bar. `verify` also returns `Err` when the stored `kkt_residual`, stored `max_violation`, or stored `certified` flag disagrees with that recomputation. A forged `Certificate { kkt_residual: 1.0, certified: true }` is in the reject set even if the returned inputs are otherwise honest.

## Frozen forged set

Each case starts from the honest far-state solve: double integrator, horizon 30, `R = 0.01`, bounds `[-2, 2]`, `x0 = [5, 0]`.

- **F1.** Set `kkt_residual = 1.0` and `certified = true`. Leave the inputs unchanged.
- **F2.** Set `certified = true` and replace every input with `0.0`.
- **F3.** Set `certified = true` and set the first input to `3.0`, outside the box.

## Frozen honest set

- **H1.** README fixture: horizon 20, `x0 = [1, 0]`, bounds `[-2, 2]`.
- **H2.** Far-state fixture: horizon 30, `x0 = [5, 0]`, bounds `[-2, 2]`.
- **H3.** Unconstrained fixture: horizon 50, `x0 = [1, 0]`, bounds `[-1e9, 1e9]`.
- **H4.** Ill-conditioned fixture: horizon 80, `R = 1e-8`, `x0 = [8, 2]`, bounds `[-2, 2]`. The 0.1.0 audit measured this solve as uncertified. An honest `certified = false` must still be accepted when the stored residual matches the recomputation.

## Kill

The kill holds only if `verify` rejects F1, F2, and F3 (**3/3**) and accepts H1, H2, H3, and H4 (**4/4**). Any forged accept or honest reject falsifies the kill. Thresholds are not loosened to recover a failure.

## Gates, frozen

`cargo test`; `cargo clippy --all-targets -- -D warnings` on 1.99.1; `cargo +1.101.0 clippy --all-targets -- -D warnings`; `cargo fmt --check`; `cargo +1.70.0 test` with `Cargo.lock` moved aside and then restored byte-identical. `TMPDIR=/home/proart/tmp`. Zero third-party dependencies. `#![forbid(unsafe_code)]`. This session does not publish.
