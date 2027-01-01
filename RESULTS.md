# mpc-certified 0.1.1 — RESULTS

Pre-registration sha256 `1e477ffcf0f269c0e47ae3bd8f6a74ac60de3bc97a6750bd5311145c30087ef4`, written before the first 0.1.1 run. The kill was not re-tuned.

Source pin: crates.io `mpc-certified` 0.1.0 tarball sha256 `21702a308263e0cf21b5f1bdf0b5b257f19a94bbc178ac2e0e6655cd6fbb3109`, vcs `98adc7aa9cf0470e5f9ede0d26417c6f4d75cedd`.

## What changed

`verify(problem, solution)` recomputes the gradient-mapping residual and the box violation from the problem, `solution.x0`, and the returned inputs. It returns `Err` when the stored residual disagrees with that recomputation, and when `certified` is true but the recomputed residual misses `kkt < 1e-6` or `violation <= 1e-12`.

The solver still writes `certified` from its own residual. The check is the separate `verify` call. `step` still applies the first input without calling `verify`.

README now says `certified` is checkable through `verify`, and the stale “not yet on crates.io” line is gone. Version is 0.1.1. This tree was not published by the 0.1.1 lane; root subsequently published `mpc-certified` 0.1.1 to crates.io.

## Kill

| set | companion | result |
|---|---|---|
| forged rejected | **3/3** | F1 stored kkt `1.0` with `certified=true`; F2 zero inputs marked certified; F3 first input `3.0` marked certified |
| honest accepted | **4/4** | H1 README fixture; H2 far state; H3 unconstrained fixture; H4 ill-conditioned solve |

The kill holds. `[measured]`

`cargo test` on the delivered tree: 10 unit tests passed, 1 doctest passed. The three forged tests and the four honest verify tests are inside that count.

## Gates

| gate | result |
|---|---|
| `cargo test` | 11 passed, 0 failed |
| `cargo clippy --all-targets -- -D warnings` on 1.99.1 | clean |
| `cargo +1.101.0 clippy --all-targets -- -D warnings` | clean |
| `cargo fmt --check` | clean |
| `cargo +1.70.0 test` | 11 passed, 0 failed |
| `Cargo.lock` moved aside, then restored | sha256 `8061923783b32ef3f7d9f35e81639ec5f65117c36560ebb256c2207337572ca0` before and after |
| `TMPDIR` | `/home/proart/tmp` |
| dependencies | none beyond the crate itself |

## Limits

- `verify` uses the problem’s stored Lipschitz step. It does not prove that the power-iteration estimate is an upper bound.
- `step` still applies an input when `certified` is false.
- One run of the frozen fixtures. No wider plant sweep.
- Published to crates.io; 0.1.0 and 0.1.1 are live.
