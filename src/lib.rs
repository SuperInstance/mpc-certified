//! Model predictive control with a KKT certificate on every solve.
//!
//! Condensed QP for discrete linear systems, box input constraints,
//! solved by FISTA projected gradient. Each solve returns not just the
//! control sequence but a certificate: KKT (gradient-mapping) residual,
//! max constraint violation, objective. `certified` is checkable by
//! [`verify`], which recomputes the residual from the problem and the
//! returned inputs.
//!
//! ```
//! use mpc_certified::{verify, Mpc, System};
//! // double integrator, dt=0.1
//! let sys = System { a: vec![vec![1.0,0.1],vec![0.0,1.0]],
//!                    b: vec![vec![0.005],vec![0.1]] };
//! let mpc = Mpc::new(sys, 20, vec![1.0,0.1], vec![0.01], vec![-2.0], vec![2.0]);
//! let sol = mpc.solve(&[1.0, 0.0]);
//! assert!(sol.certificate.max_violation <= 1e-12);
//! assert!(sol.first_input()[0].abs() <= 2.0);
//! assert!(verify(&mpc, &sol).is_ok());
//! ```
#![forbid(unsafe_code)]
#![allow(
    clippy::needless_range_loop,
    clippy::type_complexity,
    clippy::neg_cmp_op_on_partial_ord,
    clippy::ptr_arg
)]

#[derive(Debug, Clone)]
pub struct System {
    pub a: Vec<Vec<f64>>,
    pub b: Vec<Vec<f64>>,
} // x' = A x + B u

#[derive(Debug, Clone, Copy)]
pub struct Certificate {
    pub kkt_residual: f64,
    pub max_violation: f64,
    pub objective: f64,
    pub iterations: usize,
    pub certified: bool,
}
#[derive(Debug, Clone)]
pub struct Solution {
    /// Initial state the solve was asked to certify.
    pub x0: Vec<f64>,
    pub inputs: Vec<Vec<f64>>, // horizon x nu
    pub certificate: Certificate,
}

/// Why [`verify`] refused a solution.
#[derive(Debug, Clone, PartialEq)]
pub enum VerifyError {
    /// `x0` or the input sequence does not match the problem dimensions.
    Shape,
    /// Stored residual does not match the residual recomputed from the inputs.
    ResidualMismatch,
    /// `certified` is true, but the recomputed residual misses the published bar.
    ForgedCertified,
    /// Stored `certified` flag disagrees with the recomputed residual.
    FlagMismatch,
}
impl Solution {
    pub fn first_input(&self) -> &[f64] {
        &self.inputs[0]
    }
}

pub struct Mpc {
    sys: System,
    horizon: usize,
    q: Vec<f64>,
    r: Vec<f64>, // diagonal weights
    u_min: Vec<f64>,
    u_max: Vec<f64>,
    h: Vec<Vec<f64>>, // condensed Hessian (nu*N)^2
    lipschitz: f64,
}
fn matvec(m: &[Vec<f64>], x: &[f64]) -> Vec<f64> {
    m.iter()
        .map(|row| row.iter().zip(x).map(|(a, b)| a * b).sum())
        .collect()
}
fn matmul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let (n, k, m) = (a.len(), b.len(), b[0].len());
    (0..n)
        .map(|i| {
            (0..m)
                .map(|j| (0..k).map(|t| a[i][t] * b[t][j]).sum())
                .collect()
        })
        .collect()
}
impl Mpc {
    pub fn new(
        sys: System,
        horizon: usize,
        q: Vec<f64>,
        r: Vec<f64>,
        u_min: Vec<f64>,
        u_max: Vec<f64>,
    ) -> Self {
        let nx = sys.a.len();
        let nu = sys.b[0].len();
        // prediction: x_k = A^k x0 + sum_{j<k} A^{k-1-j} B u_j
        // build S (nx*N x nu*N) and free-response powers
        let n = horizon;
        let mut powers = vec![{
            let mut id = vec![vec![0.0; nx]; nx];
            for i in 0..nx {
                id[i][i] = 1.0;
            }
            id
        }];
        for k in 1..=n {
            let p = matmul(&sys.a, &powers[k - 1]);
            powers.push(p);
        }
        let mut s = vec![vec![0.0; nu * n]; nx * n];
        for k in 0..n {
            for j in 0..=k {
                let ab = matmul(&powers[k - j], &sys.b);
                for i in 0..nx {
                    for t in 0..nu {
                        s[k * nx + i][j * nu + t] = ab[i][t];
                    }
                }
            }
        }
        // H = S^T Qbar S + Rbar
        let dim = nu * n;
        let mut h = vec![vec![0.0; dim]; dim];
        for i in 0..dim {
            for j in 0..dim {
                let mut acc = 0.0;
                for k in 0..n {
                    for t in 0..nx {
                        acc += s[k * nx + t][i] * q[t] * s[k * nx + t][j];
                    }
                }
                h[i][j] = acc;
            }
        }
        for k in 0..n {
            for t in 0..nu {
                h[k * nu + t][k * nu + t] += r[t];
            }
        }
        // Lipschitz = largest eigenvalue estimate by power iteration
        let mut v = vec![1.0; dim];
        for _ in 0..200 {
            let w = matvec(&h, &v);
            let norm = w.iter().map(|x| x * x).sum::<f64>().sqrt();
            if norm == 0.0 {
                break;
            }
            v = w.iter().map(|x| x / norm).collect();
        }
        let hv = matvec(&h, &v);
        let lipschitz = v
            .iter()
            .zip(&hv)
            .map(|(a, b)| a * b)
            .sum::<f64>()
            .max(1e-12);
        Self {
            sys,
            horizon,
            q,
            r,
            u_min,
            u_max,
            h,
            lipschitz,
        }
    }
    fn gradient(&self, x0: &[f64], u: &[f64]) -> (Vec<f64>, f64) {
        // simulate, accumulate cost and adjoint gradient via condensed form:
        // grad = H u + S^T Qbar free, computed by forward+backward pass
        let nx = self.sys.a.len();
        let nu = self.sys.b[0].len();
        let n = self.horizon;
        let mut xs = vec![x0.to_vec()];
        let mut cost = 0.0;
        for k in 0..n {
            let uk = &u[k * nu..(k + 1) * nu];
            let ax = matvec(&self.sys.a, &xs[k]);
            let bu = matvec(&self.sys.b, uk);
            xs.push(ax.iter().zip(&bu).map(|(a, b)| a + b).collect());
            for t in 0..nu {
                cost += 0.5 * self.r[t] * uk[t] * uk[t];
            }
        }
        for k in 1..=n {
            for t in 0..nx {
                cost += 0.5 * self.q[t] * xs[k][t] * xs[k][t];
            }
        }
        // adjoint
        let mut lam: Vec<f64> = (0..nx).map(|t| self.q[t] * xs[n][t]).collect();
        let mut grad = vec![0.0; nu * n];
        for k in (0..n).rev() {
            for t in 0..nu {
                grad[k * nu + t] = self.r[t] * u[k * nu + t]
                    + (0..nx).map(|i| self.sys.b[i][t] * lam[i]).sum::<f64>();
            }
            if k > 0 {
                lam = (0..nx)
                    .map(|i| {
                        self.q[i] * xs[k][i]
                            + (0..nx).map(|j| self.sys.a[j][i] * lam[j]).sum::<f64>()
                    })
                    .collect();
            }
        }
        (grad, cost)
    }
    fn project(&self, u: &mut [f64]) {
        let nu = self.sys.b[0].len();
        for (i, v) in u.iter_mut().enumerate() {
            *v = v.clamp(self.u_min[i % nu], self.u_max[i % nu]);
        }
    }
    /// Solve from state x0 (cold start) or warm start if given.
    pub fn solve_warm(&self, x0: &[f64], warm: Option<&[Vec<f64>]>) -> Solution {
        let nu = self.sys.b[0].len();
        let dim = nu * self.horizon;
        let mut u = vec![0.0; dim];
        if let Some(w) = warm {
            for k in 0..self.horizon.min(w.len()) {
                u[k * nu..(k + 1) * nu].copy_from_slice(&w[k]);
            }
        }
        self.project(&mut u);
        let step = 1.0 / self.lipschitz;
        let (c_vec, _) = self.gradient(x0, &vec![0.0; dim]);
        let mut y = u.clone();
        let mut t = 1.0f64;
        let mut iterations = 0;
        for it in 0..20000 {
            iterations = it + 1;
            let g: Vec<f64> = matvec(&self.h, &y)
                .iter()
                .zip(&c_vec)
                .map(|(a, b)| a + b)
                .collect();
            let mut u_new: Vec<f64> = y.iter().zip(&g).map(|(a, b)| a - step * b).collect();
            self.project(&mut u_new);
            let change = u_new
                .iter()
                .zip(&u)
                .map(|(a, b)| (a - b).abs())
                .fold(0.0, f64::max);
            let t_new = 0.5 * (1.0 + (1.0 + 4.0 * t * t).sqrt());
            let mom = (t - 1.0) / t_new;
            y = u_new
                .iter()
                .zip(&u)
                .map(|(a, b)| a + mom * (a - b))
                .collect();
            u = u_new;
            t = t_new;
            if change < 1e-8 {
                break;
            }
        }
        // certificate: gradient mapping norm at u
        let (g, cost) = self.gradient(x0, &u);
        let mut proj: Vec<f64> = u.iter().zip(&g).map(|(a, b)| a - step * b).collect();
        self.project(&mut proj);
        let kkt = u
            .iter()
            .zip(&proj)
            .map(|(a, b)| (a - b) / step)
            .map(|d| d * d)
            .sum::<f64>()
            .sqrt();
        let violation = u
            .iter()
            .enumerate()
            .map(|(i, v)| {
                (self.u_min[i % nu] - v)
                    .max(v - self.u_max[i % nu])
                    .max(0.0)
            })
            .fold(0.0, f64::max);
        let inputs: Vec<Vec<f64>> = (0..self.horizon)
            .map(|k| u[k * nu..(k + 1) * nu].to_vec())
            .collect();
        Solution {
            x0: x0.to_vec(),
            inputs,
            certificate: Certificate {
                kkt_residual: kkt,
                max_violation: violation,
                objective: cost,
                iterations,
                certified: kkt < 1e-6 && violation <= 1e-12,
            },
        }
    }
    pub fn solve(&self, x0: &[f64]) -> Solution {
        self.solve_warm(x0, None)
    }
    /// Recompute the gradient-mapping residual and box violation from `x0`
    /// and a candidate input sequence. This does not read a stored certificate.
    fn recompute(&self, x0: &[f64], u: &[f64]) -> (f64, f64) {
        let nu = self.sys.b[0].len();
        let step = 1.0 / self.lipschitz;
        let (g, _) = self.gradient(x0, u);
        let mut proj: Vec<f64> = u.iter().zip(&g).map(|(a, b)| a - step * b).collect();
        self.project(&mut proj);
        let kkt = u
            .iter()
            .zip(&proj)
            .map(|(a, b)| (a - b) / step)
            .map(|d| d * d)
            .sum::<f64>()
            .sqrt();
        let violation = u
            .iter()
            .enumerate()
            .map(|(i, v)| {
                (self.u_min[i % nu] - v)
                    .max(v - self.u_max[i % nu])
                    .max(0.0)
            })
            .fold(0.0, f64::max);
        (kkt, violation)
    }

    fn flatten_inputs(&self, inputs: &[Vec<f64>]) -> Result<Vec<f64>, VerifyError> {
        let nu = self.sys.b[0].len();
        if inputs.len() != self.horizon {
            return Err(VerifyError::Shape);
        }
        let mut u = Vec::with_capacity(nu * self.horizon);
        for row in inputs {
            if row.len() != nu {
                return Err(VerifyError::Shape);
            }
            u.extend_from_slice(row);
        }
        Ok(u)
    }

    /// One closed-loop step: solve, apply first input, return next state.
    pub fn step(&self, x: &[f64]) -> (Vec<f64>, Solution) {
        let sol = self.solve(x);
        let ax = matvec(&self.sys.a, x);
        let bu = matvec(&self.sys.b, sol.first_input());
        (ax.iter().zip(&bu).map(|(a, b)| a + b).collect(), sol)
    }
}

/// Recompute the certificate residual from the problem and the returned inputs.
///
/// Returns `Ok(())` only when the stored residual and `certified` flag match
/// that recomputation. A `certified = true` flag is refused when the
/// recomputed KKT residual is not below `1e-6` or the recomputed box
/// violation is above `1e-12`.
pub fn verify(problem: &Mpc, solution: &Solution) -> Result<(), VerifyError> {
    if solution.x0.len() != problem.sys.a.len() {
        return Err(VerifyError::Shape);
    }
    let u = problem.flatten_inputs(&solution.inputs)?;
    let (kkt, violation) = problem.recompute(&solution.x0, &u);
    if solution.certificate.kkt_residual != kkt || solution.certificate.max_violation != violation {
        return Err(VerifyError::ResidualMismatch);
    }
    let earned = kkt < 1e-6 && violation <= 1e-12;
    if solution.certificate.certified && !earned {
        return Err(VerifyError::ForgedCertified);
    }
    if solution.certificate.certified != earned {
        return Err(VerifyError::FlagMismatch);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn di() -> Mpc {
        let sys = System {
            a: vec![vec![1.0, 0.1], vec![0.0, 1.0]],
            b: vec![vec![0.005], vec![0.1]],
        };
        Mpc::new(sys, 30, vec![1.0, 0.1], vec![0.01], vec![-2.0], vec![2.0])
    }
    #[test]
    fn certificate_holds_and_bounds_respected() {
        let mpc = di();
        let sol = mpc.solve(&[5.0, 0.0]);
        assert!(sol.certificate.max_violation <= 1e-12);
        assert!(sol.inputs.iter().all(|u| u[0].abs() <= 2.0 + 1e-12));
        assert!(
            sol.certificate.kkt_residual < 1e-5,
            "kkt {}",
            sol.certificate.kkt_residual
        );
        // saturated at first step for far state
        assert!((sol.first_input()[0] + 2.0).abs() < 0.01);
    }
    #[test]
    fn closed_loop_stabilises() {
        let mpc = di();
        let mut x = vec![3.0, 0.0];
        for _ in 0..200 {
            let (nx, _) = mpc.step(&x);
            x = nx;
        }
        assert!(x[0].abs() < 0.01 && x[1].abs() < 0.01, "{x:?}");
    }
    #[test]
    fn unconstrained_matches_lqr_direction() {
        // huge bounds: first input should oppose displacement
        let sys = System {
            a: vec![vec![1.0, 0.1], vec![0.0, 1.0]],
            b: vec![vec![0.005], vec![0.1]],
        };
        let mpc = Mpc::new(sys, 50, vec![1.0, 0.1], vec![0.01], vec![-1e9], vec![1e9]);
        let sol = mpc.solve(&[1.0, 0.0]);
        assert!(sol.first_input()[0] < 0.0);
        assert!(sol.certificate.certified, "{:?}", sol.certificate);
        assert!(verify(&mpc, &sol).is_ok());
    }

    fn far() -> (Mpc, Solution) {
        let mpc = di();
        let sol = mpc.solve(&[5.0, 0.0]);
        (mpc, sol)
    }

    #[test]
    fn verify_rejects_forged_kkt_flag() {
        let (mpc, mut sol) = far();
        sol.certificate.kkt_residual = 1.0;
        sol.certificate.certified = true;
        assert_eq!(verify(&mpc, &sol), Err(VerifyError::ResidualMismatch));
    }

    #[test]
    fn verify_rejects_zero_inputs_marked_certified() {
        let (mpc, mut sol) = far();
        for row in &mut sol.inputs {
            row[0] = 0.0;
        }
        sol.certificate.certified = true;
        assert!(verify(&mpc, &sol).is_err());
    }

    #[test]
    fn verify_rejects_out_of_box_input_marked_certified() {
        let (mpc, mut sol) = far();
        sol.inputs[0][0] = 3.0;
        sol.certificate.certified = true;
        assert!(verify(&mpc, &sol).is_err());
    }

    #[test]
    fn verify_accepts_honest_readme_fixture() {
        let sys = System {
            a: vec![vec![1.0, 0.1], vec![0.0, 1.0]],
            b: vec![vec![0.005], vec![0.1]],
        };
        let mpc = Mpc::new(sys, 20, vec![1.0, 0.1], vec![0.01], vec![-2.0], vec![2.0]);
        let sol = mpc.solve(&[1.0, 0.0]);
        assert!(verify(&mpc, &sol).is_ok(), "{:?}", sol.certificate);
    }

    #[test]
    fn verify_accepts_honest_far_state() {
        let (mpc, sol) = far();
        assert!(verify(&mpc, &sol).is_ok(), "{:?}", sol.certificate);
    }

    #[test]
    fn verify_accepts_honest_unconstrained_fixture() {
        let sys = System {
            a: vec![vec![1.0, 0.1], vec![0.0, 1.0]],
            b: vec![vec![0.005], vec![0.1]],
        };
        let mpc = Mpc::new(sys, 50, vec![1.0, 0.1], vec![0.01], vec![-1e9], vec![1e9]);
        let sol = mpc.solve(&[1.0, 0.0]);
        assert!(verify(&mpc, &sol).is_ok(), "{:?}", sol.certificate);
    }

    #[test]
    fn verify_accepts_honest_uncertified_solve() {
        let sys = System {
            a: vec![vec![1.0, 0.1], vec![0.0, 1.0]],
            b: vec![vec![0.005], vec![0.1]],
        };
        let mpc = Mpc::new(sys, 80, vec![1.0, 0.1], vec![1e-8], vec![-2.0], vec![2.0]);
        let sol = mpc.solve(&[8.0, 2.0]);
        assert!(!sol.certificate.certified, "{:?}", sol.certificate);
        assert!(verify(&mpc, &sol).is_ok(), "{:?}", sol.certificate);
    }
}
