use mpc_certified::{Mpc, System};
fn main() {
    let sys = System {
        a: vec![vec![1.0, 0.1], vec![0.0, 1.0]],
        b: vec![vec![0.005], vec![0.1]],
    };
    let mpc = Mpc::new(sys, 30, vec![1.0, 0.1], vec![0.01], vec![-2.0], vec![2.0]);
    let sol = mpc.solve(&[5.0, 0.0]);
    let mut x = vec![3.0, 0.0];
    for _ in 0..200 {
        let (nx, _) = mpc.step(&x);
        x = nx;
    }
    println!(
        "first_u={:.6} kkt={:.3e} violation={:.3e} objective={:.6} iters={} final={:.6},{:.6}",
        sol.first_input()[0],
        sol.certificate.kkt_residual,
        sol.certificate.max_violation,
        sol.certificate.objective,
        sol.certificate.iterations,
        x[0],
        x[1]
    );
}
