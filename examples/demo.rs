use rational_rotations::*;
fn main() {
    let r = Rot2::from_triple(3, 4, 5).unwrap();
    let (mut c, mut s) = (1.0f64, 0.0f64);
    for _ in 0..1_000_000 {
        let nc = c * 0.6 - s * 0.8;
        s = c * 0.8 + s * 0.6;
        c = nc;
    }
    println!(
        "f64 after 1e6 compositions: cos^2+sin^2-1 = {:.3e}",
        c * c + s * s - 1.0
    );
    let mut acc = Rot2::identity();
    let mut n = 0;
    for _ in 0..1_000_000 {
        match acc
            .compose_checked(r)
            .and_then(|a| a.compose_checked(r.inverse()))
        {
            Some(a) => {
                acc = a;
                n += 1;
            }
            None => break,
        }
    }
    println!(
        "exact after {n} r*r^-1 cycles: identity = {}",
        acc == Rot2::identity()
    );
    let x = Rot3::about_x_triple(3, 4, 5).unwrap();
    let z = Rot3::about_z_triple(5, 12, 13).unwrap();
    println!(
        "holonomy x z z^-1 x^-1 = identity: {}",
        holonomy3(&[x, z, z.inverse(), x.inverse()]).unwrap() == Rot3::identity()
    );
}
