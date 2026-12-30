//! Named regression tests for the outside-builder findings filed
//! against `rational-rotations 0.1.0` (task ofix-01, builder
//! `exact-geometry-cad`):
//!
//! * ob-05 F1 — `Rot3::about_*_triple` rotates by **twice** the `Rot2` angle
//!   of the same triple. The doubling is now documented; this test pins it.
//! * ob-05 F2 — the `Rot3` triple constructors used unchecked `i128`
//!   arithmetic: debug builds panicked on overflow, release builds wrapped.
//!   They must now return `None`.

use rational_rotations::{Rational, Rot2, Rot3};

/// ob-05 F1: the 3-D triple constructors rotate by twice the 2-D angle of the
/// same triple.
#[test]
fn ob05_f1_rot3_triple_angles_are_twice_the_rot2_angle() {
    let r2 = Rot2::from_triple(3, 4, 5).unwrap();
    assert_eq!(r2.cos, Rational::new(3, 5).unwrap());
    assert_eq!(r2.sin, Rational::new(4, 5).unwrap());

    // The 3-D constructor stores the triple as the half-angle quaternion
    // (w, x, y, z) = (a/c, 0, 0, b/c): w and z are the *2-D* cos and sin.
    let z = Rot3::about_z_triple(3, 4, 5).unwrap();
    assert_eq!(z.w, r2.cos);
    assert_eq!(z.z, r2.sin);
    assert_eq!(z.x, Rational::zero());
    assert_eq!(z.y, Rational::zero());

    // Hence the rotation is the double angle: cos(2p) = cos^2 - sin^2 and
    // sin(2p) = 2 cos sin, exactly over the rationals.
    let cos2 = r2
        .cos
        .mul(r2.cos)
        .unwrap()
        .sub(r2.sin.mul(r2.sin).unwrap())
        .unwrap();
    let sin2 = r2.sin.mul(r2.cos).unwrap().mul(Rational::int(2)).unwrap();
    assert_eq!(cos2, Rational::new(-7, 25).unwrap());
    assert_eq!(sin2, Rational::new(24, 25).unwrap());
    // The builder measured the 3-D matrix as [[-0.28, -0.96], [0.96, -0.28]].
    assert!((cos2.to_f64() + 0.28).abs() < 1e-12);
    assert!((sin2.to_f64() - 0.96).abs() < 1e-12);

    // Angles: the 2-D rotation is atan2(4, 3) = 0.9273 rad, the 3-D one is
    // twice that, 1.8546 rad.
    let phi = 4.0f64.atan2(3.0);
    assert!((r2.angle_f64() - phi).abs() < 1e-12);
    assert!((phi - 0.9272952).abs() < 1e-6);
    let q = z.to_f64();
    let theta = 2.0 * q[3].atan2(q[0]);
    assert!((theta - 2.0 * phi).abs() < 1e-12);
    assert!((theta - 1.8545904).abs() < 1e-6);

    // The other two axes carry the same doubling.
    let x = Rot3::about_x_triple(3, 4, 5).unwrap();
    assert_eq!(x.w, r2.cos);
    assert_eq!(x.x, r2.sin);
    let y = Rot3::about_y_triple(3, 4, 5).unwrap();
    assert_eq!(y.w, r2.cos);
    assert_eq!(y.y, r2.sin);
}

/// ob-05 F2: the `Rot3` triple constructors must not use unchecked `i128`
/// arithmetic — overflow returns `None`, never a debug panic and never a
/// silent release wrap.
#[test]
fn ob05_f2_rot3_triple_constructors_refuse_overflow() {
    // Published repro: the debug build panicked with "attempt to multiply
    // with overflow" inside the triple constructors.
    assert!(Rot3::about_x_triple(i128::MAX, 0, 1).is_none());
    assert!(Rot3::about_y_triple(i128::MAX, 0, 1).is_none());
    assert!(Rot3::about_z_triple(i128::MAX, 0, 1).is_none());

    // 2^64 squared is 2^128: overflows i128 in every build.
    let two64: i128 = 1i128 << 64;
    assert!(Rot3::about_x_triple(two64, 0, two64).is_none());
    assert!(Rot3::about_y_triple(two64, 0, two64).is_none());
    assert!(Rot3::about_z_triple(two64, 0, two64).is_none());

    // Each square fits, but their sum does not.
    let two63: i128 = 1i128 << 63;
    assert!(Rot3::about_z_triple(two63, two63, 1).is_none());

    // Non-triples are still refused.
    assert!(Rot3::about_z_triple(3, 4, 6).is_none());
    assert!(Rot3::about_z_triple(0, 0, 0).is_none());

    // Ordinary triples still construct.
    assert!(Rot3::about_z_triple(3, 4, 5).is_some());
    assert!(Rot3::about_x_triple(5, 12, 13).is_some());
    assert!(Rot3::about_y_triple(8, 15, 17).is_some());

    // The 2-D constructor keeps the same checked convention.
    assert!(Rot2::from_triple(i128::MAX, 0, 1).is_none());
}
