//! Exact rational rotations: SO(2, Q) and SO(3, Q) with zero drift.
//!
//! Floating-point rotations accumulate error: compose a rotation with itself
//! a million times and the matrix is no longer orthogonal, angles drift, and
//! closed loops do not close. This crate represents rotations whose entries
//! are *rational numbers* (Pythagorean triples in 2-D, rational quaternions
//! in 3-D), stored as reduced `i128` fractions. Composition, inversion, and
//! holonomy (product around a closed loop) are exact: if the mathematics
//! says the loop closes, the computed result is the identity, bit for bit,
//! with a certificate you can check.
//!
//! # What this is not
//! Not every angle has a rational rotation (cos/sin both rational iff the
//! angle's tangent half-angle is rational). For arbitrary angles use floats
//! (e.g. `nalgebra`). Use this crate when exactness of *composition* matters
//! more than density of angles: tile/holonomy bookkeeping, exact robotics
//! kinematics over rational joints, drift-free long-horizon simulation,
//! teaching. Overflow: `i128` numerators grow under repeated composition of
//! *distinct* rotations; [`Rot2::compose_checked`] returns `None` instead of
//! wrapping, and the README measures how many compositions fit. The
//! constructors that square a Pythagorean triple ([`Rot2::from_triple`],
//! [`Rot3::about_x_triple`], [`Rot3::about_y_triple`],
//! [`Rot3::about_z_triple`]) check their arithmetic as well and return
//! `None` on overflow.
//!
//! # Angle convention: the 3-D triple rotates by twice the 2-D angle
//!
//! The 2-D and 3-D triple constructors read the same triple `(a, b, c)`
//! differently. [`Rot2::from_triple`] yields the rotation by
//! `atan2(b, a)`. The 3-D constructors build the *half-angle* quaternion
//! `(a/c, 0, 0, b/c)`, so they rotate by **twice** that angle,
//! `2 * atan2(b, a)`. The doubling is inherent to the representation — a
//! rational SO(3) rotation equal to the 2-D angle does not exist for an
//! arbitrary triple — so it is documented rather than hidden.

use std::fmt;

/// Reduced rational number, denominator > 0.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Hash)]
pub struct Rational {
    pub num: i128,
    pub den: i128,
}

fn gcd(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    if a == 0 {
        1
    } else {
        a
    }
}

// The fallible `Option`-returning signatures deliberately differ from the
// `std::ops` traits, which cannot express overflow.
#[allow(clippy::should_implement_trait)]
impl Rational {
    pub fn new(num: i128, den: i128) -> Option<Self> {
        if den == 0 {
            return None;
        }
        let g = gcd(num, den);
        let (mut n, mut d) = (num / g, den / g);
        if d < 0 {
            n = -n;
            d = -d;
        }
        Some(Self { num: n, den: d })
    }
    pub fn int(n: i128) -> Self {
        Self { num: n, den: 1 }
    }
    pub fn zero() -> Self {
        Self::int(0)
    }
    pub fn one() -> Self {
        Self::int(1)
    }
    pub fn to_f64(self) -> f64 {
        self.num as f64 / self.den as f64
    }
    pub fn add(self, o: Self) -> Option<Self> {
        Self::new(
            self.num
                .checked_mul(o.den)?
                .checked_add(o.num.checked_mul(self.den)?)?,
            self.den.checked_mul(o.den)?,
        )
    }
    pub fn mul(self, o: Self) -> Option<Self> {
        // Cross-cancel first: this is what keeps i128 alive under composition.
        let g1 = gcd(self.num, o.den);
        let g2 = gcd(o.num, self.den);
        Self::new(
            (self.num / g1).checked_mul(o.num / g2)?,
            (self.den / g2).checked_mul(o.den / g1)?,
        )
    }
    pub fn neg(self) -> Self {
        Self {
            num: -self.num,
            den: self.den,
        }
    }
    pub fn sub(self, o: Self) -> Option<Self> {
        self.add(o.neg())
    }
}
impl fmt::Display for Rational {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        if self.den == 1 {
            write!(f, "{}", self.num)
        } else {
            write!(f, "{}/{}", self.num, self.den)
        }
    }
}

/// A rotation of the plane with rational cos/sin: cos^2 + sin^2 = 1 exactly.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Rot2 {
    pub cos: Rational,
    pub sin: Rational,
}

/// Pythagorean-triple predicate with overflow detection: `a^2 + b^2 == c^2`
/// and `c != 0`. `None` means the squares overflowed `i128`, which callers
/// must treat as "no usable triple" rather than as a wrapped value.
fn triple_ok(a: i128, b: i128, c: i128) -> Option<bool> {
    let sum = a.checked_mul(a)?.checked_add(b.checked_mul(b)?)?;
    Some(c != 0 && sum == c.checked_mul(c)?)
}

impl Rot2 {
    pub fn identity() -> Self {
        Self {
            cos: Rational::one(),
            sin: Rational::zero(),
        }
    }
    /// From a Pythagorean triple (a, b, c) with a^2 + b^2 = c^2: cos = a/c, sin = b/c.
    ///
    /// The rotation angle is `atan2(b, a)` — half of what the 3-D triple
    /// constructors produce for the same triple. Returns `None` if the triple
    /// is not Pythagorean or if the check overflows `i128`.
    pub fn from_triple(a: i128, b: i128, c: i128) -> Option<Self> {
        if !triple_ok(a, b, c)? {
            return None;
        }
        Self::new(Rational::new(a, c)?, Rational::new(b, c)?)
    }
    /// From rational tangent of half-angle t: cos = (1-t^2)/(1+t^2), sin = 2t/(1+t^2).
    /// Every rational rotation except the half-turn arises this way.
    pub fn from_half_angle_tan(t: Rational) -> Option<Self> {
        let t2 = t.mul(t)?;
        let d = Rational::one().add(t2)?;
        let cos = Rational::one().sub(t2)?.mul(Rational::new(d.den, d.num)?)?;
        let sin = Rational::int(2).mul(t)?.mul(Rational::new(d.den, d.num)?)?;
        Self::new(cos, sin)
    }
    pub fn new(cos: Rational, sin: Rational) -> Option<Self> {
        let s = cos.mul(cos)?.add(sin.mul(sin)?)?;
        if s == Rational::one() {
            Some(Self { cos, sin })
        } else {
            None
        }
    }
    pub fn inverse(self) -> Self {
        Self {
            cos: self.cos,
            sin: self.sin.neg(),
        }
    }
    /// Exact composition; `None` on i128 overflow (never wraps, never drifts).
    pub fn compose_checked(self, o: Self) -> Option<Self> {
        let cos = self.cos.mul(o.cos)?.sub(self.sin.mul(o.sin)?)?;
        let sin = self.sin.mul(o.cos)?.add(self.cos.mul(o.sin)?)?;
        Some(Self { cos, sin })
    }
    pub fn pow_checked(self, mut n: u32) -> Option<Self> {
        let mut acc = Self::identity();
        let mut base = self;
        while n > 0 {
            if n & 1 == 1 {
                acc = acc.compose_checked(base)?;
            }
            n >>= 1;
            if n > 0 {
                base = base.compose_checked(base)?;
            }
        }
        Some(acc)
    }
    pub fn angle_f64(self) -> f64 {
        self.sin.to_f64().atan2(self.cos.to_f64())
    }
    /// Certificate: cos^2+sin^2-1 as an exact rational (0 for any value this
    /// crate constructs; recomputed independently so a checker need not trust us).
    pub fn orthogonality_defect(self) -> Option<Rational> {
        self.cos
            .mul(self.cos)?
            .add(self.sin.mul(self.sin)?)?
            .sub(Rational::one())
    }
}

/// Holonomy of a closed loop of 2-D rotations: exact product, in order.
/// A loop that mathematically closes returns exactly the identity.
pub fn holonomy2(loop_rots: &[Rot2]) -> Option<Rot2> {
    let mut acc = Rot2::identity();
    for r in loop_rots {
        acc = acc.compose_checked(*r)?;
    }
    Some(acc)
}

/// Rational unit quaternion (w, x, y, z), w^2+x^2+y^2+z^2 = 1 exactly: SO(3, Q).
///
/// The triple constructors [`Rot3::about_x_triple`],
/// [`Rot3::about_y_triple`] and [`Rot3::about_z_triple`] read a Pythagorean
/// triple `(a, b, c)` as a *half-angle* quaternion and therefore rotate by
/// **twice** the angle of [`Rot2::from_triple`] for the same triple.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Rot3 {
    pub w: Rational,
    pub x: Rational,
    pub y: Rational,
    pub z: Rational,
}

impl Rot3 {
    pub fn identity() -> Self {
        Self {
            w: Rational::one(),
            x: Rational::zero(),
            y: Rational::zero(),
            z: Rational::zero(),
        }
    }
    pub fn new(w: Rational, x: Rational, y: Rational, z: Rational) -> Option<Self> {
        let s = w.mul(w)?.add(x.mul(x)?)?.add(y.mul(y)?)?.add(z.mul(z)?)?;
        if s == Rational::one() {
            Some(Self { w, x, y, z })
        } else {
            None
        }
    }
    /// Rotation about the z axis by the Pythagorean triple `(a, b, c)`.
    ///
    /// The triple is read as a *half-angle* quaternion `(w, x, y, z) =
    /// (a/c, 0, 0, b/c)`, so the rotation angle is `2 * atan2(b, a)` —
    /// **twice** the angle [`Rot2::from_triple`] gives for the same triple.
    ///
    /// ```
    /// use rational_rotations::Rot3;
    /// let z = Rot3::about_z_triple(3, 4, 5).unwrap();
    /// let q = z.to_f64();
    /// let angle = 2.0 * q[3].atan2(q[0]); // 2 * atan2(4, 3) = 1.8546 rad
    /// assert!((angle - 1.8545904).abs() < 1e-6);
    /// ```
    ///
    /// Returns `None` if the triple is not Pythagorean or if the check
    /// overflows `i128`.
    pub fn about_z_triple(a: i128, b: i128, c: i128) -> Option<Self> {
        if !triple_ok(a, b, c)? {
            return None;
        }
        Self::new(
            Rational::new(a, c)?,
            Rational::zero(),
            Rational::zero(),
            Rational::new(b, c)?,
        )
    }
    /// Rotation about the x axis by the Pythagorean triple `(a, b, c)`.
    ///
    /// The triple is read as a *half-angle* quaternion `(w, x, y, z) =
    /// (a/c, b/c, 0, 0)`, so the rotation angle is `2 * atan2(b, a)` —
    /// **twice** the angle [`Rot2::from_triple`] gives for the same triple.
    ///
    /// ```
    /// use rational_rotations::Rot3;
    /// let x = Rot3::about_x_triple(3, 4, 5).unwrap();
    /// let q = x.to_f64();
    /// let angle = 2.0 * q[1].atan2(q[0]); // 2 * atan2(4, 3) = 1.8546 rad
    /// assert!((angle - 1.8545904).abs() < 1e-6);
    /// ```
    ///
    /// Returns `None` if the triple is not Pythagorean or if the check
    /// overflows `i128`.
    pub fn about_x_triple(a: i128, b: i128, c: i128) -> Option<Self> {
        if !triple_ok(a, b, c)? {
            return None;
        }
        Self::new(
            Rational::new(a, c)?,
            Rational::new(b, c)?,
            Rational::zero(),
            Rational::zero(),
        )
    }
    /// Rotation about the y axis by the Pythagorean triple `(a, b, c)`.
    ///
    /// The triple is read as a *half-angle* quaternion `(w, x, y, z) =
    /// (a/c, 0, b/c, 0)`, so the rotation angle is `2 * atan2(b, a)` —
    /// **twice** the angle [`Rot2::from_triple`] gives for the same triple.
    ///
    /// ```
    /// use rational_rotations::Rot3;
    /// let y = Rot3::about_y_triple(3, 4, 5).unwrap();
    /// let q = y.to_f64();
    /// let angle = 2.0 * q[2].atan2(q[0]); // 2 * atan2(4, 3) = 1.8546 rad
    /// assert!((angle - 1.8545904).abs() < 1e-6);
    /// ```
    ///
    /// Returns `None` if the triple is not Pythagorean or if the check
    /// overflows `i128`.
    pub fn about_y_triple(a: i128, b: i128, c: i128) -> Option<Self> {
        if !triple_ok(a, b, c)? {
            return None;
        }
        Self::new(
            Rational::new(a, c)?,
            Rational::zero(),
            Rational::new(b, c)?,
            Rational::zero(),
        )
    }
    pub fn inverse(self) -> Self {
        Self {
            w: self.w,
            x: self.x.neg(),
            y: self.y.neg(),
            z: self.z.neg(),
        }
    }
    pub fn compose_checked(self, o: Self) -> Option<Self> {
        let (a, b) = (self, o);
        Some(Self {
            w: a.w
                .mul(b.w)?
                .sub(a.x.mul(b.x)?)?
                .sub(a.y.mul(b.y)?)?
                .sub(a.z.mul(b.z)?)?,
            x: a.w
                .mul(b.x)?
                .add(a.x.mul(b.w)?)?
                .add(a.y.mul(b.z)?)?
                .sub(a.z.mul(b.y)?)?,
            y: a.w
                .mul(b.y)?
                .sub(a.x.mul(b.z)?)?
                .add(a.y.mul(b.w)?)?
                .add(a.z.mul(b.x)?)?,
            z: a.w
                .mul(b.z)?
                .add(a.x.mul(b.y)?)?
                .sub(a.y.mul(b.x)?)?
                .add(a.z.mul(b.w)?)?,
        })
    }
    pub fn norm_defect(self) -> Option<Rational> {
        self.w
            .mul(self.w)?
            .add(self.x.mul(self.x)?)?
            .add(self.y.mul(self.y)?)?
            .add(self.z.mul(self.z)?)?
            .sub(Rational::one())
    }
    pub fn to_f64(self) -> [f64; 4] {
        [
            self.w.to_f64(),
            self.x.to_f64(),
            self.y.to_f64(),
            self.z.to_f64(),
        ]
    }
}

pub fn holonomy3(loop_rots: &[Rot3]) -> Option<Rot3> {
    let mut acc = Rot3::identity();
    for r in loop_rots {
        acc = acc.compose_checked(*r)?;
    }
    Some(acc)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn triple_and_inverse_exact() {
        let r = Rot2::from_triple(3, 4, 5).unwrap();
        assert_eq!(r.compose_checked(r.inverse()).unwrap(), Rot2::identity());
        assert_eq!(r.orthogonality_defect().unwrap(), Rational::zero());
        assert!(Rot2::from_triple(3, 4, 6).is_none());
    }
    #[test]
    fn half_angle_parametrization() {
        let r = Rot2::from_half_angle_tan(Rational::new(1, 2).unwrap()).unwrap();
        assert_eq!(r.cos, Rational::new(3, 5).unwrap());
        assert_eq!(r.sin, Rational::new(4, 5).unwrap());
    }
    #[test]
    fn many_compositions_zero_drift() {
        // Alternate r and r^-1 10_000 times: exact identity, where f64 drifts.
        let r = Rot2::from_triple(20, 21, 29).unwrap();
        let mut acc = Rot2::identity();
        for _ in 0..10_000 {
            acc = acc
                .compose_checked(r)
                .unwrap()
                .compose_checked(r.inverse())
                .unwrap();
        }
        assert_eq!(acc, Rot2::identity());
    }
    #[test]
    fn pow_matches_repeated() {
        let r = Rot2::from_triple(5, 12, 13).unwrap();
        let mut acc = Rot2::identity();
        for _ in 0..7 {
            acc = acc.compose_checked(r).unwrap();
        }
        assert_eq!(acc, r.pow_checked(7).unwrap());
        assert_eq!(acc.orthogonality_defect().unwrap(), Rational::zero());
    }
    #[test]
    fn holonomy_closed_loop_is_identity() {
        let a = Rot2::from_triple(3, 4, 5).unwrap();
        let b = Rot2::from_triple(5, 12, 13).unwrap();
        // a b b^-1 a^-1 closes exactly (abelian in 2-D, still a real check of arithmetic)
        let h = holonomy2(&[a, b, b.inverse(), a.inverse()]).unwrap();
        assert_eq!(h, Rot2::identity());
    }
    #[test]
    fn rot3_nonabelian_holonomy() {
        let x = Rot3::about_x_triple(3, 4, 5).unwrap();
        let z = Rot3::about_z_triple(5, 12, 13).unwrap();
        let xz = x.compose_checked(z).unwrap();
        let zx = z.compose_checked(x).unwrap();
        assert_ne!(xz, zx); // genuinely non-abelian
        let h = holonomy3(&[x, z, z.inverse(), x.inverse()]).unwrap();
        assert_eq!(h, Rot3::identity());
        assert_eq!(xz.norm_defect().unwrap(), Rational::zero());
    }
    #[test]
    fn overflow_is_none_not_wrap() {
        // Squaring repeatedly must eventually refuse, never silently wrap.
        let mut r = Rot2::from_triple(3, 4, 5).unwrap();
        let mut steps = 0;
        while let Some(n) = r.compose_checked(r) {
            r = n;
            steps += 1;
            assert!(steps < 100);
        }
        assert!(steps >= 4, "expected several exact squarings, got {steps}");
    }
}
