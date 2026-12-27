# rational-rotations

Exact rotations SO(2, Q) and SO(3, Q): composition, inversion, and holonomy
with **zero drift**, zero dependencies, MIT.

## The problem
Floating-point rotations are not quite rotations. Compose the 3-4-5 rotation
(cos=0.6, sin=0.8) with itself a million times in f64 and orthogonality
defect cos^2+sin^2-1 = **4.7e-11** (measured, `examples/demo.rs`) — and
closed loops don't close. For tile/holonomy bookkeeping, exact kinematics,
or long-horizon simulation, that drift is the bug.

## The idea
Rotations whose entries are rational numbers — Pythagorean triples in 2-D,
rational unit quaternions in 3-D — form a group closed under exact
composition. Stored as reduced `i128` fractions with cross-cancellation,
composition is exact; overflow returns `None` instead of wrapping or
drifting. Measured: 1,000,000 exact r*r^-1 cycles return *exactly* the
identity; non-abelian holonomy x z z^-1 x^-1 = identity exactly in SO(3,Q).

## Usage
```rust
use rational_rotations::*;
let r = Rot2::from_triple(3, 4, 5).unwrap();       // cos 3/5, sin 4/5
let s = Rot2::from_half_angle_tan(Rational::new(1,2).unwrap()).unwrap();
assert_eq!(r, s);
assert_eq!(r.compose_checked(r.inverse()).unwrap(), Rot2::identity());
let x = Rot3::about_x_triple(3,4,5).unwrap();
let z = Rot3::about_z_triple(5,12,13).unwrap();
assert_eq!(holonomy3(&[x, z, z.inverse(), x.inverse()]).unwrap(), Rot3::identity());
```

## Theory in one paragraph
Rational points on the unit circle are parametrized by rational slope
t = tan(theta/2): cos = (1-t^2)/(1+t^2), sin = 2t/(1+t^2). They are dense
but not all angles — that is the honest price of exactness. In 3-D,
rational unit quaternions play the same role for SO(3).

## Limitations (honest)
- Not every angle is representable; arbitrary-angle work belongs in f64
  crates (`nalgebra`, `glam` — near-miss routing: use them for rendering).
- i128 numerators grow under composition of *distinct* rotations; repeated
  squaring of 3-4-5 refuses (None) after a handful of steps. Long chains of
  similar rotations (r, r^-1 patterns, holonomy loops) stay small.
- No interpolation (slerp) — exactness and interpolation fight; pick one.

## What goes with this
`gaussian-eisenstein` (exact arithmetic in Z[i]/Z[w]), `pslq-stern-brocot`
(best rational approximations — pick your triple from a target angle),
`root-lattices` (exact discrete geometry), `exact-int-linalg`.

## Help improve this crate
Issues and PRs welcome — especially counterexamples: a certificate that
verifies but shouldn't, or a case that should certify and doesn't, is the
most valuable bug report possible here. If you use this in production,
a note saying so (and what for) helps prioritize.
