# Changelog

All notable changes to `rational-rotations` are recorded here. The format
follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the
crate follows [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.1] - 2026-12-30

### Fixed
- **ob-05 F2 — checked arithmetic in the `Rot3` triple constructors.**
  `Rot3::about_x_triple`, `Rot3::about_y_triple` and `Rot3::about_z_triple`
  tested `a * a + b * b != c * c` with unchecked `i128` arithmetic: debug
  builds panicked ("attempt to multiply with overflow`) on inputs such as
  `i128::MAX`, release builds wrapped the squares silently. They now use
  `checked_mul`/`checked_add` — the same check `Rot2::from_triple` already
  used — and return `None` on overflow in every build.

### Documentation
- **ob-05 F1 — the 2x-angle convention is now documented.** The
  `Rot3::about_*_triple` constructors read a Pythagorean triple `(a, b, c)`
  as a half-angle quaternion `(a/c, 0, 0, b/c)`, so they rotate by **twice**
  the angle of `Rot2::from_triple` for the same triple (`2 * atan2(4, 3)` =
  1.8546 rad vs `atan2(4, 3)` = 0.9273 rad). The README, the crate-level
  rustdoc and the three constructors now state this with a worked example.
  The method names are unchanged and no squaring helper was added: squaring
  the quaternion would give 4x the angle, and a rational SO(3) rotation equal
  to the 2-D angle does not exist for an arbitrary triple.
- The README's "overflow returns `None`" claim now holds for `Rot2` and
  `Rot3` alike.

### Tests
- `tests/ob05_findings.rs`: one named regression test per finding —
  `ob05_f1_rot3_triple_angles_are_twice_the_rot2_angle` and
  `ob05_f2_rot3_triple_constructors_refuse_overflow`.

### Compatibility
- **No public API break.** `Rot2::from_triple`, `Rot3::about_x_triple`,
  `Rot3::about_y_triple` and `Rot3::about_z_triple` keep their signatures;
  the only behavioural change is that the three `Rot3` constructors now
  return `None` on `i128` overflow, which is the behaviour the README has
  always promised.
- The crate source is now `cargo fmt`-clean and
  `cargo clippy --all-targets -- -D warnings`-clean (published 0.1.0 was
  not). Those changes are formatting/lint-only, with no semantic effect.

## [0.1.0]

Initial release.
