# Contract — rational-rotations

Exactness: composition/inversion/holonomy exact in Q; overflow -> None, never wrap/drift. Invariant cos^2+sin^2=1 (resp. quaternion norm) holds for every constructed value; defect functions recompute it independently. Non-goals: arbitrary angles, interpolation.

Angle convention: Rot2::from_triple(a,b,c) rotates by atan2(b,a); Rot3::about_{x,y,z}_triple(a,b,c) rotate by 2*atan2(b,a) (the triple is the half-angle quaternion), so the 3-D constructors give twice the 2-D angle.

Zero dependencies. MIT. MSRV: stable Rust, edition 2021.
