# Does the magnetised binary carry a spurious field at its outer boundary? (23 December 2026)

Run `bns_apr_0000_coarse` (`a_outer` at its default, `"extrapolate"`), the part to t = 2784 that lies on the workstation; `tools/edge_field.py`, output `binary_edge_t2784.txt`.
No mark was fixed beforehand: this is a look at existing data.

- **Yes, the field is there.** From t = 192 on, b² is larger at the faces |x| = 1024 than at 600 to 900: at t = 2784 it is 1.5·10⁻³⁷ at the face and 3·10⁻⁵³ at 600 to 800. A physical field would fall outwards.
- **It is negligible to t = 2784:** about 10⁻²⁹ in energy against 3·10⁻⁶ in the stars.
- **It grows.** Between t = 2200 and 2784 b² at the face grows by e in 90 to 100. If that rate held to the end of the run at t = 9800, b² would grow by a further 10³¹ to 10³⁴ and would not be negligible. The rate has been
  falling (e in about 40 between 1200 and 1700), so this extrapolation is no prediction; it shows that the early part cannot clear the late one.
- **Open:** t = 2784 to 9800, which needs the planes of the part computed on the rented card. Until then the magnetic energy of this run after t = 2784, criterion G4 among it, is not cleared of this fault.
