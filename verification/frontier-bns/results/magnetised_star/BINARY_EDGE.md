# Does the magnetised binary carry a spurious field at its outer boundary? (23 December 2026)

Run `bns_apr_0000_coarse` (`a_outer` at its default, `"extrapolate"`), the part to t = 2784 that lies on the workstation; `tools/edge_field.py`, output `binary_edge_t2784.txt`.
No mark was fixed beforehand: this is a look at existing data.

- **Yes, the field is there.** From t = 192 on, b² is larger at the faces |x| = 1024 than at 600 to 900: at t = 2784 it is 1.5·10⁻³⁷ at the face and 3·10⁻⁵³ at 600 to 800. A physical field would fall outwards.
- **It is negligible to t = 2784:** about 10⁻²⁹ in energy against 3·10⁻⁶ in the stars.
- **It grows.** Between t = 2200 and 2784 b² at the face grows by e in 90 to 100. If that rate held to the end of the run at t = 9800, b² would grow by a further 10³¹ to 10³⁴ and would not be negligible. The rate has been
  falling (e in about 40 between 1200 and 1700), so this extrapolation is no prediction; it shows that the early part cannot clear the late one.

## The whole runs (added later on 23 December; output `binary_edge_whole_runs.txt`)

`bns_apr_0000_coarse` to t = 9800 and `bns_apr_0000_coarse_pcut004` to t = 4800, the same tool on both planes.

- **The energies are not affected at any level quoted.** Everything beyond |x| = 800, spurious or not, holds at most 9.7·10⁻¹² (t = 9792) against E_mag = 6.9·10⁻⁵, a part of 1.4·10⁻⁷; before t = 7100 at most 1.2·10⁻¹⁷.
  In the p_cut = 0.04 run it is at most 3.6·10⁻²⁵ against 4.2·10⁻⁵. So G4's failure is not explained by this fault. The energy is an estimate from two planes, not an integral over the volume; seven orders leave room for that.
- **The extrapolation above did not come true:** at t = 7104 b² at the face was 8·10⁻²⁵, not grown by 10³¹.
- **The spurious field is not gone at the end, as far as the data say.** From about t = 7600 on, field of the outflow reaches the outer region (likely, not shown), and in the plane y = 0 b² then falls outwards. In the plane z = 0 it does not:
  from t = 9000 to 9792 it is 1.5 to 2.8·10⁻²⁰ at 928 to 1024 against 0.6 to 6.7·10⁻²¹ at 600 to 800. The boundary may be adding to it there. This changes none of the numbers above, but a longer run, or one with more matter at
  the boundary, is not covered by this result.
- The medium and fine binaries have not been run. The runs at 369 and 221 m of the check are single stars, whose boundary light does not reach in the time judged.
