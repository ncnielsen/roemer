import subprocess, os, re
A = "<SCRATCH>/areas/spacetime"
src = open(A + "/mut/z4c_original.rs").read()
split = src.index("fn z4_sc_rhs_with(")
M = [  # (where: sc = z4_sc_rhs_with, z4c = z4c_rhs_with_floor, name, old, new)
 ("sc", "Theta: sign of Z^i(alpha d_i chi - chi d_i alpha)", "        + zt_term\n", "        - zt_term\n"),
 ("sc", "Theta: K Theta term dropped", "- (1.0 - 4.0 / 3.0 * s) * kd * theta", "- 0.0 * kd * theta"),
 ("sc", "K: K Theta coefficient -2 -> -1", "- 2.0 * (1.0 - 5.0 / 3.0 * s) * kd * theta", "- 1.0 * (1.0 - 5.0 / 3.0 * s) * kd * theta"),
 ("sc", "K: Z.dchi term dropped", "+ 2.0 * (1.0 - s) * c * zt_dchi", "+ 0.0 * c * zt_dchi"),
 ("sc", "A_ij: sign of Z_(i d_j) chi", "+ c * alpha * zc", "- c * alpha * zc"),
 ("sc", "A_ij: K - 2 Theta -> K", "(kd - 2.0 * (1.0 - s) * theta) * a(i, j)", "kd * a(i, j)"),
 ("sc", "Ricci: evolved Gamma -> metric Gamma", "(cl[i][j][k] + cl[j][i][k]) * ghat_c[k]", "(cl[i][j][k] + cl[j][i][k]) * gtd[k]"),
 ("sc", "Gamma: sign of Theta d alpha", "v -= 2.0 * c * theta * ginv(i, j) * dal[j] + 2.0 * a_up", "v -= -2.0 * c * theta * ginv(i, j) * dal[j] + 2.0 * a_up"),
 ("sc", "Gamma: 2/3 K Z -> 1/3 K Z", "(2.0 / 3.0 * kd + 4.0 / 3.0 * s * theta + k1)", "(1.0 / 3.0 * kd + 4.0 / 3.0 * s * theta + k1)"),
 ("sc", "Gamma: shift terms with metric Gamma (kappa_3 = 0)", "v -= ghat_c[j] * d.dbeta[j][i];", "v -= gtd[j] * d.dbeta[j][i];"),
 ("sc", "CONTROL Gamma: damping halved", "* s * theta + k1) * zt[i]", "* s * theta + 0.5 * k1) * zt[i]"),
 ("sc", "CONTROL A_ij: sign of the 2 A A term", "alpha * (-2.0 * aak", "alpha * (2.0 * aak"),
 ("z4c", "Gamma: sign of d_i Theta", "(2.0 * d.dkhat[j] + dtheta[j]) / 3.0", "(2.0 * d.dkhat[j] - dtheta[j]) / 3.0"),
 ("z4c", "Theta: 2/3 K^2 with Khat only", "2.0 / 3.0 * ktr * ktr - 2.0 * k_in", "2.0 / 3.0 * khat * khat - 2.0 * k_in"),
 ("z4c", "Khat: damping sign of kappa_2", "kappa1 * (1.0 - p.damping.kappa2) * k_alpha * theta", "kappa1 * (1.0 + p.damping.kappa2) * k_alpha * theta"),
 ("z4c", "Gamma: damping factor 2 -> 1", "v -= 2.0 * k_alpha * kappa1 * (gam[i] - gam_d[i]);", "v -= 1.0 * k_alpha * kappa1 * (gam[i] - gam_d[i]);"),
 ("z4c", "chi: K -> Khat", "chi * (alpha * ktr - div_beta)", "chi * (alpha * khat - div_beta)"),
]
env = dict(os.environ, CARGO_TARGET_DIR=A + "/target_mut", CARGO_BUILD_JOBS="2")
for where, name, old, new in M:
    head, tail = src[:split], src[split:]
    part = tail if where == "sc" else head
    assert part.count(old) == 1, (name, part.count(old))
    part = part.replace(old, new)
    text = head + part if where == "sc" else part + tail
    open(A + "/mut/src/spacetime/z4c.rs", "w").write(text)
    r = subprocess.run(["nice", "cargo", "test", "--offline"], cwd=A + "/mut", env=env, capture_output=True, text=True)
    failed = re.findall(r"^test spacetime::z4c::tests::(\S+) \.\.\. FAILED", r.stdout, re.M)
    ok = "test result: ok" in r.stdout
    print(("%-4s %-55s " % (where, name)) + ("NOT CAUGHT, all tests pass" if ok else ("caught by " + ", ".join(failed) if failed else "build error?")), flush=True)
open(A + "/mut/src/spacetime/z4c.rs", "w").write(src)
