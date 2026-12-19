//! The integrands of the hypersurface equations in the compactified coordinates (Moxon, Scheel & Teukolsky 2020,
//! arXiv:2007.01339, Sec. IV, eqs. 53, 56–57, 59, 62, 65–67), point by point, in the arrangement of the SpECTRE
//! implementation (Moxon et al. 2021, arXiv:2110.08635; its `Equations.cpp`), where every angular derivative is the
//! numerical ð at fixed y and the Jacobian terms of eq. 46c appear explicitly through ðR/R.
//!
//! Names follow the quantities: `dy_j` = ∂_y J, `eth_jbar_dy_j` = ð(J̄ ∂_y J), `ethbar_jbar_u` = ð̄(J̄ U), `eth_r` = ðR/R,
//! `du_r` = ∂_u R / R, `omy` = 1 − y, `r` = the worldtube's Bondi radius R (constant along each radial line).

use super::complex::C64;

#[inline]
fn sq(x: C64) -> C64 {
    x * x
}

/// ∂_y β (eq. 53).
pub fn beta_integrand(dy_j: C64, j: C64, omy: f64) -> C64 {
    (dy_j * dy_j.conj() - sq(j * dy_j.conj() + j.conj() * dy_j) * 0.25 / (1.0 + j * j.conj())) * (0.125 * omy)
}

/// The pole part of the Q equation: −4 ðβ.
pub fn q_pole(eth_beta: C64) -> C64 {
    eth_beta * -4.0
}

/// The regular part of the Q equation (multiplied by 1 − y in the source).
#[allow(clippy::too_many_arguments)]
pub fn q_regular(dy_beta: C64, dy_j: C64, j: C64, eth_dy_beta: C64, eth_j_jbar: C64, eth_jbar_dy_j: C64, ethbar_dy_j: C64, ethbar_j: C64, eth_r: C64, k: C64) -> C64 {
    let jjb = 1.0 + j * j.conj();
    let script_aq = (j * ethbar_dy_j.conj() - eth_jbar_dy_j - ethbar_j.conj() * dy_j + eth_j_jbar * (j.conj() * dy_j + j * dy_j.conj()) * 0.5 / jjb
        - (j.conj() * dy_j - j * dy_j.conj()) * eth_r)
        * 0.25;
    (script_aq + j * script_aq.conj() / k - eth_dy_beta + ethbar_dy_j * 0.5 / k - dy_beta * eth_r + dy_j * eth_r.conj() * 0.5 / k) * -2.0
}

/// ∂_y U (eq. 59).
pub fn u_integrand(exp_2_beta: C64, j: C64, q: C64, k: C64, r: C64) -> C64 {
    exp_2_beta * 0.5 / r * (k * q - j * q.conj())
}

/// The pole part of the W equation: ð̄U + conj(ð̄U).
pub fn w_pole(ethbar_u: C64) -> C64 {
    ethbar_u + ethbar_u.conj()
}

/// The regular part of the W equation.
#[allow(clippy::too_many_arguments)]
pub fn w_regular(
    dy_u: C64,
    exp_2_beta: C64,
    j: C64,
    q: C64,
    eth_beta: C64,
    eth_eth_beta: C64,
    eth_ethbar_beta: C64,
    eth_ethbar_j: C64,
    eth_ethbar_j_jbar: C64,
    eth_j_jbar: C64,
    ethbar_dy_u: C64,
    ethbar_ethbar_j: C64,
    ethbar_j: C64,
    eth_r: C64,
    k: C64,
    r: C64,
) -> C64 {
    let jjb = 1.0 + j * j.conj();
    let mut av = eth_beta * ethbar_j.conj()
        + ethbar_ethbar_j * 0.5
        + j * sq(eth_beta.conj())
        + j * eth_eth_beta.conj()
        + eth_j_jbar * eth_j_jbar.conj() * 0.125 / (k * jjb)
        + (1.0 - eth_ethbar_j_jbar * 0.25 - eth_j_jbar * eth_beta.conj() - ethbar_j.conj() * ethbar_j * 0.5 - j.conj() * eth_ethbar_j * 0.5) * 0.5 / k;
    av += k * (0.5 - eth_ethbar_beta - eth_beta * eth_beta.conj() - q * q.conj() * 0.25) + j * sq(q.conj()) * 0.25;
    ((ethbar_dy_u + ethbar_dy_u.conj() + dy_u.conj() * eth_r + dy_u * eth_r.conj()) * 0.5 - 1.0 / r + exp_2_beta * (av + av.conj()) * 0.5 / r) * 0.5
}

/// The pole part of the H equation.
#[allow(clippy::too_many_arguments)]
pub fn h_pole(j: C64, u: C64, w: C64, eth_u: C64, ethbar_j: C64, ethbar_jbar_u: C64, ethbar_u: C64, k: C64) -> C64 {
    ethbar_jbar_u.conj() * -0.5 - j * ethbar_u.conj() - j * ethbar_u * 0.5 - k * eth_u - u * ethbar_j * 0.5 + j * w * 2.0
}

/// The inputs of the regular part of the H equation.
pub struct HInputs {
    pub dy_dy_j: C64,
    pub dy_j: C64,
    pub dy_w: C64,
    pub exp_2_beta: C64,
    pub j: C64,
    pub q: C64,
    pub u: C64,
    pub w: C64,
    pub eth_beta: C64,
    pub eth_eth_beta: C64,
    pub eth_ethbar_beta: C64,
    pub eth_ethbar_j: C64,
    pub eth_ethbar_j_jbar: C64,
    pub eth_j_jbar: C64,
    pub eth_q: C64,
    pub eth_u: C64,
    pub eth_ubar_dy_j: C64,
    pub ethbar_dy_j: C64,
    pub ethbar_ethbar_j: C64,
    pub ethbar_j: C64,
    pub ethbar_jbar_dy_j: C64,
    pub ethbar_jbar_q_minus_2_eth_beta: C64,
    pub ethbar_q: C64,
    pub ethbar_u: C64,
    pub du_r: C64,
    pub eth_r: C64,
    pub k: C64,
    pub omy: f64,
    pub r: C64,
}

/// The regular part of the H equation.
pub fn h_regular(x: &HInputs) -> C64 {
    let HInputs {
        dy_dy_j,
        dy_j,
        dy_w,
        exp_2_beta,
        j,
        q,
        u,
        w,
        eth_beta,
        eth_eth_beta,
        eth_ethbar_beta,
        eth_ethbar_j,
        eth_ethbar_j_jbar,
        eth_j_jbar,
        eth_q,
        eth_u,
        eth_ubar_dy_j,
        ethbar_dy_j,
        ethbar_ethbar_j,
        ethbar_j,
        ethbar_jbar_dy_j,
        ethbar_jbar_q_minus_2_eth_beta,
        ethbar_q,
        ethbar_u,
        du_r,
        eth_r,
        k,
        omy,
        r,
    } = *x;
    let jjb = 1.0 + j * j.conj();
    let jdj = j.conj() * dy_j + j * dy_j.conj();
    let script_aj = (ethbar_ethbar_j.conj() - (4.0 + eth_ethbar_j_jbar - j * eth_ethbar_j.conj()) * 0.25 / (k * jjb)
        + (3.0 - eth_ethbar_beta - j.conj() * eth_ethbar_j * (1.0 - 0.25 / jjb)) / k
        + ethbar_j.conj() * (eth_beta * 2.0 + (j * eth_j_jbar.conj() - ethbar_j * (jjb * 2.0 - 1.0)) * 0.5 / (k * jjb) - q))
        * 0.25;
    let mut script_bj = (dy_w * 2.0 - j.conj() * eth_u * jdj / k + 1.0 / r + u * ethbar_j * dy_j.conj() - u * eth_j_jbar.conj() * jdj * 0.5 / jjb
        + u.conj() * (ethbar_jbar_dy_j.conj() - j * ethbar_dy_j.conj()))
        * 0.25;
    script_bj += (sq(jdj) * 0.25 / jjb - dy_j * dy_j.conj()) * (omy * omy * 0.125) / r;
    script_bj += (du_r * dy_j * (j.conj() * jdj / jjb - dy_j.conj() * 2.0) - w * (dy_j * dy_j.conj() - sq(jdj) * 0.25 / jjb)) * (omy * 0.25);
    let script_cj = ethbar_j * k * (eth_beta - q * 0.5) * 0.5;
    j * (script_bj + script_bj.conj()) - (eth_ubar_dy_j + u * ethbar_dy_j + u * dy_j * eth_r.conj()) * 0.5
        + exp_2_beta * 0.5 / r
            * (script_cj + sq(j) / jjb * script_cj.conj() - j * (script_aj + script_aj.conj()) + eth_eth_beta - eth_q * 0.5
                + (ethbar_jbar_q_minus_2_eth_beta.conj() - j * ethbar_q.conj()) * 0.25 / k
                + sq(eth_beta - q * 0.5))
        - dy_j * 0.5 * (j.conj() * eth_u / k - j * k * eth_u.conj() + jjb * 0.5 * (ethbar_u.conj() - ethbar_u) + u.conj() * eth_r - w)
        + dy_j.conj() * (j * eth_u * 0.5 * (j * j.conj() / k) - sq(j) * 0.25 * (ethbar_u - ethbar_u.conj()))
        + ((dy_dy_j * (w + du_r * 2.0) - dy_j / r) * 0.5 + dy_j * 0.5 * (dy_w + 1.0 / r)) * omy
        + dy_dy_j * (omy * omy * 0.25) / r
}

/// The factors of H and H̄ in the H equation: (L, Lc) with (1 − y) ∂_y H + L H + Lc H̄ = S.
pub fn h_linear_factors(dy_j: C64, j: C64, omy: f64) -> (C64, C64) {
    let djbar = (dy_j * -2.0 + j * (j.conj() * dy_j + j * dy_j.conj()) / (1.0 + j * j.conj())) * (0.25 * omy);
    (1.0 + j * djbar.conj(), j * djbar)
}
