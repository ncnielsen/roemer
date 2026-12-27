//! Roemer's leakage along the radius on given cells (../PLAN.md, section 3). As a test module of `neutrinos.rs`: ours_radial.sh.
//! NR_EOS_TABLE: the table; CELLS: a file with lines "cells.txt out.txt" as star.py writes them.
use super::*;
use crate::hydro::eos::ln;

#[test]
#[ignore = "needs a table: NR_EOS_TABLE, CELLS"]
fn hot_star_along_the_radius() {
    let t = crate::hydro::eos::tabulated::load(std::path::Path::new(&std::env::var("NR_EOS_TABLE").unwrap()), 0.01).unwrap();
    let p = Leakage::default().params();
    for line in std::fs::read_to_string(std::env::var("CELLS").unwrap()).unwrap().lines() {
        let (input, output) = line.split_once(' ').unwrap();
        let text = std::fs::read_to_string(input).unwrap();
        let c: Vec<Vec<f64>> =
            text.lines().skip(1).map(|l| l.split_whitespace().map(|x| x.parse().unwrap()).collect()).filter(|r: &Vec<f64>| r[3] > 1e4).collect();
        let n = c.len();
        let rates = |i: usize, tau: &[f64; NTAU], only: bool| {
            let (rho, y, ye) = (c[i][3] / DENSITY_UNIT_CGS, ln(c[i][4]), c[i][5]);
            cell_rates(&p, rho, y, ye, &t.composition_at(rho, y, ye), tau, only)
        };
        // the optical depth to the next cell outwards with the mean opacity of the two; empty outside
        let mut tau = vec![[0.0; NTAU]; n + 1];
        let (mut change, mut times) = (1.0f64, 0);
        while change > 1e-12 && times < 500 {
            let k: Vec<[f64; NTAU]> = (0..n).map(|i| rates(i, &tau[i], true).kappa).chain([[0.0; NTAU]]).collect();
            let mut new = vec![[0.0; NTAU]; n + 1];
            for i in (0..n).rev() {
                let h = c[i][1] - c[i][0];
                let x = if i + 1 < n { 0.5 * (c[i][7] + c[i + 1][7]) } else { c[i][7] };
                for q in 0..NTAU {
                    new[i][q] = new[i + 1][q] + h * x * 0.5 * (k[i][q] + k[i + 1][q]);
                }
            }
            change = (0..n).flat_map(|i| (0..NTAU).map(move |q| (i, q))).map(|(i, q)| (new[i][q] / tau[i][q].max(1e-300) - 1.0).abs()).fold(0.0, f64::max);
            tau = new;
            times += 1;
        }
        assert!(change <= 1e-12, "{input}: {change}");
        let mut s = String::from(
            "# in out centre rho | Q_eff(3) MeV/cm3/s | R_eff(3) 1/cm3/s | Q_free(3) | R_free(3) | tau number(3), energy(3) | kappa number(3), energy(3); nu_x: four species together\n",
        );
        for i in 0..n {
            let r = rates(i, &tau[i], false);
            let four = [1.0, 1.0, 4.0];
            let row = c[i][..4]
                .iter()
                .copied()
                .chain((0..3).map(|q| four[q] * r.q_eff[q]))
                .chain((0..3).map(|q| four[q] * r.r_eff[q]))
                .chain((0..3).map(|q| four[q] * r.q_free[q]))
                .chain((0..3).map(|q| four[q] * r.r_free[q]))
                .chain(tau[i])
                .chain(r.kappa);
            s += &(row.map(|x| format!("{x:.15e}")).collect::<Vec<_>>().join(" ") + "\n");
        }
        std::fs::write(output, s).unwrap();
        println!("{input}: {n} cells, {times} rounds");
    }
}
