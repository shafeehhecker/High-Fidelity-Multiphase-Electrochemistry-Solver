//! Spatial discretisation of the coupled multiphase DFN model (method of lines).
//!
//! Phases and unknowns
//! -------------------
//! * Solid particles (one spherical particle per electrode node, `nr` radial cells):
//!       dc_s/dt = (1/r^2) d/dr ( r^2 D_s dc_s/dr ),   -D_s dc_s/dr |_R = j/F
//! * Electrolyte (porous-medium concentrated-solution theory, whole cell):
//!       eps_e dc_e/dt = d/dx( eps_e^b D_e dc_e/dx ) + (1 - t+) a j / F
//!       d/dx( -kappa_eff dphi_e/dx + kappa_D dln c_e/dx ) = a j
//! * Electrode matrix (solid conduction):
//!       d/dx( -sigma_eff dphi_s/dx ) = -a j
//! * Interface (Butler-Volmer, algebraic unknown j per node):
//!       j = j0 [ exp(alpha F eta / RT) - exp(-(1-alpha) F eta / RT) ],
//!       eta = phi_s - phi_e - U(c_surf/c_max),   j0 = k sqrt(c_e c_surf (c_max - c_surf))
//!
//! Finite volumes are used in x and r, so Li and salt are conserved to round-off.
//! The state vector is ordered node by node, and inside an electrode node as
//! `[c_s(0..nr), j, c_e, phi_e, phi_s]`, which keeps the Jacobian banded with a half-bandwidth of
//! about one node block.
//!
//! Sign convention: positive current density = discharge. `j > 0` is oxidation (Li leaves the solid).

use crate::linalg::BandMatrix;
use crate::params::*;

const CE_MIN: f64 = 1.0; // floor for ln(c_e) and transport evaluation [mol/m^3]
const KAPPA_MIN: f64 = 1e-6; // floor for conductivity [S/m]

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Region {
    Neg,
    Sep,
    Pos,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kind {
    Cs,
    J,
    Ce,
    Phie,
    Phis,
}

#[derive(Clone, Debug)]
pub struct Node {
    pub region: Region,
    /// Cell-centre coordinate [m] measured from the negative current collector.
    pub x: f64,
    pub dx: f64,
    pub eps_e: f64,
    pub eps_s: f64,
    /// eps_e^b (tortuosity correction for electrolyte transport).
    pub tau_e: f64,
    /// Specific interfacial area [1/m].
    pub a: f64,
    /// Effective solid conductivity [S/m].
    pub sigma_eff: f64,
    /// 0 = negative, 1 = positive electrode (unused in the separator).
    pub el: usize,
    pub off: usize,
    pub size: usize,
    pub i_cs0: usize,
    pub i_j: usize,
    pub i_ce: usize,
    pub i_phie: usize,
    pub i_phis: usize,
}

pub struct Model {
    pub p: CellParams,
    pub d: Discretization,
    pub nodes: Vec<Node>,
    pub n: usize,
    pub kind: Vec<Kind>,
    pub is_diff: Vec<bool>,
    /// Typical magnitude of each unknown (used for finite-difference steps).
    pub typ: Vec<f64>,
    pub kl: usize,
    pub ku: usize,
    /// Index of phi_s in the last positive-electrode node.
    pub i_phis_last: usize,
    /// Current-collector contact resistance term: V = phi_s,last - I * r_cc.
    pub r_cc: f64,
    nr: [usize; 2],
    dr: [f64; 2],
    vol: [Vec<f64>; 2],
    a_in: [Vec<f64>; 2],
    a_out: [Vec<f64>; 2],
    rt: f64,
}

impl Model {
    pub fn new(p: CellParams, d: Discretization) -> Self {
        assert!(d.nx_neg >= 2 && d.nx_sep >= 1 && d.nx_pos >= 2, "mesh too coarse");
        assert!(d.nr_neg >= 3 && d.nr_pos >= 3, "need >= 3 radial cells");
        let nr = [d.nr_neg, d.nr_pos];
        let mut nodes: Vec<Node> = Vec::new();
        let mut kind: Vec<Kind> = Vec::new();
        let mut typ: Vec<f64> = Vec::new();
        let mut off = 0usize;
        let mut x0 = 0.0;
        let layout = [
            (Region::Neg, d.nx_neg, p.neg.thickness),
            (Region::Sep, d.nx_sep, p.sep.thickness),
            (Region::Pos, d.nx_pos, p.pos.thickness),
        ];
        for &(region, nx, len) in &layout {
            let dx = len / nx as f64;
            for i in 0..nx {
                let x = x0 + (i as f64 + 0.5) * dx;
                let node = match region {
                    Region::Sep => {
                        let nd = Node {
                            region,
                            x,
                            dx,
                            eps_e: p.sep.eps_electrolyte,
                            eps_s: 0.0,
                            tau_e: p.sep.eps_electrolyte.powf(p.sep.bruggeman),
                            a: 0.0,
                            sigma_eff: 0.0,
                            el: 0,
                            off,
                            size: 2,
                            i_cs0: usize::MAX,
                            i_j: usize::MAX,
                            i_ce: off,
                            i_phie: off + 1,
                            i_phis: usize::MAX,
                        };
                        kind.extend([Kind::Ce, Kind::Phie]);
                        typ.extend([p.electrolyte.c0, 1.0]);
                        nd
                    }
                    _ => {
                        let el = if region == Region::Neg { 0 } else { 1 };
                        let e = if el == 0 { &p.neg } else { &p.pos };
                        let n_r = nr[el];
                        let nd = Node {
                            region,
                            x,
                            dx,
                            eps_e: e.eps_electrolyte,
                            eps_s: e.eps_active,
                            tau_e: e.eps_electrolyte.powf(e.bruggeman),
                            a: 3.0 * e.eps_active / e.particle_radius,
                            sigma_eff: e.sigma * e.eps_active.powf(e.bruggeman),
                            el,
                            off,
                            size: n_r + 4,
                            i_cs0: off,
                            i_j: off + n_r,
                            i_ce: off + n_r + 1,
                            i_phie: off + n_r + 2,
                            i_phis: off + n_r + 3,
                        };
                        for _ in 0..n_r {
                            kind.push(Kind::Cs);
                            typ.push(e.c_max);
                        }
                        kind.extend([Kind::J, Kind::Ce, Kind::Phie, Kind::Phis]);
                        typ.extend([1.0, p.electrolyte.c0, 1.0, 1.0]);
                        nd
                    }
                };
                off += node.size;
                nodes.push(node);
            }
            x0 += len;
        }
        let n = off;
        let is_diff: Vec<bool> = kind.iter().map(|k| matches!(k, Kind::Cs | Kind::Ce)).collect();

        // Bandwidth from the structural coupling pattern.
        let (mut kl, mut ku) = (0usize, 0usize);
        for (ni, nd) in nodes.iter().enumerate() {
            for r in nd.off..nd.off + nd.size {
                let (lo, hi) = match kind[r] {
                    Kind::Cs | Kind::J => (nd.off, nd.off + nd.size - 1),
                    _ => {
                        let lo = if ni > 0 { nodes[ni - 1].i_ce } else { nd.off };
                        let hi = if ni + 1 < nodes.len() {
                            nodes[ni + 1].off + nodes[ni + 1].size - 1
                        } else {
                            nd.off + nd.size - 1
                        };
                        (lo, hi)
                    }
                };
                kl = kl.max(r - lo);
                ku = ku.max(hi - r);
            }
        }

        // Radial finite-volume geometry (the common 4*pi/3 factors cancel).
        let mut dr = [0.0; 2];
        let mut vol: [Vec<f64>; 2] = [vec![], vec![]];
        let mut a_in: [Vec<f64>; 2] = [vec![], vec![]];
        let mut a_out: [Vec<f64>; 2] = [vec![], vec![]];
        for el in 0..2 {
            let e = if el == 0 { &p.neg } else { &p.pos };
            dr[el] = e.particle_radius / nr[el] as f64;
            for k in 0..nr[el] {
                let ri = k as f64 * dr[el];
                let ro = (k + 1) as f64 * dr[el];
                vol[el].push((ro.powi(3) - ri.powi(3)) / 3.0);
                a_in[el].push(ri * ri);
                a_out[el].push(ro * ro);
            }
        }
        let last = nodes.last().unwrap();
        let i_phis_last = last.i_phis;
        let r_cc = last.dx / (2.0 * last.sigma_eff);
        let rt = GAS_CONSTANT * p.temperature;
        Self { p, d, nodes, n, kind, is_diff, typ, kl, ku, i_phis_last, r_cc, nr, dr, vol, a_in, a_out, rt }
    }

    pub fn electrode(&self, el: usize) -> &ElectrodeParams {
        if el == 0 {
            &self.p.neg
        } else {
            &self.p.pos
        }
    }

    /// Terminal voltage [V]: potential difference between the two current collectors.
    pub fn terminal_voltage(&self, y: &[f64], i_app: f64) -> f64 {
        y[self.i_phis_last] - i_app * self.r_cc
    }

    /// Residual of the semi-discrete system.
    ///
    /// For differential unknowns (`is_diff`) `f[k]` is `dy_k/dt`; for algebraic unknowns it is the
    /// constraint residual `0 = f[k]`.
    pub fn eval(&self, y: &[f64], i_app: f64, f: &mut [f64]) {
        let nn = self.nodes.len();
        let ep = &self.p.electrolyte;
        let fr = FARADAY / self.rt;
        let kd = 2.0 * self.rt / FARADAY * (1.0 - ep.t_plus) * ep.thermo_factor;

        let mut d_eff = vec![0.0; nn];
        let mut k_eff = vec![0.0; nn];
        let mut lnc = vec![0.0; nn];
        for (n, nd) in self.nodes.iter().enumerate() {
            let ce = y[nd.i_ce].max(CE_MIN);
            d_eff[n] = nd.tau_e * (ep.diffusivity)(ce);
            k_eff[n] = nd.tau_e * (ep.conductivity)(ce).max(KAPPA_MIN);
            lnc[n] = ce.ln();
        }
        // Series-resistance face conductances between node n and n+1.
        let face = |v: &[f64], n: usize| -> f64 {
            1.0 / (self.nodes[n].dx / (2.0 * v[n]) + self.nodes[n + 1].dx / (2.0 * v[n + 1]))
        };

        for n in 0..nn {
            let nd = &self.nodes[n];
            let ce = y[nd.i_ce];
            let (mut flux_c, mut i_r, mut i_l) = (0.0, 0.0, 0.0);
            if n + 1 < nn {
                let gd = face(&d_eff, n);
                let gk = face(&k_eff, n);
                flux_c += gd * (y[self.nodes[n + 1].i_ce] - ce);
                i_r = -gk * (y[self.nodes[n + 1].i_phie] - y[nd.i_phie])
                    + gk * kd * (lnc[n + 1] - lnc[n]);
            }
            if n > 0 {
                let gd = face(&d_eff, n - 1);
                let gk = face(&k_eff, n - 1);
                flux_c -= gd * (ce - y[self.nodes[n - 1].i_ce]);
                i_l = -gk * (y[nd.i_phie] - y[self.nodes[n - 1].i_phie])
                    + gk * kd * (lnc[n] - lnc[n - 1]);
            }
            let cap = nd.eps_e * nd.dx;
            if nd.region == Region::Sep {
                f[nd.i_ce] = flux_c / cap;
                f[nd.i_phie] = i_r - i_l;
                continue;
            }

            let el = nd.el;
            let e = self.electrode(el);
            let nr = self.nr[el];
            let dr = self.dr[el];
            let j = y[nd.i_j];

            // Electrolyte: mass and charge with interfacial source.
            f[nd.i_ce] = flux_c / cap + (1.0 - ep.t_plus) * nd.a * j / (FARADAY * nd.eps_e);
            f[nd.i_phie] = i_r - i_l - nd.a * j * nd.dx;

            // Solid-matrix charge conservation.
            let g_s = nd.sigma_eff / nd.dx;
            let same = |m: usize| self.nodes[m].region == nd.region;
            let is_r = if n + 1 < nn && same(n + 1) {
                -g_s * (y[self.nodes[n + 1].i_phis] - y[nd.i_phis])
            } else if nd.region == Region::Pos {
                i_app
            } else {
                0.0
            };
            let is_l = if n > 0 && same(n - 1) {
                -g_s * (y[nd.i_phis] - y[self.nodes[n - 1].i_phis])
            } else if nd.region == Region::Neg {
                -2.0 * g_s * y[nd.i_phis] // phi_s = 0 at the negative current collector
            } else {
                0.0
            };
            f[nd.i_phis] = is_r - is_l + nd.a * j * nd.dx;

            // Particle diffusion (finite volume, flux BC at the surface).
            let ds = e.d_solid;
            for k in 0..nr {
                let c = y[nd.i_cs0 + k];
                let n_out = if k + 1 < nr { ds * (y[nd.i_cs0 + k + 1] - c) / dr } else { -j / FARADAY };
                let n_in = if k > 0 { ds * (c - y[nd.i_cs0 + k - 1]) / dr } else { 0.0 };
                f[nd.i_cs0 + k] = (self.a_out[el][k] * n_out - self.a_in[el][k] * n_in) / self.vol[el][k];
            }

            // Butler-Volmer with second-order surface concentration.
            let c_surf = y[nd.i_cs0 + nr - 1] - j * dr / (2.0 * FARADAY * ds);
            let u = (e.ocp)(c_surf / e.c_max);
            let eta = y[nd.i_phis] - y[nd.i_phie] - u;
            let cs_cl = c_surf.clamp(1e-6 * e.c_max, (1.0 - 1e-6) * e.c_max);
            let j0 = e.k_reaction * (ce.max(CE_MIN) * cs_cl * (e.c_max - cs_cl)).sqrt();
            f[nd.i_j] = j - j0 * ((e.alpha * fr * eta).exp() - (-(1.0 - e.alpha) * fr * eta).exp());
        }
    }

    /// d f / d I (only the last solid-potential row depends on the applied current).
    pub fn df_di(&self) -> Vec<f64> {
        let mut v = vec![0.0; self.n];
        v[self.i_phis_last] = 1.0;
        v
    }

    /// Banded Jacobian d f / d y by grouped (coloured) forward differences:
    /// `kl + ku + 1` residual evaluations instead of `n`.
    pub fn spatial_jacobian(&self, y: &[f64], i_app: f64) -> BandMatrix {
        let n = self.n;
        let (kl, ku) = (self.kl, self.ku);
        let ng = kl + ku + 1;
        let mut jac = BandMatrix::new(n, kl, ku);
        let mut f0 = vec![0.0; n];
        self.eval(y, i_app, &mut f0);
        let delta: Vec<f64> = (0..n)
            .map(|k| {
                let floor = if self.is_diff[k] { 1.0 } else { 0.1 };
                1e-7 * (y[k].abs() + floor)
            })
            .collect();
        let mut yp = y.to_vec();
        let mut fp = vec![0.0; n];
        for g in 0..ng.min(n) {
            for j in (g..n).step_by(ng) {
                yp[j] = y[j] + delta[j];
            }
            self.eval(&yp, i_app, &mut fp);
            for j in (g..n).step_by(ng) {
                let lo = j.saturating_sub(ku);
                let hi = (j + kl).min(n - 1);
                for i in lo..=hi {
                    jac.set(i, j, (fp[i] - f0[i]) / delta[j]);
                }
                yp[j] = y[j];
            }
        }
        jac
    }

    // ------------------------------------------------------------------ states & diagnostics

    /// Uniform, rest-state initial guess at a given state of charge in [0, 1].
    /// Algebraic unknowns are only a guess; the simulation re-initialises them consistently.
    pub fn initial_state(&self, soc: f64) -> Vec<f64> {
        let (sn, sp) = self.p.sto_at_soc(soc);
        let un = (self.p.neg.ocp)(sn);
        let up = (self.p.pos.ocp)(sp);
        let mut y = vec![0.0; self.n];
        for nd in &self.nodes {
            y[nd.i_ce] = self.p.electrolyte.c0;
            y[nd.i_phie] = -un;
            if nd.region == Region::Sep {
                continue;
            }
            let (sto, phis) = if nd.el == 0 { (sn, 0.0) } else { (sp, up - un) };
            let e = self.electrode(nd.el);
            for k in 0..self.nr[nd.el] {
                y[nd.i_cs0 + k] = sto * e.c_max;
            }
            y[nd.i_phis] = phis;
        }
        y
    }

    fn particle_mean(&self, y: &[f64], nd: &Node) -> f64 {
        let el = nd.el;
        let nr = self.nr[el];
        let (mut s, mut v) = (0.0, 0.0);
        for k in 0..nr {
            s += self.vol[el][k] * y[nd.i_cs0 + k];
            v += self.vol[el][k];
        }
        s / v
    }

    /// Mean stoichiometry of an electrode (0 = negative, 1 = positive).
    pub fn avg_sto(&self, y: &[f64], el: usize) -> f64 {
        let (mut s, mut w) = (0.0, 0.0);
        for nd in self.nodes.iter().filter(|nd| nd.region != Region::Sep && nd.el == el) {
            s += nd.dx * self.particle_mean(y, nd);
            w += nd.dx;
        }
        s / (w * self.electrode(el).c_max)
    }

    /// State of charge from the negative-electrode mean stoichiometry.
    pub fn soc(&self, y: &[f64]) -> f64 {
        let s = self.avg_sto(y, 0);
        (s - self.p.neg.sto_empty) / (self.p.neg.sto_full - self.p.neg.sto_empty)
    }

    /// Total Li in the solid phase per unit cell area [mol/m^2].
    pub fn li_solid(&self, y: &[f64]) -> f64 {
        self.nodes
            .iter()
            .filter(|nd| nd.region != Region::Sep)
            .map(|nd| nd.eps_s * nd.dx * self.particle_mean(y, nd))
            .sum()
    }

    /// Total salt in the electrolyte per unit cell area [mol/m^2].
    pub fn li_electrolyte(&self, y: &[f64]) -> f64 {
        self.nodes.iter().map(|nd| nd.eps_e * nd.dx * y[nd.i_ce]).sum()
    }

    pub fn ce_range(&self, y: &[f64]) -> (f64, f64) {
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for nd in &self.nodes {
            lo = lo.min(y[nd.i_ce]);
            hi = hi.max(y[nd.i_ce]);
        }
        (lo, hi)
    }

    /// Surface stoichiometry at a node (electrode nodes only).
    pub fn surface_sto(&self, y: &[f64], nd: &Node) -> f64 {
        let e = self.electrode(nd.el);
        let nr = self.nr[nd.el];
        (y[nd.i_cs0 + nr - 1] - y[nd.i_j] * self.dr[nd.el] / (2.0 * FARADAY * e.d_solid)) / e.c_max
    }
}
