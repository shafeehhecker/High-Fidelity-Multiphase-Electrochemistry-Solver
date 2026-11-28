//! Implicit time integration: variable-step BDF1/BDF2, modified Newton with a banded
//! finite-difference Jacobian, and a bordered formulation for the applied-current unknown.

use crate::linalg::BandMatrix;
use crate::model::Model;
use crate::params::{CellParams, Discretization};
use std::fmt;

#[derive(Clone, Copy, Debug)]
pub enum Control {
    /// Current density [A/m^2]; positive = discharge.
    Current(f64),
    /// Terminal voltage [V].
    Voltage(f64),
    /// Power density [W/m^2]; positive = discharge.
    Power(f64),
}

#[derive(Clone, Debug)]
pub struct Options {
    pub rtol: f64,
    pub atol: f64,
    pub newton_rtol: f64,
    pub newton_atol_c: f64,
    pub newton_atol_phi: f64,
    pub newton_atol_j: f64,
    pub max_newton: usize,
    pub h_init: f64,
    pub h_min: f64,
    pub h_max: f64,
    /// If set, disables error control and uses this constant step.
    pub fixed_step: Option<f64>,
    /// 1 or 2.
    pub max_order: usize,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            rtol: 1e-5,
            atol: 1e-3,
            newton_rtol: 1e-9,
            newton_atol_c: 1e-6,
            newton_atol_phi: 1e-9,
            newton_atol_j: 1e-10,
            max_newton: 15,
            h_init: 1e-2,
            h_min: 1e-9,
            h_max: 30.0,
            fixed_step: None,
            max_order: 2,
        }
    }
}

#[derive(Debug)]
pub enum SimError {
    Singular { t: f64 },
    StepTooSmall { t: f64, h: f64 },
    InitFailed,
}

impl fmt::Display for SimError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SimError::Singular { t } => write!(f, "singular Jacobian at t = {t} s"),
            SimError::StepTooSmall { t, h } => write!(f, "step size underflow (h = {h:e} s) at t = {t} s"),
            SimError::InitFailed => write!(f, "consistent initialisation failed"),
        }
    }
}
impl std::error::Error for SimError {}

#[derive(Clone, Debug, Default)]
pub struct Stats {
    pub steps: usize,
    pub rejected: usize,
    pub newton_failures: usize,
    pub newton_iters: usize,
    pub jac_evals: usize,
    pub factorizations: usize,
}

#[derive(Clone, Debug)]
pub struct Sample {
    pub t: f64,
    pub v: f64,
    pub i: f64,
    pub soc: f64,
    /// Net charge removed (discharge positive) [C/m^2].
    pub q_dis: f64,
    pub sto_neg: f64,
    pub sto_pos: f64,
    pub ce_min: f64,
    pub ce_max: f64,
    pub li_solid: f64,
    pub li_elec: f64,
}

impl Sample {
    fn lerp(a: &Sample, b: &Sample, th: f64) -> Sample {
        let l = |x: f64, y: f64| x + th * (y - x);
        Sample {
            t: l(a.t, b.t),
            v: l(a.v, b.v),
            i: l(a.i, b.i),
            soc: l(a.soc, b.soc),
            q_dis: l(a.q_dis, b.q_dis),
            sto_neg: l(a.sto_neg, b.sto_neg),
            sto_pos: l(a.sto_pos, b.sto_pos),
            ce_min: l(a.ce_min, b.ce_min),
            ce_max: l(a.ce_max, b.ce_max),
            li_solid: l(a.li_solid, b.li_solid),
            li_elec: l(a.li_elec, b.li_elec),
        }
    }
}

#[derive(Clone, Debug)]
pub struct Segment {
    pub control: Control,
    pub t_max: f64,
    pub v_min: Option<f64>,
    pub v_max: Option<f64>,
    /// Stop when |I| falls below this value [A/m^2] (for CV holds).
    pub i_abs_min: Option<f64>,
}

impl Segment {
    pub fn new(control: Control, t_max: f64) -> Self {
        Self { control, t_max, v_min: None, v_max: None, i_abs_min: None }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Termination {
    Time,
    VoltageMin,
    VoltageMax,
    CurrentCutoff,
    /// Electrolyte salt concentration fell below `DEPLETION_CE`; the model is invalid beyond this point.
    ElectrolyteDepleted,
}

/// Salt concentration [mol/m^3] below which the run is stopped as electrolyte-depleted.
pub const DEPLETION_CE: f64 = 5.0;

struct TimeTerm {
    alpha: f64,
    beta: Vec<f64>,
    /// 1 for time stepping, 0 for consistent initialisation (differential unknowns frozen).
    w: f64,
}

pub struct Simulation {
    pub model: Model,
    pub opts: Options,
    pub t: f64,
    pub y: Vec<f64>,
    pub i_app: f64,
    pub h: f64,
    pub stats: Stats,
    q_dis: f64,
    hist: Vec<(f64, Vec<f64>)>,
    jf: BandMatrix,
    fi: Vec<f64>,
    lu: BandMatrix,
    row_scale: Vec<f64>,
    lu_alpha: f64,
    lu_w: f64,
    lu_valid: bool,
    jac_valid: bool,
    atol_n: Vec<f64>,
    diff_idx: Vec<usize>,
}

impl Simulation {
    pub fn new(params: CellParams, disc: Discretization, opts: Options, soc: f64) -> Self {
        let model = Model::new(params, disc);
        let y = model.initial_state(soc);
        let n = model.n;
        let atol_n = model
            .kind
            .iter()
            .map(|k| match k {
                crate::model::Kind::Cs | crate::model::Kind::Ce => opts.newton_atol_c,
                crate::model::Kind::J => opts.newton_atol_j,
                _ => opts.newton_atol_phi,
            })
            .collect();
        let diff_idx = (0..n).filter(|&k| model.is_diff[k]).collect();
        let (kl, ku) = (model.kl, model.ku);
        let h = opts.h_init;
        Self {
            jf: BandMatrix::new(n, kl, ku),
            lu: BandMatrix::new(n, kl, ku),
            fi: model.df_di(),
            row_scale: vec![1.0; n],
            model,
            opts,
            t: 0.0,
            hist: vec![(0.0, y.clone())],
            y,
            i_app: 0.0,
            h,
            stats: Stats::default(),
            q_dis: 0.0,
            lu_alpha: 0.0,
            lu_w: 0.0,
            lu_valid: false,
            jac_valid: false,
            atol_n,
            diff_idx,
        }
    }

    pub fn sample(&self) -> Sample {
        let m = &self.model;
        let (cmin, cmax) = m.ce_range(&self.y);
        Sample {
            t: self.t,
            v: m.terminal_voltage(&self.y, self.i_app),
            i: self.i_app,
            soc: m.soc(&self.y),
            q_dis: self.q_dis,
            sto_neg: m.avg_sto(&self.y, 0),
            sto_pos: m.avg_sto(&self.y, 1),
            ce_min: cmin,
            ce_max: cmax,
            li_solid: m.li_solid(&self.y),
            li_elec: m.li_electrolyte(&self.y),
        }
    }

    /// Drop the BDF history (after a discontinuity in the forcing).
    pub fn restart(&mut self) {
        self.hist.truncate(1);
        self.hist[0] = (self.t, self.y.clone());
        self.h = self.opts.h_init;
    }

    fn constraint(&self, y: &[f64], i: f64, ctrl: &Control) -> (f64, Option<(usize, f64)>, f64) {
        let v = self.model.terminal_voltage(y, i);
        let k = self.model.i_phis_last;
        match *ctrl {
            Control::Current(i0) => (i - i0, None, 1.0),
            Control::Voltage(v0) => (v - v0, Some((k, 1.0)), -self.model.r_cc),
            Control::Power(p0) => (v * i - p0, Some((k, i)), v - i * self.model.r_cc),
        }
    }

    fn compute_jacobian(&mut self, y: &[f64], i: f64) {
        self.jf = self.model.spatial_jacobian(y, i);
        self.stats.jac_evals += 1;
        self.jac_valid = true;
        self.lu_valid = false;
    }

    fn ensure_lu(&mut self, tt: &TimeTerm) -> Result<(), ()> {
        let ok = self.lu_valid
            && tt.w == self.lu_w
            && (tt.alpha - self.lu_alpha).abs() <= 0.3 * self.lu_alpha;
        if ok {
            return Ok(());
        }
        let m = &self.model;
        let n = m.n;
        self.lu.zero();
        for i in 0..n {
            let lo = i.saturating_sub(m.kl);
            let hi = (i + m.ku).min(n - 1);
            for j in lo..=hi {
                let mut v = self.jf.get(i, j);
                if m.is_diff[i] {
                    v = -tt.w * v;
                    if i == j {
                        v += tt.alpha;
                    }
                }
                if v != 0.0 {
                    self.lu.set(i, j, v);
                }
            }
        }
        self.row_scale = self.lu.equilibrate_rows();
        self.stats.factorizations += 1;
        self.lu_alpha = tt.alpha;
        self.lu_w = tt.w;
        match self.lu.factor() {
            Ok(()) => {
                self.lu_valid = true;
                Ok(())
            }
            Err(_) => {
                self.lu_valid = false;
                Err(())
            }
        }
    }

    /// Modified Newton on the bordered system [R(y, I); g(y, I)] = 0.
    fn newton_iter(&mut self, y: &mut [f64], i_app: &mut f64, tt: &TimeTerm, ctrl: &Control) -> Result<usize, ()> {
        let n = self.model.n;
        self.ensure_lu(tt)?;
        let mut f = vec![0.0; n];
        let mut prev = f64::INFINITY;
        if let Control::Current(i0) = *ctrl {
            *i_app = i0;
        }
        for it in 0..self.opts.max_newton {
            self.model.eval(y, *i_app, &mut f);
            let mut a = vec![0.0; n];
            for k in 0..n {
                let r = if self.model.is_diff[k] { tt.alpha * y[k] + tt.beta[k] - tt.w * f[k] } else { f[k] };
                a[k] = -r * self.row_scale[k];
            }
            self.lu.solve(&mut a);
            let mut di = 0.0;
            let mut dx = a;
            if !matches!(ctrl, Control::Current(_)) {
                let (g, gy, gi) = self.constraint(y, *i_app, ctrl);
                let (gk, gv) = gy.unwrap();
                let mut b = vec![0.0; n];
                for k in 0..n {
                    let c = if self.model.is_diff[k] { -tt.w * self.fi[k] } else { self.fi[k] };
                    b[k] = -c * self.row_scale[k];
                }
                self.lu.solve(&mut b);
                di = (-g - gv * dx[gk]) / (gv * b[gk] + gi);
                for k in 0..n {
                    dx[k] += b[k] * di;
                }
            }
            if dx.iter().any(|v| !v.is_finite()) || !di.is_finite() {
                return Err(());
            }
            // Keep concentrations positive.
            let mut lam: f64 = 1.0;
            for k in 0..n {
                let c = matches!(self.model.kind[k], crate::model::Kind::Cs | crate::model::Kind::Ce);
                if c && y[k] > 0.0 && y[k] + dx[k] < 0.05 * y[k] {
                    lam = lam.min(0.95 * y[k] / (-dx[k]));
                }
            }
            let mut s = 0.0;
            for k in 0..n {
                y[k] += lam * dx[k];
                let w = 1.0 / (self.opts.newton_rtol * y[k].abs() + self.atol_n[k]);
                s += (lam * dx[k] * w).powi(2);
            }
            *i_app += lam * di;
            self.stats.newton_iters += 1;
            let norm = (s / n as f64).sqrt();
            if norm < 1.0 && lam == 1.0 {
                return Ok(it + 1);
            }
            if it > 0 && norm > 0.95 * prev && norm > 1.0 {
                return Err(());
            }
            prev = norm;
        }
        Err(())
    }

    fn newton(&mut self, y: &mut Vec<f64>, i_app: &mut f64, tt: &TimeTerm, ctrl: &Control) -> Result<usize, ()> {
        let mut fresh = false;
        for _ in 0..2 {
            if !self.jac_valid {
                self.compute_jacobian(y, *i_app);
                fresh = true;
            }
            let (y0, i0) = (y.clone(), *i_app);
            match self.newton_iter(y, i_app, tt, ctrl) {
                Ok(it) => {
                    if it > 5 {
                        self.jac_valid = false;
                    }
                    return Ok(it);
                }
                Err(()) => {
                    *y = y0;
                    *i_app = i0;
                    self.jac_valid = false;
                    self.lu_valid = false;
                    if fresh {
                        break;
                    }
                }
            }
        }
        self.stats.newton_failures += 1;
        Err(())
    }

    /// Consistent initialisation: differential unknowns frozen, algebraic unknowns and I solved.
    pub fn initialize(&mut self, ctrl: &Control) -> Result<(), SimError> {
        let tt = TimeTerm { alpha: 1.0, beta: self.y.iter().map(|v| -v).collect(), w: 0.0 };
        let mut y = self.y.clone();
        let mut i = self.i_app;
        self.jac_valid = false;
        self.lu_valid = false;
        // Continuation in current: ramp from the present current to the target in stages so the
        // Butler-Volmer nonlinearity is never hit with a large jump from the rest guess.
        let target = match *ctrl {
            Control::Current(i0) => Some(i0),
            _ => None,
        };
        if let Some(i0) = target {
            let start = self.i_app;
            let (mut s, mut ds) = (0.0_f64, 1.0_f64);
            while s < 1.0 {
                let s_try = (s + ds).min(1.0);
                let stage = Control::Current(start + s_try * (i0 - start));
                let (y_save, i_save) = (y.clone(), i);
                if self.newton(&mut y, &mut i, &tt, &stage).is_ok() {
                    s = s_try;
                    ds = (ds * 2.0).min(1.0);
                } else {
                    y = y_save;
                    i = i_save;
                    ds *= 0.5;
                    if ds < 1.0 / 256.0 {
                        return Err(SimError::InitFailed);
                    }
                }
            }
        } else {
            self.newton(&mut y, &mut i, &tt, ctrl).map_err(|_| SimError::InitFailed)?;
        }
        self.y = y;
        self.i_app = i;
        self.lu_valid = false;
        self.restart();
        Ok(())
    }

    /// Advance by one accepted step of at most `dt_limit` seconds. Returns the step taken.
    pub fn step(&mut self, ctrl: &Control, dt_limit: f64) -> Result<f64, SimError> {
        let n = self.model.n;
        let fixed = self.opts.fixed_step;
        let mut h = match fixed {
            Some(hf) => hf,
            None => self.h.clamp(self.opts.h_min, self.opts.h_max),
        };
        loop {
            let mut h_eff = h.min(dt_limit);
            if fixed.is_none() {
                if dt_limit <= 1.1 * h {
                    h_eff = dt_limit;
                } else if dt_limit < 2.0 * h {
                    h_eff = 0.5 * dt_limit;
                }
            }
            let tn = self.t + h_eff;
            let nh = self.hist.len();
            let need = if fixed.is_some() { 2 } else { 3 };
            let use2 = self.opts.max_order >= 2 && nh >= need;
            let npts = if use2 { 3.min(nh) } else { 2.min(nh) };

            // Lagrange extrapolation predictor.
            let mut wts = vec![1.0; npts];
            for m in 0..npts {
                for q in 0..npts {
                    if q != m {
                        wts[m] *= (tn - self.hist[q].0) / (self.hist[m].0 - self.hist[q].0);
                    }
                }
            }
            let mut y_pred = vec![0.0; n];
            for m in 0..npts {
                for k in 0..n {
                    y_pred[k] += wts[m] * self.hist[m].1[k];
                }
            }

            let tt = if use2 {
                let h1 = self.hist[0].0 - self.hist[1].0;
                let om = h_eff / h1;
                let beta = (0..n)
                    .map(|k| {
                        (-(1.0 + om) * self.hist[0].1[k] + om * om / (1.0 + om) * self.hist[1].1[k]) / h_eff
                    })
                    .collect();
                TimeTerm { alpha: (1.0 + 2.0 * om) / ((1.0 + om) * h_eff), beta, w: 1.0 }
            } else {
                TimeTerm { alpha: 1.0 / h_eff, beta: self.hist[0].1.iter().map(|v| -v / h_eff).collect(), w: 1.0 }
            };

            let mut y_new = y_pred.clone();
            let mut i_new = self.i_app;
            if self.newton(&mut y_new, &mut i_new, &tt, ctrl).is_err() {
                if fixed.is_some() || h_eff * 0.25 < self.opts.h_min {
                    return Err(SimError::StepTooSmall { t: self.t, h: h_eff });
                }
                h = h_eff * 0.25;
                continue;
            }

            // Local error estimate (differential unknowns only).
            let (order, c_est) = if use2 {
                (2, Some(0.25))
            } else if nh >= 2 {
                let hp = self.hist[0].0 - self.hist[1].0;
                (1, Some(h_eff / (h_eff + hp)))
            } else {
                (1, None)
            };
            let mut err = 0.0;
            if let (Some(c), None) = (c_est, fixed) {
                let mut s = 0.0;
                for &k in &self.diff_idx {
                    let sc = self.opts.rtol * y_new[k].abs().max(self.hist[0].1[k].abs()) + self.opts.atol;
                    s += (c * (y_new[k] - y_pred[k]) / sc).powi(2);
                }
                err = (s / self.diff_idx.len() as f64).sqrt();
            }
            let expo = -1.0 / (order as f64 + 1.0);
            if err > 1.0 {
                self.stats.rejected += 1;
                h = h_eff * (0.9 * err.powf(expo)).clamp(0.2, 0.9);
                if h < self.opts.h_min {
                    return Err(SimError::StepTooSmall { t: self.t, h });
                }
                continue;
            }

            // Accept.
            let fac = if err > 0.0 { (0.9 * err.powf(expo)).clamp(0.2, 2.0) } else { 2.0 };
            self.q_dis += 0.5 * (self.i_app + i_new) * h_eff;
            self.t = tn;
            self.y = y_new;
            self.i_app = i_new;
            self.hist.insert(0, (tn, self.y.clone()));
            self.hist.truncate(3);
            self.stats.steps += 1;
            if fixed.is_none() {
                let grown = h_eff * fac;
                self.h = if h_eff < h && fac >= 1.0 { h.max(grown.min(h)) } else { grown };
                if c_est.is_none() {
                    self.h = self.h.min(10.0 * h_eff);
                }
            }
            return Ok(h_eff);
        }
    }

    /// Run one protocol segment, appending samples every `sample_dt` seconds.
    pub fn run_segment(&mut self, seg: &Segment, sample_dt: f64, out: &mut Vec<Sample>) -> Result<Termination, SimError> {
        self.initialize(&seg.control)?;
        let t_start = self.t;
        let t_end = t_start + seg.t_max;
        let mut prev = self.sample();
        out.push(prev.clone());
        let mut k = 1.0;
        loop {
            let t_next = (t_start + k * sample_dt).min(t_end);
            let rem = t_next - self.t;
            if rem > 1e-12 {
                self.step(&seg.control, rem)?;
            }
            let s = self.sample();
            let cut = |th: f64| Sample::lerp(&prev, &s, th);
            if s.ce_min < DEPLETION_CE {
                out.push(s);
                return Ok(Termination::ElectrolyteDepleted);
            }
            if let Some(vmin) = seg.v_min {
                if s.v < vmin {
                    let th = ((prev.v - vmin) / (prev.v - s.v)).clamp(0.0, 1.0);
                    out.push(cut(th));
                    return Ok(Termination::VoltageMin);
                }
            }
            if let Some(vmax) = seg.v_max {
                if s.v > vmax {
                    let th = ((vmax - prev.v) / (s.v - prev.v)).clamp(0.0, 1.0);
                    out.push(cut(th));
                    return Ok(Termination::VoltageMax);
                }
            }
            if let Some(imin) = seg.i_abs_min {
                if s.i.abs() < imin {
                    out.push(s);
                    return Ok(Termination::CurrentCutoff);
                }
            }
            if self.t >= t_next - 1e-9 * t_next.abs().max(1.0) {
                if t_next >= t_end - 1e-9 * t_end.abs().max(1.0) {
                    out.push(s);
                    return Ok(Termination::Time);
                }
                out.push(s.clone());
                k += 1.0;
            }
            prev = s;
        }
    }
}
