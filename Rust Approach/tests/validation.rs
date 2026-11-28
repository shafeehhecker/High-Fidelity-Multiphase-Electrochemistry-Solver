use hfmes::*;

fn small() -> Discretization {
    Discretization { nx_neg: 6, nx_sep: 3, nx_pos: 6, nr_neg: 8, nr_pos: 8 }
}

fn sim(disc: Discretization, soc: f64) -> Simulation {
    Simulation::new(CellParams::chen2020(), disc, Options::default(), soc)
}

#[test]
fn banded_jacobian_matches_dense_fd() {
    let m = Model::new(CellParams::chen2020(), small());
    let mut y = m.initial_state(0.7);
    // Perturb away from the symmetric rest state so every coupling is active.
    for (k, v) in y.iter_mut().enumerate() {
        let s = ((k * 2654435761usize) % 1000) as f64 / 1000.0 - 0.5;
        let scale = if m.is_diff[k] { 0.01 * v.abs() } else { 0.01 };
        *v += s * scale;
    }
    let i_app = 3.0;
    let jb = m.spatial_jacobian(&y, i_app);
    let n = m.n;
    let (mut fp, mut fm) = (vec![0.0; n], vec![0.0; n]);
    let mut worst = 0.0_f64;
    let mut max_out_band = 0.0_f64;
    for j in 0..n {
        let h = 1e-6 * (y[j].abs() + 0.1);
        let (mut yp, mut ym) = (y.clone(), y.clone());
        yp[j] += h;
        ym[j] -= h;
        m.eval(&yp, i_app, &mut fp);
        m.eval(&ym, i_app, &mut fm);
        for i in 0..n {
            let d = (fp[i] - fm[i]) / (2.0 * h);
            if j > i + m.ku || i > j + m.kl {
                max_out_band = max_out_band.max(d.abs());
            } else {
                let e = (jb.get(i, j) - d).abs() / (d.abs() + 1e-3 * (fp[i].abs() + 1.0) / h.max(1e-12) * 1e-9 + 1e-6);
                worst = worst.max(e);
            }
        }
    }
    assert_eq!(max_out_band, 0.0, "structural coupling outside declared band");
    assert!(worst < 1e-3, "banded FD Jacobian deviates from dense central FD: {worst}");
}

#[test]
fn rest_is_a_steady_state() {
    let mut s = sim(small(), 0.8);
    let mut out = vec![];
    let seg = Segment::new(Control::Current(0.0), 600.0);
    s.run_segment(&seg, 100.0, &mut out).unwrap();
    let (a, b) = (&out[0], out.last().unwrap());
    assert!((a.v - b.v).abs() < 1e-7, "voltage drifted {} -> {}", a.v, b.v);
    assert!((a.sto_neg - b.sto_neg).abs() < 1e-10);
    assert!((b.ce_max - b.ce_min) < 1e-5);
    // Open-circuit voltage equals U_p - U_n at the initial stoichiometries.
    let p = CellParams::chen2020();
    let (sn, sp) = p.sto_at_soc(0.8);
    let ocv = (p.pos.ocp)(sp) - (p.neg.ocp)(sn);
    assert!((a.v - ocv).abs() < 1e-6, "OCV {} vs {}", a.v, ocv);
}

#[test]
fn lithium_and_salt_conserved_during_discharge() {
    let mut s = sim(small(), 1.0);
    let i1c = s.model.p.one_c_current();
    let mut out = vec![];
    let seg = Segment::new(Control::Current(2.0 * i1c), 900.0);
    s.run_segment(&seg, 60.0, &mut out).unwrap();
    let (a, b) = (&out[0], out.last().unwrap());
    assert!(b.soc < a.soc - 0.2, "discharge did not progress");
    assert!(b.ce_max - b.ce_min > 10.0, "no electrolyte gradient developed");
    assert!(((b.li_solid - a.li_solid) / a.li_solid).abs() < 1e-8, "solid Li not conserved");
    assert!(((b.li_elec - a.li_elec) / a.li_elec).abs() < 1e-8, "electrolyte salt not conserved");
    // Charge removed equals F * change in negative-electrode Li.
    let m = &s.model;
    let dli = (a.sto_neg - b.sto_neg) * m.p.neg.c_max * m.p.neg.eps_active * m.p.neg.thickness;
    let q = hfmes::params::FARADAY * dli;
    assert!(((q - b.q_dis) / b.q_dis).abs() < 1e-6, "coulomb count {q} vs {}", b.q_dis);
}

#[test]
fn low_rate_capacity_matches_electrode_window() {
    let mut s = sim(Discretization::default(), 1.0);
    let i1c = s.model.p.one_c_current();
    let mut out = vec![];
    let mut seg = Segment::new(Control::Current(i1c / 20.0), 1e6);
    seg.v_min = Some(2.5);
    let term = s.run_segment(&seg, 600.0, &mut out).unwrap();
    assert_eq!(term, Termination::VoltageMin);
    let q = out.last().unwrap().q_dis;
    let nominal = s.model.p.nominal_capacity();
    let ratio = q / nominal;
    eprintln!("C/20 capacity ratio {ratio:.4}");
    assert!(ratio > 0.9 && ratio < 1.1, "capacity ratio {ratio}");
}

#[test]
fn second_order_in_time() {
    let run = |h: f64| {
        let opts = Options { fixed_step: Some(h), ..Options::default() };
        let mut s = Simulation::new(CellParams::chen2020(), small(), opts, 0.9);
        let i1c = s.model.p.one_c_current();
        s.initialize(&Control::Current(2.0 * i1c)).unwrap();
        let ctrl = Control::Current(2.0 * i1c);
        for _ in 0..(120.0 / h).round() as usize {
            s.step(&ctrl, h).unwrap();
        }
        (s.model.terminal_voltage(&s.y, s.i_app), s.model.avg_sto(&s.y, 1))
    };
    let (v1, _) = run(6.0);
    let (v2, _) = run(3.0);
    let (v3, _) = run(1.5);
    let (v4, _) = run(0.75);
    let r = (v1 - v2).abs().max(1e-14) / (v2 - v3).abs().max(1e-14);
    let r2 = (v2 - v3).abs().max(1e-14) / (v3 - v4).abs().max(1e-14);
    eprintln!("time-convergence ratios {r:.2} {r2:.2}");
    assert!(r2 > 3.5 && r2 < 9.0, "observed convergence ratio {r2} (>= 2nd order expected, ratio >= ~4)");
}

#[test]
fn cccv_hits_target_voltage_and_current_decays() {
    let mut s = sim(small(), 0.3);
    let i1c = s.model.p.one_c_current();
    let mut out = vec![];
    let mut cc = Segment::new(Control::Current(-i1c), 1e5);
    cc.v_max = Some(4.1);
    assert_eq!(s.run_segment(&cc, 60.0, &mut out).unwrap(), Termination::VoltageMax);
    let mut cv = Segment::new(Control::Voltage(4.1), 12000.0);
    cv.i_abs_min = Some(0.05 * i1c);
    let term = s.run_segment(&cv, 60.0, &mut out).unwrap();
    assert_eq!(term, Termination::CurrentCutoff);
    let tail: Vec<&Sample> = out.iter().rev().take(4).collect();
    for smp in &tail {
        assert!((smp.v - 4.1).abs() < 1e-6, "CV voltage {}", smp.v);
    }
    assert!(tail[0].i.abs() < tail[3].i.abs(), "current should decay during CV");
}

#[test]
fn discharge_then_charge_returns_to_initial_state_of_charge() {
    let mut s = sim(small(), 0.9);
    let i1c = s.model.p.one_c_current();
    let mut out = vec![];
    s.run_segment(&Segment::new(Control::Current(i1c), 600.0), 60.0, &mut out).unwrap();
    s.run_segment(&Segment::new(Control::Current(-i1c), 600.0), 60.0, &mut out).unwrap();
    let (a, b) = (&out[0], out.last().unwrap());
    assert!((a.soc - b.soc).abs() < 1e-6, "{} vs {}", a.soc, b.soc);
    assert!(b.q_dis.abs() < 1e-3 * i1c * 600.0);
}

#[test]
fn electrolyte_depletion_is_reported_not_hidden() {
    let mut s = sim(Discretization::default(), 1.0);
    let i1c = s.model.p.one_c_current();
    let mut out = vec![];
    let mut seg = Segment::new(Control::Current(3.0 * i1c), 1e4);
    seg.v_min = Some(2.5);
    let term = s.run_segment(&seg, 30.0, &mut out).unwrap();
    assert_eq!(term, Termination::ElectrolyteDepleted);
    assert!(out.iter().take(out.len() - 1).all(|x| x.ce_min >= 5.0));
}
