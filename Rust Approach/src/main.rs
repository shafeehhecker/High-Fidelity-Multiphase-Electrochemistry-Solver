use hfmes::{CellParams, Control, Discretization, Options, Sample, Segment, Simulation, Termination};
use std::io::Write;
use std::time::Instant;

fn usage() -> ! {
    eprintln!(
        "hfmes - High-Fidelity Multiphase-Electrochemistry Solver (DFN Li-ion cell)

USAGE: hfmes [options]
  --mode discharge|charge|cycle   protocol (default discharge)
  --c-rate X        C-rate magnitude (default 1.0)
  --soc X           initial state of charge in [0,1] (default: 1 for discharge/cycle, 0 for charge)
  --vmin X          discharge cut-off voltage [V] (default 2.5)
  --vmax X          charge cut-off / CV voltage [V] (default 4.2)
  --cv-cutoff X     CV termination current as C-rate (default 0.05)
  --rest X          rest duration in cycle mode [s] (default 600)
  --nx-neg N --nx-sep N --nx-pos N --nr N   mesh (default 24 8 24 20)
  --rtol X          time-integration relative tolerance (default 1e-5)
  --sample X        output interval [s] (default 30)
  --area X          cell area [m^2] used to scale outputs to A and Ah (default 1)
  --out FILE        write CSV time series (default: stdout)
  --profiles FILE   write final spatial profiles as CSV"
    );
    std::process::exit(2)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut mode = "discharge".to_string();
    let (mut crate_, mut soc, mut vmin, mut vmax, mut cv, mut rest) = (1.0, None, 2.5, 4.2, 0.05, 600.0);
    let mut disc = Discretization::default();
    let mut opts = Options::default();
    let (mut sample_dt, mut area) = (30.0, 1.0);
    let (mut out, mut prof): (Option<String>, Option<String>) = (None, None);
    let mut it = args.iter();
    while let Some(a) = it.next() {
        let mut val = || it.next().unwrap_or_else(|| usage()).clone();
        let num = |s: String| s.parse::<f64>().unwrap_or_else(|_| usage());
        match a.as_str() {
            "--mode" => mode = val(),
            "--c-rate" => crate_ = num(val()),
            "--soc" => soc = Some(num(val())),
            "--vmin" => vmin = num(val()),
            "--vmax" => vmax = num(val()),
            "--cv-cutoff" => cv = num(val()),
            "--rest" => rest = num(val()),
            "--nx-neg" => disc.nx_neg = num(val()) as usize,
            "--nx-sep" => disc.nx_sep = num(val()) as usize,
            "--nx-pos" => disc.nx_pos = num(val()) as usize,
            "--nr" => {
                let n = num(val()) as usize;
                disc.nr_neg = n;
                disc.nr_pos = n;
            }
            "--rtol" => opts.rtol = num(val()),
            "--sample" => sample_dt = num(val()),
            "--area" => area = num(val()),
            "--out" => out = Some(val()),
            "--profiles" => prof = Some(val()),
            _ => usage(),
        }
    }
    let soc0 = soc.unwrap_or(if mode == "charge" { 0.0 } else { 1.0 });
    let params = CellParams::chen2020();
    let i1c = params.one_c_current();
    let i = crate_ * i1c;
    let mut sim = Simulation::new(params, disc, opts, soc0);

    let mut segs: Vec<(&str, Segment)> = Vec::new();
    let discharge = || {
        let mut s = Segment::new(Control::Current(i), 1e7);
        s.v_min = Some(vmin);
        ("CC discharge", s)
    };
    let charge = |segs: &mut Vec<(&str, Segment)>| {
        let mut s = Segment::new(Control::Current(-i), 1e7);
        s.v_max = Some(vmax);
        segs.push(("CC charge", s));
        let mut s = Segment::new(Control::Voltage(vmax), 1e7);
        s.i_abs_min = Some(cv * i1c);
        segs.push(("CV hold", s));
    };
    match mode.as_str() {
        "discharge" => segs.push(discharge()),
        "charge" => charge(&mut segs),
        "cycle" => {
            segs.push(discharge());
            segs.push(("rest", Segment::new(Control::Current(0.0), rest)));
            charge(&mut segs);
        }
        _ => usage(),
    }

    let t0 = Instant::now();
    let mut data: Vec<Sample> = Vec::new();
    for (name, seg) in &segs {
        let n0 = data.len();
        match sim.run_segment(seg, sample_dt, &mut data) {
            Ok(term) => {
                let last = data.last().unwrap();
                eprintln!(
                    "{name:13} -> {term:?} at t = {:.1} s, V = {:.4} V, SOC = {:.4}, samples {}",
                    last.t,
                    last.v,
                    last.soc,
                    data.len() - n0
                );
                if term == Termination::Time && seg.t_max > 1e6 {
                    eprintln!("warning: segment did not terminate on a cut-off");
                }
            }
            Err(e) => {
                eprintln!("{name}: solver error: {e}");
                break;
            }
        }
    }
    let st = &sim.stats;
    eprintln!(
        "steps {} (rejected {}), Newton iters {}, Jacobians {}, factorisations {}, wall {:.2?}",
        st.steps,
        st.rejected,
        st.newton_iters,
        st.jac_evals,
        st.factorizations,
        t0.elapsed()
    );
    eprintln!("mesh: {} unknowns, bandwidth kl={} ku={}", sim.model.n, sim.model.kl, sim.model.ku);

    let mut w: Box<dyn Write> = match &out {
        Some(p) => Box::new(std::io::BufWriter::new(std::fs::File::create(p).expect("cannot create output"))),
        None => Box::new(std::io::stdout()),
    };
    writeln!(w, "t_s,voltage_V,current_A,soc,discharged_Ah,sto_neg,sto_pos,ce_min,ce_max,li_solid_mol,li_elec_mol").unwrap();
    for s in &data {
        writeln!(
            w,
            "{:.6},{:.6},{:.6e},{:.6},{:.6e},{:.6},{:.6},{:.4},{:.4},{:.8e},{:.8e}",
            s.t,
            s.v,
            s.i * area,
            s.soc,
            s.q_dis * area / 3600.0,
            s.sto_neg,
            s.sto_pos,
            s.ce_min,
            s.ce_max,
            s.li_solid * area,
            s.li_elec * area
        )
        .unwrap();
    }
    w.flush().unwrap();

    if let Some(p) = prof {
        let m = &sim.model;
        let mut f = std::io::BufWriter::new(std::fs::File::create(p).expect("cannot create profile file"));
        writeln!(f, "x_um,region,ce,phi_e,phi_s,j,surface_sto").unwrap();
        for nd in &m.nodes {
            let (ps, j, ss) = if nd.i_phis == usize::MAX {
                (f64::NAN, f64::NAN, f64::NAN)
            } else {
                (sim.y[nd.i_phis], sim.y[nd.i_j], m.surface_sto(&sim.y, nd))
            };
            writeln!(f, "{:.3},{:?},{:.4},{:.6},{:.6},{:.6e},{:.6}", nd.x * 1e6, nd.region, sim.y[nd.i_ce], sim.y[nd.i_phie], ps, j, ss)
                .unwrap();
        }
    }
}
