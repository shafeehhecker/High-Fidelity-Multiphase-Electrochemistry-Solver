//! Physical parameters for a pseudo-two-dimensional (Doyle-Fuller-Newman) lithium-ion cell.
//!
//! The default set is Chen2020-style (LG M50: graphite negative / NMC811 positive).
//! Values are representative and are meant to be checked against your own data before
//! quantitative use.

pub const FARADAY: f64 = 96485.33212;
pub const GAS_CONSTANT: f64 = 8.314462618;

/// Scalar function of one variable (OCP vs. stoichiometry, transport vs. concentration).
pub type Fn1 = fn(f64) -> f64;

#[derive(Clone, Debug)]
pub struct ElectrodeParams {
    /// Electrode thickness [m].
    pub thickness: f64,
    /// Active-material particle radius [m].
    pub particle_radius: f64,
    /// Active-material volume fraction (solid phase) [-].
    pub eps_active: f64,
    /// Electrolyte (pore) volume fraction [-].
    pub eps_electrolyte: f64,
    /// Bruggeman exponent for tortuosity corrections [-].
    pub bruggeman: f64,
    /// Intrinsic solid-phase conductivity [S/m].
    pub sigma: f64,
    /// Solid-phase Li diffusivity [m^2/s].
    pub d_solid: f64,
    /// Maximum Li concentration in the solid [mol/m^3].
    pub c_max: f64,
    /// Reaction rate constant [A m^-2 (m^3/mol)^1.5]; j0 = k sqrt(c_e c_s (c_max - c_s)).
    pub k_reaction: f64,
    /// Anodic charge-transfer coefficient (cathodic = 1 - alpha).
    pub alpha: f64,
    /// Open-circuit potential vs. Li/Li+ as a function of stoichiometry [V].
    pub ocp: Fn1,
    /// Stoichiometry at 100 % SOC.
    pub sto_full: f64,
    /// Stoichiometry at 0 % SOC.
    pub sto_empty: f64,
}

#[derive(Clone, Debug)]
pub struct SeparatorParams {
    pub thickness: f64,
    pub eps_electrolyte: f64,
    pub bruggeman: f64,
}

#[derive(Clone, Debug)]
pub struct ElectrolyteParams {
    /// Initial salt concentration [mol/m^3].
    pub c0: f64,
    /// Cation transference number [-].
    pub t_plus: f64,
    /// Thermodynamic factor (1 + dln f / dln c) [-], taken as constant.
    pub thermo_factor: f64,
    /// Bulk diffusivity D_e(c) [m^2/s], c in mol/m^3.
    pub diffusivity: Fn1,
    /// Bulk ionic conductivity kappa(c) [S/m], c in mol/m^3.
    pub conductivity: Fn1,
}

#[derive(Clone, Debug)]
pub struct CellParams {
    pub neg: ElectrodeParams,
    pub sep: SeparatorParams,
    pub pos: ElectrodeParams,
    pub electrolyte: ElectrolyteParams,
    /// Cell temperature [K] (isothermal model).
    pub temperature: f64,
}

/// Mesh resolution.
#[derive(Clone, Copy, Debug)]
pub struct Discretization {
    pub nx_neg: usize,
    pub nx_sep: usize,
    pub nx_pos: usize,
    pub nr_neg: usize,
    pub nr_pos: usize,
}

impl Default for Discretization {
    fn default() -> Self {
        Self { nx_neg: 24, nx_sep: 8, nx_pos: 24, nr_neg: 20, nr_pos: 20 }
    }
}

// ---------------------------------------------------------------------------
// Open-circuit potentials and electrolyte transport (Chen et al., JES 167, 2020)
// ---------------------------------------------------------------------------

pub fn ocp_graphite_chen2020(sto: f64) -> f64 {
    1.9793 * (-39.3631 * sto).exp() + 0.2482
        - 0.0909 * (29.8538 * (sto - 0.1234)).tanh()
        - 0.04478 * (14.9159 * (sto - 0.2769)).tanh()
        - 0.0205 * (30.4444 * (sto - 0.6103)).tanh()
}

pub fn ocp_nmc811_chen2020(sto: f64) -> f64 {
    -0.8090 * sto + 4.4875
        - 0.0428 * (18.5138 * (sto - 0.5542)).tanh()
        - 17.7326 * (15.7810 * (sto - 0.3117)).tanh()
        + 17.5842 * (15.9308 * (sto - 0.3120)).tanh()
}

pub fn electrolyte_diffusivity_chen2020(c: f64) -> f64 {
    let x = c / 1000.0;
    8.794e-11 * x * x - 3.972e-10 * x + 4.862e-10
}

pub fn electrolyte_conductivity_chen2020(c: f64) -> f64 {
    let x = (c / 1000.0).max(0.0);
    0.1297 * x.powi(3) - 2.51 * x.powf(1.5) + 3.329 * x
}

impl CellParams {
    pub fn chen2020() -> Self {
        let neg = ElectrodeParams {
            thickness: 85.2e-6,
            particle_radius: 5.86e-6,
            eps_active: 0.75,
            eps_electrolyte: 0.25,
            bruggeman: 1.5,
            sigma: 215.0,
            d_solid: 3.3e-14,
            c_max: 33133.0,
            k_reaction: 6.48e-7,
            alpha: 0.5,
            ocp: ocp_graphite_chen2020,
            sto_full: 0.9014,
            sto_empty: 0.0279,
        };
        let pos = ElectrodeParams {
            thickness: 75.6e-6,
            particle_radius: 5.22e-6,
            eps_active: 0.665,
            eps_electrolyte: 0.335,
            bruggeman: 1.5,
            sigma: 0.18,
            d_solid: 4.0e-15,
            c_max: 63104.0,
            k_reaction: 3.42e-6,
            alpha: 0.5,
            ocp: ocp_nmc811_chen2020,
            sto_full: 0.2700,
            sto_empty: 0.9084,
        };
        Self {
            neg,
            sep: SeparatorParams { thickness: 12.0e-6, eps_electrolyte: 0.47, bruggeman: 1.5 },
            pos,
            electrolyte: ElectrolyteParams {
                c0: 1000.0,
                t_plus: 0.2594,
                thermo_factor: 1.0,
                diffusivity: electrolyte_diffusivity_chen2020,
                conductivity: electrolyte_conductivity_chen2020,
            },
            temperature: 298.15,
        }
    }

    /// Stoichiometries (negative, positive) at a given state of charge in [0, 1].
    pub fn sto_at_soc(&self, soc: f64) -> (f64, f64) {
        let n = self.neg.sto_empty + soc * (self.neg.sto_full - self.neg.sto_empty);
        let p = self.pos.sto_empty + soc * (self.pos.sto_full - self.pos.sto_empty);
        (n, p)
    }

    /// Usable areal capacity [C/m^2], limited by the smaller electrode window.
    pub fn nominal_capacity(&self) -> f64 {
        let q = |e: &ElectrodeParams| {
            FARADAY * e.eps_active * e.thickness * e.c_max * (e.sto_full - e.sto_empty).abs()
        };
        q(&self.neg).min(q(&self.pos))
    }

    /// Current density corresponding to 1C [A/m^2].
    pub fn one_c_current(&self) -> f64 {
        self.nominal_capacity() / 3600.0
    }
}
