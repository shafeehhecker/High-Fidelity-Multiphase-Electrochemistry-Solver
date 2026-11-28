//! HFMES: High-Fidelity Multiphase-Electrochemistry Solver.
//!
//! A fully coupled, implicit Doyle-Fuller-Newman (pseudo-2D) Li-ion cell solver:
//! solid particles, electrolyte and electrode matrix are discretised with conservative finite
//! volumes and advanced together with variable-step BDF1/BDF2 and a bordered Newton iteration
//! that supports constant-current, constant-voltage and constant-power control.

pub mod linalg;
pub mod model;
pub mod params;
pub mod sim;

pub use model::Model;
pub use params::{CellParams, Discretization};
pub use sim::{Control, Options, Sample, Segment, SimError, Simulation, Termination, DEPLETION_CE};
