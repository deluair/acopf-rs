//! AC networks in per unit, with radians for all angles.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Kind {
    Slack,
    Pv,
    Pq,
}
#[derive(Debug, Clone)]
pub struct Bus {
    pub id: usize,
    pub kind: Kind,
    pub pd: f64,
    pub qd: f64,
    pub gs: f64,
    pub bs: f64,
    pub vm: f64,
    pub va: f64,
    pub vmin: f64,
    pub vmax: f64,
}
#[derive(Debug, Clone)]
pub struct Gen {
    pub bus: usize,
    pub p: f64,
    pub q: f64,
    pub pmin: f64,
    pub pmax: f64,
    pub qmin: f64,
    pub qmax: f64,
    pub c2: f64,
    pub c1: f64,
    pub c0: f64,
}
#[derive(Debug, Clone)]
pub struct Branch {
    pub f: usize,
    pub t: usize,
    pub r: f64,
    pub x: f64,
    pub b: f64,
    pub tap: f64,
    pub shift: f64,
    pub rate: f64,
    pub amin: f64,
    pub amax: f64,
}
#[derive(Debug, Clone)]
pub struct Case {
    pub base: f64,
    pub buses: Vec<Bus>,
    pub gens: Vec<Gen>,
    pub branches: Vec<Branch>,
}
#[derive(Debug, Clone)]
pub struct Solution {
    pub vm: Vec<f64>,
    pub va: Vec<f64>,
    pub pg: Vec<f64>,
    pub qg: Vec<f64>,
    pub cost: f64,
    pub lmp_p: Vec<f64>,
    pub lmp_q: Vec<f64>,
    pub iterations: usize,
}
mod lu;
mod network;
use lu::Lu;
mod opf;
pub use opf::{opf, Coordinates};
mod pf;
pub use pf::{power_flow, power_flow_with_taps, Method, Network, Oltc, ProfileFlow};
mod conic;
pub use conic::{relax, Relaxation};

mod profile;
pub use profile::Profile;

impl Solution {
    fn checked(self) -> Result<Self, String> {
        if !self.cost.is_finite()
            || self.vm.iter().any(|v| *v <= 0.)
            || [
                &self.vm,
                &self.va,
                &self.pg,
                &self.qg,
                &self.lmp_p,
                &self.lmp_q,
            ]
            .iter()
            .any(|xs| xs.iter().any(|v| !v.is_finite()))
        {
            return Err("invalid voltage or nonfinite solver output".into());
        }
        Ok(self)
    }
}
