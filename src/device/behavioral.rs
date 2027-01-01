use crate::device::{Device, TimeStep};
use crate::error::SimError;
use crate::expression::{Expression, Scratch};
use crate::mna::MnaSystem;
use crate::mode::*;
use crate::state::StateVectors;

/// Where a behavioral source reads an input of its expression.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Input {
    /// A node voltage or a branch current, by equation number.
    Equation(usize),
    Time,
}

/// Behavioral source (B element), a port of ngspice asrc/asrcload.c.
///
/// `V=expression` or `I=expression`, linearized at the previous iterate.
#[derive(Debug)]
pub struct BehavioralSource {
    name: String,
    pos_node: usize,
    neg_node: usize,
    /// Branch equation of a voltage source, None for a current source.
    branch_eq: Option<usize>,
    expression: Expression,
    inputs: Vec<Input>,
    values: Vec<f64>,
    gradient: Vec<f64>,
    scratch: Scratch,
    time: f64,
}

impl BehavioralSource {
    /// `inputs` says where to read each of `expression.reads`.
    pub fn new(
        name: impl Into<String>,
        pos_node: usize,
        neg_node: usize,
        branch_eq: Option<usize>,
        expression: Expression,
        inputs: Vec<Input>,
    ) -> Self {
        let count = inputs.len();
        Self {
            name: name.into(), pos_node, neg_node, branch_eq, expression, inputs,
            values: vec![0.0; count], gradient: vec![0.0; count], scratch: Scratch::default(), time: 0.0,
        }
    }

    /// Stamp the source and its derivatives, scaled by `factor`.
    fn stamp(&self, mna: &mut MnaSystem, factor: f64) {
        let (p, n) = (self.pos_node, self.neg_node);
        if let Some(b) = self.branch_eq {
            mna.stamp(p, b, 1.0);
            mna.stamp(n, b, -1.0);
            mna.stamp(b, n, -1.0);
            mna.stamp(b, p, 1.0);
        }
        for (input, slope) in self.inputs.iter().zip(&self.gradient) {
            let Input::Equation(eq) = *input else { continue };
            match self.branch_eq {
                Some(b) => mna.stamp(b, eq, -slope * factor),
                None => {
                    mna.stamp(p, eq, slope * factor);
                    mna.stamp(n, eq, -slope * factor);
                }
            }
        }
    }
}

impl Device for BehavioralSource {
    fn as_any(&self) -> &dyn std::any::Any { self }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any { self }
    fn name(&self) -> &str { &self.name }

    fn set_time_step(&mut self, step: &TimeStep) {
        self.time = step.time;
    }

    fn setup_matrix(&mut self, mna: &mut MnaSystem) {
        let (p, n) = (self.pos_node, self.neg_node);
        if let Some(b) = self.branch_eq {
            mna.make_element(p, b);
            mna.make_element(n, b);
            mna.make_element(b, n);
            mna.make_element(b, p);
        }
        for input in &self.inputs {
            let Input::Equation(eq) = *input else { continue };
            match self.branch_eq {
                Some(b) => { mna.make_element(b, eq); }
                None => {
                    mna.make_element(p, eq);
                    mna.make_element(n, eq);
                }
            }
        }
    }

    fn load(
        &mut self,
        mna: &mut MnaSystem,
        _states: &mut StateVectors,
        mode: Mode,
        src_fact: f64,
        _gmin: f64,
        _noncon: &mut bool,
    ) -> Result<(), SimError> {
        let factor = if mode.is(MODETRANOP) { src_fact } else { 1.0 };
        for (value, input) in self.values.iter_mut().zip(&self.inputs) {
            *value = match *input {
                Input::Equation(eq) => mna.rhs_old_val(eq),
                Input::Time => self.time,
            };
        }
        let mut rhs = self.expression.evaluate(&self.values, &mut self.gradient, &mut self.scratch);
        if !rhs.is_finite() || self.gradient.iter().any(|g| !g.is_finite()) {
            return Err(SimError::Other(format!("{}: no finite value at {:?}", self.name, self.values)));
        }
        for ((value, slope), input) in self.values.iter().zip(&self.gradient).zip(&self.inputs) {
            if *input != Input::Time {
                rhs -= value * slope;
            }
        }
        self.stamp(mna, factor);
        match self.branch_eq {
            Some(b) => mna.stamp_rhs(b, factor * rhs),
            None => {
                mna.stamp_rhs(self.pos_node, -factor * rhs);
                mna.stamp_rhs(self.neg_node, factor * rhs);
            }
        }
        Ok(())
    }

    /// The derivatives are those of the last load, at the operating point.
    fn ac_load(&mut self, mna: &mut MnaSystem, _states: &StateVectors, _omega: f64) -> Result<(), SimError> {
        self.stamp(mna, 1.0);
        Ok(())
    }

    fn pz_load(&mut self, mna: &mut MnaSystem, _s_re: f64, _s_im: f64) -> Result<(), SimError> {
        self.stamp(mna, 1.0);
        Ok(())
    }
}
