use crate::device::{Device, TimeStep};
use crate::error::SimError;
use crate::mna::MnaSystem;
use crate::mode::*;
use crate::state::StateVectors;

/// Parameters of `.model ... SW`, with the defaults of ngspice swsetup.c.
#[derive(Debug, Clone)]
pub struct SwitchModel {
    pub threshold: f64,
    pub hysteresis: f64,
    pub on_conductance: f64,
    pub off_conductance: f64,
}

impl Default for SwitchModel {
    fn default() -> Self {
        // swdefs.h: SW_ON_CONDUCTANCE 1.0, SW_OFF_CONDUCTANCE ckt->CKTgmin
        Self { threshold: 0.0, hysteresis: 0.0, on_conductance: 1.0, off_conductance: 1e-12 }
    }
}

// swload.c: switch states. HYST_* hold while the control is inside the hysteresis band.
const REALLY_OFF: f64 = 0.0;
const REALLY_ON: f64 = 1.0;
const HYST_OFF: f64 = 2.0;
const HYST_ON: f64 = 3.0;

/// Voltage-controlled switch (S element), a port of ngspice sw/swload.c.
///
/// A conductance that jumps between two values when the control voltage leaves
/// threshold ± hysteresis. State layout: switch state, control voltage.
#[derive(Debug)]
pub struct Switch {
    name: String,
    pos_node: usize,
    neg_node: usize,
    cont_pos: usize,
    cont_neg: usize,
    model: SwitchModel,
    initially_on: bool,
    state_offset: usize,
    conductance: f64,
    delta: f64,
}

impl Switch {
    pub fn new(
        name: impl Into<String>,
        pos_node: usize,
        neg_node: usize,
        cont_pos: usize,
        cont_neg: usize,
        model: SwitchModel,
        initially_on: bool,
    ) -> Self {
        let conductance = if initially_on { model.on_conductance } else { model.off_conductance };
        Self {
            name: name.into(), pos_node, neg_node, cont_pos, cont_neg, model, initially_on,
            state_offset: 0, conductance, delta: 0.0,
        }
    }

    /// The state outside of the band, or None inside it.
    fn outside_band(&self, control: f64) -> Option<f64> {
        let half_width = self.model.hysteresis.abs();
        if control > self.model.threshold + half_width {
            Some(REALLY_ON)
        } else if control < self.model.threshold - half_width {
            Some(REALLY_OFF)
        } else {
            None
        }
    }

    fn stamp(&self, mna: &mut MnaSystem) {
        let (p, n, g) = (self.pos_node, self.neg_node, self.conductance);
        mna.stamp(p, p, g);
        mna.stamp(p, n, -g);
        mna.stamp(n, p, -g);
        mna.stamp(n, n, g);
    }
}

impl Device for Switch {
    fn as_any(&self) -> &dyn std::any::Any { self }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any { self }
    fn name(&self) -> &str { &self.name }

    fn setup(&mut self, states: &mut StateVectors) -> usize {
        self.state_offset = states.allocate(2);
        2
    }

    fn setup_matrix(&mut self, mna: &mut MnaSystem) {
        let (p, n) = (self.pos_node, self.neg_node);
        mna.make_element(p, p);
        mna.make_element(p, n);
        mna.make_element(n, p);
        mna.make_element(n, n);
    }

    fn set_time_step(&mut self, step: &TimeStep) {
        self.delta = step.delta;
    }

    fn load(
        &mut self,
        mna: &mut MnaSystem,
        states: &mut StateVectors,
        mode: Mode,
        _src_fact: f64,
        _gmin: f64,
        noncon: &mut bool,
    ) -> Result<(), SimError> {
        let slot = self.state_offset;
        let old = states.get(0, slot);
        let previous = states.get(1, slot);
        let control = mna.rhs_old_val(self.cont_pos) - mna.rhs_old_val(self.cont_neg);
        let positive_band = self.model.hysteresis > 0.0;

        let state = if mode.is(MODEINITFIX | MODEINITJCT) {
            match (self.initially_on, self.outside_band(control)) {
                (true, Some(REALLY_ON)) => REALLY_ON,
                (true, _) => HYST_ON,
                (false, Some(REALLY_OFF)) => REALLY_OFF,
                (false, _) => HYST_OFF,
            }
        } else if mode.is(MODEINITSMSIG) {
            previous
        } else if mode.is(MODEINITFLOAT) {
            let state = self.outside_band(control).unwrap_or_else(|| {
                if positive_band {
                    old
                } else if previous == REALLY_ON {
                    HYST_OFF
                } else if previous == REALLY_OFF {
                    HYST_ON
                } else {
                    previous
                }
            });
            if state != old {
                *noncon = true; // swload.c: ensure one more iteration
            }
            state
        } else {
            // MODEINITTRAN or MODEINITPRED
            self.outside_band(control).unwrap_or_else(|| {
                if positive_band || previous == HYST_ON || previous == HYST_OFF {
                    previous
                } else if previous == REALLY_ON {
                    REALLY_OFF
                } else {
                    REALLY_ON
                }
            })
        };
        states.set(0, slot, state);
        states.set(0, slot + 1, control);

        self.conductance = if state == REALLY_ON || state == HYST_ON {
            self.model.on_conductance
        } else {
            self.model.off_conductance
        };
        self.stamp(mna);
        Ok(())
    }

    /// Port of swtrunc.c: approach the threshold in steps, so the switching time is found.
    fn truncate(&self, states: &StateVectors) -> f64 {
        let control = states.get(0, self.state_offset + 1);
        let change = control - states.get(1, self.state_offset + 1);
        let largest = if states.get(0, self.state_offset) == REALLY_OFF {
            let edge = self.model.threshold + self.model.hysteresis;
            if control < edge && change > 0.0 { (edge - control) * 0.75 + 0.05 } else { return f64::INFINITY }
        } else {
            let edge = self.model.threshold - self.model.hysteresis;
            if control > edge && change < 0.0 { (edge - control) * 0.75 - 0.05 } else { return f64::INFINITY }
        };
        largest / change * self.delta
    }

    fn ac_load(&mut self, mna: &mut MnaSystem, _states: &StateVectors, _omega: f64) -> Result<(), SimError> {
        self.stamp(mna);
        Ok(())
    }

    fn pz_load(&mut self, mna: &mut MnaSystem, _s_re: f64, _s_im: f64) -> Result<(), SimError> {
        self.stamp(mna);
        Ok(())
    }
}
