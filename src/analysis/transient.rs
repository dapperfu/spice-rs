use crate::analysis::dc::{dc_operating_point_tran, dc_operating_point_uic};
use crate::breakpoint::Breakpoints;
use crate::circuit::Circuit;
use crate::config::SimConfig;
use crate::device::TimeStep;
use crate::error::SimError;
use crate::integration::{ni_com_cof, smallest_truncation_step};
use crate::mode::*;
use crate::solver::{ni_iter, SimState};
use crate::waveform::Waveform;

/// Transient analysis result — time-series of node voltages.
#[derive(Debug)]
pub struct TransientResult {
    /// Time points (accepted steps).
    pub times: Vec<f64>,
    /// Node voltages at each time point. `values[t][eq]` = voltage at equation `eq`, time index `t`.
    pub values: Vec<Vec<f64>>,
    /// Per-step diagnostics: (delta, order, nr_iters)
    pub step_info: Vec<StepInfo>,
    /// Number of accepted steps.
    pub accepted: usize,
    /// Number of rejected steps.
    pub rejected: usize,
    /// Per-NR-iteration snapshots (only when SPICERS_PROFILE is set).
    pub nr_snapshots: Vec<NrSnapshot>,
}

/// Per-NR-iteration snapshot for divergence profiling.
#[derive(Debug, Clone)]
pub struct NrSnapshot {
    pub step: usize,
    pub iter: usize,
    pub time: f64,
    pub mode: u32,
    pub rhs_pre: Vec<f64>,  // rhs values BEFORE solve (device stamp output)
    pub values: Vec<f64>,   // rhs values AFTER solve (solver output)
    /// Pre-factor matrix elements as (row, col, value) triples in internal coords.
    /// Only populated for the first NR iteration when profiling is enabled.
    pub matrix_elements: Vec<f64>,
    /// Per-device conductances: Vec of (device_name, Vec of values).
    pub device_conds: Vec<(String, Vec<f64>)>,
    /// Per-device stored currents (cd, cbs, cbd for MOSFETs): Vec of (device_name, Vec of values).
    pub device_currents: Vec<(String, Vec<f64>)>,
    /// Per-device limited voltages: Vec of (device_name, Vec of values).
    pub device_volts: Vec<(String, Vec<f64>)>,
    /// noncon flag after device load.
    pub noncon: i32,
}

/// Per-step diagnostic data.
#[derive(Debug, Clone)]
pub struct StepInfo {
    pub delta: f64,
    pub order: usize,
    pub order_used: usize,  // order at start of NR (after breakpoint handling)
    pub nr_iters: usize,
}

/// Transient analysis — port of ngspice DCtran (dctran.c:139-1100).
///
/// Runs a time-domain simulation from t=0 to `final_time` with output every `step`.
pub fn transient(
    circuit: &mut Circuit,
    config: &SimConfig,
    step: f64,
    final_time: f64,
    max_step: Option<f64>,
    tran_max_iter: usize,
    uic: bool,
    ic_values: &[(String, f64)],
) -> Result<TransientResult, SimError> {
    let mut run = Transient::start(circuit, config, step, final_time, max_step, tran_max_iter, uic, ic_values)?;
    let mut result = TransientResult {
        times: Vec::new(),
        values: Vec::new(),
        step_info: Vec::new(),
        accepted: 0,
        rejected: 0,
        nr_snapshots: Vec::new(),
    };
    // With UIC: ngspice skips the t=0 dump (dctran.c:534 has `time > 0` guard).
    // Without UIC: t=0 has the DC OP solution.
    if !uic {
        result.times.push(0.0);
        result.values.push(run.values().to_vec());
        result.step_info.push(StepInfo { delta: 0.0, order: 0, order_used: 0, nr_iters: 0 });
    }
    while let Some(info) = run.advance()? {
        result.times.push(run.time());
        result.values.push(run.values().to_vec());
        result.step_info.push(info);
    }
    result.accepted = run.accepted;
    result.rejected = run.rejected;
    result.nr_snapshots = run.nr_snapshots;
    Ok(result)
}

/// Purpose: A transient analysis that the caller advances one accepted step at a time.
/// Rationale: A co-simulation has to stop at a time it chooses, read voltages, and change sources before it goes on. It also runs for longer than all its time points fit in memory, so the caller decides what to keep.
pub struct Transient<'c> {
    circuit: &'c mut Circuit,
    config: SimConfig,
    sim: SimState,
    step: f64,
    final_time: f64,
    max_step: f64,
    delmin: f64,
    min_break: f64,
    tran_max_iter: usize,
    /// dctran.c:374,884,911,929: MODEUIC is preserved in mode throughout transient
    uic_flag: u32,
    delta: f64,
    delta_old: [f64; 7],
    order: usize,
    time: f64,
    save_delta: f64,
    /// End of the present `run_until`.
    pause: f64,
    /// The step that the pause cut short.
    uncut_delta: Option<f64>,
    first_time: bool,
    breakpoints: Breakpoints,
    sources: Vec<usize>,
    switches: Vec<usize>,
    truncation_states: Vec<usize>,
    /// Number of accepted steps.
    pub accepted: usize,
    /// Number of rejected steps.
    pub rejected: usize,
    /// Per-NR-iteration snapshots (only with `config.trace.profile`).
    pub nr_snapshots: Vec<NrSnapshot>,
}

const MAX_ORDER: usize = 2;
const XMU: f64 = 0.5; // standard trapezoidal
const TRTOL: f64 = 7.0; // ngspice default CKTtrtol

impl<'c> Transient<'c> {
    /// Find the operating point. The arguments are those of `transient`.
    #[allow(clippy::too_many_arguments)]
    pub fn start(
        circuit: &'c mut Circuit,
        config: &SimConfig,
        step: f64,
        final_time: f64,
        max_step: Option<f64>,
        tran_max_iter: usize,
        uic: bool,
        ic_values: &[(String, f64)],
    ) -> Result<Self, SimError> {
        // ngspice traninit.c:29-34: default maxstep logic
        // If tmax not specified by user (max_step == None):
        //   if step < (finalTime - initTime)/50, maxStep = step
        //   else maxStep = (finalTime - initTime)/50
        // We don't support tstart (initTime=0), so this is min(step, finalTime/50).
        let max_step = max_step.unwrap_or_else(|| {
            let tstop_50 = final_time / 50.0;
            if step < tstop_50 { step } else { tstop_50 }
        });

        // 1. DC operating point (dctran.c:212-269)
        // With UIC: ngspice runs CKTop with MODEUIC|MODETRANOP|MODEINITJCT.
        // Inductors act as short circuits (MODEDC), capacitors use .IC voltages.
        // This finds a consistent DC solution with energy storage at ICs.
        let mut sim = if uic {
            dc_operating_point_uic(circuit, config, ic_values)?
        } else {
            dc_operating_point_tran(circuit, config)?
        };

        // After DC OP return from NIiter:
        //   rhs = last NR iteration solve result
        //   rhs_old = second-to-last iteration (from SWAP inside NIiter)
        // ngspice does NOT swap here — dctran.c goes directly to the transient loop.
        // Devices read from rhs_old (the second-to-last iteration value).
        // Do NOT swap — matching ngspice's behavior.

        if config.trace.step > 0 {
            let num_eq = circuit.num_equations();
            eprint!("SR_DCOP nr={}", sim.iter_count);
            for i in 1..num_eq { eprint!(" v{}={:.15e}", i, sim.mna.rhs_old_val(i)); }
            eprintln!();
            eprint!("SR_DCOP_RHS");
            for i in 1..num_eq { eprint!(" v{}={:.15e}", i, sim.mna.rhs_val(i)); }
            eprintln!();
        }
        sim.profiling = config.trace.profile;

        // Copy state0 → state1 (dctran.c:350-352)
        circuit.states.copy_level(0, 1);

        let uic_flag = if uic { MODEUIC } else { 0 };
        sim.mode = Mode::new(uic_flag | MODETRAN | MODEINITTRAN);

        // Breakpoint list (dctran.c:162-167)
        let mut breakpoints = Breakpoints::new(final_time, max_step);
        // UIC: set breakpoint at first output step to reduce ringing (dctran.c:633-634)
        if uic {
            breakpoints.set(step, 0.0);
        }

        let indices = |wanted: fn(&dyn std::any::Any) -> bool| -> Vec<usize> {
            (0..circuit.devices.len()).filter(|&i| wanted(circuit.devices[i].as_any())).collect()
        };
        let sources = indices(|d| {
            d.is::<crate::device::vsource::VoltageSource>() || d.is::<crate::device::isource::CurrentSource>()
        });
        let switches = indices(|d| d.is::<crate::device::switch::Switch>());
        let truncation_states = circuit.devices.iter().flat_map(|d| d.truncation_states()).collect();

        // 2. Initialize transient (dctran.c:139-353)
        Ok(Self {
            circuit,
            config: config.clone(),
            sim,
            step,
            final_time,
            max_step,
            // ngspice traninit.c:36: CKTdelmin = 1e-11 * CKTmaxStep (timestep floor)
            delmin: 1e-11 * max_step,
            // ngspice dctran.c:191: CKTminBreak = CKTmaxStep * 5e-5 (breakpoint tolerance)
            min_break: max_step * 5e-5,
            tran_max_iter,
            uic_flag,
            delta: f64::min(final_time / 100.0, step) / 10.0,
            delta_old: [max_step; 7], // dctran.c:318-320
            order: 1, // dctran.c:317
            time: 0.0,
            save_delta: final_time / 50.0,
            pause: f64::INFINITY,
            uncut_delta: None,
            first_time: true,
            breakpoints,
            sources,
            switches,
            truncation_states,
            accepted: 0,
            rejected: 0,
            nr_snapshots: Vec::new(),
        })
    }

    /// Time of the last accepted step.
    pub fn time(&self) -> f64 {
        self.time
    }

    /// Solution at `time()`, by equation number.
    pub fn values(&self) -> &[f64] {
        // CKTdump outputs CKTrhsOld (cktdump.c:43)
        &self.sim.mna.rhs_old[..self.circuit.num_equations()]
    }

    pub fn circuit(&self) -> &Circuit {
        self.circuit
    }

    /// Purpose: Give a voltage source a new waveform from the present time on.
    /// Constraints: The waveform has to agree with the old one at `time()`, because a jump there has no breakpoint.
    pub fn set_waveform(&mut self, device: usize, waveform: Waveform) -> Result<(), SimError> {
        let source = self.circuit.devices.get_mut(device)
            .and_then(|d| downcast_mut::<crate::device::vsource::VoltageSource>(d.as_mut()))
            .ok_or_else(|| SimError::DeviceNotFound(format!("voltage source {device}")))?;
        source.set_waveform(waveform);
        Ok(())
    }

    /// Advance to `until` exactly, and call `accept` with every accepted time point.
    pub fn run_until(&mut self, until: f64, mut accept: impl FnMut(f64, &[f64])) -> Result<(), SimError> {
        self.pause = until;
        let mut result = Ok(());
        while until - self.time > self.min_break {
            match self.advance() {
                Ok(Some(_)) => accept(self.time(), self.values()),
                Ok(None) => break,
                Err(e) => {
                    result = Err(e);
                    break;
                }
            }
        }
        self.pause = f64::INFINITY;
        result
    }

    /// Advance by one accepted step. None at the final time.
    pub fn advance(&mut self) -> Result<Option<StepInfo>, SimError> {
        let trace_bp = self.config.trace.bp;

        // === nextTime: accept logic (dctran.c:389-544) ===
        self.accepted += 1;

        // Clear past breakpoints (dctran.c:422)
        if self.time > self.breakpoints.next() {
            self.breakpoints.clear_past(self.time, self.final_time);
        }

        // Register source breakpoints (vsrcacct.c — PULSE/PWL edge registration)
        register_source_breakpoints(
            self.circuit, &self.sources, self.time, self.step, self.final_time, self.min_break, &mut self.breakpoints,
        );
        if trace_bp && self.accepted <= 15 {
            eprintln!("BP_STATE s={} t={:.6e} next_bp={:.6e} bps={:?}",
                self.accepted, self.time, self.breakpoints.next(), &self.breakpoints);
        }

        // Check termination (dctran.c:521)
        if self.time >= self.final_time - self.delmin * 0.1 {
            return Ok(None);
        }

        // --- resume: timestep control (dctran.c:545-680) ---

        // Cap at max_step (dctran.c:564-565)
        self.delta = f64::min(self.delta, self.max_step);

        // Breakpoint-aware timestep control (dctran.c:575-624)
        // ngspice dctran.c:584: AlmostEqualUlps(time, bp, 100) || bp - time <= CKTdelmin
        let next = self.breakpoints.next();
        let at_breakpoint = almost_equal_ulps(self.time, next, 100) || next - self.time <= self.delmin;

        if at_breakpoint {
            // At breakpoint: cut order and limit delta (dctran.c:581-613)
            self.order = 1;
            self.delta = f64::min(
                self.delta,
                0.1 * f64::min(self.save_delta, self.breakpoints.following() - next),
            );

            if self.first_time {
                self.delta /= 10.0; // dctran.c:602
            }

            self.delta = f64::max(self.delta, self.delmin * 2.0); // dctran.c:610
        } else if self.time + self.delta >= next {
            // About to overshoot breakpoint: cut to hit it exactly (dctran.c:616-624)
            if trace_bp {
                eprintln!("BP_CLIP t={:.6e} d={:.6e} → {:.6e} (bp={:.6e})",
                    self.time, self.delta, next - self.time, next);
            }
            self.save_delta = self.delta;
            self.delta = next - self.time;
        }

        // End at the pause. It is no corner of a waveform: the order stays, and the
        // next step is as long as this one would have been.
        self.uncut_delta = None;
        if self.time + self.delta > self.pause - self.min_break {
            self.uncut_delta = Some(self.delta);
            self.delta = self.pause - self.time;
        }

        // Don't overshoot final time
        if self.time + self.delta > self.final_time {
            self.delta = self.final_time - self.time;
        }

        // Rotate delta history (dctran.c:742-744)
        for i in (1..7).rev() {
            self.delta_old[i] = self.delta_old[i - 1];
        }
        self.delta_old[0] = self.delta;

        // Rotate state vectors (dctran.c:746-750)
        self.circuit.states.rotate(MAX_ORDER);

        // === resume: try logic (dctran.c:753-1100) ===
        loop {
            let old_delta = self.delta;
            let order_used = self.order; // capture order before promotion changes it

            // Advance time (dctran.c:770)
            self.time += self.delta;
            self.delta_old[0] = self.delta; // dctran.c:775

            // Compute integration coefficients (dctran.c:776)
            let ag = ni_com_cof(self.delta, &self.delta_old, self.order, XMU, self.config.method);

            // Set integration params on devices
            let time_step = TimeStep {
                ag, order: self.order, time: self.time, step: self.step, final_time: self.final_time,
                delta: self.delta, delta_old1: self.delta_old[1],
            };
            for device in &mut self.circuit.devices {
                device.set_time_step(&time_step);
            }

            // Set mode for NR
            let init = if self.first_time { MODEINITTRAN } else { MODEINITPRED };
            self.sim.mode = Mode::new(self.uic_flag | MODETRAN | init);

            // NR solve (dctran.c:835)
            self.sim.iter_count = 0;
            self.sim.nr_snapshots.clear();
            match ni_iter(&mut self.sim, self.circuit, &self.config, self.tran_max_iter) {
                Ok(_) => {
                    if self.first_time {
                        // First timepoint: skip LTE, accept (dctran.c:869-914)
                        self.first_time = false;

                        // Copy state1 → state2, state3 (dctran.c:870-875)
                        // Initializes higher-order history for LTE/integration.
                        // Without this, state2/state3 hold DC OP values and
                        // corrupt second-order divided differences from step 2.
                        self.circuit.states.copy_level(1, 2);
                        self.circuit.states.copy_level(1, 3);
                        return Ok(Some(self.accept(old_delta, order_used, true)));
                    }

                    // LTE check — port of CKTtrunc (ckttrunc.c:20-56)
                    // ngspice CKTtrunc: timetemp = HUGE; DEVtrunc shrinks it;
                    //   *timeStep = MIN(2 * *timeStep, timetemp)
                    // The MIN(2*delta, ...) is done INSIDE CKTtrunc on line 53.
                    let mut new_delta = self.ckt_trunc(self.order);

                    if self.config.trace.lte && self.accepted <= 10 {
                        eprintln!("SR_LTE s={} t={:.15e} delta={:.15e} ord={} new_delta={:.15e} ratio={:.15e}",
                            self.accepted, self.time, self.delta, self.order, new_delta, new_delta / self.delta);
                    }
                    if new_delta > 0.9 * self.delta {
                        // ACCEPT (dctran.c:922)

                        // Order promotion (dctran.c:990-1003)
                        if self.order == 1 {
                            // newdelta = CKTdelta, CKTorder = 2, CKTtrunc(&newdelta)
                            // if newdelta <= 1.05 * CKTdelta → revert to order 1
                            // CKTdelta = newdelta
                            let newdelta2 = self.ckt_trunc(2);
                            if self.config.trace.lte && self.accepted <= 10 {
                                eprintln!("SR_ORDER_PROMO s={} delta={:.15e} newdelta2={:.15e} test={:.15e}",
                                    self.accepted, self.delta, newdelta2, 1.05 * self.delta);
                            }
                            self.order = if newdelta2 <= 1.05 * self.delta { 1 } else { 2 };
                            new_delta = newdelta2;
                        }

                        // Only the truncation error may keep the step shorter than before the pause.
                        self.delta = match self.uncut_delta {
                            Some(uncut) if new_delta >= 2.0 * self.delta => new_delta.max(uncut),
                            _ => new_delta,
                        };
                        let trace = self.accepted <= self.config.trace.step;
                        return Ok(Some(self.accept(old_delta, order_used, trace)));
                    }
                    // REJECT (dctran.c:999-1013)
                    self.time -= self.delta;
                    self.rejected += 1;
                    self.uncut_delta = None;
                    self.delta = new_delta;
                }
                Err(e) if !e.is_convergence_failure() => return Err(e),
                Err(_) => {
                    // Non-convergence: reject (dctran.c:850-867)
                    self.time -= self.delta;
                    self.rejected += 1;
                    self.uncut_delta = None;
                    self.delta /= 8.0;
                    self.order = 1;
                }
            }

            // Timestep floor (dctran.c:1018-1032)
            if self.delta <= self.delmin {
                if old_delta > self.delmin {
                    self.delta = self.delmin;
                } else {
                    return Err(SimError::TimestepTooSmall(self.delta, self.delmin));
                }
            }
        }
    }

    /// Report an accepted step. Snapshots are collected only now, to leave out those of rejected steps.
    fn accept(&mut self, delta: f64, order_used: usize, trace: bool) -> StepInfo {
        if trace && self.config.trace.step > 0 {
            eprint!("SR_ACCEPT s={} t={:.15e} d={:.15e} ord={} nr={}",
                self.accepted, self.time, delta, self.order, self.sim.iter_count);
            for (i, v) in self.values().iter().enumerate().skip(1) { eprint!(" v{}={:.15e}", i, v); }
            eprintln!();
        }
        if self.config.trace.profile {
            for mut snap in self.sim.nr_snapshots.drain(..) {
                snap.step = self.accepted + 1;
                snap.time = self.time;
                self.nr_snapshots.push(snap);
            }
        }
        StepInfo { delta, order: self.order, order_used, nr_iters: self.sim.iter_count }
    }

    /// Port of CKTtrunc (ckttrunc.c:20-56).
    ///
    /// Returns `MIN(2 * timeStep, timetemp)`, where `timetemp` is the smallest LTE
    /// step over the charges, and over the switches that approach their threshold.
    /// `timeStep` is CKTdelta (ngspice dctran.c:962, 991).
    fn ckt_trunc(&self, order: usize) -> f64 {
        let states = &self.circuit.states;
        let limit = (2.0 * self.delta).min(smallest_truncation_step(
            states, &self.truncation_states, order, self.delta, &self.delta_old, &self.config, TRTOL,
        ));
        self.switches.iter().fold(limit, |limit, &i| limit.min(self.circuit.devices[i].truncate(states)))
    }
}

/// Port of ngspice AlmostEqualUlps (cktdefs.h / devsup.c).
/// Returns true if a and b are within max_ulps of each other in IEEE 754 representation.
fn almost_equal_ulps(a: f64, b: f64, max_ulps: i64) -> bool {
    let ai = a.to_bits() as i64;
    let bi = b.to_bits() as i64;
    (ai - bi).abs() <= max_ulps
}

/// Register source waveform breakpoints — port of vsrcacct.c PULSE case.
///
/// For each PULSE/PWL/SIN source, computes the next waveform edge time and
/// registers it as a breakpoint so the transient engine hits it exactly.
fn register_source_breakpoints(
    circuit: &mut Circuit,
    sources: &[usize],
    time: f64,
    step: f64,
    final_time: f64,
    min_break: f64,
    breakpoints: &mut Breakpoints,
) {
    for &i in sources {
        let device = &mut circuit.devices[i];
        if let Some(vs) = downcast_mut::<crate::device::vsource::VoltageSource>(device.as_mut()) {
            // Guard: only register new breakpoint when past the previous one (vsrcacct.c:94)
            if time >= vs.break_time {
                if let Some(bp) = vs.next_breakpoint(time, step, final_time, min_break) {
                    vs.break_time = bp;           // vsrcacct.c:135
                    breakpoints.set(bp, time);
                    vs.break_time -= min_break;   // vsrcacct.c:145
                }
            }
        }
        if let Some(is) = downcast_mut::<crate::device::isource::CurrentSource>(device.as_mut()) {
            if let Some(bp) = is.next_breakpoint(time, step, final_time, min_break) {
                breakpoints.set(bp, time);
            }
        }
    }
}

fn downcast_mut<T: 'static>(device: &mut dyn crate::device::Device) -> Option<&mut T> {
    device.as_any_mut().downcast_mut::<T>()
}
