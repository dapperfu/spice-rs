use crate::config::{IntegrationMethod, SimConfig};
use crate::state::StateVectors;

/// Compute integration coefficients — port of ngspice NIcomCof (nicomcof.c:16-206).
///
/// Fills `ag[0..6]` from current timestep `delta`, timestep history `delta_old`,
/// integration order, and theta parameter `xmu` (0.5 for standard trapezoidal).
///
/// Orders 1 and 2 of both methods. A Gear step of order 2 is the only one with a nonzero `ag[2]`.
pub fn ni_com_cof(
    delta: f64,
    delta_old: &[f64; 7],
    order: usize,
    xmu: f64,
    method: IntegrationMethod,
) -> [f64; 7] {
    let mut ag = [0.0f64; 7];

    match order {
        // Backward Euler (nicomcof.c:37-40)
        1 => {
            ag[0] = 1.0 / delta;
            ag[1] = -1.0 / delta;
        }
        // Gear (nicomcof.c:52-128), solved by hand for order 2
        2 if method == IntegrationMethod::Gear => {
            let previous = delta_old[1];
            ag[1] = -(delta + previous) / (delta * previous);
            ag[2] = delta / ((delta + previous) * previous);
            ag[0] = -(ag[1] + ag[2]);
        }
        // Trapezoidal (nicomcof.c:42-45)
        2 => {
            ag[0] = 1.0 / delta / (1.0 - xmu);
            ag[1] = xmu / (1.0 - xmu);
        }
        _ => panic!("unsupported integration order {order}"),
    }

    ag
}

/// Numerical integration — port of ngspice NIintegrate (niinteg.c:17-79).
///
/// Converts charge (at `qcap`) to current (at `qcap+1`) using the companion model.
/// Returns `(geq, ceq)`:
/// - `geq` = equivalent conductance to stamp on diagonal
/// - `ceq` = equivalent current source to stamp in RHS
///
/// `cap` is the capacitance (or inductance) value.
pub fn ni_integrate(
    ag: &[f64; 7],
    states: &mut StateVectors,
    cap: f64,
    qcap: usize,
    order: usize,
) -> (f64, f64) {
    let ccap = qcap + 1; // current is stored at offset qcap+1

    match order {
        // Backward Euler (niinteg.c:27-29)
        1 => {
            let q0 = states.get(0, qcap);
            let q1 = states.get(1, qcap);
            let i = ag[0] * q0 + ag[1] * q1;
            states.set(0, ccap, i);
        }
        // Gear (niinteg.c:45-68)
        2 if ag[2] != 0.0 => {
            let i = ag[0] * states.get(0, qcap) + ag[1] * states.get(1, qcap) + ag[2] * states.get(2, qcap);
            states.set(0, ccap, i);
        }
        // Trapezoidal (niinteg.c:30-34)
        2 => {
            let ccap_old = states.get(1, ccap);
            let q0 = states.get(0, qcap);
            let q1 = states.get(1, qcap);
            let i = -ccap_old * ag[1] + ag[0] * (q0 - q1);
            states.set(0, ccap, i);
        }
        _ => panic!("unsupported integration order {order}"),
    }

    // Companion model output (niinteg.c:76-77)
    let ceq = states.get(0, ccap) - ag[0] * states.get(0, qcap);
    let geq = ag[0] * cap;

    (geq, ceq)
}

/// Charges evaluated together by `smallest_truncation_step`.
const LANES: usize = 4;

/// Truncation error estimation over every charge, a port of ngspice CKTterr (cktterr.c:12-89).
///
/// Returns the smallest safe timestep over the charge states in `charges`, or
/// infinity when there are none.
///
/// # Purpose
/// Bounds the next timestep by the local truncation error of each charge.
///
/// # Rationale
/// The charges are independent, so they are evaluated `LANES` at a time in
/// fixed-size arrays that the compiler turns into vector instructions on every
/// target. Each lane performs the operations of CKTterr in the same order, so
/// its result has the same bits. The square root is monotonic and correctly
/// rounded, so taking it once after the minimum also gives the same bits.
///
/// # Reference
/// `plans/`, ngspice-benchmarks-and-acceleration: "Measure SIMD and compiler-level acceleration".
pub fn smallest_truncation_step(
    states: &StateVectors,
    charges: &[usize],
    order: usize,
    delta: f64,
    delta_old: &[f64; 7],
    config: &SimConfig,
    trtol: f64,
) -> f64 {
    const CHARGE_TOLERANCE: f64 = 1e-14;
    let factor = match order {
        1 => 0.5,
        // cktterr.c: gearCoeff and trapCoeff
        2 if config.method == IntegrationMethod::Gear => 0.2222222222,
        2 => 0.08333333333,
        _ => panic!("unsupported integration order {order}"),
    };
    let levels = order + 2;

    // Divisor spans of each divided-difference pass; they do not depend on the charge.
    let mut spans = [[0.0f64; 3]; 3];
    spans[0][..=order].copy_from_slice(&delta_old[..=order]);
    for pass in 1..=order {
        for i in 0..=order - pass {
            spans[pass][i] = spans[pass - 1][i + 1] + delta_old[i];
        }
    }

    let history: [&[f64]; 4] = std::array::from_fn(|level| states.level(level));
    let current = history[0];
    let previous = history[1];
    let mut smallest = [f64::INFINITY; LANES];

    for group in charges.chunks(LANES) {
        // A short last group repeats its last charge, which cannot change the minimum.
        let q: [usize; LANES] = std::array::from_fn(|lane| group[lane.min(group.len() - 1)]);
        let gather = |values: &[f64], offset: usize| -> [f64; LANES] {
            std::array::from_fn(|lane| values[q[lane] + offset])
        };

        let mut diff = [[0.0f64; LANES]; 4];
        for level in 0..levels {
            diff[level] = gather(history[level], 0);
        }
        let (q0, q1) = (diff[0], diff[1]);
        let (i0, i1) = (gather(current, 1), gather(previous, 1));

        for pass in 0..=order {
            for i in 0..=order - pass {
                let span = spans[pass][i];
                for lane in 0..LANES {
                    diff[i][lane] = (diff[i][lane] - diff[i + 1][lane]) / span;
                }
            }
        }

        for lane in 0..LANES {
            let current_tol =
                config.abs_tol + config.reltol * f64::max(i0[lane].abs(), i1[lane].abs());
            let charge_tol = config.reltol
                * f64::max(f64::max(q0[lane].abs(), q1[lane].abs()), CHARGE_TOLERANCE)
                / delta;
            let tol = f64::max(current_tol, charge_tol);
            let error = f64::max(config.abs_tol, factor * diff[0][lane].abs());
            smallest[lane] = smallest[lane].min(trtol * tol / error);
        }
    }

    let step = smallest.into_iter().fold(f64::INFINITY, f64::min);
    if order == 2 { step.sqrt() } else { step }
}
