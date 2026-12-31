//! Waveforms from either engine, and how far apart two of them are.

use std::collections::HashMap;

#[derive(Default)]
pub struct Waveforms {
    /// Time, frequency or sweep value, ascending.
    pub axis: Vec<f64>,
    /// Lower-case signal name to one value per axis point. AC stores magnitude.
    pub signals: HashMap<String, Vec<f64>>,
}

impl Waveforms {
    /// Axis, then every signal in name order, as little-endian f64 bits.
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut names: Vec<_> = self.signals.keys().collect();
        names.sort();
        let columns = std::iter::once(&self.axis).chain(names.into_iter().map(|n| &self.signals[n]));
        columns.flatten().flat_map(|v| v.to_le_bytes()).collect()
    }
}

/// Linear interpolation; `hint` carries the position between ascending lookups.
fn sample(axis: &[f64], values: &[f64], x: f64, hint: &mut usize) -> f64 {
    while *hint + 2 < axis.len() && axis[*hint + 1] < x {
        *hint += 1;
    }
    let i = *hint;
    if i + 1 >= axis.len() {
        return values[i];
    }
    let span = axis[i + 1] - axis[i];
    let t = if span > 0.0 { ((x - axis[i]) / span).clamp(0.0, 1.0) } else { 0.0 };
    values[i] + t * (values[i + 1] - values[i])
}

/// Purpose: Say whether two engines computed the same thing.
/// Rationale: The engines choose their own time points, so `a` is interpolated onto the points of `b`. The largest swing in the circuit is the scale, because a nearly constant node has no meaningful scale of its own.
/// Constraints: Only node voltages named by both engines are compared.
pub fn worst_rms_error(a: &Waveforms, b: &Waveforms) -> Result<f64, String> {
    let mut worst: f64 = 0.0;
    let mut swing: f64 = 0.0;
    let mut compared = 0;
    for (name, vb) in b.signals.iter().filter(|(n, _)| n.starts_with("v(")) {
        let Some(va) = a.signals.get(name) else { continue };
        compared += 1;
        let mut hint = 0;
        let sum: f64 = b.axis.iter().zip(vb).map(|(&x, y)| (sample(&a.axis, va, x, &mut hint) - y).powi(2)).sum();
        let rms = (sum / vb.len() as f64).sqrt();
        if !rms.is_finite() {
            return Err(format!("{name} is not finite"));
        }
        worst = worst.max(rms);
        let (lo, hi) = vb.iter().fold((f64::MAX, f64::MIN), |(l, h), &v| (l.min(v), h.max(v)));
        swing = swing.max(hi - lo);
    }
    if compared == 0 || swing == 0.0 {
        return Err("no common moving signal to compare".to_string());
    }
    Ok(worst / swing)
}
