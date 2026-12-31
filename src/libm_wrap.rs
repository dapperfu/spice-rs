//! C libm wrappers used by PZ determinant scaling.
//!
//! The original engine linked `ferrite_c_pow`, `ferrite_c_logb`, and
//! `ferrite_c_scalbn` from an unpublished C helper. Native builds call the
//! same libm entry points. WASM builds use the Rust `f64` equivalents because
//! the wasm linker has no `-lm`.

#[cfg(not(target_arch = "wasm32"))]
#[link(name = "m")]
unsafe extern "C" {
    fn pow(base: f64, exponent: f64) -> f64;
    fn logb(x: f64) -> f64;
    fn scalbn(x: f64, n: i32) -> f64;
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn ferrite_c_pow(base: f64, exponent: f64) -> f64 {
    #[cfg(not(target_arch = "wasm32"))]
    {
        unsafe { pow(base, exponent) }
    }
    #[cfg(target_arch = "wasm32")]
    {
        base.powf(exponent)
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn ferrite_c_logb(x: f64) -> f64 {
    #[cfg(not(target_arch = "wasm32"))]
    {
        unsafe { logb(x) }
    }
    #[cfg(target_arch = "wasm32")]
    {
        if x == 0.0 {
            f64::NEG_INFINITY
        } else {
            x.abs().log2().floor()
        }
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn ferrite_c_scalbn(x: f64, n: i32) -> f64 {
    #[cfg(not(target_arch = "wasm32"))]
    {
        unsafe { scalbn(x, n) }
    }
    #[cfg(target_arch = "wasm32")]
    {
        x * (2.0f64).powi(n)
    }
}
