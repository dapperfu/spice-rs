//! C libm wrappers used by PZ determinant scaling.
//!
//! The original engine linked `ferrite_c_pow`, `ferrite_c_logb`, and
//! `ferrite_c_scalbn` from an unpublished C helper. These symbols call the
//! same libm entry points so binaries can link without that helper.

#[link(name = "m")]
unsafe extern "C" {
    fn pow(base: f64, exponent: f64) -> f64;
    fn logb(x: f64) -> f64;
    fn scalbn(x: f64, n: i32) -> f64;
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn ferrite_c_pow(base: f64, exponent: f64) -> f64 {
    unsafe { pow(base, exponent) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn ferrite_c_logb(x: f64) -> f64 {
    unsafe { logb(x) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn ferrite_c_scalbn(x: f64, n: i32) -> f64 {
    unsafe { scalbn(x, n) }
}
