//! The switching function of the smooth surface.

/// The cubic switch `s(u) = 1/2 + 3u/(4w) - u^3/(4w^3)` on `[-w, w]`, 0 below
/// and 1 above, with `ds/du`. `u` and `w > 0` are in nm.
///
/// It is evaluated in factored form from the nearer end of the interval, so
/// values lie in `[0, 1]` and a factor that is mathematically positive never
/// rounds to the exact 0 that ends a product over neighbors.
#[inline]
pub(crate) fn switch(u: f64, w: f64) -> (f64, f64) {
    if u <= -w {
        (0.0, 0.0)
    } else if u >= w {
        (1.0, 0.0)
    } else {
        // With a = 1 + u/w and b = 1 - u/w: s = a^2 (1 + b) / 4
        // = 1 - b^2 (1 + a) / 4 and ds/du = 3 a b / (4 w).
        let a = (w + u) / w;
        let b = (w - u) / w;
        let s = if u < 0.0 {
            0.25 * a * a * (1.0 + b)
        } else {
            1.0 - 0.25 * b * b * (1.0 + a)
        };
        (s, 0.75 * a * b / w)
    }
}

#[cfg(test)]
mod tests;
