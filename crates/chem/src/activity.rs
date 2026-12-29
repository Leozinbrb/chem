//! Coeficientes de atividade de Davies e a atividade da água coerente com eles.
//!
//! A atividade da água vem da relação de Gibbs–Duhem sobre a mesma energia livre de excesso. Com
//! fórmulas independentes para soluto e solvente a segunda lei seria violada em pequena escala.

/// A de Debye–Hückel (log10, 25 °C). Mantido constante com T de propósito: assim a entalpia de
/// excesso é zero e o balanço de energia, que usa entalpias ideais, continua coerente.
const A_LOG10: f64 = 0.509;
const B: f64 = 0.3;
/// Acima desta força iônica Davies perde a validade; γ é congelado e o estado é sinalizado.
pub const I_MAX: f64 = 1.0;
/// Faixa em que Davies é considerado confiável.
pub const I_TRUST: f64 = 0.5;

/// ln γ para z² = 1.
#[inline]
pub fn ln_gamma_unit(i: f64) -> f64 {
    let i = i.clamp(0.0, I_MAX);
    let s = i.sqrt();
    -A_LOG10 * std::f64::consts::LN_10 * (s / (1.0 + s) - B * i)
}

/// Energia livre de excesso F(I) = 2∫f dI, com G_ex = n_kg·RT·F.
fn excess(i: f64) -> f64 {
    let a = A_LOG10 * std::f64::consts::LN_10;
    let f = |x: f64| {
        let s = x.sqrt();
        -2.0 * a * (x - 2.0 * s + 2.0 * s.ln_1p() - 0.5 * B * x * x)
    };
    if i <= I_MAX {
        f(i.max(0.0))
    } else {
        f(I_MAX) + 2.0 * ln_gamma_unit(I_MAX) * (i - I_MAX)
    }
}

/// ln a_água para soma de molalidades `sum_m` e força iônica `i`.
#[inline]
pub fn ln_a_water(sum_m: f64, i: f64) -> f64 {
    -crate::MW_WATER * (sum_m + 2.0 * i * ln_gamma_unit(i) - excess(i))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nacl_01_molal() {
        // γ± experimental do NaCl 0,1 m a 25 °C: 0,778.
        assert!((ln_gamma_unit(0.1).exp() - 0.778).abs() < 0.01);
        // Coeficiente osmótico experimental do NaCl 0,1 m: 0,932.
        let phi = -ln_a_water(0.2, 0.1) / (crate::MW_WATER * 0.2);
        assert!((phi - 0.932).abs() < 0.01, "phi = {phi}");
    }

    #[test]
    fn gibbs_duhem() {
        // Σ mᵢ d ln γᵢ + (1/M_w) d ln a_w + Σ dmᵢ = 0, também através do corte I_MAX.
        for &m in &[0.01, 0.1, 0.5, 0.999, 1.2, 3.0] {
            let d = 1e-5;
            let f = |x: f64| (ln_gamma_unit(x), ln_a_water(2.0 * x, x));
            let (g1, w1) = f(m - d);
            let (g2, w2) = f(m + d);
            let lhs = 2.0 * m * (g2 - g1) + (w2 - w1) / crate::MW_WATER + 2.0 * 2.0 * d;
            assert!(lhs.abs() < 1e-8, "m={m} resíduo={lhs}");
        }
    }
}
