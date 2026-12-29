use crate::{Phase, Species, FARADAY, P0, R, T0, VM_WATER};

impl Species {
    /// Entalpia molar, J/mol (formação + calor sensível).
    #[inline]
    pub fn h_t(&self, t: f64) -> f64 {
        self.h + self.cp * (t - T0)
    }

    /// "Entropia" de formação: ΔfS. Só diferenças entre lados balanceados têm sentido físico,
    /// porque a entropia dos elementos cancela quando os átomos se conservam.
    #[inline]
    pub fn s_t(&self, t: f64) -> f64 {
        (self.h - self.g) / T0 + self.cp * (t / T0).ln()
    }

    /// Potencial químico padrão, J/mol.
    #[inline]
    pub fn g_t(&self, t: f64) -> f64 {
        self.h_t(t) - t * self.s_t(t)
    }

    /// Energia interna molar, J/mol. Como inclui a entalpia de formação, calor de reação e calor
    /// latente surgem sozinhos quando a composição muda a U constante.
    #[inline]
    pub fn u_t(&self, t: f64) -> f64 {
        match self.phase {
            Phase::Gas => self.h_t(t) - R * t,
            Phase::Liquid => self.h_t(t) - P0 * VM_WATER,
            _ => self.h_t(t),
        }
    }

    /// dU/dT molar a composição constante.
    #[inline]
    pub fn cv(&self) -> f64 {
        if self.phase == Phase::Gas {
            self.cp - R
        } else {
            self.cp
        }
    }
}

/// ΔG°(T) de uma reação, J/mol.
pub fn delta_g(st: &[(&Species, f64)], t: f64) -> f64 {
    st.iter().map(|(s, n)| n * s.g_t(t)).sum()
}

/// −log10 K.
pub fn p_k(st: &[(&Species, f64)], t: f64) -> f64 {
    delta_g(st, t) / (R * t * std::f64::consts::LN_10)
}

/// Potencial padrão de redução M^z+ + z e⁻ → M, V.
pub fn e0(ion: &Species, metal: &Species, z: i32, t: f64) -> f64 {
    (ion.g_t(t) - metal.g_t(t)) / (z as f64 * FARADAY)
}
