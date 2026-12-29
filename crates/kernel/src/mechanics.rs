//! Limites mecânicos da vidraria: tensões na parede, resistência do vidro e o que acontece quando ela
//! acaba.
//!
//! Nenhuma regra diz "não aqueça frasco fechado". Um fundo plano trabalha em flexão, com tensão ∝ (r/t)²,
//! e uma esfera em membrana, com tensão ∝ r/t: por isso o Erlenmeyer rompe perto de 1 bar e o balão
//! aguenta dezenas.

use std::f64::consts::PI;

/// Propriedades do vidro. A resistência segue Weibull: P(ruptura) = 1 − exp(−(σ/s0)^m).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Glass {
    pub name: &'static str,
    /// Módulo de Young, Pa.
    pub young: f64,
    /// Dilatação térmica, 1/K.
    pub alpha: f64,
    pub poisson: f64,
    /// Condutividade térmica, W/(m·K).
    pub k: f64,
    pub weibull_m: f64,
    pub weibull_s0: f64,
}

/// Dispersão e resistência de vidro com superfície usada em laboratório; a mediana fica em 30 MPa. A
/// resistência depende dos riscos da superfície, quase nada do tipo de vidro.
const M: f64 = 7.0;
const S0: f64 = 31.6e6;

impl Glass {
    pub const BOROSILICATE: Glass = Glass {
        name: "borossilicato", young: 63e9, alpha: 3.3e-6, poisson: 0.20, k: 1.1, weibull_m: M, weibull_s0: S0,
    };
    /// Vidro comum, de frasco de reagente e de cozinha.
    pub const SODA_LIME: Glass = Glass {
        name: "soda-cal", young: 72e9, alpha: 9.0e-6, poisson: 0.22, k: 1.0, weibull_m: M, weibull_s0: S0,
    };
    pub const QUARTZ: Glass = Glass {
        name: "quartzo", young: 72e9, alpha: 0.55e-6, poisson: 0.17, k: 1.4, weibull_m: M, weibull_s0: S0,
    };
}

/// A parte mais fraca do recipiente.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Shape {
    /// Fundo plano engastado na lateral (Erlenmeyer, béquer).
    FlatBottom,
    Cylinder,
    Sphere,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Wall {
    pub glass: Glass,
    pub shape: Shape,
    /// Raio e espessura, m.
    pub radius: f64,
    pub thickness: f64,
    /// Nunca quebra: para estudar só a química.
    pub unbreakable: bool,
}

/// Coeficiente de troca da água que toca vidro mais quente que ela, W/(m²·K).
const H_WATER: f64 = 3000.0;
/// Vidro frio que recebe líquido quente fica com a face molhada em compressão; a tração aparece na outra
/// face, menor. Fração estimada, não medida.
const UPSHOCK: f64 = 0.5;
/// Cascas reais flambam bem abaixo do valor clássico, por imperfeições de forma.
const KNOCKDOWN: f64 = 0.2;

impl Wall {
    pub const fn new(shape: Shape, radius: f64, thickness: f64) -> Wall {
        Wall { glass: Glass::BOROSILICATE, shape, radius, thickness, unbreakable: false }
    }

    /// Maior tração (Pa) causada por `gauge`, a pressão interna menos a externa.
    pub fn pressure_stress(&self, gauge: f64) -> f64 {
        let s = self.radius / self.thickness;
        match self.shape {
            // Flexão: uma das faces está em tração seja qual for o sentido.
            Shape::FlatBottom => 0.75 * gauge.abs() * s * s,
            Shape::Cylinder => gauge.max(0.0) * s,
            Shape::Sphere => 0.5 * gauge.max(0.0) * s,
        }
    }

    /// Pressão externa líquida (Pa) que faz a parede flambar para dentro.
    pub fn collapse_pressure(&self) -> f64 {
        let (e, nu2, s) = (self.glass.young, self.glass.poisson.powi(2), self.thickness / self.radius);
        KNOCKDOWN * match self.shape {
            Shape::FlatBottom => f64::INFINITY, // rompe por flexão antes
            Shape::Cylinder => e * s.powi(3) / (4.0 * (1.0 - nu2)),
            Shape::Sphere => 2.0 * e * s * s / (3.0 * (1.0 - nu2)).sqrt(),
        }
    }

    /// Tração (Pa) quando a parede, `delta_t` kelvin mais quente que o líquido, é molhada de repente:
    /// σ = E·α·ΔT/(1−ν)·ψ(Biot). ΔT negativo é líquido quente em vidro frio.
    pub fn quench_stress(&self, delta_t: f64) -> f64 {
        let g = &self.glass;
        let biot = H_WATER * 0.5 * self.thickness / g.k;
        let psi = 1.0 / (1.5 + 3.25 / biot - 0.5 * (-16.0 / biot).exp());
        let face = if delta_t > 0.0 { 1.0 } else { UPSHOCK };
        g.young * g.alpha * delta_t.abs() / (1.0 - g.poisson) * psi * face
    }

    /// Tração (Pa) do gradiente que atravessa a parede quando passam por ela `watts`.
    pub fn flux_stress(&self, watts: f64) -> f64 {
        let g = &self.glass;
        /// A chama lambe também a lateral, até esta altura, m.
        const LICK: f64 = 0.02;
        let base = PI * self.radius * self.radius;
        let area = if self.shape == Shape::Sphere { 2.0 * base } else { base + 2.0 * PI * self.radius * LICK };
        let gradient = watts.abs() / area * self.thickness / g.k;
        g.young * g.alpha * gradient / (2.0 * (1.0 - g.poisson))
    }

    /// Resistência (Pa) de uma peça no quantil `u` (0–1) da população.
    pub fn strength(&self, u: f64) -> f64 {
        self.glass.weibull_s0 * (-(1.0 - u).ln()).powf(1.0 / self.glass.weibull_m)
    }
}

/// Quantil de defeito a partir de uma semente (splitmix64). Fica longe dos extremos exatos 0 e 1.
pub(crate) fn quantile(seed: u64) -> f64 {
    let mut z = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    (((z ^ (z >> 31)) >> 11) as f64 + 0.5) / (1u64 << 53) as f64
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Cause {
    /// Pressão interna alta demais.
    Overpressure,
    /// Vácuo: a atmosfera empurra a parede para dentro.
    Implosion,
    /// Contato brusco com líquido, ou calor demais através da parede.
    Thermal,
}

/// Uma falha física. `Container::incidents` as guarda em ordem.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Incident {
    pub time: f64,
    pub what: Failure,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Failure {
    /// A rolha saltou. `gauge`: pressão manométrica, Pa.
    StopperPopped { gauge: f64 },
    Broke {
        cause: Cause,
        gauge: f64,
        /// Tração na parede e resistência desta peça, Pa. Na flambagem, σ fica abaixo da resistência.
        stress: f64,
        strength: f64,
        /// Energia do gás que se expandiu, J.
        energy: f64,
    },
    /// Líquido passou da borda; `volume` em m³. Derrame contínuo é um só incidente, que cresce.
    Overflow { volume: f64 },
}

#[cfg(test)]
mod tests {
    use super::*;

    const REF: f64 = 30e6;

    #[test]
    fn pressao_de_ruptura_por_forma() {
        // Raio 42,5 mm, parede de 2 mm, 30 MPa.
        for (shape, bar) in [(Shape::FlatBottom, 0.9), (Shape::Cylinder, 14.0), (Shape::Sphere, 28.0)] {
            let p = REF / Wall::new(shape, 0.0425, 0.002).pressure_stress(1e5);
            assert!((p / bar - 1.0).abs() < 0.03, "{shape:?}: {p:.2} bar");
        }
    }

    #[test]
    fn choque_termico_por_vidro() {
        for (glass, dt) in [(Glass::SODA_LIME, 96.0), (Glass::BOROSILICATE, 311.0), (Glass::QUARTZ, 1900.0)] {
            let w = Wall { glass, ..Wall::new(Shape::FlatBottom, 0.0425, 0.002) };
            let x = REF / w.quench_stress(1.0);
            assert!((x / dt - 1.0).abs() < 0.05, "{}: {x:.0} K", glass.name);
        }
    }

    #[test]
    fn resistencia_segue_weibull() {
        let w = Wall::new(Shape::Sphere, 0.0425, 0.002);
        let mut s: Vec<f64> = (0..20_000).map(|i| w.strength(quantile(i))).collect();
        s.sort_by(f64::total_cmp);
        assert!((s[10_000] / 30e6 - 1.0).abs() < 0.01, "mediana {:.3e}", s[10_000]);
        for sigma in [20e6, 30e6, 35e6] {
            let real = s.partition_point(|&x| x < sigma) as f64 / s.len() as f64;
            let teoria = 1.0 - (-(sigma / S0).powf(M)).exp();
            assert!((real - teoria).abs() < 0.01, "{sigma:.0e}: {real:.3} ≠ {teoria:.3}");
        }
    }
}
