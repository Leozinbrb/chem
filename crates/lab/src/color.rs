//! Cor aparente das soluções e dos sólidos, só para a tela. Os coeficientes são escolhidos a olho para
//! imitar as cores conhecidas; nada aqui volta para a simulação.

/// Absorção em (R, G, B) por mol/kg, atravessando um frasco de uns 6 cm.
const DYES: [(&str, [f64; 3]); 9] = [
    ("Cu2+", [11.0, 2.6, 0.5]),
    ("CuOH+", [11.0, 2.6, 0.5]),
    ("CuCl+", [12.0, 1.4, 5.0]),
    ("CuCO3(aq)", [20.0, 6.0, 1.0]),
    ("Cu(OH)4-2", [45.0, 18.0, 2.0]),
    ("Cu(NH3)+2", [18.0, 5.0, 0.6]),
    ("Cu(NH3)2+2", [30.0, 11.0, 1.0]),
    ("Cu(NH3)3+2", [45.0, 20.0, 1.6]),
    ("Cu(NH3)4+2", [60.0, 32.0, 2.5]),
];

/// Corante de pH: o bastante para mudar a cor, pouco demais para mudar o pH.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Indicator {
    None,
    Phenolphthalein,
    BromothymolBlue,
    MethylOrange,
}

impl Indicator {
    pub fn parse(s: &str) -> Option<Indicator> {
        Some(match s {
            "nenhum" => Indicator::None,
            "fenolftaleina" => Indicator::Phenolphthalein,
            "bromotimol" => Indicator::BromothymolBlue,
            "metila" => Indicator::MethylOrange,
            _ => return None,
        })
    }
    pub fn key(self) -> &'static str {
        match self {
            Indicator::None => "nenhum",
            Indicator::Phenolphthalein => "fenolftaleina",
            Indicator::BromothymolBlue => "bromotimol",
            Indicator::MethylOrange => "metila",
        }
    }
    fn absorption(self, ph: f64) -> [f64; 3] {
        let (pka, acid, base) = match self {
            Indicator::None => return [0.0; 3],
            Indicator::Phenolphthalein => (9.4, [0.0, 0.0, 0.0], [0.05, 1.9, 0.6]),
            Indicator::BromothymolBlue => (7.1, [0.02, 0.15, 1.9], [2.2, 0.75, 0.08]),
            Indicator::MethylOrange => (3.5, [0.05, 1.5, 1.7], [0.03, 0.3, 1.8]),
        };
        let f = 1.0 / (1.0 + 10f64.powf(pka - ph));
        [0, 1, 2].map(|k| acid[k] + f * (base[k] - acid[k]))
    }
}

/// Fração de luz que atravessa `kg` de água em cada canal. `amount` dá os mols de cada espécie.
pub fn transmission(kg: f64, amount: impl Fn(&str) -> f64, ph: Option<f64>, ind: Indicator) -> [f64; 3] {
    let mut a = ph.map_or([0.0; 3], |ph| ind.absorption(ph));
    if kg > 0.0 {
        for (name, k) in DYES {
            let m = amount(name) / kg;
            (0..3).for_each(|i| a[i] += k[i] * m);
        }
    }
    a.map(|x| (-x).exp())
}

/// Cor (0–255) de um sólido.
pub fn solid(name: &str) -> [u8; 3] {
    match name {
        "Cu" => [176, 92, 58],
        "Zn" => [142, 150, 158],
        "Al" => [186, 192, 198],
        "Ca" => [168, 166, 158],
        "Na" => [190, 188, 184],
        "CuO" => [38, 36, 38],
        "Cu(OH)2" => [92, 164, 208],
        "CuCl2" => [128, 98, 58],
        "ZnO" => [246, 245, 232],
        _ => [244, 245, 246],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cores_conhecidas() {
        let cor = |n: &'static str, m: f64| {
            transmission(1.0, move |x| if x == n { m } else { 0.0 }, Some(7.0), Indicator::None)
        };
        let [r, g, b] = cor("Cu2+", 0.1);
        assert!(r < g && g < b, "cobre(II) em água é azul");
        assert!(cor("Cu(NH3)4+2", 0.1)[1] < 0.3 * g, "o complexo com amônia é muito mais escuro");
        assert_eq!(cor("Na+", 1.0), [1.0; 3]);
        let f = |ph| transmission(1.0, |_| 0.0, Some(ph), Indicator::Phenolphthalein);
        assert!(f(7.0)[1] > 0.98 && f(11.0)[1] < 0.2 && f(11.0)[0] > 0.9);
    }
}
