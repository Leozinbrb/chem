//! Base de espécies do vertical slice.
//!
//! PROVENIÊNCIA — ΔfH°, ΔfG° e Cp foram conferidos contra valores publicados; `tests/publicados.rs` guarda
//! a comparação. A base foi escrita de memória, seguindo as tabelas NBS (Wagman 1982), que não foram abertas
//! na conferência: a comparação é com as fontes abaixo. Foram trocados por elas:
//!
//! - CODATA (Cox, Wagman e Medvedev 1989): entalpias de CO3-2, HCO3- e CO2(aq); ZnO.
//! - WATEQ4F (USGS): ΔfG° de CaCO3, Ca(OH)2 e dos hidroxocomplexos de Al e Zn; entalpias de CaCO3, AlOH+2,
//!   CaHCO3+ e CaCO3(aq). MINTEQ.v4: entalpias de CuOH+ e Al(OH)4-.
//! - Martell e Smith (1976): constantes dos complexos Zn(NH3)n.
//! - SUPCRT (base OBIGT): Cp de CO2(aq) e NH3(aq). Apêndice G da OpenStax e NIST WebBook: HOAc(g).
//!
//! NaHCO3 e Na2CO3 têm ΔfH° cerca de 2 kJ/mol acima do tabelado de propósito: acompanham os ânions, para que
//! o calor de dissolução não mude (é ele que se mede, e que o jogo mostra).
//!
//! SEM FONTE CONFERIDA — entalpias de Zn(OH)2(aq), Zn(OH)3-, Zn(OH)4-2, Cu(OH)4-2, CuCO3(aq) e das aminas
//! de Cu (n = 4) e Zn; Cp dos metais Al, Ca e Na e de vários sólidos; volumes molares.
//!
//! FONTES EM DESACORDO — CuCl2 (log K 3,7 ou 6,3), CuO (7,3 ou 7,6), Cu(NH3)4+2 (11,8 a 13,0) e Al3+: a CODATA
//! dá ΔfH° 7,4 kJ/mol abaixo do valor daqui, mantido porque os sais de alumínio da base combinam com ele.
//!
//! CIRCULARIDADE — o ΔfG° dos complexos e dos hidróxidos é retrocalculado do log K publicado, logo os testes
//! dessas constantes provam que a conta foi feita certo, e não que o dado é bom.
//!
//! Parâmetros cinéticos trazem `Confidence`; a maioria é `Correlated` ou `Guess`.

use crate::species::*;
use crate::tableau;
use std::collections::HashMap;

pub struct Database {
    pub species: Vec<Species>,
    index: HashMap<&'static str, usize>,
}

/// Cp desconhecido: usa a soma das partes, isto é, ΔCp = 0 na formação do complexo.
const PARTS: f64 = f64::NAN;

fn parse(formula: &str) -> [u16; N_EL] {
    let mut out = [0u16; N_EL];
    let b = formula.as_bytes();
    let mut i = 0;
    while i < b.len() {
        let mut j = i + 1;
        while j < b.len() && b[j].is_ascii_lowercase() {
            j += 1;
        }
        let sym = &formula[i..j];
        let k = ELEMENTS.iter().position(|e| e.1 == sym).unwrap_or_else(|| panic!("elemento {sym}"));
        let mut e = j;
        while e < b.len() && b[e].is_ascii_digit() {
            e += 1;
        }
        out[k] += if e > j { formula[j..e].parse::<u16>().unwrap() } else { 1 };
        i = e;
    }
    out
}

fn default_tags(comp: &[u16; N_EL]) -> [i32; N_TAG] {
    let mut t = [0; N_TAG];
    let map = [
        (El::H, Tag::H1),
        (El::C, Tag::C4),
        (El::N, Tag::N3m),
        (El::O, Tag::O2m),
        (El::Na, Tag::Na1),
        (El::Al, Tag::Al3),
        (El::Cl, Tag::Cl1m),
        (El::Ca, Tag::Ca2),
        (El::Cu, Tag::Cu2),
        (El::Zn, Tag::Zn2),
    ];
    for (e, g) in map {
        t[g as usize] = comp[e as usize] as i32;
    }
    t
}

struct Builder(Vec<Species>);

impl Builder {
    fn add(&mut self, name: &'static str, phase: Phase, f: &str, z: i32, h: f64, g: f64, cp: f64) -> &mut Species {
        let comp = parse(f);
        self.0.push(Species {
            name,
            phase,
            comp,
            tags: default_tags(&comp),
            z,
            h: h * 1e3,
            g: g * 1e3,
            cp,
            vm: 0.0,
            kinetics: None,
            electrode: None,
        });
        self.0.last_mut().unwrap()
    }
    fn gas(&mut self, n: &'static str, f: &str, h: f64, g: f64, cp: f64) -> &mut Species {
        self.add(n, Phase::Gas, f, 0, h, g, cp)
    }
    fn aq(&mut self, n: &'static str, f: &str, z: i32, h: f64, g: f64, cp: f64) -> &mut Species {
        self.add(n, Phase::Aqueous, f, z, h, g, cp)
    }
    #[allow(clippy::too_many_arguments)]
    fn solid(&mut self, n: &'static str, f: &str, h: f64, g: f64, cp: f64, vm_cm3: f64, k: SolidKinetics) {
        let s = self.add(n, Phase::Solid, f, 0, h, g, cp);
        s.vm = vm_cm3 * 1e-6;
        s.kinetics = Some(k);
    }
    fn metal(&mut self, n: &'static str, f: &str, cp: f64, vm_cm3: f64, tag: Tag, e: Electrode) {
        let s = self.add(n, Phase::Solid, f, 0, 0.0, 0.0, cp);
        s.vm = vm_cm3 * 1e-6;
        s.tags = [0; N_TAG];
        s.tags[tag as usize] = 1;
        s.electrode = Some(e);
    }
}

fn only(tags: &mut [i32; N_TAG], items: &[(Tag, i32)]) {
    *tags = [0; N_TAG];
    for &(t, n) in items {
        tags[t as usize] = n;
    }
}

/// Sal solúvel: dissolução limitada por transporte.
fn salt(k: f64, sigma: f64) -> SolidKinetics {
    SolidKinetics {
        k_acid: 0.0,
        n_acid: 1.0,
        ea_acid: 0.0,
        k_neutral: k,
        ea_neutral: 20e3,
        k_base: 0.0,
        n_base: 1.0,
        sigma,
        precipitates: true,
        s_crit: 1.2,
        d_fine: 100e-6,
        confidence: Confidence::Guess,
    }
}

/// Hidróxido/óxido pouco solúvel.
fn hydroxide(k_acid: f64, k_neutral: f64, k_base: f64, sigma: f64, precipitates: bool) -> SolidKinetics {
    SolidKinetics {
        k_acid,
        n_acid: 1.0,
        ea_acid: 30e3,
        k_neutral,
        ea_neutral: 40e3,
        k_base,
        n_base: 1.0,
        sigma,
        precipitates,
        s_crit: 3.0,
        d_fine: 0.2e-6,
        confidence: Confidence::Guess,
    }
}

impl Database {
    pub fn new() -> Self {
        use Phase::*;
        let mut b = Builder(Vec::new());

        // --- solvente e componentes primários, na ordem de preferência como espécies-mestras ---
        b.add("H2O", Liquid, "H2O", 0, -285.83, -237.13, 75.29);
        b.aq("H+", "H", 1, 0.0, 0.0, 0.0);
        b.aq("Na+", "Na", 1, -240.12, -261.91, 38.0);
        b.aq("Cl-", "Cl", -1, -167.16, -131.23, -123.0);
        b.aq("Ca2+", "Ca", 2, -542.83, -553.58, -31.5);
        b.aq("Al3+", "Al", 3, -531.0, -485.0, -128.7);
        b.aq("Cu2+", "Cu", 2, 64.77, 65.49, -23.9);
        b.aq("Zn2+", "Zn", 2, -153.89, -147.06, -26.4);
        b.aq("NH3(aq)", "NH3", 0, -80.29, -26.50, 65.4);
        only(&mut b.aq("OAc-", "C2H3O2", -1, -486.01, -369.31, 25.9).tags, &[(Tag::Ac, 1)]);
        b.aq("CO3-2", "CO3", -2, -675.23, -527.81, -290.8);
        only(&mut b.aq("H2(aq)", "H2", 0, -4.2, 17.6, 167.0).tags, &[(Tag::H0, 2)]);
        only(&mut b.aq("O2(aq)", "O2", 0, -11.7, 16.4, 234.0).tags, &[(Tag::O0, 2)]);
        only(&mut b.aq("N2(aq)", "N2", 0, -10.5, 18.2, 234.0).tags, &[(Tag::N0, 2)]);

        // --- espécies secundárias em solução ---
        b.aq("OH-", "OH", -1, -229.99, -157.24, -137.2);
        only(&mut b.aq("HOAc", "C2H4O2", 0, -485.76, -396.46, 169.7).tags, &[(Tag::Ac, 1), (Tag::H1, 1)]);
        b.aq("NH4+", "NH4", 1, -132.51, -79.31, 65.9);
        b.aq("HCO3-", "HCO3", -1, -689.93, -586.77, -35.4);
        b.aq("CO2(aq)", "CO2", 0, -413.26, -385.98, 217.0);
        b.aq("CaOH+", "CaOH", 1, -764.8, -718.4, PARTS);
        b.aq("CaHCO3+", "CaHCO3", 1, -1221.51, -1146.6, PARTS);
        b.aq("CaCO3(aq)", "CaCO3", 0, -1203.23, -1099.7, PARTS);
        b.aq("AlOH+2", "AlOH", 2, -768.76, -693.59, PARTS);
        b.aq("Al(OH)2+", "AlO2H2", 1, -990.0, -901.6, PARTS);
        b.aq("Al(OH)4-", "AlO4H4", -1, -1501.08, -1303.95, PARTS);
        b.aq("CuOH+", "CuOH", 1, -185.25, -128.83, PARTS);
        b.aq("Cu(OH)4-2", "CuO4H4", -2, -928.0, -656.4, PARTS);
        b.aq("CuCl+", "CuCl", 1, -96.0, -68.0, PARTS);
        b.aq("CuCO3(aq)", "CuCO3", 0, -610.1, -500.96, PARTS);
        b.aq("Cu(NH3)+2", "CuNH3", 2, -38.9, 15.60, PARTS);
        b.aq("Cu(NH3)2+2", "CuN2H6", 2, -142.3, -30.36, PARTS);
        b.aq("Cu(NH3)3+2", "CuN3H9", 2, -245.6, -72.97, PARTS);
        b.aq("Cu(NH3)4+2", "CuN4H12", 2, -348.5, -111.07, PARTS);
        b.aq("ZnOH+", "ZnOH", 1, -383.9, -333.05, PARTS);
        b.aq("Zn(OH)2(aq)", "ZnO2H2", 0, -625.5, -524.86, PARTS);
        b.aq("Zn(OH)3-", "ZnO3H3", -1, -871.0, -696.34, PARTS);
        b.aq("Zn(OH)4-2", "ZnO4H4", -2, -1122.0, -860.41, PARTS);
        b.aq("ZnCl+", "ZnCl", 1, -313.3, -280.7, PARTS);
        b.aq("Zn(NH3)+2", "ZnNH3", 2, -248.8, -186.17, PARTS);
        b.aq("Zn(NH3)2+2", "ZnN2H6", 2, -343.7, -225.75, PARTS);
        b.aq("Zn(NH3)3+2", "ZnN3H9", 2, -438.6, -265.72, PARTS);
        b.aq("Zn(NH3)4+2", "ZnN4H12", 2, -533.5, -303.80, PARTS);

        // --- gases ---
        b.gas("H2O(g)", "H2O", -241.82, -228.57, 33.58);
        only(&mut b.gas("H2(g)", "H2", 0.0, 0.0, 28.82).tags, &[(Tag::H0, 2)]);
        only(&mut b.gas("O2(g)", "O2", 0.0, 0.0, 29.36).tags, &[(Tag::O0, 2)]);
        only(&mut b.gas("N2(g)", "N2", 0.0, 0.0, 29.12).tags, &[(Tag::N0, 2)]);
        b.gas("CO2(g)", "CO2", -393.51, -394.36, 37.11);
        b.gas("NH3(g)", "NH3", -46.11, -16.45, 35.06);
        b.gas("HCl(g)", "HCl", -92.31, -95.30, 29.12);
        only(
            &mut b.gas("HOAc(g)", "C2H4O2", -434.84, -376.69, 63.4).tags,
            &[(Tag::Ac, 1), (Tag::H1, 1)],
        );

        // --- metais ---
        let el = |ion, z, i0_metal, beta, i0_her, film, confidence| Electrode {
            ion, z, i0_metal, beta, i0_her, film, confidence,
        };
        use Confidence::*;
        b.metal("Zn", "Zn", 25.4, 9.16, Tag::Zn0, el("Zn2+", 2, 0.1, 1.5, 3.2e-7, None, Correlated));
        b.metal("Cu", "Cu", 24.4, 7.11, Tag::Cu0, el("Cu2+", 2, 0.1, 1.5, 1.0e-3, None, Correlated));
        b.metal(
            "Al", "Al", 24.4, 10.0, Tag::Al0,
            el("Al3+", 3, 0.1, 1.5, 1.0e-4, Some(("Al2O3(filme)", 1.2e-4)), Guess),
        );
        b.metal("Ca", "Ca", 25.3, 26.2, Tag::Ca0, el("Ca2+", 2, 1.0, 1.0, 1.0e-4, None, Guess));
        b.metal("Na", "Na", 28.2, 23.7, Tag::Na0, el("Na+", 1, 100.0, 0.5, 1.0e-4, None, Guess));

        // --- sólidos iônicos ---
        let calcite = SolidKinetics {
            k_acid: 0.501,
            n_acid: 1.0,
            ea_acid: 14.4e3,
            k_neutral: 1.55e-6,
            ea_neutral: 23.5e3,
            k_base: 0.0,
            n_base: 1.0,
            sigma: 2.0,
            precipitates: true,
            s_crit: 10.0,
            d_fine: 1e-6,
            confidence: Measured,
        };
        b.solid("CaCO3", "CaCO3", -1208.45, -1129.79, 81.88, 36.93, calcite);
        b.solid("Ca(OH)2", "CaO2H2", -986.09, -897.70, 87.49, 33.1, SolidKinetics { d_fine: 5e-6, ..hydroxide(0.5, 1e-3, 0.0, 3.0, true) });
        b.solid("CaO", "CaO", -635.09, -604.03, 42.8, 16.8, hydroxide(0.5, 1e-2, 0.0, 2.0, false));
        b.solid("CaCl2", "CaCl2", -795.8, -748.1, 72.6, 51.6, salt(0.1, 3.0));
        b.solid("NaCl", "NaCl", -411.15, -384.14, 50.5, 27.0, salt(0.05, 2.0));
        b.solid("NaOH", "NaOH", -425.61, -379.49, 59.5, 18.8, salt(0.1, 2.0));
        b.solid("NaHCO3", "NaHCO3", -948.75, -851.0, 87.6, 38.2, salt(0.02, 2.0));
        b.solid("Na2CO3", "Na2CO3", -1128.77, -1044.44, 112.3, 41.9, salt(0.03, 3.0));
        b.solid("NH4Cl", "NH4Cl", -314.43, -202.87, 84.1, 35.0, salt(0.05, 2.0));
        b.solid("AlCl3", "AlCl3", -704.2, -628.8, 91.8, 53.8, SolidKinetics { precipitates: false, ..salt(0.1, 4.0) });
        b.solid("CuCl2", "CuCl2", -220.1, -175.7, 71.9, 39.5, SolidKinetics { precipitates: false, ..salt(0.1, 3.0) });
        b.solid("ZnCl2", "ZnCl2", -415.05, -369.40, 71.3, 46.9, SolidKinetics { precipitates: false, ..salt(0.1, 3.0) });
        b.solid("Al(OH)3", "AlO3H3", -1276.0, -1134.7, 93.1, 32.0, hydroxide(1e-3, 1e-6, 1e-3, 4.0, true));
        b.solid("Cu(OH)2", "CuO2H2", -443.0, -359.3, 95.0, 29.0, hydroxide(0.1, 1e-6, 1e-6, 3.0, true));
        b.solid("CuO", "CuO", -157.3, -129.7, 42.3, 12.6, hydroxide(1e-2, 1e-8, 1e-8, 2.0, false));
        b.solid("Zn(OH)2", "ZnO2H2", -643.25, -555.07, 72.4, 32.6, hydroxide(0.1, 1e-6, 1e-3, 3.0, true));
        b.solid("ZnO", "ZnO", -350.46, -320.48, 40.3, 14.5, hydroxide(0.05, 1e-7, 1e-4, 2.0, false));
        b.solid("ZnCO3", "ZnCO3", -812.78, -731.52, 79.7, 28.3, SolidKinetics { k_acid: 1e-2, k_neutral: 1e-7, confidence: Guess, ..calcite });

        // Filme de passivação do alumínio (~3 nm). A dissolução em forma de V com o pH é o que
        // separa "inerte em água" de "ataca em ácido e em base".
        b.solid(
            "Al2O3(filme)", "Al2O3", -1675.7, -1582.3, 79.0, 25.6,
            SolidKinetics {
                k_acid: 1e-6, n_acid: 1.0, ea_acid: 50e3,
                k_neutral: 1e-14, ea_neutral: 50e3,
                k_base: 1e-5, n_base: 1.0,
                sigma: 5.0, precipitates: false, s_crit: f64::INFINITY, d_fine: 3e-9,
                confidence: Guess,
            },
        );
        b.0.last_mut().unwrap().phase = Film;

        b.0.push(Species {
            name: "e-",
            phase: Electron,
            comp: [0; N_EL],
            tags: [0; N_TAG],
            z: -1,
            h: 0.0,
            g: 0.0,
            cp: 0.0,
            vm: 0.0,
            kinetics: None,
            electrode: None,
        });

        let mut species = b.0;
        fill_cp(&mut species);
        let index = species.iter().enumerate().map(|(i, s)| (s.name, i)).collect();
        Database { species, index }
    }

    pub fn id(&self, name: &str) -> usize {
        self.try_id(name).unwrap_or_else(|| panic!("espécie desconhecida: {name}"))
    }
    pub fn try_id(&self, name: &str) -> Option<usize> {
        self.index.get(name).copied()
    }
    pub fn get(&self, name: &str) -> &Species {
        &self.species[self.id(name)]
    }
}

impl Default for Database {
    fn default() -> Self {
        Self::new()
    }
}

fn fill_cp(sp: &mut [Species]) {
    let basis: Vec<usize> = (0..11).collect(); // H2O … CO3-2
    let tags: Vec<[i32; N_TAG]> = basis.iter().map(|&i| sp[i].tags).collect();
    let refs: Vec<&[i32; N_TAG]> = tags.iter().collect();
    for i in 0..sp.len() {
        if sp[i].cp.is_nan() {
            let c = tableau::decompose(&sp[i].tags, &refs).expect("complexo fora da base");
            sp[i].cp = c.iter().zip(&basis).map(|(&k, &j)| k as f64 * sp[j].cp).sum();
        }
    }
}
