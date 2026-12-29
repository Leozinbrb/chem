//! A base contra valores publicados, lidos nas fontes em dezembro de 2026:
//!
//! - W: `wateq4f.dat`, M: `minteq.v4.dat` (PHREEQC, USGS), github.com/usgs-coupled/phreeqc3
//! - CODATA Key Values for Thermodynamics, codata.info/resources/databases/key1.html
//! - Parker, NSRDS-NBS 2 (1965), tabela XXI: calores de dissolução
//! - Apêndice G de Chemistry 2e (OpenStax) e tabelas da Wikipédia que citam o CRC: sólidos e gases
//! - Martell e Smith (1976), por LibreTexts, "E4a: Stepwise Association Constants"

use chem::thermo::p_k;
use chem::{Database, T0};

type Reaction = &'static [(&'static str, f64)];
const KCAL: f64 = 4.184;

fn log_k(db: &Database, st: Reaction, t: f64) -> f64 {
    let v: Vec<_> = st.iter().map(|&(n, c)| (db.get(n), c)).collect();
    for e in 0..chem::N_EL {
        assert_eq!(v.iter().map(|(s, c)| s.comp[e] as f64 * c).sum::<f64>(), 0.0, "{st:?}");
    }
    -p_k(&v, t)
}
fn heat(db: &Database, st: Reaction) -> f64 {
    st.iter().map(|&(n, c)| c * db.get(n).h * 1e-3).sum()
}

const KW: Reaction = &[("H2O", -1.), ("OH-", 1.), ("H+", 1.)];
const HCO3: Reaction = &[("H+", -1.), ("CO3-2", -1.), ("HCO3-", 1.)];
const CO2: Reaction = &[("H+", -2.), ("CO3-2", -1.), ("CO2(aq)", 1.), ("H2O", 1.)];
const CO2_GAS: Reaction = &[("CO2(g)", -1.), ("CO2(aq)", 1.)];
const CALCITE: Reaction = &[("CaCO3", -1.), ("Ca2+", 1.), ("CO3-2", 1.)];
const NH4: Reaction = &[("NH4+", -1.), ("NH3(aq)", 1.), ("H+", 1.)];

/// log K e ΔH de reação (kJ/mol). Só tem folga maior onde as próprias fontes discordam.
#[test]
fn reacoes_a_25_graus() {
    let db = Database::new();
    // (reação, log K, folga, ΔH, folga)
    let casos: &[(Reaction, f64, f64, Option<(f64, f64)>)] = &[
        (KW, -14.0, 0.01, Some((55.81, 0.3))),                                                                              // M
        (&[("Ca2+", -1.), ("H2O", -1.), ("CaOH+", 1.), ("H+", 1.)], -12.697, 0.05, Some((64.11, 1.0))),                      // M
        (&[("Ca2+", -1.), ("HCO3-", -1.), ("CaHCO3+", 1.)], 1.106, 0.03, Some((2.69 * KCAL, 0.5))),                          // W
        (&[("Ca2+", -1.), ("CO3-2", -1.), ("CaCO3(aq)", 1.)], 3.224, 0.03, Some((3.545 * KCAL, 0.5))),                       // W
        (&[("Al3+", -1.), ("H2O", -1.), ("AlOH+2", 1.), ("H+", 1.)], -5.0, 0.02, Some((11.49 * KCAL, 0.5))),                 // W
        (&[("Al3+", -1.), ("H2O", -2.), ("Al(OH)2+", 1.), ("H+", 2.)], -10.1, 0.02, Some((26.9 * KCAL, 0.5))),               // W
        (&[("Al3+", -1.), ("H2O", -4.), ("Al(OH)4-", 1.), ("H+", 4.)], -22.7, 0.02, Some((173.24, 0.5))),                    // W, M
        (&[("Cu2+", -1.), ("H2O", -1.), ("CuOH+", 1.), ("H+", 1.)], -7.497, 0.02, Some((35.81, 0.5))),                       // M
        (&[("Cu2+", -1.), ("H2O", -4.), ("Cu(OH)4-2", 1.), ("H+", 4.)], -39.6, 0.15, None),                                  // W
        (&[("Cu2+", -1.), ("Cl-", -1.), ("CuCl+", 1.)], 0.43, 0.05, Some((8.3, 2.5))),                                       // W, M
        (&[("Cu2+", -1.), ("CO3-2", -1.), ("CuCO3(aq)", 1.)], 6.77, 0.05, None),                                             // M
        (&[("Zn2+", -1.), ("H2O", -1.), ("ZnOH+", 1.), ("H+", 1.)], -8.96, 0.02, Some((13.4 * KCAL, 0.5))),                  // W
        (&[("Zn2+", -1.), ("H2O", -2.), ("Zn(OH)2(aq)", 1.), ("H+", 2.)], -16.9, 0.02, None),                                // W
        (&[("Zn2+", -1.), ("H2O", -3.), ("Zn(OH)3-", 1.), ("H+", 3.)], -28.4, 0.02, None),                                   // W
        (&[("Zn2+", -1.), ("H2O", -4.), ("Zn(OH)4-2", 1.), ("H+", 4.)], -41.2, 0.02, None),                                  // W
        (&[("Zn2+", -1.), ("Cl-", -1.), ("ZnCl+", 1.)], 0.43, 0.03, Some((5.4, 2.5))),                                       // W, M
        (NH4, -9.252, 0.01, Some((52.0, 0.5))),                                                                             // W, M
        (HCO3, 10.329, 0.01, Some((-14.6, 0.5))),                                                                           // W, M
        (CO2, 16.681, 0.03, Some((-23.76, 0.5))),                                                                           // W, M
        (&[("H+", -1.), ("OAc-", -1.), ("HOAc", 1.)], 4.757, 0.01, Some((0.41, 0.5))),                                       // M
        (CALCITE, -8.48, 0.01, Some((-2.297 * KCAL, 0.5))),                                                                 // W, M
        (&[("Ca(OH)2", -1.), ("H+", -2.), ("Ca2+", 1.), ("H2O", 2.)], 22.8, 0.02, Some((-128.62, 0.5))),                     // W, M
        (&[("CaO", -1.), ("H+", -2.), ("Ca2+", 1.), ("H2O", 1.)], 32.699, 0.02, Some((-193.91, 0.5))),                       // M
        (&[("NaCl", -1.), ("Na+", 1.), ("Cl-", 1.)], 1.582, 0.02, Some((0.928 * KCAL, 0.2))),                                // W, Parker
        (&[("NaHCO3", -1.), ("Na+", 1.), ("HCO3-", 1.)], -0.548, 0.2, Some((3.72 * KCAL, 3.5))),                             // W
        (&[("Al(OH)3", -1.), ("H+", -3.), ("Al3+", 1.), ("H2O", 3.)], 10.8, 0.02, Some((-111.0, 2.0))),                      // W, M (amorfo)
        (&[("Cu(OH)2", -1.), ("H+", -2.), ("Cu2+", 1.), ("H2O", 2.)], 8.64, 0.05, Some((-15.25 * KCAL, 0.5))),               // W
        (&[("CuO", -1.), ("H+", -2.), ("Cu2+", 1.), ("H2O", 1.)], 7.62, 0.3, Some((-15.24 * KCAL, 0.5))),                    // W
        (&[("Zn(OH)2", -1.), ("H+", -2.), ("Zn2+", 1.), ("H2O", 2.)], 11.534, 0.1, Some((-81.8, 1.0))),                      // M (épsilon)
        (&[("ZnO", -1.), ("H+", -2.), ("Zn2+", 1.), ("H2O", 1.)], 11.14, 0.05, Some((-89.62, 1.0))),                         // W, M
        (&[("ZnCO3", -1.), ("Zn2+", 1.), ("CO3-2", 1.)], -10.0, 0.1, Some((-15.84, 1.0))),                                   // W, M
        (&[("CuCl2", -1.), ("Cu2+", 1.), ("Cl-", 2.)], 3.73, 0.02, Some((-12.32 * KCAL, 2.5))),                              // W
        (&[("ZnCl2", -1.), ("Zn2+", 1.), ("Cl-", 2.)], 7.03, 0.02, Some((-17.48 * KCAL, 0.5))),                              // W
        (CO2_GAS, -1.468, 0.01, Some((-4.776 * KCAL, 0.5))),                                                                // W
        (&[("NH3(g)", -1.), ("NH3(aq)", 1.)], 1.77, 0.02, Some((-8.17 * KCAL, 0.2))),                                        // W
        // Martell e Smith: soma das constantes por etapa
        (&[("Cu2+", -1.), ("NH3(aq)", -1.), ("Cu(NH3)+2", 1.)], 4.04, 0.1, Some((-20.0, 4.0))),
        (&[("Cu2+", -1.), ("NH3(aq)", -2.), ("Cu(NH3)2+2", 1.)], 7.47, 0.1, None),
        (&[("Cu2+", -1.), ("NH3(aq)", -3.), ("Cu(NH3)3+2", 1.)], 10.27, 0.1, None),
        // As fontes vão de 11,75 a 13,04.
        (&[("Cu2+", -1.), ("NH3(aq)", -4.), ("Cu(NH3)4+2", 1.)], 12.4, 0.65, None),
        (&[("Zn2+", -1.), ("NH3(aq)", -1.), ("Zn(NH3)+2", 1.)], 2.21, 0.02, None),
        (&[("Zn2+", -1.), ("NH3(aq)", -2.), ("Zn(NH3)2+2", 1.)], 4.50, 0.02, None),
        (&[("Zn2+", -1.), ("NH3(aq)", -3.), ("Zn(NH3)3+2", 1.)], 6.86, 0.02, None),
        (&[("Zn2+", -1.), ("NH3(aq)", -4.), ("Zn(NH3)4+2", 1.)], 8.89, 0.02, None),
    ];
    let mut fora = Vec::new();
    for &(st, k, dk, h) in casos {
        let (a, b) = (log_k(&db, st, T0), heat(&db, st));
        if (a - k).abs() > dk {
            fora.push(format!("{st:?}: log K {a:.3}, publicado {k}"));
        }
        if let Some((h, dh)) = h {
            if (b - h).abs() > dh {
                fora.push(format!("{st:?}: ΔH {b:.2}, publicado {h:.2}"));
            }
        }
    }
    assert!(fora.is_empty(), "{}", fora.join("\n"));
}

/// Expressões analíticas do WATEQ4F: A1 + A2·T + A3/T + A4·log10 T + A5/T². Confere ΔH e Cp de uma vez.
#[test]
fn constantes_entre_5_e_90_graus() {
    let db = Database::new();
    let casos: &[(&str, Reaction, [f64; 5])] = &[
        ("água", KW, [-283.971, -0.05069842, 13323.0, 102.24447, -1119669.0]),
        ("HCO3-", HCO3, [107.8871, 0.03252849, -5151.79, -38.92561, 563713.9]),
        ("CO2(aq)", CO2, [464.1965, 0.09344813, -26986.16, -165.75951, 2248628.9]),
        ("CO2(g)", CO2_GAS, [108.3865, 0.01985076, -6919.53, -40.45154, 669365.0]),
        ("calcita", CALCITE, [-171.9065, -0.077993, 2839.319, 71.595, 0.0]),
        ("NH4+", NH4, [0.6322, -0.001225, -2835.76, 0.0, 0.0]),
        ("O2", &[("O2(g)", -1.), ("O2(aq)", 1.)], [-7.5001, 7.8981e-3, 0.0, 0.0, 2.0027e5]),
    ];
    for &(nome, st, a) in casos {
        for c in [5.0, 25.0, 60.0, 90.0] {
            let t: f64 = c + 273.15;
            let lit = a[0] + a[1] * t + a[2] / t + a[3] * t.log10() + a[4] / (t * t);
            let k = log_k(&db, st, t);
            assert!((k - lit).abs() < 0.07, "{nome} a {c} °C: {k:.3}, publicado {lit:.3}");
        }
    }
}

/// Calores de dissolução, kJ/mol: Parker; o do Na2CO3 vem do artigo da Wikipédia.
#[test]
fn calores_de_dissolucao() {
    let db = Database::new();
    let casos: &[(Reaction, f64)] = &[
        (&[("NaCl", -1.), ("Na+", 1.), ("Cl-", 1.)], 0.928 * KCAL),
        (&[("NaOH", -1.), ("Na+", 1.), ("OH-", 1.)], -10.637 * KCAL),
        (&[("NH4Cl", -1.), ("NH4+", 1.), ("Cl-", 1.)], 3.533 * KCAL),
        (&[("HCl(g)", -1.), ("H+", 1.), ("Cl-", 1.)], -17.888 * KCAL),
        (&[("Na2CO3", -1.), ("Na+", 2.), ("CO3-2", 1.)], -26.7),
    ];
    for &(st, h) in casos {
        assert!((heat(&db, st) - h).abs() < 0.1, "{st:?}: {:.2}, publicado {h:.2}", heat(&db, st));
    }
}

/// ΔfH° e ΔfG° de sólidos e gases, kJ/mol. NaHCO3 e Na2CO3 só pela energia livre (ver `data.rs`).
#[test]
fn solidos_e_gases() {
    let db = Database::new();
    for (n, h, g) in [
        ("Ca(OH)2", -985.2, -897.5), ("CaO", -634.9, -603.3), ("CaCl2", -795.42, -748.81), ("NaCl", -411.2, -384.1),
        ("NaOH", -425.8, -379.7), ("NaHCO3", f64::NAN, -851.0), ("Na2CO3", f64::NAN, -1044.4), ("NH4Cl", -314.43, -202.87),
        ("AlCl3", -704.2, -628.8), ("CuCl2", -220.1, -175.7), ("ZnCl2", -415.1, -369.43), ("CuO", -157.3, -129.7),
        ("ZnO", -350.5, -320.5), ("ZnCO3", -812.78, -731.57), ("H2O(g)", -241.82, -228.59), ("CO2(g)", -393.51, -394.36),
        ("NH3(g)", -45.9, -16.5), ("HCl(g)", -92.307, -95.299), ("HOAc(g)", -434.84, -376.69),
    ] {
        let s = db.get(n);
        assert!(h.is_nan() || (s.h * 1e-3 - h).abs() < 1.0, "{n}: ΔfH {}, publicado {h}", s.h * 1e-3);
        assert!((s.g * 1e-3 - g).abs() < 1.0, "{n}: ΔfG {}, publicado {g}", s.g * 1e-3);
    }
}

/// Entalpias de formação CODATA, kJ/mol, com folga de 1 kJ/mol. Fica fora o Al3+: aqui vale −531,0 (NBS), e a
/// CODATA dá −538,4 ± 1,5. Os sais e complexos de alumínio da base são do conjunto NBS.
#[test]
fn entalpias_codata() {
    let db = Database::new();
    for (n, h) in [
        ("H2O", -285.830), ("H2O(g)", -241.826), ("OH-", -230.015), ("Na+", -240.34), ("Cl-", -167.080), ("Ca2+", -543.0),
        ("Cu2+", 64.9), ("Zn2+", -153.39), ("CaO", -634.92), ("ZnO", -350.46), ("NH3(g)", -45.94), ("NH4+", -133.26),
        ("HCO3-", -689.93), ("CO3-2", -675.23), ("CO2(g)", -393.51), ("CO2(aq)", -413.26), ("HCl(g)", -92.31),
        ("Al2O3(filme)", -1675.7),
    ] {
        let v = db.get(n).h * 1e-3;
        assert!((v - h).abs() < 1.0, "{n}: {v}, CODATA {h}");
    }
}
