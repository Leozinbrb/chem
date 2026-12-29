//! Portão da fase 1: constantes derivadas contra valores de literatura.

use chem::thermo::{e0, p_k};
use chem::{Database, Phase, Tag, N_TAG, T0};

fn pk(db: &Database, st: &[(&str, f64)], t: f64) -> f64 {
    let v: Vec<_> = st.iter().map(|&(n, c)| (db.get(n), c)).collect();
    // Toda reação testada precisa estar balanceada em átomos e carga.
    for e in 0..chem::N_EL {
        assert_eq!(v.iter().map(|(s, c)| s.comp[e] as f64 * c).sum::<f64>(), 0.0, "{st:?}");
    }
    assert_eq!(v.iter().map(|(s, c)| s.z as f64 * c).sum::<f64>(), 0.0, "{st:?}");
    p_k(&v, t)
}

#[test]
fn oxidacao_formal_soma_a_carga() {
    // Detecta erro de fórmula, carga ou marcador em qualquer linha da base.
    let db = Database::new();
    for s in db.species.iter().filter(|s| s.phase != Phase::Electron) {
        let q: i32 = (0..N_TAG).map(|i| Tag::oxidation(i) * s.tags[i]).sum();
        assert_eq!(q, s.z, "{}", s.name);
        assert!(s.cp.is_finite(), "{}", s.name);
    }
}

#[test]
fn constantes_de_equilibrio() {
    let db = Database::new();
    // (reação, pK de literatura, tolerância)
    let casos: &[(&[(&str, f64)], f64, f64)] = &[
        (&[("H2O", -1.), ("H+", 1.), ("OH-", 1.)], 13.995, 0.02),
        (&[("HOAc", -1.), ("H+", 1.), ("OAc-", 1.)], 4.756, 0.02),
        (&[("NH4+", -1.), ("H+", 1.), ("NH3(aq)", 1.)], 9.25, 0.03),
        (&[("CO2(aq)", -1.), ("H2O", -1.), ("H+", 1.), ("HCO3-", 1.)], 6.35, 0.04),
        (&[("HCO3-", -1.), ("H+", 1.), ("CO3-2", 1.)], 10.33, 0.03),
        (&[("CaCO3", -1.), ("Ca2+", 1.), ("CO3-2", 1.)], 8.48, 0.25),
        (&[("Ca(OH)2", -1.), ("Ca2+", 1.), ("OH-", 2.)], 5.2, 0.2),
        (&[("ZnCO3", -1.), ("Zn2+", 1.), ("CO3-2", 1.)], 10.0, 0.4),
        (&[("Zn(OH)2", -1.), ("H+", -2.), ("Zn2+", 1.), ("H2O", 2.)], -11.5, 0.4),
        (&[("Cu(OH)2", -1.), ("H+", -2.), ("Cu2+", 1.), ("H2O", 2.)], -8.67, 0.1),
        (&[("Al(OH)3", -1.), ("H+", -3.), ("Al3+", 1.), ("H2O", 3.)], -10.8, 0.1),
        (&[("Al3+", -1.), ("H2O", -1.), ("AlOH+2", 1.), ("H+", 1.)], 5.0, 0.15),
        (&[("Al3+", -1.), ("H2O", -4.), ("Al(OH)4-", 1.), ("H+", 4.)], 22.9, 0.7),
        (&[("Zn2+", -1.), ("H2O", -4.), ("Zn(OH)4-2", 1.), ("H+", 4.)], 41.2, 0.6),
        (&[("Cu2+", -1.), ("NH3(aq)", -4.), ("Cu(NH3)4+2", 1.)], -12.6, 0.5),
        (&[("Zn2+", -1.), ("NH3(aq)", -4.), ("Zn(NH3)4+2", 1.)], -9.0, 0.6),
        // Henry a 25 °C: log10(M/bar)
        (&[("CO2(g)", -1.), ("CO2(aq)", 1.)], 1.47, 0.03),
        (&[("O2(g)", -1.), ("O2(aq)", 1.)], 2.89, 0.05),
        (&[("H2(g)", -1.), ("H2(aq)", 1.)], 3.11, 0.05),
        (&[("NH3(g)", -1.), ("NH3(aq)", 1.)], -1.77, 0.1),
        (&[("HOAc(g)", -1.), ("HOAc", 1.)], -3.7, 0.35),
    ];
    for (st, lit, tol) in casos {
        let v = pk(&db, st, T0);
        assert!((v - lit).abs() <= *tol, "{st:?}: derivado {v:.3}, literatura {lit}");
    }
}

#[test]
fn dependencia_com_a_temperatura() {
    let db = Database::new();
    // pKw a 60 °C = 13,02 (CRC); a 0 °C = 14,94.
    let w: &[(&str, f64)] = &[("H2O", -1.), ("H+", 1.), ("OH-", 1.)];
    assert!((pk(&db, w, 333.15) - 13.02).abs() < 0.05);
    assert!((pk(&db, w, 273.15) - 14.94).abs() < 0.05);
    // Pressão de vapor da água: 3,17 kPa a 25 °C, 19,9 kPa a 60 °C, 101,3 kPa a 100 °C.
    let v: &[(&str, f64)] = &[("H2O", -1.), ("H2O(g)", 1.)];
    for (tc, kpa) in [(25.0, 3.17), (60.0, 19.9), (100.0, 101.3)] {
        let p = 100.0 * 10f64.powf(-pk(&db, v, tc + 273.15));
        assert!((p / kpa - 1.0).abs() < 0.015, "Psat({tc}) = {p:.2} kPa");
    }
}

#[test]
fn potenciais_padrao() {
    let db = Database::new();
    for (ion, m, z, lit) in [
        ("Zn2+", "Zn", 2, -0.762),
        ("Cu2+", "Cu", 2, 0.340),
        ("Al3+", "Al", 3, -1.676),
        ("Ca2+", "Ca", 2, -2.868),
        ("Na+", "Na", 1, -2.714),
    ] {
        let e = e0(db.get(ion), db.get(m), z, T0);
        assert!((e - lit).abs() < 0.01, "{ion}: {e:.3} V, literatura {lit}");
    }
}
