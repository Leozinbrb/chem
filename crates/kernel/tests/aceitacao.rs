//! Portão da fase 2: testes 1–6 e 8 do plano, um recipiente, sem UI.

use chem::{Database, El, ATM, T0};
use kernel::{Ambient, Closure, Container, Vessel};
use std::sync::Arc;

fn frasco(closure: Closure, ambient: Ambient) -> Container {
    Container::new(Arc::new(Database::new()), Vessel::erlenmeyer_250(), ambient, closure)
}
fn nitrogenio() -> Ambient {
    Ambient { oxygen: 0.0, ..Ambient::default() }
}
/// Todo cenário termina conferindo o que nunca pode falhar.
fn invariantes(c: &Container, inicial: ([i128; chem::N_EL], i128)) {
    assert_eq!(c.inventory(), inicial, "átomos ou carga não conservados");
    let (q, nome) = c.min_amount();
    assert!(q >= 0, "{nome} negativo: {q}");
}
fn resumo(nome: &str, c: &Container) {
    let s = c.snapshot();
    let (a, r) = c.steps();
    println!(
        "{nome}: t={:.0}s T={:.2}C P={:.4}bar pH={:.3} I={:.3} E={:?} | {a} passos, {r} rejeitados, {:.1} it/passo",
        s.time, s.temperature - 273.15, s.pressure / 1e5, s.ph.unwrap(), s.ionic_strength, s.potential,
        c.newton_iterations as f64 / a.max(1) as f64
    );
}

// ---------- 1. pH ----------

fn ph(solutos: &[(&str, f64)]) -> f64 {
    let mut c = frasco(Closure::Closed, nitrogenio());
    c.add_solution(0.1, solutos, T0).unwrap();
    c.settle().unwrap();
    c.snapshot().ph.unwrap()
}

#[test]
fn t1_ph_contra_padroes() {
    // Padrões primários/secundários do NIST a 25 °C, exceto onde indicado.
    for (nome, sol, lit, tol) in [
        ("HCl 0,1 m", vec![("H+", 0.1), ("Cl-", 0.1)], 1.09, 0.03),
        ("acetato 0,1/0,1 m", vec![("HOAc", 0.1), ("Na+", 0.1), ("OAc-", 0.1)], 4.65, 0.03),
        ("bicarbonato/carbonato 0,025 m", vec![("Na+", 0.075), ("HCO3-", 0.025), ("CO3-2", 0.025)], 10.01, 0.05),
        ("HOAc 0,1 m (cálculo clássico)", vec![("HOAc", 0.1)], 2.88, 0.02),
        ("NH3 0,1 m (cálculo clássico)", vec![("NH3(aq)", 0.1)], 11.12, 0.03),
        ("água pura", vec![], 7.00, 0.01),
    ] {
        let v = ph(&sol);
        println!("{nome}: {v:.3} (ref {lit})");
        assert!((v - lit).abs() <= tol, "{nome}: {v:.3} ≠ {lit}");
    }
}

#[test]
fn t1_hidroxido_de_calcio_saturado() {
    // Padrão secundário NIST: 12,45. Aqui o pH vem de dissolver o sólido até a saturação.
    let mut c = frasco(Closure::Closed, nitrogenio());
    c.add_solution(0.1, &[], T0).unwrap();
    c.add_solid("Ca(OH)2", 0.01, 20e-6, T0).unwrap();
    let ini = c.inventory();
    c.advance(3600.0).unwrap();
    resumo("Ca(OH)2", &c);
    invariantes(&c, ini);
    assert!((c.snapshot().ph.unwrap() - 12.45).abs() < 0.1);
    assert!(c.moles("Ca(OH)2") > 1e-3, "deveria sobrar sólido");
}

#[test]
fn t1_tampao_quase_sem_rejeicao() {
    // O protótipo rejeitava ~35% dos passos aqui.
    let mut c = frasco(Closure::Closed, Ambient::default());
    c.add_solution(0.1, &[("HOAc", 0.1), ("Na+", 0.1), ("OAc-", 0.1)], T0).unwrap();
    let ini = c.inventory();
    c.advance(600.0).unwrap();
    resumo("tampão", &c);
    invariantes(&c, ini);
    let (a, r) = c.steps();
    assert!((r as f64) < 0.05 * (a + r) as f64, "{r} rejeitados em {a}");
}

// ---------- 2. Titulação ----------

/// Oráculo independente: balanço de carga por bisseção, constantes de literatura, Davies próprio.
fn titulacao_oraculo(ca: f64, cb: f64) -> f64 {
    let (pka, pkw) = (4.756, 13.995);
    let mut i = 0.05;
    let mut ph = 7.0;
    for _ in 0..100 {
        let s = f64::sqrt(i);
        let g = 10f64.powf(-0.509 * (s / (1.0 + s) - 0.3 * i));
        let (mut lo, mut hi) = (0.0, 14.0);
        for _ in 0..80 {
            let m = 0.5 * (lo + hi);
            let ah = 10f64.powf(-m);
            let h = ah / g;
            let oh = 10f64.powf(-pkw) / ah / g;
            let ka = 10f64.powf(-pka) / g;
            let ac = ca * ka / (ka + ah);
            if h + cb - oh - ac > 0.0 { lo = m } else { hi = m }
            i = 0.5 * (h + cb + oh + ac);
        }
        ph = 0.5 * (lo + hi);
    }
    ph
}

#[test]
fn t2_titulacao_acido_acetico_naoh() {
    let mut pior = 0.0f64;
    for k in 0..=30 {
        let f = k as f64 * 0.05; // fração de equivalência
        let kg = 0.05 * (1.0 + f);
        let (ca, cb) = (0.1 * 0.05 / kg, 0.1 * 0.05 * f / kg);
        let mut c = frasco(Closure::Closed, nitrogenio());
        c.add_solution(0.05, &[("HOAc", 0.1)], T0).unwrap();
        c.add_solution(0.05 * f, &[("Na+", 0.1), ("OH-", 0.1)], T0).unwrap();
        c.settle().unwrap();
        // A neutralização aquece o frasco; o oráculo vale a 25 °C, então deixa-se termalizar.
        c.advance(20_000.0).unwrap();
        let s = c.snapshot();
        let ph = s.ph.unwrap();
        // Na equivalência exata a curva é quase vertical e ±0,05 de pH não mede nada útil.
        let o = titulacao_oraculo(ca, cb);
        let e = (ph - o).abs();
        println!("f={f:.2} pH={:.3} oráculo={o:.3} T={:.2}", ph, s.temperature - 273.15);
        if (f - 1.0).abs() > 1e-9 {
            pior = pior.max(e);
        } else {
            assert!(e < 0.2);
        }
    }
    println!("pior desvio {pior:.3}");
    assert!(pior < 0.05);
}

// ---------- 3. Deslocamento ----------

#[test]
fn t3_zinco_desloca_cobre() {
    let mut c = frasco(Closure::Open, Ambient::default());
    c.add_solution(0.1, &[("Cu2+", 0.1), ("Cl-", 0.2)], T0).unwrap();
    c.add_solid("Zn", 2.0 / 65.38, 1e-3, T0).unwrap();
    c.set_stir(1.0);
    let ini = c.inventory();
    c.advance(3600.0).unwrap();
    resumo("Zn+CuCl2", &c);
    println!("Cu(s)={:.5} Cu(aq)={:.2e} Zn(aq)={:.5}", c.moles("Cu"), c.dissolved(El::Cu), c.dissolved(El::Zn));
    invariantes(&c, ini);
    assert!(c.moles("Cu") > 0.0095);
    assert!(c.dissolved(El::Cu) < 1e-4);
    assert!(c.dissolved(El::Zn) > 0.0095);
}

#[test]
fn t3_cobre_nao_reage_com_hcl() {
    let mut c = frasco(Closure::Closed, nitrogenio());
    c.add_solution(0.1, &[("H+", 1.0), ("Cl-", 1.0)], T0).unwrap();
    c.add_solid("Cu", 5.0 / 63.546, 1e-3, T0).unwrap();
    let ini = c.inventory();
    c.advance(3600.0).unwrap();
    resumo("Cu+HCl", &c);
    invariantes(&c, ini);
    let h2 = c.moles("H2(g)") + c.moles("H2(aq)");
    println!("H2={h2:.2e} Cu(aq)={:.2e}", c.dissolved(El::Cu));
    assert!(h2 < 1e-7);
    assert!(c.dissolved(El::Cu) < 1e-7);
}

// ---------- 4. Impureza ----------

fn zinco_em_hcl(area_cu: f64) -> f64 {
    let mut c = frasco(Closure::Open, nitrogenio());
    c.add_solution(0.1, &[("H+", 1.0), ("Cl-", 1.0)], T0).unwrap();
    let n = 5.0 / 65.38;
    let a = c.add_solid("Zn", n, 1e-3, T0).unwrap();
    if area_cu > 0.0 {
        c.add_solid_area("Cu", 0.01 * n, area_cu * a, T0).unwrap();
    }
    let ini = c.inventory();
    c.advance(3600.0).unwrap();
    resumo(&format!("Zn+HCl, {:.0}% Cu", area_cu * 100.0), &c);
    invariantes(&c, ini);
    c.dissolved(El::Zn)
}

#[test]
fn t4_impureza_de_cobre_acelera() {
    let (puro, um, dez) = (zinco_em_hcl(0.0), zinco_em_hcl(0.01), zinco_em_hcl(0.1));
    println!("Zn dissolvido em 1 h: {puro:.2e} / {um:.2e} / {dez:.2e} mol; ganho {:.1}x e {:.1}x", um / puro, dez / puro);
    assert!(um > 5.0 * puro);
    assert!(dez > um);
}

// ---------- 5. Passivação ----------

/// H2 total produzido por folha de alumínio (0,27 g, 20 cm²) nos instantes pedidos.
fn aluminio(solutos: &[(&str, f64)], tempos: &[f64]) -> Vec<f64> {
    let mut c = frasco(Closure::Closed, nitrogenio());
    c.add_solution(0.1, solutos, T0).unwrap();
    c.add_solid_area("Al", 0.01, 20e-4, T0).unwrap();
    let ini = c.inventory();
    let mut out = vec![];
    for &t in tempos {
        c.advance(t - c.time()).unwrap();
        out.push(c.moles("H2(g)") + c.moles("H2(aq)"));
    }
    resumo("Al", &c);
    let lista: Vec<String> = out.iter().map(|x| format!("{x:.2e}")).collect();
    println!("  H2: {}  Al(s)={:.2e}", lista.join(" "), c.moles("Al"));
    invariantes(&c, ini);
    out
}

#[test]
fn t5_aluminio_passiva_em_agua_e_dissolve_em_acido_e_base() {
    let agua = aluminio(&[], &[3600.0]);
    assert!(agua[0] < 1e-6, "Al deveria ser inerte em água: {agua:?}");

    let hcl = aluminio(&[("H+", 1.0), ("Cl-", 1.0)], &[10.0, 20.0, 110.0, 120.0]);
    let (cedo, tarde) = (hcl[1] - hcl[0], hcl[3] - hcl[2]);
    println!("HCl: taxa inicial {cedo:.2e}, após indução {tarde:.2e} mol/10 s");
    assert!(tarde > 3.0 * cedo, "sem período de indução");

    let naoh = aluminio(&[("Na+", 1.0), ("OH-", 1.0)], &[600.0]);
    // Corrente de corrosão equivalente, A/m². Em NaOH 1 M a ordem de grandeza é 1e2.
    let i = naoh[0] * 2.0 * chem::FARADAY / (600.0 * 20e-4);
    println!("NaOH: {i:.0} A/m²");
    assert!((30.0..1000.0).contains(&i), "Al em NaOH: {i} A/m²");
    assert!(naoh[0] / 600.0 > 1e3 * agua[0] / 3600.0);
}

// ---------- 6. Granulometria ----------

fn calcita(d: f64) -> f64 {
    let mut c = frasco(Closure::Open, Ambient::default());
    c.add_solution(0.1, &[("H+", 0.5), ("Cl-", 0.5)], T0).unwrap();
    c.add_solid("CaCO3", 0.05, d, T0).unwrap();
    let ini = c.inventory();
    c.advance(1.0).unwrap();
    invariantes(&c, ini);
    c.dissolved(El::Ca)
}

#[test]
fn t6_taxa_inicial_inversa_ao_diametro() {
    let (lasca, meio) = (calcita(5e-3), calcita(1e-3));
    println!("CaCO3 em 1 s: 5 mm {lasca:.3e} mol, 1 mm {meio:.3e} mol, razão {:.2}", meio / lasca);
    assert!((meio / lasca - 5.0).abs() < 0.5);
}

// ---------- 8. Ebulição ----------

fn ebulicao(p: f64) -> f64 {
    let amb = Ambient { p, ..Ambient::default() };
    let mut c = Container::new(Arc::new(Database::new()), Vessel::beaker_250(), amb, Closure::Open);
    c.add_solution(0.1, &[], T0).unwrap();
    let ini = c.inventory();
    c.set_heater(400.0);
    c.advance(240.0).unwrap();
    let a = c.temperature();
    c.advance(60.0).unwrap();
    let b = c.temperature();
    resumo(&format!("ebulição a {:.2} atm", p / ATM), &c);
    println!("  água restante {:.1} g", c.moles("H2O") * 18.015);
    invariantes(&c, ini);
    // Sem ebulição, 400 W aqueceriam 70 g de água a mais de 60 K/min; patamar é ficar abaixo de 1% disso.
    assert!((a - b).abs() < 0.6, "sem patamar: {a} → {b}");
    assert!(c.moles("H2O") < 5.0);
    b - 273.15
}

#[test]
fn t8_patamar_de_ebulicao() {
    let (um, meio) = (ebulicao(ATM), ebulicao(0.5 * ATM));
    // Pontos de ebulição: 100,0 e 81,3 °C; aceita até 3 K de superaquecimento.
    assert!((100.0..103.0).contains(&um), "{um}");
    assert!((81.3..84.3).contains(&meio), "{meio}");
}
