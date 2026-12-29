//! Portão da fase 3: recipientes ligados. Testes 9 e 10 do plano e os comportamentos de que dependem.

use chem::{Database, ATM, T0};
use kernel::{Ambient, Closure, Container, Coolant, Flowing, Network, SimError, Tube, Vessel};
use std::sync::Arc;

fn db() -> Arc<Database> {
    Arc::new(Database::new())
}
fn frasco(db: &Arc<Database>, v: Vessel, cl: Closure, kg: f64, solutos: &[(&str, f64)], t: f64) -> Container {
    let mut c = Container::new(db.clone(), v, Ambient::default(), cl);
    c.add_solution(kg, solutos, t).unwrap();
    c
}
/// O que nunca pode falhar, em qualquer cenário.
fn invariantes(r: &Network, ini: ([i128; chem::N_EL], i128)) {
    assert_eq!(r.inventory(), ini, "átomos ou carga não conservados");
    for i in 0..r.len() {
        let (q, nome) = r.node(i).min_amount();
        assert!(q >= 0, "nó {i}: {nome} negativo ({q})");
    }
}
fn estado(r: &Network) -> String {
    let n: Vec<String> = (0..r.len())
        .map(|i| {
            let s = r.node(i).snapshot();
            format!("[{:.1} °C {:.4} bar {:.1} mL pH {:.2}]", s.temperature - 273.15, s.pressure / 1e5,
                r.node(i).moles("H2O") * 18.069, s.ph.unwrap_or(f64::NAN))
        })
        .collect();
    format!("t={:.1}s {} passos={:?}", r.time(), n.join(" "), r.steps())
}

// ---------- 9. refluxo ----------

/// Ferve 100 mL por 15 min sob um condensador aberto em cima. Devolve a água perdida, mol.
fn refluxo(agua: Option<Coolant>) -> f64 {
    let db = db();
    let mut r = Network::new();
    let balao = r.add(frasco(&db, Vessel::round_flask_250(), Closure::Closed, 0.1, &[("Na+", 0.1), ("Cl-", 0.1)], T0), 0.0);
    let topo = Closure::Tube { diameter: 0.010, length: 0.05 };
    let mut c = Container::condenser(db.clone(), Ambient::default(), topo);
    c.set_coolant(agua);
    let cond = r.add(c, 0.12);
    let (_, desce) = r.reflux(balao, cond, 0.015).unwrap();
    r.node_mut(balao).set_heater(200.0);
    let ini = r.inventory();
    let sal = r.node(balao).moles("Na+");
    let t0 = std::time::Instant::now();
    for _ in 0..15 {
        r.advance(60.0).unwrap_or_else(|e| panic!("{e:?} em {}", estado(&r)));
    }
    invariantes(&r, ini);
    println!("água={agua:?}: {} | perdeu {:.3} mol, voltaram {:.2} mL ({:.1} s)", estado(&r), r.lost("H2O(g)"),
        r.transferred(desce).0 * 1e6, t0.elapsed().as_secs_f64());
    // O condensado é água: o sal fica no balão.
    assert!((r.node(balao).moles("Na+") / sal - 1.0).abs() < 1e-3);
    let t = r.node(balao).temperature() - 273.15;
    assert!((99.0..104.0).contains(&t), "balão a {t:.1} °C");
    r.lost("H2O(g)")
}

#[test]
fn t9_refluxo_com_e_sem_agua() {
    let com = refluxo(Some(Coolant { flow: 0.01, t_in: 288.15 }));
    let sem = refluxo(None);
    let inicial = 0.1 / 0.018015;
    assert!(com / inicial < 0.01, "com água perdeu {:.1}%", 100.0 * com / inicial);
    assert!(sem / inicial > 0.20, "sem água perdeu só {:.1}%", 100.0 * sem / inicial);
}

#[test]
fn t9_pouca_agua_nao_da_conta() {
    // 0,2 g/s aquecendo de 15 a 100 °C leva ~71 W; sobram mais de 80 W de vapor.
    let pouca = refluxo(Some(Coolant { flow: 2e-4, t_in: 288.15 }));
    assert!(pouca > 0.5, "perdeu só {pouca:.3} mol");
}

// ---------- 10. sucção reversa ----------

/// Balão fervendo, com um tubo mergulhado num béquer de água fria.
fn destilacao_sem_trava(retencao: bool) -> (Network, usize, usize, usize) {
    let db = db();
    let mut r = Network::new();
    let balao = r.add(frasco(&db, Vessel::round_flask_250(), Closure::Closed, 0.08, &[], T0), 0.0);
    let bequer = r.add(frasco(&db, Vessel::beaker_250(), Closure::Open, 0.2, &[("Na+", 0.1), ("Cl-", 0.1)], 283.15), 0.0);
    let mut t = Tube::new(balao, bequer, 6e-3, 0.4).dip_to(0.01);
    t.check = retencao;
    let tubo = r.connect(t).unwrap();
    r.node_mut(balao).set_heater(250.0);
    (r, balao, bequer, tubo)
}

#[test]
fn t10_apagar_o_bico_suga_a_agua_fria() {
    let (mut r, balao, bequer, tubo) = destilacao_sem_trava(false);
    let ini = r.inventory();
    r.advance(400.0).unwrap_or_else(|e| panic!("{e:?} em {}", estado(&r)));
    println!("fervendo: {} {:?}", estado(&r), r.flowing(tubo));
    assert!(matches!(r.flowing(tubo), Flowing::Gas(q) if q > 1e-3), "{:?}", r.flowing(tubo));
    assert!(r.events().is_empty());
    // O vapor condensou no béquer: ele esquentou.
    assert!(r.node(bequer).temperature() > 300.0);
    assert!(r.node(balao).moles("Na+") == 0.0);

    let antes = r.node(balao).moles("H2O");
    r.node_mut(balao).set_heater(0.0);
    r.trace = std::env::var("REDE_TRACE").is_ok();
    r.advance(120.0).unwrap_or_else(|e| panic!("{e:?} em {}", estado(&r)));
    println!("apagado:  {} {:?}", estado(&r), r.events());
    let e = r.events().first().expect("não houve sucção reversa");
    assert_eq!((e.edge, e.from, e.to), (tubo, bequer, balao));
    assert!(r.node(balao).moles("H2O") - antes > 2.0, "entrou só {:.2} mol", r.node(balao).moles("H2O") - antes);
    // A água sugada trouxe o sal do béquer.
    assert!(r.node(balao).moles("Na+") > 1e-3);
    // Avaliação de choque térmico: parede quente, água mais fria, longe dos 30 MPa do borossilicato.
    assert!(e.wall_excess > 20.0 && e.thermal_stress > 1e6 && e.thermal_stress < 30e6, "{e:?}");
    invariantes(&r, ini);
}

#[test]
fn t10_valvula_de_retencao_impede() {
    let (mut r, balao, _, tubo) = destilacao_sem_trava(true);
    let ini = r.inventory();
    r.advance(400.0).unwrap();
    let antes = r.node(balao).moles("H2O");
    r.node_mut(balao).set_heater(0.0);
    r.advance(600.0).unwrap_or_else(|e| panic!("{e:?} em {}", estado(&r)));
    println!("retenção: {} {:?}", estado(&r), r.flowing(tubo));
    assert!(r.events().is_empty());
    assert!(r.node(balao).moles("Na+") == 0.0);
    assert!(r.node(balao).moles("H2O") - antes < 0.1);
    // Sem por onde entrar, o balão fica em vácuo parcial.
    assert!(r.node(balao).snapshot().pressure < 0.8 * ATM);
    invariantes(&r, ini);
}

// ---------- líquido ----------

#[test]
fn sifao_iguala_os_niveis() {
    let db = db();
    let mut r = Network::new();
    let a = r.add(frasco(&db, Vessel::beaker_250(), Closure::Open, 0.25, &[("H+", 0.01), ("Cl-", 0.01)], T0), 0.0);
    let b = r.add(frasco(&db, Vessel::beaker_250(), Closure::Open, 0.05, &[], T0), 0.0);
    // Tubo baixo, já abaixo do nível alto: escoa sozinho.
    let mut t = Tube::new(a, b, 6e-3, 0.3).dip_from(0.003).dip_to(0.003);
    t.crest = Some(0.02);
    r.connect(t).unwrap();
    let ini = r.inventory();
    r.advance(300.0).unwrap_or_else(|e| panic!("{e:?} em {}", estado(&r)));
    println!("sifão: {}", estado(&r));
    assert!((r.level(a) - r.level(b)).abs() < 2e-4, "{} {}", r.level(a), r.level(b));
    // Levou ácido junto, diluído na água que já estava lá: 0,01·(100/150).
    let cl = r.node(b).moles("Cl-") / (r.node(b).moles("H2O") * 0.018015);
    assert!((cl / 0.00667 - 1.0).abs() < 0.03, "{cl}");
    invariantes(&r, ini);
}

#[test]
fn sifao_segue_bernoulli() {
    // Referência independente: ρgΔ = aQ + bQ², dΔ/dt = −2Q/S, integrada com passo de 1 ms.
    let db = db();
    let mut r = Network::new();
    let a = r.add(frasco(&db, Vessel::beaker_250(), Closure::Open, 0.25, &[], T0), 0.0);
    let b = r.add(frasco(&db, Vessel::beaker_250(), Closure::Open, 0.05, &[], T0), 0.0);
    let (d, len) = (3e-3f64, 0.5);
    let mut t = Tube::new(a, b, d, len).dip_from(0.002).dip_to(0.002);
    t.crest = Some(0.02);
    r.connect(t).unwrap();
    r.advance(0.0).unwrap();
    let rho = 0.01801528 / 1.8069e-5;
    let area = std::f64::consts::PI * d * d / 4.0;
    let ka = 128.0 * 1e-3 * len / (std::f64::consts::PI * d.powi(4));
    let kb = rho / (2.0 * area * area) * (1.5 + 0.035 * len / d);
    let s = 3.8e-3;
    let mut delta = r.level(a) - r.level(b);
    for i in 1..=60_000 {
        let q = 2.0 * rho * 9.81 * delta / (ka + (ka * ka + 4.0 * kb * rho * 9.81 * delta).sqrt());
        delta -= 2.0 * q / s * 1e-3;
        if i % 15_000 == 0 {
            r.advance(15.0).unwrap();
            let v = r.level(a) - r.level(b);
            println!("t={:.0}s Δ={:.2} mm, referência {:.2} mm", r.time(), v * 1e3, delta * 1e3);
            assert!((v - delta).abs() < 1.0e-3, "{v} {delta}");
        }
    }
}

#[test]
fn sifao_nao_comeca_sozinho() {
    let db = db();
    let mut r = Network::new();
    let a = r.add(frasco(&db, Vessel::beaker_250(), Closure::Open, 0.25, &[], T0), 0.0);
    let b = r.add(frasco(&db, Vessel::beaker_250(), Closure::Open, 0.05, &[], T0), 0.0);
    let t = r.connect(Tube::new(a, b, 6e-3, 0.3).dip_from(0.003).dip_to(0.003)).unwrap();
    r.advance(300.0).unwrap();
    assert_eq!(r.flowing(t), Flowing::Nothing);
    assert_eq!(r.transferred(t).0, 0.0);
}

#[test]
fn sifao_para_quando_a_ponta_sai_da_agua() {
    let db = db();
    let mut r = Network::new();
    let a = r.add(frasco(&db, Vessel::beaker_250(), Closure::Open, 0.25, &[], T0), 0.30);
    let b = r.add(frasco(&db, Vessel::beaker_250(), Closure::Open, 0.05, &[], T0), 0.0);
    let mut t = Tube::new(a, b, 6e-3, 0.5).dip_from(0.030);
    t.crest = Some(0.32);
    r.connect(t).unwrap();
    r.advance(120.0).unwrap_or_else(|e| panic!("{e:?} em {}", estado(&r)));
    println!("sifão exposto: {} nível {:.4}", estado(&r), r.level(a));
    assert!((r.level(a) - 0.030).abs() < 1e-3, "{}", r.level(a));
}

// ---------- gás ----------

#[test]
fn co2_borbulhado_turva_agua_de_cal() {
    // Nada aqui diz "CO2 + cal → CaCO3": o gás nasce num frasco, atravessa o tubo e precipita no outro.
    let db = db();
    let mut r = Network::new();
    let mut g = frasco(&db, Vessel::erlenmeyer_250(), Closure::Closed, 0.1, &[("H+", 0.5), ("Cl-", 0.5)], T0);
    g.add_solid("CaCO3", 0.02, 1e-3, T0).unwrap();
    let a = r.add(g, 0.0);
    let b = r.add(frasco(&db, Vessel::erlenmeyer_250(), Closure::Open, 0.1, &[("Ca2+", 0.015), ("OH-", 0.03)], T0), 0.0);
    r.connect(Tube::new(a, b, 5e-3, 0.4).dip_to(0.005)).unwrap();
    let ini = r.inventory();
    r.advance(0.0).unwrap();
    let ph0 = r.node(b).snapshot().ph.unwrap();
    r.advance(1200.0).unwrap_or_else(|e| panic!("{e:?} em {}", estado(&r)));
    println!("cal: {} CaCO3={:.2e}", estado(&r), r.node(b).moles("CaCO3"));
    assert!(r.node(b).moles("CaCO3") > 5e-4);
    // Cada CO2 absorvido consome dois OH⁻.
    assert!(ph0 - r.node(b).snapshot().ph.unwrap() > 0.1, "{ph0}");
    invariantes(&r, ini);
}

#[test]
fn pressao_se_iguala_e_valvula_isola() {
    let db = db();
    let mut r = Network::new();
    let v = || Vessel::erlenmeyer_250();
    let mut cheio = Container::new(db.clone(), v(), Ambient { p: 2.0 * ATM, ..Ambient::default() }, Closure::Closed);
    cheio.add_solution(0.05, &[], T0).unwrap();
    let a = r.add(cheio, 0.0);
    let b = r.add(frasco(&db, v(), Closure::Closed, 0.05, &[], T0), 0.0);
    let t = r.connect(Tube::new(a, b, 4e-3, 0.2)).unwrap();
    r.set_valve(t, 0.0).unwrap();
    let ini = r.inventory();
    let p = |r: &Network, i: usize| r.node(i).snapshot().pressure;
    r.advance(60.0).unwrap();
    assert!(p(&r, a) - p(&r, b) > 0.9 * ATM);
    r.set_valve(t, 0.5).unwrap();
    r.advance(60.0).unwrap_or_else(|e| panic!("{e:?} em {}", estado(&r)));
    println!("válvula: {}", estado(&r));
    assert!((p(&r, a) - p(&r, b)).abs() < 5.0, "{} {}", p(&r, a), p(&r, b));
    invariantes(&r, ini);
}

// ---------- montagem ----------

#[test]
fn montagem_invalida_e_recusada() {
    let db = db();
    let mut r = Network::new();
    let a = r.add(frasco(&db, Vessel::beaker_250(), Closure::Open, 0.1, &[], T0), 0.0);
    let b = r.add(frasco(&db, Vessel::beaker_250(), Closure::Open, 0.1, &[], T0), 0.0);
    let ruim = |x: Result<usize, SimError>| assert!(matches!(x, Err(SimError::InvalidInput(_))), "{x:?}");
    ruim(r.connect(Tube::new(a, a, 6e-3, 0.3)));
    ruim(r.connect(Tube::new(a, 7, 6e-3, 0.3)));
    ruim(r.connect(Tube::new(a, b, 0.0, 0.3)));
    ruim(r.connect(Tube::new(a, b, f64::NAN, 0.3)));
    ruim(r.connect(Tube::new(a, b, 6e-3, 0.3).dip_to(5.0)));
    ruim(r.drain(a, b, 0.01, None)); // mesma altura: não escorre
    assert!(r.set_valve(0, 1.0).is_err());
    assert!(r.disconnect(0).is_err());
    assert!(r.advance(-1.0).is_err() && r.advance(f64::NAN).is_err());
    r.advance(10.0).unwrap();
    assert_eq!(r.time(), 10.0);
}

#[test]
fn erro_num_grupo_nao_para_os_outros() {
    let db = db();
    let mut r = Network::new();
    let vazio = r.add(Container::new(db.clone(), Vessel::beaker_250(), Ambient::default(), Closure::Open), 0.0);
    let bom = r.add(frasco(&db, Vessel::beaker_250(), Closure::Open, 0.1, &[], T0), 0.0);
    r.node_mut(bom).set_heater(100.0);
    assert_eq!(r.advance(60.0), Err(SimError::NoWater));
    assert!(r.node(bom).temperature() > T0 + 5.0);
    // Pôr água conserta o frasco parado, e a rede segue.
    r.node_mut(vazio).add_solution(0.1, &[], T0).unwrap();
    r.advance(60.0).unwrap();
    assert_eq!((r.time(), r.node(vazio).time(), r.node(bom).time()), (120.0, 120.0, 120.0));
}
