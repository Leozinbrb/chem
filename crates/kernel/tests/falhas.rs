//! Portão da fase 4: teste 7 completo (NaHCO₃ + HCl, aberto × tampado) e as demais falhas mecânicas.

use chem::{Database, ATM, T0};
use kernel::*;
use std::sync::Arc;

fn frasco(v: Vessel, closure: Closure) -> Container {
    Container::new(Arc::new(Database::new()), v, Ambient::default(), closure)
}
fn invariantes(c: &Container, inicial: ([i128; chem::N_EL], i128)) {
    assert_eq!(c.inventory(), inicial, "átomos ou carga não conservados");
    let (q, nome) = c.min_amount();
    assert!(q >= 0, "{nome} negativo: {q}");
}

// ---------- 7. NaHCO3 + HCl ----------

/// 100 mL de HCl 0,5 M e 4,2 g de NaHCO₃ em pó, tampados logo depois. `None` se nada falhou.
fn efervescencia(v: Vessel, closure: Closure) -> (Container, Option<Incident>) {
    // Encher já tampado comprimiria o ar: a solução entra com o frasco aberto.
    let mut c = frasco(v, Closure::Open);
    c.add_solution(0.1, &[("H+", 0.5), ("Cl-", 0.5)], T0).unwrap();
    c.settle().unwrap();
    c.set_closure(closure);
    c.add_solid("NaHCO3", 0.05, 200e-6, T0).unwrap();
    let ini = c.inventory();
    c.advance(120.0).unwrap();
    invariantes(&c, ini);
    let s = c.snapshot();
    println!("{} {closure:?}: P={:.3} bar, CO2 perdido {:.4} mol | {:?}", c.vessel.name, s.pressure / 1e5, 0.05 - c.moles("CO2(g)") - c.dissolved(chem::El::C), c.incidents());
    let first = c.incidents().first().copied();
    (c, first)
}

#[test]
fn t7_so_o_tampado_falha() {
    // Aberto: o gás sai e nada acontece.
    let (c, falha) = efervescencia(Vessel::erlenmeyer_250(), Closure::Open);
    assert_eq!(falha, None);
    assert!((c.snapshot().pressure - ATM).abs() < 100.0);

    // Travado: rompe por flexão do fundo, perto de 0,9 bar manométrico.
    let (c, falha) = efervescencia(Vessel::erlenmeyer_250(), Closure::Closed);
    let Some(Incident { time, what: Failure::Broke { cause, gauge, stress, strength, energy } }) = falha else { panic!("{falha:?}") };
    assert_eq!(cause, Cause::Overpressure);
    assert!((0.8e5..1.0e5).contains(&gauge), "{gauge:.0} Pa");
    // O instante é localizado, e não o fim de um passo qualquer.
    assert!((stress / strength - 1.0).abs() < 0.011, "σ/resistência = {}", stress / strength);
    assert!(time > 0.0 && time < 60.0, "{time} s");
    assert!((20.0..100.0).contains(&energy), "{energy} J");
    // O conteúdo foi para a bancada e o ar, e o relógio seguiu.
    assert!(c.is_broken() && c.snapshot().broken);
    assert!(c.spilled("H2O") > 5.0 && c.moles("H2O") == 0.0);
    assert_eq!(c.time(), 120.0);

    // Rolha comum: salta antes, a 0,3 bar, e poupa o vidro.
    let (c, falha) = efervescencia(Vessel::erlenmeyer_250(), Closure::STOPPER);
    let Some(Incident { what: Failure::StopperPopped { gauge }, .. }) = falha else { panic!("{falha:?}") };
    assert!((gauge / 0.297e5 - 1.0).abs() < 0.02, "{gauge:.0} Pa");
    assert!(!c.is_broken());

    // Fundo redondo travado: a mesma pressão é membrana, e não flexão. Aguenta tudo.
    let (c, falha) = efervescencia(Vessel::round_flask_250(), Closure::Closed);
    assert_eq!(falha, None);
    assert!(c.snapshot().pressure > 4e5, "{:.0} Pa", c.snapshot().pressure);
}

#[test]
fn instante_da_ruptura_nao_depende_dos_quadros() {
    let quebra = |dt: f64| {
        let mut c = frasco(Vessel::erlenmeyer_250(), Closure::Open);
        c.add_solution(0.1, &[("H+", 0.5), ("Cl-", 0.5)], T0).unwrap();
        c.settle().unwrap();
        c.set_closure(Closure::Closed);
        c.add_solid("NaHCO3", 0.05, 200e-6, T0).unwrap();
        while c.time() < 60.0 && !c.is_broken() {
            c.advance(dt).unwrap();
        }
        assert!(c.is_broken());
        c.incidents()[0].time
    };
    let (direto, quadros) = (quebra(60.0), quebra(1.0 / 60.0));
    println!("ruptura em {direto:.2} s de uma vez, {quadros:.2} s em quadros de 1/60 s");
    assert!((direto / quadros - 1.0).abs() < 0.1);
}

// ---------- vácuo ----------

/// Ferve aberto até expulsar o ar, tampa e deixa esfriar.
fn vapor_condensado(v: Vessel) -> Container {
    let mut c = frasco(v, Closure::Open);
    c.add_solution(0.1, &[], T0).unwrap();
    c.set_heater(250.0);
    c.advance(400.0).unwrap();
    assert!(c.incidents().is_empty(), "{:?}", c.incidents());
    c.set_closure(Closure::Closed);
    c.set_heater(0.0);
    let ini = c.inventory();
    c.advance(4.0 * 3600.0).unwrap();
    invariantes(&c, ini);
    println!("{}: P={:.4} bar {:?}", c.vessel.name, c.snapshot().pressure / 1e5, c.incidents());
    c
}

#[test]
fn vacuo_implode_fundo_plano_e_nao_o_redondo() {
    let c = vapor_condensado(Vessel::erlenmeyer_250());
    let Some(Failure::Broke { cause, gauge, .. }) = c.incidents().first().map(|i| i.what) else { panic!("não quebrou") };
    assert_eq!(cause, Cause::Implosion);
    assert!(gauge < -0.8e5, "{gauge:.0} Pa");

    let c = vapor_condensado(Vessel::round_flask_250());
    assert!(!c.is_broken());
    assert!(c.snapshot().pressure < 0.1 * ATM);
}

// ---------- calor ----------

/// Água a 20 °C num frasco que saiu do forno.
fn agua_no_vidro_quente(glass: Glass, t: f64) -> Container {
    let forno = Ambient { t, humidity: 0.0, ..Ambient::default() };
    let mut c = Container::new(Arc::new(Database::new()), Vessel::beaker_250().made_of(glass), forno, Closure::Open);
    c.add_solution(0.2, &[], 293.15).unwrap();
    c.advance(1.0).unwrap();
    println!("{} a {t} K: {:?}", glass.name, c.incidents());
    c
}

#[test]
fn choque_termico_depende_do_vidro() {
    // 150 °C → 20 °C: vidro comum quebra, borossilicato não.
    let c = agua_no_vidro_quente(Glass::SODA_LIME, 423.15);
    assert!(matches!(c.incidents()[0].what, Failure::Broke { cause: Cause::Thermal, .. }));
    assert!(!agua_no_vidro_quente(Glass::BOROSILICATE, 423.15).is_broken());
    // O mesmo vidro comum a 60 °C aguenta.
    assert!(!agua_no_vidro_quente(Glass::SODA_LIME, 333.15).is_broken());
}

#[test]
fn chama_forte_quebra_vidro_comum() {
    for (glass, quebra) in [(Glass::SODA_LIME, true), (Glass::BOROSILICATE, false)] {
        let mut c = frasco(Vessel::erlenmeyer_250().made_of(glass), Closure::Open);
        c.add_solution(0.1, &[], T0).unwrap();
        c.set_heater(700.0);
        c.advance(60.0).unwrap();
        println!("{}: {:?}", glass.name, c.incidents());
        assert_eq!(c.is_broken(), quebra, "{}", glass.name);
    }
}

// ---------- transbordo ----------

#[test]
fn despejar_demais_transborda_sem_mudar_a_mistura() {
    let mut c = frasco(Vessel::beaker_250(), Closure::Open);
    c.add_solution(0.25, &[("H+", 0.1), ("Cl-", 0.1)], T0).unwrap();
    c.settle().unwrap();
    let ph = c.snapshot().ph.unwrap();
    c.add_solution(0.25, &[("H+", 0.1), ("Cl-", 0.1)], T0).unwrap();
    let ini = c.inventory();
    c.settle().unwrap();
    invariantes(&c, ini);
    let [Incident { what: Failure::Overflow { volume }, .. }] = c.incidents() else { panic!("{:?}", c.incidents()) };
    println!("transbordou {:.1} mL", volume * 1e6);
    assert!((volume * 1e6 - (500.0 * 1.003 - 0.97 * 330.0)).abs() < 1.5, "{volume}");
    assert!((c.snapshot().ph.unwrap() - ph).abs() < 1e-6);
    assert!((c.temperature() - T0).abs() < 1e-3);
    // O ar toma o lugar do que caiu: nada de vácuo.
    assert!((c.snapshot().pressure / ATM - 1.0).abs() < 0.01, "{:?}", c.snapshot());
    assert!((c.spilled("Cl-") + c.moles("Cl-") - 0.05).abs() < 1e-12);
    c.advance(60.0).unwrap();
    invariantes(&c, ini);

    // Num frasco tampado não há por onde sair: a adição é recusada e nada muda.
    let mut c = frasco(Vessel::beaker_250(), Closure::Closed);
    assert_eq!(c.add_solution(0.5, &[], T0), Err(SimError::Overfilled));
}

#[test]
fn efervescencia_transborda_so_o_bequer_cheio() {
    let derrame = |kg: f64| {
        let mut c = frasco(Vessel::beaker_250(), Closure::Open);
        c.add_solution(kg, &[("H+", 1.0), ("Cl-", 1.0)], T0).unwrap();
        c.add_solid("NaHCO3", 0.8 * kg, 100e-6, T0).unwrap();
        let ini = c.inventory();
        c.advance(60.0).unwrap();
        invariantes(&c, ini);
        let v: f64 = c.incidents().iter().map(|i| match i.what { Failure::Overflow { volume } => volume, _ => 0.0 }).sum();
        println!("{:.0} mL: transbordou {:.1} mL em {:?} passos", kg * 1e3, v * 1e6, c.steps());
        v
    };
    assert_eq!(derrame(0.1), 0.0);
    assert!(derrame(0.3) > 10e-6);
}

// ---------- rede ----------

fn gerador(r: &mut Network, v: Vessel, closure: Closure) -> NodeId {
    let mut c = frasco(v, Closure::Open);
    c.add_solution(0.1, &[("H+", 0.5), ("Cl-", 0.5)], T0).unwrap();
    c.settle().unwrap();
    c.set_closure(closure);
    c.add_solid("NaHCO3", 0.05, 200e-6, T0).unwrap();
    r.add(c, 0.0)
}

#[test]
fn quebra_na_rede_solta_o_tubo_e_o_vizinho_continua() {
    // Tubo fino entre um gerador de CO₂ travado e um balão travado: o Erlenmeyer rompe primeiro.
    let mut r = Network::new();
    let mut e = frasco(Vessel::erlenmeyer_250(), Closure::Closed);
    e.set_flaw(1);
    e.add_solution(0.1, &[("H+", 0.5), ("Cl-", 0.5)], T0).unwrap();
    e.add_solid("NaHCO3", 0.05, 200e-6, T0).unwrap();
    let e = r.add(e, 0.0);
    let mut b = frasco(Vessel::round_flask_250(), Closure::Closed);
    b.add_solution(0.1, &[("Na+", 0.1), ("Cl-", 0.1)], T0).unwrap();
    let b = r.add(b, 0.0);
    r.connect(Tube::new(e, b, 4e-3, 0.3)).unwrap();
    let ini = r.inventory();
    r.advance(300.0).unwrap();
    println!("{:?} | balão {:?}", r.incidents(), r.node(b).snapshot());
    assert_eq!(r.inventory(), ini);
    assert!(r.node(e).is_broken() && !r.node(b).is_broken());
    let v = r.incidents();
    assert_eq!((v.len(), v[0].0), (1, e));
    // O balão se esvaziou pelo tubo solto e chegou ao fim do intervalo.
    assert!((r.node(b).snapshot().pressure - ATM).abs() < 200.0);
    assert_eq!((r.node(b).time(), r.node(e).time()), (300.0, 300.0));
    // Nada mais se liga aos cacos.
    assert_eq!(r.connect(Tube::new(b, e, 4e-3, 0.3)), Err(SimError::Broken));
    assert_eq!(r.node_mut(e).add_solution(0.01, &[], T0), Err(SimError::Broken));
    r.advance(10.0).unwrap();
}

#[test]
fn rolha_salta_na_rede() {
    let mut r = Network::new();
    let e = gerador(&mut r, Vessel::erlenmeyer_250(), Closure::STOPPER);
    let b = gerador(&mut r, Vessel::round_flask_250(), Closure::Closed);
    r.connect(Tube::new(e, b, 6e-3, 0.3)).unwrap();
    let ini = r.inventory();
    r.advance(120.0).unwrap();
    println!("{:?} passos {:?}", r.incidents(), r.steps());
    assert_eq!(r.inventory(), ini);
    assert!(matches!(r.incidents()[..], [(n, Incident { what: Failure::StopperPopped { .. }, .. })] if n == e));
    // A pressão saiu pelo gargalo aberto, levando a do vizinho junto.
    assert!((r.node(b).snapshot().pressure - ATM).abs() < 500.0);
}

#[test]
fn sifao_transborda_o_frasco_de_baixo() {
    let mut r = Network::new();
    let agua = |kg: f64| {
        let mut c = frasco(Vessel::beaker_250(), Closure::Open);
        c.add_solution(kg, &[("Na+", 0.1), ("Cl-", 0.1)], T0).unwrap();
        c
    };
    let (a, b) = (r.add(agua(0.3), 0.3), r.add(agua(0.2), 0.0));
    let mut t = Tube::new(a, b, 5e-3, 0.6).dip_from(0.002);
    t.crest = Some(0.35);
    r.connect(t).unwrap();
    let ini = r.inventory();
    r.advance(200.0).unwrap();
    println!("{:?} passos {:?}", r.incidents(), r.steps());
    assert_eq!(r.inventory(), ini);
    let v: f64 = r.incidents().iter().map(|x| match x.1.what { Failure::Overflow { volume } if x.0 == b => volume, _ => 0.0 }).sum();
    // Entraram ~290 mL onde cabiam ~120.
    assert!((0.15e-3..0.19e-3).contains(&v), "{v}");
}

// ---------- resistência sorteada ----------

#[test]
fn mesma_semente_mesma_quebra() {
    let quebra = |seed: u64| {
        let mut r = Network::new();
        r.seed = seed;
        let e = gerador(&mut r, Vessel::erlenmeyer_250(), Closure::Closed);
        r.advance(120.0).unwrap();
        assert!(r.node(e).is_broken());
        r.incidents()
    };
    assert_eq!(quebra(1), quebra(1));
    assert_ne!(quebra(1), quebra(2));
    let mut c = frasco(Vessel::erlenmeyer_250().unbreakable(), Closure::Closed);
    c.add_solution(0.1, &[("H+", 0.5), ("Cl-", 0.5)], T0).unwrap();
    c.add_solid("NaHCO3", 0.05, 200e-6, T0).unwrap();
    c.advance(120.0).unwrap();
    assert!(!c.is_broken() && c.snapshot().pressure > 4e5);
}
