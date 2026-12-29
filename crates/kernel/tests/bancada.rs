//! O que a tela faz com a rede: verter, mover, retirar, escorvar e encher recipientes que estavam vazios.

use chem::{Database, ATM, T0};
use kernel::*;
use std::sync::Arc;

fn novo(v: Vessel, kg: f64, solutos: &[(&str, f64)], t: f64) -> Container {
    let mut c = Container::new(Arc::new(Database::new()), v, Ambient::default(), Closure::Open);
    if kg > 0.0 {
        c.add_solution(kg, solutos, t).unwrap();
    }
    c
}

#[test]
fn verter_conserva_materia_e_energia() {
    let mut r = Network::new();
    let a = r.add(novo(Vessel::beaker_250(), 0.1, &[("H+", 0.1), ("Cl-", 0.1)], 340.0), 0.0);
    let b = r.add(novo(Vessel::erlenmeyer_250(), 0.05, &[("Na+", 0.1), ("OH-", 0.1)], T0), 0.0);
    r.node_mut(a).add_solid("CaCO3", 1e-9, 1e-3, T0).unwrap();
    let ini = r.inventory();
    let v = r.pour(a, b, 50e-6).unwrap();
    assert_eq!(v, 50e-6);
    r.advance(0.1).unwrap();
    assert_eq!(r.inventory(), ini);
    let (sa, sb) = (r.node(a).snapshot(), r.node(b).snapshot());
    println!("{sa:?}\n{sb:?}");
    // O que fica não muda de concentração; o que chega neutraliza e mistura o calor.
    assert!((sa.ph.unwrap() - 1.1).abs() < 0.05 && (sa.temperature - 340.0).abs() < 1.0);
    assert!((r.node(b).liquid() * 1e6 - 100.0).abs() < 1.0);
    assert!((315.0..322.0).contains(&sb.temperature), "{}", sb.temperature);
    assert!((sa.pressure / ATM - 1.0).abs() < 0.01);
}

#[test]
fn esvaziar_e_encher_um_recipiente() {
    let mut r = Network::new();
    let a = r.add(novo(Vessel::beaker_250(), 0.1, &[("Cu2+", 0.1), ("Cl-", 0.2)], T0), 0.0);
    let vazio = r.add(novo(Vessel::beaker_250(), 0.0, &[], T0), 0.0);
    // Um béquer vazio fica parado sem atrapalhar o vizinho.
    assert_eq!(r.advance(3600.0), Err(SimError::NoWater));
    assert_eq!(r.fault(vazio), Some(&SimError::NoWater));
    assert_eq!((r.fault(a), r.time()), (None, 3600.0));
    let ini = r.inventory();
    assert!((r.pour(a, vazio, 1.0).unwrap() * 1e6 - 100.2).abs() < 0.5);
    assert_eq!(r.node(a).moles("Cu2+") + r.node(a).moles("H2O"), 0.0);
    let passos = r.steps().0;
    assert_eq!(r.advance(1.0), Err(SimError::NoWater));
    // O que esteve parado segue do instante atual, sem viver a hora perdida.
    assert!(r.steps().0 - passos < 40, "{} passos", r.steps().0 - passos);
    assert_eq!(r.fault(vazio), None);
    assert_eq!(r.fault(a), Some(&SimError::NoWater));
    assert_eq!(r.inventory(), ini);
    assert!(r.node(a).snapshot().pressure > 0.9 * ATM);
    // Tampado não verte nem recebe.
    r.node_mut(a).set_closure(Closure::STOPPER);
    assert!(r.pour(vazio, a, 1e-5).is_err());
}

#[test]
fn retirar_solta_os_tubos_e_o_resto_segue() {
    let mut r = Network::new();
    let ids: Vec<_> = (0..3).map(|_| r.add(novo(Vessel::beaker_250(), 0.1, &[], T0), 0.0)).collect();
    let k = r.connect(Tube::new(ids[0], ids[1], 6e-3, 0.3)).unwrap();
    let ini = r.inventory();
    r.advance(1.0).unwrap();
    r.remove(ids[0]).unwrap();
    assert!(!r.is_connected(k));
    r.advance(10.0).unwrap();
    assert_eq!((r.node(ids[0]).time(), r.node(ids[1]).time()), (1.0, 11.0));
    assert_eq!(r.inventory(), ini);
    assert!(r.remove(ids[0]).is_err());
    assert!(r.connect(Tube::new(ids[0], ids[2], 6e-3, 0.3)).is_err());
}

#[test]
fn sifao_escorvado_segue_a_altura() {
    let mut r = Network::new();
    let mk = || novo(Vessel::beaker_250(), 0.15, &[], T0);
    let (a, b) = (r.add(mk(), 0.0), r.add(mk(), 0.0));
    let k = r.connect(Tube::new(a, b, 5e-3, 0.5).dip_from(0.005).dip_to(0.005)).unwrap();
    r.set_elevation(a, 0.05).unwrap();
    r.advance(5.0).unwrap();
    assert_eq!(r.transferred(k).0, 0.0, "sem escorvar, a água não passa da crista");
    r.prime(k).unwrap();
    r.advance(20.0).unwrap();
    let desceu = r.transferred(k).0;
    assert!(desceu > 20e-6, "{desceu}");
    // Baixar o recipiente de cima inverte o sentido, sem precisar escorvar de novo.
    r.set_elevation(a, -0.10).unwrap();
    r.advance(20.0).unwrap();
    assert!(r.transferred(k).0 < desceu - 20e-6, "{} {desceu}", r.transferred(k).0);
}

#[test]
fn condensador_nao_desce_abaixo_do_frasco() {
    let mut r = Network::new();
    let mut f = novo(Vessel::round_flask_250(), 0.1, &[], T0);
    f.set_closure(Closure::Closed);
    let f = r.add(f, 0.0);
    let db = Arc::new(Database::new());
    let c = r.add(Container::condenser(db, Ambient::default(), Closure::Open), 0.13);
    r.reflux(f, c, 0.015).unwrap();
    assert!(r.set_elevation(f, 0.2).is_err());
    r.set_elevation(c, 0.33).unwrap();
    r.set_elevation(f, 0.2).unwrap();
    r.advance(5.0).unwrap();
}

/// Despejar e tampar no mesmo instante: o ar saiu pela boca enquanto ela estava aberta, então a tampa
/// não encontra um frasco pressurizado.
#[test]
fn tampar_logo_depois_de_encher_nao_prende_o_ar_expulso() {
    let mut c = novo(Vessel::erlenmeyer_250(), 0.15, &[], T0);
    c.set_closure(Closure::STOPPER);
    c.advance(1.0).unwrap();
    assert!((c.snapshot().pressure / ATM - 1.0).abs() < 0.05, "{} atm", c.snapshot().pressure / ATM);
    assert!(c.incidents().is_empty());
}
