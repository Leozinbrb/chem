//! Rastreia um cenário passo a passo: `cargo run --example diag -- <cenário> <segundos>`.
//! Encerra sozinho após 5 s de relógio, para que um passo encolhido não prenda o terminal.

use chem::{Database, El, T0};
use kernel::{Ambient, Closure, Container, Vessel};
use std::sync::Arc;
use std::time::{Duration, Instant};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let nome = a.get(1).map(String::as_str).unwrap_or("ebulicao");
    let fim: f64 = a.get(2).and_then(|x| x.parse().ok()).unwrap_or(60.0);
    let db = Arc::new(Database::new());
    let n2 = Ambient { oxygen: 0.0, ..Ambient::default() };
    let novo = |v, amb, cl| Container::new(db.clone(), v, amb, cl);
    let mut c;
    match nome {
        "al-naoh" => {
            c = novo(Vessel::erlenmeyer_250(), n2, Closure::Closed);
            c.add_solution(0.1, &[("Na+", 1.0), ("OH-", 1.0)], T0).unwrap();
            c.add_solid_area("Al", 0.01, 20e-4, T0).unwrap();
        }
        "zn-cucl2" => {
            c = novo(Vessel::erlenmeyer_250(), Ambient::default(), Closure::Open);
            c.add_solution(0.1, &[("Cu2+", 0.1), ("Cl-", 0.2)], T0).unwrap();
            c.add_solid("Zn", 2.0 / 65.38, 1e-3, T0).unwrap();
            c.set_stir(1.0);
        }
        "zn-hcl" => {
            c = novo(Vessel::erlenmeyer_250(), n2, Closure::Open);
            c.add_solution(0.1, &[("H+", 1.0), ("Cl-", 1.0)], T0).unwrap();
            c.add_solid("Zn", 5.0 / 65.38, 1e-3, T0).unwrap();
        }
        "calcita" => {
            c = novo(Vessel::erlenmeyer_250(), Ambient::default(), Closure::Open);
            c.add_solution(0.1, &[("H+", 0.5), ("Cl-", 0.5)], T0).unwrap();
            c.add_solid("CaCO3", 0.05, 1e-3, T0).unwrap();
        }
        "ebulicao" => {
            c = novo(Vessel::beaker_250(), Ambient::default(), Closure::Open);
            c.add_solution(0.1, &[], T0).unwrap();
            c.set_heater(400.0);
        }
        outro => panic!("cenário desconhecido: {outro}"),
    }
    c.trace = true;
    let t0 = Instant::now();
    while c.time() < fim && t0.elapsed() < Duration::from_secs(5) {
        if let Err(e) = c.advance_one(fim) {
            println!("ERRO {e:?}");
            break;
        }
    }
    let s = c.snapshot();
    println!("{s:?}");
    for m in ["H2(aq)", "H2(g)", "O2(aq)", "O2(g)", "N2(g)", "H2O(g)", "CO2(aq)", "CO2(g)", "Cu", "Zn", "Al", "Al2O3(filme)", "Al(OH)3", "Zn(OH)2", "CaCO3"] {
        print!("{m}={:.3e} ", c.moles(m));
    }
    println!("\nCu(aq)={:.3e} Zn(aq)={:.3e} Al(aq)={:.3e} passos={:?}", c.dissolved(El::Cu), c.dissolved(El::Zn), c.dissolved(El::Al), c.steps());
}
