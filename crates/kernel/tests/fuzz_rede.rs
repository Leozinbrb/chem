//! Fuzz da rede: montagens aleatórias, inclusive absurdas, com comandos no meio da simulação.
//!
//! Exige o mesmo que o teste 11 para um recipiente: átomos e carga exatos na rede toda, nada
//! negativo, energia constante e entropia que não diminui quando a rede é isolada, e um solver que
//! sempre avança ou recusa por um limite declarado do modelo.
//!
//! `REDE_N` define o número de redes (padrão 150), `REDE_FROM` a primeira semente e `REDE_SEED` repete
//! uma só, com rastreamento.

use chem::{Database, T0};
use kernel::{Ambient, Closure, Container, Coolant, Failure, Network, SimError, Tube, Vessel};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn f(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn range(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.f()
    }
    fn log(&mut self, a: f64, b: f64) -> f64 {
        self.range(a.ln(), b.ln()).exp()
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

const SOLUTOS: &[&[(&str, f64)]] = &[
    &[("H+", 1.0), ("Cl-", 1.0)],
    &[("Na+", 1.0), ("OH-", 1.0)],
    &[("Na+", 1.0), ("HCO3-", 1.0)],
    &[("HOAc", 1.0)],
    &[("NH3(aq)", 1.0)],
    &[("Cu2+", 1.0), ("Cl-", 2.0)],
    &[("Ca2+", 1.0), ("OH-", 2.0)],
    &[("Na+", 1.0), ("Cl-", 1.0)],
];
const SOLIDOS: &[&str] = &["Zn", "Cu", "Al", "CaCO3", "Ca(OH)2", "NaHCO3", "NaOH", "Zn(OH)2"];

#[derive(Default)]
struct Stats {
    recusas: [u64; 3],
    isoladas: u64,
    passos: u64,
    rejeitados: u64,
    succoes: u64,
    /// Rolhas que saltaram, quebras, transbordos.
    falhas: [u64; 3],
    pior_ds: (f64, u64),
    pior_du: (f64, u64),
}

fn cenario(db: &Arc<Database>, seed: u64, verbose: bool) -> Result<Stats, String> {
    let mut r = Rng(seed.wrapping_mul(0x1234_5678_9ABC_DEF1) ^ 0x55);
    let isolada = r.f() < 0.35;
    let mut rede = Network::new();
    rede.seed = seed;
    // Metade das redes não quebra, para que a pressão alta continue coberta.
    let fragil = seed % 2 == 1;
    let mut desc = format!("isolada={isolada}");
    let nv = 2 + r.below(3);
    for i in 0..nv {
        let cond = !isolada && i > 0 && r.f() < 0.25;
        let closure = match r.below(4) {
            _ if isolada => Closure::Closed,
            0 => Closure::Open,
            1 => Closure::Tube { diameter: 6e-3, length: 0.1 },
            2 => Closure::STOPPER,
            _ => Closure::Closed,
        };
        let amb = Ambient::default();
        let mut c;
        if cond {
            c = Container::condenser(db.clone(), amb, closure);
            if r.f() < 0.7 {
                c.set_coolant(Some(Coolant { flow: r.log(1e-4, 3e-2), t_in: 288.0 }));
            }
            desc += &format!("\n    {i}: condensador {closure:?}");
        } else {
            let mut v = [Vessel::erlenmeyer_250(), Vessel::beaker_250(), Vessel::round_flask_250()][r.below(3)].clone();
            if isolada {
                v = v.adiabatic();
            }
            c = Container::new(db.clone(), v, amb, closure);
            let kg = if r.f() < 0.3 { r.range(0.2, 0.285) } else { r.range(0.01, 0.2) };
            c.add_solution(kg, &[], r.range(278.0, 360.0)).unwrap();
            desc += &format!("\n    {i}: {} {closure:?} {kg:.3} kg", c.vessel.name);
            for _ in 0..r.below(3) {
                let s = SOLUTOS[r.below(SOLUTOS.len())];
                let m = r.log(1e-4, 1.0);
                desc += &format!(" + {m:.1e} m {}", s[0].0);
                s.iter().for_each(|(n, k)| c.add_mol(n, k * m * kg, T0).unwrap());
            }
            if r.f() < 0.4 {
                let s = SOLIDOS[r.below(SOLIDOS.len())];
                let (n, d) = (r.log(1e-4, 2e-2), r.log(5e-5, 3e-3));
                desc += &format!(" + {n:.1e} mol {s} {:.0} µm", d * 1e6);
                c.add_solid(s, n, d, T0).unwrap();
            }
            if !isolada && r.f() < 0.5 {
                let w = r.range(20.0, 300.0);
                desc += &format!(" aquece {w:.0} W");
                c.set_heater(w);
            }
        }
        if !fragil {
            c.vessel = c.vessel.clone().unbreakable();
        }
        let z = if cond { r.range(0.08, 0.2) } else if isolada { 0.0 } else { [0.0, 0.0, 0.1, 0.3][r.below(4)] };
        rede.add(c, z);
        if cond {
            let alvo = r.below(i);
            if rede.reflux(alvo, i, r.range(0.008, 0.02)).is_ok() {
                desc += &format!(" refluxo sobre {alvo}");
            }
        }
    }
    let mut tubos = vec![];
    for k in 0..1 + r.below(nv) {
        // Os primeiros ligam em corrente; os demais caem onde caírem.
        let a = if k + 1 < nv { k } else { r.below(nv) };
        let b = if k + 1 < nv { k + 1 } else { r.below(nv) };
        let mut t = Tube::new(a, b, r.log(1.5e-3, 1.2e-2), r.range(0.05, 1.0));
        if r.f() < 0.5 {
            t = t.dip_to(r.range(0.0, 0.05));
        }
        if r.f() < 0.3 {
            t = t.dip_from(r.range(0.0, 0.05));
        }
        if r.f() < 0.3 {
            t.crest = Some(r.range(0.0, 0.1));
        }
        t.check = r.f() < 0.15;
        if let Ok(id) = rede.connect(t) {
            desc += &format!("\n    tubo {id}: {a}→{b} Ø{:.1} mm {:?}/{:?} crista {:?} retenção {}", t.diameter * 1e3, t.from_height, t.to_height, t.crest, t.check);
            tubos.push(id);
        }
    }
    if verbose {
        println!("{desc}");
        rede.trace = true;
    }
    let mut st = Stats { isoladas: isolada as u64, ..Stats::default() };
    let erro = |rede: &Network, m: String| {
        let n: Vec<String> = (0..rede.len()).map(|i| { let s = rede.node(i).snapshot(); format!("[{:.1} K {:.3e} Pa {:.3} mol]", s.temperature, s.pressure, rede.node(i).moles("H2O")) }).collect();
        format!("t={:.3}: {m} {}\n    {desc}", rede.time(), n.join(" "))
    };
    match rede.advance(0.0) {
        Err(SimError::TooConcentrated) => { st.recusas[1] = 1; return Ok(st); }
        Err(e) => return Err(erro(&rede, format!("{e:?} ao montar"))),
        Ok(()) => {}
    }
    let mut ini = rede.inventory();
    let (mut s0, u0) = (rede.entropy(), rede.energy());
    for etapa in 0..20 {
        let dt = r.log(0.05, 40.0);
        // Válvulas mudam até em rede isolada: não trocam nada com o exterior.
        if etapa > 0 && r.f() < 0.25 && !tubos.is_empty() {
            let k = tubos[r.below(tubos.len())];
            let x = if r.f() < 0.4 { 0.0 } else { r.f() };
            if verbose { println!("## válvula {k} em {x:.2}"); }
            // Só pode falhar se o tubo caiu com um recipiente quebrado.
            let caiu = (0..rede.len()).any(|i| rede.node(i).is_broken());
            assert!(rede.set_valve(k, x).is_ok() || caiu);
        }
        if !isolada && r.f() < 0.25 {
            let i = r.below(nv);
            let w = if r.f() < 0.5 { 0.0 } else { r.range(-30.0, 300.0) };
            if verbose { println!("## nó {i} a {w:.0} W"); }
            rede.node_mut(i).set_heater(w);
        }
        if !isolada && r.f() < 0.12 {
            // Reagente novo no meio: pode trazer elementos que a rede ainda não conhecia.
            let i = r.below(nv);
            let s = SOLUTOS[r.below(SOLUTOS.len())];
            let m = r.log(1e-3, 1.0);
            if verbose { println!("## nó {i} recebe 5 g de {m:.1e} m {}", s[0].0); }
            let sol: Vec<(&str, f64)> = s.iter().map(|(n, k)| (*n, k * m)).collect();
            if rede.node_mut(i).add_solution(0.005, &sol, T0).is_ok() {
                ini = rede.inventory();
            }
        }
        if r.f() < 0.05 && tubos.len() > 1 {
            let k = tubos.swap_remove(r.below(tubos.len()));
            if verbose { println!("## arranca o tubo {k}"); }
            rede.disconnect(k).unwrap();
        }
        match rede.advance(dt) {
            Ok(()) => {}
            Err(SimError::NoWater) => { st.recusas[0] = 1; break; }
            Err(SimError::TooConcentrated) => { st.recusas[1] = 1; break; }
            Err(SimError::Overfilled) => { st.recusas[2] = 1; break; }
            Err(e) => return Err(erro(&rede, format!("{e:?}"))),
        }
        if rede.inventory() != ini {
            return Err(erro(&rede, "átomos ou carga não conservados".into()));
        }
        let cacos = (0..rede.len()).any(|i| rede.node(i).is_broken());
        for i in 0..rede.len() {
            let c = rede.node(i);
            let gauge = c.snapshot().pressure - c.ambient.p;
            if fragil && !c.is_broken() && c.vessel.wall.pressure_stress(gauge) > c.strength() {
                return Err(erro(&rede, format!("nó {i} inteiro acima da resistência")));
            }
            if (c.time() - rede.time()).abs() > 1e-9 * rede.time() {
                return Err(erro(&rede, format!("nó {i} ficou em t={}", c.time())));
            }
            let (q, nome) = rede.node(i).min_amount();
            if q < 0 {
                return Err(erro(&rede, format!("nó {i}: {nome} negativo ({q})")));
            }
            let t = rede.node(i).temperature();
            if !(200.0..700.0).contains(&t) {
                return Err(erro(&rede, format!("nó {i} a {t} K")));
            }
        }
        let (a, rej) = rede.steps();
        if a + rej > 20_000 {
            return Err(erro(&rede, format!("passos demais: {a}+{rej}")));
        }
        if verbose {
            println!("-- t={:.3} S={:.6} U={:.6}", rede.time(), rede.entropy(), rede.energy());
        }
        // Um recipiente quebrado entrega o conteúdo ao exterior: a rede deixa de ser isolada.
        if isolada && !cacos {
            let s = rede.entropy();
            if s - s0 < st.pior_ds.0 {
                st.pior_ds = (s - s0, seed);
            }
            s0 = s;
            let du = (rede.energy() - u0).abs();
            if du > st.pior_du.0 {
                st.pior_du = (du, seed);
            }
        }
    }
    (st.passos, st.rejeitados) = rede.steps();
    st.succoes = rede.events().len() as u64;
    for (_, i) in rede.incidents() {
        st.falhas[match i.what { Failure::StopperPopped { .. } => 0, Failure::Broke { .. } => 1, Failure::Overflow { .. } => 2 }] += 1;
    }
    // A energia potencial da água não entra no balanço: baixar 100 mL por 7 cm são 0,07 J, ou 2e-4 J/K.
    if st.pior_ds.0 < -3e-4 {
        return Err(erro(&rede, format!("entropia caiu {:.2e} J/K", st.pior_ds.0)));
    }
    if st.pior_du.0 > 1e-3 {
        return Err(erro(&rede, format!("energia derivou {:.2e} J", st.pior_du.0)));
    }
    Ok(st)
}

#[test]
fn redes_aleatorias() {
    let db = Arc::new(Database::new());
    if let Some(s) = std::env::var("REDE_SEED").ok().and_then(|s| s.parse().ok()) {
        let r = cenario(&db, s, true).map_err(|e| println!("ERRO {e}")).unwrap();
        println!("{} passos, {} rejeitados, menor ΔS {:.2e}, deriva de U {:.2e}, recusas {:?}", r.passos, r.rejeitados, r.pior_ds.0, r.pior_du.0, r.recusas);
        return;
    }
    let var = |k: &str, d: u64| std::env::var(k).ok().and_then(|s| s.parse().ok()).unwrap_or(d);
    let (n, from) = (var("REDE_N", 150), var("REDE_FROM", 0));
    let next = AtomicU64::new(from);
    let falhas = Mutex::new(Vec::new());
    let lentas = Mutex::new(Vec::new());
    let total = Mutex::new(Stats::default());
    let threads = std::thread::available_parallelism().map_or(4, |x| x.get()).saturating_sub(1).max(1);
    let t0 = std::time::Instant::now();
    std::panic::set_hook(Box::new(|_| {}));
    // Quem roda em cada thread: uma rede que não termina derruba o teste denunciando a semente.
    let agora: Vec<Mutex<Option<(u64, std::time::Instant)>>> = (0..threads).map(|_| Mutex::new(None)).collect();
    let feitas = AtomicU64::new(0);
    std::thread::scope(|sc| {
        sc.spawn(|| {
            while feitas.load(Ordering::Relaxed) < n {
                std::thread::sleep(std::time::Duration::from_millis(50));
                let presas: Vec<u64> = agora.iter().filter_map(|a| *a.lock().unwrap()).filter(|a| a.1.elapsed().as_secs() >= 10).map(|a| a.0).collect();
                // Só desiste quando não resta nenhuma thread útil, ou quando só faltam as presas.
                if !presas.is_empty() && presas.len() as u64 >= (n - feitas.load(Ordering::Relaxed)).min(threads as u64) {
                    println!("redes que não terminam em 10 s: {presas:?}, {} de {n} feitas", feitas.load(Ordering::Relaxed));
                    falhas.lock().unwrap().iter().take(10).for_each(|(s, e): &(u64, String)| println!("  semente {s}: {e}"));
                    std::process::exit(1);
                }
            }
        });
        for th in 0..threads {
            let (agora, feitas, next, lentas, total, falhas, db) = (&agora, &feitas, &next, &lentas, &total, &falhas, &db);
            sc.spawn(move || loop {                let s = next.fetch_add(1, Ordering::Relaxed);
                if s >= from + n {
                    break;
                }
                let t1 = std::time::Instant::now();
                *agora[th].lock().unwrap() = Some((s, t1));
                let r = std::panic::catch_unwind(|| cenario(db, s, false)).unwrap_or_else(|p| {
                    let m = p.downcast_ref::<String>().cloned().or_else(|| p.downcast_ref::<&str>().map(|x| x.to_string()));
                    Err(format!("panic: {m:?}"))
                });
                *agora[th].lock().unwrap() = None;
                feitas.fetch_add(1, Ordering::Relaxed);
                lentas.lock().unwrap().push((t1.elapsed().as_secs_f64(), s));
                match r {
                    Ok(x) => {
                        let mut t = total.lock().unwrap();
                        (0..3).for_each(|i| t.recusas[i] += x.recusas[i]);
                        (0..3).for_each(|i| t.falhas[i] += x.falhas[i]);
                        t.isoladas += x.isoladas;
                        t.passos += x.passos;
                        t.rejeitados += x.rejeitados;
                        t.succoes += x.succoes;
                        if x.pior_ds.0 < t.pior_ds.0 { t.pior_ds = x.pior_ds; }
                        if x.pior_du.0 > t.pior_du.0 { t.pior_du = x.pior_du; }
                    }
                    Err(e) => falhas.lock().unwrap().push((s, e)),
                }
            });
        }
    });
    let _ = std::panic::take_hook();
    let t = total.into_inner().unwrap();
    let mut f = falhas.into_inner().unwrap();
    f.sort();
    let mut l = lentas.into_inner().unwrap();
    l.sort_by(|a, b| b.0.total_cmp(&a.0));
    println!(
        "{n} redes em {:.1} s ({threads} threads): {} falhas, {} isoladas, secaram/salmoura/encheram {:?}, rolhas/quebras/transbordos {:?}, {} entradas de líquido | {} passos, {:.1}% rejeitados | menor ΔS {:.1e} J/K (semente {}), maior deriva de U {:.1e} J (semente {}) | mais lentas {:.1?}",
        t0.elapsed().as_secs_f64(), f.len(), t.isoladas, t.recusas, t.falhas, t.succoes, t.passos,
        100.0 * t.rejeitados as f64 / (t.passos + t.rejeitados).max(1) as f64,
        t.pior_ds.0, t.pior_ds.1, t.pior_du.0, t.pior_du.1, &l[..l.len().min(3)]
    );
    for (s, e) in f.iter().take(10) {
        println!("  semente {s}: {e}");
    }
    assert!(f.is_empty(), "{} de {n} redes falharam", f.len());
}
