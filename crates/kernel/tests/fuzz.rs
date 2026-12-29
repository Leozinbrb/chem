//! Teste 11: misturas aleatórias, inclusive absurdas, contra o que nunca pode ser violado.
//!
//! - átomos e carga: igualdade exata, em inteiros;
//! - nenhuma quantidade negativa;
//! - sistema isolado: energia constante e entropia que não diminui, conferidas a cada passo;
//! - o solver sempre avança, até o fim ou até sair do domínio do modelo (sem água líquida, ou
//!   salmoura concentrada demais), e esses casos são contados.
//!
//! `FUZZ_N` define o número de cenários (padrão 400), `FUZZ_FROM` a primeira semente e `FUZZ_SEED`
//! repete um único cenário, com rastreamento.

use chem::{Database, T0};
use kernel::{Ambient, Closure, Container, Failure, SimError, Vessel};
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
        (self.range(a.ln(), b.ln())).exp()
    }
    fn pick<'a, T>(&mut self, v: &'a [T]) -> &'a T {
        &v[(self.next() % v.len() as u64) as usize]
    }
}

const SOLUTOS: &[&[(&str, f64)]] = &[
    &[("H+", 1.0), ("Cl-", 1.0)],
    &[("Na+", 1.0), ("OH-", 1.0)],
    &[("Na+", 1.0), ("HCO3-", 1.0)],
    &[("Na+", 2.0), ("CO3-2", 1.0)],
    &[("HOAc", 1.0)],
    &[("Na+", 1.0), ("OAc-", 1.0)],
    &[("NH3(aq)", 1.0)],
    &[("NH4+", 1.0), ("Cl-", 1.0)],
    &[("Cu2+", 1.0), ("Cl-", 2.0)],
    &[("Zn2+", 1.0), ("Cl-", 2.0)],
    &[("Ca2+", 1.0), ("Cl-", 2.0)],
    &[("Al3+", 1.0), ("Cl-", 3.0)],
    &[("Na+", 1.0), ("Cl-", 1.0)],
];
const SOLIDOS: &[&str] = &[
    "Zn", "Cu", "Al", "Ca", "Na", "CaCO3", "Ca(OH)2", "CaO", "CaCl2", "NaCl", "NaOH", "NaHCO3",
    "Na2CO3", "NH4Cl", "AlCl3", "CuCl2", "ZnCl2", "Al(OH)3", "Cu(OH)2", "CuO", "Zn(OH)2", "ZnO", "ZnCO3",
];

#[derive(Default)]
struct Stats {
    /// Cenários interrompidos por falta de água líquida.
    dry: u64,
    /// Cenários interrompidos por salmoura concentrada demais para o modelo.
    brine: u64,
    isolated: u64,
    steps: u64,
    rejected: u64,
    worst_ds: f64,
    /// Cenário do pior ΔS, para poder repeti-lo.
    worst_seed: u64,
    worst_du: f64,
    /// Rolhas que saltaram, quebras, transbordos.
    falhas: [u64; 3],
}

fn cenario(db: &Arc<Database>, seed: u64, verbose: bool) -> Result<Stats, String> {
    let mut r = Rng(seed.wrapping_mul(0x1234_5678_9ABC_DEF1));
    let isolado = r.f() < 0.4;
    let closure = if isolado {
        Closure::Closed
    } else {
        *r.pick(&[
            Closure::Open,
            Closure::Closed,
            Closure::Tube { diameter: 6e-3, length: 0.3 },
            Closure::STOPPER,
        ])
    };
    let mut v = if r.f() < 0.5 { Vessel::erlenmeyer_250() } else { Vessel::beaker_250() };
    if isolado {
        v = v.adiabatic();
    }
    // Metade não quebra, para que a química a alta pressão continue coberta.
    if seed % 2 == 0 {
        v = v.unbreakable();
    }
    let amb = Ambient { p: r.range(0.5, 1.05) * chem::ATM, oxygen: *r.pick(&[0.0, 0.21]), ..Ambient::default() };
    let mut c = Container::new(db.clone(), v, amb, closure);
    c.set_flaw(seed);
    // Até 299 mL: o Erlenmeyer tampado recusa mais de 300,7 mL.
    let kg = if r.f() < 0.25 { r.range(0.2, 0.298) } else { r.range(0.02, 0.2) };
    let mut desc = format!("{closure:?} isolado={isolado} água={kg:.3} kg");
    c.add_solution(kg, &[], r.range(278.0, 350.0)).unwrap();
    for _ in 0..r.next() % 4 {
        let s = r.pick(SOLUTOS);
        let m = r.log(1e-5, 1.0);
        desc += &format!(" + {m:.2e} m {}", s.iter().map(|x| x.0).collect::<Vec<_>>().join("/"));
        for (n, k) in s.iter() {
            c.add_mol(n, k * m * kg, T0).unwrap();
        }
    }
    for _ in 0..r.next() % 4 {
        let s = *r.pick(SOLIDOS);
        let n = r.log(1e-5, if s == "Na" || s == "Ca" { 5e-3 } else { 3e-2 });
        let d = r.log(2e-5, 5e-3);
        desc += &format!(" + {n:.2e} mol {s} ({:.0} µm)", d * 1e6);
        c.add_solid(s, n, d, T0).unwrap();
    }
    c.set_stir(r.f());
    if !isolado && r.f() < 0.4 {
        let w = r.range(20.0, 250.0);
        desc += &format!(" aquecido a {w:.0} W");
        c.set_heater(w);
    }
    if verbose {
        println!("{desc}");
        c.trace = true;
    }
    let ini = c.inventory();
    let mut st = Stats { isolated: isolado as u64, ..Stats::default() };
    let erro = |c: &Container, m: String| format!("t={:.4e}: {m} (água {:.2e} mol, I={:.1} m, T={:.0} K, P={:.2e} Pa)\n    {desc}", c.time(), c.moles("H2O"), c.snapshot().ionic_strength, c.temperature(), c.snapshot().pressure);

    c.settle().map_err(|e| erro(&c, format!("{e:?} ao misturar")))?;
    let (mut s0, u0) = (c.entropy(), c.energy());
    let fim = 400.0;
    while c.time() < fim * (1.0 - 1e-12) {
        match c.advance_one(fim) {
            Ok(()) => {}
            // Saiu do domínio do modelo: o kernel recusa-se a continuar. Os invariantes valeram até aqui.
            Err(SimError::NoWater) => {
                st.dry = 1;
                break;
            }
            Err(SimError::TooConcentrated) => {
                st.brine = 1;
                break;
            }
            Err(e) => return Err(erro(&c, format!("{e:?}"))),
        }
        let (a, rej) = c.steps();
        if a + rej > 6000 {
            return Err(erro(&c, format!("passos demais: {a} aceitos, {rej} rejeitados")));
        }
        if c.inventory() != ini {
            return Err(erro(&c, "átomos ou carga não conservados".into()));
        }
        if c.is_broken() {
            break;
        }
        let gauge = c.snapshot().pressure - c.ambient.p;
        if !c.vessel.wall.unbreakable && c.vessel.wall.pressure_stress(gauge) > c.strength() {
            return Err(erro(&c, "vidro inteiro acima da resistência".into()));
        }
        let (q, nome) = c.min_amount();
        if q < 0 {
            return Err(erro(&c, format!("{nome} negativo: {q}")));
        }
        // Resíduo na dupla camada: um eletrodo real guarda ~1e-10 mol/cm² de carga; exige-se mil
        // vezes menos que isso (1e-13 mol).
        if c.surface_charge().abs() > 100_000_000 {
            return Err(erro(&c, format!("carga no metal: {} quanta", c.surface_charge())));
        }
        let t = c.temperature();
        if !(200.0..700.0).contains(&t) {
            return Err(erro(&c, format!("temperatura absurda: {t}")));
        }
        if isolado {
            let s = c.entropy();
            st.worst_ds = st.worst_ds.min(s - s0);
            s0 = s;
            st.worst_du = st.worst_du.max((c.energy() - u0).abs());
        }
    }
    for i in c.incidents() {
        st.falhas[match i.what { Failure::StopperPopped { .. } => 0, Failure::Broke { .. } => 1, Failure::Overflow { .. } => 2 }] += 1;
    }
    let (a, rej) = c.steps();
    st.steps = a;
    st.rejected = rej;
    // Tolerâncias: ~1e-8 da troca típica de um cenário (≈ 10 J/K e ≈ 1e4 J).
    if st.worst_ds < -1e-6 {
        return Err(erro(&c, format!("entropia caiu {:.2e} J/K num passo", st.worst_ds)));
    }
    if st.worst_du > 1e-4 {
        return Err(erro(&c, format!("energia derivou {:.2e} J", st.worst_du)));
    }
    Ok(st)
}

#[test]
fn t11_misturas_aleatorias() {
    let db = Arc::new(Database::new());
    if let Some(s) = std::env::var("FUZZ_SEED").ok().and_then(|s| s.parse().ok()) {
        let r = cenario(&db, s, true).map_err(|e| println!("{e}")).unwrap();
        println!("{} passos, {} rejeitados, menor ΔS {:.2e} J/K, deriva de U {:.2e} J", r.steps, r.rejected, r.worst_ds, r.worst_du);
        return;
    }
    let var = |k: &str, d: u64| std::env::var(k).ok().and_then(|s| s.parse().ok()).unwrap_or(d);
    let (n, from) = (var("FUZZ_N", 400), var("FUZZ_FROM", 0));
    let end = from + n;
    let next = AtomicU64::new(from);
    let falhas = Mutex::new(Vec::new());
    let total = Mutex::new((Stats::default(), Vec::new()));
    let threads = std::thread::available_parallelism().map_or(4, |x| x.get()).saturating_sub(1).max(1);
    let t0 = std::time::Instant::now();
    std::panic::set_hook(Box::new(|_| {}));
    // Quem está rodando em cada thread, para que um travamento denuncie a própria semente.
    let agora: Vec<Mutex<Option<(u64, std::time::Instant)>>> = (0..threads).map(|_| Mutex::new(None)).collect();
    std::thread::scope(|sc| {
        sc.spawn(|| {
            let mut vistos = vec![];
            while next.load(Ordering::Relaxed) < end + threads as u64 {
                std::thread::sleep(std::time::Duration::from_millis(100));
                for a in &agora {
                    if let Some((s, t)) = *a.lock().unwrap() {
                        if t.elapsed().as_secs_f64() > 4.0 && !vistos.contains(&s) {
                            println!("  semente {s} já leva mais de 4 s");
                            vistos.push(s);
                        }
                    }
                }
            }
        });
        for th in 0..threads {
            let agora = &agora;
            let (next, falhas, total, db) = (&next, &falhas, &total, &db);
            sc.spawn(move || loop {
                let s = next.fetch_add(1, Ordering::Relaxed);
                *agora[th].lock().unwrap() = (s < end).then(|| (s, std::time::Instant::now()));
                if s >= end {
                    break;
                }
                let r = std::panic::catch_unwind(|| cenario(db, s, false))
                    .unwrap_or_else(|p| {
                        let m = p.downcast_ref::<String>().cloned().or_else(|| p.downcast_ref::<&str>().map(|x| x.to_string()));
                        Err(format!("panic: {m:?}"))
                    });
                match r {
                    Ok(x) => {
                        let mut t = total.lock().unwrap();
                        t.0.dry += x.dry;
                        t.0.brine += x.brine;
                        (0..3).for_each(|i| t.0.falhas[i] += x.falhas[i]);
                        t.0.isolated += x.isolated;
                        t.0.steps += x.steps;
                        t.0.rejected += x.rejected;
                        if x.worst_ds < t.0.worst_ds {
                            (t.0.worst_ds, t.0.worst_seed) = (x.worst_ds, s);
                        }
                        t.0.worst_du = t.0.worst_du.max(x.worst_du);
                        t.1.push(x.steps + x.rejected);
                    }
                    Err(e) => falhas.lock().unwrap().push((s, e)),
                }
            });
        }
    });
    let _ = std::panic::take_hook();
    let (t, mut v) = total.into_inner().unwrap();
    let mut f = falhas.into_inner().unwrap();
    f.sort();
    v.sort_unstable();
    let pct = |p: f64| v.get(((v.len() as f64 - 1.0) * p) as usize).copied().unwrap_or(0);
    println!(
        "{n} cenários em {:.1} s ({threads} threads): {} falhas, {} isolados, {} secaram, {} salmoura, rolhas/quebras/transbordos {:?} | {} passos, {:.1}% rejeitados, mediana {} e p99 {} por cenário | menor ΔS {:.1e} J/K (semente {}), maior deriva de U {:.1e} J",
        t0.elapsed().as_secs_f64(), f.len(), t.isolated, t.dry, t.brine, t.falhas, t.steps,
        100.0 * t.rejected as f64 / (t.steps + t.rejected).max(1) as f64, pct(0.5), pct(0.99), t.worst_ds, t.worst_seed, t.worst_du
    );
    for (s, e) in f.iter().take(12) {
        println!("  semente {s}: {e}");
    }
    assert!(f.is_empty(), "{} de {n} cenários falharam", f.len());
}
