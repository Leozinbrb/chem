//! O que a interface fará com um frasco: ler a qualquer momento, mexer no meio da simulação, avançar
//! quadro a quadro e, às vezes, mandar um valor inválido.

use chem::{Database, El, ATM, T0};
use kernel::{Ambient, Closure, Container, SimError, Vessel};
use std::sync::Arc;

fn frasco(closure: Closure, ambient: Ambient) -> Container {
    Container::new(Arc::new(Database::new()), Vessel::erlenmeyer_250(), ambient, closure)
}
fn agua(closure: Closure) -> Container {
    let mut c = frasco(closure, Ambient::default());
    c.add_solution(0.1, &[], T0).unwrap();
    c
}

/// A simulação roda fora da thread da interface: isto precisa compilar.
#[test]
fn frasco_pode_mudar_de_thread() {
    fn exige<T: Send>() {}
    exige::<Container>();
}

// ---------- leitura ----------

#[test]
fn ler_frasco_vazio() {
    let c = frasco(Closure::Open, Ambient::default());
    let s = c.snapshot();
    assert!((s.pressure / ATM - 1.0).abs() < 1e-6, "{s:?}");
    assert!(c.entropy().is_finite());
}

#[test]
fn ler_depois_de_mistura_recusada() {
    // Sem água o kernel recusa; o frasco tem de continuar legível.
    let mut c = frasco(Closure::Open, Ambient::default());
    c.add_solid("NaCl", 0.01, 1e-3, T0).unwrap();
    assert_eq!(c.advance(1.0), Err(SimError::NoWater));
    assert!(c.snapshot().pressure > 0.0);
}

// ---------- tempo ----------

#[test]
fn passo_ate_o_instante_atual_nao_estraga_o_estado() {
    let mut c = agua(Closure::Open);
    c.add_solid("CaCO3", 0.01, 1e-3, T0).unwrap();
    c.advance(1.0).unwrap();
    let t = c.time();
    c.advance_one(t).unwrap();
    c.advance(1.0).unwrap();
    assert!((c.time() - 2.0).abs() < 1e-9);
}

#[test]
fn tempo_nunca_anda_para_tras() {
    let mut c = agua(Closure::Open);
    c.advance(10.0).unwrap();
    let _ = c.advance_one(5.0);
    assert!(c.time() >= 10.0, "advance_one voltou para {}", c.time());
    for dt in [-1.0, f64::NAN] {
        let _ = c.advance(dt);
        assert!(c.time() >= 10.0, "advance({dt}) levou o tempo a {}", c.time());
    }
}

#[test]
fn quadros_curtos_em_simulacao_longa() {
    let mut c = frasco(Closure::Open, Ambient::default());
    c.add_solution(0.1, &[("H+", 0.5), ("Cl-", 0.5)], T0).unwrap();
    c.set_max_step(1e5);
    c.advance(2e6).unwrap();
    c.add_solid("CaCO3", 0.05, 1e-3, T0).unwrap();
    for _ in 0..1000 {
        c.advance(1e-3).unwrap();
    }
    let ca = c.dissolved(El::Ca);
    assert!(ca > 1e-5, "1 s em quadros de 1 ms dissolveu {ca:.1e} mol");
}

#[test]
fn resultado_nao_depende_de_como_as_chamadas_sao_fatiadas() {
    let roda = |quadros: usize, passo: f64| {
        let mut c = frasco(Closure::Open, Ambient::default());
        c.add_solution(0.1, &[("Cu2+", 0.1), ("Cl-", 0.2)], T0).unwrap();
        c.add_solid("Zn", 0.03, 1e-3, T0).unwrap();
        c.set_max_step(passo);
        for _ in 0..quadros {
            c.advance(60.0 / quadros as f64).unwrap();
        }
        c.moles("Cu")
    };
    let fps = 1.0 / 60.0;
    let (quadros, direto, livre) = (roda(3600, 60.0), roda(1, fps), roda(1, 60.0));
    println!("Cu após 60 s: 3600 quadros {quadros:.4e}, direto {direto:.4e}, passo livre {livre:.4e}");
    assert!((direto / quadros - 1.0).abs() < 1e-3);
    // Com passo livre vale a precisão escolhida para o integrador de 1ª ordem. O depósito de cobre
    // se autoacelera e é o pior caso conhecido: cerca de 9%.
    assert!((livre / quadros - 1.0).abs() < 0.12);
}
#[test]
fn passo_maximo_vale_imediatamente() {
    let mut c = agua(Closure::Closed);
    c.advance(20_000.0).unwrap(); // passo já cresceu até o teto padrão
    c.set_max_step(0.5);
    let t = c.time();
    c.advance_one(t + 100.0).unwrap();
    assert!(c.time() - t <= 0.5 + 1e-9, "deu um passo de {} s", c.time() - t);
}

// ---------- entradas ----------

#[test]
fn entrada_invalida_e_recusada_sem_alterar_o_frasco() {
    let mut c = agua(Closure::Open);
    let (ini, u) = (c.inventory(), c.energy());
    assert!(c.add_mol("Na+", -1.0, T0).is_err(), "quantidade negativa");
    assert!(c.add_mol("Na+", f64::NAN, T0).is_err(), "quantidade NaN");
    assert!(c.add_mol("Na+", 1.0, f64::NAN).is_err(), "temperatura NaN");
    assert!(c.add_solid("Zn", 0.01, 0.0, T0).is_err(), "diâmetro zero");
    assert!(c.add_solution(0.01, &[("Na+", 0.1), ("Xx+", 0.1)], T0).is_err(), "espécie inexistente");
    assert_eq!(c.inventory(), ini);
    assert_eq!(c.energy(), u);
    c.advance(1.0).unwrap();
}

#[test]
fn encher_demais_nao_inutiliza_o_frasco() {
    let mut c = agua(Closure::Closed);
    assert_eq!(c.add_solution(5.0, &[], T0), Err(SimError::Overfilled));
    c.advance(1.0).unwrap();
    // Aberto, o excesso transborda.
    let mut c = agua(Closure::Open);
    c.add_solution(5.0, &[], T0).unwrap();
    c.advance(1.0).unwrap();
    assert!(c.spilled("H2O") > 200.0);
}

#[test]
fn solucao_com_carga_liquida_e_recusada() {
    let mut c = agua(Closure::Open);
    c.add_mol("Na+", 0.01, T0).unwrap();
    assert!(c.settle().is_err(), "aceitou Na⁺ sem contra-íon, pH {:?}", c.snapshot().ph);
    c.add_mol("Cl-", 0.01, T0).unwrap();
    c.settle().unwrap();
}

#[test]
fn aquecedor_invalido_nao_trava_para_sempre() {
    let mut c = agua(Closure::Open);
    c.set_heater(f64::NAN);
    let _ = c.advance(1.0);
    c.set_heater(0.0);
    c.advance(1.0).unwrap();
    assert!(c.temperature().is_finite());
}

#[test]
fn tubo_entupido_equivale_a_fechado() {
    let mut c = agua(Closure::Tube { diameter: 0.0, length: 0.3 });
    c.advance(10.0).unwrap();
    let ini = c.moles("N2(g)") + c.moles("N2(aq)");
    c.set_heater(50.0);
    c.advance(100.0).unwrap();
    assert!((c.moles("N2(g)") + c.moles("N2(aq)") - ini).abs() < 1e-12);
}

#[test]
fn atmosfera_rarefeita_nao_cria_gas_negativo() {
    let c = frasco(Closure::Open, Ambient { p: 0.01 * ATM, ..Ambient::default() });
    let (q, nome) = c.min_amount();
    assert!(q >= 0, "{nome}: {q}");
    assert!((c.snapshot().pressure / (0.01 * ATM) - 1.0).abs() < 1e-6);
}

#[test]
fn abrir_frasco_pressurizado() {
    for abertura in [Closure::Open, Closure::Tube { diameter: 6e-3, length: 0.3 }] {
        for metal in [None, Some("Cu"), Some("Zn"), Some("Al")] {
            let mut c = agua(Closure::Closed);
            c.vessel = c.vessel.clone().unbreakable(); // aqui interessa só a despressurização
            if let Some(m) = metal {
                c.add_solid(m, 1e-2, 80e-6, T0).unwrap();
            }
            c.set_heater(300.0);
            while c.snapshot().pressure < 4e5 {
                c.advance(5.0).unwrap();
            }
            c.set_heater(0.0);
            let ini = c.inventory();
            c.set_closure(abertura);
            c.advance(120.0).unwrap_or_else(|e| panic!("{abertura:?} com {metal:?}: {e:?}"));
            assert_eq!(c.inventory(), ini);
            assert!((c.snapshot().pressure / ATM - 1.0).abs() < 0.02, "{:?}", c.snapshot());
            // Líquido superaquecido ferve até voltar ao ponto de ebulição.
            assert!(c.temperature() < 378.0, "{} K", c.temperature());
        }
    }
}

// ---------- sólidos ----------

#[test]
fn juntar_solido_a_precipitado_fino_preserva_a_area() {
    // CaCO3 precipitado (1 µm) mais uma lasca: a área fina não pode sumir.
    let dissolve = |lasca: bool| {
        let mut c = frasco(Closure::Open, Ambient::default());
        c.add_solution(0.1, &[("Ca2+", 0.1), ("Cl-", 0.2), ("Na+", 0.2), ("CO3-2", 0.1)], T0).unwrap();
        c.advance(600.0).unwrap();
        if lasca {
            c.add_solid("CaCO3", 1e-6, 5e-3, T0).unwrap();
        }
        c.add_solution(0.01, &[("H+", 2.0), ("Cl-", 2.0)], T0).unwrap();
        let antes = c.moles("CaCO3");
        c.advance(0.2).unwrap();
        (antes, antes - c.moles("CaCO3"))
    };
    let ((n, puro), (_, com)) = (dissolve(false), dissolve(true));
    println!("precipitado {n:.2e} mol; dissolvido em 0,2 s: {puro:.2e} sem lasca, {com:.2e} com lasca");
    assert!(com > 0.8 * puro);
}

// ---------- sequências aleatórias de comandos ----------

struct Rng(u64);
impl Rng {
    fn f(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
    fn log(&mut self, a: f64, b: f64) -> f64 {
        (a.ln() + (b / a).ln() * self.f()).exp()
    }
    fn n(&mut self, n: usize) -> usize {
        (self.f() * n as f64) as usize
    }
}

fn sequencia(db: &Arc<Database>, seed: u64) -> Result<(u64, bool), String> {
    let mut r = Rng(seed.wrapping_mul(0x1234_5678_9ABC_DEF1));
    let isolado = r.f() < 0.4;
    let mut v = if r.f() < 0.5 { Vessel::erlenmeyer_250() } else { Vessel::beaker_250() };
    if isolado {
        v = v.adiabatic();
    }
    let cl = if isolado { Closure::Closed } else { Closure::Open };
    let mut c = Container::new(db.clone(), v, Ambient::default(), cl);
    c.add_solution(r.log(0.02, 0.1), &[], 278.0 + 60.0 * r.f()).unwrap();
    let mut log = vec![format!("isolado={isolado}")];
    c.trace = std::env::var("SEQ_TRACE").is_ok();
    for _ in 0..12 {
        let sais: [&[(&str, f64)]; 7] = [
            &[("H+", 1.0), ("Cl-", 1.0)],
            &[("Na+", 1.0), ("OH-", 1.0)],
            &[("Na+", 2.0), ("CO3-2", 1.0)],
            &[("NH3(aq)", 1.0)],
            &[("HOAc", 1.0)],
            &[("Cu2+", 1.0), ("Cl-", 2.0)],
            &[("Al3+", 1.0), ("Cl-", 3.0)],
        ];
        let solidos = ["Zn", "Cu", "Al", "Ca", "CaCO3", "Ca(OH)2", "NaOH", "Zn(OH)2", "CuO", "NaHCO3"];
        let m = match r.n(if isolado { 3 } else { 6 }) {
            0 => {
                let (s, k) = (sais[r.n(sais.len())], r.log(1e-4, 1.0));
                let sol: Vec<_> = s.iter().map(|&(n, x)| (n, x * k)).collect();
                c.add_solution(r.log(1e-3, 0.02), &sol, 278.0 + 60.0 * r.f()).map_err(|e| format!("{e:?}"))?;
                format!("solução {k:.1e} m {}", s[0].0)
            }
            1 => {
                let s = solidos[r.n(solidos.len())];
                let (n, d) = (r.log(1e-6, if s == "Ca" { 3e-3 } else { 1e-2 }), r.log(2e-5, 5e-3));
                c.add_solid(s, n, d, T0).map_err(|e| format!("{e:?}"))?;
                format!("{n:.1e} mol {s} {:.0} µm", d * 1e6)
            }
            2 => {
                let s = r.f();
                c.set_stir(s);
                format!("agita {s:.2}")
            }
            3 | 4 => {
                let k = [Closure::Open, Closure::Closed, Closure::Tube { diameter: 6e-3, length: 0.3 }][r.n(3)];
                c.set_closure(k);
                format!("{k:?}")
            }
            _ => {
                let w = if r.f() < 0.4 { 0.0 } else { 200.0 * r.f() };
                c.set_heater(w);
                format!("aquece {w:.0} W")
            }
        };
        log.push(m);
        if c.trace {
            println!("## {}", log.last().unwrap());
        }
        let onde = |e: String, t: f64| format!("t={t:.3}: {e}\n    {}", log.join(" | "));
        c.settle().map_err(|e| onde(format!("{e:?} ao misturar"), c.time()))?;
        let ini = c.inventory();
        if c.is_broken() {
            return Ok((c.steps().0, false));
        }
        let mut s0 = c.entropy();
        let dt = r.log(1.0 / 60.0, 60.0);
        for _ in 0..4 {
            let inteiro = !c.is_broken();
            match c.advance(dt) {
                Ok(()) => {}
                Err(SimError::NoWater | SimError::TooConcentrated) => return Ok((c.steps().0, true)),
                Err(e) => return Err(onde(format!("{e:?}"), c.time())),
            }
            if c.inventory() != ini {
                return Err(onde("átomos ou carga não conservados".into(), c.time()));
            }
            if c.min_amount().0 < 0 {
                return Err(onde(format!("{:?} negativo", c.min_amount()), c.time()));
            }
            if inteiro && c.is_broken() {
                // O conteúdo caiu na bancada: a massa ainda fecha, e a sequência acaba aqui.
                return Ok((c.steps().0, false));
            }
            let (s, p) = (c.entropy(), c.snapshot().pressure);
            if isolado && s < s0 - 1e-9 {
                return Err(onde(format!("entropia caiu {:.1e}", s - s0), c.time()));
            }
            s0 = s;
            if !(p > 0.0 && p < 1e8) || !(200.0..700.0).contains(&c.temperature()) {
                return Err(onde(format!("P={p:.3e} T={:.1}", c.temperature()), c.time()));
            }
        }
    }
    Ok((c.steps().0, false))
}

/// `SEQ_N` e `SEQ_FROM` escolhem quantas sequências e a primeira semente; `SEQ_TRACE` imprime os passos.
#[test]
fn sequencias_aleatorias_de_comandos() {
    let var = |k: &str, d: u64| std::env::var(k).ok().and_then(|s| s.parse().ok()).unwrap_or(d);
    let (n, from) = (var("SEQ_N", 300), var("SEQ_FROM", 0));
    let db = Arc::new(Database::new());
    let threads = std::thread::available_parallelism().map_or(4, |x| x.get()).saturating_sub(1).max(1) as u64;
    let t0 = std::time::Instant::now();
    let partes: Vec<_> = std::thread::scope(|sc| {
        let hs: Vec<_> = (0..threads)
            .map(|k| {
                let db = &db;
                sc.spawn(move || {
                    (from..from + n)
                        .filter(|s| s % threads == k)
                        .map(|s| (s, std::panic::catch_unwind(|| sequencia(db, s)).unwrap_or_else(|_| Err("panic".into()))))
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    let passos: u64 = partes.iter().filter_map(|x| x.1.as_ref().ok()).map(|x| x.0).sum();
    let fora = partes.iter().filter(|x| matches!(x.1, Ok((_, true)))).count();
    let falhas: Vec<_> = partes.iter().filter_map(|(s, r)| r.as_ref().err().map(|e| (s, e))).collect();
    println!("{n} sequências em {:.1} s: {} falhas, {fora} fora do domínio, {passos} passos", t0.elapsed().as_secs_f64(), falhas.len());
    for (s, e) in falhas.iter().take(8) {
        println!("  semente {s}: {e}");
    }
    assert!(falhas.is_empty(), "{} de {n} sequências falharam", falhas.len());
}
