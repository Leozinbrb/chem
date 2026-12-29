//! A ponte com a tela: todo comando é aceito ou recusado com uma frase, e o retrato é JSON válido.

use lab::Lab;

/// Confere a gramática do JSON; devolve o resto não lido.
fn json(s: &[u8]) -> Result<&[u8], String> {
    let fail = |s: &[u8]| Err(format!("JSON inválido perto de {:?}", String::from_utf8_lossy(&s[..s.len().min(40)])));
    match s.first() {
        Some(&open @ (b'{' | b'[')) => {
            let close = if open == b'{' { b'}' } else { b']' };
            let mut r = &s[1..];
            if r.first() == Some(&close) {
                return Ok(&r[1..]);
            }
            loop {
                if open == b'{' {
                    r = json(r)?.strip_prefix(b":").ok_or("faltou ':'")?;
                }
                r = json(r)?;
                match r.first() {
                    Some(b',') => r = &r[1..],
                    Some(c) if *c == close => return Ok(&r[1..]),
                    _ => return fail(r),
                }
            }
        }
        Some(b'"') => {
            let mut k = 1;
            while k < s.len() && s[k] != b'"' {
                k += if s[k] == b'\\' { 2 } else { 1 };
            }
            if k < s.len() { Ok(&s[k + 1..]) } else { fail(s) }
        }
        _ => {
            let k = s.iter().position(|c| b",]}:".contains(c)).unwrap_or(s.len());
            let w = std::str::from_utf8(&s[..k]).unwrap();
            let ok = ["null", "true", "false"].contains(&w) || w.parse::<f64>().is_ok_and(|x| x.is_finite());
            if ok { Ok(&s[k..]) } else { fail(s) }
        }
    }
}
fn retrato(l: &mut Lab) -> String {
    let s = l.snapshot();
    assert_eq!(json(s.as_bytes()), Ok(&b""[..]), "{s}");
    s
}
fn manda(l: &mut Lab, linhas: &[&str]) {
    for x in linhas {
        l.command(x).unwrap_or_else(|e| panic!("{x}: {e}"));
    }
}

#[test]
fn catalogo_e_todos_os_reagentes() {
    let mut l = Lab::new(1);
    let cat = l.catalog();
    assert_eq!(json(cat.as_bytes()), Ok(&b""[..]));
    let chaves: Vec<&str> = cat.split("\"key\":\"").skip(1).map(|x| x.split('"').next().unwrap()).collect();
    assert_eq!(chaves.len(), 37);
    for (k, chave) in chaves.iter().enumerate() {
        let id = l.command("add bequer boro 0 inquebravel").unwrap().unwrap();
        l.command(&format!("solution {id} agua 100 0 25")).unwrap();
        let m = if *chave == "agua" { 0.0 } else { 0.01 };
        let linha = if k < 15 { format!("solution {id} {chave} 20 {m} 25") } else { format!("solid {id} {chave} 0.1 0.2 0") };
        manda(&mut l, &[&linha]);
        l.advance(5.0);
        let s = retrato(&mut l);
        assert!(s.contains("\"state\":\"ok\"") && !s.contains("parado"), "{chave}: {s}");
        l.command(&format!("remove {id}")).unwrap();
    }
    assert!(retrato(&mut l).contains("\"items\":[]"));
}

#[test]
fn efervescencia_tampada_avisa_uma_vez() {
    let mut l = Lab::new(3);
    manda(&mut l, &["add erlenmeyer boro 0", "solution 0 hcl 100 0.5 25", "solid 0 NaHCO3 4.2 0.2 0", "close 0 clamp", "focus 0"]);
    let mut avisos = 0;
    for _ in 0..1200 {
        l.advance(1.0 / 30.0);
        avisos += retrato(&mut l).matches("\"kind\":\"pressao\"").count();
    }
    assert_eq!(avisos, 1);
    assert!(retrato(&mut l).contains("\"state\":\"quebrado\""));
    assert_eq!(l.command("heat 0 100").unwrap_err(), "o recipiente está quebrado");
    manda(&mut l, &["remove 0"]);
}

#[test]
fn montagens() {
    let mut l = Lab::new(1);
    // Refluxo: o condensador ocupa a boca e acompanha o frasco.
    manda(&mut l, &["add balao boro 0.05", "solution 0 nacl 100 0.1 25", "condenser 0", "heat 0 250"]);
    assert!(l.command("close 0 open").is_err() && l.command("solution 0 agua 10 0 25").is_err());
    assert!(l.command("lift 1 0.3").is_err() && l.command("condenser 0").is_err());
    manda(&mut l, &["lift 0 0.20", "lift 0 0.0", "cool 1 8"]);
    // Borbulhador e sifão.
    manda(&mut l, &["add erlenmeyer boro 0", "solution 2 agua 100 0 25", "add bequer boro 0", "solution 3 agua 100 0 25", "tube bubbler 2 3 1"]);
    assert!(l.command("tube gas 3 2 0").is_err());
    manda(&mut l, &["add bequer boro 0.2", "solution 4 agua 150 0 25", "add bequer boro 0", "solution 5 agua 20 0 25", "tube siphon 4 5 0", "prime 2"]);
    for _ in 0..200 {
        l.advance(1.0);
    }
    let s = retrato(&mut l);
    println!("{s}");
    assert!(!s.contains("parado"));
    assert!(l.network().node(5).liquid() > 100e-6);
    manda(&mut l, &["valve 2 0", "unplug 1", "remove 0"]);
    assert_eq!(l.command("lift 1 0").unwrap_err(), "esse recipiente não está na bancada");
    // Desmontado o condensador, a boca do frasco fica livre.
    manda(&mut l, &["add erlenmeyer boro 0", "solution 6 agua 50 0 25", "condenser 6", "remove 7", "solution 6 agua 10 0 25"]);
}

#[test]
fn recusas_nao_mudam_nada() {
    let mut l = Lab::new(1);
    manda(&mut l, &["add bequer boro 0", "solution 0 hcl 50 0.1 25"]);
    l.advance(1.0);
    let antes = l.network().inventory();
    for x in [
        "", "voar", "add", "add xicara boro 0", "heat", "heat 0 NaN", "heat 7 1", "heat -1 1", "solution 0 hcl -5 1 25", "solution 0 hcl 5 90 25",
        "solution 0 hcl 5 1 900", "solid 0 Au 1 1 0", "solid 0 Zn 1e9 1 0", "solid 0 Zn 1 0 0", "pour 0 0 5", "pour 0 1 5", "tube gas 0 0 0",
        "valve 0 1", "lift 0 9", "condenser 0", "cool 0 1", "indicator 0 azul", "focus 9", "solution 0 hcl inf 1 25",
    ] {
        let e = l.command(x).expect_err(x);
        assert!(!e.is_empty() && !e.contains('{'), "{x}: {e}");
    }
    assert_eq!(l.network().inventory(), antes);
}

/// Seis recipientes a 10×, em quadros de 1/30 s: quanto do tempo real a simulação gasta.
#[test]
fn seis_recipientes_a_dez_vezes() {
    let mut l = Lab::new(1);
    manda(&mut l, &[
        "add erlenmeyer boro 0", "solution 0 hcl 100 0.5 25", "solid 0 NaHCO3 4.2 0.2 0",
        "add bequer boro 0", "solution 1 agua 100 0 25", "tube bubbler 0 1 0",
        "add balao boro 0", "solution 2 nacl 100 0.1 25", "condenser 2", "heat 2 250",
        "add bequer boro 0", "solution 4 cucl2 100 0.1 25", "solid 4 Zn 2 1 0",
        "add erlenmeyer boro 0", "solution 5 hcl 100 1 25", "solid 5 CaCO3 5 2 0",
    ]);
    let (mut pior, t0) = (0.0f64, std::time::Instant::now());
    for _ in 0..30 * 20 {
        let q = std::time::Instant::now();
        l.advance(10.0 / 30.0);
        l.snapshot();
        pior = pior.max(q.elapsed().as_secs_f64());
    }
    let uso = t0.elapsed().as_secs_f64() / 20.0;
    println!("20 s de tela a 10×: {:.0}% de um núcleo, pior quadro {:.1} ms, passos {:?}", uso * 100.0, pior * 1e3, l.network().steps());
    assert!(uso < 0.8);
}

#[test]
fn condensador_e_tubo_nao_dividem_a_boca() {
    let mut l = Lab::new(1);
    manda(&mut l, &["add erlenmeyer boro 0", "solution 0 agua 50 0 25", "add bequer boro 0", "solution 1 agua 50 0 25"]);
    manda(&mut l, &["tube bubbler 0 1 0"]);
    assert!(l.command("condenser 0").is_err());
    manda(&mut l, &["unplug 0", "condenser 0"]);
    assert!(l.command("tube siphon 0 1 0").is_err() && l.command("tube gas 1 0 0").is_err());
    json(retrato(&mut l).as_bytes()).unwrap();
}

/// Uso caótico: comandos sorteados, válidos ou não, com o tempo passando. Nada pode travar, e o retrato é
/// sempre legível.
#[test]
fn comandos_sorteados() {
    let (mut aceitos, mut total) = (0, 0);
    for seed in 0..60u64 {
        let mut l = Lab::new(seed);
        let mut x = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        let mut r = |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 20) % n
        };
        for _ in 0..40 {
            let (i, j, t) = (r(5), r(5), r(4));
            let k = ["bequer", "erlenmeyer", "balao"][r(3) as usize];
            let s = ["agua", "hcl", "naoh", "cucl2", "nahco3", "nh3", "caoh2", "alcl3"][r(8) as usize];
            let p = ["Zn", "Ca", "Na", "Al", "NaHCO3", "CaCO3", "CaO", "CuO", "NH4Cl", "NaOH"][r(10) as usize];
            let line = match r(18) {
                0..=2 => format!("add {k} {} 0.{}", ["boro", "cal"][r(2) as usize], r(5)),
                3..=5 => format!("solution {i} {s} {} {} {}", 10 + r(150), if s == "agua" || s == "caoh2" { 0.0 } else { 0.5 }, r(100)),
                6 | 7 => format!("solid {i} {p} {} {} 0.01", 1 + r(6), [0.05, 0.5, 3.0][r(3) as usize]),
                8 => format!("close {i} {}", ["open", "stopper", "clamp"][r(3) as usize]),
                9 => format!("heat {i} {}", r(500)),
                10 | 11 => format!("tube {} {i} {j} {}", ["gas", "bubbler", "siphon"][r(3) as usize], r(2)),
                12 => format!("prime {t}"),
                13 => format!("valve {t} 0.{}", r(10)),
                14 => format!("pour {i} {j} {}", 5 + r(150)),
                15 => format!("condenser {i}"),
                16 => format!("lift {i} 0.{}", r(5)),
                _ => [format!("remove {i}"), format!("unplug {t}"), format!("focus {i}")][r(3) as usize].clone(),
            };
            total += 1;
            aceitos += l.command(&line).is_ok() as u32;
            l.advance([0.0, 0.1, 1.0, 6.0][r(4) as usize]);
            let s = l.snapshot();
            assert!(json(s.as_bytes()).is_ok_and(|r| r.is_empty()), "semente {seed}, {line}: {s}");
        }
    }
    println!("{aceitos} de {total} comandos aceitos");
    assert!(aceitos * 3 > total);
}
