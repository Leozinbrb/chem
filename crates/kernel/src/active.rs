//! Química ativa: do que está no frasco para componentes, tableau e reações.
//!
//! Nenhuma reação é escrita à mão. Cada uma nasce de uma pergunta de álgebra: "os marcadores desta
//! espécie se escrevem como combinação inteira das espécies-mestras em solução?".

use chem::tableau::{decompose, independent};
use chem::{Database, Phase, Tag, N_TAG};

/// ln a_sp = Σ comp·ln a_mestra + Σ lone·ln a + ln K.
#[derive(Clone, Debug)]
pub struct Row {
    pub sp: usize,
    pub comp: Vec<i32>,
    /// (índice linear, coeficiente)
    pub lone: Vec<(usize, i32)>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Kind {
    /// solução → gás (dissolução é o sentido negativo)
    Gas(usize),
    /// gás → atmosfera
    Vent(usize),
    /// sólido → solução
    Dissolve(usize),
    /// M → M^z+ + z e⁻
    Couple(usize),
    /// 2 H⁺ + 2 e⁻ → H2(aq)
    Her,
    /// O2(aq) + 4 H⁺ + 4 e⁻ → 2 H2O
    Orr,
    /// M + H2O → filme + H⁺ + e⁻
    FilmGrowth(usize),
}

#[derive(Clone, Debug)]
pub struct Rx {
    pub kind: Kind,
    /// Variação das espécies de balanço linear.
    pub lin: Vec<(usize, i32)>,
    /// Variação dos totais das componentes.
    pub comp: Vec<(usize, i32)>,
}

pub struct GasInfo {
    pub lin: usize,
    pub row: Row,
    /// Mesma molécula dissolvida, quando existe: define a resistência do lado líquido.
    pub molecular: Option<usize>,
    /// Vapor do próprio solvente.
    pub vapor: bool,
}

pub struct SolidInfo {
    pub lin: usize,
    pub row: Row,
}

pub struct MetalInfo {
    pub lin: usize,
    pub sp: usize,
    pub ion: Row,
    /// (índice linear do filme, moles/m² a cobertura total)
    pub film: Option<(usize, f64)>,
    /// Marcador do íon, para somar o metal dissolvido em todas as formas.
    pub tag: usize,
}

pub struct Active {
    /// Espécies-mestras das componentes; a primeira é sempre a água.
    pub masters: Vec<usize>,
    pub secs: Vec<usize>,
    pub b: Vec<Vec<i32>>,
    /// Espécies com balanço linear n = n0 + S·ξ: gases, sólidos, íons sem par e elétrons.
    pub lin: Vec<usize>,
    pub lin_of: Vec<Option<usize>>,
    /// Aquosas de balanço linear (índice linear, z).
    pub lone_aq: Vec<(usize, i32)>,
    pub gases: Vec<GasInfo>,
    pub solids: Vec<SolidInfo>,
    pub metals: Vec<MetalInfo>,
    pub electron: Option<usize>,
    pub h_row: Row,
    pub oh_row: Row,
    pub h2: usize,
    pub o2: usize,
    pub rxs: Vec<Rx>,
}

/// Marcadores que podem aparecer a partir dos presentes, inclusive por oxidação/redução.
fn reachable(mut have: [bool; N_TAG]) -> [bool; N_TAG] {
    use Tag::*;
    for t in [H1, O2m, H0, O0, N0] {
        have[t as usize] = true;
    }
    for (a, b) in [(Na0, Na1), (Al0, Al3), (Ca0, Ca2), (Cu0, Cu2), (Zn0, Zn2)] {
        let any = have[a as usize] || have[b as usize];
        have[a as usize] = any;
        have[b as usize] = any;
    }
    have
}

impl Active {
    /// `basis`: mestras a usar (troca de base); `None` escolhe pela ordem da base de dados.
    pub fn compile(db: &Database, have: [bool; N_TAG], basis: Option<&[usize]>) -> Active {
        let ok = reachable(have);
        let sp = &db.species;
        let allowed: Vec<usize> = (0..sp.len())
            .filter(|&i| (0..N_TAG).all(|t| sp[i].tags[t] == 0 || ok[t]))
            .collect();
        let aq: Vec<usize> = allowed
            .iter()
            .copied()
            .filter(|&i| matches!(sp[i].phase, Phase::Aqueous | Phase::Liquid))
            .collect();

        // Mestras: conjunto independente máximo.
        let mut all: Vec<usize> = basis.map(|b| b.to_vec()).unwrap_or_default();
        for &i in &aq {
            if all.contains(&i) {
                continue;
            }
            let refs: Vec<_> = all.iter().map(|&j| &sp[j].tags).collect();
            if independent(&sp[i].tags, &refs) {
                all.push(i);
            }
        }
        let refs: Vec<_> = all.iter().map(|&j| &sp[j].tags).collect();
        let coef = |i: usize| decompose(&sp[i].tags, &refs);

        let sec_all: Vec<(usize, Vec<i32>)> = aq
            .iter()
            .filter(|i| !all.contains(i))
            .map(|&i| (i, coef(i).unwrap_or_else(|| panic!("base não inteira para {}", sp[i].name))))
            .collect();
        // Uma mestra que nenhuma secundária usa não tem equação não linear: vira balanço direto.
        let coupled: Vec<bool> =
            (0..all.len()).map(|j| j < 1 || sec_all.iter().any(|(_, c)| c[j] != 0)).collect();
        let mut comp_ix = vec![None; all.len()];
        let mut masters = Vec::new();
        for j in 0..all.len() {
            if coupled[j] {
                comp_ix[j] = Some(masters.len());
                masters.push(all[j]);
            }
        }
        assert_eq!(sp[masters[0]].name, "H2O");
        let nc = masters.len();

        let mut lin = Vec::new();
        let mut lin_of = vec![None; sp.len()];
        let mut push_lin = |i: usize| {
            lin_of[i] = Some(lin.len());
            lin.push(i);
            lin.len() - 1
        };
        let mut lone_ix = vec![None; all.len()];
        let mut lone_aq = Vec::new();
        for j in 0..all.len() {
            if !coupled[j] {
                let l = push_lin(all[j]);
                lone_ix[j] = Some(l);
                lone_aq.push((l, sp[all[j]].z));
            }
        }
        let gas_ids: Vec<_> = allowed.iter().copied().filter(|&i| sp[i].phase == Phase::Gas).collect();
        let solid_ids: Vec<_> = allowed.iter().copied().filter(|&i| sp[i].is_solid()).collect();
        for &i in gas_ids.iter().chain(&solid_ids) {
            push_lin(i);
        }
        let has_metal = solid_ids.iter().any(|&i| sp[i].electrode.is_some());
        let electron = has_metal.then(|| push_lin(db.id("e-")));

        let row = |i: usize| -> Option<Row> {
            let c = coef(i)?;
            let mut comp = vec![0; nc];
            let mut lone = Vec::new();
            for j in 0..all.len() {
                if c[j] != 0 {
                    match (comp_ix[j], lone_ix[j]) {
                        (Some(k), _) => comp[k] = c[j],
                        (_, Some(l)) => lone.push((l, c[j])),
                        _ => unreachable!(),
                    }
                }
            }
            Some(Row { sp: i, comp, lone })
        };

        let secs: Vec<usize> = sec_all.iter().map(|s| s.0).collect();
        let b: Vec<Vec<i32>> = secs.iter().map(|&i| row(i).unwrap().comp).collect();

        // Soma `sign` × (espécie decomposta) à estequiometria.
        let add = |rx: &mut Rx, r: &Row, sign: i32| {
            for (j, &c) in r.comp.iter().enumerate() {
                if c != 0 {
                    match rx.comp.iter_mut().find(|x| x.0 == j) {
                        Some(x) => x.1 += sign * c,
                        None => rx.comp.push((j, sign * c)),
                    }
                }
            }
            for &(l, c) in &r.lone {
                match rx.lin.iter_mut().find(|x| x.0 == l) {
                    Some(x) => x.1 += sign * c,
                    None => rx.lin.push((l, sign * c)),
                }
            }
        };

        let mut rxs = Vec::new();
        let mut gases = Vec::new();
        for &i in &gas_ids {
            let Some(r) = row(i) else { continue };
            let l = lin_of[i].unwrap();
            let molecular = aq
                .iter()
                .copied()
                .find(|&k| sp[k].phase == Phase::Aqueous && sp[k].comp == sp[i].comp && sp[k].z == 0);
            let g = gases.len();
            let mut rx = Rx { kind: Kind::Gas(g), lin: vec![(l, 1)], comp: vec![] };
            add(&mut rx, &r, -1);
            rxs.push(rx);
            rxs.push(Rx { kind: Kind::Vent(g), lin: vec![(l, -1)], comp: vec![] });
            let vapor = sp[i].comp == sp[masters[0]].comp;
            gases.push(GasInfo { lin: l, row: r, molecular, vapor });
        }
        let mut solids = Vec::new();
        for &i in &solid_ids {
            if sp[i].kinetics.is_none() {
                continue;
            }
            let Some(r) = row(i) else { continue };
            let l = lin_of[i].unwrap();
            let mut rx = Rx { kind: Kind::Dissolve(solids.len()), lin: vec![(l, -1)], comp: vec![] };
            add(&mut rx, &r, 1);
            rxs.push(rx);
            solids.push(SolidInfo { lin: l, row: r });
        }

        let h_row = row(db.id("H+")).unwrap();
        let oh_row = row(db.id("OH-")).unwrap();
        let w_row = row(db.id("H2O")).unwrap();
        let h2 = lin_of[db.id("H2(aq)")].expect("H2(aq) é sempre linear");
        let o2 = lin_of[db.id("O2(aq)")].expect("O2(aq) é sempre linear");
        let mut metals = Vec::new();
        if let Some(e) = electron {
            for &i in &solid_ids {
                let Some(el) = &sp[i].electrode else { continue };
                let ion_id = db.id(el.ion);
                let Some(ion) = row(ion_id) else { continue };
                let l = lin_of[i].unwrap();
                let m = metals.len();
                let mut rx = Rx { kind: Kind::Couple(m), lin: vec![(l, -1), (e, el.z)], comp: vec![] };
                add(&mut rx, &ion, 1);
                rxs.push(rx);
                let film = el.film.map(|(name, gamma)| {
                    let f = db.id(name);
                    let fl = lin_of[f].unwrap();
                    // a M + b H2O → filme + 2b H⁺ + 2b e⁻
                    let a: i32 = (0..chem::N_EL)
                        .filter(|&k| sp[i].comp[k] != 0)
                        .map(|k| sp[f].comp[k] as i32)
                        .sum();
                    let o = sp[f].comp[chem::El::O as usize] as i32;
                    let mut rx = Rx {
                        kind: Kind::FilmGrowth(m),
                        lin: vec![(l, -a), (fl, 1), (e, 2 * o)],
                        comp: vec![],
                    };
                    add(&mut rx, &w_row, -o);
                    add(&mut rx, &h_row, 2 * o);
                    rxs.push(rx);
                    (fl, gamma)
                });
                let tag = (0..N_TAG).find(|&t| sp[ion_id].tags[t] != 0).unwrap();
                metals.push(MetalInfo { lin: l, sp: i, ion, film, tag });
            }
            let mut her = Rx { kind: Kind::Her, lin: vec![(h2, 1), (e, -2)], comp: vec![] };
            add(&mut her, &h_row, -2);
            rxs.push(her);
            let mut orr = Rx { kind: Kind::Orr, lin: vec![(o2, -1), (e, -4)], comp: vec![] };
            add(&mut orr, &h_row, -4);
            add(&mut orr, &w_row, 2);
            rxs.push(orr);
        }

        Active {
            masters, secs, b, lin, lin_of, lone_aq, gases, solids, metals, electron, h_row, oh_row,
            h2, o2, rxs,
        }
    }

    /// Troca mestras-traço por espécies dominantes. Recebe quantidades por espécie e devolve a nova
    /// base se houver troca. Só pivota em ±1, o que mantém o tableau inteiro.
    ///
    /// Sem isto, uma mestra em traço seria obtida por subtração de números quase iguais: 1e-16 mol
    /// contra 0,1 mol já perde 3% e 1e-18 mol some.
    pub fn better_basis(&self, amount: impl Fn(usize) -> f64) -> Option<Vec<usize>> {
        let mut m = self.masters.clone();
        let mut s = self.secs.clone();
        let mut b = self.b.clone();
        let mut changed = false;
        for _ in 0..4 * m.len() {
            let mut best: Option<(usize, usize, f64)> = None;
            for j in 1..m.len() {
                let nj = amount(m[j]).max(1e-40);
                for (k, row) in b.iter().enumerate() {
                    let gain = amount(s[k]) / nj;
                    if row[j].abs() == 1 && gain > 3.0 && best.map_or(true, |x| gain > x.2) {
                        best = Some((j, k, gain));
                    }
                }
            }
            let Some((j, k, _)) = best else { break };
            changed = true;
            // s_k = Σ b_kj m_j  ⇒  m_j = (s_k − Σ_{i≠j} b_ki m_i) / b_kj
            let p = b[k][j];
            let piv = b[k].clone();
            for (r, row) in b.iter_mut().enumerate() {
                if r == k {
                    for (i, x) in row.iter_mut().enumerate() {
                        *x = if i == j { p } else { -piv[i] * p };
                    }
                } else if row[j] != 0 {
                    let f = row[j] * p;
                    for i in 0..row.len() {
                        row[i] = if i == j { f } else { row[i] - f * piv[i] };
                    }
                }
            }
            std::mem::swap(&mut m[j], &mut s[k]);
        }
        changed.then_some(m)
    }
}
