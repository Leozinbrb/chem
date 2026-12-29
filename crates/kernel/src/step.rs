//! Um passo de Euler implícito, totalmente acoplado.
//!
//! Incógnitas: ln n das espécies-mestras, força iônica, ln a da água, extensões ξ das reações
//! cinéticas, T do conteúdo, T da parede, potencial misto do metal e vazão pela abertura. O equilíbrio
//! aquoso é resolvido junto com a cinética, e não numa projeção separada, para que um tampão reponha H⁺ dentro do
//! próprio passo.
//!
//! Euler implícito tem duas propriedades que métodos de ordem maior não garantem: mantém as
//! quantidades positivas e, por concavidade da entropia, respeita a segunda lei a cada passo.

use crate::active::{Active, Kind};
use crate::container::{Container, Guess, SimError};
use crate::ledger::{to_mol, to_q, Quanta};
use crate::flow::group_step;
use crate::rates::{breath, bubbling, fill_gr, opening_flow, opening_imbalance, rates, tuning::C_DL, Env, Local};
use chem::activity::{ln_a_water, ln_gamma_unit};
use chem::{Database, Phase, MW_WATER, R, VM_WATER};
use solver::{Matrix, StepController};

/// Abaixo disto (mol) uma quantidade negativa é ruído da álgebra linear, não falta de reagente: vale
/// zero nas taxas e o ledger a corrige desfazendo a reação responsável.
const NOISE: f64 = 1e-17;

/// Mudança relativa entre iterações abaixo da qual o Newton convergiu.
pub(crate) const NEWTON_TOL: f64 = 1e-8;

/// Quantidade (mol) a partir da qual a mudança relativa de uma espécie segura a convergência; traços abaixo
/// dela contam só na proporção.
const RELEVANT: f64 = 1e7 * NOISE;
/// O que se aceita corrigir, em mol, ao passar a solução para o ledger inteiro. Acima disto não é
/// arredondamento, e o passo é recusado.
pub(crate) const SHORTAGE: f64 = 1e-9;

/// Metal total (mol) abaixo do qual não há mais eletrodo: a área some e com ela a equação do
/// potencial misto. O resto é consumido por uma extensão exata (ver `finish_metal`).
const TRACE_METAL: f64 = 1e-13;

/// Resultado do Newton para um recipiente.
pub(crate) struct Solution {
    pub on: Vec<usize>,
    x: Vec<f64>,
    ionic: f64,
    law: f64,
    e: f64,
    pub t: f64,
    pub tw: f64,
    pub xi: Vec<f64>,
    pub nl: Vec<f64>,
    /// Quantidade por espécie do conjunto logarítmico.
    pub amount: Vec<f64>,
    pub pressure: f64,
    /// Gás que sobe em bolhas nascidas no líquido, mol/s.
    bubbling: f64,
}

/// Estado novo calculado, ainda não aplicado: numa rede, ou todos os recipientes avançam ou nenhum.
pub(crate) struct Staged {
    n: Vec<(usize, Quanta)>,
    vented: Vec<(usize, Quanta)>,
    last_rate: Vec<f64>,
    u: f64,
}

/// O que entrou (ou saiu, se negativo) pelos tubos num passo.
#[derive(Clone, Default)]
pub(crate) struct Inflow {
    pub lin: Vec<Quanta>,
    pub tot: Vec<Quanta>,
    pub u: f64,
}

impl Container {
    /// Dá um passo aceito de no máximo `limit` segundos.
    pub(crate) fn step(&mut self, limit: f64) -> Result<(), SimError> {
        let mut ctrl = std::mem::replace(&mut self.ctrl, StepController::new(1.0));
        let r = group_step(&mut [&mut *self], &mut [], &mut ctrl, limit);
        self.ctrl = ctrl;
        r
    }
    pub(crate) fn observables(&self, nl: &[f64], t: f64, p: f64) -> Vec<f64> {
        let mut y = Vec::with_capacity(nl.len() + 2);
        y.push(t);
        y.push(p);
        y.extend_from_slice(nl);
        y
    }

    pub(crate) fn tolerance(&self, i: usize, y0: &[f64], y1: &[f64]) -> f64 {
        const RTOL: f64 = 2e-3;
        match i {
            0 => 0.05,
            1 => RTOL * y0[1].max(y1[1]).max(1e4),
            _ => {
                let sp = &self.db.species[self.act.lin[i - 2]];
                let n = y0[i].max(y1[i]);
                match sp.phase {
                    // Gás traço e espécie dissolvida só importam pelo que representam no total.
                    Phase::Gas => RTOL * n + 2e-6,
                    Phase::Aqueous => RTOL * n + 2e-6,
                    Phase::Film => 0.02 * n + 1e-9,
                    Phase::Electron => f64::INFINITY,
                    _ => RTOL * n + 2e-6,
                }
            }
        }
    }

    /// Gases que existem no frasco, em qualquer fase, ou podem surgir neste passo. Por espécie.
    pub(crate) fn live_gases(&self) -> Vec<bool> {
        let act = &self.act;
        let metal = self.has_metal();
        let has = |l: usize| self.n[act.lin[l]] > 0 || (metal && l == act.h2);
        let mut live = vec![false; self.n.len()];
        for g in &act.gases {
            live[g.row.sp] = has(g.lin) || g.row.lone.iter().all(|&(l, _)| has(l));
        }
        live
    }

    fn has_metal(&self) -> bool {
        self.act.metals.iter().map(|m| to_mol(self.n[m.sp])).sum::<f64>() > TRACE_METAL
    }
}

/// Maior mudança relativa de uma iteração e quem a causou.
#[derive(Default)]
pub(crate) struct Change(pub f64, pub &'static str);
impl Change {
    pub fn bump(&mut self, v: f64, name: &'static str) {
        if v > self.0 {
            *self = Change(v, name);
        }
    }
}

/// Bloco do Newton de um recipiente: contexto congelado do passo, iterado atual, resíduo e jacobiano.
/// Tubos entram de fora, por `ext` (ver `flow`).
pub(crate) struct Work<'a> {
    pub c: &'a Container,
    pub env: Env<'a>,
    pub q0: Local,
    h: f64,
    tot_f: Vec<f64>,
    pub on: Vec<usize>,
    el: Option<usize>,
    pub vented: bool,
    linked: bool,
    matters: Vec<bool>,
    pub nc: usize,
    nl: usize,
    nk: usize,
    // Índices das incógnitas.
    ii: usize,
    il: usize,
    pub ix: usize,
    pub it: usize,
    iw: usize,
    ie: usize,
    iq: usize,
    pub nv: usize,
    // Iterado.
    pub q: Local,
    x: Vec<f64>,
    ionic: f64,
    law: f64,
    tw: f64,
    xi: Vec<f64>,
    pub nlv: Vec<f64>,
    /// Entrada líquida pelos tubos, mol, por índice linear.
    pub ext: Vec<f64>,
    z2: Vec<f64>,
    zs2: Vec<f64>,
    // Avaliação no iterado.
    n_m: Vec<f64>,
    nsec: Vec<f64>,
    r: Vec<f64>,
    r1: Vec<f64>,
    d_lna: Vec<f64>,
    d_nl: Vec<f64>,
    d_w: Vec<f64>,
    d_g: Vec<f64>,
    d_t: Vec<f64>,
    d_e: Vec<f64>,
    d_q: Vec<f64>,
    q_nl: Vec<f64>,
    /// ∂n/∂v de cada espécie do conjunto logarítmico (linha) por incógnita local (coluna).
    pub dn: Vec<f64>,
    pub jac: Matrix,
    pub f: Vec<f64>,
}

impl<'a> Work<'a> {
    /// `live`: gases presentes em algum recipiente ligado a este (`None` = recipiente isolado).
    pub fn new(c: &'a Container, h: f64, tot: &[Quanta], q0: &Local, live: Option<&[bool]>, sparge: f64) -> Work<'a> {
        let act = &c.act;
        let db = &*c.db;
        let sp = &db.species;
        let nc = act.masters.len();
        let nl = act.lin.len();
        // --- contexto congelado do passo ---
        let nucleate: Vec<bool> = act
            .solids
            .iter()
            .map(|s| {
                let k = sp[s.row.sp].kinetics.as_ref().unwrap();
                k.precipitates && q0.ln_eq(act, &s.row) > k.s_crit.ln()
            })
            .collect();
        let kg = q0.lnw.exp();
        let dissolved: Vec<f64> = act
            .metals
            .iter()
            .map(|m| {
                sp.iter()
                    .zip(&c.n)
                    .filter(|(s, _)| s.phase == Phase::Aqueous)
                    .map(|(s, &q)| s.tags[m.tag] as f64 * to_mol(q))
                    .sum::<f64>()
                    / kg
            })
            .collect();
        let air_mix = c.air();
        let air = act
            .gases
            .iter()
            .map(|g| air_mix.iter().find(|a| a.0 == sp[g.row.sp].name).map_or(0.0, |a| a.1))
            .collect();
        let metal = c.has_metal();
        let env = Env {
            db,
            act,
            vessel: &c.vessel,
            closure: c.closure,
            ambient: c.ambient,
            stir: c.stir,
            particles: &c.particles,
            nucleate,
            dissolved,
            air,
            sparge,
        };
        // Um gás só participa se existe em alguma das fases, pode ser produzido ou pode chegar.
        let h2_possible = |lone: usize| metal && lone == act.h2;
        let gas_live = |g: usize| {
            let info = &act.gases[g];
            q0.nl[info.lin] > 0.0
                || live.is_some_and(|l| l[info.row.sp])
                || info.row.lone.iter().all(|&(l, _)| q0.nl[l] > 0.0 || h2_possible(l))
        };
        let vented = !c.closure.sealed();
        let on: Vec<usize> = (0..act.rxs.len())
            .filter(|&k| match act.rxs[k].kind {
                Kind::Gas(g) => gas_live(g) || (vented && env.air[g] > 0.0),
                Kind::Vent(g) => vented && (gas_live(g) || env.air[g] > 0.0),
                Kind::Dissolve(s) => q0.nl[act.solids[s].lin] > 0.0 || env.nucleate[s],
                Kind::Couple(m) => {
                    metal && (q0.nl[act.metals[m].lin] > 0.0 || env.dissolved[m] > 0.0)
                }
                Kind::FilmGrowth(m) => q0.nl[act.metals[m].lin] > 0.0,
                Kind::Her | Kind::Orr => metal,
            })
            .collect();
        let nk = on.len();
        let el = act.electron.filter(|_| metal);

        // Só estas espécies de balanço linear influenciam alguma taxa neste passo.
        let mut matters = vec![false; nl];
        for &k in &on {
            act.rxs[k].lin.iter().for_each(|&(i, _)| matters[i] = true);
        }
        if let Some(e) = act.electron {
            matters[e] = false;
        }

        if live.is_some() {
            act.gases.iter().for_each(|g| matters[g.lin] = true);
            act.lone_aq.iter().for_each(|l| matters[l.0] = true);
        }

        let (ii, il, ix, it, iw) = (nc, nc + 1, nc + 2, nc + 2 + nk, nc + 3 + nk);
        let ie = iw + 1;
        let iq = ie + el.is_some() as usize;
        let nv = iq + vented as usize;

        let mut q = q0.clone();
        if let Some(e) = el {
            q.e = mixed_potential(&env, &on, &q, e, h);
        }
        q.flow = opening_flow(&env, q0);
        let xi = on.iter().map(|&k| h * c.last_rate.get(k).copied().unwrap_or(0.0)).collect();
        let z2 = |v: &[usize]| v.iter().map(|&i| (sp[i].z * sp[i].z) as f64).collect::<Vec<f64>>();
        Work {
            h,
            tot_f: tot.iter().map(|&v| to_mol(v)).collect(),
            el,
            vented,
            linked: live.is_some(),
            matters,
            nc,
            nl,
            nk,
            ii,
            il,
            ix,
            it,
            iw,
            ie,
            iq,
            nv,
            x: c.guess.x.clone(),
            ionic: c.guess.ionic,
            law: c.guess.ln_aw,
            tw: c.t_wall,
            xi,
            nlv: q0.nl.clone(),
            ext: vec![0.0; nl],
            z2: z2(&act.masters),
            zs2: z2(&act.secs),
            n_m: vec![0.0; nc],
            nsec: vec![0.0; act.secs.len()],
            r: vec![0.0; nk],
            r1: vec![0.0; nk],
            // ∂r/∂(lna_j | nl_i | lnw | lng | T | E | vazão)
            d_lna: vec![0.0; nk * nc],
            d_nl: vec![0.0; nk * nl],
            d_w: vec![0.0; nk],
            d_g: vec![0.0; nk],
            d_t: vec![0.0; nk],
            d_e: vec![0.0; nk],
            d_q: vec![0.0; nk],
            q_nl: vec![0.0; nl],
            dn: vec![],
            jac: Matrix::default(),
            f: vec![],
            c,
            env,
            q0: q0.clone(),
            on,
            q,
        }
    }

    /// Parte da extrapolação das taxas anteriores. `false` se ela esgotaria algo.
    pub fn extrapolate(&mut self) -> bool {
        let act = self.env.act;
        let mut slope = self.ext.clone();
        for (a, &k) in self.on.iter().enumerate() {
            for &(i, c) in &act.rxs[k].lin {
                slope[i] += c as f64 * self.xi[a];
            }
        }
        if (0..self.nl).any(|i| Some(i) != act.electron && self.q0.nl[i] + slope[i] < 0.1 * self.q0.nl[i]) {
            return false;
        }
        for i in 0..self.nl {
            self.nlv[i] = self.q0.nl[i] + slope[i];
        }
        true
    }

    /// Parte do zero: nenhuma reação e nada pelos tubos.
    pub fn start_cold(&mut self) {
        self.xi.iter_mut().for_each(|v| *v = 0.0);
        self.ext.iter_mut().for_each(|v| *v = 0.0);
        self.nlv.copy_from_slice(&self.q0.nl);
    }

    /// Avalia resíduo e jacobiano locais no iterado.
    pub fn assemble(&mut self) {
        let Work {
            c, env, q0, h, tot_f, on, el, vented, matters, nc, nl, nk, ii, il, ix, it, iw, ie, iq, nv,
            q, x, ionic, law, tw, xi, nlv, z2, zs2, n_m, nsec, r, r1, d_lna, d_nl, d_w, d_g, d_t,
            d_e, d_q, q_nl, dn: dns, jac, f, ..
        } = self;
        let (h, el, vented) = (*h, *el, *vented);
        let (nc, nl, nk, ii, il, ix, it) = (*nc, *nl, *nk, *ii, *il, *ix, *it);
        let (iw, ie, iq, nv, ionic, law, tw) = (*iw, *ie, *iq, *nv, *ionic, *law, *tw);
        let (act, db, on) = (env.act, env.db, &*on);
        let sp = &db.species;
        // Equação da abertura: valor e derivadas em (ln w, T, vazão, nl_i).
        let (mut q_now, mut q_w, mut q_t, mut q_q) = (0.0, 0.0, 0.0, 0.0);

        {            // --- estado local ---
            let lng = ln_gamma_unit(ionic);
            q.lng = lng;
            q.lnw = x[0] + MW_WATER.ln();
            for j in 0..nc {
                q.lna[j] = if j == 0 { law } else { x[j] - q.lnw + z2[j] * lng };
            }
            for i in 0..nl {
                q.nl[i] = nlv[i].max(0.0);
            }
            // Taxas são lineares no gás dissolvido. Cortá-las em zero criaria uma quina onde o Newton
            // para; só o iterado pode ser negativo, nunca o que vai para o ledger.
            for &(i, _) in act.lone_aq.iter().filter(|x| x.1 == 0) {
                q.nl[i] = nlv[i];
            }
            fill_gr(db, q.t, &mut q.gr);
            n_m.iter_mut().zip(x.iter()).for_each(|(n, v)| *n = v.exp());
            let w = q.lnw.exp();
            for (s, n) in nsec.iter_mut().enumerate() {
                let mut l = q.lnw - zs2[s] * lng - q.gr[act.secs[s]];
                for j in 0..nc {
                    if act.b[s][j] != 0 {
                        l += act.b[s][j] as f64 * (q.lna[j] + q.gr[act.masters[j]]);
                    }
                }
                *n = l.min(100.0).exp();
            }

            // --- taxas e derivadas numéricas ---
            rates(env, on, q, r);
            let mut probe = q.clone();
            if vented {
                q_now = opening_imbalance(env, q);
                probe.lnw = q.lnw + 1e-8;
                q_w = (opening_imbalance(env, &probe) - q_now) / 1e-8;
                probe.lnw = q.lnw;
                probe.t = q.t + 1e-6;
                q_t = (opening_imbalance(env, &probe) - q_now) / 1e-6;
                probe.t = q.t;
                let d = 1e-6 * (q.flow.abs() + breath(env));
                probe.flow = q.flow + d;
                q_q = (opening_imbalance(env, &probe) - q_now) / d;
                probe.flow = q.flow;
                // Todos os gases pesam igual na pressão: uma derivada serve para todos, sem ruído
                // relativo entre eles.
                let g0 = act.gases[0].lin;
                let d = 1e-8 * act.gases.iter().map(|g| q.nl[g.lin]).sum::<f64>();
                probe.nl[g0] = q.nl[g0] + d;
                let v = (opening_imbalance(env, &probe) - q_now) / d;
                probe.nl[g0] = q.nl[g0];
                for g in &act.gases {
                    q_nl[g.lin] = v;
                }
            }
            {
                let mut diff = |probe: &Local, d: f64, out: &mut dyn FnMut(usize, f64)| {
                    rates(env, on, probe, r1);
                    for k in 0..nk {
                        out(k, (r1[k] - r[k]) / d);
                    }
                };
                const D: f64 = 1e-7;
                for j in 0..nc {
                    probe.lna[j] = q.lna[j] + D;
                    diff(&probe, D, &mut |k, v| d_lna[k * nc + j] = v);
                    probe.lna[j] = q.lna[j];
                }
                probe.lnw = q.lnw + D;
                diff(&probe, D, &mut |k, v| d_w[k] = v);
                probe.lnw = q.lnw;
                if vented {
                    let d = 1e-6 * (q.flow.abs() + breath(env));
                    probe.flow = q.flow + d;
                    diff(&probe, d, &mut |k, v| d_q[k] = v);
                    probe.flow = q.flow;
                }
                probe.lng = q.lng + D;
                diff(&probe, D, &mut |k, v| d_g[k] = v);
                probe.lng = q.lng;
                if el.is_some() {
                    probe.e = q.e + D * 0.1;
                    diff(&probe, D * 0.1, &mut |k, v| d_e[k] = v);
                    probe.e = q.e;
                }
                let dt = 1e-5;
                probe.t = q.t + dt;
                fill_gr(db, probe.t, &mut probe.gr);
                diff(&probe, dt, &mut |k, v| d_t[k] = v);
                probe.t = q.t;
                probe.gr.copy_from_slice(&q.gr);
                let n_gas: f64 = act.gases.iter().map(|g| q.nl[g.lin]).sum();
                for i in (0..nl).filter(|&i| matters[i]) {
                    let s = &sp[act.lin[i]];
                    let d = match s.phase {
                        Phase::Gas => 1e-7 * n_gas,
                        Phase::Aqueous if q.nl[i] == 0.0 => 1e-12,
                        Phase::Aqueous => (1e-7 * q.nl[i].abs()).max(1e-17),
                        _ if q.nl[i] == 0.0 => 1e-16,
                        _ => 1e-7 * q.nl[i],
                    };
                    probe.nl[i] = q.nl[i] + d;
                    diff(&probe, d, &mut |k, v| d_nl[k * nl + i] = v);
                    probe.nl[i] = q.nl[i];
                }
            }

            // --- sistema linear ---
            jac.reset(nv);
            f.clear();
            f.resize(nv, 0.0);
            dns.clear();
            dns.resize((nc + act.secs.len()) * nv, 0.0);
            let dlng = {
                let i = ionic.max(1e-12);
                let d = 1e-5 * i;
                (ln_gamma_unit(i + d) - ln_gamma_unit(i)) / d
            };
            let rt2 = R * q.t * q.t;
            let (mut u, mut cv, mut m_sum, mut z_sum) = (0.0, 0.0, 0.0, 0.0);

            // Contribuição de cada espécie aquosa a todas as linhas de balanço.
            for s in 0..nc + act.secs.len() {
                let (id, n) = if s < nc { (act.masters[s], n_m[s]) } else { (act.secs[s - nc], nsec[s - nc]) };
                let z = (sp[id].z * sp[id].z) as f64;
                let dn = &mut dns[s * nv..(s + 1) * nv];
                if s < nc {
                    dn[s] = n;
                } else {
                    let b = &act.b[s - nc];
                    let (mut sb, mut sz, mut dh) = (0.0, 0.0, sp[id].h_t(q.t));
                    for j in 0..nc {
                        let c = b[j] as f64;
                        if c == 0.0 {
                            continue;
                        }
                        dh -= c * sp[act.masters[j]].h_t(q.t);
                        if j > 0 {
                            dn[j] = c * n;
                            sb += c;
                            sz += c * z2[j];
                        }
                    }
                    dn[0] = (1.0 - sb) * n;
                    dn[il] = b[0] as f64 * n;
                    dn[ii] = (sz - z) * dlng * n;
                    dn[it] = dh / rt2 * n;
                }
                let ui = sp[id].u_t(q.t);
                u += n * ui;
                cv += n * sp[id].cv();
                if s > 0 {
                    m_sum += n;
                    z_sum += z * n;
                }
                for j in 0..nc {
                    let c = if s < nc { (s == j) as i32 } else { act.b[s - nc][j] } as f64;
                    if c != 0.0 {
                        f[j] += c * n;
                        for v in 0..nv {
                            if dn[v] != 0.0 {
                                *jac.at(j, v) += c * dn[v];
                            }
                        }
                    }
                }
                for v in 0..nv {
                    if dn[v] != 0.0 {
                        *jac.at(it, v) += ui * dn[v];
                        if s > 0 {
                            *jac.at(ii, v) -= 0.5 * z * dn[v];
                            *jac.at(il, v) += MW_WATER / w * dn[v];
                        }
                    }
                }
            }
            for j in 0..nc {
                f[j] -= tot_f[j];
            }

            // Espécies de balanço linear: d/dξ_k = coeficiente.
            for (i, &id) in act.lin.iter().enumerate() {
                let s = &sp[id];
                u += q.nl[i] * s.u_t(q.t);
                cv += q.nl[i] * s.cv();
            }
            for &(i, z) in &act.lone_aq {
                m_sum += q.nl[i];
                z_sum += (z * z) as f64 * q.nl[i];
            }
            for (a, &k) in on.iter().enumerate() {
                let rx = &act.rxs[k];
                let v = ix + a;
                for &(j, c) in &rx.comp {
                    f[j] -= c as f64 * xi[a];
                    *jac.at(j, v) -= c as f64;
                }
                for &(i, c) in &rx.lin {
                    let s = &sp[act.lin[i]];
                    *jac.at(it, v) += c as f64 * s.u_t(q.t);
                    if s.phase == Phase::Aqueous {
                        *jac.at(ii, v) -= 0.5 * (s.z * s.z * c) as f64;
                        *jac.at(il, v) += MW_WATER / w * c as f64;
                    }
                }
                if let Kind::Vent(g) = rx.kind {
                    let s = &sp[act.gases[g].row.sp];
                    let hg = s.h_t(if xi[a] >= 0.0 { q.t } else { c.ambient.t });
                    f[it] += xi[a] * hg;
                    *jac.at(it, v) += hg;
                    if xi[a] >= 0.0 {
                        *jac.at(it, it) += xi[a] * s.cp;
                    }
                }
            }

            // Força iônica e atividade da água.
            f[ii] = ionic * w - 0.5 * z_sum;
            *jac.at(ii, ii) += w;
            *jac.at(ii, 0) += ionic * w;
            f[il] = law - ln_a_water(m_sum / w, ionic);
            *jac.at(il, il) += 1.0;
            *jac.at(il, 0) -= MW_WATER * m_sum / w;
            *jac.at(il, ii) += MW_WATER * 2.0 * ionic * dlng;

            // Cinética.
            for a in 0..nk {
                let row = ix + a;
                f[row] = xi[a] - h * r[a];
                *jac.at(row, row) += 1.0;
                let mut d0 = d_w[a];
                let mut di = d_g[a];
                for j in 1..nc {
                    let g = d_lna[a * nc + j];
                    *jac.at(row, j) -= h * g;
                    d0 -= g;
                    di += z2[j] * g;
                }
                *jac.at(row, 0) -= h * d0;
                *jac.at(row, ii) -= h * di * dlng;
                *jac.at(row, il) -= h * d_lna[a * nc];
                *jac.at(row, it) -= h * d_t[a];
                if el.is_some() {
                    *jac.at(row, ie) -= h * d_e[a];
                }
                if vented {
                    *jac.at(row, iq) -= h * d_q[a];
                }
                for (b, &k) in on.iter().enumerate() {
                    let s: f64 =
                        act.rxs[k].lin.iter().map(|&(i, c)| d_nl[a * nl + i] * c as f64).sum();
                    *jac.at(row, ix + b) -= h * s;
                }
            }

            // Energia do conteúdo e da parede.
            let (ua, uo, cw) = (c.vessel.ua_in, c.vessel.ua_out, c.vessel.wall_heat);
            let (uc, tc) = c.jacket();
            f[it] += u - c.u - h * ua * (tw - q.t);
            *jac.at(it, it) += cv + h * ua;
            *jac.at(it, iw) -= h * ua;
            f[iw] = cw * (tw - c.t_wall)
                - h * (c.heater + ua * (q.t - tw) - uo * (tw - c.ambient.t) - uc * (tw - tc));
            *jac.at(iw, iw) += cw + h * (ua + uo + uc);
            *jac.at(iw, it) -= h * ua;

            // Elétrons: o que as correntes não cancelam fica na dupla camada, n(e⁻) = −C·E.
            if let Some(e) = el {
                f[ie] = q0.nl[e] + C_DL * q.e;
                *jac.at(ie, ie) += C_DL;
                for (a, &k) in on.iter().enumerate() {
                    if let Some(&(_, c)) = act.rxs[k].lin.iter().find(|x| x.0 == e) {
                        f[ie] += c as f64 * xi[a];
                        *jac.at(ie, ix + a) += c as f64;
                    }
                }
            }

            // Vazão coerente com a pressão do fim do passo.
            if vented {
                f[iq] = q_now;
                *jac.at(iq, iq) += q_q;
                *jac.at(iq, 0) += q_w;
                *jac.at(iq, it) += q_t;
                for (a, &k) in on.iter().enumerate() {
                    let s: f64 = act.rxs[k].lin.iter().map(|&(i, c)| q_nl[i] * c as f64).sum();
                    *jac.at(iq, ix + a) += s;
                }
            }
        }
    }

    /// Efeito local de `s` mols por unidade de uma incógnita externa na espécie linear `i`.
    pub fn lin_column(&self, i: usize, s: f64, out: &mut dyn FnMut(usize, f64)) {
        for a in 0..self.nk {
            out(self.ix + a, -self.h * self.d_nl[a * self.nl + i] * s);
        }
        let sp = &self.env.db.species[self.env.act.lin[i]];
        out(self.it, sp.u_t(self.q.t) * s);
        if sp.phase == Phase::Aqueous {
            out(self.ii, -0.5 * (sp.z * sp.z) as f64 * s);
            out(self.il, MW_WATER / self.q.lnw.exp() * s);
        }
        if self.vented {
            out(self.iq, self.q_nl[i] * s);
        }
    }

    /// Quantidade da espécie `s` do conjunto logarítmico (mestras, depois secundárias), mol.
    pub fn aqueous(&self, s: usize) -> f64 {
        if s < self.nc { self.n_m[s] } else { self.nsec[s - self.nc] }
    }
    pub fn gas_total(&self) -> f64 {
        self.env.act.gases.iter().map(|g| self.q.nl[g.lin]).sum()
    }

    /// Maior fração do passo de Newton `df` que mantém o iterado fisicamente possível. `dnl` é a
    /// mudança resultante nas espécies lineares.
    pub fn limit(&self, df: &[f64], dnl: &[f64]) -> f64 {
        let act = self.env.act;
        let mut al = 1.0f64;
        for i in 0..self.nl {
            if Some(i) != act.electron && self.nlv[i] + dnl[i] < -NOISE {
                al = al.min(0.97 * self.nlv[i].max(0.0) / -dnl[i]);
            }
        }
        al = al.min(15.0 / df[self.it].abs().max(1e-300)).min(15.0 / df[self.iw].abs().max(1e-300) * 10.0);
        if self.el.is_some() {
            al = al.min(0.3 / df[self.ie].abs().max(1e-300));
        }
        // Saltos grandes de pressão ligam e desligam a ebulição entre iterações.
        let dg: f64 = act.gases.iter().fold(0.0, |s, g| s + dnl[g.lin]);
        al = al.min(0.1 * self.gas_total() / dg.abs().max(1e-300));
        if self.linked && df[0] > 0.0 {
            // Líquido entrando: nunca mais que metade do espaço livre por iteração.
            let vl = self.q.lnw.exp() / MW_WATER * VM_WATER;
            let vg = self.q.gas_volume(self.env.vessel);
            al = al.min((0.5 * vg / vl).ln_1p() / df[0]);
        }
        al
    }

    /// Aplica a fração `al` do passo. `ext` já deve refletir os tubos atualizados.
    pub fn apply(&mut self, al: f64, f: &[f64], dnl: &[f64], change: &mut Change) {
        let act = self.env.act;
        let sp = &self.env.db.species;
        let ng = self.gas_total();
        for j in 0..self.nc {
            let d = al * f[j];
            // Crescimento em escala linear, queda em escala log: ambos sem sobressalto.
            let s = if d > 0.5 { d.ln_1p() } else { d.max(-4.0) };
            self.x[j] = (self.x[j] + s).max(-80.0);
            // A mestra é a forma dominante da componente: se ela é traço, a componente toda é, e vale
            // quanto mudou em mols. Relativa ao valor antigo, quase nulo, a mudança seria puro ruído.
            let n = self.x[j].exp();
            change.bump(f[j].abs().min((n - self.n_m[j]).abs() / (n + RELEVANT)), sp[act.masters[j]].name);
        }
        let i1 = self.ionic + al * f[self.ii];
        change.bump((f[self.ii] / (self.ionic + 1e-9)).abs(), "I");
        self.ionic = if i1 > 0.0 { i1 } else { 0.1 * self.ionic };
        self.law += (al * f[self.il]).clamp(-1.0, 1.0);
        for a in 0..self.nk {
            self.xi[a] += al * f[self.ix + a];
        }
        for i in (0..self.nl).filter(|&i| Some(i) != act.electron) {
            change.bump(dnl[i].abs() / (self.nlv[i].abs() + RELEVANT), sp[act.lin[i]].name);
        }
        for i in 0..self.nl {
            self.nlv[i] = self.q0.nl[i] + self.ext[i];
        }
        for (a, &k) in self.on.iter().enumerate() {
            for &(i, c) in &act.rxs[k].lin {
                self.nlv[i] += c as f64 * self.xi[a];
            }
        }
        change.bump(f[self.it].abs() * 1e-2, "T");
        self.q.t += al * f[self.it];
        self.tw += al * f[self.iw];
        if self.el.is_some() {
            // Vale o efeito do potencial nas extensões: quase sem corrente, ele próprio não importa.
            let effect = (C_DL + self.h * self.d_e.iter().fold(0.0f64, |m, v| m.max(v.abs()))) / RELEVANT;
            change.bump(f[self.ie].abs() * effect.min(1.0), "E");
            self.q.e += al * f[self.ie];
        }
        if self.vented {
            // Como em E: basta a vazão relativa ou o que ela ainda moveria do gás neste passo. Só a
            // primeira exigiria, em passos curtos, mais precisão do que a pressão tem em f64.
            let df = f[self.iq].abs();
            change.bump((df / (self.q.flow.abs() + breath(&self.env))).min(self.h * df / ng), "vazão");
            self.q.flow += al * f[self.iq];
        }
    }

    pub fn into_solution(mut self) -> Solution {
        let act = self.env.act;
        let mut amount = vec![0.0; self.env.db.species.len()];
        for j in 0..self.nc {
            amount[act.masters[j]] = self.x[j].exp();
        }
        for (s, &id) in act.secs.iter().enumerate() {
            amount[id] = self.nsec[s];
        }
        for i in 0..self.nl {
            self.q.nl[i] = self.nlv[i].max(0.0);
        }
        self.q.lnw = self.x[0] + MW_WATER.ln();
        Solution {
            pressure: self.q.pressure(act, self.env.vessel),
            bubbling: bubbling(&self.env, &self.q),
            on: self.on, x: self.x, ionic: self.ionic, law: self.law, e: self.q.e, t: self.q.t,
            tw: self.tw, xi: self.xi, nl: self.nlv, amount,
        }
    }
}

impl Container {
    /// Condutância e temperatura da camisa de resfriamento.
    pub(crate) fn jacket(&self) -> (f64, f64) {
        self.coolant.map_or((0.0, self.ambient.t), |c| (c.conductance(self.vessel.ua_jacket), c.t_in))
    }

    /// Quantidades lineares depois das reações `q` (em quanta) e do que passou pelos tubos.
    pub(crate) fn lin_after(&self, on: &[usize], q: &[Quanta], ext: &Inflow) -> Vec<Quanta> {
        let act = &self.act;
        let mut lin: Vec<Quanta> = act.lin.iter().map(|&i| self.n[i]).collect();
        lin.iter_mut().zip(&ext.lin).for_each(|(n, d)| *n += d);
        for (a, &k) in on.iter().enumerate() {
            for &(i, c) in &act.rxs[k].lin {
                lin[i] += c as Quanta * q[a];
            }
        }
        lin
    }

    /// Totais das componentes depois das reações `q` e do que passou pelos tubos.
    pub(crate) fn tot_after(&self, tot: &[Quanta], on: &[usize], q: &[Quanta], ext: &[Quanta]) -> Vec<Quanta> {
        let mut t = tot.to_vec();
        t.iter_mut().zip(ext).for_each(|(n, d)| *n += d);
        for (a, &k) in on.iter().enumerate() {
            for &(j, c) in &self.act.rxs[k].comp {
                t[j] += c as Quanta * q[a];
            }
        }
        t
    }

    /// A componente `j` só aparece com sinal positivo nas espécies? Então seu total não pode ser
    /// negativo (o de prótons pode: é o excesso sobre a água).
    pub(crate) fn only_positive(&self, j: usize) -> bool {
        self.act.b.iter().all(|row| row[j] >= 0)
    }

    /// Converte a solução para o ledger inteiro, sem aplicar. `None` se não fechar.
    pub(crate) fn stage(&self, s: &Solution, h: f64, tot: &[Quanta], ext: &Inflow) -> Option<Staged> {
        let act = &self.act;
        let mut q: Vec<Quanta> = s.xi.iter().map(|&x| to_q(x)).collect();
        let mut lin = self.lin_after(&s.on, &q, ext);
        let mut t = self.tot_after(tot, &s.on, &q, &ext.tot);
        let positive: Vec<bool> = (0..t.len()).map(|j| self.only_positive(j)).collect();
        // Falta de alguns quanta, numa espécie linear ou numa componente: recua a reação que mais a
        // consumiu.
        let mut short = 0;
        for _ in 0..64 {
            let short_lin = (0..lin.len()).find(|&i| lin[i] < 0 && Some(i) != act.electron);
            let short_comp = (0..t.len()).find(|&j| t[j] < 0 && positive[j]);
            let (index, amount, comp) = match (short_lin, short_comp) {
                (Some(i), _) => (i, lin[i], false),
                (None, Some(j)) => (j, t[j], true),
                _ => break,
            };
            let mut worst: Option<(usize, Quanta, Quanta)> = None;
            for (a, &k) in s.on.iter().enumerate() {
                let rx = &act.rxs[k];
                let side = if comp { &rx.comp } else { &rx.lin };
                if let Some(&(_, c)) = side.iter().find(|x| x.0 == index) {
                    let d = c as Quanta * q[a];
                    if d < 0 && worst.map_or(true, |w| d < w.1) {
                        worst = Some((a, d, c as Quanta));
                    }
                }
            }
            let (a, _, c) = worst?;
            let need = (-amount + c.abs() - 1) / c.abs();
            let back = if q[a] > 0 { -need } else { need };
            q[a] += back;
            short += need;
            let rx = &act.rxs[s.on[a]];
            rx.lin.iter().for_each(|&(j, c)| lin[j] += c as Quanta * back);
            rx.comp.iter().for_each(|&(j, c)| t[j] += c as Quanta * back);
        }
        if short > to_q(SHORTAGE) || (0..lin.len()).any(|i| lin[i] < 0 && Some(i) != act.electron) {
            return None;
        }
        let mut vented = Vec::new();
        let mut u = self.u + h * self.vessel.ua_in * (s.tw - s.t);
        for (a, &k) in s.on.iter().enumerate() {
            if let Kind::Vent(g) = act.rxs[k].kind {
                let id = act.gases[g].row.sp;
                vented.push((id, q[a]));
                let tg = if s.xi[a] >= 0.0 { s.t } else { self.ambient.t };
                u -= s.xi[a] * self.db.species[id].h_t(tg);
            }
        }
        u += ext.u;
        finish_metal(&self.db, act, &self.n, &mut lin, &mut t);
        let mut n = self.split_aqueous(&t, &s.amount)?;
        n.extend(act.lin.iter().copied().zip(lin));
        let mut last_rate = vec![0.0; act.rxs.len()];
        for (a, &k) in s.on.iter().enumerate() {
            last_rate[k] = s.xi[a] / h;
        }
        Some(Staged { n, vented, last_rate, u })
    }

    pub(crate) fn apply(&mut self, new: Staged, s: Solution, h: f64) {
        new.n.into_iter().for_each(|(i, q)| self.n[i] = q);
        new.vented.into_iter().for_each(|(i, d)| self.exchanged[i] += d);
        self.last_rate = new.last_rate;
        self.u = new.u;
        self.t = s.t;
        self.t_wall = s.tw;
        self.time += h;
        self.bubbling = s.bubbling;
        self.guess = Guess { x: s.x, ionic: s.ionic, ln_aw: s.law, e: s.e };
        self.rebase(&s.amount);
    }
}
/// Consome o último traço de um metal ativo que vinha se dissolvendo: M → M^z+ + z e⁻, com os
/// elétrons reduzindo H⁺. É uma reação balanceada aplicada em quanta inteiros, não um
/// arredondamento. Traço de metal nobre fica como sólido inerte.
fn finish_metal(db: &Database, act: &Active, before: &[Quanta], lin: &mut [Quanta], tot: &mut [Quanta]) {
    let Some(e) = act.electron else { return };
    let left: Quanta = act.metals.iter().map(|m| lin[m.lin]).sum();
    if to_mol(left) > TRACE_METAL || act.metals.iter().any(|m| lin[m.lin] > before[m.sp]) {
        return;
    }
    let mut run = |kind: Kind, q: Quanta, lin: &mut [Quanta]| {
        let rx = act.rxs.iter().find(|r| r.kind == kind).expect("reação de eletrodo");
        rx.lin.iter().for_each(|&(i, c)| lin[i] += c as Quanta * q);
        rx.comp.iter().for_each(|&(j, c)| tot[j] += c as Quanta * q);
    };
    for (m, info) in act.metals.iter().enumerate() {
        if db.species[info.ion.sp].g < 0.0 {
            let q = lin[info.lin];
            run(Kind::Couple(m), q, lin);
        }
    }
    let pairs = lin[e].max(0) / 2;
    run(Kind::Her, pairs, lin);
}

/// Raiz do balanço de elétrons no estado atual. Ele é monótono em E, então a bisseção sempre serve de
/// chute ao Newton, que sozinho se perderia nas exponenciais.
fn mixed_potential(env: &Env, on: &[usize], q: &Local, electron: usize, h: f64) -> f64 {
    let ox: Vec<(usize, f64)> = on
        .iter()
        .filter_map(|&k| {
            env.act.rxs[k].lin.iter().find(|x| x.0 == electron).map(|&(_, c)| (k, c as f64))
        })
        .collect();
    let ids: Vec<usize> = ox.iter().map(|x| x.0).collect();
    let mut out = vec![0.0; ids.len()];
    let mut p = q.clone();
    let mut net = |e: f64| {
        p.e = e;
        rates(env, &ids, &p, &mut out);
        q.nl[electron] + C_DL * e + h * out.iter().zip(&ox).map(|(r, (_, c))| r * c).sum::<f64>()
    };
    let (mut lo, mut hi) = (-4.0, 2.0);
    for _ in 0..50 {
        let m = 0.5 * (lo + hi);
        if net(m) > 0.0 {
            hi = m;
        } else {
            lo = m;
        }
    }
    0.5 * (lo + hi)
}
