//! Escoamento entre recipientes e o Newton conjunto.
//!
//! A pressão se equaliza em milissegundos e a química leva minutos, então os recipientes ligados são
//! resolvidos num único sistema implícito: um bloco por recipiente (`Work`) mais, para cada tubo, a
//! vazão e as quantidades transportadas.
//!
//! O que um tubo carrega não é escolhido por quem monta a rede. Depende de a ponta estar no gás ou
//! mergulhada, e das pressões: daí saem o borbulhamento, o sifão e a sucção reversa. Cada tubo está
//! num `Mode`; o passo é resolvido com os modos fixos e refeito se o resultado contradisser algum.

use crate::container::{Container, SimError, FILM_HOLD, MAX_FILL};
use crate::ledger::{to_mol, to_q, Quanta};
use crate::rates::{flow_root, gas_loss, tuning::{RISE, V_BREATH}};
use crate::step::{Change, Inflow, Solution, Staged, Work, NEWTON_TOL, SHORTAGE};
use chem::{Phase, MW_WATER, R, VM_WATER};
use solver::{Matrix, StepController, H_MIN};
use std::f64::consts::PI;

pub(crate) const G: f64 = 9.81;
/// Densidade da água, kg/m³. Soluções usam o mesmo valor, como no resto do kernel.
const RHO: f64 = MW_WATER / VM_WATER;
const MU_WATER: f64 = 1.0e-3;
/// Folga de pressão para mudar de modo, Pa. Evita alternar no limiar exato.
const DP_SWITCH: f64 = 2.0;
/// Uma ponta fica exposta quando o nível chega a `EXPOSE` dela e volta a mergulhar só em `DIP`, m.
const EXPOSE: f64 = 1e-4;
const DIP: f64 = 1e-3;
/// Diâmetro da bolha de um tubo mergulhado, m.
const BUBBLE: f64 = 4e-3;
/// Tempo para o excesso de filme escorrer do condensador, s.
const TAU_DRAIN: f64 = 1.0;
/// O Newton converge quadraticamente: três iterações completas seguidas abaixo disto sem chegar a
/// `NEWTON_TOL` são o arredondamento de traços, e não um resíduo que ainda vá cair. Fica 200 vezes
/// abaixo da tolerância do passo.
const STALL_TOL: f64 = 1e-5;

/// O que passa pelo tubo. `rev` = no sentido `to → from`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Mode {
    Blocked,
    /// As duas pontas no gás: troca nos dois sentidos.
    Mixed,
    /// Gás num só sentido, vencendo a coluna de líquido se a saída estiver mergulhada.
    Gas { rev: bool },
    Liquid { rev: bool },
    /// Retorno de condensado por gravidade.
    Drain,
}

/// Uma ligação, com o estado que ela guarda entre passos.
#[derive(Clone, Debug)]
pub(crate) struct Link {
    /// Posição dos dois recipientes no grupo que está sendo resolvido.
    pub at: [usize; 2],
    pub drain: bool,
    pub diameter: f64,
    pub length: f64,
    /// Cota do fundo de cada recipiente e de cada ponta, m.
    pub floor: [f64; 2],
    pub port: [f64; 2],
    /// Cota mais alta do tubo: o líquido precisa subir até lá para começar a escoar.
    pub crest: f64,
    pub check: bool,
    /// Subida de gás pelo mesmo gargalo, mol/s: segura o condensado se for rápida.
    pub updraft: f64,

    pub mode: Mode,
    pub sub: [bool; 2],
    /// O tubo está cheio de líquido, e a crista já não conta.
    pub primed: bool,
    /// Vazão do último passo: mol/s de gás ou fração/s do líquido do doador, positiva no sentido do modo.
    pub flow: f64,
    last: Vec<(usize, f64)>,
    /// Volume de líquido e gás que passou no sentido from → to desde o começo (m³ e mol).
    pub liquid_moved: f64,
    pub gas_moved: f64,
}

impl Link {
    pub fn new(diameter: f64, length: f64, floor: [f64; 2], port: [f64; 2], crest: f64) -> Link {
        Link {
            at: [0, 0], drain: false, diameter, length, floor, port, crest, check: false, updraft: 0.0,
            mode: Mode::Blocked, sub: [false; 2], primed: false, flow: 0.0, last: vec![],
            liquid_moved: 0.0, gas_moved: 0.0,
        }
    }
    /// Esquece o regime de escoamento. O líquido que enche o tubo continua nele.
    pub fn reset(&mut self) {
        (self.mode, self.flow) = (Mode::Blocked, 0.0);
        self.last.clear();
    }

    /// (doador, receptor) do modo, como índices 0/1 das pontas.
    fn ends(&self) -> (usize, usize) {
        match self.mode {
            Mode::Gas { rev: true } | Mode::Liquid { rev: true } => (1, 0),
            _ => (0, 1),
        }
    }

    /// Cota onde o líquido sai do tubo do lado `r`.
    fn exit(&self, r: usize, level: [f64; 2]) -> f64 {
        if self.sub[r] { level[r].max(self.port[r]) } else { self.port[r] }
    }

    /// Pressão (Pa) que sobra para mover líquido de `d` para `r`.
    fn head(&self, d: usize, r: usize, p: [f64; 2], level: [f64; 2]) -> f64 {
        let exit = self.exit(r, level);
        let top = if self.primed { exit } else { exit.max(self.crest) };
        p[d] - p[r] + RHO * G * (level[d] - top)
    }

    /// Modo que as pressões e os níveis (cotas) pedem.
    fn choose(&self, p: [f64; 2], level: [f64; 2]) -> Mode {
        if self.drain {
            return Mode::Drain;
        }
        if !self.sub[0] && !self.sub[1] && !self.check {
            return Mode::Mixed;
        }
        for (d, r, rev) in [(0, 1, false), (1, 0, true)] {
            if rev && self.check {
                break;
            }
            if self.sub[d] {
                if self.head(d, r, p, level) > DP_SWITCH {
                    return Mode::Liquid { rev };
                }
            } else if p[d] - p[r] - self.seal(r, level) > DP_SWITCH {
                return Mode::Gas { rev };
            }
        }
        Mode::Blocked
    }

    /// Coluna de líquido (Pa) que o gás precisa vencer para sair do lado `r`.
    fn seal(&self, r: usize, level: [f64; 2]) -> f64 {
        if self.sub[r] { RHO * G * (level[r] - self.port[r]).max(0.0) } else { 0.0 }
    }

    /// O modo ainda combina com as pontas estarem no gás ou mergulhadas?
    fn fits(&self) -> bool {
        let (d, _) = self.ends();
        match self.mode {
            Mode::Mixed => !self.sub[0] && !self.sub[1] && !self.check,
            Mode::Gas { .. } => !self.sub[d] && (self.check || self.sub[1 - d]),
            Mode::Liquid { .. } => self.sub[d],
            Mode::Drain => true,
            Mode::Blocked => false,
        }
    }
}

/// Altura do líquido, m acima do fundo.
pub(crate) fn level_of(c: &Container, water: f64) -> f64 {
    c.vessel.level(water * VM_WATER)
}
fn water(c: &Container) -> f64 {
    to_mol(c.n[c.act.masters[0]])
}

#[derive(Clone, Copy)]
enum Law {
    Gas { seal: f64, both: bool },
    Liquid,
    Drain { rate: f64, cap: f64 },
}

/// Uma ligação ativa dentro do passo. Incógnitas: `q` e a quantidade `z` de cada espécie de balanço
/// linear, positivas de `src` para `dst`.
struct Flow {
    link: usize,
    src: usize,
    dst: usize,
    law: Law,
    /// (espécie, índice linear na origem, no destino)
    lin: Vec<(usize, usize, usize)>,
    /// Decomposição de cada espécie aquosa da origem nas componentes do destino.
    map: Vec<Vec<(usize, f64)>>,
    /// Vazão de gás (mol/s) ou fração do líquido final da origem.
    q: f64,
    z: Vec<f64>,
    col: usize,
}

impl Flow {
    fn new(k: usize, l: &Link, nodes: &[&mut Container], live: &[bool], q0: &[f64], level: [f64; 2]) -> Flow {
        let (d, r) = l.ends();
        let (src, dst) = (l.at[d], l.at[r]);
        let (a, b) = (&nodes[src].act, &nodes[dst].act);
        let gas = matches!(l.mode, Mode::Mixed | Mode::Gas { .. });
        let law = match l.mode {
            Mode::Mixed => Law::Gas { seal: 0.0, both: true },
            Mode::Gas { .. } => Law::Gas { seal: l.seal(r, level), both: false },
            Mode::Drain => {
                let drop = (l.port[0] - l.exit(1, level)).max(0.01);
                let ok = (1.0 + (q0[0] - q0[1]) / (RHO * G * drop)).clamp(0.0, 1.0);
                Law::Drain { rate: ok / TAU_DRAIN, cap: ok * l.flooding(q0[0], nodes[src].t) + 1e-12 }
            }
            _ => Law::Liquid,
        };
        let same = |i: usize| b.lin_of[i].expect("recipientes ligados têm as mesmas espécies");
        let lin = if gas {
            a.gases.iter().filter(|g| live[g.row.sp]).map(|g| (g.row.sp, g.lin, same(g.row.sp))).collect()
        } else {
            a.lone_aq.iter().map(|&(i, _)| (a.lin[i], i, same(a.lin[i]))).collect::<Vec<_>>()
        };
        let map = if gas {
            vec![]
        } else {
            a.masters.iter().chain(&a.secs).map(|&i| {
                if let Some(j) = b.masters.iter().position(|&m| m == i) {
                    return vec![(j, 1.0)];
                }
                let s = b.secs.iter().position(|&m| m == i).expect("mesmo conjunto aquoso");
                b.b[s].iter().enumerate().filter(|x| *x.1 != 0).map(|(j, &c)| (j, c as f64)).collect()
            }).collect()
        };
        let z = vec![0.0; lin.len()];
        Flow { link: k, src, dst, law, lin, map, q: 0.0, z, col: 0 }
    }
    fn one_way(&self) -> bool {
        matches!(self.law, Law::Liquid | Law::Gas { both: false, .. })
    }
}

impl Link {
    /// Maior vazão de condensado (mol/s) que desce contra o vapor que sobe (Wallis).
    fn flooding(&self, p: f64, t: f64) -> f64 {
        let area = 0.25 * PI * self.diameter * self.diameter;
        let j_gas = self.updraft.max(0.0) * R * t / p / area;
        let scale = (G * self.diameter).sqrt();
        let jg = j_gas / scale * (p * 0.024 / (R * t) / RHO).sqrt();
        let jl = (0.8 - jg.sqrt()).max(0.0).powi(2) * scale;
        jl * area / VM_WATER
    }

    /// Resíduo (Pa) e vazão natural de gás nas condições dadas. `x` = [p_src, t_src, p_dst, t_dst, Q].
    fn gas_balance(&self, seal: f64, x: [f64; 5]) -> f64 {
        let dp = x[0] - x[2] - seal;
        let (pu, tu) = if dp > 0.0 { (x[0], x[1]) } else { (x[2], x[3]) };
        let (a, b, c) = gas_loss(dp, pu, tu, self.diameter, self.length);
        let v = x[4] / c;
        dp - (a * v + b * v * v.abs())
    }
    fn gas_flow(&self, seal: f64, x: [f64; 4]) -> f64 {
        let dp = x[0] - x[2] - seal;
        let (pu, tu) = if dp > 0.0 { (x[0], x[1]) } else { (x[2], x[3]) };
        let (a, b, c) = gas_loss(dp, pu, tu, self.diameter, self.length);
        c * flow_root(dp, a, b)
    }
    /// Escala da troca simultânea nos dois sentidos, mol/s.
    fn breath(&self) -> f64 {
        V_BREATH * 0.25 * PI * self.diameter * self.diameter * 40.0
    }
    /// Coeficientes de ΔP = a·V̇ + b·V̇² para água. O termo viscoso já lineariza a lei perto de zero.
    fn liquid_loss(&self) -> (f64, f64) {
        let r = 0.5 * self.diameter;
        let area = PI * r * r;
        let b = RHO / (2.0 * area * area) * (1.5 + 0.035 * self.length / self.diameter);
        (8.0 * MU_WATER * self.length / (PI * r.powi(4)), b)
    }
}

/// Escoamento do filme em excesso, mol/s, e sua derivada em relação à água.
fn drain_rate(rate: f64, cap: f64, n: f64) -> (f64, f64) {
    let y = (n - FILM_HOLD).max(0.0);
    let s = 0.1 * FILM_HOLD;
    let (g, dg) = (rate * y * y / (y + s), rate * y * (y + 2.0 * s) / ((y + s) * (y + s)));
    let k = 1.0 + g / cap;
    (g / k, dg / (k * k))
}

/// Pressão de um recipiente e suas derivadas (ln água, T, mol de gás).
fn pressure(w: &Work) -> [f64; 4] {
    let p = w.q.pressure(w.env.act, w.env.vessel);
    let vg = w.q.gas_volume(w.env.vessel);
    [p, p * liquid_volume(w) / vg, p / w.q.t, R * w.q.t / vg]
}
fn liquid_volume(w: &Work) -> f64 {
    w.q.lnw.exp() / MW_WATER * VM_WATER
}

/// Colunas do sistema global em que cada quantidade linear de um recipiente aparece.
type Cols = Vec<Vec<(usize, f64)>>;

struct Net<'a, 'b> {
    works: Vec<Work<'a>>,
    flows: Vec<Flow>,
    links: &'b [Link],
    off: Vec<usize>,
    cols: Vec<Cols>,
    n: usize,
    h: f64,
}

impl Net<'_, '_> {
    /// Soma os termos dos tubos ao resíduo e ao jacobiano globais.
    fn couple(&self, f: &mut [f64], jac: &mut Matrix) {
        let h = self.h;
        for fl in &self.flows {
            let l = &self.links[fl.link];
            let (a, b) = (&self.works[fl.src], &self.works[fl.dst]);
            let (oa, ob) = (self.off[fl.src], self.off[fl.dst]);
            let (ca, cb) = (&self.cols[fl.src], &self.cols[fl.dst]);
            let sp = &a.env.db.species;
            let cq = fl.col;

            // Efeito das quantidades transportadas nas linhas de cada lado.
            for (k, &(id, la, lb)) in fl.lin.iter().enumerate() {
                let cz = cq + 1 + k;
                a.lin_column(la, -1.0, &mut |r, v| *jac.at(oa + r, cz) += v);
                b.lin_column(lb, 1.0, &mut |r, v| *jac.at(ob + r, cz) += v);
                // Quem sai leva a energia que tinha na origem.
                let z = fl.z[k];
                let from_a = z >= 0.0;
                let (ow, t) = if from_a { (oa + a.it, a.q.t) } else { (ob + b.it, b.q.t) };
                let e = if sp[id].phase == Phase::Gas { sp[id].h_t(t) } else { sp[id].u_t(t) };
                f[oa + a.it] += z * e;
                f[ob + b.it] -= z * e;
                *jac.at(oa + a.it, cz) += e;
                *jac.at(ob + b.it, cz) -= e;
                *jac.at(oa + a.it, ow) += z * sp[id].cp;
                *jac.at(ob + b.it, ow) -= z * sp[id].cp;
            }

            let (pa, pb) = (pressure(a), pressure(b));
            let on_pressure = |jac: &mut Matrix, row: usize, w: &Work, o: usize, c: &Cols, d: [f64; 4], k: f64| {
                *jac.at(row, o) += k * d[1];
                *jac.at(row, o + w.it) += k * d[2];
                for g in &w.env.act.gases {
                    for &(col, s) in &c[g.lin] {
                        *jac.at(row, col) += k * d[3] * s;
                    }
                }
            };
            match fl.law {
                Law::Gas { seal, both } => {
                    let x = [pa[0], a.q.t, pb[0], b.q.t, fl.q];
                    let at = |x| l.gas_balance(seal, x);
                    let f0 = at(x);
                    let br = l.breath();
                    let step = [1e-6 * x[0], 1e-3, 1e-6 * x[2], 1e-3, 1e-6 * (fl.q.abs() + br)];
                    let mut d = [0.0; 5];
                    for i in 0..5 {
                        let mut y = x;
                        y[i] += step[i];
                        d[i] = (at(y) - f0) / step[i];
                    }
                    f[cq] = f0;
                    *jac.at(cq, cq) += d[4];
                    *jac.at(cq, oa + a.it) += d[1];
                    *jac.at(cq, ob + b.it) += d[3];
                    on_pressure(jac, cq, a, oa, ca, pa, d[0]);
                    on_pressure(jac, cq, b, ob, cb, pb, d[2]);

                    // Composição da origem de cada sentido.
                    let (go, gi, dgo, dgi) = if both {
                        let mix = (fl.q * fl.q + br * br).sqrt();
                        let s = fl.q / mix;
                        (0.5 * (mix + fl.q), 0.5 * (mix - fl.q), 0.5 * (s + 1.0), 0.5 * (s - 1.0))
                    } else {
                        (fl.q, 0.0, 1.0, 0.0)
                    };
                    let (na, nb) = (a.gas_total().max(1e-300), b.gas_total().max(1e-300));
                    for (k, &(_, la, lb)) in fl.lin.iter().enumerate() {
                        let row = cq + 1 + k;
                        let (ya, yb) = (a.q.nl[la] / na, b.q.nl[lb] / nb);
                        f[row] = fl.z[k] - h * (go * ya - gi * yb);
                        *jac.at(row, row) += 1.0;
                        *jac.at(row, cq) -= h * (dgo * ya - dgi * yb);
                        for (w, c, l, y, k) in [(a, ca, la, ya, h * go / na), (b, cb, lb, yb, -h * gi / nb)] {
                            for &(col, s) in &c[l] {
                                *jac.at(row, col) -= k * s;
                            }
                            for g in &w.env.act.gases {
                                for &(col, s) in &c[g.lin] {
                                    *jac.at(row, col) += k * y * s;
                                }
                            }
                        }
                    }
                }
                Law::Liquid | Law::Drain { .. } => {
                    let (phi, va) = (fl.q, liquid_volume(a));
                    if let Law::Drain { rate, cap } = fl.law {
                        let n = va / VM_WATER;
                        let (g, dg) = drain_rate(rate, cap, n);
                        f[cq] = phi - h * g / n;
                        *jac.at(cq, cq) += 1.0;
                        *jac.at(cq, oa) -= h * (dg - g / n);
                    } else {
                        let (d, r) = l.ends();
                        let mut level = [0.0; 2];
                        level[d] = l.floor[d] + a.env.vessel.level(va);
                        level[r] = l.floor[r] + b.env.vessel.level(liquid_volume(b));
                        let (ka, kb) = l.liquid_loss();
                        let v = phi * va / h;
                        let dp = pa[0] - pb[0] + RHO * G * (level[d] - l.exit(r, level));
                        let slope = ka + 2.0 * kb * v.abs();
                        f[cq] = dp - (ka * v + kb * v * v.abs());
                        *jac.at(cq, cq) -= slope * va / h;
                        *jac.at(cq, oa) += RHO * G * (level[d] - l.floor[d]) - slope * v;
                        if l.sub[r] && level[r] > l.port[r] {
                            *jac.at(cq, ob) -= RHO * G * (level[r] - l.floor[r]);
                        }
                        on_pressure(jac, cq, a, oa, ca, pa, 1.0);
                        on_pressure(jac, cq, b, ob, cb, pb, -1.0);
                    }
                    // Sai a mesma fração de tudo o que está dissolvido: a carga vai junta e nada pode
                    // ficar negativo.
                    let act = a.env.act;
                    let mut e = va * pa[0]; // trabalho para empurrar o líquido
                    *jac.at(oa + a.it, oa) += phi * e;
                    *jac.at(ob + b.it, oa) -= phi * e;
                    for s in 0..fl.map.len() {
                        let id = if s < a.nc { act.masters[s] } else { act.secs[s - a.nc] };
                        let n = a.aqueous(s);
                        let us = sp[id].u_t(a.q.t);
                        e += n * us;
                        *jac.at(oa + a.it, oa + a.it) += phi * n * sp[id].cv();
                        *jac.at(ob + b.it, oa + a.it) -= phi * n * sp[id].cv();
                        let mut add = |row: usize, c: f64| {
                            f[row] += c * phi * n;
                            *jac.at(row, cq) += c * n;
                            for v in 0..a.nv {
                                let d = a.dn[s * a.nv + v];
                                if d != 0.0 {
                                    *jac.at(row, oa + v) += c * phi * d;
                                }
                            }
                        };
                        if s < a.nc {
                            add(oa + s, 1.0);
                        } else {
                            for (j, &c) in act.b[s - a.nc].iter().enumerate().filter(|x| *x.1 != 0) {
                                add(oa + j, c as f64);
                            }
                        }
                        for &(j, c) in &fl.map[s] {
                            add(ob + j, -c);
                        }
                        for v in 0..a.nv {
                            let d = a.dn[s * a.nv + v];
                            if d != 0.0 {
                                *jac.at(oa + a.it, oa + v) += phi * us * d;
                                *jac.at(ob + b.it, oa + v) -= phi * us * d;
                            }
                        }
                    }
                    f[oa + a.it] += phi * e;
                    f[ob + b.it] -= phi * e;
                    *jac.at(oa + a.it, cq) += e;
                    *jac.at(ob + b.it, cq) -= e;
                    for (k, &(_, la, _)) in fl.lin.iter().enumerate() {
                        let row = cq + 1 + k;
                        f[row] = fl.z[k] - phi * a.nlv[la];
                        *jac.at(row, row) += 1.0;
                        *jac.at(row, cq) -= a.nlv[la];
                        for &(col, s) in &ca[la] {
                            *jac.at(row, col) -= phi * s;
                        }
                    }
                }
            }
        }
    }

    /// Recalcula o que cada recipiente recebe pelos tubos.
    fn refresh_ext(&mut self) {
        self.works.iter_mut().for_each(|w| w.ext.iter_mut().for_each(|v| *v = 0.0));
        for fl in &self.flows {
            for (&(_, la, lb), &z) in fl.lin.iter().zip(&fl.z) {
                self.works[fl.src].ext[la] -= z;
                self.works[fl.dst].ext[lb] += z;
            }
        }
    }

    /// `Err(Some(k))`: a ligação `k` quer escoar ao contrário do que o seu modo permite.
    fn solve(mut self, trace: bool) -> Result<(Vec<Solution>, Vec<Flow>, u64), Option<usize>> {
        let mut jac = Matrix::default();
        let mut f = vec![0.0; self.n];
        let mut dnl: Vec<Vec<f64>> = self.cols.iter().map(|c| vec![0.0; c.len()]).collect();
        let mut settled = 0;
        for iter in 1..=40u64 {
            jac.reset(self.n);
            f.iter_mut().for_each(|v| *v = 0.0);
            for (w, &o) in self.works.iter_mut().zip(&self.off) {
                w.assemble();
                for r in 0..w.nv {
                    f[o + r] = w.f[r];
                    let k = (o + r) * self.n + o;
                    jac.a[k..k + w.nv].copy_from_slice(&w.jac.a[r * w.nv..(r + 1) * w.nv]);
                }
            }
            self.couple(&mut f, &mut jac);
            f.iter_mut().for_each(|v| *v = -*v);
            if !jac.solve(&mut f) {
                if trace {
                    println!("   it {iter}: jacobiano singular");
                }
                return Err(None);
            }

            let mut al = 1.0f64;
            for ((w, d), (c, &o)) in self.works.iter().zip(&mut dnl).zip(self.cols.iter().zip(&self.off)) {
                for (x, col) in d.iter_mut().zip(c) {
                    *x = col.iter().map(|&(k, s)| s * f[k]).sum();
                }
                al = al.min(w.limit(&f[o..o + w.nv], d));
            }
            for fl in &self.flows {
                if !matches!(fl.law, Law::Gas { .. }) && fl.q + f[fl.col] < -0.5 {
                    al = al.min(0.9 * (fl.q + 0.5) / -f[fl.col]);
                }
            }
            if al < 1e-9 || f.iter().any(|v| !v.is_finite()) {
                // Vazão negativa tiraria do destino algo que ele não tem: o modo é que está errado.
                let back = self.flows.iter().find(|fl| fl.one_way() && fl.q + f[fl.col] < 0.0);
                if trace {
                    println!("   it {iter}: sem passo admissível");
                }
                return Err(back.map(|fl| fl.link));
            }

            let mut change = Change::default();
            for fl in &mut self.flows {
                let d = f[fl.col];
                if let Law::Gas { .. } = fl.law {
                    let br = self.links[fl.link].breath();
                    let ng = self.works[fl.src].gas_total().min(self.works[fl.dst].gas_total());
                    change.bump((d.abs() / (fl.q.abs() + br)).min(self.h * d.abs() / ng), "vazão no tubo");
                } else {
                    change.bump(d.abs(), "líquido no tubo");
                }
                fl.q += al * d;
                for (k, z) in fl.z.iter_mut().enumerate() {
                    *z += al * f[fl.col + 1 + k];
                }
            }
            if !self.flows.is_empty() {
                self.refresh_ext();
            }
            for ((w, d), &o) in self.works.iter_mut().zip(&dnl).zip(&self.off) {
                w.apply(al, &f[o..o + w.nv], d, &mut change);
                if !(w.q.t > 150.0 && w.q.t < 3000.0) {
                    return Err(None);
                }
            }
            if trace && iter > 30 {
                println!("   it {iter} al={al:.2e} mudança={:.2e} em {}", change.0, change.1);
            }
            settled = if al == 1.0 && change.0 < STALL_TOL { settled + 1 } else { 0 };
            if settled > 0 && (change.0 < NEWTON_TOL || settled == 3) {
                return Ok((self.works.into_iter().map(Work::into_solution).collect(), self.flows, iter));
            }
        }
        Err(None)
    }
}

/// Dá um passo aceito, de no máximo `limit` segundos, num grupo de recipientes ligados.
pub(crate) fn group_step(
    nodes: &mut [&mut Container],
    links: &mut [Link],
    ctrl: &mut StepController,
    limit: f64,
) -> Result<(), SimError> {
    for c in nodes.iter() {
        c.check_domain()?;
        if !links.is_empty() && c.closure.sealed() && water(c) * VM_WATER > MAX_FILL * c.vessel.volume {
            return Err(SimError::Overfilled);
        }
    }
    let trace = nodes[0].trace;
    let time = nodes[0].time;
    let nn = nodes.len();
    let networked = nn > 1;
    let tot: Vec<Vec<Quanta>> = nodes.iter().map(|c| c.component_totals()).collect();
    let q0: Vec<_> = nodes.iter().map(|c| c.local()).collect();
    let p0: Vec<f64> = nodes.iter().zip(&q0).map(|(c, q)| q.pressure(&c.act, &c.vessel)).collect();
    let w0: Vec<f64> = nodes.iter().map(|c| water(c)).collect();
    // Observáveis de todos, em sequência; `owner` diz de quem é cada um.
    let mut y0 = Vec::new();
    let mut owner = Vec::new();
    for (i, c) in nodes.iter().enumerate() {
        let y = c.observables(&q0[i].nl, c.t, p0[i]);
        owner.extend((0..y.len()).map(|k| (i, k)));
        y0.extend(y);
    }
    if networked {
        y0.extend_from_slice(&w0);
        owner.extend((0..nn).map(|i| (i, usize::MAX)));
    }

    let mut live = vec![false; nodes[0].n.len()];
    if networked {
        for c in nodes.iter() {
            live.iter_mut().zip(c.live_gases()).for_each(|(a, b)| *a |= b);
        }
    }

    let levels = |l: &Link, w: &dyn Fn(usize) -> f64| -> [f64; 2] {
        [0, 1].map(|e| l.floor[e] + level_of(&nodes[l.at[e]], w(l.at[e])))
    };
    let mut sparge = vec![0.0; nn];
    let before: Vec<Mode> = links.iter().map(|l| l.mode).collect();
    for l in links.iter_mut() {
        let lv = levels(l, &|i| w0[i]);
        for e in 0..2 {
            l.sub[e] = !l.drain && lv[e] > l.port[e] + if l.sub[e] { EXPOSE } else { DIP };
        }
        if !l.fits() {
            l.mode = l.choose([p0[l.at[0]], p0[l.at[1]]], lv);
        }
        let (d, r) = l.ends();
        if let Mode::Gas { .. } = l.mode {
            if l.sub[r] {
                let i = l.at[r];
                let vdot = l.flow.max(0.0) * R * nodes[l.at[d]].t / p0[i];
                let v_liq = w0[i] * VM_WATER;
                sparge[i] += (6.0 / BUBBLE) * (vdot * (lv[r] - l.port[r]) / RISE).min(0.3 * v_liq);
            }
        }
    }

    // Um modo adotado para um passo longo pode não valer num mais curto: toda rejeição recomeça daqui.
    let start_modes: Vec<Mode> = links.iter().map(|l| l.mode).collect();
    let rewind = |links: &mut [Link]| links.iter_mut().zip(&start_modes).for_each(|(l, m)| l.mode = *m);

    let mut switches = 0;
    loop {
        let h = ctrl.h.min(limit);
        if h < H_MIN && h < limit {
            return Err(SimError::StepUnderflow { time });
        }

        // --- monta e resolve ---
        let solved = {
            let mut works: Vec<Work> = (0..nn)
                .map(|i| Work::new(&*nodes[i], h, &tot[i], &q0[i], networked.then_some(&live[..]), sparge[i]))
                .collect();
            let mut flows = Vec::new();
            for (k, l) in links.iter().enumerate().filter(|x| x.1.mode != Mode::Blocked) {
                let p = [p0[l.at[0]], p0[l.at[1]]];
                let lv = levels(l, &|i| w0[i]);
                let mut fl = Flow::new(k, l, nodes, &live, &p, lv);
                fl.q = match fl.law {
                    Law::Gas { seal, .. } => {
                        l.gas_flow(seal, [p0[fl.src], nodes[fl.src].t, p0[fl.dst], nodes[fl.dst].t])
                    }
                    Law::Liquid => {
                        let (d, r) = l.ends();
                        let (a, b) = l.liquid_loss();
                        (flow_root(l.head(d, r, p, lv).max(0.0), a, b) * h / (w0[fl.src] * VM_WATER)).min(0.1)
                    }
                    Law::Drain { rate, cap } => {
                        (h * drain_rate(rate, cap, w0[fl.src]).0 / w0[fl.src]).min(0.5)
                    }
                };
                for (z, &(id, ..)) in fl.z.iter_mut().zip(&fl.lin) {
                    *z = l.last.iter().find(|x| x.0 == id).map_or(0.0, |x| x.1 * h);
                }
                flows.push(fl);
            }
            let mut off = Vec::new();
            let mut n = 0;
            for w in &works {
                off.push(n);
                n += w.nv;
            }
            for fl in &mut flows {
                fl.col = n;
                n += 1 + fl.lin.len();
            }
            let mut cols: Vec<Cols> = Vec::new();
            for (w, &o) in works.iter().zip(&off) {
                let mut c: Cols = vec![vec![]; w.nlv.len()];
                for (a, &k) in w.on.iter().enumerate() {
                    w.env.act.rxs[k].lin.iter().for_each(|&(i, s)| c[i].push((o + w.ix + a, s as f64)));
                }
                cols.push(c);
            }
            for fl in &flows {
                for (k, &(_, la, lb)) in fl.lin.iter().enumerate() {
                    cols[fl.src][la].push((fl.col + 1 + k, -1.0));
                    cols[fl.dst][lb].push((fl.col + 1 + k, 1.0));
                }
            }
            for fl in &flows {
                for (&(_, la, lb), &z) in fl.lin.iter().zip(&fl.z) {
                    works[fl.src].ext[la] -= z;
                    works[fl.dst].ext[lb] += z;
                }
            }
            if networked {
                if !works.iter_mut().fold(true, |ok, w| w.extrapolate() && ok) {
                    works.iter_mut().for_each(Work::start_cold);
                    flows.iter_mut().for_each(|fl| fl.z.iter_mut().for_each(|z| *z = 0.0));
                }
            } else if !works[0].extrapolate() {
                works[0].start_cold();
            }
            Net { works, flows, links: &*links, off, cols, n, h }.solve(trace)
        };
        let (sols, flows, iters) = match solved {
            Ok(s) => s,
            Err(back) => {
                if trace {
                    println!("t={time:.4e} h={h:.2e} NEWTON FALHOU {:?}", links.iter().map(|l| l.mode).collect::<Vec<_>>());
                }
                match back {
                    Some(k) if switches % 6 != 5 => {
                        links[k].mode = Mode::Blocked;
                        switches += 1;
                    }
                    _ => {
                        switches = 0;
                        ctrl.reject(h, None);
                        rewind(links);
                    }
                }
                continue;
            }
        };

        // --- os modos supostos se confirmam? ---
        let w1: Vec<f64> = nodes.iter().zip(&sols).map(|(c, s)| s.amount[c.act.masters[0]]).collect();
        let mut cut = 1.0f64;
        let mut next = Vec::with_capacity(links.len());
        for (k, l) in links.iter().enumerate() {
            let lv = levels(l, &|i| w1[i]);
            let q = flows.iter().find(|f| f.link == k).map_or(0.0, |f| f.q);
            next.push(match l.mode {
                Mode::Blocked => l.choose([sols[l.at[0]].pressure, sols[l.at[1]].pressure], lv),
                Mode::Gas { .. } | Mode::Liquid { .. } if q < 0.0 => Mode::Blocked,
                m => m,
            });
            if let Mode::Liquid { .. } = l.mode {
                // O nível passou da ponta do tubo: encurta o passo para parar nela.
                let (d, lv0) = (l.ends().0, levels(l, &|i| w0[i]));
                if lv[d] < l.port[d] - 5.0 * EXPOSE {
                    cut = cut.min(((lv0[d] - l.port[d]) / (lv0[d] - lv[d])).clamp(0.02, 0.9));
                }
            }
        }
        // Recipiente aberto que enche transborda depois do passo; dentro dele o líquido tem de caber.
        if nodes.iter().zip(&w1).any(|(c, w)| !c.closure.sealed() && w * VM_WATER > 0.99 * c.vessel.volume) && h > 1e-6 {
            cut = cut.min(0.4);
        }
        if cut < 1.0 {
            ctrl.rejected += 1;
            ctrl.h = h * cut;
            rewind(links);
            continue;
        }
        if links.iter().zip(&next).any(|(l, m)| l.mode != *m) {
            links.iter_mut().zip(next).for_each(|(l, m)| l.mode = m);
            switches += 1;
            if switches % 6 == 0 {
                ctrl.reject(h, None); // alternando: só um passo menor separa os regimes
                rewind(links);
            }
            continue;
        }
        if links.iter().zip(&before).any(|(l, b)| l.mode != *b) {
            ctrl.forget();
        }

        // --- precisão ---
        let mut y1 = Vec::with_capacity(y0.len());
        for (c, s) in nodes.iter().zip(&sols) {
            y1.extend(c.observables(&s.nl, s.t, s.pressure));
        }
        if networked {
            y1.extend_from_slice(&w1);
        }
        let mut start = vec![0; nn];
        owner.iter().enumerate().rev().filter(|x| x.1 .1 == 0).for_each(|(g, x)| start[x.0] = g);
        let tol = |g: usize| {
            let (i, k) = owner[g];
            if k == usize::MAX {
                return 0.01 * y0[g].max(y1[g]) + 1e-3;
            }
            nodes[i].tolerance(k, &y0[start[i]..], &y1[start[i]..])
        };
        let err = ctrl.error(&y0, &y1, h, tol);
        if trace {
            let e = |g: usize| (y1[g] - y0[g]).abs() / tol(g);
            let g = (0..y0.len()).max_by(|&a, &b| e(a).total_cmp(&e(b))).unwrap();
            let (i, k) = owner[g];
            let quem = match k {
                0 => "T",
                1 => "P",
                usize::MAX => "água",
                _ => nodes[i].db.species[nodes[i].act.lin[k - 2]].name,
            };
            let modos: Vec<_> = links.iter().map(|l| l.mode).collect();
            let est: Vec<_> = sols.iter().map(|s| format!("{:.2}K {:.0}Pa", s.t, s.pressure)).collect();
            println!("t={time:.4e} h={h:.2e} it={iters} err={err:.2e} ({quem}@{i}: {:.4e} -> {:.4e}) {est:?} {modos:?}", y0[g], y1[g]);
        }
        if err > 1.0 {
            ctrl.reject(h, Some(err));
            rewind(links);
            continue;
        }

        // --- limites mecânicos: para no instante em que o vidro ou a rolha cede ---
        let mut at = 1.0f64;
        for (i, (c, s)) in nodes.iter().zip(&sols).enumerate() {
            let (a, b) = (c.load(p0[i], c.t, c.t_wall), c.load(s.pressure, s.t, s.tw));
            if a < 1.0 && b > 1.01 {
                at = at.min(((1.005 - a) / (b - a)).clamp(0.1, 0.95));
            }
        }
        if at < 1.0 && h > 1e-6 {
            ctrl.rejected += 1;
            ctrl.h = h * at;
            rewind(links);
            continue;
        }

        // --- ledger ---
        let Some(staged) = stage_all(nodes, &flows, &sols, h, &tot) else {
            ctrl.reject(h, None);
            rewind(links);
            continue;
        };
        for (k, l) in links.iter_mut().enumerate() {
            let fl = flows.iter().find(|f| f.link == k);
            let sign = if l.ends().0 == 0 { 1.0 } else { -1.0 };
            l.last.clear();
            l.flow = 0.0;
            if let Some(fl) = fl {
                l.last.extend(fl.lin.iter().zip(&fl.z).map(|(x, z)| (x.0, z / h)));
                if let Law::Gas { .. } = fl.law {
                    l.flow = fl.q;
                    l.gas_moved += sign * fl.z.iter().sum::<f64>();
                    l.primed = false;
                } else {
                    l.flow = fl.q / h;
                    l.liquid_moved += sign * fl.q * w1[fl.src] * VM_WATER;
                    l.primed = !l.drain;
                }
            }
        }
        for ((c, new), s) in nodes.iter_mut().zip(staged).zip(sols) {
            c.newton_iterations += iters;
            c.apply(new, s, h);
        }
        for fl in &flows {
            let l = &links[fl.link];
            if matches!(l.mode, Mode::Gas { .. }) && l.sub[l.ends().1] {
                // O vapor condensa em água fria: sobe o gás inerte, saturado à temperatura do líquido.
                let c = &mut nodes[fl.dst];
                let vapor = |id: usize| c.act.gases.iter().any(|g| g.vapor && g.row.sp == id);
                let inert: f64 = fl.lin.iter().zip(&fl.z).filter(|x| !vapor(x.0 .0)).map(|x| x.1 / h).sum();
                let dry = 1.0 - c.vapor_fraction();
                c.bubbling += if inert < l.flow * dry { inert / dry } else { l.flow }.max(0.0);
            }
        }
        ctrl.accept(&y0, &y1, h, err, h < ctrl.h);
        return Ok(());
    }
}

/// Arredonda o que passou pelos tubos para quanta e prepara o estado novo de todos.
fn stage_all(
    nodes: &[&mut Container],
    flows: &[Flow],
    sols: &[Solution],
    h: f64,
    tot: &[Vec<Quanta>],
) -> Option<Vec<Staged>> {
    let mut ext: Vec<Inflow> = nodes
        .iter()
        .map(|c| Inflow { lin: vec![0; c.act.lin.len()], tot: vec![0; c.act.masters.len()], u: 0.0 })
        .collect();
    let rx: Vec<Vec<Quanta>> = sols.iter().map(|s| s.xi.iter().map(|&x| to_q(x)).collect()).collect();
    let mut moved: Vec<Vec<Quanta>> = flows.iter().map(|f| f.z.iter().map(|&z| to_q(z)).collect()).collect();
    for fl in flows {
        let a = &nodes[fl.src];
        let (sa, sb) = (&sols[fl.src], &sols[fl.dst]);
        let sp = &a.db.species;
        let mut e = 0.0;
        for (&(id, ..), &z) in fl.lin.iter().zip(&fl.z) {
            let t = if z >= 0.0 { sa.t } else { sb.t };
            e += z * if sp[id].phase == Phase::Gas { sp[id].h_t(t) } else { sp[id].u_t(t) };
        }
        if !matches!(fl.law, Law::Gas { .. }) {
            let act = &a.act;
            for (&i, _) in act.masters.iter().chain(&act.secs).zip(&fl.map) {
                e += fl.q * sa.amount[i] * sp[i].u_t(sa.t);
            }
            e += fl.q * sa.amount[act.masters[0]] * VM_WATER * sa.pressure;
        }
        ext[fl.src].u -= e;
        ext[fl.dst].u += e;
    }

    // Líquido: quanta de cada espécie aquosa, por tubo.
    let ids = |fl: &Flow| -> Vec<usize> { nodes[fl.src].act.masters.iter().chain(&nodes[fl.src].act.secs).copied().collect() };
    let coef = |c: &Container, s: usize, j: usize| {
        let nc = c.act.masters.len();
        if s < nc { (s == j) as Quanta } else { c.act.b[s - nc][j] as Quanta }
    };
    let mut liquid: Vec<Vec<Quanta>> = flows
        .iter()
        .map(|fl| match fl.law {
            Law::Gas { .. } => vec![],
            _ => ids(fl).iter().map(|&i| to_q(fl.q * sols[fl.src].amount[i])).collect(),
        })
        .collect();
    let mut short = 0;
    for _ in 0..64 {
        for e in &mut ext {
            e.tot.iter_mut().for_each(|x| *x = 0);
        }
        for ((fl, m), q) in flows.iter().zip(&moved).zip(&mut liquid).filter(|x| !x.1.is_empty()) {
            // Só atravessa líquido neutro: o arredondamento é absorvido pelo íon monovalente mais abundante.
            let (a, ids) = (&nodes[fl.src], ids(fl));
            let sp = &a.db.species;
            let mut z: Quanta = ids.iter().zip(&*q).map(|(&i, &n)| sp[i].z as Quanta * n).sum();
            z += fl.lin.iter().zip(m).map(|(x, &n)| sp[x.0].z as Quanta * n).sum::<Quanta>();
            let k = (0..ids.len()).filter(|&k| sp[ids[k]].z.abs() == 1).max_by_key(|&k| q[k].abs())?;
            q[k] -= z * sp[ids[k]].z as Quanta;
            for (s, &n) in q.iter().enumerate() {
                for (j, t) in ext[fl.src].tot.iter_mut().enumerate() {
                    *t -= coef(a, s, j) * n;
                }
                fl.map[s].iter().for_each(|&(j, c)| ext[fl.dst].tot[j] += c as Quanta * n);
            }
        }
        // Num traço, a solução em f64 pode pedir alguns quanta que o doador não tem: sai menos pelo
        // tubo que mais levou. Só se sabe o que falta depois de contar todos os tubos.
        let mut fixed = false;
        'falta: for (i, c) in nodes.iter().enumerate() {
            let t = c.tot_after(&tot[i], &sols[i].on, &rx[i], &ext[i].tot);
            for j in (0..t.len()).filter(|&j| t[j] < 0 && c.only_positive(j)) {
                let out = flows.iter().enumerate().filter(|x| x.1.src == i && !liquid[x.0].is_empty());
                let worst = out
                    .flat_map(|(f, _)| (0..liquid[f].len()).map(move |s| (f, s)))
                    .filter(|&(f, s)| coef(c, s, j) > 0 && liquid[f][s] > 0)
                    .max_by_key(|&(f, s)| liquid[f][s]);
                if let Some((f, s)) = worst {
                    let k = coef(c, s, j);
                    let back = ((-t[j] + k - 1) / k).min(liquid[f][s]);
                    liquid[f][s] -= back;
                    short += back;
                    fixed = true;
                    break 'falta;
                }
            }
        }
        if !fixed {
            break;
        }
    }
    // Falta de alguns quanta num doador: devolve pelo tubo que mais levou.
    for _ in 0..64 {
        for e in &mut ext {
            e.lin.iter_mut().for_each(|x| *x = 0);
        }
        for (fl, m) in flows.iter().zip(&moved) {
            for (&(_, la, lb), &q) in fl.lin.iter().zip(m) {
                ext[fl.src].lin[la] -= q;
                ext[fl.dst].lin[lb] += q;
            }
        }
        let mut fixed = false;
        'busca: for (i, c) in nodes.iter().enumerate() {
            let lin = c.lin_after(&sols[i].on, &rx[i], &ext[i]);
            for (j, &n) in lin.iter().enumerate().filter(|x| *x.1 < 0 && Some(x.0) != c.act.electron) {
                let mut worst: Option<(usize, usize, Quanta)> = None;
                for (f, fl) in flows.iter().enumerate() {
                    for (k, &(_, la, lb)) in fl.lin.iter().enumerate() {
                        let out = if fl.src == i && la == j {
                            moved[f][k]
                        } else if fl.dst == i && lb == j {
                            -moved[f][k]
                        } else {
                            0
                        };
                        if out > 0 && worst.map_or(true, |w| out > w.2) {
                            worst = Some((f, k, out));
                        }
                    }
                }
                if let Some((f, k, out)) = worst {
                    moved[f][k] -= moved[f][k].signum() * out.min(-n);
                    short += out.min(-n);
                    fixed = true;
                    break 'busca;
                }
            }
        }
        if !fixed {
            break;
        }
    }
    if short > to_q(SHORTAGE) {
        return None;
    }
    (0..nodes.len()).map(|i| nodes[i].stage(&sols[i], h, &tot[i], &ext[i])).collect()
}
