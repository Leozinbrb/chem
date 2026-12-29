//! Famílias cinéticas. Cada lei tem um fator que zera exatamente no equilíbrio termodinâmico, de
//! modo que nenhuma taxa pode empurrar o sistema contra a segunda lei. Onde o transporte limita, a forma é
//! (ida − volta)/(1 + ida/lim + volta/lim'): satura nos dois sentidos sem deslocar o equilíbrio.

use crate::active::{Active, Kind, Row};
use crate::vessel::{Ambient, Closure, Vessel};
use chem::{Database, FARADAY, MW_WATER, P0, R, T0, VM_WATER};

/// Parâmetros de transporte e de superfície que não pertencem a uma espécie. São palpites de ordem
/// de grandeza para vidraria de bancada e ficam juntos para serem calibrados juntos.
pub mod tuning {
    /// Coeficiente de transferência líquido–partícula sem agitação, m/s.
    pub const KM0: f64 = 2e-5;
    /// Ganho com agitação máxima.
    pub const KM_STIR: f64 = 5.0;
    /// Lado gás na superfície livre e dentro das bolhas, m/s.
    pub const KG_SURF: f64 = 3e-3;
    pub const KG_BUB: f64 = 0.2;
    /// Velocidade de subida de uma bolha, m/s.
    pub const RISE: f64 = 0.25;
    /// Lado líquido nas bolhas, m/s.
    pub const KL_BUB: f64 = 1.5e-4;
    /// Área específica de bolhas a supersaturação alta, m²/m³, e onde atinge metade.
    pub const A_BUB: f64 = 600.0;
    pub const SIGMA_HALF: f64 = 0.05;
    /// Troca difusivo-convectiva pelo gargalo aberto, m/s.
    pub const K_NECK: f64 = 2e-3;
    /// Velocidade de troca bidirecional na abertura quando o fluxo líquido é nulo, m/s.
    pub const V_BREATH: f64 = 5e-4;
    /// Área de nucleação por volume de líquido, m²/m³.
    pub const A_NUC: f64 = 10.0;
    /// Teto de (Ω^(1/σ) − 1) na precipitação.
    pub const S_CAP: f64 = 1e3;
    /// Capacitância da dupla camada, mol de elétrons por volt (≈ 1 nF). Um eletrodo real tem ~1e4 vezes
    /// mais; basta o suficiente para que um resíduo de arredondamento valha microvolts em vez de ter de
    /// se descarregar num único passo.
    pub const C_DL: f64 = 1e-14;
    /// Redução direta de água em relação à de H⁺ (ajusta i0 em meio básico).
    pub const KAPPA_W: f64 = 1e-7;
    /// Corrente-limite da redução de água (manto de gás), A/m².
    pub const I_LIM_W: f64 = 1e5;
    /// Corrente de troca do O2, A/m².
    pub const I0_ORR: f64 = 1e-6;
    /// Repassivação, mol/(m²·s), e largura suave da transição passivo/ativo.
    pub const K_REP: f64 = 1e-7;
    pub const EPS_FILM: f64 = 1e-4;
    /// Condução residual do filme completo. Sem ela um metal bem passivado não tem corrente nenhuma e
    /// seu potencial fica indefinido.
    pub const LEAK: f64 = 1e-7;
    /// Diferença de pressão abaixo da qual o escoamento é linearizado, Pa.
    pub const DP_REG: f64 = 1.0;
    /// Cristalito do metal depositado, m.
    pub const D_DEPOSIT: f64 = 10e-6;
}
use tuning::*;

/// População de partículas: área encolhe com n^(2/3).
#[derive(Clone, Copy, Debug)]
pub struct Particles {
    pub n0: f64,
    pub area0: f64,
}

/// Contexto congelado durante um passo.
pub struct Env<'a> {
    pub db: &'a Database,
    pub act: &'a Active,
    pub vessel: &'a Vessel,
    pub closure: Closure,
    pub ambient: Ambient,
    pub stir: f64,
    /// Por espécie.
    pub particles: &'a [Option<Particles>],
    /// Por sólido iônico: pode nuclear neste passo?
    pub nucleate: Vec<bool>,
    /// Por metal: molalidade dissolvida em todas as formas, no início do passo.
    pub dissolved: Vec<f64>,
    /// Por gás: fração molar no ar ambiente.
    pub air: Vec<f64>,
    /// Área das bolhas de gás borbulhado por um tubo mergulhado, m².
    pub sparge: f64,
}

/// Variáveis de que as taxas dependem.
#[derive(Clone)]
pub struct Local {
    pub lna: Vec<f64>,
    /// ln(kg de água)
    pub lnw: f64,
    /// ln γ para z² = 1
    pub lng: f64,
    pub t: f64,
    pub e: f64,
    /// Vazão pela abertura, mol/s. É incógnita própria do Newton: a relação vazão–pressão é ~1e7
    /// vezes mais rígida que o resto e, embutida nas taxas, contaminaria a composição do gás.
    pub flow: f64,
    pub nl: Vec<f64>,
    /// g°(T)/RT por espécie
    pub gr: Vec<f64>,
}

pub fn fill_gr(db: &Database, t: f64, out: &mut Vec<f64>) {
    out.clear();
    let k = 1.0 / (R * t);
    out.extend(db.species.iter().map(|s| s.g_t(t) * k));
}

#[inline]
fn ex(x: f64) -> f64 {
    x.clamp(-600.0, 300.0).exp()
}

impl Local {
    /// ln(Q/K) da reação que forma `row.sp` a partir das mestras, com atividade unitária de `sp`:
    /// é o ln da atividade de equilíbrio da espécie.
    #[inline]
    pub fn ln_eq(&self, act: &Active, row: &Row) -> f64 {
        let mut s = -self.gr[row.sp];
        for (j, &c) in row.comp.iter().enumerate() {
            if c != 0 {
                s += c as f64 * (self.lna[j] + self.gr[act.masters[j]]);
            }
        }
        for &(l, c) in &row.lone {
            s += c as f64 * (self.ln_a_lone(act, l) + self.gr[act.lin[l]]);
        }
        s
    }
    #[inline]
    pub fn ln_a_lone(&self, act: &Active, l: usize) -> f64 {
        let z = act.lone_aq.iter().find(|x| x.0 == l).map_or(0, |x| x.1);
        self.nl[l].abs().max(1e-300).ln() - self.lnw + (z * z) as f64 * self.lng
    }
    /// Sinal que `ln_a_lone` perde: um iterado do Newton pode ter gás dissolvido negativo, e as taxas
    /// continuam a mesma reta através de zero.
    #[inline]
    fn sign(&self, l: usize) -> f64 {
        if self.nl[l] < 0.0 { -1.0 } else { 1.0 }
    }
    pub fn gas_volume(&self, v: &Vessel) -> f64 {
        (v.volume - self.lnw.exp() / MW_WATER * VM_WATER).max(1e-7)
    }
    pub fn pressure(&self, act: &Active, v: &Vessel) -> f64 {
        let n: f64 = act.gases.iter().map(|g| self.nl[g.lin]).sum();
        n * R * self.t / self.gas_volume(v)
    }
}

/// Área exposta de um sólido.
pub fn area(env: &Env, sp: usize, n: f64, d_fine: f64) -> f64 {
    if n <= 0.0 {
        return 0.0;
    }
    area_of(env.particles[sp], &env.db.species[sp], n, d_fine)
}

/// Área de `n` mols: população conhecida, ou grãos de diâmetro `d_fine` para o que nasceu no frasco.
pub(crate) fn area_of(p: Option<Particles>, sp: &chem::Species, n: f64, d_fine: f64) -> f64 {
    match p {
        Some(p) if p.n0 > 0.0 => p.area0 * (n / p.n0).cbrt().powi(2),
        _ => 6.0 * sp.vm / d_fine * n,
    }
}

/// Fração descoberta de um metal com filme; suave em torno da cobertura total.
fn exposed(theta: f64) -> f64 {
    let x = (1.0 - theta) / EPS_FILM;
    let s = if x > 40.0 { x } else { x.exp().ln_1p() };
    (EPS_FILM * s + LEAK).min(1.0)
}

/// Perda de carga de gás num duto, ΔP = a·V̇ + b·V̇|V̇|: devolve (a, b, mol/m³ a montante). `pu` e `tu` são
/// as condições a montante.
///
/// Perda viscosa + inercial; só Hagen–Poiseuille violaria Bernoulli já a 100 Pa. O coeficiente de
/// perda cresce com ΔP/P de modo que, a pressão alta, a vazão tende ao limite sônico (∝ P a montante).
pub(crate) fn gas_loss(dp: f64, pu: f64, tu: f64, d: f64, len: f64) -> (f64, f64, f64) {
    const MU: f64 = 1.85e-5;
    const M: f64 = 0.029;
    let r = 0.5 * d;
    let area = std::f64::consts::PI * r * r;
    let c_up = pu / (R * tu);
    let choke = 1.0 + 3.4 * (dp / pu).powi(2);
    let b = c_up * M / (2.0 * area * area) * (1.5 + 0.035 * len / d) * choke;
    // Abaixo de DP_REG a lei é linearizada: um gargalo aberto opera justamente em ΔP → 0. O erro
    // introduzido na pressão é da ordem de DP_REG.
    let a = 8.0 * MU * len / (std::f64::consts::PI * r.powi(4)) + (b * DP_REG).sqrt();
    (a, b, c_up)
}

/// Raiz de ΔP = a·V̇ + b·V̇|V̇|, na forma sem cancelamento para ΔP pequeno.
pub(crate) fn flow_root(dp: f64, a: f64, b: f64) -> f64 {
    2.0 * dp / (a + (a * a + 4.0 * b * dp.abs()).sqrt())
}

/// Abertura para o ambiente: (ΔP disponível, a, b, mol/m³ a montante).
fn opening_loss(env: &Env, q: &Local) -> Option<(f64, f64, f64, f64)> {
    let (v, amb) = (env.vessel, &env.ambient);
    let (d, len) = match env.closure {
        Closure::Closed | Closure::Stopper { .. } => return None,
        Closure::Open => (v.neck_diameter, 0.02),
        Closure::Tube { diameter, length } => (diameter, length),
    };
    let p = q.pressure(env.act, v);
    let (pu, tu) = if p > amb.p { (p, q.t) } else { (amb.p, amb.t) };
    let dp = p - amb.p;
    let (a, b, c_up) = gas_loss(dp, pu, tu, d, len);
    Some((dp, a, b, c_up))
}

/// Desequilíbrio (Pa) entre a pressão do frasco e a perda de carga da vazão `q.flow`.
///
/// Escrita como ΔP(Q), que é convexa, e não Q(ΔP): a raiz quadrada faz o Newton oscilar.
pub fn opening_imbalance(env: &Env, q: &Local) -> f64 {
    let Some((dp, a, b, c_up)) = opening_loss(env, q) else { return 0.0 };
    let vdot = q.flow / c_up;
    dp - (a * vdot + b * vdot * vdot.abs())
}

/// Vazão (mol/s) que a pressão atual sustenta: chute do Newton. Partir de zero num frasco que acabou
/// de ser aberto sob pressão levaria a primeira iteração a milhares de mol/s.
pub fn opening_flow(env: &Env, q: &Local) -> f64 {
    let Some((dp, a, b, c_up)) = opening_loss(env, q) else { return 0.0 };
    c_up * flow_root(dp, a, b)
}

/// Escala de vazão da troca bidirecional na abertura, mol/s.
pub fn breath(env: &Env) -> f64 {
    V_BREATH * env.closure.opening(env.vessel) * env.ambient.p / (R * env.ambient.t)
}

/// Correção de Stefan, ln[(1−y_parede)/(1−y)]/(y − y_parede): o vapor arrasta a mistura para a parede,
/// e quanto menos gás inerte houver, menor a resistência. O resíduo de inerte (1%) evita o infinito
/// do vapor puro, em que a troca passa a ser limitada pelo calor.
fn stefan(y: f64, y_wall: f64) -> f64 {
    let inert = |y: f64| if y < 1.0 { 1.0 - y + 0.01 } else { 0.01 * (100.0 * (1.0 - y)).max(-50.0).exp() };
    let (a, b) = (inert(y), inert(y_wall));
    let x = (b - a) / a;
    // ln(1+x)/x, contínua em x = 0; o divisor é o déficit de inerte junto à parede.
    (if x.abs() < 1e-6 { 1.0 - 0.5 * x } else { x.ln_1p() / x }) / a
}

/// Pressão parcial de equilíbrio de cada gás (Pa) e área das bolhas que nascem no líquido (m²).
/// Efervescência e ebulição são a mesma lei: quando a soma passa da pressão do frasco, nascem bolhas.
fn bubbles(env: &Env, q: &Local, p: f64) -> ([f64; 16], f64) {
    let act = env.act;
    let mut peq = [0.0f64; 16];
    let mut sum = 0.0;
    for (g, info) in act.gases.iter().enumerate() {
        let mut l = q.ln_eq(act, &info.row);
        if info.vapor {
            l += VM_WATER * (p - P0) / (R * q.t); // Poynting
        }
        let sign: f64 = info.row.lone.iter().map(|&(l, _)| q.sign(l)).product();
        peq[g] = sign * P0 * ex(l);
        sum += peq[g];
    }
    let v_liq = q.lnw.exp() / MW_WATER * VM_WATER;
    let sigma = (sum / p.max(1.0) - 1.0).max(0.0);
    let grow = sigma * sigma / ((sigma + 1e-3) * (sigma + SIGMA_HALF));
    (peq, v_liq * A_BUB * grow * (1.0 + 0.1 * sigma.min(1e3)))
}
fn wetness(w: f64) -> f64 {
    w / (w + 1e-5)
}
/// Condutância gás–líquido por área, com as resistências dos dois lados em série. `hy`: Henry.
fn film(rt: f64, hy: Option<f64>, kg: f64, kl: f64) -> f64 {
    1.0 / (rt / kg + hy.map_or(0.0, |h| 1.0 / (kl * h)))
}

/// Gás (mol/s) que sobe em bolhas nascidas no líquido.
pub(crate) fn bubbling(env: &Env, q: &Local) -> f64 {
    let act = env.act;
    let (rt, vg) = (R * q.t, q.gas_volume(env.vessel));
    let (peq, area) = bubbles(env, q, q.pressure(act, env.vessel));
    let sum: f64 = act.gases.iter().enumerate().map(|(g, info)| {
        let hy = info.molecular.map(|m| ex(q.gr[info.row.sp] - q.gr[m]) * 1e3 / P0);
        film(rt, hy, KG_BUB, KL_BUB) * (peq[g] - q.nl[info.lin] * rt / vg)
    }).sum();
    (area * wetness(q.lnw.exp()) * sum).max(0.0)
}

/// Fração do líquido inchado que é gás, para bolhas que sobem à velocidade superficial `j` (m/s):
/// relação de deslizamento (drift flux) para bolhas isoladas em água.
pub(crate) fn holdup(j: f64) -> f64 {
    let j = j.max(0.0);
    j / (1.2 * j + RISE)
}

/// Taxas (mol/s) das reações `on`.
pub fn rates(env: &Env, on: &[usize], q: &Local, out: &mut [f64]) {
    let act = env.act;
    let sp = &env.db.species;
    let t = q.t;
    let rt = R * t;
    let arr = |ea: f64| (-ea / R * (1.0 / t - 1.0 / T0)).exp();
    let w = q.lnw.exp();
    let v_liq = w / MW_WATER * VM_WATER;
    let vg = q.gas_volume(env.vessel);
    let p = q.pressure(act, env.vessel);
    let km = KM0 * (1.0 + KM_STIR * env.stir);

    let (peq, own) = bubbles(env, q, p);
    let a_bub = own + env.sparge;
    let wet = wetness(w);

    let flow = q.flow;
    // Entrada e saída simultâneas perto de fluxo nulo: sem isto a composição do doador salta quando
    // o sentido inverte e o Newton oscila entre os dois lados.
    let mix = (flow * flow + breath(env).powi(2)).sqrt();
    let (out_flow, in_flow) = (0.5 * (mix + flow), 0.5 * (mix - flow));
    let n_gas: f64 = act.gases.iter().map(|g| q.nl[g.lin]).sum();

    let ln_ah = q.ln_eq(act, &act.h_row);
    let ah = ex(ln_ah);
    let aoh = ex(q.ln_eq(act, &act.oh_row));

    // Metais em contato formam um só eletrodo, num único potencial misto.
    let mut bare = [0.0f64; 8];
    let mut full = [0.0f64; 8];
    let mut a_tot = 0.0;
    let mut i0_her = 0.0;
    for (m, info) in act.metals.iter().enumerate() {
        let el = sp[info.sp].electrode.as_ref().unwrap();
        full[m] = area(env, info.sp, q.nl[info.lin], D_DEPOSIT);
        let e = match info.film {
            Some((f, gamma)) if full[m] > 0.0 => exposed(q.nl[f] / (gamma * full[m])),
            _ => 1.0,
        };
        bare[m] = full[m] * e;
        a_tot += bare[m];
        i0_her += bare[m] * el.i0_her;
    }
    let f = FARADAY / rt;

    for (o, &k) in out.iter_mut().zip(on) {
        *o = match act.rxs[k].kind {
            Kind::Gas(g) => {
                let info = &act.gases[g];
                let pi = q.nl[info.lin] * rt / vg;
                // Henry da molécula dissolvida, mol/(m³·Pa)
                let hy = info.molecular.map(|m| ex(q.gr[info.row.sp] - q.gr[m]) * 1e3 / P0);
                let film = |kg: f64, kl: f64| film(rt, hy, kg, kl);
                let mut drive = peq[g] - pi;
                if env.vessel.film && info.vapor {
                    drive *= stefan(pi / p, peq[g] / p);
                }
                (env.vessel.surface * film(env.vessel.kg, km) + a_bub * film(KG_BUB, KL_BUB))
                    * wet
                    * drive
            }
            Kind::Vent(g) => {
                let n = q.nl[act.gases[g].lin];
                let y = env.air[g];
                let adv = out_flow * n / n_gas.max(1e-300) - in_flow * y;
                let neck = match env.closure {
                    Closure::Open => K_NECK * env.vessel.neck_area(),
                    _ => 0.0,
                };
                adv + neck * (n / vg - y * env.ambient.p / (R * env.ambient.t))
            }
            Kind::Dissolve(s) => {
                let info = &act.solids[s];
                let kin = sp[info.row.sp].kinetics.as_ref().unwrap();
                let n = q.nl[info.lin];
                let a = if sp[info.row.sp].phase == chem::Phase::Film {
                    // o filme tem a área do metal que cobre
                    let gamma = act.metals.iter().find_map(|m| m.film.filter(|x| x.0 == info.lin));
                    gamma.map_or(0.0, |x| n / x.1)
                } else {
                    area(env, info.row.sp, n, kin.d_fine)
                };
                let series = |chem: f64, c: f64| {
                    if chem > 0.0 { 1.0 / (1.0 / chem + 1.0 / (km * c * 1e3)) } else { 0.0 }
                };
                let kr = series(kin.k_acid * arr(kin.ea_acid) * ah.powf(kin.n_acid), ah)
                    + series(kin.k_base * arr(kin.ea_neutral) * aoh.powf(kin.n_base), aoh)
                    + kin.k_neutral * arr(kin.ea_neutral);
                // ln Ω: a "atividade de equilíbrio" do sólido
                let s_rel = ex((q.ln_eq(act, &info.row) / kin.sigma).min(100.0));
                let g = (1.0 - s_rel) / (1.0 + s_rel / S_CAP);
                let nuc = if env.nucleate[s] { A_NUC * v_liq * g.min(0.0) } else { 0.0 };
                kr * (a * g + nuc)
            }
            Kind::Couple(m) => {
                let info = &act.metals[m];
                let el = sp[info.sp].electrode.as_ref().unwrap();
                let z = el.z as f64;
                // φ = F(E − E°)/RT, com E° = [g(M^z+) − g(M)]/zF
                let phi = f * q.e - (q.gr[info.ion.sp] - q.gr[info.sp]) / z;
                let a_ion = ex(q.ln_eq(act, &info.ion));
                let k = el.i0_metal / (z * FARADAY);
                let (anodic, cathodic) = (k * ex(el.beta * phi), k * a_ion * ex((el.beta - z) * phi));
                // O íon chega ao metal em todas as suas formas dissolvidas.
                let supply = km * 1e3 * (env.dissolved[m] + a_ion) + 1e-300;
                let net = (anodic - cathodic) / (1.0 + cathodic / supply);
                // Sobre outro metal só há deposição, e só quando ela é favorável.
                bare[m] * net + (a_tot - bare[m]).max(0.0) * net.min(0.0)
            }
            Kind::Her => {
                // 2H⁺ + 2e⁻ ⇌ H2(aq), com g(H⁺) = 0. `back` é por unidade de atividade de H2.
                let h2 = q.sign(act.h2) * ex(q.ln_a_lone(act, act.h2));
                let k = i0_her / (2.0 * FARADAY);
                let fwd = k * ex(-0.5 * f * q.e);
                let back = k * ex(q.gr[act.lin[act.h2]] + 1.5 * f * q.e - 2.0 * ln_ah);
                let transport = km * 1e3 * a_tot + 1e-300;
                let branch = |c: f64, lim: f64| {
                    c * (fwd - back * h2) / (1.0 + c * fwd / lim + c * back / transport)
                };
                branch(ah, 0.5 * ah * transport)
                    + branch(KAPPA_W, I_LIM_W * a_tot / (2.0 * FARADAY) + 1e-300)
            }
            Kind::Orr => {
                let gw = q.gr[act.masters[0]];
                let go = q.gr[act.lin[act.o2]];
                let ln_k = go - 2.0 * gw; // O2 + 4H⁺ + 4e⁻ ⇌ 2H2O
                let o2 = q.sign(act.o2) * ex(q.ln_a_lone(act, act.o2));
                let k = I0_ORR * a_tot / (4.0 * FARADAY);
                let act_e = -0.5 * (f * q.e - 0.25 * (ln_k + 4.0 * ln_ah));
                let fwd = k * ex(act_e); // por unidade de atividade de O2
                let back = k * ex(act_e + 4.0 * f * q.e - ln_k - 4.0 * ln_ah + 2.0 * q.lna[0]);
                let transport = km * 1e3 * a_tot + 1e-300;
                (fwd * o2 - back)
                    / (1.0 + fwd / transport + back / (I_LIM_W * a_tot / (4.0 * FARADAY) + 1e-300))
            }
            Kind::FilmGrowth(m) => {
                let info = &act.metals[m];
                let (fl, _) = info.film.unwrap();
                let fsp = act.lin[fl];
                let o = sp[fsp].comp[chem::El::O as usize] as f64;
                let x = 2.0 * o * (f * q.e - ln_ah)
                    - (q.gr[fsp] - o * (q.gr[act.masters[0]] + q.lna[0]));
                let drive = if x > 0.0 { 1.0 - ex(-x) } else { 0.0 };
                K_REP * bare[m] * drive
            }
        };
    }
}
