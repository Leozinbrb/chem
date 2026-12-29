//! Ponte entre a rede do kernel e a tela: comandos de texto entram, JSON sai.
//!
//! A tela nunca calcula química. Ela manda comandos (`Lab::command`), pede para o tempo passar
//! (`Lab::advance`) e desenha o que `Lab::snapshot` descreve.

pub mod color;
mod wasm;

use chem::{Confidence, Database, Phase, ELEMENTS, MW_WATER, T0, VM_WATER};
use color::Indicator;
use kernel::*;
use std::fmt::Write;
use std::sync::Arc;

/// Solução de prateleira: chave, nome, solutos por mol de soluto, maior concentração oferecida (mol/kg).
const SOLUTIONS: [(&str, &str, &[(&str, f64)], f64); 15] = [
    ("agua", "Água destilada", &[], 0.0),
    ("hcl", "Ácido clorídrico", &[("H+", 1.0), ("Cl-", 1.0)], 2.0),
    ("naoh", "Hidróxido de sódio", &[("Na+", 1.0), ("OH-", 1.0)], 2.0),
    ("hoac", "Ácido acético", &[("HOAc", 1.0)], 1.0),
    ("nh3", "Amônia", &[("NH3(aq)", 1.0)], 2.0),
    ("naoac", "Acetato de sódio", &[("Na+", 1.0), ("OAc-", 1.0)], 1.0),
    ("nacl", "Cloreto de sódio", &[("Na+", 1.0), ("Cl-", 1.0)], 1.0),
    ("na2co3", "Carbonato de sódio", &[("Na+", 2.0), ("CO3-2", 1.0)], 0.5),
    ("nahco3", "Bicarbonato de sódio", &[("Na+", 1.0), ("HCO3-", 1.0)], 0.5),
    ("nh4cl", "Cloreto de amônio", &[("NH4+", 1.0), ("Cl-", 1.0)], 1.0),
    ("cacl2", "Cloreto de cálcio", &[("Ca2+", 1.0), ("Cl-", 2.0)], 0.5),
    ("caoh2", "Água de cal", &[("Ca2+", 1.0), ("OH-", 2.0)], 0.02),
    ("cucl2", "Cloreto de cobre(II)", &[("Cu2+", 1.0), ("Cl-", 2.0)], 0.5),
    ("zncl2", "Cloreto de zinco", &[("Zn2+", 1.0), ("Cl-", 2.0)], 0.5),
    ("alcl3", "Cloreto de alumínio", &[("Al3+", 1.0), ("Cl-", 3.0)], 0.3),
];

const SOLIDS: [(&str, &str); 22] = [
    ("Zn", "Zinco"),
    ("Cu", "Cobre"),
    ("Al", "Alumínio"),
    ("Ca", "Cálcio"),
    ("Na", "Sódio"),
    ("NaHCO3", "Bicarbonato de sódio"),
    ("CaCO3", "Carbonato de cálcio"),
    ("Na2CO3", "Carbonato de sódio"),
    ("NaCl", "Cloreto de sódio"),
    ("NaOH", "Hidróxido de sódio"),
    ("NH4Cl", "Cloreto de amônio"),
    ("CaCl2", "Cloreto de cálcio"),
    ("CaO", "Óxido de cálcio"),
    ("Ca(OH)2", "Hidróxido de cálcio"),
    ("CuCl2", "Cloreto de cobre(II)"),
    ("CuO", "Óxido de cobre(II)"),
    ("Cu(OH)2", "Hidróxido de cobre(II)"),
    ("ZnO", "Óxido de zinco"),
    ("ZnCO3", "Carbonato de zinco"),
    ("ZnCl2", "Cloreto de zinco"),
    ("Al(OH)3", "Hidróxido de alumínio"),
    ("AlCl3", "Cloreto de alumínio"),
];

/// Do fundo do frasco até o fundo do condensador montado nele, m.
const JOINT: f64 = 0.13;
/// Tubo flexível de laboratório: diâmetro interno e comprimento, m.
const HOSE: (f64, f64) = (6e-3, 0.4);
/// Água da torneira no condensador, K.
const T_TAP: f64 = 288.15;

struct Item {
    kind: &'static str,
    glass: &'static str,
    indicator: Indicator,
    /// Frasco sob este condensador.
    on: Option<NodeId>,
    gone: bool,
    /// Incidentes já avisados à tela.
    seen: usize,
}

#[derive(Clone, Copy, PartialEq)]
enum PipeKind {
    /// De tampa a tampa.
    Gas,
    /// Sai pela tampa e mergulha no destino.
    Bubbler,
    /// Mergulhado nos dois.
    Siphon,
    /// Condensador sobre o frasco: sobe vapor, desce líquido.
    Reflux,
}

struct Pipe {
    kind: PipeKind,
    from: NodeId,
    to: NodeId,
    edge: EdgeId,
    valve: f64,
    check: bool,
    /// A sucção por este tubo já foi avisada.
    seen: bool,
}

pub struct Lab {
    db: Arc<Database>,
    net: Network,
    items: Vec<Item>,
    pipes: Vec<Pipe>,
    /// Recipiente cuja composição completa vai no retrato.
    focus: Option<NodeId>,
    sucked: usize,
}

type Reply = Result<Option<usize>, String>;

fn explain(e: &SimError) -> String {
    match e {
        SimError::UnknownSpecies(s) => format!("substância desconhecida: {s}"),
        SimError::InvalidInput(s) => format!("valor inválido: {s}"),
        SimError::NotNeutral { .. } => "a mistura ficou com carga elétrica".into(),
        SimError::NoWater => "sem água líquida: o modelo só simula soluções".into(),
        SimError::TooConcentrated => "solução concentrada demais para o modelo; acrescente água".into(),
        SimError::Overfilled => "não cabe: o recipiente está tampado e cheio".into(),
        SimError::Broken => "o recipiente está quebrado".into(),
        SimError::StepUnderflow { .. } => "o cálculo não avançou neste estado; mude algo na montagem".into(),
        SimError::Speciation => "não foi possível calcular o equilíbrio desta mistura".into(),
    }
}
fn say<T>(r: Result<T, SimError>) -> Result<T, String> {
    r.map_err(|e| explain(&e))
}

/// Número em JSON: o que não é finito vira `null`.
fn num(x: f64) -> String {
    if x.is_finite() { format!("{x:.6e}") } else { "null".into() }
}
fn opt(x: Option<f64>) -> String {
    x.map_or("null".into(), num)
}
fn text(s: &str) -> String {
    format!("\"{}\"", s.replace('\\', "\\\\").replace('"', "\\\""))
}

impl Lab {
    pub fn new(seed: u64) -> Lab {
        let mut net = Network::new();
        net.seed = seed;
        Lab { db: Arc::new(Database::new()), net, items: vec![], pipes: vec![], focus: None, sucked: 0 }
    }
    pub fn network(&self) -> &Network {
        &self.net
    }

    /// Prateleira, em JSON.
    pub fn catalog(&self) -> String {
        let elements = |names: &[&str]| -> String {
            let mut has = [false; chem::N_EL];
            for n in names {
                self.db.get(n).comp.iter().enumerate().for_each(|(k, &x)| has[k] |= x > 0);
            }
            let l: Vec<String> = ELEMENTS.iter().filter(|e| has[e.0 as usize]).map(|e| text(e.1)).collect();
            format!("[{}]", l.join(","))
        };
        let solutions: Vec<String> = SOLUTIONS
            .iter()
            .map(|(k, name, s, max)| {
                // A água está em todas; só conta na água pura, senão H e O não filtrariam nada.
                let names: Vec<&str> = if s.is_empty() { vec!["H2O"] } else { s.iter().map(|x| x.0).collect() };
                format!("{{\"key\":{},\"name\":{},\"max\":{},\"el\":{}}}", text(k), text(name), num(*max), elements(&names))
            })
            .collect();
        let solids: Vec<String> = SOLIDS
            .iter()
            .map(|(k, name)| {
                let s = self.db.get(k);
                let [r, g, b] = color::solid(k);
                // De onde vem a velocidade de reação: a tela mostra a incerteza.
                let conf = match s.electrode.as_ref().map(|e| e.confidence).or(s.kinetics.as_ref().map(|k| k.confidence)) {
                    Some(Confidence::Measured) => "medida",
                    Some(Confidence::Correlated) => "correlacionada",
                    _ => "estimada",
                };
                format!(
                    "{{\"key\":{},\"name\":{},\"mw\":{},\"metal\":{},\"conf\":\"{conf}\",\"rgb\":[{r},{g},{b}],\"el\":{}}}",
                    text(k), text(name), num(s.molar_mass() * 1e3), s.electrode.is_some(), elements(&[*k])
                )
            })
            .collect();
        format!("{{\"solutions\":[{}],\"solids\":[{}]}}", solutions.join(","), solids.join(","))
    }

    // ---------- comandos ----------

    /// Executa um comando: palavras separadas por espaço. Em caso de erro nada muda, e a mensagem é para o
    /// usuário.
    ///
    /// ```text
    /// add bequer|erlenmeyer|balao boro|cal|quartzo <altura m> [inquebravel]
    /// condenser <frasco>    remove <id>    lift <id> <altura m>    focus <id|->
    /// solution <id> <chave> <mL> <mol/kg> <°C>
    /// solid <id> <chave> <g> <diâmetro mm> <fração da área coberta por cobre>
    /// pour <de> <para> <mL>    indicator <id> <nome>
    /// heat <id> <W>    stir <id> <0-1>    close <id> open|stopper|clamp    cool <id> <g/s>
    /// tube gas|bubbler|siphon <de> <para> <retenção 0|1>
    /// valve <tubo> <0-1>    prime <tubo>    unplug <tubo>
    /// ```
    pub fn command(&mut self, line: &str) -> Reply {
        let w: Vec<&str> = line.split_whitespace().collect();
        let arg = |k: usize| w.get(k).copied().ok_or_else(|| format!("comando incompleto: {line}"));
        let val = |k: usize| -> Result<f64, String> {
            arg(k)?.parse().ok().filter(|x: &f64| x.is_finite()).ok_or_else(|| format!("número inválido: {}", w[k]))
        };
        match arg(0)? {
            "add" => {
                let (kind, v) = match arg(1)? {
                    "bequer" => ("bequer", Vessel::beaker_250()),
                    "erlenmeyer" => ("erlenmeyer", Vessel::erlenmeyer_250()),
                    "balao" => ("balao", Vessel::round_flask_250()),
                    k => return Err(format!("vidraria desconhecida: {k}")),
                };
                let (glass, g) = match arg(2)? {
                    "boro" => ("boro", Glass::BOROSILICATE),
                    "cal" => ("cal", Glass::SODA_LIME),
                    "quartzo" => ("quartzo", Glass::QUARTZ),
                    k => return Err(format!("vidro desconhecido: {k}")),
                };
                let z = Self::height(val(3)?)?;
                let mut v = v.made_of(g);
                if w.get(4) == Some(&"inquebravel") {
                    v = v.unbreakable();
                }
                let c = Container::new(self.db.clone(), v, Ambient::default(), Closure::Open);
                Ok(Some(self.put(c, z, kind, glass, None)))
            }
            "condenser" => self.mount_condenser(self.item(arg(1)?)?),
            "remove" => self.take_away(self.item(arg(1)?)?),
            "lift" => self.lift(self.item(arg(1)?)?, Self::height(val(2)?)?),
            "focus" => {
                self.focus = if arg(1)? == "-" { None } else { Some(self.item(arg(1)?)?) };
                Ok(None)
            }
            "solution" => {
                let (i, key, ml, m, t) = (self.item(arg(1)?)?, arg(2)?, val(3)?, val(4)?, val(5)?);
                self.mouth(i)?;
                let &(_, _, solutes, max) = SOLUTIONS.iter().find(|s| s.0 == key).ok_or("reagente desconhecido")?;
                if !(ml > 0.0 && ml <= 1000.0) {
                    return Err("o volume vai de 0 a 1000 mL".into());
                }
                if !(0.0..=max).contains(&m) {
                    return Err(format!("a concentração vai de 0 a {max} mol/kg"));
                }
                if !(0.0..=100.0).contains(&t) {
                    return Err("a temperatura vai de 0 a 100 °C".into());
                }
                let list: Vec<(&str, f64)> = solutes.iter().map(|&(s, k)| (s, k * m)).filter(|x| x.1 > 0.0).collect();
                say(self.net.node_mut(i).add_solution(ml * 1e-6 * MW_WATER / VM_WATER, &list, t + 273.15))?;
                Ok(None)
            }
            "solid" => {
                let (i, key, g, mm, cu) = (self.item(arg(1)?)?, arg(2)?, val(3)?, val(4)?, val(5)?);
                self.mouth(i)?;
                let &(name, _) = SOLIDS.iter().find(|s| s.0 == key).ok_or("reagente desconhecido")?;
                if !(g > 0.0 && g <= 100.0) {
                    return Err("a massa vai de 0 a 100 g".into());
                }
                if !(0.001..=20.0).contains(&mm) {
                    return Err("o tamanho do grão vai de 0,001 a 20 mm".into());
                }
                if !(0.0..=0.5).contains(&cu) {
                    return Err("a impureza cobre até 50% da área".into());
                }
                let mol = g * 1e-3 / self.db.get(name).molar_mass();
                let c = self.net.node_mut(i);
                let area = say(c.add_solid(name, mol, mm * 1e-3, T0))?;
                if cu > 0.0 && name != "Cu" {
                    say(c.add_solid_area("Cu", 0.01 * mol, cu * area, T0))?;
                }
                Ok(None)
            }
            "pour" => {
                let (a, b, ml) = (self.item(arg(1)?)?, self.item(arg(2)?)?, val(3)?);
                self.mouth(a)?;
                self.mouth(b)?;
                say(self.net.pour(a, b, ml * 1e-6))?;
                if self.items[b].indicator == Indicator::None {
                    self.items[b].indicator = self.items[a].indicator;
                }
                Ok(None)
            }
            "indicator" => {
                let i = self.item(arg(1)?)?;
                self.items[i].indicator = Indicator::parse(arg(2)?).ok_or("indicador desconhecido")?;
                Ok(None)
            }
            "heat" => {
                let (i, p) = (self.flask(arg(1)?)?, val(2)?);
                self.net.node_mut(i).set_heater(p.clamp(0.0, 800.0));
                Ok(None)
            }
            "stir" => {
                let (i, s) = (self.flask(arg(1)?)?, val(2)?);
                self.net.node_mut(i).set_stir(s);
                Ok(None)
            }
            "cool" => {
                let (i, f) = (self.item(arg(1)?)?, val(2)?);
                if self.items[i].kind != "condensador" {
                    return Err("só o condensador tem camisa de água".into());
                }
                self.whole(i)?;
                self.net.node_mut(i).set_coolant((f > 0.0).then_some(Coolant { flow: f.min(50.0) * 1e-3, t_in: T_TAP }));
                Ok(None)
            }
            "close" => {
                let i = self.flask(arg(1)?)?;
                self.free_mouth(i)?;
                let c = match arg(2)? {
                    "open" => Closure::Open,
                    "stopper" => Closure::STOPPER,
                    "clamp" => Closure::Closed,
                    k => return Err(format!("tampa desconhecida: {k}")),
                };
                self.net.node_mut(i).set_closure(c);
                Ok(None)
            }
            "tube" => self.plug(arg(1)?, self.flask(arg(2)?)?, self.flask(arg(3)?)?, w.get(4) == Some(&"1")),
            "valve" => {
                let (k, x) = (self.pipe(arg(1)?)?, val(2)?.clamp(0.0, 1.0));
                if self.pipes[k].kind == PipeKind::Reflux {
                    return Err("a junta do condensador não tem torneira".into());
                }
                say(self.net.set_valve(self.pipes[k].edge, x))?;
                self.pipes[k].valve = x;
                Ok(None)
            }
            "prime" => {
                let k = self.pipe(arg(1)?)?;
                if self.pipes[k].kind != PipeKind::Siphon {
                    return Err("só o sifão precisa ser enchido".into());
                }
                say(self.net.prime(self.pipes[k].edge))?;
                Ok(None)
            }
            "unplug" => {
                let k = self.pipe(arg(1)?)?;
                if self.pipes[k].kind == PipeKind::Reflux {
                    return Err("para desmontar, retire o condensador".into());
                }
                say(self.net.disconnect(self.pipes[k].edge))?;
                Ok(None)
            }
            k => Err(format!("comando desconhecido: {k}")),
        }
    }

    fn put(&mut self, c: Container, z: f64, kind: &'static str, glass: &'static str, on: Option<NodeId>) -> NodeId {
        self.items.push(Item { kind, glass, indicator: Indicator::None, on, gone: false, seen: 0 });
        self.net.add(c, z)
    }

    fn mount_condenser(&mut self, f: NodeId) -> Reply {
        if !matches!(self.items[f].kind, "balao" | "erlenmeyer") {
            return Err("o condensador encaixa num balão ou num Erlenmeyer".into());
        }
        self.free_mouth(f)?;
        self.whole(f)?;
        if self.pipes.iter().any(|p| (p.from == f || p.to == f) && self.net.is_connected(p.edge)) {
            return Err("solte antes os tubos que entram pela boca desse frasco".into());
        }
        let top = Closure::Tube { diameter: 0.010, length: 0.05 };
        let mut c = Container::condenser(self.db.clone(), Ambient::default(), top);
        c.set_coolant(Some(Coolant { flow: 5e-3, t_in: T_TAP }));
        let id = self.put(c, self.net.elevation(f) + JOINT, "condensador", "boro", Some(f));
        let (up, _) = say(self.net.reflux(f, id, 0.015))?;
        self.net.node_mut(f).set_closure(Closure::Closed);
        self.pipes.push(Pipe { kind: PipeKind::Reflux, from: f, to: id, edge: up, valve: 1.0, check: false, seen: false });
        Ok(Some(id))
    }

    fn take_away(&mut self, i: NodeId) -> Reply {
        // Sem o frasco, o condensador não tem onde ficar.
        for k in [self.above(i), Some(i)].into_iter().flatten() {
            if let Some(f) = self.under(k) {
                self.net.node_mut(f).set_closure(Closure::Open);
            }
            say(self.net.remove(k))?;
            self.items[k].gone = true;
        }
        self.focus = self.focus.filter(|&f| !self.items[f].gone);
        Ok(None)
    }

    fn lift(&mut self, i: NodeId, z: f64) -> Reply {
        if self.under(i).is_some() {
            return Err("o condensador acompanha o frasco: mova o frasco".into());
        }
        let up = z > self.net.elevation(i);
        say(match self.above(i) {
            // Um de cada vez, na ordem que mantém o condensador acima.
            Some(c) if up => self.net.set_elevation(c, z + JOINT).and_then(|_| self.net.set_elevation(i, z)),
            Some(c) => self.net.set_elevation(i, z).and_then(|_| self.net.set_elevation(c, z + JOINT)),
            None => self.net.set_elevation(i, z),
        })?;
        Ok(None)
    }

    fn plug(&mut self, kind: &str, a: NodeId, b: NodeId, check: bool) -> Reply {
        if a == b {
            return Err("escolha dois recipientes diferentes".into());
        }
        self.free_mouth(a)?;
        self.free_mouth(b)?;
        if self.pipes.iter().any(|p| self.net.is_connected(p.edge) && [[a, b], [b, a]].contains(&[p.from, p.to])) {
            return Err("esses dois já estão ligados".into());
        }
        let mut t = Tube::new(a, b, HOSE.0, HOSE.1);
        // O tubo de gás atravessa uma rolha; sem ela, o gás sairia pela boca.
        let (kind, corked): (PipeKind, &[NodeId]) = match kind {
            "gas" => (PipeKind::Gas, &[a, b]),
            "bubbler" => {
                t = t.dip_to(0.010);
                (PipeKind::Bubbler, &[a])
            }
            "siphon" => {
                t = t.dip_from(0.005).dip_to(0.005);
                (PipeKind::Siphon, &[])
            }
            k => return Err(format!("tubo desconhecido: {k}")),
        };
        t.check = check && kind != PipeKind::Siphon;
        let edge = say(self.net.connect(t))?;
        for &i in corked {
            if self.net.node(i).closure() == Closure::Open {
                self.net.node_mut(i).set_closure(Closure::STOPPER);
            }
        }
        self.pipes.push(Pipe { kind, from: a, to: b, edge, valve: 1.0, check: t.check, seen: false });
        Ok(Some(self.pipes.len() - 1))
    }

    // ---------- o que vale em cada comando ----------

    fn height(z: f64) -> Result<f64, String> {
        if (0.0..=0.5).contains(&z) { Ok(z) } else { Err("a altura vai de 0 a 50 cm".into()) }
    }
    fn item(&self, w: &str) -> Result<NodeId, String> {
        let i = w.parse().map_err(|_| format!("número inválido: {w}"))?;
        if self.items.get::<usize>(i).is_some_and(|x| !x.gone) { Ok(i) } else { Err("esse recipiente não está na bancada".into()) }
    }
    fn pipe(&self, w: &str) -> Result<usize, String> {
        let k = w.parse().map_err(|_| format!("número inválido: {w}"))?;
        let there = self.pipes.get::<usize>(k).is_some_and(|p| self.net.is_connected(p.edge));
        if there { Ok(k) } else { Err("esse tubo não está ligado".into()) }
    }
    fn whole(&self, i: NodeId) -> Result<(), String> {
        if self.net.node(i).is_broken() { Err(explain(&SimError::Broken)) } else { Ok(()) }
    }
    /// Recipiente inteiro que não é condensador.
    fn flask(&self, w: &str) -> Result<NodeId, String> {
        let i = self.item(w)?;
        if self.items[i].kind == "condensador" {
            return Err("use o frasco, e não o condensador".into());
        }
        self.whole(i).map(|_| i)
    }
    /// Condensador montado sobre `i`.
    fn above(&self, i: NodeId) -> Option<NodeId> {
        self.pipes.iter().find(|p| p.kind == PipeKind::Reflux && p.from == i && self.net.is_connected(p.edge)).map(|p| p.to)
    }
    /// Frasco em que o condensador `i` está encaixado.
    fn under(&self, i: NodeId) -> Option<NodeId> {
        self.items[i].on.filter(|&f| self.above(f) == Some(i))
    }
    fn free_mouth(&self, i: NodeId) -> Result<(), String> {
        if self.above(i).is_some() { Err("a boca está ocupada pelo condensador".into()) } else { Ok(()) }
    }
    /// Reagente entra pela boca: é preciso destampar antes.
    fn mouth(&self, i: NodeId) -> Result<(), String> {
        if self.items[i].kind == "condensador" {
            return Err("use o frasco, e não o condensador".into());
        }
        self.whole(i)?;
        self.free_mouth(i)?;
        if self.net.node(i).closure().sealed() { Err("destampe o recipiente antes".into()) } else { Ok(()) }
    }

    // ---------- tempo ----------

    /// Avança `dt` segundos. Recipiente vazio ou fora do modelo fica parado, com o motivo no retrato.
    pub fn advance(&mut self, dt: f64) {
        let _ = self.net.advance(dt);
    }

    // ---------- leitura ----------

    /// O que a tela desenha, em JSON. Cada acontecimento é avisado uma única vez.
    pub fn snapshot(&mut self) -> String {
        let mut items: Vec<String> = vec![];
        for i in (0..self.items.len()).filter(|&i| !self.items[i].gone) {
            items.push(self.describe(i));
        }
        let mut pipes: Vec<String> = vec![];
        for (k, p) in self.pipes.iter().enumerate().filter(|x| self.net.is_connected(x.1.edge)) {
            let kind = match p.kind {
                PipeKind::Gas => "gas",
                PipeKind::Bubbler => "bubbler",
                PipeKind::Siphon => "siphon",
                PipeKind::Reflux => "reflux",
            };
            let (what, rate) = match self.net.flowing(p.edge) {
                Flowing::Nothing => ("nada", 0.0),
                Flowing::Gas(q) => ("gas", q),
                Flowing::Liquid(q) => ("liquido", q),
            };
            pipes.push(format!(
                "{{\"id\":{k},\"kind\":\"{kind}\",\"from\":{},\"to\":{},\"valve\":{},\"check\":{},\"what\":\"{what}\",\"rate\":{}}}",
                p.from, p.to, num(p.valve), p.check, num(rate)
            ));
        }
        let news = self.news();
        format!(
            "{{\"t\":{},\"items\":[{}],\"pipes\":[{}],\"events\":[{}],\"focus\":{}}}",
            num(self.net.time()), items.join(","), pipes.join(","), news.join(","),
            self.focus.map_or("null".into(), |i| self.contents(i))
        )
    }

    fn describe(&self, i: NodeId) -> String {
        let (it, c) = (&self.items[i], self.net.node(i));
        let s = c.snapshot();
        let status = c.status().err();
        let (state, why) = match (&status, self.net.fault(i)) {
            (Some(SimError::Broken), _) => ("quebrado", String::new()),
            (Some(e @ SimError::NoWater), _) => (if self.solids(i).next().is_none() { "vazio" } else { "seco" }, explain(e)),
            (Some(e), _) => ("parado", explain(e)),
            (None, Some(e @ (SimError::NoWater | SimError::TooConcentrated))) => {
                ("parado", format!("parado por causa de um recipiente ligado a ele: {}", explain(e)))
            }
            (None, Some(e)) => ("parado", explain(e)),
            (None, None) => ("ok", String::new()),
        };
        let lid = match c.closure() {
            Closure::Open => "open",
            Closure::Tube { .. } => "tube",
            Closure::Stopper { .. } => "stopper",
            Closure::Closed => "clamp",
        };
        let kg = c.moles("H2O") * MW_WATER;
        let ph = s.ph.filter(|_| status.is_none());
        let [r, g, b] = color::transmission(kg, |n| c.moles(n), ph, it.indicator);
        let mut o = format!(
            "{{\"id\":{i},\"kind\":\"{}\",\"glass\":\"{}\",\"z\":{},\"on\":{},\"state\":\"{state}\",\"why\":{},\"lid\":\"{lid}\"",
            it.kind, it.glass, num(self.net.elevation(i)), self.under(i).map_or("null".into(), |f| f.to_string()), text(&why)
        );
        let _ = write!(
            o, ",\"T\":{},\"Tw\":{},\"P\":{},\"pH\":{},\"E\":{},\"trust\":{}",
            num(s.temperature - 273.15), num(s.wall_temperature - 273.15), num(s.pressure / 1e5), opt(ph),
            opt(s.potential.filter(|_| status.is_none())), c.activity_model_valid()
        );
        let _ = write!(
            o, ",\"mL\":{},\"cap\":{},\"rgb\":[{},{},{}],\"dye\":\"{}\"",
            num(c.liquid() * 1e6), num(c.vessel.volume * 1e6), num(r), num(g), num(b), it.indicator.key()
        );
        let _ = write!(
            o, ",\"heat\":{},\"stir\":{},\"cool\":{},\"bubbles\":{},\"load\":{},\"spill\":{}",
            num(c.heater()), num(c.stir()), num(c.coolant().map_or(0.0, |x| x.flow * 1e3)), num(c.bubble_flow() * 1e6),
            num(c.mechanical_load()), num(c.spilled("H2O") * VM_WATER * 1e6)
        );
        let solids: Vec<String> = self
            .solids(i)
            .map(|k| {
                let s = &self.db.species[k];
                let [r, g, b] = color::solid(s.name);
                format!(
                    "{{\"n\":{},\"mL\":{},\"mm\":{},\"metal\":{},\"rgb\":[{r},{g},{b}]}}",
                    text(s.name), num(c.amount(k) * s.vm * 1e6), num(c.grain(k) * 1e3), s.electrode.is_some()
                )
            })
            .collect();
        let _ = write!(o, ",\"solids\":[{}]}}", solids.join(","));
        o
    }

    /// Sólidos em quantidade visível (o filme de passivação não entra).
    fn solids(&self, i: NodeId) -> impl Iterator<Item = usize> + '_ {
        let c = self.net.node(i);
        (0..self.db.species.len()).filter(move |&k| self.db.species[k].phase == Phase::Solid && c.amount(k) > 1e-9)
    }

    /// Composição: `[fase, nome, valor]`, do que há mais para o que há menos. O valor é mol/kg em solução (0),
    /// fração no gás (1) e gramas no sólido (2).
    fn contents(&self, i: NodeId) -> String {
        let c = self.net.node(i);
        let kg = c.moles("H2O") * MW_WATER;
        let of = |p: Phase| self.db.species.iter().enumerate().filter(move |x| x.1.phase == p);
        let gas: f64 = of(Phase::Gas).map(|x| c.amount(x.0)).sum();
        let mut rows: Vec<(u8, f64, &str)> = vec![];
        for (k, s) in self.db.species.iter().enumerate() {
            let n = c.amount(k);
            let (rank, x, floor) = match s.phase {
                Phase::Aqueous if kg > 0.0 => (0, n / kg, 1e-9),
                Phase::Gas if gas > 0.0 => (1, n / gas, 1e-6),
                Phase::Solid => (2, n * s.molar_mass() * 1e3, 1e-7),
                _ => continue,
            };
            if x > floor {
                rows.push((rank, x, s.name));
            }
        }
        rows.sort_by(|a, b| a.0.cmp(&b.0).then(b.1.total_cmp(&a.1)));
        let rows: Vec<String> = rows.iter().map(|(p, x, n)| format!("[{p},{},{}]", text(n), num(*x))).collect();
        format!("{{\"id\":{i},\"rows\":[{}]}}", rows.join(","))
    }

    /// Acontecimentos ainda não avisados.
    fn news(&mut self) -> Vec<String> {
        let mut out: Vec<(f64, String)> = vec![];
        let mut tell = |t: f64, id: NodeId, kind: &str, value: f64| {
            out.push((t, format!("{{\"t\":{},\"id\":{id},\"kind\":\"{kind}\",\"value\":{}}}", num(t), num(value))));
        };
        for (i, it) in self.items.iter_mut().enumerate() {
            let list = self.net.node(i).incidents();
            for x in &list[it.seen..] {
                let (kind, value) = match x.what {
                    Failure::StopperPopped { gauge } => ("rolha", gauge / 1e5),
                    Failure::Broke { cause: Cause::Overpressure, gauge, .. } => ("pressao", gauge / 1e5),
                    Failure::Broke { cause: Cause::Implosion, gauge, .. } => ("implosao", gauge / 1e5),
                    Failure::Broke { cause: Cause::Thermal, .. } => ("termico", 0.0),
                    Failure::Overflow { volume } => ("transbordo", volume * 1e6),
                };
                tell(x.time, i, kind, value);
            }
            it.seen = list.len();
        }
        for e in &self.net.events()[self.sucked..] {
            // No sifão levar líquido é o normal; nos outros tubos é surpresa, e avisar uma vez basta.
            let odd = self.pipes.iter_mut().find(|p| p.edge == e.edge && p.kind != PipeKind::Siphon);
            if odd.is_some_and(|p| !std::mem::replace(&mut p.seen, true)) {
                tell(e.time, e.to, "succao", e.wall_excess);
            }
        }
        self.sucked = self.net.events().len();
        out.sort_by(|a, b| a.0.total_cmp(&b.0));
        out.into_iter().map(|x| x.1).collect()
    }
}
