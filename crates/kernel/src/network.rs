//! Rede de vidrarias: recipientes são nós, tubos e retornos de condensado são arestas.

use crate::container::{Container, SimError};
use crate::flow::{group_step, level_of, Link, Mode};
use crate::ledger::{to_mol, Quanta};
use crate::mechanics::Incident;
use crate::vessel::Closure;
use chem::{N_EL, N_TAG};
use solver::StepController;

pub type NodeId = usize;
pub type EdgeId = usize;

/// Tubo entre dois recipientes. Uma ponta abaixo do nível do líquido está mergulhada.
#[derive(Clone, Copy, Debug)]
pub struct Tube {
    pub from: NodeId,
    pub to: NodeId,
    /// Altura de cada ponta acima do fundo do recipiente, m. `None` = na tampa, sempre no gás.
    pub from_height: Option<f64>,
    pub to_height: Option<f64>,
    pub diameter: f64,
    pub length: f64,
    /// Cota mais alta do tubo, m. `None` = 2 cm acima da tampa mais alta.
    pub crest: Option<f64>,
    /// Válvula de retenção: nada passa de `to` para `from`.
    pub check: bool,
}

impl Tube {
    pub fn new(from: NodeId, to: NodeId, diameter: f64, length: f64) -> Tube {
        Tube { from, to, from_height: None, to_height: None, diameter, length, crest: None, check: false }
    }
    /// Mergulha a ponta de chegada até `height` do fundo.
    pub fn dip_to(mut self, height: f64) -> Tube {
        self.to_height = Some(height);
        self
    }
    /// Mergulha a ponta de partida até `height` do fundo.
    pub fn dip_from(mut self, height: f64) -> Tube {
        self.from_height = Some(height);
        self
    }
    pub fn check_valve(mut self) -> Tube {
        self.check = true;
        self
    }
}

/// O que passa por um tubo agora.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Flowing {
    Nothing,
    /// mol/s, positivo de `from` para `to`.
    Gas(f64),
    /// m³/s, positivo de `from` para `to`.
    Liquid(f64),
}

/// Líquido entrou por um tubo que levava gás.
#[derive(Clone, Copy, Debug)]
pub struct SuckBack {
    pub time: f64,
    pub edge: EdgeId,
    pub from: NodeId,
    pub to: NodeId,
    /// Parede do recipiente que recebe menos o líquido que chega, K.
    pub wall_excess: f64,
    /// Tração na parede molhada de repente por ele, Pa. Se passar da resistência, o recipiente quebra.
    pub thermal_stress: f64,
}

struct Edge {
    nodes: [NodeId; 2],
    link: Link,
    /// Diâmetro com a válvula toda aberta.
    diameter: f64,
    opening: f64,
    /// Tubo por onde o vapor sobe contra este retorno.
    counter: Option<EdgeId>,
    /// Cota mais alta pedida pelo usuário; `None` acompanha as tampas.
    crest: Option<f64>,
}

struct Node {
    c: Container,
    /// Cota do fundo, m.
    elevation: f64,
    /// Fora da bancada: não entra mais na simulação.
    gone: bool,
    /// Por que ficou parado no último avanço.
    fault: Option<SimError>,
}

struct Group {
    nodes: Vec<NodeId>,
    edges: Vec<EdgeId>,
    ctrl: StepController,
}

#[derive(Default)]
pub struct Network {
    nodes: Vec<Node>,
    edges: Vec<Option<Edge>>,
    groups: Vec<Group>,
    /// Um recipiente foi mexido, ou a montagem mudou.
    touched: bool,
    rewired: bool,
    time: f64,
    events: Vec<SuckBack>,
    /// Passos de grupos já desfeitos.
    past: (u64, u64),
    /// Muda o sorteio de resistência dos recipientes adicionados daqui em diante.
    pub seed: u64,
    pub trace: bool,
}

impl Network {
    pub fn new() -> Network {
        Network::default()
    }

    // ---------- montagem ----------

    /// Põe um recipiente na bancada, com o fundo na cota `elevation` (m). Se ele ainda não teve a
    /// resistência sorteada, ela sai de `seed` e da posição: a mesma montagem repete as mesmas falhas.
    pub fn add(&mut self, mut c: Container, elevation: f64) -> NodeId {
        c.time = self.time;
        if !c.flaw_drawn {
            c.set_flaw(self.seed.wrapping_mul(0x1000_0000_01B3) ^ self.nodes.len() as u64);
        }
        self.nodes.push(Node { c, elevation: if elevation.is_finite() { elevation } else { 0.0 }, gone: false, fault: None });
        self.rewired = true;
        self.nodes.len() - 1
    }

    pub fn connect(&mut self, t: Tube) -> Result<EdgeId, SimError> {
        self.check_ends(t.from, t.to)?;
        if !(t.diameter > 0.0 && t.diameter.is_finite() && t.length > 0.0 && t.length.is_finite()) {
            return Err(SimError::InvalidInput("medida do tubo"));
        }
        let ends = [&self.nodes[t.from], &self.nodes[t.to]];
        let floor = ends.map(|n| n.elevation);
        let lid = ends.map(|n| n.elevation + n.c.vessel.height);
        let mut port = lid;
        for (e, height) in [t.from_height, t.to_height].into_iter().enumerate() {
            if let Some(x) = height {
                if !(x >= 0.0 && x <= ends[e].c.vessel.height) {
                    return Err(SimError::InvalidInput("altura da ponta do tubo"));
                }
                port[e] = floor[e] + x;
            }
        }
        let crest = t.crest.unwrap_or(lid[0].max(lid[1]) + 0.02);
        if !crest.is_finite() {
            return Err(SimError::InvalidInput("cota do tubo"));
        }
        let mut link = Link::new(t.diameter, t.length, floor, port, crest.max(port[0]).max(port[1]));
        link.check = t.check;
        Ok(self.push(Edge { nodes: [t.from, t.to], link, diameter: t.diameter, opening: 1.0, counter: None, crest: t.crest }))
    }

    /// Retorno por gravidade: o líquido que escorre em `from` cai em `to`. `counter` é o tubo por onde
    /// o vapor sobe pelo mesmo gargalo; vapor rápido demais segura o líquido (inundação).
    pub fn drain(&mut self, from: NodeId, to: NodeId, diameter: f64, counter: Option<EdgeId>) -> Result<EdgeId, SimError> {
        self.check_ends(from, to)?;
        if !(diameter > 0.0 && diameter.is_finite()) {
            return Err(SimError::InvalidInput("medida do tubo"));
        }
        let (a, b) = (&self.nodes[from], &self.nodes[to]);
        if a.elevation <= b.elevation {
            return Err(SimError::InvalidInput("retorno por gravidade precisa descer"));
        }
        if let Some(k) = counter {
            let e = self.edges.get(k).and_then(|e| e.as_ref()).ok_or(SimError::InvalidInput("tubo"))?;
            if !(e.nodes == [to, from] || e.nodes == [from, to]) {
                return Err(SimError::InvalidInput("tubo do vapor liga outros recipientes"));
            }
        }
        let floor = [a.elevation, b.elevation];
        let port = [a.elevation, b.elevation + b.c.vessel.height];
        let mut link = Link::new(diameter, 0.05, floor, port, a.elevation);
        link.drain = true;
        Ok(self.push(Edge { nodes: [from, to], link, diameter, opening: 1.0, counter, crest: None }))
    }

    /// Condensador montado sobre um frasco: o vapor sobe e o condensado volta pela mesma junta.
    pub fn reflux(&mut self, flask: NodeId, condenser: NodeId, joint: f64) -> Result<(EdgeId, EdgeId), SimError> {
        let up = self.connect(Tube::new(flask, condenser, joint, 0.05))?;
        match self.drain(condenser, flask, joint, Some(up)) {
            Ok(down) => Ok((up, down)),
            Err(e) => {
                self.edges[up] = None;
                Err(e)
            }
        }
    }

    /// Abertura da válvula, 0 (fechada) a 1.
    pub fn set_valve(&mut self, edge: EdgeId, opening: f64) -> Result<(), SimError> {
        let e = self.edges.get_mut(edge).and_then(|e| e.as_mut()).ok_or(SimError::InvalidInput("tubo"))?;
        if opening.is_nan() {
            return Err(SimError::InvalidInput("abertura"));
        }
        let x = opening.clamp(0.0, 1.0);
        // Menos que um milésimo é vedação.
        e.opening = if x < 1e-3 { 0.0 } else { x };
        e.link.diameter = e.diameter * e.opening.sqrt();
        e.link.reset();
        self.rewired = true;
        Ok(())
    }

    /// Enche o tubo de líquido, como quem suga a ponta de um sifão. Vale enquanto não entrar gás nele.
    pub fn prime(&mut self, edge: EdgeId) -> Result<(), SimError> {
        let e = self.edges.get_mut(edge).and_then(|e| e.as_mut()).ok_or(SimError::InvalidInput("tubo"))?;
        e.link.primed = !e.link.drain;
        e.link.reset();
        self.rewired = true;
        Ok(())
    }

    pub fn disconnect(&mut self, edge: EdgeId) -> Result<(), SimError> {
        let e = self.edges.get_mut(edge).ok_or(SimError::InvalidInput("tubo"))?;
        *e = None;
        for x in self.edges.iter_mut().flatten() {
            if x.counter == Some(edge) {
                x.counter = None;
            }
        }
        self.rewired = true;
        Ok(())
    }

    /// Tira um recipiente da bancada, com o que houver dentro, e solta os tubos dele. Os números dos outros
    /// não mudam, e a matéria retirada continua em `inventory`.
    pub fn remove(&mut self, id: NodeId) -> Result<(), SimError> {
        self.check_node(id)?;
        for k in 0..self.edges.len() {
            if self.edges[k].as_ref().is_some_and(|e| e.nodes.contains(&id)) {
                self.disconnect(k)?;
            }
        }
        self.nodes[id].gone = true;
        self.rewired = true;
        Ok(())
    }

    /// Sobe ou desce um recipiente; os tubos dele acompanham.
    pub fn set_elevation(&mut self, id: NodeId, elevation: f64) -> Result<(), SimError> {
        self.check_node(id)?;
        if !elevation.is_finite() {
            return Err(SimError::InvalidInput("altura"));
        }
        let height = |n: &Node, i: NodeId| if i == id { elevation } else { n.elevation };
        for e in self.edges.iter().flatten().filter(|e| e.link.drain && e.nodes.contains(&id)) {
            let [a, b] = e.nodes.map(|i| height(&self.nodes[i], i));
            if a <= b {
                return Err(SimError::InvalidInput("retorno por gravidade precisa descer"));
            }
        }
        let delta = elevation - self.nodes[id].elevation;
        self.nodes[id].elevation = elevation;
        for e in self.edges.iter_mut().flatten().filter(|e| e.nodes.contains(&id)) {
            for s in (0..2).filter(|&s| e.nodes[s] == id) {
                e.link.floor[s] += delta;
                e.link.port[s] += delta;
            }
            e.link.crest = if e.link.drain {
                e.link.floor[0]
            } else {
                let lid = e.nodes.map(|i| self.nodes[i].elevation + self.nodes[i].c.vessel.height);
                e.crest.unwrap_or(lid[0].max(lid[1]) + 0.02).max(e.link.port[0]).max(e.link.port[1])
            };
            e.link.reset();
        }
        self.rewired = true;
        Ok(())
    }

    /// Verte até `volume` m³ da solução de `from` em `to`; o sólido fica. Os dois precisam estar abertos.
    /// Devolve o volume vertido.
    pub fn pour(&mut self, from: NodeId, to: NodeId, volume: f64) -> Result<f64, SimError> {
        self.check_ends(from, to)?;
        if !(volume > 0.0 && volume.is_finite()) {
            return Err(SimError::InvalidInput("volume"));
        }
        if [from, to].iter().any(|&i| self.nodes[i].c.closure != Closure::Open || self.nodes[i].c.vessel.film) {
            return Err(SimError::InvalidInput("recipiente tampado"));
        }
        let (poured, out, u) = self.nodes[from].c.decant(volume)?;
        self.nodes[to].c.receive(out, u);
        self.touched = true;
        Ok(poured)
    }

    fn check_node(&self, id: NodeId) -> Result<(), SimError> {
        if self.nodes.get(id).is_some_and(|n| !n.gone) { Ok(()) } else { Err(SimError::InvalidInput("recipiente")) }
    }

    fn check_ends(&self, a: NodeId, b: NodeId) -> Result<(), SimError> {
        self.check_node(a)?;
        self.check_node(b)?;
        if a == b {
            return Err(SimError::InvalidInput("recipiente"));
        }
        if self.nodes[a].c.is_broken() || self.nodes[b].c.is_broken() {
            return Err(SimError::Broken);
        }
        Ok(())
    }
    fn push(&mut self, e: Edge) -> EdgeId {
        self.edges.push(Some(e));
        self.rewired = true;
        self.edges.len() - 1
    }

    // ---------- tempo ----------

    /// Avança `dt` segundos. Se um grupo de recipientes ligados sair do domínio do modelo, só ele para;
    /// os outros avançam e o primeiro erro é devolvido.
    pub fn advance(&mut self, dt: f64) -> Result<(), SimError> {
        if !(dt >= 0.0 && dt.is_finite()) {
            return Err(SimError::InvalidInput("intervalo de tempo"));
        }
        let end = self.time + dt;
        let mut first = Ok(());
        // Quem parou por um erro perdeu aquele tempo: se voltar a funcionar, segue do instante atual.
        for n in &mut self.nodes {
            n.c.time = self.time;
            n.fault = None;
        }
        loop {
            if self.rewired {
                self.regroup();
            } else if self.touched {
                self.groups.iter_mut().for_each(|g| g.ctrl.restart());
            }
            (self.rewired, self.touched) = (false, false);
            let mut broke = false;
            for g in 0..self.groups.len() {
                match self.run(g, end, dt) {
                    Ok(b) => broke |= b,
                    Err(e) => {
                        self.groups[g].nodes.iter().for_each(|&i| self.nodes[i].fault = Some(e.clone()));
                        first = first.and(Err(e));
                    }
                }
            }
            if !broke {
                break;
            }
            // O grupo parou no instante da quebra: refaz as ligações e segue até o fim.
            self.detach_broken();
        }
        self.time = end;
        first
    }

    /// Tubos presos a um recipiente que quebrou ficam pendurados, com a outra ponta aberta ao ar.
    fn detach_broken(&mut self) {
        for k in 0..self.edges.len() {
            let Some(e) = &self.edges[k] else { continue };
            let Some(side) = (0..2).find(|&s| self.nodes[e.nodes[s]].c.is_broken()) else { continue };
            let (d, length) = (e.link.diameter, e.link.length);
            let hangs = !e.link.drain && e.opening > 0.0;
            let other = &mut self.nodes[e.nodes[1 - side]].c;
            if hangs && !other.is_broken() && other.closure.sealed() {
                other.set_closure(Closure::Tube { diameter: d, length });
            }
            self.disconnect(k).unwrap();
        }
    }

    /// Separa os recipientes em grupos ligados por tubos abertos.
    fn regroup(&mut self) {
        let mut id: Vec<usize> = (0..self.nodes.len()).collect();
        for e in self.edges.iter().flatten().filter(|e| e.opening > 0.0) {
            let (a, b) = (id[e.nodes[0]], id[e.nodes[1]]);
            id.iter_mut().for_each(|x| {
                if *x == a {
                    *x = b
                }
            });
        }
        for g in self.groups.drain(..) {
            self.past.0 += g.ctrl.accepted;
            self.past.1 += g.ctrl.rejected;
        }
        for root in 0..self.nodes.len() {
            let nodes: Vec<NodeId> = (0..id.len()).filter(|&i| id[i] == root).collect();
            if nodes.is_empty() || self.nodes[nodes[0]].gone {
                continue;
            }
            let edges = (0..self.edges.len())
                .filter(|&k| self.edges[k].as_ref().is_some_and(|e| e.opening > 0.0 && nodes.contains(&e.nodes[0])))
                .collect();
            // Quem ficou parado por um erro volta no instante do grupo.
            let time = nodes.iter().map(|&i| self.nodes[i].c.time).fold(f64::MIN, f64::max);
            nodes.iter().for_each(|&i| self.nodes[i].c.time = time);
            self.groups.push(Group { nodes, edges, ctrl: StepController::new(60.0) });
        }
    }

    /// `true` se algum recipiente do grupo quebrou; o grupo para nesse instante.
    fn run(&mut self, g: usize, end: f64, dt: f64) -> Result<bool, SimError> {
        let Network { nodes, edges, groups, events, trace, .. } = self;
        let Group { nodes: ids, edges: es, ctrl } = &mut groups[g];
        let mut cs: Vec<&mut Container> =
            nodes.iter_mut().enumerate().filter(|x| ids.contains(&x.0)).map(|x| &mut x.1.c).collect();
        if es.is_empty() {
            let c = &mut *cs[0];
            let (left, whole) = (end - c.time, !c.is_broken());
            if left > 0.0 { c.advance(left) } else { c.settle() }?;
            return Ok(whole && c.is_broken());
        }
        cs[0].trace |= *trace;
        for c in cs.iter_mut() {
            c.settle()?;
        }
        if cs.iter().any(|c| c.is_broken()) {
            return Ok(true);
        }
        // O que existe num recipiente pode chegar a qualquer outro.
        let mut tags = [false; N_TAG];
        for c in &cs {
            (0..N_TAG).for_each(|t| tags[t] |= c.have[t]);
        }
        let mut fresh = false;
        for c in cs.iter_mut() {
            fresh |= c.expect_tags(&tags)?;
        }
        if fresh {
            ctrl.restart();
        }
        ctrl.set_h_max(cs.iter().map(|c| c.ctrl.h_max).fold(f64::MAX, f64::min));

        while end - cs[0].time > (1e-9 * dt).max(4.0 * f64::EPSILON * end) {
            let mut links = Vec::with_capacity(es.len());
            for &k in es.iter() {
                let e = edges[k].as_ref().unwrap();
                let mut l = e.link.clone();
                l.at = e.nodes.map(|n| ids.iter().position(|&i| i == n).unwrap());
                l.updraft = e.counter.and_then(|c| edges[c].as_ref()).map_or(0.0, |c| {
                    let up = gas_rate(&c.link);
                    if c.nodes[0] == e.nodes[1] { up } else { -up }
                });
                links.push(l);
            }
            let before: Vec<Mode> = links.iter().map(|l| l.mode).collect();
            let left = end - cs[0].time;
            group_step(&mut cs, &mut links, ctrl, left)?;
            let h = left - (end - cs[0].time);
            for ((&k, l), old) in es.iter().zip(links).zip(before) {
                if let Mode::Liquid { rev } = l.mode {
                    if !matches!(old, Mode::Liquid { .. }) {
                        let (d, r) = if rev { (1, 0) } else { (0, 1) };
                        let wall_excess = cs[l.at[r]].t_wall - cs[l.at[d]].t;
                        let thermal_stress = cs[l.at[r]].vessel.wall.quench_stress(wall_excess);
                        let n = edges[k].as_ref().unwrap().nodes;
                        events.push(SuckBack {
                            time: cs[0].time, edge: k, from: n[d], to: n[r], wall_excess, thermal_stress,
                        });
                        cs[l.at[r]].quench(wall_excess);
                    }
                }
                edges[k].as_mut().unwrap().link = l;
            }
            for c in cs.iter_mut() {
                let lid = c.closure;
                c.aftermath(h);
                if c.closure != lid {
                    ctrl.restart(); // a rolha saltou
                }
            }
            if cs.iter().any(|c| c.is_broken()) {
                return Ok(true);
            }
        }
        cs.iter_mut().for_each(|c| c.time = end);
        Ok(false)
    }

    // ---------- leitura ----------

    pub fn time(&self) -> f64 {
        self.time
    }
    pub fn elevation(&self, id: NodeId) -> f64 {
        self.nodes[id].elevation
    }
    /// O erro que deixou este recipiente, ou alguém ligado a ele, parado no último avanço.
    pub fn fault(&self, id: NodeId) -> Option<&SimError> {
        self.nodes[id].fault.as_ref()
    }
    /// O tubo ainda está montado? Ele se solta quando uma das pontas quebra.
    pub fn is_connected(&self, edge: EdgeId) -> bool {
        self.edges.get(edge).is_some_and(|e| e.is_some())
    }
    pub fn len(&self) -> usize {
        self.nodes.len()
    }
    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }
    pub fn node(&self, id: NodeId) -> &Container {
        &self.nodes[id].c
    }
    /// Para mexer no conteúdo ou nos controles. O tempo é da rede: não chame `advance` do recipiente.
    pub fn node_mut(&mut self, id: NodeId) -> &mut Container {
        self.touched = true;
        &mut self.nodes[id].c
    }
    /// Altura do líquido, m acima do fundo.
    pub fn level(&self, id: NodeId) -> f64 {
        let c = &self.nodes[id].c;
        level_of(c, c.moles("H2O"))
    }
    pub fn flowing(&self, edge: EdgeId) -> Flowing {
        let Some(e) = self.edges.get(edge).and_then(|e| e.as_ref()) else { return Flowing::Nothing };
        match e.link.mode {
            _ if e.opening == 0.0 => Flowing::Nothing,
            Mode::Blocked => Flowing::Nothing,
            Mode::Mixed | Mode::Gas { .. } => Flowing::Gas(gas_rate(&e.link)),
            Mode::Liquid { rev } => Flowing::Liquid(e.link.flow * self.liquid(e.nodes[rev as usize]) * if rev { -1.0 } else { 1.0 }),
            Mode::Drain => Flowing::Liquid(e.link.flow * self.liquid(e.nodes[0])),
        }
    }
    fn liquid(&self, id: NodeId) -> f64 {
        self.nodes[id].c.moles("H2O") * chem::VM_WATER
    }
    /// Saldo que já passou por um tubo de `from` para `to`: (líquido em m³, gás em mol).
    pub fn transferred(&self, edge: EdgeId) -> (f64, f64) {
        self.edges.get(edge).and_then(|e| e.as_ref()).map_or((0.0, 0.0), |e| (e.link.liquid_moved, e.link.gas_moved))
    }
    /// Rolhas que saltaram, quebras e transbordos de toda a rede, em ordem de tempo.
    pub fn incidents(&self) -> Vec<(NodeId, Incident)> {
        let mut v: Vec<_> = self.nodes.iter().enumerate().flat_map(|(i, n)| n.c.incidents().iter().map(move |x| (i, *x))).collect();
        v.sort_by(|a, b| a.1.time.total_cmp(&b.1.time));
        v
    }
    /// Líquido que entrou por tubos de gás, em ordem.
    pub fn events(&self) -> &[SuckBack] {
        &self.events
    }

    /// Átomos por elemento e carga, em quanta, contando o que foi para a atmosfera.
    pub fn inventory(&self) -> ([Quanta; N_EL], Quanta) {
        let mut sum = ([0; N_EL], 0);
        for n in &self.nodes {
            let (el, z) = n.c.inventory();
            (0..N_EL).for_each(|k| sum.0[k] += el[k]);
            sum.1 += z;
        }
        sum
    }
    /// Mols de uma espécie na rede toda.
    pub fn moles(&self, name: &str) -> f64 {
        self.nodes.iter().map(|n| n.c.moles(name)).sum()
    }
    /// Mols de uma espécie que saíram para a atmosfera (negativo = entraram).
    pub fn lost(&self, name: &str) -> f64 {
        self.nodes.iter().map(|n| to_mol(n.c.exchanged[n.c.db.id(name)])).sum()
    }
    pub fn energy(&self) -> f64 {
        self.nodes.iter().map(|n| n.c.energy()).sum()
    }
    pub fn entropy(&self) -> f64 {
        self.nodes.iter().map(|n| n.c.entropy()).sum()
    }
    /// Passos (aceitos, rejeitados) desde o começo. O passo conjunto de um grupo conta uma vez.
    pub fn steps(&self) -> (u64, u64) {
        let linked = self.groups.iter().map(|g| (g.ctrl.accepted, g.ctrl.rejected));
        linked.chain(self.nodes.iter().map(|n| n.c.steps())).fold(self.past, |s, x| (s.0 + x.0, s.1 + x.1))
    }
}

/// Vazão de gás de uma ligação, mol/s, positiva de `from` para `to`.
fn gas_rate(l: &Link) -> f64 {
    match l.mode {
        Mode::Mixed | Mode::Gas { rev: false } => l.flow,
        Mode::Gas { rev: true } => -l.flow,
        _ => 0.0,
    }
}
