use crate::active::Active;
use crate::ledger::{to_mol, to_q, Quanta};
use crate::mechanics::{quantile, Cause, Failure, Incident};
use crate::rates::{area_of, fill_gr, holdup, tuning::{D_DEPOSIT, RISE}, Local, Particles};
use crate::vessel::{Ambient, Closure, Coolant, Vessel};
use chem::activity::{ln_a_water, ln_gamma_unit, I_TRUST};
use chem::{Database, Phase, MW_WATER, N_EL, N_TAG, P0, R, T0, VM_WATER};
use solver::{StepController, H_MIN};
use std::sync::Arc;

#[derive(Debug, Clone, PartialEq)]
pub enum SimError {
    UnknownSpecies(String),
    /// Argumento negativo, não finito ou fora do sentido físico. O frasco não foi alterado.
    InvalidInput(&'static str),
    /// Carga líquida na mistura (mol de cargas elementares): falta um contra-íon.
    NotNeutral { charge: f64 },
    /// Não há (ou acabou, por evaporação) água líquida: fora do domínio deste kernel. O estado do
    /// último passo aceito continua legível.
    NoWater,
    /// Salmoura concentrada demais para o modelo de solução (ver `MIN_CP_RATIO`). O estado do último
    /// passo aceito continua legível.
    TooConcentrated,
    /// Não cabe num recipiente tampado (o aberto transborda). Quando vem de `add_*`, o frasco não foi
    /// alterado.
    Overfilled,
    /// O recipiente quebrou: não recebe mais nada.
    Broken,
    /// O passo encolheu até o mínimo sem convergir.
    StepUnderflow { time: f64 },
    /// Não foi possível especiar a solução.
    Speciation,
}

/// Água líquida (mol) abaixo da qual não existe mais fase aquosa a modelar; 1e-4 mol ≈ 2 mg.
pub(crate) const WATER_MIN: f64 = 1e-4;

/// O Cp dos íons é o de diluição infinita, e o de muitos é negativo. Em salmoura muito concentrada ele
/// superaria o da água: capacidade térmica total negativa, temperatura instável. O kernel para quando a
/// solução chega a esta fração do Cp da água que contém (em CaCl2, por volta de 7 mol/kg).
pub(crate) const MIN_CP_RATIO: f64 = 0.5;

/// Fração do volume do frasco que o líquido pode ocupar.
pub(crate) const MAX_FILL: f64 = 0.97;

/// Filme que molha as paredes de um condensador, mol (≈ 0,4 mL em 200 cm²). O que passar disso escorre.
pub(crate) const FILM_HOLD: f64 = 0.02;

/// O que a UI recebe.
#[derive(Clone, Debug)]
pub struct Snapshot {
    pub time: f64,
    pub temperature: f64,
    pub wall_temperature: f64,
    pub pressure: f64,
    /// `None` enquanto não houver solução especiada (frasco vazio, seco ou mistura recusada).
    pub ph: Option<f64>,
    pub ionic_strength: f64,
    /// Potencial misto do metal imerso, V vs. EPH.
    pub potential: Option<f64>,
    pub broken: bool,
}

/// Solução de equilíbrio da fase aquosa, reaproveitada como chute do passo seguinte.
#[derive(Clone, Debug, Default)]
pub(crate) struct Guess {
    /// ln n das mestras
    pub x: Vec<f64>,
    pub ionic: f64,
    pub ln_aw: f64,
    pub e: f64,
}

pub struct Container {
    pub(crate) db: Arc<Database>,
    pub vessel: Vessel,
    pub(crate) closure: Closure,
    pub ambient: Ambient,
    /// Potência na parede, W.
    pub(crate) heater: f64,
    /// Agitação, 0–1.
    pub(crate) stir: f64,
    pub(crate) coolant: Option<Coolant>,

    // --- autoridade ---
    pub(crate) n: Vec<Quanta>,
    /// Saldo que foi para a atmosfera (negativo = veio dela).
    pub(crate) exchanged: Vec<Quanta>,
    /// O que caiu na bancada, por transbordo ou ruptura. Não reage mais.
    spilled: Vec<Quanta>,
    /// Energia interna do conteúdo, com entalpias de formação, J.
    pub(crate) u: f64,
    pub(crate) t_wall: f64,
    pub(crate) particles: Vec<Option<Particles>>,
    pub(crate) time: f64,
    broken: bool,
    /// Quantil de resistência desta peça na população (0,5 = mediana), e se já foi sorteado.
    flaw: f64,
    pub(crate) flaw_drawn: bool,
    incidents: Vec<Incident>,

    // --- derivado ---
    /// Gás que atravessa o líquido em bolhas, mol/s.
    pub(crate) bubbling: f64,
    /// Volume das bolhas que ainda estão no líquido, m³.
    froth: f64,
    pub(crate) t: f64,
    pub(crate) act: Active,
    pub(crate) guess: Guess,
    pub(crate) ctrl: StepController,
    dirty: bool,
    /// Marcadores com que `act` foi montado, e os que vizinhos na rede podem trazer.
    pub(crate) have: [bool; N_TAG],
    extra: [bool; N_TAG],
    /// Taxa média de cada reação no último passo aceito; chute do Newton.
    pub(crate) last_rate: Vec<f64>,
    pub newton_iterations: u64,
    /// Imprime cada passo tentado (diagnóstico).
    pub trace: bool,
}

impl Container {
    /// Frasco cheio de ar ambiente.
    pub fn new(db: Arc<Database>, vessel: Vessel, ambient: Ambient, closure: Closure) -> Self {
        let ns = db.species.len();
        let act = Active::compile(&db, [false; N_TAG], None);
        let mut c = Container {
            vessel,
            closure: closure.normalized(),
            ambient,
            heater: 0.0,
            stir: 0.3,
            coolant: None,
            n: vec![0; ns],
            exchanged: vec![0; ns],
            spilled: vec![0; ns],
            u: 0.0,
            t: ambient.t,
            t_wall: ambient.t,
            particles: vec![None; ns],
            time: 0.0,
            broken: false,
            flaw: 0.5,
            flaw_drawn: false,
            incidents: vec![],
            bubbling: 0.0,
            froth: 0.0,
            act,
            guess: Guess::default(),
            ctrl: StepController::new(60.0),
            dirty: true,
            have: [false; N_TAG],
            extra: [false; N_TAG],
            last_rate: vec![],
            newton_iterations: 0,
            trace: false,
            db,
        };
        c.fill_with_air();
        c
    }

    fn fill_with_air(&mut self) {
        let total = self.ambient.p * self.vessel.volume / (R * self.ambient.t);
        for (name, y) in self.air() {
            self.put(self.db.id(name), y * total, self.ambient.t);
        }
    }

    /// Sorteia a resistência desta peça: a mesma semente dá sempre a mesma peça. Sem sorteio ela tem a
    /// resistência mediana.
    pub fn set_flaw(&mut self, seed: u64) {
        (self.flaw, self.flaw_drawn) = (quantile(seed), true);
    }

    /// Condensador com as paredes já molhadas: o modelo exige água líquida em todo recipiente.
    pub fn condenser(db: Arc<Database>, ambient: Ambient, closure: Closure) -> Self {
        let mut c = Container::new(db, Vessel::condenser_300(), ambient, closure);
        c.add_mol("H2O", FILM_HOLD, ambient.t).unwrap();
        c
    }

    /// Composição do ar ambiente úmido (frações molares).
    pub fn air(&self) -> [(&'static str, f64); 3] {
        let (w, v) = (self.db.get("H2O"), self.db.get("H2O(g)"));
        let psat = P0 * ((w.g_t(self.ambient.t) - v.g_t(self.ambient.t)) / (R * self.ambient.t)).exp();
        // A pressões muito baixas a umidade pedida não caberia: o ar é então só vapor.
        let yw = (self.ambient.humidity * psat / self.ambient.p).min(1.0);
        let o = self.ambient.oxygen;
        [("H2O(g)", yw), ("O2(g)", (1.0 - yw) * o), ("N2(g)", (1.0 - yw) * (1.0 - o))]
    }

    // ---------- comandos ----------

    /// Valida uma adição sem tocar no estado.
    fn check_add(&self, name: &str, mol: f64, t: f64) -> Result<usize, SimError> {
        if self.broken {
            return Err(SimError::Broken);
        }
        let i = self.db.try_id(name).ok_or_else(|| SimError::UnknownSpecies(name.into()))?;
        if !(mol >= 0.0 && mol.is_finite()) {
            return Err(SimError::InvalidInput("quantidade"));
        }
        if !(t > 0.0 && t.is_finite()) {
            return Err(SimError::InvalidInput("temperatura"));
        }
        if self.closure.sealed() && i == self.db.id("H2O") && (to_mol(self.n[i]) + mol) * VM_WATER > MAX_FILL * self.vessel.volume {
            return Err(SimError::Overfilled);
        }
        Ok(i)
    }

    /// Adiciona `mol` de uma espécie à temperatura `t`.
    pub fn add_mol(&mut self, name: &str, mol: f64, t: f64) -> Result<(), SimError> {
        let i = self.check_add(name, mol, t)?;
        self.put(i, mol, t);
        Ok(())
    }
    fn put(&mut self, i: usize, mol: f64, t: f64) {
        let q = to_q(mol);
        self.n[i] += q;
        self.u += to_mol(q) * self.db.species[i].u_t(t);
        self.dirty = true;
    }

    /// Sólido em partículas de diâmetro `d` (m). Devolve a área adicionada, m².
    pub fn add_solid(&mut self, name: &str, mol: f64, d: f64, t: f64) -> Result<f64, SimError> {
        let i = self.check_add(name, mol, t)?;
        if !(d > 0.0 && d.is_finite()) {
            return Err(SimError::InvalidInput("diâmetro"));
        }
        let area = 6.0 * mol * self.db.species[i].vm / d;
        self.add_solid_area(name, mol, area, t)?;
        Ok(area)
    }

    /// Sólido com área exposta explícita (lâminas, impurezas na superfície de outro metal).
    pub fn add_solid_area(&mut self, name: &str, mol: f64, area: f64, t: f64) -> Result<(), SimError> {
        let i = self.check_add(name, mol, t)?;
        if !(area >= 0.0 && area.is_finite()) {
            return Err(SimError::InvalidInput("área"));
        }
        let before = to_mol(self.n[i]);
        // Inclui o que precipitou ou se depositou, que não tem `Particles` mas tem área.
        let fine = self.db.species[i].kinetics.as_ref().map_or(D_DEPOSIT, |k| k.d_fine);
        let old = area_of(self.particles[i], &self.db.species[i], before, fine);
        self.add_mol(name, mol, t)?;
        self.particles[i] = Some(Particles { n0: before + mol, area0: old + area });
        // Metal passivável chega com o filme nativo completo.
        if let Some((film, gamma)) = self.db.species[i].electrode.as_ref().and_then(|e| e.film) {
            self.add_mol(film, gamma * area, t)?;
        }
        Ok(())
    }

    /// Solução aquosa: `kg` de água mais solutos em mol/kg.
    pub fn add_solution(&mut self, kg: f64, solutes: &[(&str, f64)], t: f64) -> Result<(), SimError> {
        self.check_add("H2O", kg / MW_WATER, t)?;
        for &(s, m) in solutes {
            self.check_add(s, m * kg, t)?;
        }
        self.add_mol("H2O", kg / MW_WATER, t)?;
        for &(s, m) in solutes {
            self.add_mol(s, m * kg, t)?;
        }
        Ok(())
    }

    /// Potência na parede, W (negativa resfria). Valor não finito desliga.
    pub fn set_heater(&mut self, watts: f64) {
        self.heater = if watts.is_finite() { watts } else { 0.0 };
        self.ctrl.restart();
    }
    pub fn set_closure(&mut self, c: Closure) {
        let c = c.normalized();
        if c.sealed() && !self.closure.sealed() {
            // O que foi despejado com a boca aberta já expulsou o ar antes de a tampa entrar. Se a mistura
            // falhar, o erro reaparece no próximo avanço.
            let _ = self.settle();
        }
        self.closure = c;
        self.ctrl.restart();
    }
    pub fn set_stir(&mut self, s: f64) {
        self.stir = if s.is_nan() { 0.0 } else { s.clamp(0.0, 1.0) };
        self.ctrl.restart();
    }
    /// Água na camisa; `None` ou vazão inválida desliga.
    pub fn set_coolant(&mut self, c: Option<Coolant>) {
        self.coolant = c.filter(|c| c.flow > 0.0 && c.flow.is_finite() && c.t_in > 0.0 && c.t_in.is_finite());
        self.ctrl.restart();
    }
    /// Maior passo interno, s. Valor inválido é ignorado.
    pub fn set_max_step(&mut self, h: f64) {
        if h > H_MIN {
            self.ctrl.set_h_max(h);
        }
    }

    /// Avança `dt` segundos. Quebrar não é erro: o conteúdo cai, o tempo segue e a falha fica em
    /// `incidents`.
    pub fn advance(&mut self, dt: f64) -> Result<(), SimError> {
        if !(dt >= 0.0 && dt.is_finite()) {
            return Err(SimError::InvalidInput("intervalo de tempo"));
        }
        self.settle()?;
        let end = self.time + dt;
        // Folga relativa a dt, e não ao relógio: senão, numa simulação longa, um quadro curto não
        // simularia nada. O segundo termo é a resolução do próprio f64.
        while !self.broken && end - self.time > (1e-9 * dt).max(4.0 * f64::EPSILON * end) {
            let t0 = self.time;
            self.step(end - t0)?;
            self.aftermath(self.time - t0);
        }
        self.time = end;
        Ok(())
    }

    /// Um único passo interno, sem passar de `end`. Não faz nada se `end` já passou.
    pub fn advance_one(&mut self, end: f64) -> Result<(), SimError> {
        self.settle()?;
        if self.broken {
            self.time = self.time.max(end);
        } else if end > self.time {
            let t0 = self.time;
            self.step(end - t0)?;
            self.aftermath(self.time - t0);
        }
        Ok(())
    }

    /// O modelo aquoso ainda descreve o que há no frasco?
    pub(crate) fn check_domain(&self) -> Result<(), SimError> {
        let w = self.db.id("H2O");
        let nw = to_mol(self.n[w]);
        if nw < WATER_MIN {
            return Err(SimError::NoWater);
        }
        let solutes: f64 = self
            .db
            .species
            .iter()
            .zip(&self.n)
            .filter(|(s, _)| s.phase == Phase::Aqueous)
            .map(|(s, &q)| to_mol(q) * s.cp)
            .sum();
        let water = nw * self.db.species[w].cp;
        if water + solutes < MIN_CP_RATIO * water {
            return Err(SimError::TooConcentrated);
        }
        Ok(())
    }

    /// Mistura instantânea: reespecia a solução e recalcula T depois de adições.
    pub fn settle(&mut self) -> Result<(), SimError> {
        if !self.dirty || self.broken {
            return Ok(());
        }
        self.mix(true)
    }

    /// Prepara a química para espécies que um vizinho pode mandar. Não altera o conteúdo.
    pub(crate) fn expect_tags(&mut self, tags: &[bool; N_TAG]) -> Result<bool, SimError> {
        if (0..N_TAG).all(|t| self.have[t] || !tags[t]) {
            return Ok(false);
        }
        (0..N_TAG).for_each(|t| self.extra[t] |= tags[t]);
        self.dirty = true;
        self.mix(false)?;
        Ok(true)
    }

    fn mix(&mut self, displace: bool) -> Result<(), SimError> {
        // Antes da mistura: temperatura que a parede molhada já sentia, se havia líquido.
        let touched = if self.guess.x.is_empty() { self.t_wall } else { self.t };
        let nw = to_mol(self.n[self.db.id("H2O")]);
        if nw < WATER_MIN {
            return Err(SimError::NoWater);
        }
        if self.closure.sealed() && nw * VM_WATER > MAX_FILL * self.vessel.volume {
            return Err(SimError::Overfilled);
        }
        let (mut z, mut ions) = (0, 0.0);
        for (s, &q) in self.db.species.iter().zip(&self.n) {
            z += s.z as Quanta * q;
            ions += s.z.abs() as f64 * to_mol(q);
        }
        // A folga cobre o arredondamento de quantidades pedidas em f64.
        if to_mol(z).abs() > 1e-9 * ions + 1e-13 {
            return Err(SimError::NotNeutral { charge: to_mol(z) });
        }
        // Daqui em diante base e especiação antigas não valem mais, nem se algo falhar no caminho.
        self.guess.x.clear();
        if displace {
            self.displace_gas();
        }
        let mut have = self.extra;
        for (i, s) in self.db.species.iter().enumerate() {
            if self.n[i] != 0 {
                for t in 0..N_TAG {
                    have[t] |= s.tags[t] != 0;
                }
            }
        }
        self.act = Active::compile(&self.db, have, None);
        self.have = have;
        self.speciate()?;
        self.last_rate.clear();
        self.ctrl.restart();
        self.dirty = false;
        if displace {
            self.overflow(self.vessel.volume - (nw * VM_WATER).min(MAX_FILL * self.vessel.volume));
            self.quench(touched - self.t);
        }
        Ok(())
    }

    /// Líquido adicionado a frasco ventilado empurra gás para fora, em vez de comprimi-lo.
    fn displace_gas(&mut self) {
        if self.closure.sealed() {
            return;
        }
        // O que passar da borda transborda logo depois.
        let liquid = to_mol(self.n[self.db.id("H2O")]) * VM_WATER;
        let vg = self.vessel.volume - liquid.min(MAX_FILL * self.vessel.volume);
        let gases: Vec<usize> =
            (0..self.n.len()).filter(|&i| self.db.species[i].phase == Phase::Gas).collect();
        let n: f64 = gases.iter().map(|&i| to_mol(self.n[i])).sum();
        let p = n * R * self.t / vg;
        if p > self.ambient.p {
            let out = 1.0 - self.ambient.p / p;
            for i in gases {
                let q = to_q(to_mol(self.n[i]) * out);
                self.n[i] -= q;
                self.exchanged[i] += q;
                self.u -= to_mol(q) * self.db.species[i].u_t(self.t);
            }
        }
    }

    // ---------- falhas mecânicas ----------

    /// Quanto da resistência está em uso (≥ 1 quebra), a tração na parede e a causa. `thermal`: tração
    /// de origem térmica, Pa.
    fn stress(&self, gauge: f64, thermal: f64) -> (f64, f64, Cause) {
        let w = &self.vessel.wall;
        if w.unbreakable {
            return (0.0, 0.0, Cause::Overpressure);
        }
        let press = w.pressure_stress(gauge);
        let cause = if thermal > press {
            Cause::Thermal
        } else if gauge > 0.0 {
            Cause::Overpressure
        } else {
            Cause::Implosion
        };
        let load = (press + thermal) / w.strength(self.flaw);
        let buckling = (-gauge).max(0.0) / w.collapse_pressure();
        if buckling > load { (buckling, press + thermal, Cause::Implosion) } else { (load, press + thermal, cause) }
    }

    /// Tração do calor que atravessa a parede. Só o do aquecedor atravessa: o que a parede tinha guardado
    /// sai pela própria face.
    fn flux_stress(&self, t: f64, tw: f64) -> f64 {
        let q = self.vessel.ua_in * (tw - t);
        self.vessel.wall.flux_stress(if q * self.heater > 0.0 { q.abs().min(self.heater.abs()) } else { 0.0 })
    }

    /// Carga mecânica no estado dado, em unidades do que a peça (ou a rolha) aguenta.
    pub(crate) fn load(&self, p: f64, t: f64, tw: f64) -> f64 {
        let gauge = p - self.ambient.p;
        let glass = self.stress(gauge, self.flux_stress(t, tw)).0;
        match self.closure {
            Closure::Stopper { hold } => glass.max(gauge * self.vessel.neck_area() / hold),
            _ => glass,
        }
    }

    /// Confere, depois de um passo de `h` segundos, se algo saltou, quebrou ou transbordou.
    pub(crate) fn aftermath(&mut self, h: f64) {
        if self.broken {
            return;
        }
        let q = self.local();
        let p = q.pressure(&self.act, &self.vessel);
        let gauge = p - self.ambient.p;
        if let Closure::Stopper { hold } = self.closure {
            if gauge * self.vessel.neck_area() >= hold {
                self.record(Failure::StopperPopped { gauge });
                self.set_closure(Closure::Open);
                return; // aberto, o frasco se alivia no passo seguinte
            }
        }
        let (load, stress, cause) = self.stress(gauge, self.flux_stress(self.t, self.t_wall));
        if load >= 1.0 {
            return self.shatter(cause, gauge, stress);
        }
        if !self.vessel.film {
            // Bolhas incham o líquido e podem levá-lo para fora. O volume delas tende ao de regime no
            // tempo que uma bolha leva para subir: um sopro curto não enche o frasco de espuma.
            let liquid = to_mol(self.n[self.act.masters[0]]) * VM_WATER;
            let eps = holdup(self.bubbling * R * self.t / p / self.vessel.surface);
            let rise = self.vessel.level(liquid) / RISE;
            self.froth += (liquid * eps / (1.0 - eps) - self.froth) * -(-h / rise).exp_m1();
        }
        self.overflow(q.gas_volume(&self.vessel));
    }

    /// Fração de vapor nas bolhas em equilíbrio com o líquido.
    pub(crate) fn vapor_fraction(&self) -> f64 {
        let q = self.local();
        let p = q.pressure(&self.act, &self.vessel);
        self.act.gases.iter().filter(|g| g.vapor).map(|g| P0 * q.ln_eq(&self.act, &g.row).exp() / p).sum::<f64>().min(1.0)
    }

    /// Líquido `delta_t` kelvin mais frio que a parede acaba de tocá-la.
    pub(crate) fn quench(&mut self, delta_t: f64) {
        if self.broken {
            return;
        }
        // Aberto, o recipiente já se igualou ao ar.
        let gauge = if self.closure.sealed() { self.snapshot().pressure - self.ambient.p } else { 0.0 };
        let thermal = self.vessel.wall.quench_stress(delta_t);
        let (load, stress, cause) = self.stress(gauge, thermal);
        if load >= 1.0 {
            self.shatter(cause, gauge, stress);
        }
    }

    /// Despeja na bancada o que passa da borda, bolhas incluídas, e o ar toma o lugar. `space`: volume que
    /// o gás ocupava, m³.
    fn overflow(&mut self, space: f64) {
        if self.closure.sealed() {
            return;
        }
        let liquid = to_mol(self.n[self.act.masters[0]]) * VM_WATER;
        let keep = MAX_FILL * self.vessel.volume / (liquid + self.froth);
        if keep >= 1.0 {
            return;
        }
        for (i, q) in self.withdraw(keep, space).0 {
            self.spilled[i] += q;
        }
        self.record(Failure::Overflow { volume: liquid * (1.0 - keep) });
    }

    /// Tira solução até sobrar a fração `keep`, e o ar toma o lugar no gás, que ocupava `space` m³. Devolve o
    /// que saiu e a energia que levou, J. Sai a mesma fração de tudo: pH, concentrações e temperatura do que
    /// fica não mudam.
    fn withdraw(&mut self, keep: f64, space: f64) -> (Vec<(usize, Quanta)>, f64) {
        let db = self.db.clone();
        let liquid = to_mol(self.n[self.act.masters[0]]) * VM_WATER;
        let mut out: Vec<(usize, Quanta)> = Vec::new();
        for (i, s) in db.species.iter().enumerate() {
            if matches!(s.phase, Phase::Aqueous | Phase::Liquid) && self.n[i] > 0 {
                let q = if keep > 0.0 { (self.n[i] as f64 * (1.0 - keep)) as Quanta } else { self.n[i] };
                out.push((i, q.min(self.n[i])));
            }
        }
        // O arredondamento da carga é absorvido pelo íon monovalente mais abundante.
        let z: Quanta = out.iter().map(|&(i, q)| db.species[i].z as Quanta * q).sum();
        if keep > 0.0 {
            if let Some(x) = out.iter_mut().filter(|x| db.species[x.0].z.abs() == 1).max_by_key(|x| x.1) {
                x.1 -= z * db.species[x.0].z as Quanta;
            }
        }
        let mut u = 0.0;
        for &(i, q) in &out {
            self.n[i] -= q;
            u += to_mol(q) * db.species[i].u_t(self.t);
        }
        self.u -= u;
        // Sem isto, cada gota que sai deixaria um vácuo momentâneo.
        let gas: f64 = self.act.gases.iter().map(|g| to_mol(self.n[g.row.sp])).sum();
        let air = gas * ((self.vessel.volume - liquid * keep) / space - 1.0).max(0.0);
        for (name, y) in self.air() {
            let i = db.id(name);
            let q = to_q(y * air);
            self.n[i] += q;
            self.exchanged[i] -= q;
            self.u += to_mol(q) * db.species[i].h_t(self.ambient.t);
        }
        self.froth *= keep;
        self.guess.x.iter_mut().for_each(|x| *x += keep.ln());
        (out, u)
    }

    /// Verte até `volume` m³ de solução. Devolve o volume, o que saiu e a energia que levou.
    pub(crate) fn decant(&mut self, volume: f64) -> Result<(f64, Vec<(usize, Quanta)>, f64), SimError> {
        self.settle()?;
        self.check_domain()?;
        let liquid = to_mol(self.n[self.act.masters[0]]) * VM_WATER;
        // Um resto menor que uma gota vai junto.
        let volume = if volume > liquid - 5e-8 { liquid } else { volume };
        let space = self.local().gas_volume(&self.vessel);
        let (out, u) = self.withdraw(1.0 - volume / liquid, space);
        if volume == liquid {
            self.guess.x.clear();
            self.dirty = true;
        }
        self.ctrl.restart();
        Ok((volume, out, u))
    }

    pub(crate) fn receive(&mut self, what: Vec<(usize, Quanta)>, u: f64) {
        what.into_iter().for_each(|(i, q)| self.n[i] += q);
        self.u += u;
        self.dirty = true;
    }

    /// Quebra: líquido e sólido caem na bancada, gás vai para a atmosfera, e fica um caco cheio de ar.
    fn shatter(&mut self, cause: Cause, gauge: f64, stress: f64) {
        const GAMMA: f64 = 1.4;
        let vg = self.local().gas_volume(&self.vessel);
        let energy = if gauge > 0.0 { gauge * vg / (GAMMA - 1.0) } else { -gauge * vg };
        self.record(Failure::Broke { cause, gauge, stress, strength: self.strength(), energy });
        for (i, s) in self.db.species.iter().enumerate() {
            let sink = if s.phase == Phase::Gas { &mut self.exchanged } else { &mut self.spilled };
            sink[i] += std::mem::take(&mut self.n[i]);
        }
        self.broken = true;
        (self.u, self.t, self.t_wall) = (0.0, self.ambient.t, self.ambient.t);
        (self.heater, self.bubbling, self.froth) = (0.0, 0.0, 0.0);
        (self.coolant, self.closure) = (None, Closure::Open);
        self.particles.iter_mut().for_each(|p| *p = None);
        (self.have, self.extra) = ([false; N_TAG], [false; N_TAG]);
        self.act = Active::compile(&self.db, self.have, None);
        self.guess = Guess::default();
        self.last_rate.clear();
        self.fill_with_air();
        self.exchanged.iter_mut().zip(&self.n).for_each(|(e, n)| *e -= n);
    }

    fn record(&mut self, what: Failure) {
        // Um derrame contínuo é um incidente por minuto, não um por passo.
        if let (Failure::Overflow { volume }, Some(Incident { time, what: Failure::Overflow { volume: sum } })) =
            (what, self.incidents.last_mut())
        {
            if self.time - *time < 60.0 {
                *sum += volume;
                return;
            }
        }
        self.incidents.push(Incident { time: self.time, what });
    }

    pub fn incidents(&self) -> &[Incident] {
        &self.incidents
    }
    pub fn is_broken(&self) -> bool {
        self.broken
    }
    /// Resistência desta peça à tração, Pa.
    pub fn strength(&self) -> f64 {
        self.vessel.wall.strength(self.flaw)
    }
    /// Mols de uma espécie que caíram na bancada.
    pub fn spilled(&self, name: &str) -> f64 {
        to_mol(self.spilled[self.db.id(name)])
    }

    /// Fração da resistência do vidro (ou da rolha) em uso; em 1 ela falha.
    pub fn mechanical_load(&self) -> f64 {
        self.load(self.snapshot().pressure, self.t, self.t_wall)
    }

    // ---------- leitura ----------
    pub fn closure(&self) -> Closure {
        self.closure
    }
    pub fn heater(&self) -> f64 {
        self.heater
    }
    pub fn stir(&self) -> f64 {
        self.stir
    }
    pub fn coolant(&self) -> Option<Coolant> {
        self.coolant
    }
    /// Volume de líquido, m³.
    pub fn liquid(&self) -> f64 {
        self.moles("H2O") * VM_WATER
    }
    /// Gás que sobe em bolhas pelo líquido, m³/s nas condições do recipiente.
    pub fn bubble_flow(&self) -> f64 {
        self.bubbling * R * self.t / self.snapshot().pressure.max(1.0)
    }
    /// Por que este recipiente não pode ser simulado agora, se for o caso.
    pub fn status(&self) -> Result<(), SimError> {
        if self.broken { Err(SimError::Broken) } else { self.check_domain() }
    }
    /// Quantidade (mol) da espécie de índice `i` na base.
    pub fn amount(&self, i: usize) -> f64 {
        to_mol(self.n[i])
    }
    /// Diâmetro médio (m) das partículas de um sólido, ou do cristal fino se ele precipitou aqui.
    pub fn grain(&self, i: usize) -> f64 {
        let (s, n) = (&self.db.species[i], self.amount(i));
        let fine = s.kinetics.as_ref().map_or(D_DEPOSIT, |k| k.d_fine);
        let area = area_of(self.particles[i], s, n, fine);
        if area > 0.0 { 6.0 * n * s.vm / area } else { fine }
    }
    pub fn time(&self) -> f64 {
        self.time
    }
    pub fn moles(&self, name: &str) -> f64 {
        to_mol(self.n[self.db.id(name)])
    }
    pub fn temperature(&self) -> f64 {
        self.t
    }
    pub fn steps(&self) -> (u64, u64) {
        (self.ctrl.accepted, self.ctrl.rejected)
    }
    /// `false` quando a força iônica passa da faixa de validade do modelo de atividade.
    pub fn activity_model_valid(&self) -> bool {
        self.guess.ionic <= I_TRUST
    }
    /// Soma, em mol, das espécies em solução que contêm o elemento, ponderada pelos átomos.
    pub fn dissolved(&self, el: chem::El) -> f64 {
        self.db
            .species
            .iter()
            .zip(&self.n)
            .filter(|(s, _)| s.phase == Phase::Aqueous)
            .map(|(s, &q)| s.comp[el as usize] as f64 * to_mol(q))
            .sum()
    }

    pub fn snapshot(&self) -> Snapshot {
        let q = self.local();
        Snapshot {
            time: self.time,
            temperature: self.t,
            wall_temperature: self.t_wall,
            pressure: q.pressure(&self.act, &self.vessel),
            ph: (!self.guess.x.is_empty())
                .then(|| -q.ln_eq(&self.act, &self.act.h_row) / std::f64::consts::LN_10),
            ionic_strength: self.guess.ionic,
            potential: self
                .act
                .metals
                .iter()
                .any(|m| self.n[m.sp] > 0)
                .then_some(self.guess.e),
            broken: self.broken,
        }
    }

    /// Átomos por elemento e carga, em quanta, contando o que trocou com a atmosfera e o que caiu na bancada.
    pub fn inventory(&self) -> ([Quanta; N_EL], Quanta) {
        let mut el = [0; N_EL];
        let mut z = 0;
        for (i, s) in self.db.species.iter().enumerate() {
            let q = self.n[i] + self.exchanged[i] + self.spilled[i];
            for k in 0..N_EL {
                el[k] += s.comp[k] as Quanta * q;
            }
            z += s.z as Quanta * q;
        }
        (el, z)
    }

    pub fn min_amount(&self) -> (Quanta, &'static str) {
        let e = self.db.id("e-");
        let i = (0..self.n.len()).filter(|&i| i != e).min_by_key(|&i| self.n[i]).unwrap();
        (self.n[i], self.db.species[i].name)
    }

    /// Resíduo de carga guardado na dupla camada do metal.
    pub fn surface_charge(&self) -> Quanta {
        self.n[self.db.id("e-")]
    }

    /// Energia do conteúdo + parede, J.
    pub fn energy(&self) -> f64 {
        self.u + self.vessel.wall_heat * (self.t_wall - T0)
    }

    /// Entropia do conteúdo + parede, J/K. Só diferenças têm sentido.
    pub fn entropy(&self) -> f64 {
        let q = self.local();
        let mut s = self.vessel.wall_heat * (self.t_wall / T0).ln();
        let vg = q.gas_volume(&self.vessel);
        for (i, sp) in self.db.species.iter().enumerate() {
            let n = to_mol(self.n[i]);
            if n <= 0.0 || sp.phase == Phase::Electron {
                continue;
            }
            let ln_a = match sp.phase {
                Phase::Gas => (n * R * self.t / vg / P0).ln(),
                Phase::Liquid => self.guess.ln_aw,
                Phase::Aqueous => n.ln() - q.lnw + (sp.z * sp.z) as f64 * q.lng,
                _ => 0.0,
            };
            s += n * (sp.s_t(self.t) - R * ln_a);
        }
        s
    }

    pub(crate) fn local(&self) -> Local {
        let mut gr = Vec::new();
        fill_gr(&self.db, self.t, &mut gr);
        // Sem especiação só o volume de líquido é conhecido; as atividades ficam nulas.
        let known = !self.guess.x.is_empty();
        let nw = to_mol(self.n[self.act.masters[0]]);
        let lnw = MW_WATER.ln() + if known { self.guess.x[0] } else { nw.ln() };
        let lng = ln_gamma_unit(self.guess.ionic);
        let lna = (0..self.act.masters.len())
            .map(|j| {
                if !known {
                    f64::NEG_INFINITY
                } else if j == 0 {
                    self.guess.ln_aw
                } else {
                    let z = self.db.species[self.act.masters[j]].z;
                    self.guess.x[j] - lnw + (z * z) as f64 * lng
                }
            })
            .collect();
        Local {
            lna,
            lnw,
            lng,
            t: self.t,
            e: self.guess.e,
            flow: 0.0, // recalculada da pressão a cada passo
            nl: self.act.lin.iter().map(|&i| to_mol(self.n[i])).collect(),
            gr,
        }
    }

    // ---------- especiação inicial ----------

    /// Equilíbrio aquoso a partir de qualquer composição, por minimização convexa no espaço dual
    /// (λ = ln a das mestras), que converge mesmo de um chute ruim.
    fn speciate(&mut self) -> Result<(), SimError> {
        let db = self.db.clone();
        let sp = &db.species;
        let nc = self.act.masters.len();
        let ns = self.act.secs.len();
        let tot = self.component_totals();
        let tot_f: Vec<f64> = tot.iter().map(|&q| to_mol(q)).collect();
        let id = |s: usize| if s < nc { self.act.masters[s] } else { self.act.secs[s - nc] };
        let coef = |s: usize, j: usize| if s < nc { (s == j) as i32 } else { self.act.b[s - nc][j] } as f64;
        let nall = nc + ns;

        // Componente sem matéria: fica fora do sistema.
        let live: Vec<bool> = (0..nc)
            .map(|j| j == 0 || sp[self.act.masters[j]].name == "H+" || (0..nall).any(|s| self.n[id(s)] != 0 && coef(s, j) != 0.0))
            .collect();
        let sp_live: Vec<bool> =
            (0..nall).map(|s| (0..nc).all(|j| live[j] || coef(s, j) == 0.0)).collect();

        let mut lam: Vec<f64> = (0..nc)
            .map(|j| {
                let n = to_mol(self.n[self.act.masters[j]]);
                if live[j] { (n / 0.1).max(1e-9).ln() } else { -80.0 }
            })
            .collect();
        let (mut ionic, mut law, mut nw) = (0.0f64, 0.0f64, tot_f[0]);
        let mut n = vec![0.0; nall];
        let mut gr = Vec::new();
        let vars: Vec<usize> = (1..nc).filter(|&j| live[j]).collect();
        let nv = vars.len();
        let mut done = false;
        let mut c0 = vec![0.0; nall];
        for _outer in 0..400 {
            fill_gr(&db, self.t, &mut gr);
            let lng = ln_gamma_unit(ionic);
            let w = nw * MW_WATER;
            c0 = (0..nall)
                .map(|s| {
                    let i = id(s);
                    let mut c = w.ln() - (sp[i].z * sp[i].z) as f64 * lng;
                    if s >= nc {
                        c -= gr[i];
                        for j in 0..nc {
                            c += coef(s, j) * gr[self.act.masters[j]];
                        }
                        c += coef(s, 0) * law;
                    }
                    c
                })
                .collect();
            let fill = |lam: &[f64], n: &mut [f64]| -> f64 {
                let mut phi = 0.0;
                for s in 1..nall {
                    n[s] = if sp_live[s] {
                        let l: f64 = vars.iter().map(|&j| coef(s, j) * lam[j]).sum();
                        (c0[s] + l).min(200.0).exp()
                    } else {
                        0.0
                    };
                    phi += n[s];
                }
                phi - vars.iter().map(|&j| tot_f[j] * lam[j]).sum::<f64>()
            };
            let mut phi = fill(&lam, &mut n);
            let mut m = solver::Matrix::default();
            for _ in 0..200 {
                m.reset(nv);
                let mut g = vec![0.0; nv];
                let mut scale = vec![1e-30; nv];
                for s in 1..nall {
                    if n[s] == 0.0 {
                        continue;
                    }
                    for (a, &ja) in vars.iter().enumerate() {
                        let ca = coef(s, ja);
                        if ca == 0.0 {
                            continue;
                        }
                        g[a] -= ca * n[s];
                        scale[a] += ca.abs() * n[s];
                        for (b, &jb) in vars.iter().enumerate() {
                            *m.at(a, b) += ca * coef(s, jb) * n[s];
                        }
                    }
                }
                for a in 0..nv {
                    g[a] += tot_f[vars[a]];
                }
                let res = (0..nv).fold(0.0f64, |r, a| r.max(g[a].abs() / scale[a]));
                if res < 1e-11 {
                    break;
                }
                let grad = g.clone();
                if !m.solve(&mut g) {
                    return Err(SimError::Speciation);
                }
                let big = g.iter().fold(0.0f64, |a, x| a.max(x.abs()));
                let mut al = (5.0 / big).min(1.0);
                let slope: f64 = grad.iter().zip(&g).map(|(a, b)| a * b).sum();
                let base = lam.clone();
                let mut ok = false;
                for _ in 0..40 {
                    for (a, &j) in vars.iter().enumerate() {
                        lam[j] = base[j] + al * g[a];
                    }
                    let trial = fill(&lam, &mut n);
                    if trial <= phi - 1e-4 * al * slope + 1e-15 * phi.abs() {
                        phi = trial;
                        ok = true;
                        break;
                    }
                    al *= 0.5;
                }
                if !ok || big * al < 1e-13 {
                    break; // no limite do arredondamento
                }
            }

            // Solvente, força iônica, atividade da água e temperatura.
            let nw1 = tot_f[0] - (nc..nall).map(|s| coef(s, 0) * n[s]).sum::<f64>();
            if nw1 <= 0.0 {
                return Err(SimError::Speciation);
            }
            n[0] = nw1;
            let (mut i1, mut m1) = (0.0, 0.0);
            let w1 = nw1 * MW_WATER;
            for s in 1..nall {
                let z = sp[id(s)].z;
                i1 += 0.5 * (z * z) as f64 * n[s] / w1;
                m1 += n[s] / w1;
            }
            for &(l, z) in &self.act.lone_aq {
                let x = to_mol(self.n[self.act.lin[l]]) / w1;
                i1 += 0.5 * (z * z) as f64 * x;
                m1 += x;
            }
            let law1 = ln_a_water(m1, i1);
            let (mut u, mut cv) = (0.0, 0.0);
            for s in 0..nall {
                u += n[s] * sp[id(s)].u_t(T0);
                cv += n[s] * sp[id(s)].cv();
            }
            for &i in &self.act.lin {
                let x = to_mol(self.n[i]);
                u += x * sp[i].u_t(T0);
                cv += x * sp[i].cv();
            }
            let t1 = T0 + (self.u - u) / cv;
            if !(t1 > 150.0 && t1 < 2000.0) {
                return Err(SimError::Speciation);
            }
            let change = ((i1 - ionic) / (ionic + 1e-6)).abs()
                + (t1 - self.t).abs() * 1e-2
                + ((nw1 - nw) / nw).abs()
                + (law1 - law).abs();
            ionic += 0.7 * (i1 - ionic);
            law += 0.7 * (law1 - law);
            nw = nw1;
            self.t += 0.7 * (t1 - self.t);
            if change < 1e-10 {
                done = true;
                break;
            }
        }
        if !done {
            return Err(SimError::Speciation);
        }

        let mut amount = vec![0.0; sp.len()];
        for s in 0..nall {
            amount[id(s)] = n[s];
        }
        // Metal ainda não dissolvido: distribui um traço fictício entre as formas do íon no meio atual,
        // para que a base já nasça com a forma dominante (Al(OH)4⁻, e não Al³⁺, em meio básico).
        for j in (0..nc).filter(|&j| !live[j]) {
            let forms: Vec<(usize, f64)> = (0..nall)
                .filter(|&s| coef(s, j) == 1.0 && (0..nc).all(|k| k == j || live[k] || coef(s, k) == 0.0))
                .map(|s| (s, c0[s] + vars.iter().map(|&k| coef(s, k) * lam[k]).sum::<f64>()))
                .collect();
            let top = forms.iter().fold(f64::MIN, |m, x| m.max(x.1));
            for (s, l) in forms {
                amount[id(s)] = 1e-30 * (l - top).exp();
            }
        }
        self.guess = Guess { x: vec![], ionic, ln_aw: law, e: self.guess.e };
        self.rebase(&amount);
        let Some(new) = self.split_aqueous(&tot_from(&self.act, &self.n), &amount) else {
            return Err(SimError::Speciation);
        };
        new.into_iter().for_each(|(i, q)| self.n[i] = q);
        Ok(())
    }

    /// Escolhe a melhor base para as quantidades dadas e refaz o chute das mestras.
    pub(crate) fn rebase(&mut self, amount: &[f64]) {
        if let Some(b) = self.act.better_basis(|i| amount[i]) {
            let mut have = [false; N_TAG];
            for &i in self.act.masters.iter().chain(&self.act.secs).chain(&self.act.lin) {
                for t in 0..N_TAG {
                    have[t] |= self.db.species[i].tags[t] != 0;
                }
            }
            self.act = Active::compile(&self.db, have, Some(&b));
        }
        self.guess.x = self.act.masters.iter().map(|&i| amount[i].max(1e-40).ln()).collect();
    }

    pub(crate) fn component_totals(&self) -> Vec<Quanta> {
        tot_from(&self.act, &self.n)
    }

    /// Reparte os totais entre as espécies: secundárias recebem o valor calculado e as mestras fecham
    /// o balanço inteiro. `None` se alguma quantidade não puder ser tornada não negativa.
    pub(crate) fn split_aqueous(&self, tot: &[Quanta], amount: &[f64]) -> Option<Vec<(usize, Quanta)>> {
        let nc = self.act.masters.len();
        let mut m = tot.to_vec();
        let mut s: Vec<Quanta> = self.act.secs.iter().map(|&i| to_q(amount[i])).collect();
        for (k, &q) in s.iter().enumerate() {
            for j in 0..nc {
                m[j] -= self.act.b[k][j] as Quanta * q;
            }
        }
        // Arredondamento pode deixar uma mestra alguns quanta negativa: desfaz-se parte da
        // reação que mais a consome, nunca se zera a quantidade.
        for _ in 0..64 {
            let Some(j) = (0..nc).find(|&j| m[j] < 0) else { break };
            let pick = (0..s.len())
                .filter(|&k| self.act.b[k][j] > 0 && s[k] > 0)
                .max_by_key(|&k| s[k]);
            let (k, d) = match pick {
                Some(k) => {
                    let c = self.act.b[k][j] as Quanta;
                    (k, -((-m[j] + c - 1) / c).min(s[k]))
                }
                None => {
                    let Some(k) = (0..s.len()).find(|&k| self.act.b[k][j] < 0) else { return None };
                    let c = -self.act.b[k][j] as Quanta;
                    (k, (-m[j] + c - 1) / c)
                }
            };
            s[k] += d;
            for i in 0..nc {
                m[i] -= self.act.b[k][i] as Quanta * d;
            }
        }
        if m.iter().any(|&q| q < 0) {
            return None;
        }
        Some(self.act.secs.iter().copied().zip(s).chain(self.act.masters.iter().copied().zip(m)).collect())
    }
}

pub(crate) fn tot_from(act: &Active, n: &[Quanta]) -> Vec<Quanta> {
    let mut t: Vec<Quanta> = act.masters.iter().map(|&i| n[i]).collect();
    for (k, &i) in act.secs.iter().enumerate() {
        for (j, x) in t.iter_mut().enumerate() {
            *x += act.b[k][j] as Quanta * n[i];
        }
    }
    t
}
