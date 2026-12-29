/// Elementos do vertical slice.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(usize)]
pub enum El {
    H,
    C,
    N,
    O,
    Na,
    Al,
    Cl,
    Ca,
    Cu,
    Zn,
}

pub const N_EL: usize = 10;
pub const ELEMENTS: [(El, &str, f64); N_EL] = [
    (El::H, "H", 1.008),
    (El::C, "C", 12.011),
    (El::N, "N", 14.007),
    (El::O, "O", 15.999),
    (El::Na, "Na", 22.990),
    (El::Al, "Al", 26.982),
    (El::Cl, "Cl", 35.45),
    (El::Ca, "Ca", 40.078),
    (El::Cu, "Cu", 63.546),
    (El::Zn, "Zn", 65.38),
];

/// "Marcador" = elemento num estado de oxidação fixo (ou um grupo que não se rompe).
///
/// É o que impede o equilíbrio rápido de atravessar uma barreira redox ou de quebrar uma ligação
/// C–C: reações rápidas conservam cada marcador; só as famílias eletroquímicas os trocam.
/// Sem isso, minimizar Gibbs converteria vinagre em CH4 + CO2.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(usize)]
pub enum Tag {
    H1,
    O2m,
    C4,
    N3m,
    Cl1m,
    Na1,
    Al3,
    Ca2,
    Cu2,
    Zn2,
    /// Grupo acetato, C2H3O2⁻.
    Ac,
    H0,
    O0,
    N0,
    Na0,
    Al0,
    Ca0,
    Cu0,
    Zn0,
}

pub const N_TAG: usize = 19;

impl Tag {
    /// Carga formal por unidade do marcador.
    pub fn oxidation(i: usize) -> i32 {
        const OX: [i32; N_TAG] = [1, -2, 4, -3, -1, 1, 3, 2, 2, 2, -1, 0, 0, 0, 0, 0, 0, 0, 0];
        OX[i]
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Phase {
    Gas,
    /// Só a água, por enquanto: ela é também o solvente.
    Liquid,
    Aqueous,
    Solid,
    /// Filme passivante sobre um metal.
    Film,
    /// Elétrons na dupla camada do metal. Guarda o resíduo de carga em vez de descartá-lo.
    Electron,
}

/// De onde vem um parâmetro cinético. Exposto para que a UI possa mostrar a incerteza.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Confidence {
    /// Valor medido para esta espécie.
    Measured,
    /// Valor típico da classe ou correlação.
    Correlated,
    /// Ordem de grandeza plausível, sem fonte específica.
    Guess,
}

/// Dissolução/precipitação: r = A·(k_H·a_H^n + k_0 + k_OH·a_OH^m)·g(Ω), em mol/(m²·s).
#[derive(Clone, Copy, Debug)]
pub struct SolidKinetics {
    pub k_acid: f64,
    pub n_acid: f64,
    pub ea_acid: f64,
    pub k_neutral: f64,
    pub ea_neutral: f64,
    pub k_base: f64,
    pub n_base: f64,
    /// Número de íons da fórmula (expoente 1/σ de Ω).
    pub sigma: f64,
    /// Forma-se diretamente da solução? (óxidos anidros não).
    pub precipitates: bool,
    /// Supersaturação mínima para nuclear.
    pub s_crit: f64,
    /// Diâmetro do cristalito precipitado, m.
    pub d_fine: f64,
    pub confidence: Confidence,
}

/// Cinética de eletrodo de um metal M ⇌ M^z+ + z e⁻.
#[derive(Clone, Copy, Debug)]
pub struct Electrode {
    pub ion: &'static str,
    pub z: i32,
    /// Corrente de troca do par M^z+/M a atividade unitária, A/m².
    pub i0_metal: f64,
    /// Coeficiente anódico aparente; o catódico é z − beta.
    pub beta: f64,
    /// Corrente de troca da evolução de H2 sobre este metal (a_H = 1), A/m².
    pub i0_her: f64,
    /// Filme passivante e seus moles por área a cobertura total, mol/m².
    pub film: Option<(&'static str, f64)>,
    pub confidence: Confidence,
}

#[derive(Clone, Debug)]
pub struct Species {
    pub name: &'static str,
    pub phase: Phase,
    pub comp: [u16; N_EL],
    pub tags: [i32; N_TAG],
    pub z: i32,
    /// ΔfH° a 298,15 K, J/mol.
    pub h: f64,
    /// ΔfG° a 298,15 K, J/mol.
    pub g: f64,
    /// J/(mol·K). Constante; para complexos sem dado usa-se a soma das partes (ΔCp = 0).
    pub cp: f64,
    /// Volume molar do sólido, m³/mol.
    pub vm: f64,
    pub kinetics: Option<SolidKinetics>,
    pub electrode: Option<Electrode>,
}

impl Species {
    /// Massa molar, kg/mol.
    pub fn molar_mass(&self) -> f64 {
        self.comp.iter().zip(ELEMENTS.iter()).map(|(&n, e)| n as f64 * e.2 * 1e-3).sum()
    }
    pub fn is_solid(&self) -> bool {
        matches!(self.phase, Phase::Solid | Phase::Film)
    }
}
