use crate::mechanics::{Glass, Shape, Wall};
use crate::rates::tuning::KG_SURF;

/// Geometria e parede.
#[derive(Clone, Debug)]
pub struct Vessel {
    pub name: &'static str,
    /// Volume total até a borda, m³.
    pub volume: f64,
    /// Superfície livre do líquido, m².
    pub surface: f64,
    pub neck_diameter: f64,
    /// Capacidade térmica da parede, J/K.
    pub wall_heat: f64,
    /// Condutância conteúdo–parede e parede–ambiente, W/K.
    pub ua_in: f64,
    pub ua_out: f64,
    /// Altura interna, m. O nível do líquido é tratado como o de um cilindro de mesmo volume.
    pub height: f64,
    /// Condutância parede–água de resfriamento, W/K (0 = sem camisa).
    pub ua_jacket: f64,
    /// Coeficiente de transferência do lado do gás, m/s.
    pub kg: f64,
    /// O líquido é um filme sobre a parede: vapor quase puro condensa sem a resistência do ar parado.
    pub film: bool,
    pub wall: Wall,
}

impl Vessel {
    pub fn erlenmeyer_250() -> Self {
        Vessel {
            name: "Erlenmeyer 250 mL",
            volume: 310e-6,
            surface: 4.5e-3,
            neck_diameter: 0.034,
            wall_heat: 83.0,
            ua_in: 10.0,
            ua_out: 0.35,
            height: 310e-6 / 4.5e-3,
            ua_jacket: 0.0,
            kg: KG_SURF,
            film: false,
            wall: Wall::new(Shape::FlatBottom, 0.0425, 0.002),
        }
    }
    pub fn beaker_250() -> Self {
        Vessel {
            name: "Béquer 250 mL",
            volume: 330e-6,
            surface: 3.8e-3,
            neck_diameter: 0.070,
            wall_heat: 83.0,
            ua_in: 10.0,
            ua_out: 0.35,
            height: 330e-6 / 3.8e-3,
            ua_jacket: 0.0,
            kg: KG_SURF,
            film: false,
            wall: Wall::new(Shape::FlatBottom, 0.035, 0.002),
        }
    }
    pub fn round_flask_250() -> Self {
        Vessel {
            name: "Balão de fundo redondo 250 mL",
            volume: 300e-6,
            surface: 5.0e-3,
            neck_diameter: 0.024,
            wall_heat: 75.0,
            ua_in: 10.0,
            ua_out: 0.35,
            height: 300e-6 / 5.0e-3,
            ua_jacket: 0.0,
            kg: KG_SURF,
            film: false,
            wall: Wall::new(Shape::Sphere, 0.0425, 0.002),
        }
    }
    /// Condensador de bolas de 30 cm. `surface` é a parede interna molhada.
    pub fn condenser_300() -> Self {
        Vessel {
            name: "Condensador 300 mm",
            volume: 80e-6,
            surface: 0.02,
            neck_diameter: 0.015,
            wall_heat: 60.0,
            ua_in: 60.0,
            ua_out: 0.15,
            height: 0.30,
            ua_jacket: 12.0,
            kg: 0.02,
            film: true,
            wall: Wall::new(Shape::Cylinder, 0.0125, 0.0015),
        }
    }
    /// Altura do líquido, m, para um volume em m³.
    pub fn level(&self, liquid: f64) -> f64 {
        self.height * liquid / self.volume
    }
    /// Outro vidro, mesma forma.
    pub fn made_of(mut self, glass: Glass) -> Self {
        self.wall.glass = glass;
        self
    }
    /// Parede que nunca quebra, para estudar só a química.
    pub fn unbreakable(mut self) -> Self {
        self.wall.unbreakable = true;
        self
    }
    /// Recipiente que não troca calor com o exterior.
    pub fn adiabatic(mut self) -> Self {
        self.ua_out = 0.0;
        self
    }
    pub fn neck_area(&self) -> f64 {
        0.25 * std::f64::consts::PI * self.neck_diameter * self.neck_diameter
    }
}

/// Água de resfriamento na camisa.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Coolant {
    /// Vazão, kg/s.
    pub flow: f64,
    /// Temperatura de entrada, K.
    pub t_in: f64,
}

impl Coolant {
    /// Condutância efetiva até a temperatura de entrada, W/K: pouca água esquenta no caminho e
    /// passa a retirar só o que consegue carregar.
    pub fn conductance(&self, ua: f64) -> f64 {
        let c = self.flow * 4184.0;
        if c > 0.0 { c * -(-ua / c).exp_m1() } else { 0.0 }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Closure {
    Open,
    Tube { diameter: f64, length: f64 },
    /// Rolha presa só por atrito: salta quando a pressão vence `hold` (N).
    Stopper { hold: f64 },
    /// Tampa travada com presilha: não salta.
    Closed,
}

impl Closure {
    /// Rolha de borracha bem encaixada: 27 N, ou 0,3 bar num gargalo de 34 mm.
    pub const STOPPER: Closure = Closure::Stopper { hold: 27.0 };

    /// Nada entra nem sai enquanto a tampa aguentar.
    pub fn sealed(&self) -> bool {
        matches!(self, Closure::Closed | Closure::Stopper { .. })
    }
    /// Tubo sem abertura (ou com medida inválida) é um frasco fechado.
    pub fn normalized(self) -> Closure {
        match self {
            Closure::Tube { diameter: d, length: l }
                if !(d > 0.0 && d.is_finite() && l >= 0.0 && l.is_finite()) => Closure::Closed,
            Closure::Stopper { hold } if !(hold > 0.0) => Closure::Open,
            c => c,
        }
    }
    /// Área da abertura, m².
    pub fn opening(&self, v: &Vessel) -> f64 {
        match *self {
            Closure::Closed | Closure::Stopper { .. } => 0.0,
            Closure::Open => v.neck_area(),
            Closure::Tube { diameter: d, .. } => 0.25 * std::f64::consts::PI * d * d,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Ambient {
    pub t: f64,
    pub p: f64,
    /// Umidade relativa, 0–1.
    pub humidity: f64,
    /// Fração de O2 no ar seco (0 = atmosfera de N2).
    pub oxygen: f64,
}

impl Default for Ambient {
    fn default() -> Self {
        Ambient { t: chem::T0, p: chem::ATM, humidity: 0.5, oxygen: 0.21 }
    }
}
