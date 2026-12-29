//! Quantidade de matéria em inteiros.
//!
//! Extensões de reação são arredondadas para um número inteiro de quanta antes de aplicadas. Como
//! a estequiometria também é inteira, átomos e carga se conservam bit a bit, e o teste é `==`.

pub type Quanta = i128;

/// 1 quantum em mol (~602 entidades).
pub const QUANTUM: f64 = 1e-21;

#[inline]
pub fn to_q(mol: f64) -> Quanta {
    (mol / QUANTUM).round() as Quanta
}

#[inline]
pub fn to_mol(q: Quanta) -> f64 {
    q as f64 * QUANTUM
}
