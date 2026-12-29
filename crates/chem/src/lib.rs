//! Domínio químico: espécies, termodinâmica e atividades.
//!
//! Este crate não conhece recipientes nem passos de tempo. pKa, Kps, E° e pressão de vapor
//! não aparecem em lugar nenhum como dado: todos derivam de (ΔfH°, ΔfG°, Cp).

pub mod activity;
pub mod data;
pub mod species;
pub mod tableau;
pub mod thermo;

pub use data::Database;
pub use species::*;

/// Constante dos gases, J/(mol·K).
pub const R: f64 = 8.314_462_618;
/// Constante de Faraday, C/mol.
pub const FARADAY: f64 = 96_485.332_12;
/// Temperatura de referência, K.
pub const T0: f64 = 298.15;
/// Pressão padrão do estado de referência, Pa.
pub const P0: f64 = 1.0e5;
/// Pressão atmosférica normal, Pa.
pub const ATM: f64 = 101_325.0;
/// Massa molar da água, kg/mol.
pub const MW_WATER: f64 = 0.018_015_28;
/// Volume molar da água líquida, m³/mol.
pub const VM_WATER: f64 = 1.8069e-5;
