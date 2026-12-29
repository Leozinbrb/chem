//! Álgebra e controle de passo. Não sabe o que é uma espécie química.

/// Matriz densa por linhas, reutilizável entre passos.
#[derive(Default, Clone)]
pub struct Matrix {
    pub n: usize,
    pub a: Vec<f64>,
}

impl Matrix {
    pub fn reset(&mut self, n: usize) {
        self.n = n;
        self.a.clear();
        self.a.resize(n * n, 0.0);
    }
    #[inline]
    pub fn at(&mut self, r: usize, c: usize) -> &mut f64 {
        &mut self.a[r * self.n + c]
    }

    /// Resolve A·x = b in loco. As linhas são equilibradas antes, porque misturam mols, joules e
    /// taxas que diferem por muitas ordens de grandeza. `false` se singular.
    pub fn solve(&mut self, b: &mut [f64]) -> bool {
        let n = self.n;
        for r in 0..n {
            let row = &mut self.a[r * n..(r + 1) * n];
            let m = row.iter().fold(0.0f64, |m, x| m.max(x.abs()));
            if !(m > 0.0 && m.is_finite()) {
                return false;
            }
            row.iter_mut().for_each(|x| *x /= m);
            b[r] /= m;
        }
        for k in 0..n {
            let mut p = k;
            for i in k + 1..n {
                if self.a[i * n + k].abs() > self.a[p * n + k].abs() {
                    p = i;
                }
            }
            if self.a[p * n + k].abs() < 1e-300 {
                return false;
            }
            if p != k {
                for c in 0..n {
                    self.a.swap(k * n + c, p * n + c);
                }
                b.swap(k, p);
            }
            let (top, bot) = self.a.split_at_mut((k + 1) * n);
            let pr = &top[k * n..];
            for i in k + 1..n {
                let row = &mut bot[(i - k - 1) * n..(i - k) * n];
                let f = row[k] / pr[k];
                if f != 0.0 {
                    for c in k + 1..n {
                        row[c] -= f * pr[c];
                    }
                    b[i] -= f * b[k];
                }
            }
        }
        for i in (0..n).rev() {
            let mut s = b[i];
            for c in i + 1..n {
                s -= self.a[i * n + c] * b[c];
            }
            b[i] = s / self.a[i * n + i];
        }
        b.iter().all(|x| x.is_finite())
    }
}

/// Controle de passo para Euler implícito.
///
/// O erro local vem da diferença entre a solução e a extrapolação linear do passo anterior:
/// d = h²y'' + ½·h·h₋₁·y'', logo ELT = ½h²|y''| = |d| / (2 + h₋₁/h).
#[derive(Clone, Debug)]
pub struct StepController {
    pub h: f64,
    pub h_max: f64,
    prev: Option<(Vec<f64>, f64)>, // (inclinação, h anterior)
    /// Passos restantes com crescimento contido após uma falha do Newton.
    cautious: u32,
    pub accepted: u64,
    pub rejected: u64,
}

pub const H_START: f64 = 1e-3;
pub const H_MIN: f64 = 1e-12;

impl StepController {
    pub fn new(h_max: f64) -> Self {
        Self { h: H_START, h_max, prev: None, cautious: 0, accepted: 0, rejected: 0 }
    }

    /// Esquece o histórico: chamar quando a solução deixa de ser suave.
    pub fn restart(&mut self) {
        // Volta ao passo inicial mesmo que ele tenha encolhido: depois de um `StepUnderflow`, manter o
        // passo minúsculo condenaria toda tentativa seguinte.
        self.h = H_START.min(self.h_max);
        self.prev = None;
        self.cautious = 0;
    }

    /// A solução mudou de regime: a inclinação anterior não prevê mais nada, mas o passo continua bom.
    pub fn forget(&mut self) {
        self.prev = None;
    }

    pub fn set_h_max(&mut self, h_max: f64) {
        self.h_max = h_max;
        self.h = self.h.min(h_max);
    }

    /// Norma do erro local em unidades de tolerância (≤ 1 aceita).
    pub fn error(&self, y0: &[f64], y1: &[f64], h: f64, tol: impl Fn(usize) -> f64) -> f64 {
        let mut e = 0.0f64;
        for i in 0..y0.len() {
            let d = match &self.prev {
                Some((s, hp)) if s.len() == y0.len() => {
                    (y1[i] - y0[i] - h * s[i]).abs() / (2.0 + hp / h)
                }
                _ => 0.5 * (y1[i] - y0[i]).abs(),
            };
            let d = d / tol(i);
            if d.is_nan() {
                return f64::INFINITY; // `max` ignoraria o NaN e o passo seria aceito
            }
            e = e.max(d);
        }
        e
    }

    /// `truncated`: o passo foi encurtado para cair num instante pedido, e não por precisão.
    pub fn accept(&mut self, y0: &[f64], y1: &[f64], h: f64, err: f64, truncated: bool) {
        let slope = y0.iter().zip(y1).map(|(a, b)| (b - a) / h).collect();
        self.prev = Some((slope, h));
        self.accepted += 1;
        let grow = if self.cautious > 0 { 1.15 } else { 2.5 };
        self.cautious = self.cautious.saturating_sub(1);
        let next = h * (0.9 / err.max(1e-6).sqrt()).clamp(0.3, grow);
        self.h = if truncated { next.max(self.h) } else { next }.min(self.h_max);
    }

    pub fn reject(&mut self, h: f64, err: Option<f64>) {
        self.rejected += 1;
        if err.is_none() {
            self.cautious = 8;
        }
        self.h = h * err.map_or(0.3, |e| (0.8 / e.sqrt()).clamp(0.1, 0.7));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lu_mal_escalonado() {
        let mut m = Matrix::default();
        m.reset(3);
        m.a.copy_from_slice(&[1e12, 2e12, 0.0, 0.0, 3.0, 1.0, 1e-9, 0.0, 2e-9]);
        let x = [1.0, -2.0, 3.0];
        let mut b = [1e12 - 4e12, -6.0 + 3.0, 1e-9 + 6e-9];
        assert!(m.solve(&mut b));
        for i in 0..3 {
            assert!((b[i] - x[i]).abs() < 1e-12);
        }
    }

    #[test]
    fn restart_recupera_passo_encolhido() {
        let mut c = StepController::new(60.0);
        while c.h > H_MIN {
            c.reject(c.h, None);
        }
        c.restart();
        assert_eq!(c.h, H_START);
    }

    #[test]
    fn erro_nan_nao_e_aceito() {
        let c = StepController::new(60.0);
        assert!(c.error(&[0.0, 1.0], &[f64::NAN, 1.0], 1.0, |_| 1.0) > 1.0);
    }

    #[test]
    fn singular_e_detectada() {
        let mut m = Matrix::default();
        m.reset(2);
        m.a.copy_from_slice(&[0.0, 0.0, 1.0, 1.0]);
        assert!(!m.solve(&mut [1.0, 1.0]));
    }
}
