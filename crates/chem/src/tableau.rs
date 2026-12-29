//! Decomposição de espécies em componentes (tableau de Morel), com coeficientes inteiros.

use crate::species::N_TAG;

/// Escreve `target` como combinação inteira de `masters`. `None` se não estiver no espaço gerado
/// ou se exigir coeficientes fracionários.
pub fn decompose(target: &[i32; N_TAG], masters: &[&[i32; N_TAG]]) -> Option<Vec<i32>> {
    let m = masters.len();
    if m == 0 {
        return target.iter().all(|&x| x == 0).then(Vec::new);
    }
    // Sistema N_TAG × (m+1), eliminação de Gauss–Jordan. Os coeficientes são inteiros pequenos,
    // então f64 é exato na prática e o resultado é conferido em aritmética inteira no fim.
    let mut a = vec![vec![0.0f64; m + 1]; N_TAG];
    for (r, row) in a.iter_mut().enumerate() {
        for (c, mt) in masters.iter().enumerate() {
            row[c] = mt[r] as f64;
        }
        row[m] = target[r] as f64;
    }
    let mut row = 0;
    let mut pivots = Vec::with_capacity(m);
    for c in 0..m {
        let p = (row..N_TAG).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        if a[p][c].abs() < 1e-9 {
            return None; // componentes linearmente dependentes
        }
        a.swap(row, p);
        let piv = a[row][c];
        a[row].iter_mut().for_each(|x| *x /= piv);
        for r in 0..N_TAG {
            if r != row && a[r][c] != 0.0 {
                let f = a[r][c];
                for k in c..=m {
                    let v = a[row][k];
                    a[r][k] -= f * v;
                }
            }
        }
        pivots.push(row);
        row += 1;
        if row == N_TAG && c + 1 < m {
            return None;
        }
    }
    let coef: Vec<i32> = pivots.iter().map(|&r| a[r][m].round() as i32).collect();
    let exact = (0..N_TAG)
        .all(|r| masters.iter().zip(&coef).map(|(mt, c)| mt[r] * c).sum::<i32>() == target[r]);
    exact.then_some(coef)
}

/// `true` se os vetores são linearmente independentes de `masters` + `target`.
pub fn independent(target: &[i32; N_TAG], masters: &[&[i32; N_TAG]]) -> bool {
    let mut rows: Vec<[f64; N_TAG]> =
        masters.iter().copied().chain([target]).map(|r| r.map(|x| x as f64)).collect();
    let n = rows.len();
    let mut rank = 0;
    for c in 0..N_TAG {
        let Some(p) = (rank..n).max_by(|&i, &j| rows[i][c].abs().total_cmp(&rows[j][c].abs()))
        else {
            break;
        };
        if rows[p][c].abs() < 1e-9 {
            continue;
        }
        rows.swap(rank, p);
        for r in rank + 1..n {
            let f = rows[r][c] / rows[rank][c];
            for k in c..N_TAG {
                let v = rows[rank][k];
                rows[r][k] -= f * v;
            }
        }
        rank += 1;
    }
    rank == n
}
