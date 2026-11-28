//! Banded LU with partial pivoting (LAPACK dgbtrf/dgbtrs style, row-major band storage).

#[derive(Clone)]
pub struct BandMatrix {
    n: usize,
    kl: usize,
    ku: usize,
    /// Row stride: 2*kl + ku + 1 (extra kl super-diagonals absorb pivoting fill-in).
    w: usize,
    data: Vec<f64>,
    piv: Vec<usize>,
}

impl BandMatrix {
    pub fn new(n: usize, kl: usize, ku: usize) -> Self {
        let w = 2 * kl + ku + 1;
        Self { n, kl, ku, w, data: vec![0.0; n * w], piv: vec![0; n] }
    }

    pub fn n(&self) -> usize {
        self.n
    }

    #[inline(always)]
    fn idx(&self, i: usize, j: usize) -> usize {
        debug_assert!(j + self.kl >= i && j + self.kl - i < self.w);
        i * self.w + (j + self.kl - i)
    }

    pub fn zero(&mut self) {
        self.data.fill(0.0);
    }

    #[inline]
    pub fn set(&mut self, i: usize, j: usize, v: f64) {
        debug_assert!(j <= i + self.ku && i <= j + self.kl, "({i},{j}) outside band");
        let k = self.idx(i, j);
        self.data[k] = v;
    }

    #[inline]
    pub fn get(&self, i: usize, j: usize) -> f64 {
        if j > i + self.ku || i > j + self.kl {
            return 0.0;
        }
        self.data[self.idx(i, j)]
    }

    /// Scale every row so its largest entry has magnitude 1. Returns the row scale factors.
    pub fn equilibrate_rows(&mut self) -> Vec<f64> {
        let mut s = vec![1.0; self.n];
        for i in 0..self.n {
            let jlo = i.saturating_sub(self.kl);
            let jhi = (i + self.ku).min(self.n - 1);
            let mut m = 0.0_f64;
            for j in jlo..=jhi {
                m = m.max(self.data[self.idx(i, j)].abs());
            }
            if m > 0.0 {
                s[i] = 1.0 / m;
                for j in jlo..=jhi {
                    let k = self.idx(i, j);
                    self.data[k] *= s[i];
                }
            }
        }
        s
    }

    /// y = A x for an *unfactored* matrix (used by tests).
    pub fn mul_vec(&self, x: &[f64]) -> Vec<f64> {
        let mut y = vec![0.0; self.n];
        for i in 0..self.n {
            let jlo = i.saturating_sub(self.kl);
            let jhi = (i + self.ku).min(self.n - 1);
            for j in jlo..=jhi {
                y[i] += self.data[self.idx(i, j)] * x[j];
            }
        }
        y
    }

    /// In-place LU factorisation. Returns Err(k) if a zero pivot is met at column k.
    pub fn factor(&mut self) -> Result<(), usize> {
        let (n, kl, ku) = (self.n, self.kl, self.ku);
        for k in 0..n {
            let imax = (k + kl).min(n - 1);
            let mut p = k;
            let mut maxv = self.data[self.idx(k, k)].abs();
            for i in (k + 1)..=imax {
                let v = self.data[self.idx(i, k)].abs();
                if v > maxv {
                    maxv = v;
                    p = i;
                }
            }
            if maxv == 0.0 || !maxv.is_finite() {
                return Err(k);
            }
            self.piv[k] = p;
            let jmax = (k + kl + ku).min(n - 1);
            if p != k {
                for j in k..=jmax {
                    let a = self.idx(k, j);
                    let b = self.idx(p, j);
                    self.data.swap(a, b);
                }
            }
            let pivot = self.data[self.idx(k, k)];
            for i in (k + 1)..=imax {
                let ik = self.idx(i, k);
                let m = self.data[ik] / pivot;
                self.data[ik] = m;
                if m != 0.0 {
                    for j in (k + 1)..=jmax {
                        let kj = self.data[self.idx(k, j)];
                        let ij = self.idx(i, j);
                        self.data[ij] -= m * kj;
                    }
                }
            }
        }
        Ok(())
    }

    /// Solve A x = b using a previously computed factorisation; b is overwritten with x.
    pub fn solve(&self, b: &mut [f64]) {
        let (n, kl, ku) = (self.n, self.kl, self.ku);
        for k in 0..n {
            let p = self.piv[k];
            if p != k {
                b.swap(k, p);
            }
            let bk = b[k];
            if bk != 0.0 {
                let imax = (k + kl).min(n - 1);
                for i in (k + 1)..=imax {
                    b[i] -= self.data[self.idx(i, k)] * bk;
                }
            }
        }
        for k in (0..n).rev() {
            let jmax = (k + kl + ku).min(n - 1);
            let mut s = b[k];
            for j in (k + 1)..=jmax {
                s -= self.data[self.idx(k, j)] * b[j];
            }
            b[k] = s / self.data[self.idx(k, k)];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn banded_lu_matches_residual() {
        // Deterministic pseudo-random, non-diagonally-dominant band matrix (forces pivoting).
        let (n, kl, ku) = (60, 4, 3);
        let mut seed = 12345u64;
        let mut rnd = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((seed >> 33) as f64) / (1u64 << 31) as f64 - 0.5
        };
        let mut a = BandMatrix::new(n, kl, ku);
        for i in 0..n {
            for j in i.saturating_sub(kl)..=(i + ku).min(n - 1) {
                a.set(i, j, rnd());
            }
        }
        let x_true: Vec<f64> = (0..n).map(|_| rnd()).collect();
        let b = a.mul_vec(&x_true);
        let mut f = a.clone();
        f.factor().unwrap();
        let mut x = b.clone();
        f.solve(&mut x);
        let err = x.iter().zip(&x_true).map(|(p, q)| (p - q).abs()).fold(0.0, f64::max);
        assert!(err < 1e-8, "max error {err}");
    }
}
