// Axisymmetric radial FEM. Pressure in Pa, displacement in nm.
// Three 25 nm elements share four rows. Both end rings are clamped.
use super::{LENGTH, MODULUS, N, RADIUS, STEP, THICKNESS};
pub type Row = [f64; N + 1];
pub type Field = [Row; 4];
pub const ZERO: Row = [0.; N + 1];
pub const DOFS: usize = 4 * (N - 1);
const MODES: usize = 5;
const CORE: usize = 14 + MODES;
const MAX: usize = DOFS;
const TRACE: usize = CORE + 56;
// Extra nodal corrections are ordered axially. Their operator has half
// bandwidth seven; only the last CORE constraint/modal coordinates are dense.
fn first(i: usize, extra: usize) -> usize {
    if i < extra {
        i.saturating_sub(7)
    } else {
        0
    }
}

fn removal_order() -> [[usize; N + 1]; 4] {
    let mut order = [[CORE; N + 1]; 4];
    let mut candidates = [(0, 0); DOFS - CORE];
    let mut count = 0;
    for i in 1..N {
        for l in 0..4 {
            if (l == 0 || l == 3) && i % 8 == 0 {
                continue;
            }
            // Five well separated samples give an invertible restriction of
            // the five sine modes. Avoid counting them twice as nodal DOFs.
            if l == 1 && [8, 16, 32, 48, 56].contains(&i) {
                order[l][i] = DOFS;
                continue;
            }
            candidates[count] = (l, i);
            count += 1;
        }
    }
    let mut seed = 0x35ba62adu32;
    for i in (1..count).rev() {
        seed ^= seed << 13;
        seed ^= seed >> 17;
        seed ^= seed << 5;
        candidates.swap(i, seed as usize % (i + 1));
    }
    // First restore a common radial correction at each missing station.
    // Then add independent through-thickness corrections in shuffled order.
    let mut next = CORE + 1;
    let mut covered = [false; N];
    for stride in [4, 2, 1] {
        for &(l, i) in &candidates {
            if i % 8 != 0 && i % stride == 0 && !covered[i] {
                covered[i] = true;
                order[l][i] = next;
                next += 1;
            }
        }
    }
    for &(l, i) in &candidates {
        if order[l][i] == CORE {
            order[l][i] = next;
            next += 1;
        }
    }
    order
}
const W: [f64; 4] = [1. / 6., 1. / 3., 1. / 3., 1. / 6.];
const MASS: f64 = 1200. * THICKNESS * 1e-9 / (STEP * STEP);
const HOOP: f64 = MODULUS * THICKNESS * 1e-9 / (RADIUS * RADIUS);
const DX: f64 = LENGTH / N as f64;
const TENSION: f64 = 0.04 * 1e-9 / (DX * DX);
const RADIAL: f64 = MODULUS * 1e-9 / (THICKNESS / 3.);
fn damping() -> f64 {
    0.16 * (MASS * HOOP).sqrt()
}
fn axial(k: usize) -> f64 {
    HOOP + 4.
        * TENSION
        * (std::f64::consts::PI * k as f64 / (2 * N) as f64)
            .sin()
            .powi(2)
}
fn transform(sine: &[Row], u: &Row) -> Row {
    let mut out = ZERO;
    for k in 1..N {
        for i in 1..N {
            out[k] += sine[k][i] * u[i];
        }
    }
    out
}

// All 63 axial harmonics retained. Each four-row tridiagonal block
// is factored once and solved by forward and backward substitution.

struct Full {
    state: Field,
    old: Field,
}
impl Default for Full {
    fn default() -> Self {
        Self {
            state: [ZERO; 4],
            old: [ZERO; 4],
        }
    }
}
impl Full {
    fn advance(&mut self, sine: &[Row], inv: &Field, pressure: &Row) {
        let load = transform(sine, pressure);
        for k in 1..N {
            let mut prev = 0.;
            for p in 0..4 {
                let u = self.state[p][k];
                let rhs = W[p] * ((2. * MASS + damping()) * u - MASS * self.old[p][k]);
                self.old[p][k] = u;
                prev = (rhs + if p == 0 { load[k] } else { RADIAL * prev }) * inv[p][k];
                self.state[p][k] = prev;
            }
            for p in (0..3).rev() {
                self.state[p][k] += RADIAL * inv[p][k] * self.state[p + 1][k];
            }
        }
    }
}

// Reuse the maximum workspace across slider changes. Growing WASM memory
// would invalidate the browser's typed views into the MD and wall states.
struct Cms {
    n: usize,
    basis: Vec<Field>,
    order: [[usize; N + 1]; 4],
    nodes: [(usize, usize); MAX],
    mass: Vec<[f64; MAX]>,
    lower: Vec<[f64; MAX]>,
    state: [f64; MAX],
    old: [f64; MAX],
}
impl Cms {
    fn new() -> Self {
        Self {
            n: 0,
            order: removal_order(),
            nodes: [(0, 0); MAX],
            basis: vec![[ZERO; 4]; MAX],
            mass: vec![[0.; MAX]; MAX],
            lower: vec![[0.; MAX]; MAX],
            state: [0.; MAX],
            old: [0.; MAX],
        }
    }
    fn configure(&mut self, n: usize, sine: &[Row]) {
        self.n = n;
        self.state.fill(0.);
        self.old.fill(0.);
        let extra = n - CORE;
        let mut j = 0;
        for i in 1..N {
            for l in 0..4 {
                let threshold = self.order[l][i];
                if threshold > CORE && threshold <= n {
                    self.nodes[j] = (l, i);
                    self.basis[j] = [ZERO; 4];
                    if threshold <= TRACE {
                        // A piecewise-linear common correction between the
                        // nearest retained stations. Once every station is
                        // present these shapes have single-station support.
                        let active = |k: usize| k % 8 == 0 || self.order.iter().any(|r| r[k] <= n);
                        let a = (0..i).rev().find(|&k| active(k)).unwrap();
                        let b = (i + 1..=N).find(|&k| active(k)).unwrap();
                        let mut hat = ZERO;
                        for k in a..=i {
                            hat[k] = (k - a) as f64 / (i - a) as f64;
                        }
                        for k in i..=b {
                            hat[k] = (b - k) as f64 / (b - i) as f64;
                        }
                        self.basis[j] = [hat; 4];
                    } else {
                        self.basis[j][l][i] = 1.;
                    }
                    j += 1;
                }
            }
        }
        assert_eq!(j, extra);
        let intervals = 8;
        let ring = |j: usize| (N * j + intervals / 2) / intervals;
        for j in 1..intervals {
            let (a, b, c) = (ring(j - 1), ring(j), ring(j + 1));
            let mut surface = ZERO;
            for i in a..=b {
                surface[i] = (i - a) as f64 / (b - a) as f64;
            }
            for i in b..=c {
                surface[i] = (c - i) as f64 / (c - b) as f64;
            }
            // Static constraint modes: solve the coupled two-row interior
            // for one imposed surface trace, then reflect for the other.
            let s = transform(sine, &surface);
            let (mut near, mut far) = (ZERO, ZERO);
            for k in 1..N {
                let d = 2. * RADIAL + W[1] * axial(k);
                let f = RADIAL * s[k] / (d * d - RADIAL * RADIAL);
                near[k] = d * f;
                far[k] = RADIAL * f;
            }
            let u = transform(sine, &near);
            let v = transform(sine, &far);
            self.basis[extra + 2 * j - 2] = [surface, u, v, ZERO];
            self.basis[extra + 2 * j - 1] = [ZERO, v, u, surface];
        }
        // Lowest fixed-interface modes: both interior rows move in phase.
        for k in 1..=MODES {
            let shape = sine[k].map(|v| v * std::f64::consts::FRAC_1_SQRT_2);
            self.basis[n - MODES + k - 1] = [ZERO, shape, shape, ZERO];
        }
        // Project mass and stiffness and factor the effective operator.
        for i in 0..n {
            let b = &self.basis[i];
            let mut kb = [ZERO; 4];
            for l in 0..4 {
                for k in 1..N {
                    let u = b[l][k];
                    let mut f = W[l] * (HOOP * u + TENSION * (2. * u - b[l][k - 1] - b[l][k + 1]));
                    if l > 0 {
                        f += RADIAL * (u - b[l - 1][k]);
                    }
                    if l < 3 {
                        f += RADIAL * (u - b[l + 1][k]);
                    }
                    kb[l][k] = f;
                }
            }
            for j in first(i, extra)..=i {
                let (mut m, mut a) = (0., 0.);
                for l in 0..4 {
                    for k in 1..N {
                        let v = self.basis[j][l][k];
                        m += W[l] * v * b[l][k];
                        a += v * kb[l][k];
                    }
                }
                self.mass[i][j] = m;
                self.mass[j][i] = m;
                a += (MASS + damping()) * m;
                for k in first(i, extra).max(first(j, extra))..j {
                    a -= self.lower[i][k] * self.lower[j][k];
                }
                self.lower[i][j] = if i == j {
                    a.sqrt()
                } else {
                    a / self.lower[j][j]
                };
            }
        }
    }
    fn advance(&mut self, pressure: &Row) {
        let mut history = [0.; MAX];
        for i in 0..self.n {
            history[i] = (2. * MASS + damping()) * self.state[i] - MASS * self.old[i];
        }
        let extra = self.n - CORE;
        let rhs = &mut self.old;
        for i in 0..self.n {
            let mut f = 0.;
            if i < extra {
                let (_, k) = self.nodes[i];
                if self.n < TRACE {
                    for j in k.saturating_sub(7)..=(k + 7).min(N) {
                        f += pressure[j] * self.basis[i][0][j];
                    }
                } else {
                    f = pressure[k] * self.basis[i][0][k];
                }
                for j in first(i, extra)..extra.min(i + 8) {
                    f += self.mass[i][j] * history[j];
                }
                for j in extra..self.n {
                    f += self.mass[i][j] * history[j];
                }
            } else {
                for k in 1..N {
                    f += pressure[k] * self.basis[i][0][k];
                }
                for j in 0..self.n {
                    f += self.mass[i][j] * history[j];
                }
            }
            for j in first(i, extra)..i {
                f -= self.lower[i][j] * rhs[j];
            }
            rhs[i] = f / self.lower[i][i];
        }
        for i in (0..self.n).rev() {
            for j in i + 1..extra.min(i + 8) {
                rhs[i] -= self.lower[j][i] * rhs[j];
            }
            for j in extra.max(i + 1)..self.n {
                rhs[i] -= self.lower[j][i] * rhs[j];
            }
            rhs[i] /= self.lower[i][i];
        }
        std::mem::swap(&mut self.old, &mut self.state);
    }
}
pub struct System {
    sine: Vec<Row>,
    inv: Field,
    full: [Full; 2],
    cms: Cms,
    exact: bool,
}
impl System {
    pub fn new() -> Self {
        let mut sine = vec![ZERO; N];
        let mut inv = [ZERO; 4];
        for k in 1..N {
            for i in 1..N {
                sine[k][i] = (2. / N as f64).sqrt()
                    * (std::f64::consts::PI * (k * i) as f64 / N as f64).sin();
            }
            let mut prev = 0.;
            for l in 0..4 {
                let springs = if l == 0 || l == 3 { 1. } else { 2. };
                prev = 1.
                    / (W[l] * (MASS + damping() + axial(k)) + springs * RADIAL
                        - RADIAL * RADIAL * prev);
                inv[l][k] = prev;
            }
        }
        Self {
            sine,
            inv,
            full: Default::default(),
            cms: Cms::new(),
            exact: true,
        }
    }
    pub fn order(&self) -> *const usize {
        self.cms.order[0].as_ptr()
    }
    pub fn configure(&mut self, n: usize) {
        assert!((CORE..=DOFS).contains(&n));
        self.full = Default::default();
        self.exact = n == DOFS;
        if !self.exact {
            self.cms.configure(n, &self.sine);
        }
    }
    pub fn advance(&mut self, p: &Row, q: &Row) {
        self.full[0].advance(&self.sine, &self.inv, p);
        if self.exact {
            self.full[1].advance(&self.sine, &self.inv, q);
        } else {
            self.cms.advance(q);
        }
    }
    pub fn reconstruct(&self, fields: &mut [Field; 2]) {
        for l in 0..4 {
            fields[0][l] = transform(&self.sine, &self.full[0].state[l]);
            if self.exact {
                fields[1][l] = transform(&self.sine, &self.full[1].state[l]);
            } else {
                let row = &mut fields[1][l];
                row.fill(0.);
                for i in 0..self.cms.n {
                    for k in 1..N {
                        row[k] += self.cms.basis[i][l][k] * self.cms.state[i];
                    }
                }
            }
        }
    }
}

#[test]
fn static_constraints_balance_both_interior_rows() {
    let mut system = System::new();
    system.configure(CORE);
    for b in &system.cms.basis[..CORE - MODES] {
        for l in 1..=2 {
            for i in 1..N {
                let u = b[l][i];
                let axial = HOOP * u + TENSION * (2. * u - b[l][i - 1] - b[l][i + 1]);
                let residual = W[l] * axial + RADIAL * (2. * u - b[l - 1][i] - b[l + 1][i]);
                assert!(residual.abs() < 1e-7);
            }
        }
    }
}

#[test]
fn reduced_step_balances_projected_load_after_rank_changes() {
    let mut system = System::new();
    let load: Row = std::array::from_fn(|i| (i as f64 * 0.17).sin() * 1000.);
    for n in [251, 19, 45, 75, 250, 67, 138, 80, 251] {
        system.configure(n);
        system.advance(&load, &load);
        let mut fields = [[ZERO; 4]; 2];
        system.reconstruct(&mut fields);
        let u = &fields[1];
        let mut residual = [ZERO; 4];
        for l in 0..4 {
            for i in 1..N {
                let v = u[l][i];
                let mut r = W[l]
                    * ((MASS + damping() + HOOP) * v
                        + TENSION * (2. * v - u[l][i - 1] - u[l][i + 1]));
                if l > 0 {
                    r += RADIAL * (v - u[l - 1][i]);
                } else {
                    r -= load[i];
                }
                if l < 3 {
                    r += RADIAL * (v - u[l + 1][i]);
                }
                residual[l][i] = r;
            }
        }
        for shape in &system.cms.basis[..n] {
            let mut projection = 0.;
            for l in 0..4 {
                for i in 1..N {
                    projection += shape[l][i] * residual[l][i];
                }
            }
            assert!(
                projection.abs() < 1e-7,
                "rank {}, projected residual {}",
                n,
                projection
            );
        }
    }
}
