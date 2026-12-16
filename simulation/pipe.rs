// Pulsatile Stokes flow and one-way loading of an axisymmetric elastic wall.
use std::cell::RefCell;
struct Pod {
    basis: &'static [[f64; N]],
    decay: &'static [f64],
    drive: &'static [f64],
    init: &'static [f64],
}
include!("pod_data.rs");
#[path = "wall.rs"]
mod wall;
use self::wall::{Field, Row, System, DOFS, ZERO};

type Profile = [f64; N];
fn weight(i: usize) -> f64 {
    if i == 0 {
        1. / 6.
    } else {
        i as f64
    }
}
struct Fluid {
    full: Profile,
    reduced: Profile,
    inv: Profile,
    upper: Profile,
    states: [[f64; 4]; 4],
    tick: usize,
}
impl Fluid {
    fn new() -> Self {
        let mut f = Self {
            full: INITIAL,
            reduced: [0.; N],
            inv: [0.; N],
            upper: [0.; N],
            states: [[0.; 4]; 4],
            tick: 0,
        };
        for i in 0..N {
            let left = if i == 0 { 0. } else { DT * (i as f64 - 0.5) };
            let right = DT * (i as f64 + 0.5);
            f.inv[i] = 1.
                / (weight(i) / (N * N) as f64 + left + right - left * f.upper[i.saturating_sub(1)]);
            f.upper[i] = right * f.inv[i];
        }
        for (s, m) in f.states.iter_mut().zip(&MODELS) {
            s[..m.init.len()].copy_from_slice(m.init);
        }
        f
    }
    fn advance(&mut self, rank: usize) {
        let g = FORCE[self.tick];
        self.tick = (self.tick + 1) % STEPS;
        let mut prev = 0.;
        for i in 0..N {
            self.full[i] = (weight(i) / (N * N) as f64 * (self.full[i] + DT * g)
                + DT * (i as f64 - 0.5) * prev)
                * self.inv[i];
            prev = self.full[i];
        }
        for i in (0..N - 1).rev() {
            self.full[i] += self.upper[i] * self.full[i + 1];
        }
        // Keep every POD trajectory in phase when the slider changes.
        for (s, m) in self.states.iter_mut().zip(&MODELS) {
            for k in 0..m.init.len() {
                s[k] = m.decay[k] * s[k] + m.drive[k] * g;
            }
        }
        if rank > MODELS.len() {
            self.reduced = self.full;
            return;
        }
        self.reduced.fill(0.);
        for (b, a) in MODELS[rank - 1].basis.iter().zip(self.states[rank - 1]) {
            for i in 0..N {
                self.reduced[i] += b[i] * a;
            }
        }
    }
}

const RADIUS: f64 = 5e-7;
const THICKNESS: f64 = 75e-9;
const LENGTH: f64 = 4e-6;
const MODULUS: f64 = 8e6;
const STEP: f64 = DT * RADIUS * RADIUS / 1e-6;
const DENSITY: f64 = 1000.;
fn speed() -> f64 {
    (MODULUS * THICKNESS / (2. * DENSITY * RADIUS)).sqrt()
}
fn lag() -> f64 {
    LENGTH / (speed() * STEP * N as f64)
}

// Circular history of the travelling inlet profile, interpolated in time.
struct Line {
    profiles: Vec<Profile>,
    pressure: Vec<f64>,
    cursor: usize,
}
impl Line {
    fn new() -> Self {
        let size = (lag() * N as f64).ceil() as usize + 2;
        Self {
            profiles: vec![[0.; N]; size],
            pressure: vec![0.; size],
            cursor: 0,
        }
    }
    fn indices(&self, x: f64) -> (usize, usize, f64) {
        let delay = (N as f64 - x) * lag();
        let n = self.profiles.len();
        let a = (self.cursor + n - delay as usize) % n;
        (a, (a + n - 1) % n, delay.fract())
    }
    fn push(&mut self, u: &Profile) -> Row {
        self.cursor = (self.cursor + 1) % self.profiles.len();
        self.profiles[self.cursor] = *u;
        let mean: f64 = (0..N).map(|j| weight(j) * u[j]).sum();
        self.pressure[self.cursor] = DENSITY * speed() * 0.085 * 2. * mean / (N * N) as f64;
        let mut load = ZERO;
        for i in 1..N {
            let (a, b, f) = self.indices(i as f64);
            load[i] = self.pressure[a] * (1. - f) + self.pressure[b] * f;
        }
        load
    }
    fn velocity(&self, x: f64, r: f64) -> f64 {
        let (a, b, f) = self.indices(x);
        let sample = |j: usize| {
            if j >= N {
                0.
            } else {
                self.profiles[a][j] * (1. - f) + self.profiles[b][j] * f
            }
        };
        let j = r as usize;
        let u = sample(j);
        u + (sample(j + 1) - u) * r.fract()
    }
}
struct Pipe {
    fluid: Fluid,
    lines: [Line; 2],
    wall: System,
    rank: usize,
    fields: [Field; 2],
}
impl Pipe {
    fn new() -> Self {
        Self {
            fluid: Fluid::new(),
            lines: [Line::new(), Line::new()],
            wall: System::new(),
            rank: 2,
            fields: [[ZERO; 4]; 2],
        }
    }
    fn configure(&mut self, rank: usize, dofs: usize) {
        self.rank = rank;
        self.wall.configure(dofs);
        // The delay line is completely overwritten during settling.
        for l in &mut self.lines {
            l.pressure.fill(0.);
        }
        self.advance(4 * STEPS);
    }
    fn advance(&mut self, steps: usize) {
        for _ in 0..steps {
            self.fluid.advance(self.rank);
            let p = self.lines[0].push(&self.fluid.full);
            let q = self.lines[1].push(&self.fluid.reduced);
            self.wall.advance(&p, &q);
        }
        self.wall.reconstruct(&mut self.fields);
    }
    fn fluid_error(&self) -> f64 {
        let (mut sum, mut norm) = (0., 0.);
        for i in 0..=N {
            let (a, b, f) = self.lines[0].indices(i as f64);
            for j in 0..N {
                let sample = |l: &Line| l.profiles[a][j] * (1. - f) + l.profiles[b][j] * f;
                let u = sample(&self.lines[0]);
                let w = weight(j) * if i == 0 || i == N { 0.5 } else { 1. };
                sum += w * (u - sample(&self.lines[1])).powi(2);
                norm += w * u * u;
            }
        }
        (sum / norm).sqrt()
    }
    fn wall_error(&self) -> f64 {
        let (mut sum, mut norm) = (0., 0.);
        for p in [0, 3] {
            for i in 1..N {
                let u = self.fields[0][p][i];
                sum += (u - self.fields[1][p][i]).powi(2);
                norm += u * u;
            }
        }
        (sum / norm).sqrt()
    }
}

thread_local! {static PIPE:RefCell<Pipe>=RefCell::new(Pipe::new());}
#[no_mangle]
pub extern "C" fn pipe_configure(rank: usize, dofs: usize) -> *const f64 {
    PIPE.with_borrow_mut(|p| {
        p.configure(rank, dofs);
        p.fields[0][0].as_ptr()
    })
}
#[no_mangle]
pub extern "C" fn pipe_advance(n: usize) {
    PIPE.with_borrow_mut(|p| p.advance(n.min(STEPS)))
}
#[no_mangle]
pub extern "C" fn pipe_velocity(x: f64, r: f64) -> f64 {
    PIPE.with_borrow(|p| p.lines[(x < 32.) as usize].velocity(x, r.abs() * N as f64) / MAXIMUM)
}
#[no_mangle]
pub extern "C" fn pipe_fluid_error() -> f64 {
    PIPE.with_borrow(Pipe::fluid_error)
}
#[no_mangle]
pub extern "C" fn pipe_wall_error() -> f64 {
    PIPE.with_borrow(Pipe::wall_error)
}
#[no_mangle]
pub extern "C" fn pipe_dofs() -> usize {
    DOFS
}
#[no_mangle]
pub extern "C" fn pipe_steps() -> usize {
    STEPS
}
#[no_mangle]
pub extern "C" fn pipe_lag() -> f64 {
    lag()
}

// Thresholds for the retained nodal coordinates, indexed by radial row and station.
#[no_mangle]
pub extern "C" fn pipe_node_order() -> *const usize {
    PIPE.with_borrow(|p| p.wall.order())
}
