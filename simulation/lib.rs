mod pipe;
mod cg;
mod seed;
// Units: nm, ps, u.
const N: usize = 33 * 3;
const BOX: f64 = 1.;
const DT: f64 = 0.001; // 1 fs
const THERMOSTAT_TAU: f64 = 0.100; // 100 fs
const SIGMA: f64 = 0.315;
const EPS: f64 = 0.65;
const OH: f64 = 0.09572;
const HH: f64 = 0.15139;
fn mass(i: usize) -> f64 {
    if i % 3 == 0 {
        15.999
    } else {
        1.008
    }
}
fn charge(i: usize) -> f64 {
    if i % 3 == 0 {
        -0.834
    } else {
        0.417
    }
}
type Atoms = [[f64; 3]; N];
#[derive(Clone)]
struct Model {
    seed: seed::Seed,
    target: f64,
    xi: f64,
    x: Atoms,
    v: Atoms,
    f: Atoms,
}
impl Model {
    const fn new() -> Self {
        Self {
            seed: seed::Seed::off(),
            target: 300.,
            xi: 0.,
            x: [[0.; 3]; N],
            v: [[0.; 3]; N],
            f: [[0.; 3]; N],
        }
    }
    fn init(&mut self) {
        *self = Self::new();
        let mut seed = 12345u32;
        for i in 0..N / 3 {
            let o = 3 * i;
            // 32 FCC sites and one octahedral interstitial in 1 nm³.
            self.x[o] = if i == 32 {
                [0.375; 3]
            } else {
                std::array::from_fn(|k| {
                    let offset = if i % 4 == 0 || i % 4 == k + 1 {
                        0.125
                    } else {
                        0.375
                    };
                    0.5 * ((i >> (2 + k)) & 1) as f64 + offset
                })
            };
            let a = (i as f64 * 2.4).sin_cos();
            for j in 1..3 {
                self.x[o + j] = self.x[o];
                self.x[o + j][i % 3] += if j == 1 { HH / 2. } else { -HH / 2. };
                let h = (OH * OH - HH * HH / 4.).sqrt();
                self.x[o + j][(i + 1) % 3] += a.0 * h;
                self.x[o + j][(i + 2) % 3] += a.1 * h;
            }
            for k in 0..3 {
                seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                for j in 0..3 {
                    self.v[o + j][k] = 1.5 * (seed as f64 / u32::MAX as f64 - 0.5);
                }
            }
        }
        // Remove center-of-mass drift in the periodic cell.
        for k in 0..3 {
            let drift =
                (0..N).map(|i| mass(i) * self.v[i][k]).sum::<f64>() / (0..N).map(mass).sum::<f64>();
            for v in &mut self.v {
                v[k] -= drift;
            }
        }
        self.scale((self.target / self.temp()).sqrt());
        self.forces();
    }
    fn temp(&self) -> f64 {
        // 99 atoms, 66 bond constraints; 3 center-of-mass constraints.
        let twice_ke: f64 = self
            .v
            .iter()
            .enumerate()
            .map(|(i, v)| mass(i) * v.iter().map(|a| a * a).sum::<f64>())
            .sum();
        twice_ke / ((3 * N - 2 * N / 3 - 3) as f64 * 0.008314462618)
    }
    fn scale(&mut self, f: f64) {
        for v in &mut self.v {
            for a in v {
                *a *= f;
            }
        }
    }
    fn thermostat(&mut self) {
        // Symmetric Nose-Hoover half-step, water only.
        let gain = DT * 0.25 / THERMOSTAT_TAU.powi(2);
        self.xi += gain * (self.temp() / self.target - 1.);
        self.scale((-0.5 * DT * self.xi).exp());
        self.xi += gain * (self.temp() / self.target - 1.);
    }
    fn forces(&mut self) {
        self.f = [[0.; 3]; N];

        for i in 0..N {
            for j in 0..i {
                let d: [f64; 3] = std::array::from_fn(|k| {
                    let dx = self.x[i][k] - self.x[j][k];
                    dx - BOX * (dx / BOX).round_ties_even()
                });
                let r2 = d.iter().map(|x| x * x).sum::<f64>();
                // O-H distances are constrained. H-H spring allows angle bending.
                let scale = if i / 3 == j / 3 {
                    if j % 3 == 0 {
                        continue;
                    }
                    65000. * (HH / r2.sqrt() - 1.)
                } else {
                    // Conducting reaction field, cutoff at half the cell length.
                    let rc = BOX * 0.5;
                    if r2 >= rc * rc {
                        continue;
                    }
                    let mut force = 138.93546
                        * charge(i)
                        * charge(j)
                        * (1. / (r2 * r2.sqrt()) - 1. / rc.powi(3));
                    if i % 3 == 0 && j % 3 == 0 {
                        let a = (SIGMA * SIGMA / r2).powi(3);
                        force += 24. * EPS * a * (2. * a - 1.) / r2;
                    }
                    force
                };
                for k in 0..3 {
                    self.f[i][k] += scale * d[k];
                    self.f[j][k] -= scale * d[k];
                }
            }
        }
        self.bias();
    }
    fn kick(&mut self) {
        for i in 0..N {
            for k in 0..3 {
                self.v[i][k] += 0.5 * DT * self.f[i][k] / mass(i);
            }
        }
    }
    // RATTLE: position corrections along old bonds, then project the
    // final velocities onto the tangent space of the new constraints.
    fn constrain(&mut self, old: Option<&Atoms>) {
        for o in (0..N).step_by(3) {
            for _ in 0..12 {
                let mut done = true;
                for h in [o + 1, o + 2] {
                    let r: [f64; 3] = std::array::from_fn(|k| self.x[h][k] - self.x[o][k]);
                    let b = old.map_or(r, |x| std::array::from_fn(|k| x[h][k] - x[o][k]));
                    let err = if old.is_some() {
                        (r.iter().map(|v| v * v).sum::<f64>() - OH * OH) * 0.5
                    } else {
                        (0..3).map(|k| r[k] * (self.v[h][k] - self.v[o][k])).sum()
                    };
                    if err.abs() < 1e-13 {
                        continue;
                    }
                    done = false;
                    let dot = (0..3).map(|k| r[k] * b[k]).sum::<f64>();
                    let lambda = err / (dot * (1. / mass(o) + 1. / mass(h)));
                    for (i, sign) in [(o, 1.), (h, -1.)] {
                        for k in 0..3 {
                            let correction = sign * lambda * b[k] / mass(i);
                            if old.is_some() {
                                self.x[i][k] += correction;
                                self.v[i][k] += correction / DT;
                            } else {
                                self.v[i][k] += correction;
                            }
                        }
                    }
                }
                if done {
                    break;
                }
            }
        }
    }
    fn step(&mut self) {
        self.thermostat();
        let old = self.x;
        self.kick();
        for i in 0..N {
            for k in 0..3 {
                self.x[i][k] += DT * self.v[i][k];
            }
        }
        self.constrain(Some(&old));
        // Wrap each molecule as a group to preserve both bonds.
        for molecule in self.x.chunks_exact_mut(3) {
            for k in 0..3 {
                let shift = BOX * (molecule[0][k] / BOX).floor();
                for atom in molecule.iter_mut() {
                    atom[k] -= shift;
                }
            }
        }
        if self.seed.age < 1200 {
            self.seed.age += 1;
        }
        self.forces();
        self.kick();
        self.constrain(None);
        self.thermostat();
    }
}
use std::cell::RefCell;
thread_local! {static SIM:RefCell<Model>=const{RefCell::new(Model::new())};}
#[no_mangle]
pub extern "C" fn init() {
    SIM.with_borrow_mut(Model::init)
}
#[no_mangle]
pub extern "C" fn set_temperature(kelvin: u32) {
    SIM.with_borrow_mut(|m| {
        let old = m.target;
        m.target = kelvin.clamp(250, 400) as f64;
        if old >= 273.15 && m.target < 273.15 {
            m.begin_seed();
        }
        if old < 273.15 && m.target >= 273.15 {
            m.seed = seed::Seed::off();
            m.forces();
        }
    });
}
// Return the sum so the UI can exclude warm-up and weight every step equally.
#[no_mangle]
pub extern "C" fn advance(n: usize) -> f64 {
    SIM.with_borrow_mut(|m| {
        let mut sum = 0.;
        for _ in 0..n.min(1000) {
            m.step();
            sum += m.temp();
        }
        sum
    })
}
#[no_mangle]
pub extern "C" fn atoms() -> *const [f64; 3] {
    SIM.with_borrow(|m| m.x.as_ptr())
}
#[no_mangle]
pub extern "C" fn count() -> usize {
    N
}
#[test]
fn stability() {
    let mut m = Model::new();
    m.init();

    for _ in 0..120000 {
        m.step();
        for i in (0..N).step_by(3) {
            assert!(m.x[i].iter().all(|v| (0.0..BOX).contains(v)));
            for j in 1..3 {
                let r = (0..3)
                    .map(|k| (m.x[i][k] - m.x[i + j][k]).powi(2))
                    .sum::<f64>()
                    .sqrt();
                assert!((r - OH).abs() < 1e-10);
            }
        }
    }
}
#[test]
fn periodic_forces() {
    let mut m = Model::new();
    m.init();
    let f = m.f;
    for atom in &mut m.x[..3] {
        atom[0] += BOX;
    }
    m.forces();
    for i in 0..N {
        for k in 0..3 {
            assert!((f[i][k] - m.f[i][k]).abs() < 1e-8);
        }
    }
}
#[test]
fn cumulative_readout() {
    init();
    advance(1000);
    advance(1000);
    let mut reference = Model::new();
    reference.init();
    for _ in 0..2000 {
        reference.step();
    }
    let mut sum = 0.;
    for _ in 0..40 {
        reference.step();
        sum += reference.temp();
    }
    let measured: f64 = (0..10).map(|_| advance(4)).sum();
    assert!((measured / 40. - sum / 40.).abs() < 1e-10);
}
#[test]
fn temperature_average() {
    let mut m = Model::new();
    m.init();
    assert!((m.temp() - 300.).abs() < 1e-8);
    let mut sum = 0.;
    for t in 0..120000 {
        m.step();
        if t >= 20000 {
            sum += m.temp();
        }
    }
    let avg = sum / 100000.;
    println!("water mean {avg} K");
    assert!((avg - 300.).abs() < 3.);
}

#[test]
fn temperature_changes() {
    init();
    for k in [250, 400, 300] {
        set_temperature(k);
        for _ in 0..4 {
            advance(1000);
        }
        let avg = (0..10).map(|_| advance(1000)).sum::<f64>() / 10000.;
        println!("AA target {k} mean {avg}");
        assert!((avg - k as f64).abs() < 5.);
    }
}
