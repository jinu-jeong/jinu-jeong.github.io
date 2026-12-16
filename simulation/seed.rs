// Transient geometric bias. This is not a phase or freezing criterion.
use super::{mass, Model, BOX, N};
const RELEASE: usize = 1200;
type V = [f64; 3];
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[derive(Clone)]
pub(super) struct Seed {
    pub ids: [u32; 5],
    pub age: usize,
}
impl Seed {
    pub const fn off() -> Self {
        Self {
            ids: [0; 5],
            age: RELEASE + 1,
        }
    }
    pub fn strength(&self) -> f64 {
        let t = self.age as f64;
        (t / 180.).min((RELEASE as f64 - t) / 400.).clamp(0., 1.)
    }
}
impl Model {
    fn bond(&self, i: usize, j: usize) -> V {
        std::array::from_fn(|k| {
            let d = self.x[j][k] - self.x[i][k];
            d - BOX * (d / BOX).round()
        })
    }
    fn nearest(&self, i: usize) -> [u32; 5] {
        let mut ids = [i as u32; 5];
        let mut dist = [f64::INFINITY; 4];
        for j in (0..N).step_by(3) {
            if i == j {
                continue;
            }
            let d = self.bond(i, j);
            let r = dot(d, d);
            if let Some(p) = dist.iter().position(|&x| r < x) {
                for k in (p + 1..4).rev() {
                    dist[k] = dist[k - 1];
                    ids[k + 1] = ids[k];
                }
                dist[p] = r;
                ids[p + 1] = j as u32;
            }
        }
        ids
    }
    fn order(&self, ids: [u32; 5]) -> f64 {
        let mut q = 1.;
        for a in 1..5 {
            let v = self.bond(ids[0] as usize, ids[a] as usize);
            for b in 1..a {
                let w = self.bond(ids[0] as usize, ids[b] as usize);
                let c = dot(v, w) / (dot(v, v) * dot(w, w)).sqrt();
                q -= 0.375 * (c + 1. / 3.).powi(2);
            }
        }
        q
    }
    pub fn begin_seed(&mut self) {
        // Favor a cluster near the middle of the primary image.
        let mut best = f64::INFINITY;
        for i in (0..N).step_by(3) {
            let ids = self.nearest(i);
            let score = ids
                .iter()
                .map(|&j| {
                    self.x[j as usize]
                        .iter()
                        .map(|x| (x - 0.5).powi(2))
                        .sum::<f64>()
                })
                .sum::<f64>();
            if score < best {
                best = score;
                self.seed = Seed { ids, age: 0 };
            }
        }
        // A single local quench preserves cluster momentum and bond velocities.
        for k in 0..3 {
            let mut momentum = 0.;
            let mut total = 0.;
            for o in self.seed.ids {
                for j in o as usize..o as usize + 3 {
                    momentum += mass(j) * self.v[j][k];
                    total += mass(j);
                }
            }
            let mean = momentum / total;
            for o in self.seed.ids {
                for j in o as usize..o as usize + 3 {
                    self.v[j][k] = mean + 0.55 * (self.v[j][k] - mean);
                }
            }
        }
        self.forces();
    }
    pub fn bias(&mut self) {
        let s = self.seed.strength();
        if s == 0. {
            return;
        }
        let ids = self.seed.ids;
        let o = ids[0] as usize;
        for a in 1..5 {
            let i = ids[a] as usize;
            let v = self.bond(o, i);
            let r = dot(v, v).sqrt();
            // Harmonic first shell and angular penalty (cos theta + 1/3)^2.
            for k in 0..3 {
                let f = s * 3000. * (0.278 / r - 1.) * v[k];
                self.f[i][k] += f;
                self.f[o][k] -= f;
            }
            for b in 1..a {
                let j = ids[b] as usize;
                let w = self.bond(o, j);
                let h = dot(w, w).sqrt();
                let c = dot(v, w) / (r * h);
                let lambda = -s * 150. * (c + 1. / 3.);
                for k in 0..3 {
                    let fi = lambda * (w[k] / (r * h) - c * v[k] / (r * r));
                    let fj = lambda * (v[k] / (r * h) - c * w[k] / (h * h));
                    self.f[i][k] += fi;
                    self.f[j][k] += fj;
                    self.f[o][k] -= fi + fj;
                }
            }
        }
    }
}
#[no_mangle]
pub extern "C" fn seed_ids() -> *const u32 {
    super::SIM.with_borrow(|m| m.seed.ids.as_ptr())
}
#[no_mangle]
pub extern "C" fn seed_age() -> usize {
    super::SIM.with_borrow(|m| m.seed.age)
}
#[no_mangle]
pub extern "C" fn reseed() {
    super::SIM.with_borrow_mut(|m| {
        if m.target < 273.15 && m.seed.age >= RELEASE {
            m.begin_seed()
        }
    })
}
#[no_mangle]
pub extern "C" fn local_order() -> f64 {
    super::SIM.with_borrow(|m| m.order(m.nearest(m.seed.ids[0] as usize)))
}
#[no_mangle]
pub extern "C" fn mean_order() -> f64 {
    super::SIM.with_borrow(|m| {
        (0..N)
            .step_by(3)
            .map(|i| m.order(m.nearest(i)))
            .sum::<f64>()
            / (N / 3) as f64
    })
}
#[test]
fn assist() {
    let mut m = Model::new();
    m.init();
    for _ in 0..2000 {
        m.step();
    }
    let momentum = |m: &Model, k: usize| (0..N).map(|i| mass(i) * m.v[i][k]).sum::<f64>();
    let old = m.clone();
    m.target = 260.;
    m.begin_seed();
    for k in 0..3 {
        assert!((momentum(&m, k) - momentum(&old, k)).abs() < 1e-10);
    }
    for _ in 0..800 {
        m.step();
    }
    println!("restrained q {}", m.order(m.seed.ids));
    assert!(m.order(m.seed.ids)>0.8);
    for _ in 0..400 {
        m.step();
    }
    assert_eq!(m.seed.strength(), 0.);
    let force = m.f;
    m.seed = Seed::off();
    m.forces();
    assert_eq!(force, m.f);
}
