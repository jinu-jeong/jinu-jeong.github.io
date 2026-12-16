use std::convert::TryInto;
// Water COM beads. Units follow Differentiable_GLE v2 (A, kcal/mol, 1–3 fs integration).
// The reduced periodic cell uses an FCC start and linear force interpolation.
use std::cell::RefCell;
const N: usize = 256;
const D: usize = 3 * N;
const BOX: f32 = 19.7;
// Keep a 1 fs time grid for the trained noise and friction kernels even
// during live changes to the integration step.
const TAPS: usize = 1000;
const DATA: &[u8; 9800] = include_bytes!("water.bin");
fn coeff(i: usize) -> f32 {
    f32::from_le_bytes(DATA[i * 4..i * 4 + 4].try_into().unwrap())
}
struct Fluid {
    x: [f32; D],
    v: [f32; D],
    a: [f32; D],
    seed: u32,
    history: Vec<[f32; D]>,
    noise: Vec<[f32; D]>,
    weights: [u8; TAPS],
    step_fs: usize,
    tick: usize,
}
impl Fluid {
    fn uniform(&mut self) -> f32 {
        let mut x = self.seed;
        x ^= x << 13;
        x ^= x >> 17;
        x ^= x << 5;
        self.seed = x;
        ((x >> 8) as f32 + 0.5) / 16777216.
    }
    fn gaussian(&mut self) -> [f32; 2] {
        let r = (-2. * self.uniform().ln()).sqrt();
        let (s, c) = (std::f32::consts::TAU * self.uniform()).sin_cos();
        [r * c, r * s]
    }
    fn new() -> Self {
        let mut m = Self {
            x: [0.; D],
            v: [0.; D],
            a: [0.; D],
            seed: 7431,
            history: vec![[0.; D]; TAPS],
            noise: vec![[0.; D]; TAPS],
            weights: [0; TAPS],
            step_fs: 2,
            tick: 0,
        };
        for i in 0..N {
            for k in 0..3 {
                let offset = if i % 4 == 0 || i % 4 == k + 1 {
                    0.25
                } else {
                    0.75
                };
                m.x[i * 3 + k] = BOX * ((i / (4usize.pow(k as u32 + 1)) % 4) as f32 + offset) / 4.;
            }
        }
        for j in (0..D).step_by(2) {
            let z = m.gaussian();
            for k in 0..2 {
                m.v[j + k] = z[k] * (0.001987191f32 * 300. / 18.).sqrt();
            }
        }
        m.acceleration();
        m
    }
    fn acceleration(&mut self) {
        self.a.fill(0.);
        for i in (0..D).step_by(3) {
            for j in (0..i).step_by(3) {
                let d: [f32; 3] = std::array::from_fn(|k| {
                    let x = self.x[i + k] - self.x[j + k];
                    if x > BOX / 2. {
                        x - BOX
                    } else if x < -BOX / 2. {
                        x + BOX
                    } else {
                        x
                    }
                });
                let r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
                if r2 >= 81. {
                    continue;
                }
                let r = r2.sqrt().max(0.0005);
                let t = (r - 0.0005) * 449. / 8.9995;
                let p = (t as usize).min(448);
                let a = (coeff(p) + (t - p as f32) * (coeff(p + 1) - coeff(p))) / (18. * r);
                for k in 0..3 {
                    self.a[i + k] += a * d[k];
                    self.a[j + k] -= a * d[k];
                }
            }
        }
    }
    fn step(&mut self) {
        let dt = self.step_fs as f32 / 48.88821;
        // New independent white noise for each fs. Keep one velocity sample
        // with its integration weight at the beginning of each interval.
        for phase in 0..self.step_fs {
            let index = (self.tick + phase) % TAPS;
            for i in (0..D).step_by(2) {
                let z = self.gaussian();
                self.noise[index][i..i + 2].copy_from_slice(&z);
            }
        }
        let slot = self.tick % TAPS;
        self.history[slot] = self.v;
        self.weights[slot] = self.step_fs as u8;
        let end = (slot + self.step_fs - 1) % TAPS;
        for i in 0..D {
            self.v[i] += 0.5 * dt * self.a[i];
            self.x[i] = (self.x[i] + dt * self.v[i]).rem_euclid(BOX);
        }
        self.acceleration();
        let mut bath = [0f32; D];
        for lag in 0..TAPS.min(self.tick + self.step_fs) {
            let noise = &self.noise[(end + TAPS - lag) % TAPS];
            let h = coeff(450 + lag);
            let j = (slot + TAPS - lag) % TAPS;
            if self.weights[j] != 0 && lag <= self.tick {
                let v = &self.history[j];
                let k = self.weights[j] as f32 * coeff(1450 + lag);
                for i in 0..D {
                    bath[i] += h * noise[i] - k * v[i];
                }
            } else {
                for i in 0..D {
                    bath[i] += h * noise[i];
                }
            }
        }
        for i in 0..D {
            self.v[i] += dt * (0.5 * self.a[i] + bath[i]);
        }
        // Clear gaps after convolution so even the oldest valid sample
        // remains available at the beginning of a 3 fs interval.
        for phase in 1..self.step_fs {
            self.weights[(slot + phase) % TAPS] = 0;
        }
        self.tick += self.step_fs;
    }
}
thread_local! {static CG:RefCell<Fluid>=RefCell::new(Fluid::new());}
#[no_mangle]
pub extern "C" fn set_cg_dt(fs: usize) {
    CG.with_borrow_mut(|m| m.step_fs = fs.clamp(1, 3));
}
#[no_mangle]
pub extern "C" fn cg_step(n: usize) -> *const f32 {
    CG.with_borrow_mut(|m| {
        for _ in 0..n.min(100) {
            m.step()
        }
        m.x.as_ptr()
    })
}
#[no_mangle]
pub extern "C" fn cg_box() -> f32 {
    BOX
}
#[no_mangle]
pub extern "C" fn cg_count() -> usize {
    N
}
#[test]
fn bulk_water() {
    let mut m = Fluid::new();
    let mut elapsed = 0;
    for step in [1, 3, 2] {
        m.step_fs = step;
        let mut mean = 0.;
        for t in 0..2200 {
            m.step();
            if t >= 1200 {
                mean +=
                    m.v.iter().map(|x| x * x).sum::<f32>() * 18. / (D as f32 * 0.001987191) / 1000.;
            }
        }
        elapsed += step * 2200;
        assert_eq!(m.tick, elapsed);
        assert!(m.x.iter().all(|x| (0.0..BOX).contains(x)));
        println!("CG dt {step} fs mean {mean} K");
        assert!((240.0..360.0).contains(&mean));
    }
}
