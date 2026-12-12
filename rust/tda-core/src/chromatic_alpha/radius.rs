//! Active largest colours of a minimum enclosing stack. The centre is the
//! orthogonal projection of an active site onto the equal-distance flat.
use super::arithmetic::{cross, diff, dot, Number, Vector};
use super::mosaic::{constraints, Pair};
use super::Cloud;
use crate::geometry::exact_int::round_quotient;

struct Centre<N> {
    x: Vector<N>,
    den: N,
}

fn projection<N: Number>(
    point: impl Fn(u32) -> Vector<N>,
    origin: u32,
    pairs: &[Pair],
) -> Centre<N> {
    let o = point(origin);
    let mut n: [Vector<N>; 3] = Default::default();
    let mut h: [N; 3] = Default::default();
    for (k, &(a, b)) in pairs.iter().enumerate() {
        let p = diff(&point(a), &o);
        let q = diff(&point(b), &o);
        n[k] = diff(&point(b), &point(a));
        let sum = std::array::from_fn(|i| p[i].plus(&q[i]));
        h[k] = dot(&n[k], &sum);
    }
    let (basis, volume): ([Vector<N>; 3], N) = match pairs.len() {
        0 => {
            return Centre {
                x: Default::default(),
                den: N::one(),
            }
        }
        1 => (
            [n[0].clone(), Default::default(), Default::default()],
            dot(&n[0], &n[0]),
        ),
        2 => {
            let normal = cross(&n[0], &n[1]);
            (
                [
                    cross(&n[1], &normal),
                    cross(&normal, &n[0]),
                    Default::default(),
                ],
                dot(&normal, &normal),
            )
        }
        3 => {
            let a = cross(&n[1], &n[2]);
            let vol = dot(&n[0], &a);
            ([a, cross(&n[2], &n[0]), cross(&n[0], &n[1])], vol)
        }
        _ => unreachable!(),
    };
    Centre {
        x: std::array::from_fn(|j| {
            (0..pairs.len())
                .map(|k| basis[k][j].times(&h[k]))
                .reduce(|a, b| a.plus(&b))
                .unwrap()
        }),
        den: volume.plus(&volume),
    }
}

impl<N: Number> Centre<N> {
    // Sign of distance(b)^2 - distance(a)^2, multiplied by den^2.
    fn side(&self, p: impl Fn(u32) -> Vector<N>, o: u32, a: u32, b: u32) -> N {
        let pa = diff(&p(a), &p(o));
        let pb = diff(&p(b), &p(o));
        let offset = std::array::from_fn(|j| {
            pa[j]
                .plus(&pb[j])
                .times(&self.den)
                .minus(&self.x[j].plus(&self.x[j]))
        });
        dot(&diff(&p(b), &p(a)), &offset).times(&self.den)
    }
}

impl Cloud {
    fn candidate(
        &self,
        key: &[u32],
        reps: &[u32],
        mask: usize,
        pairs: &[Pair],
        check_empty: bool,
    ) -> Option<f64> {
        let origin = reps[mask.trailing_zeros() as usize];
        let p = |i| self.approx(i);
        let exact = |i| self.exact(i);
        let c = projection(p, origin, pairs);
        let fallback = std::cell::OnceCell::new();
        let exact_c = || fallback.get_or_init(|| projection(exact, origin, pairs));
        if c.den.sign().is_none() && exact_c().den.is_zero() {
            return None;
        }
        let side = |a, b| {
            c.side(p, origin, a, b)
                .sign()
                .unwrap_or_else(|| exact_c().side(exact, origin, a, b).signum())
        };
        // Every inactive colour must fit inside the active outer sphere.
        for (i, &a) in reps.iter().enumerate() {
            if mask & (1 << i) == 0 && side(origin, a) > 0 {
                return None;
            }
            if check_empty
                && self.candidate_blocks(a, false).any(|(sites, bounds)| {
                    if let Some(bounds) = bounds {
                        let point = |i| if i == super::END { bounds } else { p(i) };
                        if c.side(point, origin, a, super::END).sign() == Some(1) {
                            return false;
                        }
                    }
                    sites.iter().any(|&b| !key.contains(&b) && side(a, b) < 0)
                })
            {
                return None;
            }
        }
        let r = dot(&c.x, &c.x);
        let den = c.den.times(&c.den);
        let value = r.v / den.v;
        if (2. * f64::MIN_POSITIVE..f64::MAX / 2.).contains(&value)
            && r.err < r.v * 1e-14
            && den.err < den.v * 1e-14
        {
            if self.unit == 0 {
                return Some(value);
            }
            let original = libm::scalbn(value, 2 * self.unit);
            if original.is_normal() {
                return Some(original);
            }
            // Round once on the original grid at underflow and overflow.
        }
        let c = exact_c();
        Some(round_quotient(
            &dot(&c.x, &c.x),
            &c.den.mul(&c.den),
            2 * (self.exponent + i64::from(self.unit)),
        ))
    }

    pub(super) fn birth(&self, key: &[u32], mut upper: f64, top: bool) -> f64 {
        if key.len() == 1 {
            return 0.;
        }
        let mut sites = [0; 4];
        let mut pairs = [(0, 0); 4];
        let (reps, count) = constraints(key, &self.colors, &mut sites, &mut pairs);
        // With one site of each colour, a single active site gives a
        // zero-radius stack. It contains the simplex exactly when all its
        // positions coincide. Other single-site masks cannot lower the bound.
        if count == 0
            && reps
                .iter()
                .all(|&i| self.points[i as usize] == self.points[key[0] as usize])
        {
            return 0.;
        }
        for mask in 1usize..1 << reps.len() {
            let active = mask.count_ones() as usize;
            if (count == 0 && active == 1) || count + active - 1 > self.dim {
                continue;
            }
            let origin = reps[mask.trailing_zeros() as usize];
            let mut n = count;
            for (i, &r) in reps.iter().enumerate() {
                if mask & (1 << i) != 0 && r != origin {
                    pairs[n] = (origin, r);
                    n += 1;
                }
            }
            if let Some(r) = self.candidate(key, reps, mask, &pairs[..n], !top && count < self.dim)
            {
                upper = upper.min(r);
            }
        }
        upper
    }
}
