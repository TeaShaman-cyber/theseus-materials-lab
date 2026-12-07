// Standalone research projection, not a QE replacement or dependency.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct C(f64, f64);
impl std::ops::Add for C {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self(self.0 + b.0, self.1 + b.1)
    }
}
impl std::ops::Mul for C {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self(self.0 * b.0 - self.1 * b.1, self.0 * b.1 + self.1 * b.0)
    }
}
impl C {
    fn abs(self) -> f64 {
        self.0.hypot(self.1)
    }
    fn scale(self, x: f64) -> Self {
        Self(self.0 * x, self.1 * x)
    }
}
#[derive(Clone, Copy)]
struct Term {
    dbec: C,
    alpha: [C; 3],
    bb: C,
    u: [C; 3],
}
// One projector/atom/spin/perturbation contribution.
// Caller supplies the same phase * qgm and complex displacement as QE.
fn significant(u: [C; 3]) -> bool {
    u.iter().map(|x| x.abs()).sum::<f64>() >= 1e-12
}
fn dot(a: [C; 3], b: [C; 3]) -> C {
    (a[0] * b[0] + a[1] * b[1]) + a[2] * b[2]
}
fn original(terms: &[Term], sk: &[C], q: [f64; 3], fact: C) -> (C, Vec<C>) {
    assert_eq!(terms.len(), sk.len());
    let mut aux = C::default();
    let mut ort = Vec::new();
    for (&t, &s) in terms.iter().zip(sk) {
        let active = significant(t.u);
        let z = if active {
            t.dbec + dot(t.alpha, t.u)
        } else {
            t.dbec
        };
        if active {
            let a = (t.u[0].scale(q[0]) + t.u[1].scale(q[1])) + t.u[2].scale(q[2]);
            aux = aux + ((fact * t.bb) * a) * s;
        }
        aux = aux + z * s;
        ort.push(z);
    }
    (aux, ort)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn rnd(s: &mut u64) -> C {
        *s = s.wrapping_mul(6364136223846793005).wrapping_add(1);
        let a = ((*s >> 32) % 23) as f64 - 11.;
        *s = s.wrapping_mul(6364136223846793005).wrapping_add(1);
        C(a, ((*s >> 32) % 23) as f64 - 11.)
    }
    #[test]
    fn exact_integral_examples_and_zero_mask() {
        let mut seed = 81;
        for n in 0..21 {
            for _ in 0..20 {
                let t: Vec<_> = (0..n)
                    .map(|i| Term {
                        dbec: rnd(&mut seed),
                        alpha: std::array::from_fn(|_| rnd(&mut seed)),
                        bb: rnd(&mut seed),
                        u: if i % 3 == 0 {
                            [C::default(); 3]
                        } else {
                            std::array::from_fn(|_| rnd(&mut seed))
                        },
                    })
                    .collect();
                let sk: Vec<_> = (0..n).map(|_| rnd(&mut seed)).collect();
                let q = [2., -3., 5.];
                let f = C(0., -2.);
                assert_eq!(original(&t, &sk, q, f), project(&t, &sk, q, f));
            }
        }
    }
    #[test]
    fn near_threshold_and_complex_float() {
        let mut seed = 17;
        for scale in [0., 1e-14, 0.8e-12, 1.2e-12, 0.23] {
            let t: Vec<_> = (0..71)
                .map(|_| Term {
                    dbec: rnd(&mut seed).scale(0.13),
                    alpha: std::array::from_fn(|_| rnd(&mut seed).scale(0.07)),
                    bb: rnd(&mut seed).scale(0.031),
                    u: std::array::from_fn(|_| rnd(&mut seed).scale(scale)),
                })
                .collect();
            let sk: Vec<_> = (0..71).map(|_| rnd(&mut seed).scale(0.03)).collect();
            let a = original(&t, &sk, [0.13, -0.27, 0.48], C(0., -1.3));
            let b = project(&t, &sk, [0.13, -0.27, 0.48], C(0., -1.3));
            assert_eq!(a.1, b.1);
            let d = C(a.0 .0 - b.0 .0, a.0 .1 - b.0 .1);
            assert!(d.abs() <= 1e-12 * a.0.abs().max(1.));
        }
    }
    #[test]
    fn literal_threshold_boundary() {
        let term = Term {
            dbec: C(1., 2.),
            alpha: [C(2., 0.); 3],
            bb: C(3., 1.),
            u: [C(1e-12, 0.), C(0., 0.), C(0., 0.)],
        };
        let p = prepare(term, C(0., -1.));
        assert_ne!(p.z, term.dbec);
        let mut below = term;
        below.u[0] = C(0.999e-12, 0.);
        let p = prepare(below, C(0., -1.));
        assert_eq!(p.z, below.dbec);
        assert_eq!(p.w, [C::default(); 3]);
    }
}

// Prepared coefficients depend on projector/atom/spin/perturbation, not G.
struct Prepared {
    z: C,
    w: [C; 3],
}
fn prepare(t: Term, fact: C) -> Prepared {
    if significant(t.u) {
        Prepared {
            z: t.dbec + dot(t.alpha, t.u),
            w: t.u.map(|u| (fact * t.bb) * u),
        }
    } else {
        Prepared {
            z: t.dbec,
            w: [C::default(); 3],
        }
    }
}
fn project(terms: &[Term], sk: &[C], q: [f64; 3], fact: C) -> (C, Vec<C>) {
    assert_eq!(terms.len(), sk.len());
    let coeff: Vec<_> = terms.iter().map(|&t| prepare(t, fact)).collect();
    (evaluate(&coeff, sk, q), coeff.iter().map(|p| p.z).collect())
}
fn evaluate(coeff: &[Prepared], sk: &[C], q: [f64; 3]) -> C {
    assert_eq!(coeff.len(), sk.len());
    let mut z = C::default();
    let mut w = [C::default(); 3];
    for (p, &s) in coeff.iter().zip(sk) {
        z = z + s * p.z;
        for (sum, c) in w.iter_mut().zip(p.w) {
            *sum = *sum + s * c;
        }
    }
    ((z + w[0].scale(q[0])) + w[1].scale(q[1])) + w[2].scale(q[2])
}

#[test]
fn reuse_across_g_vectors() {
    let t = [
        Term {
            dbec: C(1., 2.),
            alpha: [C(2., -1.); 3],
            bb: C(3., 1.),
            u: [C(1., 1.); 3],
        },
        Term {
            dbec: C(-2., 3.),
            alpha: [C(1., 1.); 3],
            bb: C(1., 0.),
            u: [C::default(); 3],
        },
    ];
    let f = C(0., -2.);
    let coefficients: Vec<_> = t.iter().map(|&x| prepare(x, f)).collect();
    for g in 0..257 {
        let q = [g as f64, 1. - g as f64, -2.];
        let sk = [C(1., g as f64), C(-1., 2.)];
        assert_eq!(original(&t, &sk, q, f).0, evaluate(&coefficients, &sk, q));
    }
}
