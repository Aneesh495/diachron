//! Substitution models for cognate-class evolution.
//!
//! The observable at a (language, concept) cell, after the character transform,
//! is a discrete state. Diachron uses two model families:
//!
//! * **Binary presence/absence** of a cognate class, with asymmetric gain and
//!   loss rates. This is the workhorse for "does language L belong to cognate
//!   class K for this concept". Gain is the birth of a new form in a lineage;
//!   loss is its replacement. Gain is typically rarer than loss, so the rates
//!   are kept distinct and both are inferred.
//!
//! * **General k-state** with an equilibrium distribution and a single exchange
//!   rate (a Felsenstein-81-style parameterization), used when a concept's forms
//!   are modeled as competing classes rather than independent binary characters.
//!
//! All rate matrices are built so that rows sum to zero and the process has the
//! stated stationary distribution. Time is in the clock's rate units; branch
//! lengths carry the calendar scaling elsewhere.

use crate::eigen::{normalized_generator, ReversibleModel};
use crate::linalg::{expm, Mat};

/// A substitution model exposes its state count, stationary distribution, and a
/// transition probability matrix over a branch of a given length.
pub trait SubstModel {
    fn n_states(&self) -> usize;
    fn stationary(&self) -> Vec<f64>;
    /// P(t): row i, column j is P(end = j | start = i) over branch length t.
    fn transition(&self, t: f64) -> Mat;
    /// Transition under a multiplicative site-rate category.
    fn transition_scaled(&self, t: f64, rate: f64) -> Mat {
        self.transition(t * rate)
    }
    /// The instantaneous rate matrix Q (rows sum to zero).
    fn rate_matrix(&self) -> Mat;
}

/// Reversible exchangeability model with an explicit expected event rate.
pub struct Gtr {
    model: ReversibleModel,
    generator: Mat,
    rate: f64,
}

impl Gtr {
    pub fn new(pi: Vec<f64>, exchange: &[f64], rate: f64) -> Option<Self> {
        let n = pi.len();
        if !(2..=32).contains(&n)
            || exchange.len() != n * n
            || (pi.iter().sum::<f64>() - 1.0).abs() > 1e-9
            || pi.iter().any(|p| !p.is_finite() || *p <= 0.0)
            || !rate.is_finite()
            || rate <= 0.0
        {
            return None;
        }
        for i in 0..n {
            for j in 0..n {
                if i != j {
                    let value=exchange[i*n+j];
                    if !value.is_finite() || value<0.0 || value!=exchange[j*n+i] {return None;}
                }
            }
        }
        let unit=normalized_generator(&pi,exchange);
        let mean:f64=pi.iter().enumerate().map(|(i,p)| -p*unit.at(i,i)).sum();
        // Reject unrepresentable or all-zero generators before eigensolving.
        if !mean.is_finite() || (mean-1.0).abs()>1e-9 || unit.data.iter().any(|x|!x.is_finite()) {
            return None;
        }
        let mut q=unit.clone();
        q.scale(rate);
        if q.data.iter().zip(&unit.data).any(|(&physical,&normalized)|
            !physical.is_finite() || (normalized>0.0 && physical==0.0)) {
            // A positive normalized edge that rounds to zero in Q changes
            // the public graph's support. The transition eigensystem would
            // still propagate that edge, so this rate is not representable.
            return None;
        }
        Some(Self {
            model: ReversibleModel::from_normalized_generator(pi,unit),
            generator:q,
            rate,
        })
    }
}

impl SubstModel for Gtr {
    fn n_states(&self) -> usize {
        self.model.n_states()
    }

    fn stationary(&self) -> Vec<f64> {
        self.model.stationary().to_vec()
    }

    fn transition(&self, duration: f64) -> Mat {
        let n = self.n_states();
        if duration == 0.0 {
            return Mat::identity(n);
        }
        let scaled=duration*self.rate;
        let data=if duration.is_finite() && duration>0.0 && (scaled.is_infinite() || scaled==0.0 || scaled.is_subnormal()) {
            self.model.transition_physical(duration,&self.generator,self.rate)
        } else {
            self.model.transition(scaled)
        };
        let rows = data
            .chunks_exact(n)
            .map(<[f64]>::to_vec)
            .collect::<Vec<_>>();
        Mat::from_rows(&rows)
    }

    fn rate_matrix(&self) -> Mat {
        self.generator.clone()
    }
}

/// Binary gain/loss model. State 0 = absent, state 1 = present.
///
/// Q = [[-gain, gain], [loss, -loss]]. Stationary dist is proportional to
/// (loss, gain): a class is present at equilibrium in proportion to how fast it
/// is gained relative to lost.
#[derive(Clone, Debug)]
pub struct BinaryGainLoss {
    pub gain: f64,
    pub loss: f64,
}

impl BinaryGainLoss {
    pub fn new(gain: f64, loss: f64) -> Self {
        assert!(gain > 0.0 && loss > 0.0, "rates must be positive");
        BinaryGainLoss { gain, loss }
    }

    pub(crate) fn scaled_tau(&self, t: f64, rate: f64) -> f64 {
        if t == 0.0 { return 0.0; }
        let scale = self.gain.max(self.loss);
        let z = self.gain / scale + self.loss / scale;
        let exposure = t * rate;
        if exposure.is_finite() && exposure >= f64::MIN_POSITIVE {
            let scaled = exposure * z;
            return if scaled.is_finite() { scale * scaled } else { (scale * exposure) * z };
        }
        // Pair the smallest and largest factors first: if a final normal
        // product is representable, their product cannot overflow or round
        // to zero solely because one factor is large and another tiny.
        product_three(scale, t, rate) * z
    }
}

pub(crate) fn product_three(a: f64, b: f64, c: f64) -> f64 {
    let mut factors = [a, b, c];
    factors.sort_by(f64::total_cmp);
    (factors[0] * factors[2]) * factors[1]
}

impl SubstModel for BinaryGainLoss {
    fn n_states(&self) -> usize {
        2
    }

    fn stationary(&self) -> Vec<f64> {
        // Normalize before summing: both rates may be finite while their
        // original-scale sum is larger than the floating-point range.
        let scale = self.gain.max(self.loss);
        let g = self.gain / scale;
        let l = self.loss / scale;
        let z = g + l;
        vec![l / z, g / z]
    }

    fn rate_matrix(&self) -> Mat {
        Mat::from_rows(&[vec![-self.gain, self.gain], vec![self.loss, -self.loss]])
    }

    fn transition(&self, t: f64) -> Mat {
        self.transition_scaled(t, 1.0)
    }

    fn transition_scaled(&self, t: f64, rate: f64) -> Mat {
        assert!(t >= 0.0 && rate > 0.0, "branch length and category must be valid");
        if t == 0.0 {
            return Mat::identity(2);
        }
        let scale = self.gain.max(self.loss);
        let g = self.gain / scale;
        let l = self.loss / scale;
        let z = g + l;
        let tau = self.scaled_tau(t, rate);
        let survival = (-tau).exp();
        let change = -(-tau).exp_m1();
        let pi0 = l / z;
        let pi1 = g / z;
        // P(t) = exp(-tau) I + (1-exp(-tau)) Pi. Form the two
        // diagonal terms additively to preserve rare stationary mass.
        Mat::from_rows(&[
            vec![survival + pi0 * change, pi1 * change],
            vec![pi0 * change, survival + pi1 * change],
        ])
    }
}

/// Felsenstein-81-style k-state model: Q_ij = rate * pi_j for i != j, so the
/// chain jumps to state j at a rate proportional to its equilibrium frequency.
#[derive(Clone, Debug)]
pub struct F81 {
    pub pi: Vec<f64>,
    pub rate: f64,
}

impl F81 {
    pub fn new(pi: Vec<f64>, rate: f64) -> Self {
        let s: f64 = pi.iter().sum();
        assert!((s - 1.0).abs() < 1e-9, "stationary dist must sum to 1");
        assert!(pi.iter().all(|&p| p > 0.0), "frequencies must be positive");
        assert!(rate > 0.0);
        F81 { pi, rate }
    }
}

impl SubstModel for F81 {
    fn n_states(&self) -> usize {
        self.pi.len()
    }

    fn stationary(&self) -> Vec<f64> {
        self.pi.clone()
    }

    fn rate_matrix(&self) -> Mat {
        let n = self.pi.len();
        let mut q = Mat::zeros(n);
        for i in 0..n {
            let mut diag = 0.0;
            for j in 0..n {
                if i != j {
                    let r = self.rate * self.pi[j];
                    q.set(i, j, r);
                    diag -= r;
                }
            }
            q.set(i, i, diag);
        }
        q
    }

    fn transition(&self, t: f64) -> Mat {
        assert!(t >= 0.0);
        if t == 0.0 {
            return Mat::identity(self.pi.len());
        }
        // F81 has a closed form: P_ij(t) = e^{-beta t} delta_ij + (1 - e^{-beta t}) pi_j
        // beta is the relaxation rate; the stationary mean event rate is
        // beta * (1 - sum_i pi_i^2).
        let n = self.pi.len();
        let beta = self.rate;
        let tau = beta * t;
        let e = (-tau).exp();
        let change = -(-tau).exp_m1();
        let mut p = Mat::zeros(n);
        for i in 0..n {
            for j in 0..n {
                let kron = if i == j { 1.0 } else { 0.0 };
                p.set(i, j, e * kron + change * self.pi[j]);
            }
        }
        p
    }
}

/// Fallback transition via matrix exponential, used to cross-check the closed
/// forms above and for models without a closed form.
pub fn transition_expm(model: &dyn SubstModel, t: f64) -> Mat {
    let mut q = model.rate_matrix();
    q.scale(t);
    expm(&q)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gtr_common_exchangeability_scale_preserves_public_generator_and_transition() {
        let pi=vec![0.2,0.3,0.5];
        let exchange=[0.,1.,2.,1.,0.,3.,2.,3.,0.];
        let rate=2.5;
        let reference=Gtr::new(pi.clone(), &exchange, rate).unwrap();
        for scale in [f64::from_bits(1), f64::from_bits(32),1e-300,1e300] {
            let model=Gtr::new(pi.clone(), &exchange.map(|x|x*scale), rate)
                .expect("positive common exchangeability factor must not reject model");
            let q=model.rate_matrix();
            let mean:f64=pi.iter().enumerate().map(|(i,p)| -p*q.at(i,i)).sum();
            println!("scale={scale:e}: public mean={mean:e} Q01={:e}",q.at(0,1));
            assert!((mean/rate-1.).abs()<1e-12);
            for i in 0..3 {
                for j in 0..3 {
                    assert!((q.at(i,j)-reference.rate_matrix().at(i,j)).abs()<1e-12);
                }
            }
            let p=model.transition(0.4);
            let viaexp=transition_expm(&model,0.4);
            for i in 0..3 {for j in 0..3{
                assert!((p.at(i,j)-viaexp.at(i,j)).abs()<1e-8);
            }}
        }
        assert!(Gtr::new(pi, &[0.;9],rate).is_none());
    }

    #[test]
    fn finite_binary_rate_sum_may_overflow_before_duration_scaling() {
        let model = BinaryGainLoss::new(1e308, 1e308);
        let pi = model.stationary();
        let matrix = model.transition(1e-308);
        let off = -0.5 * (-2.0_f64).exp_m1();
        assert!((pi[0] - 0.5).abs() < 1e-15 && (pi[1] - 0.5).abs() < 1e-15,
                "finite-rate stationary mass: {pi:?}");
        for i in 0..2 {
            assert!((matrix.at(i, 1-i)-off).abs() < 1e-14);
            assert!((matrix.at(i, i)-(1.0-off)).abs() < 1e-14);
        }
    }

    #[test]
    fn binary_rare_stationary_state_preserves_nonzero_diagonal() {
        let model = BinaryGainLoss::new(1.0, 1e-200);
        let pi = model.stationary();
        let matrix = model.transition(1000.0);
        assert!(pi[0] > 0.0);
        assert!((matrix.at(0,0) / pi[0] - 1.0).abs() < 1e-14,
                "rare-state self-transition {}", matrix.at(0,0));
    }

    #[test]
    fn f81_thin_branch_retains_first_order_off_diagonal_mass() {
        let model = F81::new(vec![0.2,0.8], 1.0);
        let t = 1e-20;
        let matrix = model.transition(t);
        assert!((matrix.at(0,1) / (0.8*t) - 1.0).abs() < 1e-14);
        assert!((matrix.at(1,0) / (0.2*t) - 1.0).abs() < 1e-14);
    }

    #[test]
    fn binary_closed_form_matches_expm() {
        let m = BinaryGainLoss::new(0.3, 0.9);
        for &t in &[0.1, 0.5, 1.0, 3.0] {
            let closed = m.transition(t);
            let viaexp = transition_expm(&m, t);
            for i in 0..2 {
                for j in 0..2 {
                    assert!(
                        (closed.at(i, j) - viaexp.at(i, j)).abs() < 1e-9,
                        "mismatch t={t} i={i} j={j}"
                    );
                }
            }
        }
    }

    #[test]
    fn f81_closed_form_matches_expm() {
        let m = F81::new(vec![0.2, 0.3, 0.5], 1.4);
        for &t in &[0.2, 0.7, 2.0] {
            let closed = m.transition(t);
            let viaexp = transition_expm(&m, t);
            for i in 0..3 {
                for j in 0..3 {
                    assert!(
                        (closed.at(i, j) - viaexp.at(i, j)).abs() < 1e-8,
                        "mismatch t={t} i={i} j={j}"
                    );
                }
            }
        }
    }

    #[test]
    fn stationary_is_invariant() {
        let m = BinaryGainLoss::new(0.5, 1.5);
        let pi = m.stationary();
        let p = m.transition(2.3);
        // pi P = pi.
        for j in 0..2 {
            let mut acc = 0.0;
            for i in 0..2 {
                acc += pi[i] * p.at(i, j);
            }
            assert!((acc - pi[j]).abs() < 1e-10);
        }
    }
    #[test]
    fn gtr_physical_slow_bridge_survives_dimensionless_time_overflow() {
        let mut bad=Vec::new();
        for pi in [vec![0.1,0.2,0.3,0.4],vec![0.2,0.3,0.1,0.4]] {
            let epsilon=1e-310;
            let exchange=[0.,1.,epsilon,epsilon, 1.,0.,epsilon,epsilon,
                epsilon,epsilon,0.,1., epsilon,epsilon,1.,0.];
            for rate in [1e150,1e200] {
                let model=Gtr::new(pi.clone(), &exchange, rate).expect("finite physical generator");
                let q=model.rate_matrix();
                let c=q.at(0,2)/pi[2];
                let pa=pi[0]+pi[1]; let pb=pi[2]+pi[3];
                for ct in [0.5_f64,2.0] {
                    let duration=ct/c;
                    assert!(duration.is_finite() && (duration*rate).is_infinite());
                    let p=model.transition(duration);
                    let change=-(-ct).exp_m1();
                    for i in 0..4 {
                        let observed=if i<2 {p.at(i,2)+p.at(i,3)} else {p.at(i,0)+p.at(i,1)};
                        let expected=if i<2 {pb*change} else {pa*change};
                        if !observed.is_finite() || (observed-expected).abs()>1e-8 {
                            bad.push((rate,ct,i,observed,expected));
                        }
                        assert!(((0..4).map(|j|p.at(i,j)).sum::<f64>()-1.0).abs()<1e-8);
                    }
                }
            }
        }
        println!("physical slow-bridge errors: {bad:?}");
        assert!(bad.is_empty(),"finite slow-mode exponent lost");
    }


    #[test]
    fn gtr_physical_transition_survives_dimensionless_time_underflow() {
        let mut failures=Vec::new();
        for (minor,rate,duration) in [
            (1e-200,1e-200,1e-150),
            (1e-170,1e-160,1e-170),
            (1e-100,1e-200,2e-124),
            (1e-100,1e-200,3e-124),
            (1e-100,1e-200,9e-124),
        ] {
            let model=Gtr::new(vec![minor,1.0], &[0.,1.,1.,0.],rate)
                .expect("representable physical generator");
            let q=model.rate_matrix();
            let a=q.at(0,1);
            let b=q.at(1,0);
            let tau=(a+b)*duration;
            let exact=-(-tau).exp_m1()*(a/(a+b));
            let got=model.transition(duration);
            println!("minor={minor:e}, rate={rate:e}, duration={duration:e}, scaled={:e}, expected={exact:e}, got={:e}",
                rate*duration,got.at(0,1));
            assert!(exact>0.0 && exact.is_finite());
            if (got.at(0,1)/exact-1.0).abs()>1e-12 {
                failures.push((minor,rate,duration,exact,got.at(0,1)));
            }
            assert!(got.at(1,0)>=0.0 && got.at(1,0).is_finite());
            let reverse=-(-tau).exp_m1()*(b/(a+b));
            if reverse>0.0 && (got.at(1,0).to_bits().abs_diff(reverse.to_bits())>1) {
                failures.push((minor,rate,duration,reverse,got.at(1,0)));
            }
            for i in 0..2 {
                assert!((got.at(i,0)+got.at(i,1)-1.0).abs()<1e-14);
            }
            let zero=model.transition(0.0);
            assert_eq!(zero.data,Mat::identity(2).data);
        }
        assert!(failures.is_empty(),"physical rate-time underflow: {failures:?}");
    }

    #[test]
    fn gtr_rejects_physical_generators_that_erase_positive_edges() {
        let tiny = f64::from_bits(1);
        let mut accepted = Vec::new();
        for (pi, exchange) in [
            (vec![1.0/3.0; 3], vec![0.,1.,1.,1.,0.,1.,1.,1.,0.]),
            (vec![0.1,0.2,0.7], vec![0.,1.,1.,1.,0.,1.,1.,1.,0.]),
            (vec![0.1,0.2,0.3,0.4], vec![0.,1.,1.,1.,1.,0.,1.,1.,1.,1.,0.,1.,1.,1.,1.,0.]),
        ] {
            let unit = normalized_generator(&pi, &exchange);
            let n=pi.len();
            let vanished: Vec<_>=(0..n).flat_map(|i| (0..n).map(move |j| (i,j)))
                .filter(|&(i,j)| i!=j && unit.at(i,j)>0.0 && unit.at(i,j)*tiny==0.0)
                .collect();
            assert!(!vanished.is_empty(),"fixture must lose a physical edge");
            if let Some(model)=Gtr::new(pi, &exchange, tiny) {
                let q=model.rate_matrix();
                let transition=model.transition(f64::MAX);
                for (i,j) in vanished {
                    assert_eq!(q.at(i,j),0.0);
                    accepted.push((n,i,j,transition.at(i,j)));
                }
            }
        }
        // Structural zeros remain legal; positive physical subnormal rates
        // are also legal when they do not erase an edge.
        let pi=vec![0.2,0.3,0.5];
        let sparse=[0.,1.,0.,1.,0.,1.,0.,1.,0.];
        for rate in [f64::from_bits(32), 1e-300, 2.5] {
            let model=Gtr::new(pi.clone(), &sparse,rate).expect("representable sparse generator");
            let q=model.rate_matrix();
            assert_eq!(q.at(0,2),0.0);
            assert_eq!(q.at(2,0),0.0);
            assert!(q.at(0,1)>0.0 && q.at(1,0)>0.0 && q.at(1,2)>0.0 && q.at(2,1)>0.0);
        }
        println!("accepted lost positive physical edges: {accepted:?}");
        assert!(accepted.is_empty(),"accepted generator changed positive-edge support");
    }

}
