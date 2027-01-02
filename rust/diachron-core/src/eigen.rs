//! Symmetric eigendecomposition for reversible-model transition matrices.
//!
//! A general time-reversible (GTR) substitution model has a rate matrix Q that is
//! not symmetric, but reversibility means Q is similar to a symmetric matrix via
//! the stationary distribution: with Pi = diag(pi), the matrix
//! S = Pi^{1/2} Q Pi^{-1/2} is symmetric. We diagonalize S with the cyclic
//! Jacobi eigenvalue algorithm (robust and simple for the small dense symmetric
//! matrices here), then recover Q = U Lambda U^{-1} with
//! U = Pi^{-1/2} V, U^{-1} = V^T Pi^{1/2}, where V holds S's eigenvectors.
//!
//! With the eigendecomposition, the transition matrix is
//! P(t) = U exp(Lambda t) U^{-1}, which is cheaper and more stable to evaluate at
//! many branch lengths than repeating scaling-and-squaring, and it makes the
//! stationary distribution and reversibility exact by construction.
//!
//! The Jacobi rotation, the sweep schedule, and the reconstruction are
//! implemented here and validated against the matrix-exponential route.

use crate::linalg::Mat;

/// Eigendecomposition of a real symmetric n-by-n matrix (row-major).
/// Returns (eigenvalues, eigenvectors-as-columns row-major).
pub fn jacobi_symmetric(a_in: &[f64], n: usize) -> (Vec<f64>, Vec<f64>) {
    // Normalize before squared off-diagonal norms and rotations. A
    // common scale must not decide whether an eigenspace is diagonal.
    let scale = a_in.iter().map(|x| x.abs()).fold(0.0_f64, f64::max);
    let mut a: Vec<f64> = if scale > 0.0 && scale.is_finite() {
        a_in.iter().map(|x| x / scale).collect()
    } else {
        a_in.to_vec()
    };
    // V starts as the identity and accumulates the rotations.
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }

    for _sweep in 0..100 {
        // Off-diagonal norm; stop when negligible.
        let mut off = 0.0;
        for p in 0..n {
            for q in (p + 1)..n {
                off += a[p * n + q] * a[p * n + q];
            }
        }
        if off.sqrt() < 1e-14 {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                if apq.abs() < 1e-300 {
                    continue;
                }
                let app = a[p * n + p];
                let aqq = a[q * n + q];
                // Compute the rotation angle.
                // Equivalent stable Jacobi root without squaring a
                // potentially enormous ratio of diagonal gap to off-diagonal.
                let delta = 0.5 * (aqq - app);
                let t = if delta == 0.0 {
                    1.0
                } else {
                    delta.signum() * apq / (delta.abs() + delta.hypot(apq))
                };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                // Apply rotation to rows/cols p and q.
                for k in 0..n {
                    let akp = a[k * n + p];
                    let akq = a[k * n + q];
                    a[k * n + p] = c * akp - s * akq;
                    a[k * n + q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let apk = a[p * n + k];
                    let aqk = a[q * n + k];
                    a[p * n + k] = c * apk - s * aqk;
                    a[q * n + k] = s * apk + c * aqk;
                }
                // Accumulate eigenvectors.
                for k in 0..n {
                    let vkp = v[k * n + p];
                    let vkq = v[k * n + q];
                    v[k * n + p] = c * vkp - s * vkq;
                    v[k * n + q] = s * vkp + c * vkq;
                }
            }
        }
    }

    let eigvals: Vec<f64> = (0..n).map(|i| {
        if scale > 0.0 && scale.is_finite() { a[i*n+i]*scale } else { a[i*n+i] }
    }).collect();
    (eigvals, v)
}

/// Compute one shared unit-mean generator from symmetric nonnegative rates.
/// A common positive factor cancels analytically. Remove it before products
/// with stationary probabilities, not after subnormal products have rounded.
pub(crate) fn normalized_generator(pi: &[f64], exch: &[f64]) -> Mat {
    let n=pi.len();
    let mut scale=0.0_f64;
    for i in 0..n {for j in 0..n {
        if i!=j {scale=scale.max(exch[i*n+j]);}
    }}
    let mut q=Mat::zeros(n);
    if scale==0.0 {return q;}
    for i in 0..n {
        let mut outgoing=0.0;
        for j in 0..n {
            if i!=j {
                let r=(exch[i*n+j]/scale)*pi[j];
                q.set(i,j,r);
                outgoing+=r;
            }
        }
        q.set(i,i,-outgoing);
    }
    let mean:f64=(0..n).map(|i| -pi[i]*q.at(i,i)).sum();
    if mean>=f64::MIN_POSITIVE {
        for x in &mut q.data {*x/=mean;}
    } else {
        // Rare connected components can have a subnormal (or rounded
        // zero) mean even though their normalized rates are finite.
        // Remove the largest outgoing scale from both sides before
        // multiplying by stationary probabilities. These rates were
        // already bounded by the common exchangeability scale.
        let outgoing_scale=(0..n).map(|i| -q.at(i,i)).fold(0.0_f64,f64::max);
        if outgoing_scale>0.0 {
            let relative_mean:f64=(0..n).map(|i|pi[i]*(-q.at(i,i)/outgoing_scale)).sum();
            if relative_mean>0.0 {
                for x in &mut q.data {*x=(*x/outgoing_scale)/relative_mean;}
            }
        }
    }
    q
}

/// A GTR-style reversible model specified by a stationary distribution and a
/// symmetric exchangeability matrix. Precomputes the eigendecomposition so
/// transitions at any branch length are a fast U exp(Lambda t) U^{-1}.
pub struct ReversibleModel {
    n: usize,
    pi: Vec<f64>,
    eigvals: Vec<f64>,
    generator: Mat,
    // U (columns are right eigenvectors of Q) and U_inv, row-major.
    u: Vec<f64>,
    u_inv: Vec<f64>,
}

impl ReversibleModel {
    /// Build from stationary `pi` (sums to 1) and symmetric exchangeabilities
    /// `exch` (n*n, exch[i][j] = exch[j][i], diagonal ignored). The rate matrix is
    /// Q_ij = exch_ij * pi_j for i != j, scaled so the expected substitution rate
    /// is one, which is the standard GTR normalization.
    pub fn new(pi: Vec<f64>, exch: &[f64]) -> Self {
        let n = pi.len();
        assert!((pi.iter().sum::<f64>() - 1.0).abs() < 1e-9);
        let generator=normalized_generator(&pi,exch);
        Self::from_normalized_generator(pi,generator)
    }

    pub(crate) fn from_normalized_generator(pi: Vec<f64>, generator: Mat) -> Self {
        let n=pi.len();
        // Connected components of the representable generator each have
        // exactly one stationary null mode. Construct that direction from
        // the supplied frequencies, not from a rounded Jacobi eigenvalue.
        let sqrt_pi: Vec<f64> = pi.iter().map(|&p| p.sqrt()).collect();
        let mut seen = vec![false; n];
        let mut eigvals = vec![0.0; n];
        let mut vmat = vec![0.0; n*n];
        let mut col = 0;
        for seed in 0..n {
            if seen[seed] {continue;}
            let mut component = vec![seed];
            seen[seed] = true;
            let mut cursor=0;
            while cursor<component.len() {
                let i=component[cursor];
                for j in 0..n {
                    if !seen[j] && (generator.at(i,j)>0.0 || generator.at(j,i)>0.0) {
                        component.push(j);
                        seen[j]=true;
                    }
                }
                cursor+=1;
            }
            // Pivot at the most populated state: the Householder normal
            // uses 1 + sqrt(pi_pivot / mass), avoiding cancellation.
            let pivot=(0..component.len()).max_by(|&a,&b|
                pi[component[a]].total_cmp(&pi[component[b]])).unwrap();
            component.swap(0,pivot);
            let m=component.len();
            let mass:f64=component.iter().map(|&i|pi[i]).sum();
            let stationary:Vec<f64>=component.iter().map(|&i|sqrt_pi[i]/mass.sqrt()).collect();
            for (i,&global) in component.iter().enumerate() {
                vmat[global*n+col]=stationary[i];
            }
            // The stationary eigenvalue is mathematically zero.
            col+=1;
            if m==1 {continue;}
            let k=m-1;
            let mut h=stationary.clone();
            h[0]+=1.0;
            let norm: f64=h.iter().map(|x|x*x).sum();
            let mut basis=vec![0.0; m*k];
            for i in 0..m {for a in 0..k {
                let j=a+1;
                basis[i*k+a]=if i==j {1.0} else {0.0};
                basis[i*k+a]-=2.0*h[i]*h[j]/norm;
            }}
            // Project the reversible Dirichlet form into the orthogonal
            // complement. Pairwise squares make this negative semidefinite
            // without subtracting a rounded, large stationary eigenvalue.
            let mut reduced=vec![0.0; k*k];
            for i in 0..m {for j in (i+1)..m {
                let forward=generator.at(component[i],component[j]).sqrt();
                let reverse=generator.at(component[j],component[i]).sqrt();
                let edge:Vec<f64>=(0..k).map(|a|
                    forward*basis[i*k+a]-reverse*basis[j*k+a]).collect();
                for a in 0..k {for b in 0..k {
                    reduced[a*k+b]-=edge[a]*edge[b];
                }}
            }}
            let (values,vectors)=jacobi_symmetric(&reduced,k);
            for a in 0..k {
                eigvals[col]=values[a];
                for (i,&global) in component.iter().enumerate() {
                    vmat[global*n+col]=(0..k).map(|b|basis[i*k+b]*vectors[b*k+a]).sum();
                }
                col+=1;
            }
        }
        debug_assert_eq!(col,n);
        // U = Pi^{-1/2} V, U_inv = V^T Pi^{1/2}.
        let mut u = vec![0.0; n * n];
        let mut u_inv = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..n {
                u[i * n + j] = vmat[i * n + j] / sqrt_pi[i];
                u_inv[i * n + j] = vmat[j * n + i] * sqrt_pi[j];
            }
        }
        ReversibleModel { n, pi, eigvals, u, u_inv, generator }
    }

    pub fn n_states(&self) -> usize {
        self.n
    }

    pub fn stationary(&self) -> &[f64] {
        &self.pi
    }

    /// Transition matrix P(t) = U exp(Lambda t) U^{-1}, row-major.
    pub fn transition(&self, t: f64) -> Vec<f64> {
        self.transition_with_generator(t, &self.generator, 1.0)
    }

    /// Use the already validated physical generator when the dimensionless
    /// rate-time product cannot be represented. The eigenvectors are
    /// invariant under a common positive rate scale.
    pub(crate) fn transition_physical(&self, duration: f64, q: &Mat, rate: f64) -> Vec<f64> {
        self.transition_with_generator(duration, q, rate)
    }

    fn transition_with_generator(&self, t: f64, generator: &Mat, eigen_scale: f64) -> Vec<f64> {
        let n = self.n;
        if t == 0.0 {
            return Mat::identity(n).data;
        }
        // Two-state CTMCs have an exact scalar transition. The general
        // mixed-rate path would otherwise square hundreds of times when
        // one stationary state is extremely rare.
        if n==2 && t.is_finite() && t>=0.0 {
            let a=generator.at(0,1);
            let b=generator.at(1,0);
            if a.is_finite() && b.is_finite() && a>=0.0 && b>=0.0 {
                let scale=a.max(b);
                if scale==0.0 {return Mat::identity(n).data;}
                let u=a/scale;
                let v=b/scale;
                let sum=u+v;
                // Form the rate-time product without overflowing a+b.
                let tau=(scale*t)*sum;
                let survive=(-tau).exp();
                let change=-(-tau).exp_m1();
                let p0=change*(v/sum);
                let p1=change*(u/sum);
                return vec![survive+p0,p1,p0,survive+p1];
            }
        }
        // Spectral reconstruction subtracts order-one terms off diagonal,
        // destroying very small direct and multiple-jump probabilities.
        // For thin branches use a nonnegative Poisson/uniformization sum:
        // P = exp(-tau) sum_k tau^k/k! (I + Q/lambda)^k.
        // Retain at least n-1 terms (all possible shortest paths), plus
        // a conservative tail for tau <= 0.01. All terms are nonnegative.
        let lambda=(0..n).map(|i| -generator.at(i,i)).fold(0.0_f64,f64::max);
        let tau=lambda*t;
        // When a connected generator mixes fast and very slow edges,
        // the small spectral modes can be below the precision of its fast
        // modes. Evaluate the same positive series at a bounded short time
        // and square. Normalize each full row multiplicatively so a
        // one-ulp mass error is not amplified by hundreds of squarings.
        let min_edge=(0..n).flat_map(|i| (0..n).map(move |j| (i,j)))
            .filter(|(i,j)| i!=j)
            .map(|(i,j)| generator.at(i,j))
            .filter(|&r| r>0.0)
            .fold(f64::INFINITY,f64::min);
        let mixed=min_edge/lambda < 1e-10;
        if lambda.is_finite() && lambda>0.0 && t.is_finite() && t>=0.0 &&
            ((0.0..=0.01).contains(&tau) || mixed) {
            let mut step=t;
            let mut squarings=0;
            while lambda*step>0.01 {
                step*=0.5;
                squarings+=1;
            }
            let tau=lambda*step;
            let mut jump=Mat::identity(n);
            for i in 0..n {
                for j in 0..n {
                    let entry=jump.at(i,j)+generator.at(i,j)/lambda;
                    jump.set(i,j,entry.max(0.0));
                }
            }
            let mut power=Mat::identity(n);
            let mut result=power.clone();
            let mut weight=(-tau).exp();
            result.scale(weight);
            for k in 1..=(n+16) {
                weight *= tau/(k as f64);
                if weight==0.0 {break;}
                power=power.matmul(&jump);
                for (sum, value) in result.data.iter_mut().zip(&power.data) {
                    *sum += weight*value;
                }
            }
            if squarings>0 {
                // Preserve relative accuracy of both rare diagonal and
                // off-diagonal entries. Subtracting an off-diagonal sum
                // from one would destroy a rare state's stationary mass.
                let normalize_rows=|matrix: &mut Mat| {
                    for i in 0..n {
                        let sum:f64=(0..n).map(|j| matrix.at(i,j)).sum();
                        if sum>0.0 && sum.is_finite() {
                            for j in 0..n {
                                matrix.set(i,j,matrix.at(i,j)/sum);
                            }
                        }
                    }
                };
                normalize_rows(&mut result);
                for _ in 0..squarings {
                    result=result.matmul(&result);
                    normalize_rows(&mut result);
                }
            }
            return result.data;
        }
        let exp_lambda: Vec<f64> = self.eigvals.iter().map(|&l| {
            if l >= 0.0 { 1.0 } else { (l * eigen_scale * t).exp() }
        }).collect();
        // P = U * diag(exp_lambda) * U_inv.
        let mut p = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..n {
                let mut acc = 0.0;
                for k in 0..n {
                    acc += self.u[i * n + k] * exp_lambda[k] * self.u_inv[k * n + j];
                }
                // Clamp tiny negatives from roundoff.
                p[i * n + j] = acc.max(0.0);
            }
        }
        p
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linalg::{expm, Mat};


    #[test]
    fn long_reversible_branches_keep_stationary_probability_mass() {
        for rare in [0.2_f64, 0.01, 1e-8, 1e-12, 1e-20, 1e-80, 1e-150] {
            let pi = vec![rare, 1.0-rare];
            let model = ReversibleModel::new(pi.clone(), &[0.,1.,1.,0.]);
            let rate = -model.generator.at(0,0)-model.generator.at(1,1);
            for t in [0.2/rate, 2.0/rate, 30.0/rate, 1e20] {
                let observed=model.transition(t);
                let survive=(-rate*t).exp();
                let change=-(-rate*t).exp_m1();
                for i in 0..2 {for j in 0..2 {
                    let expected=change*pi[j]+if i==j {survive} else {0.0};
                    let got=observed[i*2+j];
                    println!("rare={rare:e} t={t:e} [{i},{j}] got={got:e} expected={expected:e}");
                    assert!(got.is_finite() && (got/expected-1.0).abs()<1e-9,
                            "analytic reversible two-state mismatch rare={rare:e} t={t:e}: {got:e} vs {expected:e}");
                }}
            }
        }
    }

    #[test]
    fn disconnected_reversible_components_keep_separate_stationary_mass() {
        let pi=vec![0.1,0.2,0.7];
        let model=ReversibleModel::new(pi, &[0.,1.,0.,1.,0.,0.,0.,0.,0.]);
        let p=model.transition(1e20);
        let expected=[1./3.,2./3.,0.,1./3.,2./3.,0.,0.,0.,1.];
        for (got,want) in p.iter().zip(expected) {
            assert!((got-want).abs()<1e-12, "component stationary result {p:?}");
        }
    }

    #[test]
    fn slow_connected_mode_is_not_mistaken_for_stationary_mode() {
        let epsilon=1e-9;
        let model=ReversibleModel::new(vec![0.25;4], &[
            0.,1.,epsilon,epsilon, 1.,0.,epsilon,epsilon,
            epsilon,epsilon,0.,1., epsilon,epsilon,1.,0.]);
        let t=1e6;
        let rate=4.0*model.generator.at(0,2);
        let expected=-0.5*(-rate*t).exp_m1();
        let p=model.transition(t);
        assert!((p[2]+p[3]-expected).abs()<1e-8, "slow intercomponent mode lost: {p:?}");
    }


    #[test]
    fn nonuniform_lumpable_bridge_preserves_both_directions() {
        let mut worst_mass=0.0_f64;
        let mut worst_balance=0.0_f64;
        for pi in [vec![0.1,0.2,0.3,0.4],vec![1e-12,0.3-1e-12,0.4,0.3],
                   vec![1e-80,1e-80,0.4,0.6],vec![0.1,0.2,1e-80,0.7]] {
            for epsilon in [1e-12,1e-20,1e-100] {
                let model=ReversibleModel::new(pi.clone(), &[
                    0.,1.,epsilon,epsilon, 1.,0.,epsilon,epsilon,
                    epsilon,epsilon,0.,1., epsilon,epsilon,1.,0.]);
                let c=model.generator.at(0,2)/pi[2];
                let pa=pi[0]+pi[1]; let pb=pi[2]+pi[3];
                for ct in [0.1_f64,0.5,2.0,30.0] {
                    let t=ct/c;
                    let p=model.transition(t);
                    let change=-(-ct).exp_m1();
                    for i in 0..4 {
                        let actual=if i<2 {p[4*i+2]+p[4*i+3]} else {p[4*i]+p[4*i+1]};
                        let expected=if i<2 {pb*change} else {pa*change};
                        let err=(actual/expected-1.0).abs();
                        worst_mass=worst_mass.max(err);
                        assert!(err<1e-9, "lumpability pi={pi:?}, bridge={epsilon:e}, ct={ct}");
                        for j in 0..4 {
                            let a=pi[i]*p[4*i+j]; let b=pi[j]*p[4*j+i];
                            if a>0.0 && b>0.0 {
                                let err=(a/b-1.0).abs();
                                worst_balance=worst_balance.max(err);
                                assert!(err<1e-9, "detailed balance error {err:e}");
                            }
                        }
                    }
                }
            }
        }
        println!("lumpability maximum relative error {worst_mass:e}, balance {worst_balance:e}");
    }

    #[test]
    #[ignore = "matched timing experiment; run explicitly without capture"]
    fn two_state_transition_timing() {
        use std::{hint::black_box,time::Instant};
        const N:usize=256;
        for rare in [0.2_f64,1e-150,1e-300] {
            let pi=vec![rare,1.0-rare];
            let model=ReversibleModel::new(pi.clone(), &[0.,1.,1.,0.]);
            let rate=-model.generator.at(0,0)-model.generator.at(1,1);
            let times=[0.2/rate,2.0/rate,30.0/rate,1e20];
            for &t in &times {
                let p=model.transition(t);
                let e=(-rate*t).exp(); let c=-(-rate*t).exp_m1();
                for i in 0..2 {for j in 0..2 {
                    let expected=pi[j]*c+if i==j {e} else {0.0};
                    assert!((p[2*i+j]/expected-1.0).abs()<1e-9);
                }}
            }
            let mut samples=Vec::new();
            for _ in 0..5 {
                let start=Instant::now();
                for i in 0..N { black_box(model.transition(black_box(times[i%4]))); }
                samples.push(start.elapsed().as_nanos()/N as u128);
            }
            samples.sort();
            println!("two-state timing rare={rare:e} n={N} median={} ns/call range={}..{}",samples[2],samples[0],samples[4]);
        }
    }

    #[test]
    fn connected_slow_bridge_preserves_analytic_cross_mass() {
        let mut bad=Vec::new();
        for epsilon in [1e-12,1e-16,1e-20,1e-100] {
            let model=ReversibleModel::new(vec![0.25;4], &[
                0.,1.,epsilon,epsilon, 1.,0.,epsilon,epsilon,
                epsilon,epsilon,0.,1., epsilon,epsilon,1.,0.]);
            let r=model.generator.at(0,2);
            for scaled_time in [0.1,0.5,2.0] {
                let t=scaled_time/r;
                let p=model.transition(t);
                let expected=-0.5*(-4.0*scaled_time).exp_m1();
                let half=Mat { n:4, data:model.transition(t/2.0) };
                let twice=half.matmul(&half);
                for (x,y) in p.iter().zip(&twice.data) {assert!((x-y).abs()<1e-10, "semigroup {epsilon:e}: {x} vs {y}");}
                for i in 0..4 {for j in 0..4 {assert!((p[4*i+j]-p[4*j+i]).abs()<1e-10);}}
                let actual=p[2]+p[3];
                println!("bridge {epsilon:e}, rt={scaled_time}: {actual:.16e}, expected {expected:.16e}");
                if (actual-expected).abs()>1e-10 || !actual.is_finite() {
                    bad.push((epsilon,scaled_time,actual,expected));
                }
                for row in p.chunks(4) {assert!((row.iter().sum::<f64>()-1.).abs()<1e-10);}
            }
        }
        assert!(bad.is_empty(),"mixed slow and fast mode errors: {bad:?}");
    }

    #[test]
    fn jacobi_is_invariant_to_representable_common_matrix_scale() {
        for scale in [1e-250_f64, 1e-120, 1.0, 1e120, 1e250] {
            let (mut vals, vectors)=jacobi_symmetric(&[2.0*scale,scale,scale,2.0*scale],2);
            vals.sort_by(f64::total_cmp);
            println!("Jacobi scale {scale:e}: relative eigenvalues {:?}", vals.iter().map(|v|v/scale).collect::<Vec<_>>());
            assert!((vals[0]/scale-1.0).abs()<1e-12 && (vals[1]/scale-3.0).abs()<1e-12,
                    "Jacobi discarded the off-diagonal at scale {scale:e}");
            for col in 0..2 {
                let x=vectors[col]; let y=vectors[2+col];
                let lambda=2.0+2.0*x*y;
                assert!((2.0*x+y-lambda*x).abs()<1e-12);
                assert!((x+2.0*y-lambda*y).abs()<1e-12);
            }
        }
    }

    #[test]
    fn slow_disconnected_three_state_component_retains_internal_modes() {
        for scale in [1e-18_f64,1e-100,1e-250] {
            let mut exch=vec![0.0;25];
            for (i,j,r) in [(0,1,scale),(1,2,scale),(3,4,1.0)] {
                exch[i*5+j]=r; exch[j*5+i]=r;
            }
            let model=ReversibleModel::new(vec![0.2;5],&exch);
            let r=model.generator.at(0,1);
            let p=model.transition(1.0/r);
            let expected=[1.0/3.0+0.5*(-1.0_f64).exp()+(-3.0_f64).exp()/6.0,
                          (1.0-(-3.0_f64).exp())/3.0,
                          1.0/3.0-0.5*(-1.0_f64).exp()+(-3.0_f64).exp()/6.0,0.0,0.0];
            println!("slow component scale={scale:e}: actual={:?} expected={expected:?}", &p[0..5]);
            for (got,want) in p[0..5].iter().zip(expected) {
                assert!((got-want).abs()<1e-10, "slow component internal mode mismatch");
            }
        }
    }

    #[test]
    fn jacobi_diagonalizes_known_matrix() {
        // 2x2 symmetric [[2,1],[1,2]] has eigenvalues 1 and 3.
        let (vals, _v) = jacobi_symmetric(&[2.0, 1.0, 1.0, 2.0], 2);
        let mut sorted = vals.clone();
        sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
        assert!((sorted[0] - 1.0).abs() < 1e-10);
        assert!((sorted[1] - 3.0).abs() < 1e-10);
    }

    #[test]
    fn reversible_transition_matches_expm() {
        let pi = vec![0.2, 0.3, 0.5];
        // Symmetric exchangeabilities.
        let exch = vec![
            0.0, 1.0, 0.5,
            1.0, 0.0, 2.0,
            0.5, 2.0, 0.0,
        ];
        let model = ReversibleModel::new(pi.clone(), &exch);
        // Rebuild Q the same way for the expm cross-check.
        let n = 3;
        let mut q = vec![0.0; n * n];
        for i in 0..n {
            let mut diag = 0.0;
            for j in 0..n {
                if i != j {
                    let r = exch[i * n + j] * pi[j];
                    q[i * n + j] = r;
                    diag += r;
                }
            }
            q[i * n + i] = -diag;
        }
        let mu: f64 = (0..n).map(|i| -pi[i] * q[i * n + i]).sum();
        for x in q.iter_mut() {
            *x /= mu;
        }
        for &t in &[0.1, 0.5, 1.5] {
            let p_eig = model.transition(t);
            let mut qm = Mat { n, data: q.clone() };
            qm.scale(t);
            let p_exp = expm(&qm);
            for i in 0..n {
                for j in 0..n {
                    assert!(
                        (p_eig[i * n + j] - p_exp.at(i, j)).abs() < 1e-8,
                        "t={t} i={i} j={j}: {} vs {}",
                        p_eig[i * n + j],
                        p_exp.at(i, j)
                    );
                }
            }
        }
    }

    #[test]
    fn thin_reversible_branches_preserve_direct_and_two_hop_mass() {
        let two = ReversibleModel::new(vec![0.5, 0.5], &[0., 1., 1., 0.]);
        let chain = ReversibleModel::new(vec![1.0/3.0; 3],
            &[0.,1.,0., 1.,0.,1., 0.,1.,0.]);
        for t in [1e-12_f64, 1e-20, 1e-100] {
            let direct = two.transition(t)[1];
            let expected = -0.5 * (-2.0*t).exp_m1();
            let two_hop = chain.transition(t)[2];
            let leading = 0.5 * 0.75 * 0.75 * t * t;
            println!("thin t={t:e}: direct={direct:e} expected={expected:e}; twohop={two_hop:e} leading={leading:e}");
            assert!((direct/expected-1.0).abs()<1e-12);
            // The omitted terms in the independent Taylor leading term
            // are O(t) relative at these times.
            assert!((two_hop/leading-1.0).abs()<1e-10);
        }
        let z=chain.transition(0.0);
        assert_eq!(z, Mat::identity(3).data);
    }

    #[test]
    fn reversible_exchangeability_common_scale_is_irrelevant() {
        let pi=vec![0.2,0.3,0.5];
        let exch=[0.,1.,2.,1.,0.,3.,2.,3.,0.];
        let ordinary=ReversibleModel::new(pi.clone(), &exch);
        for scale in [f64::from_bits(1), f64::from_bits(32), 1e-300, 1e300] {
            let scaled=exch.map(|x| x*scale);
            let model=ReversibleModel::new(pi.clone(), &scaled);
            let observed=model.generator.at(0,1);
            let expected=0.3/1.42;
            println!("scale={scale:e}: Q01={observed:e} expected={expected:e}");
            assert!((observed/expected-1.).abs()<1e-12);
            for t in [1e-20, 0.5, 4.] {
                let reference=ordinary.transition(t);
                let actual=model.transition(t);
                for (a,b) in actual.iter().zip(reference) {
                    assert!(a.is_finite() && (*a-b).abs() <= 1e-11*b.abs().max(1e-20),
                            "scale={scale:e} t={t} observed={a:e} expected={b:e}");
                }
            }
        }
    }

    #[test]
    fn reversible_rows_sum_to_one() {
        let pi = vec![0.25, 0.25, 0.25, 0.25];
        let exch = vec![
            0.0, 1.0, 1.0, 1.0,
            1.0, 0.0, 1.0, 1.0,
            1.0, 1.0, 0.0, 1.0,
            1.0, 1.0, 1.0, 0.0,
        ];
        let model = ReversibleModel::new(pi, &exch);
        let p = model.transition(0.8);
        for i in 0..4 {
            let s: f64 = (0..4).map(|j| p[i * 4 + j]).sum();
            assert!((s - 1.0).abs() < 1e-9, "row {i} sums to {s}");
        }
    }

    #[test]
    fn reversible_detailed_balance() {
        // pi_i P_ij(t) = pi_j P_ji(t) for a reversible model.
        let pi = vec![0.2, 0.3, 0.5];
        let exch = vec![0.0, 1.2, 0.7, 1.2, 0.0, 1.5, 0.7, 1.5, 0.0];
        let model = ReversibleModel::new(pi.clone(), &exch);
        let p = model.transition(0.6);
        let n = 3;
        for i in 0..n {
            for j in 0..n {
                let lhs = pi[i] * p[i * n + j];
                let rhs = pi[j] * p[j * n + i];
                assert!((lhs - rhs).abs() < 1e-9, "detailed balance i={i} j={j}");
            }
        }
    }

    #[test]
    fn rare_component_mean_rate_remains_representable_after_normalization() {
        let mut failures=Vec::new();
        for rare in [1e-160_f64,1e-200,1e-250] {
            // One isolated common state and an equally populated rare pair.
            // The unnormalized mean 2*rare^2 may be subnormal or unrepresentable,
            // but each normalized rate 1/(2*rare) is finite.
            let pi=vec![1.0,rare,rare];
            let exch=vec![0.0,0.0,0.0,0.0,0.0,1.0,0.0,1.0,0.0];
            let q=normalized_generator(&pi,&exch);
            let expected=0.5/rare;
            let mean=-rare*q.at(1,1)-rare*q.at(2,2);
            let p=ReversibleModel::new(pi,&exch).transition(rare);
            let expected_cross=(1.0-(-1.0_f64).exp())/2.0;
            if (q.at(1,2)/expected-1.0).abs()>1e-12 ||
               (mean-1.0).abs()>1e-12 ||
               (p[5]-expected_cross).abs()>1e-12 ||
               (p[7]-expected_cross).abs()>1e-12 ||
               p[0]!=1.0 || p[1]!=0.0 || p[2]!=0.0 {
                failures.push((rare,q.at(1,2),expected,mean,p[5],expected_cross));
            }
        }
        assert!(failures.is_empty(),"rare component unit-rate/transition controls: {failures:?}");
    }
}
