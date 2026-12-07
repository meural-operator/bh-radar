//! Compact, zero-dependency dense linear algebra & box-constrained damped Levenberg-Marquardt
//! nonlinear weighted least-squares optimizer with exact inverse-Hessian 1-sigma covariance errors.

/// Solve `A * x = b` for an `n x n` dense matrix `A` (row-major) via Gaussian elimination with
/// scaled partial pivoting. Returns `None` if singular.
pub fn solve_linear(a_in: &[f64], b_in: &[f64], n: usize) -> Option<Vec<f64>> {
    let mut a = a_in.to_vec();
    let mut b = b_in.to_vec();

    for k in 0..n {
        let mut piv = k;
        let mut max_val = a[k * n + k].abs();
        for i in (k + 1)..n {
            let v = a[i * n + k].abs();
            if v > max_val {
                max_val = v;
                piv = i;
            }
        }
        if max_val < 1e-18 || !max_val.is_finite() {
            return None;
        }
        if piv != k {
            for j in k..n {
                a.swap(k * n + j, piv * n + j);
            }
            b.swap(k, piv);
        }
        let diag = a[k * n + k];
        for i in (k + 1)..n {
            let f = a[i * n + k] / diag;
            if f == 0.0 {
                continue;
            }
            a[i * n + k] = 0.0;
            for j in (k + 1)..n {
                a[i * n + j] -= f * a[k * n + j];
            }
            b[i] -= f * b[k];
        }
    }

    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in (i + 1)..n {
            s -= a[i * n + j] * x[j];
        }
        let diag = a[i * n + i];
        if diag.abs() < 1e-18 || !diag.is_finite() {
            return None;
        }
        x[i] = s / diag;
    }
    Some(x)
}

/// Invert an `n x n` symmetric positive-definite (or well-conditioned) matrix via column-by-column
/// linear solves. Used to extract 1-sigma parameter covariance `(J^T W J)^-1`.
pub fn invert_matrix(a: &[f64], n: usize) -> Option<Vec<f64>> {
    let mut inv = vec![0.0; n * n];
    for col in 0..n {
        let mut rhs = vec![0.0; n];
        rhs[col] = 1.0;
        let sol = solve_linear(a, &rhs, n)?;
        for row in 0..n {
            inv[row * n + col] = sol[row];
        }
    }
    Some(inv)
}

/// Result of a box-constrained damped Levenberg-Marquardt fit.
#[derive(Debug, Clone)]
pub struct LmResult {
    pub params: Vec<f64>,
    pub errors_1sigma: Vec<f64>,
    pub chi2: f64,
    pub dof: usize,
    pub reduced_chi2: f64,
    pub iterations: usize,
    pub converged: bool,
}

/// Minimize `chi2(p) = sum_i ((y_i - f_i(p)) / sigma_i)^2` subject to `lower[j] <= p[j] <= upper[j]`.
///
/// `eval_model(params)` must return a vector of length `y.len()`.
pub fn levenberg_marquardt<F>(
    init: &[f64],
    lower: &[f64],
    upper: &[f64],
    y: &[f64],
    sigma: &[f64],
    max_iter: usize,
    mut eval_model: F,
) -> LmResult
where
    F: FnMut(&[f64]) -> Vec<f64>,
{
    let np = init.len();
    let nd = y.len();
    let n_free = (0..np)
        .filter(|&j| (upper[j] - lower[j]).abs() >= 1e-15)
        .count();
    let dof = nd.saturating_sub(n_free);

    let mut p: Vec<f64> = init
        .iter()
        .enumerate()
        .map(|(j, &v)| v.clamp(lower[j], upper[j]))
        .collect();

    let inv_sig: Vec<f64> = sigma
        .iter()
        .map(|&s| {
            if s > 1e-30 && s.is_finite() {
                1.0 / s
            } else {
                0.0
            }
        })
        .collect();

    let compute_res_chi2 = |model: &[f64]| -> (Vec<f64>, f64) {
        let mut r = Vec::with_capacity(nd);
        let mut c2 = 0.0;
        for i in 0..nd {
            let ri = (y[i] - model[i]) * inv_sig[i];
            let ri_clean = if ri.is_finite() { ri } else { 0.0 };
            r.push(ri_clean);
            c2 += ri_clean * ri_clean;
        }
        (r, c2)
    };

    let init_model = eval_model(&p);
    let (mut res, mut chi2) = compute_res_chi2(&init_model);
    let mut lambda = 1e-3;
    let mut converged = false;
    let mut iters = 0usize;

    for iter in 0..max_iter {
        iters = iter + 1;
        // Central/forward finite-difference Jacobian J[i, j] = d(model_i)/d(p_j) * inv_sig[i]
        let mut jac = vec![0.0; nd * np];
        for j in 0..np {
            let span = (upper[j] - lower[j]).abs();
            if span < 1e-15 {
                continue;
            }
            let eps = (p[j].abs() * 1e-5).max(1e-7).min(span * 0.05);
            let p_hi = (p[j] + eps).min(upper[j]);
            let p_lo = (p[j] - eps).max(lower[j]);
            let dp = p_hi - p_lo;
            if dp.abs() < 1e-15 {
                continue;
            }
            let mut p_plus = p.clone();
            let mut p_minus = p.clone();
            p_plus[j] = p_hi;
            p_minus[j] = p_lo;
            let m_plus = eval_model(&p_plus);
            let m_minus = eval_model(&p_minus);
            for i in 0..nd {
                let d = (m_plus[i] - m_minus[i]) / dp * inv_sig[i];
                jac[i * np + j] = if d.is_finite() { d } else { 0.0 };
            }
        }

        // Normal equations: (J^T J + lambda * diag(J^T J)) * delta = J^T * r
        let mut h = vec![0.0; np * np];
        let mut g = vec![0.0; np];
        for i in 0..nd {
            let ri = res[i];
            let row = &jac[i * np..(i + 1) * np];
            for j in 0..np {
                let jj = row[j];
                if jj == 0.0 {
                    continue;
                }
                g[j] += jj * ri;
                for k in j..np {
                    h[j * np + k] += jj * row[k];
                }
            }
        }
        for j in 0..np {
            for k in 0..j {
                h[j * np + k] = h[k * np + j];
            }
        }

        // Jacobi symmetric equilibration: S = diag(1 / sqrt(H_jj)), H_tilde = S H S has unit diagonal!
        let scale: Vec<f64> = (0..np)
            .map(|j| {
                let d = h[j * np + j].abs();
                if d > 1e-18 {
                    1.0 / d.sqrt()
                } else {
                    0.0
                }
            })
            .collect();
        let mut h_eq = vec![0.0; np * np];
        let mut g_eq = vec![0.0; np];
        for j in 0..np {
            g_eq[j] = scale[j] * g[j];
            for k in 0..np {
                h_eq[j * np + k] = scale[j] * h[j * np + k] * scale[k];
            }
        }

        let mut accepted = false;
        for _ in 0..16 {
            let mut h_damped = h_eq.clone();
            for j in 0..np {
                if scale[j] > 0.0 {
                    h_damped[j * np + j] += lambda;
                } else {
                    h_damped[j * np + j] = 1.0;
                }
            }
            if let Some(delta_eq) = solve_linear(&h_damped, &g_eq, np) {
                let delta: Vec<f64> = (0..np).map(|j| scale[j] * delta_eq[j]).collect();
                // Try full step, then damped backtracking if box-clamping overshoots
                for &alpha in &[1.0, 0.5, 0.2] {
                    let p_cand: Vec<f64> = p
                        .iter()
                        .enumerate()
                        .map(|(j, &v)| (v + alpha * delta[j]).clamp(lower[j], upper[j]))
                        .collect();
                    let m_cand = eval_model(&p_cand);
                    let (r_cand, c2_cand) = compute_res_chi2(&m_cand);
                    if c2_cand < chi2 {
                        let rel_imp = (chi2 - c2_cand) / chi2.max(1e-12);
                        p = p_cand;
                        res = r_cand;
                        chi2 = c2_cand;
                        lambda = (lambda * 0.3).max(1e-9);
                        accepted = true;
                        if rel_imp < 1e-8 {
                            converged = true;
                        }
                        break;
                    }
                }
                if accepted {
                    break;
                }
            }
            lambda = (lambda * 4.0).min(1e10);
        }

        if converged || (!accepted && lambda >= 1e9) {
            break;
        }
    }

    // Final exact Hessian for 1-sigma covariance errors
    let mut jac = vec![0.0; nd * np];
    for j in 0..np {
        let span = (upper[j] - lower[j]).abs();
        if span < 1e-15 {
            continue;
        }
        let eps = (p[j].abs() * 1e-5).max(1e-7).min(span * 0.05);
        let p_hi = (p[j] + eps).min(upper[j]);
        let p_lo = (p[j] - eps).max(lower[j]);
        let dp = p_hi - p_lo;
        if dp.abs() < 1e-15 {
            continue;
        }
        let mut p_plus = p.clone();
        let mut p_minus = p.clone();
        p_plus[j] = p_hi;
        p_minus[j] = p_lo;
        let m_plus = eval_model(&p_plus);
        let m_minus = eval_model(&p_minus);
        for i in 0..nd {
            let d = (m_plus[i] - m_minus[i]) / dp * inv_sig[i];
            jac[i * np + j] = if d.is_finite() { d } else { 0.0 };
        }
    }
    let mut h = vec![0.0; np * np];
    for i in 0..nd {
        let row = &jac[i * np..(i + 1) * np];
        for j in 0..np {
            for k in j..np {
                h[j * np + k] += row[j] * row[k];
            }
        }
    }
    for j in 0..np {
        for k in 0..j {
            h[j * np + k] = h[k * np + j];
        }
        // Regularize fixed/zero-gradient dimensions gently so inversion succeeds for free params
        if h[j * np + j] < 1e-14 {
            h[j * np + j] = 1e-14;
        }
    }

    // Equilibrated inverse Hessian: Cov = S * (S H S)^-1 * S for crisp 1-sigma covariance errors
    let scale: Vec<f64> = (0..np)
        .map(|j| {
            let d = h[j * np + j].abs();
            if d > 1e-18 && (upper[j] - lower[j]).abs() >= 1e-15 {
                1.0 / d.sqrt()
            } else {
                0.0
            }
        })
        .collect();
    let mut h_eq = vec![0.0; np * np];
    for j in 0..np {
        if scale[j] == 0.0 {
            h_eq[j * np + j] = 1.0;
        } else {
            for k in 0..np {
                h_eq[j * np + k] = scale[j] * h[j * np + k] * scale[k];
            }
            h_eq[j * np + j] += 1e-12;
        }
    }

    let errors_1sigma = if let Some(cov_eq) = invert_matrix(&h_eq, np) {
        (0..np)
            .map(|j| {
                let v = scale[j] * scale[j] * cov_eq[j * np + j];
                if v > 0.0 && v.is_finite() && (upper[j] - lower[j]).abs() >= 1e-15 {
                    v.sqrt()
                } else {
                    0.0
                }
            })
            .collect()
    } else {
        (0..np)
            .map(|j| {
                let diag = h[j * np + j];
                if diag > 1e-12 && (upper[j] - lower[j]).abs() >= 1e-15 {
                    (1.0 / diag).sqrt()
                } else {
                    0.0
                }
            })
            .collect()
    };

    LmResult {
        params: p,
        errors_1sigma,
        chi2,
        dof,
        reduced_chi2: if dof > 0 { chi2 / dof as f64 } else { chi2 },
        iterations: iters,
        converged,
    }
}
