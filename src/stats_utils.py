"""Reusable, App-Control-safe statistical, meta-analytic, and causal inference helpers.

Implements M0-M3 hierarchy using numpy + scipy:
- M0: Spearman rho, Pearson r, Mann-Whitney U, Cliff's delta, unadjusted OLS delta
- M1: Technical + Copy-Number adjusted OLS (HC3 robust SEs)
- M2: Lineage fixed-effects + intrinsic target expression adjusted OLS (HC3) & IRLS Huber-T,
      plus DerSimonian-Laird random-effects within-lineage meta-analysis
- M3: Doubly Robust AIPW ATE with propensity score overlap trimming [0.05, 0.95],
      SMD covariate balance check, 1000-bootstrap 95% CI, and VanderWeele E-value.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import optimize, special, stats


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment handling NaNs gracefully."""
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    mask = np.isfinite(p)
    if mask.sum() == 0:
        return out
    out[mask] = stats.false_discovery_control(np.clip(p[mask], 0.0, 1.0), method="bh")
    return out


def cliffs_delta(x_high: np.ndarray, x_low: np.ndarray) -> float:
    """Exact Cliff's delta using Mann-Whitney U statistic."""
    n1, n2 = len(x_high), len(x_low)
    if n1 == 0 or n2 == 0:
        return np.nan
    u, _ = stats.mannwhitneyu(x_high, x_low, alternative="two-sided")
    return float(2.0 * u / (n1 * n2) - 1.0)


def fit_ols_hc3(y: np.ndarray, X: np.ndarray, target_col_idx: int = 1) -> dict:
    """OLS via QR/SVD with MacKinnon-White HC3 heteroskedasticity-consistent SEs."""
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    n, k = X.shape
    if n <= k + 2:
        return {"beta": np.nan, "se_hc3": np.nan, "t_hc3": np.nan, "p_hc3": np.nan, "n": n, "df_resid": n - k}
    beta, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    # Hat matrix diagonal h_i = row_i @ (X'X)^+ @ row_i'
    XtX_pinv = np.linalg.pinv(X.T @ X)
    H_diag = np.einsum("ij,jk,ik->i", X, XtX_pinv, X)
    denom = np.clip(1.0 - H_diag, 1e-4, None)
    scaled_resid2 = (resid / denom) ** 2
    meat = (X * scaled_resid2[:, None]).T @ X
    cov_hc3 = XtX_pinv @ meat @ XtX_pinv
    se = float(np.sqrt(max(cov_hc3[target_col_idx, target_col_idx], 1e-18)))
    b = float(beta[target_col_idx])
    t_val = b / se
    df_resid = max(n - rank, 1)
    p_val = float(2.0 * stats.t.sf(abs(t_val), df=df_resid))
    return {"beta": b, "se_hc3": se, "t_hc3": float(t_val), "p_hc3": p_val, "n": int(n), "df_resid": int(df_resid)}


def fit_huber_irls(y: np.ndarray, X: np.ndarray, target_col_idx: int = 1, c: float = 1.345, max_iter: int = 40) -> dict:
    """Huber-T IRLS robust regression with sandwich SE."""
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    n, k = X.shape
    if n <= k + 2:
        return {"beta_huber": np.nan, "p_huber": np.nan}
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    for _ in range(max_iter):
        resid = y - X @ beta
        mad = np.median(np.abs(resid - np.median(resid))) / 0.67448975
        scale = max(mad, 1e-6)
        u = resid / scale
        abs_u = np.maximum(np.abs(u), 1e-12)
        w = np.where(abs_u <= c, 1.0, c / abs_u)
        Xw = X * w[:, None]
        beta_new, _, _, _ = np.linalg.lstsq(Xw, y * w, rcond=None)
        if np.max(np.abs(beta_new - beta)) < 1e-6:
            beta = beta_new
            break
        beta = beta_new
    resid = y - X @ beta
    mad = np.median(np.abs(resid - np.median(resid))) / 0.67448975
    scale = max(mad, 1e-6)
    u = resid / scale
    abs_u = np.maximum(np.abs(u), 1e-12)
    w = np.where(abs_u <= c, 1.0, c / abs_u)
    XtWX_pinv = np.linalg.pinv((X * w[:, None]).T @ X)
    meat = (X * ((w * resid) ** 2)[:, None]).T @ X
    cov = XtWX_pinv @ meat @ XtWX_pinv
    se = float(np.sqrt(max(cov[target_col_idx, target_col_idx], 1e-18)))
    t_val = float(beta[target_col_idx] / se)
    p_val = float(2.0 * stats.t.sf(abs(t_val), df=max(n - k, 1)))
    return {"beta_huber": float(beta[target_col_idx]), "se_huber": se, "p_huber": p_val}


def dersimonian_laird(effects: np.ndarray, ses: np.ndarray) -> dict:
    """Random-effects meta-analysis across lineages."""
    eff = np.asarray(effects, dtype=float)
    se = np.asarray(ses, dtype=float)
    valid = np.isfinite(eff) & np.isfinite(se) & (se > 0)
    eff, se = eff[valid], se[valid]
    k = len(eff)
    if k == 0:
        return {"k": 0, "mu_re": np.nan, "se_re": np.nan, "p_re": np.nan, "I2": np.nan}
    if k == 1:
        z = eff[0] / se[0]
        return {"k": 1, "mu_re": float(eff[0]), "se_re": float(se[0]), "p_re": float(2 * stats.norm.sf(abs(z))), "I2": 0.0}
    w = 1.0 / (se ** 2)
    mu_fe = np.sum(w * eff) / np.sum(w)
    Q = float(np.sum(w * (eff - mu_fe) ** 2))
    df = k - 1
    C = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (Q - df) / max(C, 1e-12))
    w_re = 1.0 / (se ** 2 + tau2)
    mu_re = float(np.sum(w_re * eff) / np.sum(w_re))
    se_re = float(np.sqrt(1.0 / np.sum(w_re)))
    z_re = mu_re / se_re
    p_re = float(2.0 * stats.norm.sf(abs(z_re)))
    I2 = max(0.0, (Q - df) / Q) * 100.0 if Q > 0 else 0.0
    return {"k": int(k), "mu_re": mu_re, "se_re": se_re, "p_re": p_re, "I2": float(I2), "Q": Q}


def fit_logistic_l2(X: np.ndarray, y_bin: np.ndarray, l2: float = 1.0) -> np.ndarray:
    """L2-regularized logistic regression returning predicted probabilities P(y=1|X)."""
    X = np.asarray(X, dtype=float)
    y = np.asarray(y_bin, dtype=float)
    n, p = X.shape

    def loss_and_grad(w: np.ndarray):
        z = np.clip(X @ w, -30.0, 30.0)
        prob = special.expit(z)
        nll = -np.mean(y * np.log(np.clip(prob, 1e-12, 1.0)) + (1.0 - y) * np.log(np.clip(1.0 - prob, 1e-12, 1.0)))
        # Don't penalize intercept (col 0)
        pen = 0.5 * (l2 / n) * np.sum(w[1:] ** 2)
        grad = (X.T @ (prob - y)) / n
        grad[1:] += (l2 / n) * w[1:]
        return nll + pen, grad

    w0 = np.zeros(p, dtype=float)
    res = optimize.minimize(loss_and_grad, w0, jac=True, method="L-BFGS-B")
    return special.expit(np.clip(X @ res.x, -30.0, 30.0))


def e_value_from_smd(smd: float) -> float:
    """VanderWeele & Ding (2017) E-value conversion from standardized mean difference d."""
    d = abs(float(smd))
    rr = np.exp(0.91 * d)
    if rr < 1.0:
        rr = 1.0 / rr
    return float(rr + np.sqrt(rr * max(rr - 1.0, 0.0)))


def aipw_binary_ate(
    y: np.ndarray,
    treat: np.ndarray,
    W: np.ndarray,
    trim: tuple[float, float] = (0.05, 0.95),
    n_boot: int = 1000,
    seed: int = 20261130,
) -> dict:
    """Doubly Robust AIPW Average Treatment Effect with overlap trimming and bootstrap CI."""
    y = np.asarray(y, dtype=float)
    A = np.asarray(treat, dtype=float)
    W = np.asarray(W, dtype=float)
    X_ps = np.column_stack([np.ones(len(y)), W])
    e_hat = fit_logistic_l2(X_ps, A, l2=2.0)
    keep = (e_hat >= trim[0]) & (e_hat <= trim[1])
    if keep.sum() < 30 or A[keep].sum() < 10 or (1 - A[keep]).sum() < 10:
        return {"ate_aipw": np.nan, "ci_low": np.nan, "ci_high": np.nan, "p_boot": np.nan, "n_trimmed": int(keep.sum()), "e_value": np.nan}

    yt, At, Wt, et = y[keep], A[keep], W[keep], e_hat[keep]
    X_out = np.column_stack([np.ones(len(yt)), Wt])

    def _compute_aipw(y_v, a_v, x_v, e_v):
        idx1 = a_v == 1
        idx0 = a_v == 0
        b1, _, _, _ = np.linalg.lstsq(x_v[idx1], y_v[idx1], rcond=None)
        b0, _, _, _ = np.linalg.lstsq(x_v[idx0], y_v[idx0], rcond=None)
        mu1 = x_v @ b1
        mu0 = x_v @ b0
        psi = (mu1 - mu0) + (a_v * (y_v - mu1)) / e_v - ((1.0 - a_v) * (y_v - mu0)) / (1.0 - e_v)
        return float(np.mean(psi)), float(np.std(psi, ddof=1) / np.sqrt(len(psi)))

    ate, se_if = _compute_aipw(yt, At, X_out, et)
    # Compute IPW-weighted SMD covariate balance on first 4 non-intercept continuous covariates
    w_ipw = np.where(At == 1, 1.0 / et, 1.0 / (1.0 - et))
    max_smd_post = 0.0
    for j in range(min(4, Wt.shape[1])):
        col = Wt[:, j]
        m1 = np.average(col[At == 1], weights=w_ipw[At == 1])
        m0 = np.average(col[At == 0], weights=w_ipw[At == 0])
        v1 = np.var(col[At == 1])
        v0 = np.var(col[At == 0])
        pooled_sd = np.sqrt(0.5 * (v1 + v0) + 1e-12)
        max_smd_post = max(max_smd_post, abs(m1 - m0) / pooled_sd)

    rng = np.random.default_rng(seed)
    boot_ates = np.empty(n_boot, dtype=float)
    n_t = len(yt)
    for b in range(n_boot):
        idx = rng.integers(0, n_t, size=n_t)
        ab = At[idx]
        if ab.sum() < 5 or (1 - ab).sum() < 5:
            boot_ates[b] = ate
            continue
        boot_ates[b], _ = _compute_aipw(yt[idx], ab, X_out[idx], et[idx])

    ci_lo, ci_hi = np.percentile(boot_ates, [2.5, 97.5])
    z_val = ate / max(se_if, 1e-12)
    p_val = float(2.0 * stats.norm.sf(abs(z_val)))
    pooled_y_sd = float(np.std(yt, ddof=1) + 1e-12)
    smd_eff = ate / pooled_y_sd
    return {
        "ate_aipw": float(ate),
        "se_if": float(se_if),
        "ci_low": float(ci_lo),
        "ci_high": float(ci_hi),
        "p_aipw": p_val,
        "n_trimmed": int(keep.sum()),
        "n_total": int(len(y)),
        "max_ipw_smd": float(max_smd_post),
        "smd_outcome": float(smd_eff),
        "e_value": e_value_from_smd(smd_eff),
    }


def build_design_matrix(
    df: pd.DataFrame,
    exposure_col: str,
    covariate_cols: list[str],
    lineage_col: str | None = "OncotreeLineage",
    min_lineage_n: int = 10,
) -> tuple[np.ndarray, list[str], np.ndarray]:
    """Build numeric design matrix [Intercept, exposure, covariates, lineage_dummies] dropping missing rows."""
    cols_needed = [exposure_col] + covariate_cols + ([lineage_col] if lineage_col else [])
    sub = df.dropna(subset=cols_needed).copy()
    parts = [np.ones((len(sub), 1), dtype=float), sub[[exposure_col]].to_numpy(dtype=float)]
    names = ["Intercept", exposure_col]
    for c in covariate_cols:
        v = sub[c].to_numpy(dtype=float)
        parts.append(v[:, None])
        names.append(c)
    if lineage_col:
        counts = sub[lineage_col].value_counts()
        lin_clean = sub[lineage_col].where(sub[lineage_col].map(counts) >= min_lineage_n, "Other_Small")
        dummies = pd.get_dummies(lin_clean, prefix="Lin", drop_first=True, dtype=float)
        if dummies.shape[1] > 0:
            parts.append(dummies.to_numpy(dtype=float))
            names.extend(dummies.columns.tolist())
    X = np.hstack(parts)
    return X, names, sub.index.to_numpy()
