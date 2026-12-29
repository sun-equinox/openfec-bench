"""Publication-grade statistical evaluation utilities for OpenFEC-Bench."""

from __future__ import annotations

from typing import Any, Callable, Sequence

import numpy as np
from scipy import stats as sp_stats


def _clean_1d(values: Sequence[float] | np.ndarray) -> np.ndarray:
    arr = np.asarray(values, dtype=float).ravel()
    return arr[np.isfinite(arr)]


def wilson_ci(k: int, n: int, alpha: float = 0.05) -> dict[str, float | int]:
    """Exact Wilson score confidence interval for a binomial proportion k / n."""
    k_i, n_i = int(k), int(n)
    if n_i <= 0:
        return {"k": k_i, "n": n_i, "rate": float("nan"), "ci_low": float("nan"), "ci_high": float("nan")}
    if not (0 <= k_i <= n_i):
        raise ValueError(f"k={k_i} must satisfy 0 <= k <= n={n_i}.")
    p = k_i / n_i
    z = float(sp_stats.norm.ppf(1.0 - alpha / 2.0))
    z2 = z * z
    denom = 1.0 + z2 / n_i
    center = (p + z2 / (2.0 * n_i)) / denom
    half = (z / denom) * float(np.sqrt(p * (1.0 - p) / n_i + z2 / (4.0 * n_i * n_i)))
    return {
        "k": k_i,
        "n": n_i,
        "rate": float(p),
        "ci_low": float(max(0.0, center - half)),
        "ci_high": float(min(1.0, center + half)),
    }


def bootstrap_ci(
    values: Sequence[float] | np.ndarray,
    stat_fn: Callable[[np.ndarray], float] = np.median,
    *,
    n_boot: int = 10000,
    alpha: float = 0.05,
    seed: int = 42,
    method: str = "percentile",
) -> dict[str, float | int]:
    """Deterministic bootstrap confidence interval for a 1-D sample statistic."""
    x = _clean_1d(values)
    n = int(x.size)
    if n == 0:
        return {"n": 0, "estimate": float("nan"), "ci_low": float("nan"), "ci_high": float("nan"), "se": float("nan")}
    est = float(stat_fn(x))
    if n == 1 or np.all(x == x[0]):
        return {"n": n, "estimate": est, "ci_low": est, "ci_high": est, "se": 0.0}

    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(int(n_boot), n))
    samples = x[idx]
    if stat_fn is np.median:
        boot = np.median(samples, axis=1)
    elif stat_fn is np.mean:
        boot = np.mean(samples, axis=1)
    else:
        boot = np.array([float(stat_fn(row)) for row in samples], dtype=float)
    boot = boot[np.isfinite(boot)]
    if boot.size == 0:
        return {"n": n, "estimate": est, "ci_low": float("nan"), "ci_high": float("nan"), "se": float("nan")}

    lo_q, hi_q = alpha / 2.0, 1.0 - alpha / 2.0
    if method == "bca" and n >= 3:
        prop = float(np.mean(boot < est))
        if 0.0 < prop < 1.0:
            z0 = float(sp_stats.norm.ppf(prop))
            jack = np.array([float(stat_fn(np.delete(x, i))) for i in range(n)], dtype=float)
            j_diff = float(np.mean(jack)) - jack
            denom = 6.0 * float(np.sum(j_diff ** 2) ** 1.5)
            acc = float(np.sum(j_diff ** 3) / denom) if denom > 0.0 else 0.0
            z_lo = float(sp_stats.norm.ppf(lo_q))
            z_hi = float(sp_stats.norm.ppf(hi_q))
            d_lo = 1.0 - acc * (z0 + z_lo)
            d_hi = 1.0 - acc * (z0 + z_hi)
            if abs(d_lo) > 1e-12 and abs(d_hi) > 1e-12:
                lo_q = float(np.clip(sp_stats.norm.cdf(z0 + (z0 + z_lo) / d_lo), 0.0, 1.0))
                hi_q = float(np.clip(sp_stats.norm.cdf(z0 + (z0 + z_hi) / d_hi), 0.0, 1.0))
    elif method != "percentile":
        raise ValueError(f"Unknown bootstrap method '{method}'; expected 'percentile' or 'bca'.")

    ci_low, ci_high = np.quantile(boot, [lo_q, hi_q])
    return {
        "n": n,
        "estimate": est,
        "ci_low": float(ci_low),
        "ci_high": float(ci_high),
        "se": float(np.std(boot, ddof=1)),
    }


def bootstrap_ratio_ci(
    a: Sequence[float] | np.ndarray,
    b: Sequence[float] | np.ndarray,
    stat_fn: Callable[[np.ndarray], float] = np.median,
    *,
    paired: bool = False,
    n_boot: int = 10000,
    alpha: float = 0.05,
    seed: int = 42,
) -> dict[str, float | int]:
    """Bootstrap CI for stat_fn(a) / stat_fn(b) and percent change 100 * (ratio - 1)."""
    if paired:
        a_arr = np.asarray(a, dtype=float).ravel()
        b_arr = np.asarray(b, dtype=float).ravel()
        if a_arr.shape != b_arr.shape:
            raise ValueError(f"Paired samples must have equal length; got {a_arr.shape} vs {b_arr.shape}.")
        mask = np.isfinite(a_arr) & np.isfinite(b_arr)
        xa, xb = a_arr[mask], b_arr[mask]
        na = nb = int(xa.size)
    else:
        xa = _clean_1d(a)
        xb = _clean_1d(b)
        na, nb = int(xa.size), int(xb.size)

    empty = {
        "n_a": na, "n_b": nb, "ratio": float("nan"), "ci_low": float("nan"),
        "ci_high": float("nan"), "pct_change": float("nan"),
        "pct_ci_low": float("nan"), "pct_ci_high": float("nan"),
    }
    if na == 0 or nb == 0:
        return empty
    est_a, est_b = float(stat_fn(xa)), float(stat_fn(xb))
    if est_b == 0.0:
        return empty
    ratio = est_a / est_b

    rng = np.random.default_rng(seed)
    if paired:
        idx = rng.integers(0, na, size=(int(n_boot), na))
        sa, sb = xa[idx], xb[idx]
    else:
        sa = xa[rng.integers(0, na, size=(int(n_boot), na))]
        sb = xb[rng.integers(0, nb, size=(int(n_boot), nb))]

    if stat_fn is np.median:
        ba, bb = np.median(sa, axis=1), np.median(sb, axis=1)
    elif stat_fn is np.mean:
        ba, bb = np.mean(sa, axis=1), np.mean(sb, axis=1)
    else:
        ba = np.array([float(stat_fn(r)) for r in sa], dtype=float)
        bb = np.array([float(stat_fn(r)) for r in sb], dtype=float)

    valid = np.isfinite(ba) & np.isfinite(bb) & (bb != 0.0)
    ratios = ba[valid] / bb[valid]
    if ratios.size == 0:
        return empty
    lo, hi = np.quantile(ratios, [alpha / 2.0, 1.0 - alpha / 2.0])
    return {
        "n_a": na,
        "n_b": nb,
        "ratio": float(ratio),
        "ci_low": float(lo),
        "ci_high": float(hi),
        "pct_change": float(100.0 * (ratio - 1.0)),
        "pct_ci_low": float(100.0 * (lo - 1.0)),
        "pct_ci_high": float(100.0 * (hi - 1.0)),
    }


def cliffs_delta(
    x: Sequence[float] | np.ndarray,
    y: Sequence[float] | np.ndarray,
) -> dict[str, float | str]:
    """Compute Cliff's delta effect size and Romano (2006) magnitude label."""
    xa, ya = _clean_1d(x), _clean_1d(y)
    if xa.size == 0 or ya.size == 0:
        return {"delta": float("nan"), "magnitude": "undefined"}
    # Exact pairwise dominance via broadcasting for moderate sizes, or rank formula for large sizes.
    if xa.size * ya.size <= 2_000_000:
        diff = xa[:, None] - ya[None, :]
        delta = float((np.sum(diff > 0.0) - np.sum(diff < 0.0)) / (xa.size * ya.size))
    else:
        u_stat = float(sp_stats.mannwhitneyu(xa, ya, alternative="two-sided").statistic)
        delta = float((2.0 * u_stat) / (xa.size * ya.size) - 1.0)
    ad = abs(delta)
    if ad < 0.147:
        mag = "negligible"
    elif ad < 0.33:
        mag = "small"
    elif ad < 0.474:
        mag = "medium"
    else:
        mag = "large"
    return {"delta": delta, "magnitude": mag}


def wilcoxon_paired(
    x: Sequence[float] | np.ndarray,
    y: Sequence[float] | np.ndarray,
    *,
    alternative: str = "two-sided",
) -> dict[str, float | int]:
    """Paired Wilcoxon signed-rank test with matched-pairs rank-biserial effect size."""
    xa = np.asarray(x, dtype=float).ravel()
    ya = np.asarray(y, dtype=float).ravel()
    if xa.shape != ya.shape:
        raise ValueError(f"Paired arrays must have identical shape; got {xa.shape} vs {ya.shape}.")
    mask = np.isfinite(xa) & np.isfinite(ya)
    d = xa[mask] - ya[mask]
    n_pairs = int(d.size)
    nz = d[d != 0.0]
    n_nz = int(nz.size)
    if n_pairs == 0:
        return {
            "n_pairs": 0, "n_nonzero": 0, "statistic": float("nan"),
            "p_value": float("nan"), "median_diff": float("nan"),
            "rank_biserial": float("nan"),
        }
    med_diff = float(np.median(d))
    if n_nz == 0:
        return {
            "n_pairs": n_pairs, "n_nonzero": 0, "statistic": 0.0,
            "p_value": 1.0, "median_diff": med_diff, "rank_biserial": 0.0,
        }
    ranks = sp_stats.rankdata(np.abs(nz))
    w_pos = float(np.sum(ranks[nz > 0.0]))
    w_neg = float(np.sum(ranks[nz < 0.0]))
    r_rb = (w_pos - w_neg) / (w_pos + w_neg)
    res = sp_stats.wilcoxon(nz, alternative=alternative, method="auto")
    return {
        "n_pairs": n_pairs,
        "n_nonzero": n_nz,
        "statistic": float(res.statistic),
        "p_value": float(res.pvalue),
        "median_diff": med_diff,
        "rank_biserial": float(r_rb),
    }


def mann_whitney_u(
    x: Sequence[float] | np.ndarray,
    y: Sequence[float] | np.ndarray,
    *,
    alternative: str = "two-sided",
) -> dict[str, float | int | str]:
    """Two-sample Mann-Whitney U test with Cliff's delta / rank-biserial effect size."""
    xa, ya = _clean_1d(x), _clean_1d(y)
    nx, ny = int(xa.size), int(ya.size)
    if nx == 0 or ny == 0:
        return {
            "n_x": nx, "n_y": ny, "u_statistic": float("nan"), "p_value": float("nan"),
            "cliffs_delta": float("nan"), "magnitude": "undefined",
        }
    res = sp_stats.mannwhitneyu(xa, ya, alternative=alternative)
    cd = cliffs_delta(xa, ya)
    return {
        "n_x": nx,
        "n_y": ny,
        "u_statistic": float(res.statistic),
        "p_value": float(res.pvalue),
        "cliffs_delta": float(cd["delta"]),
        "magnitude": str(cd["magnitude"]),
    }


def benjamini_hochberg(
    p_values: Sequence[float] | np.ndarray,
    alpha: float = 0.05,
) -> dict[str, Any]:
    """Benjamini-Hochberg FDR adjustment returning q-values and rejection flags."""
    p = np.asarray(p_values, dtype=float).ravel()
    q = np.full_like(p, np.nan, dtype=float)
    valid_idx = np.where(np.isfinite(p))[0]
    m = int(valid_idx.size)
    if m > 0:
        pv = np.clip(p[valid_idx], 0.0, 1.0)
        order = np.argsort(pv, kind="mergesort")
        ranks = np.arange(1, m + 1, dtype=float)
        scaled = pv[order] * (m / ranks)
        monotone = np.minimum.accumulate(scaled[::-1])[::-1]
        monotone = np.clip(monotone, 0.0, 1.0)
        q_valid = np.empty(m, dtype=float)
        q_valid[order] = monotone
        q[valid_idx] = q_valid
    rejected = [bool(np.isfinite(v) and v <= alpha) for v in q]
    return {
        "m_tested": m,
        "alpha": float(alpha),
        "q_values": [float(v) if np.isfinite(v) else float("nan") for v in q],
        "rejected": rejected,
    }


def power_law_fit(
    x: Sequence[float] | np.ndarray,
    y: Sequence[float] | np.ndarray,
    *,
    alpha: float = 0.05,
    n_boot: int = 5000,
    seed: int = 42,
) -> dict[str, Any]:
    """Log-log OLS power-law fit y = c * x^b with analytical Student-t CI, bootstrap CI, and LOO range."""
    xa = np.asarray(x, dtype=float).ravel()
    ya = np.asarray(y, dtype=float).ravel()
    if xa.shape != ya.shape:
        raise ValueError(f"x and y must have equal length; got {xa.shape} vs {ya.shape}.")
    mask = np.isfinite(xa) & np.isfinite(ya) & (xa > 0.0) & (ya > 0.0)
    lx, ly = np.log(xa[mask]), np.log(ya[mask])
    n = int(lx.size)
    if n < 2 or float(np.std(lx)) == 0.0:
        return {
            "n": n, "exponent": float("nan"), "prefactor": float("nan"),
            "r_squared": float("nan"), "se_exponent": float("nan"),
            "ci_low_t": float("nan"), "ci_high_t": float("nan"),
            "ci_low_boot": float("nan"), "ci_high_boot": float("nan"),
            "loo_exponent_min": float("nan"), "loo_exponent_max": float("nan"),
        }

    reg = sp_stats.linregress(lx, ly)
    b = float(reg.slope)
    a = float(reg.intercept)
    r2 = float(reg.rvalue ** 2)
    se = float(reg.stderr) if n > 2 else float("nan")
    if n > 2 and np.isfinite(se):
        t_crit = float(sp_stats.t.ppf(1.0 - alpha / 2.0, df=n - 2))
        ci_lo_t, ci_hi_t = b - t_crit * se, b + t_crit * se
    else:
        ci_lo_t, ci_hi_t = float("nan"), float("nan")

    # Pairs bootstrap CI (filter degenerate draws with zero x variance)
    ci_lo_b, ci_hi_b = float("nan"), float("nan")
    if n >= 3:
        rng = np.random.default_rng(seed)
        idx = rng.integers(0, n, size=(int(n_boot), n))
        bx, by = lx[idx], ly[idx]
        mx, my = bx.mean(axis=1, keepdims=True), by.mean(axis=1, keepdims=True)
        dx = bx - mx
        sxx = np.sum(dx * dx, axis=1)
        sxy = np.sum(dx * (by - my), axis=1)
        valid = sxx > 1e-12
        if np.any(valid):
            slopes = sxy[valid] / sxx[valid]
            ci_lo_b, ci_hi_b = [float(v) for v in np.quantile(slopes, [alpha / 2.0, 1.0 - alpha / 2.0])]

    loo_slopes: list[float] = []
    if n >= 3:
        for i in range(n):
            lx_i = np.delete(lx, i)
            ly_i = np.delete(ly, i)
            if float(np.std(lx_i)) > 0.0:
                loo_slopes.append(float(sp_stats.linregress(lx_i, ly_i).slope))

    return {
        "n": n,
        "exponent": b,
        "intercept_log": a,
        "prefactor": float(np.exp(a)),
        "r_squared": r2,
        "se_exponent": se,
        "ci_low_t": float(ci_lo_t),
        "ci_high_t": float(ci_hi_t),
        "ci_low_boot": float(ci_lo_b),
        "ci_high_boot": float(ci_hi_b),
        "loo_exponent_min": float(min(loo_slopes)) if loo_slopes else float("nan"),
        "loo_exponent_max": float(max(loo_slopes)) if loo_slopes else float("nan"),
    }


def scaling_sensitivity_analysis(
    rows: Sequence[dict[str, Any]],
    *,
    x_key: str = "nv",
    y_key: str = "avg_step_ms",
    method_key: str = "method",
    converged_key: str = "converged",
    rich_key: str = "rich_mode",
    seed: int = 42,
) -> dict[str, dict[str, Any]]:
    """Run power-law fits with & without non-converged outliers and rich-medium subsets."""
    by_method: dict[str, list[dict[str, Any]]] = {}
    for row in rows:
        by_method.setdefault(str(row[method_key]), []).append(row)

    out: dict[str, dict[str, Any]] = {}
    for method, mrows in sorted(by_method.items()):
        conv_rows = [r for r in mrows if bool(r.get(converged_key, True))]
        std_conv_rows = [r for r in conv_rows if not bool(r.get(rich_key, False))]
        rich_conv_rows = [r for r in conv_rows if bool(r.get(rich_key, False))]
        subsets = {
            "all_rows": mrows,
            "converged_only": conv_rows,
            "converged_standard_medium": std_conv_rows,
            "converged_rich_medium": rich_conv_rows,
        }
        method_res: dict[str, Any] = {}
        for label, sub in subsets.items():
            if len(sub) >= 2:
                method_res[label] = power_law_fit(
                    [float(r[x_key]) for r in sub],
                    [float(r[y_key]) for r in sub],
                    seed=seed,
                )
        out[method] = method_res
    return out
