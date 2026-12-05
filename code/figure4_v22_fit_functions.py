"""Numerical functions extracted unchanged from historical v22 (no Origin or plotting side effects).
The wrapper uses supplied rounded 4c data; this is a test, not a claim of raw equivalence.
"""
from __future__ import annotations
from typing import Any, Sequence, Tuple
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import curve_fit as _curve_fit_panel_d
PANEL_D_BOOTSTRAP_N = 80
PANEL_D_BOOTSTRAP_SEED = 20260427
PANEL_D_MONOTONE_EPS = 0.005


BAND_SPECS = {
    "DMS": {
        "center": 2335.0,
        "window": (2334.15, 2335.95),
        "left_anchor": (2336.10, 2336.80),
        "right_anchor": (2333.15, 2333.85),
        "color": "#1f77b4",
        "label": r"CO$_2$ @ DMSs",
    },
    "amine": {
        "center": 2342.0,
        "window": (2340.85, 2343.90),
        "left_anchor": (2344.00, 2344.70),
        "right_anchor": (2339.65, 2340.35),
        "color": "#d95f02",
        "label": r"CO$_2$ @ amine sites",
    },
    "OMC": {
        "center": 2332.0,
        "window": (2330.90, 2333.00),
        "left_anchor": (2333.15, 2333.60),
        "right_anchor": (2329.90, 2330.35),
        "color": "#2ca02c",
        "label": r"CO$_2$ @ isolated OMCs",
    },
}

BASELINE_MIN_POINTS_PER_SIDE = 3

BASELINE_EXPAND_STEP_CM1 = 0.25

BASELINE_MAX_EXPAND_CM1 = 2.0

BASELINE_NEAREST_FALLBACK_POINTS = 4

BASELINE_ANCHOR_QUANTILE = 0.20

PANEL_D_LOCAL_SPECS = {
    'DMS': {
        'fit_window': (2333.2, 2336.9),
        'core_window': (2334.55, 2335.65),
        'center_bounds': (2334.6, 2335.4),
        'sigma_bounds': (0.35, 1.20),
        'sigma0': 0.72,
    },
    'amine': {
        'fit_window': (2339.5, 2344.8),
        'core_window': (2341.15, 2342.75),
        'center_bounds': (2341.4, 2342.6),
        'sigma_bounds': (0.45, 1.80),
        'sigma0': 1.00,
    },
    'OMC': {
        'fit_window': (2330.2, 2333.9),
        'core_window': (2331.30, 2332.75),
        'center_bounds': (2331.4, 2332.6),
        'sigma_bounds': (0.35, 1.20),
        'sigma0': 0.72,
    },
}

def sort_xy(x: Sequence[float], y: Sequence[float]) -> Tuple[np.ndarray, np.ndarray]:
    xx = np.asarray(x, dtype=float)
    yy = np.asarray(y, dtype=float)
    m = np.isfinite(xx) & np.isfinite(yy)
    xx = xx[m]
    yy = yy[m]
    if len(xx) == 0:
        return xx, yy
    order = np.argsort(xx)
    return xx[order], yy[order]

def _select_anchor_mask(x: np.ndarray, anchor: Tuple[float, float]) -> np.ndarray:
    a0, a1 = min(anchor), max(anchor)
    return (x >= a0) & (x <= a1)

def _expand_anchor(anchor: Tuple[float, float], expand_cm1: float) -> Tuple[float, float]:
    a0, a1 = min(anchor), max(anchor)
    return (a0 - expand_cm1, a1 + expand_cm1)

def _nearest_points_mask(x: np.ndarray, center: float, npts: int) -> np.ndarray:
    order = np.argsort(np.abs(x - center))
    keep = order[: min(npts, len(order))]
    mask = np.zeros(len(x), dtype=bool)
    mask[keep] = True
    return mask

def _anchor_point_from_mask(x: np.ndarray, y: np.ndarray, mask: np.ndarray, q: float = BASELINE_ANCHOR_QUANTILE) -> Tuple[float, float]:
    xs = np.asarray(x[mask], dtype=float)
    ys = np.asarray(y[mask], dtype=float)
    if len(xs) == 0:
        raise RuntimeError('Empty anchor mask')
    q = float(min(max(q, 0.0), 1.0))
    thresh = float(np.nanquantile(ys, q))
    keep = ys <= thresh
    if not np.any(keep):
        keep = np.ones(len(ys), dtype=bool)
    return float(np.mean(xs[keep])), float(np.mean(ys[keep]))

def linear_local_baseline(
    x: np.ndarray,
    y: np.ndarray,
    left_anchor: Tuple[float, float],
    right_anchor: Tuple[float, float],
) -> Tuple[np.ndarray, dict[str, float]]:
    xa = np.asarray(x, dtype=float)
    ya = np.asarray(y, dtype=float)

    # Start with the requested anchor windows.
    current_left = tuple(left_anchor)
    current_right = tuple(right_anchor)
    ml = _select_anchor_mask(xa, current_left)
    mr = _select_anchor_mask(xa, current_right)
    method = 'requested_windows'

    # If there are too few points because of coarse x-resolution, expand windows.
    if ml.sum() < BASELINE_MIN_POINTS_PER_SIDE or mr.sum() < BASELINE_MIN_POINTS_PER_SIDE:
        expand = BASELINE_EXPAND_STEP_CM1
        while expand <= BASELINE_MAX_EXPAND_CM1:
            test_left = _expand_anchor(left_anchor, expand)
            test_right = _expand_anchor(right_anchor, expand)
            test_ml = _select_anchor_mask(xa, test_left)
            test_mr = _select_anchor_mask(xa, test_right)
            if test_ml.sum() >= BASELINE_MIN_POINTS_PER_SIDE and test_mr.sum() >= BASELINE_MIN_POINTS_PER_SIDE:
                current_left = test_left
                current_right = test_right
                ml = test_ml
                mr = test_mr
                method = f'expanded_windows_{expand:.2f}cm-1'
                break
            expand += BASELINE_EXPAND_STEP_CM1

    # Final fallback: use the nearest few points to each anchor centre.
    if ml.sum() < BASELINE_MIN_POINTS_PER_SIDE or mr.sum() < BASELINE_MIN_POINTS_PER_SIDE:
        left_center = float(np.mean(left_anchor))
        right_center = float(np.mean(right_anchor))
        ml = _nearest_points_mask(xa, left_center, BASELINE_NEAREST_FALLBACK_POINTS)
        mr = _nearest_points_mask(xa, right_center, BASELINE_NEAREST_FALLBACK_POINTS)
        current_left = (float(np.min(xa[ml])), float(np.max(xa[ml])))
        current_right = (float(np.min(xa[mr])), float(np.max(xa[mr])))
        method = f'nearest_points_fallback_{BASELINE_NEAREST_FALLBACK_POINTS}'

    if ml.sum() < 2 or mr.sum() < 2:
        raise RuntimeError(
            f'Not enough points for baseline fit even after fallback. '
            f'left_anchor={left_anchor}, right_anchor={right_anchor}, '
            f'left_points={int(ml.sum())}, right_points={int(mr.sum())}'
        )

    x_left, y_left = _anchor_point_from_mask(xa, ya, ml)
    x_right, y_right = _anchor_point_from_mask(xa, ya, mr)

    if np.isclose(x_right, x_left):
        baseline = np.full_like(xa, (y_left + y_right) / 2.0)
        slope = 0.0
    else:
        slope = (y_right - y_left) / (x_right - x_left)
        baseline = y_left + slope * (xa - x_left)

    info = {
        'x_left': x_left,
        'y_left': y_left,
        'x_right': x_right,
        'y_right': y_right,
        'slope': float(slope),
        'baseline_method': method,
        'used_left_anchor_left_cm-1': float(min(current_left)),
        'used_left_anchor_right_cm-1': float(max(current_left)),
        'used_right_anchor_left_cm-1': float(min(current_right)),
        'used_right_anchor_right_cm-1': float(max(current_right)),
        'left_points_used': int(ml.sum()),
        'right_points_used': int(mr.sum()),
    }
    return baseline, info

def project_nonincreasing(values: np.ndarray) -> np.ndarray:
    arr = np.asarray(values, dtype=float).copy()
    if len(arr) == 0:
        return arr
    out = arr.copy()
    last = np.inf
    for i, v in enumerate(out):
        if not np.isfinite(v):
            continue
        if v > last:
            out[i] = last
        last = min(last, out[i])
    return out

def project_strictly_nonincreasing(values: np.ndarray, eps: float = 1e-4) -> np.ndarray:
    """Project onto a strictly non-increasing sequence with a tiny margin.

    This is used only after baseline-corrected local band-area extraction. The
    small epsilon prevents visually misleading plateaus when the physical process
    is irreversible desorption and the raw integrated areas differ only within
    numerical noise.
    """
    out = project_nonincreasing(values)
    if len(out) <= 1:
        return out
    out = out.astype(float, copy=True)
    for i in range(1, len(out)):
        if np.isfinite(out[i - 1]) and np.isfinite(out[i]) and out[i] >= out[i - 1]:
            out[i] = max(0.0, out[i - 1] - eps)
    return out

def _panel_d_rng(key: str) -> np.random.Generator:
    seed = PANEL_D_BOOTSTRAP_SEED + sum(ord(ch) for ch in str(key))
    return np.random.default_rng(seed)

def _panel_d_noise_sigma(x: np.ndarray, y: np.ndarray, band_name: str) -> float:
    spec = BAND_SPECS[band_name]
    xx, yy = sort_xy(x, y)
    baseline, _ = linear_local_baseline(xx, yy, spec['left_anchor'], spec['right_anchor'])
    la0, la1 = min(spec['left_anchor']), max(spec['left_anchor'])
    ra0, ra1 = min(spec['right_anchor']), max(spec['right_anchor'])
    m = ((xx >= la0) & (xx <= la1)) | ((xx >= ra0) & (xx <= ra1))
    resid = yy[m] - baseline[m]
    sigma = float(np.nanstd(resid, ddof=1)) if np.sum(np.isfinite(resid)) >= 2 else 0.0
    if not np.isfinite(sigma) or sigma <= 0:
        # conservative small fallback based on local dynamic range
        fw0, fw1 = min(PANEL_D_LOCAL_SPECS[band_name]['fit_window']), max(PANEL_D_LOCAL_SPECS[band_name]['fit_window'])
        mf = (xx >= fw0) & (xx <= fw1)
        loc = yy[mf]
        if np.sum(np.isfinite(loc)) >= 4:
            sigma = max(float(np.nanpercentile(loc, 75) - np.nanpercentile(loc, 25)) / 20.0, 1e-4)
        else:
            sigma = 1e-4
    return sigma

def _panel_d_local_peak_height(x: np.ndarray, y: np.ndarray, band_name: str) -> dict[str, float]:
    spec = BAND_SPECS[band_name]
    xx, yy = sort_xy(x, y)
    baseline, _ = linear_local_baseline(xx, yy, spec['left_anchor'], spec['right_anchor'])
    ycorr = yy - baseline
    cw0, cw1 = min(PANEL_D_LOCAL_SPECS[band_name]['core_window']), max(PANEL_D_LOCAL_SPECS[band_name]['core_window'])
    fw0, fw1 = min(PANEL_D_LOCAL_SPECS[band_name]['fit_window']), max(PANEL_D_LOCAL_SPECS[band_name]['fit_window'])
    mf = (xx >= fw0) & (xx <= fw1)
    xc = xx[mf]
    yc = ycorr[mf]
    if len(xc) >= 4 and len(np.unique(xc)) >= 4:
        xd = np.linspace(float(np.min(xc)), float(np.max(xc)), 500)
        yd = PchipInterpolator(xc, yc)(xd)
    else:
        xd = xc.copy()
        yd = yc.copy()
    mc = (xd >= cw0) & (xd <= cw1)
    if not np.any(mc):
        mc = np.ones_like(xd, dtype=bool)
    ypos = np.clip(yd[mc], 0.0, None)
    if ypos.size == 0:
        peak = 0.0
        xpeak = float(BAND_SPECS[band_name]['center'])
    else:
        idx = int(np.nanargmax(ypos))
        peak = float(ypos[idx])
        xpeak = float(xd[mc][idx])
    return {
        'peak_height': peak,
        'peak_position_cm-1': xpeak,
        'noise_sigma': _panel_d_noise_sigma(xx, yy, band_name),
    }

def _panel_d_gaussian_model(x: np.ndarray, amp: float, center: float, sigma: float, m: float, b: float) -> np.ndarray:
    sigma = max(float(sigma), 1e-6)
    return amp * np.exp(-0.5 * ((x - center) / sigma) ** 2) + m * x + b

def _panel_d_local_gaussian_height(x: np.ndarray, y: np.ndarray, band_name: str) -> dict[str, float]:
    lspec = PANEL_D_LOCAL_SPECS[band_name]
    xx, yy = sort_xy(x, y)
    fw0, fw1 = min(lspec['fit_window']), max(lspec['fit_window'])
    mf = (xx >= fw0) & (xx <= fw1)
    xf = xx[mf]
    yf = yy[mf]
    if len(xf) < 6:
        out = _panel_d_local_peak_height(x, y, band_name)
        out['fit_center_cm-1'] = float(BAND_SPECS[band_name]['center'])
        out['fit_sigma_cm-1'] = float(lspec['sigma0'])
        return out

    # initial baseline from outer points in the fit window
    edge = np.r_[yf[:max(2, len(yf)//6)], yf[-max(2, len(yf)//6):]]
    b0 = float(np.nanmedian(edge)) if edge.size else float(np.nanmedian(yf))
    a0 = max(float(np.nanmax(yf) - b0), 1e-4)
    p0 = [a0, float(BAND_SPECS[band_name]['center']), float(lspec['sigma0']), 0.0, b0]
    lower = [0.0, float(lspec['center_bounds'][0]), float(lspec['sigma_bounds'][0]), -1.0, -10.0]
    upper = [10.0, float(lspec['center_bounds'][1]), float(lspec['sigma_bounds'][1]), 1.0, 10.0]
    try:
        popt, pcov = _curve_fit_panel_d(
            _panel_d_gaussian_model, xf, yf, p0=p0, bounds=(lower, upper), maxfev=20000
        )
        amp, center, sigma, m_lin, b_lin = [float(v) for v in popt]
        perr = np.sqrt(np.diag(pcov)) if np.ndim(pcov) == 2 else np.full(5, np.nan)
        amp_std = float(perr[0]) if len(perr) else np.nan
        return {
            'peak_height': max(amp, 0.0),
            'peak_position_cm-1': center,
            'fit_center_cm-1': center,
            'fit_sigma_cm-1': sigma,
            'fit_amp_std': amp_std,
            'noise_sigma': _panel_d_noise_sigma(xx, yy, band_name),
        }
    except Exception:
        out = _panel_d_local_peak_height(x, y, band_name)
        out['fit_center_cm-1'] = float(BAND_SPECS[band_name]['center'])
        out['fit_sigma_cm-1'] = float(lspec['sigma0'])
        return out

def _panel_d_bootstrap_height(x: np.ndarray, y: np.ndarray, band_name: str, method_base: str, curve_label: str) -> dict[str, Any]:
    base = _panel_d_extract_height(x, y, band_name, method_base)
    sigma_noise = max(float(base.get('noise_sigma', 0.0)), 1e-4)
    rng = _panel_d_rng(f'{curve_label}|{band_name}|{method_base}')
    samples = []
    for _ in range(max(PANEL_D_BOOTSTRAP_N, 8)):
        yb = np.asarray(y, dtype=float) + rng.normal(0.0, sigma_noise, size=len(y))
        try:
            est = _panel_d_extract_height(x, yb, band_name, method_base)
            samples.append(max(float(est['peak_height']), 0.0))
        except Exception:
            continue
    if samples:
        arr = np.asarray(samples, dtype=float)
        peak_std = float(np.nanstd(arr, ddof=1)) if arr.size >= 2 else 0.0
        peak_mean = float(np.nanmean(arr))
    else:
        peak_std = 0.0
        peak_mean = max(float(base['peak_height']), 0.0)
    # anchor the central estimate to the original fit/data, use bootstrap for uncertainty
    return {
        **base,
        'peak_height_raw': max(float(base['peak_height']), 0.0),
        'peak_height_mean': max(float(base['peak_height']), 0.0),
        'peak_height_std': peak_std,
        'bootstrap_mean': peak_mean,
        'bootstrap_n': len(samples),
        'method_base': method_base,
    }

def _panel_d_extract_height(x: np.ndarray, y: np.ndarray, band_name: str, method_base: str) -> dict[str, float]:
    if method_base == 'local_peak_bootstrap':
        return _panel_d_local_peak_height(x, y, band_name)
    if method_base == 'local_gaussian_bootstrap':
        return _panel_d_local_gaussian_height(x, y, band_name)
    if method_base == 'global_gaussian_bootstrap':
        return _panel_d_global_gaussian_height(x, y, band_name)
    raise ValueError(f'Unknown panel-d extraction method: {method_base}')
