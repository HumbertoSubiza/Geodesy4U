# -*- coding: utf-8 -*-
"""
3D Geodetic Transformation (7 Parameters) — Instituto Geográfico Militar, 2026. WHSP
Transformation options:
  1. Helmert — Molodensky-Badekas (WLS - weighted centroid)
  2. Bursa-Wolf (WLS - EPSG:9606, geocentric origin X0 = [0, 0, 0]^T)
  3. Run both methods and compare statistically

Outputs generated in ./output/:
  - Detailed plain text report (.txt)
  - Parameters and correlation matrix (.csv)
  - Stations, residuals, and w-test diagnostics (.csv)
  - Station network and error ellipses (.geojson)
"""

import csv
import json
import re
from datetime import datetime
from pathlib import Path
import tkinter as tk
from tkinter import ttk, filedialog, messagebox, scrolledtext
import numpy as np

# Institutional program title
PROGRAM_TITLE = "3D Geodetic Transformation — 7 Parameters | Instituto Geográfico Militar, 2026. WHSP"

# Centralized output subdirectory
OUTPUT_DIR = Path("./output")

# Geodetic reference ellipsoid catalog (semi-major axis a [m], inverse flattening 1/f)
ELLIPSOIDS = {
    "GRS80": (6378137.0, 298.257222101),
    "WGS84": (6378137.0, 298.257223563),
    "INTL1924": (6378388.0, 297.0),
    "CLARKE1866": (6378206.4, 294.9786982),
    "BESSEL1841": (6377397.155, 299.1528128),
}

DEFAULT_ELLIPSOID = "GRS80"

ELLIPSE_SCALE_FACTORS = {
    "1sigma": 1.0,
    "95%": np.sqrt(5.991464547),
    "99%": np.sqrt(9.210340372),
}

DEFAULT_DATUM1 = [
    [2959094.2198, -4630116.9478, -3227701.6197],
    [3079627.5656, -4523470.9181, -3266170.6959],
    [3159113.6550, -4383681.9150, -3377817.0193],
    [3153246.7459, -4273958.0349, -3519881.4807],
    [3017453.1431, -4302024.6053, -3603432.3770],
    [2984238.4495, -4470491.7795, -3422370.8520],
    [2897404.6332, -4579798.8183, -3352187.4715],
    [2890178.2450, -4494436.7058, -3470993.0654],
    [3050667.5091, -4390562.7917, -3466901.6488],
    [2791629.7107, -4511712.7619, -3528315.9613],
    [2909138.8130, -4355442.1130, -3627792.9180],
]

DEFAULT_DATUM2 = [
    [2959094.24336, -4630117.14695, -3227701.23252],
    [3079627.33630, -4523472.33421, -3266171.82160],
    [3159113.09035, -4383682.63098, -3377817.16682],
    [3153246.78907, -4273958.22698, -3519881.19996],
    [3017452.65060, -4302024.87281, -3603431.54712],
    [2984238.86216, -4470492.94740, -3422371.20605],
    [2897404.11417, -4579799.00184, -3352186.67405],
    [2890178.88618, -4494438.44561, -3470993.35179],
    [3050667.38629, -4390563.76033, -3466901.90285],
    [2791630.04534, -4511714.46820, -3528316.12375],
    [2909138.85802, -4355442.31435, -3627792.64380],
]


# =============================================================================
# FILE PARSING (CSV / TXT)
# =============================================================================

def _split_line(line):
    if "," in line:
        return [tok.strip() for tok in line.split(",") if tok.strip() != ""]
    if ";" in line:
        return [tok.strip() for tok in line.split(";") if tok.strip() != ""]
    return re.split(r"\s+", line.strip())


def _is_float(value):
    try:
        float(value)
        return True
    except ValueError:
        return False


def load_combined_file(filepath):
    path = Path(filepath)
    if not path.is_file():
        raise FileNotFoundError(f"File not found:\n{filepath}")

    station_ids, datum1, datum2 = [], [], []
    with open(path, mode="r", encoding="utf-8-sig") as f:
        for line_num, raw_line in enumerate(f, start=1):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            parts = _split_line(line)

            if len(datum1) == 0 and not all(_is_float(x) for x in parts[-6:]):
                continue

            if len(parts) == 6 and all(_is_float(x) for x in parts):
                sid = f"PT_{len(datum1) + 1:02d}"
                vals = [float(x) for x in parts]
            elif len(parts) == 7 and all(_is_float(x) for x in parts[1:]):
                sid = parts[0]
                vals = [float(x) for x in parts[1:]]
            else:
                raise ValueError(
                    f"Invalid format on line {line_num} of '{path.name}'.\n"
                    "Expected 6 columns (X1,Y1,Z1,X2,Y2,Z2) or 7 columns (ID,X1,Y1,Z1,X2,Y2,Z2)."
                )

            station_ids.append(sid)
            datum1.append(vals[:3])
            datum2.append(vals[3:])

    if len(datum1) < 3:
        raise ValueError("The file must contain at least 3 valid stations.")

    return station_ids, np.asarray(datum1, dtype=np.float64), np.asarray(datum2, dtype=np.float64)


def load_single_datum_file(filepath):
    path = Path(filepath)
    if not path.is_file():
        raise FileNotFoundError(f"File not found:\n{filepath}")

    station_ids, coords = [], []
    with open(path, mode="r", encoding="utf-8-sig") as f:
        for line_num, raw_line in enumerate(f, start=1):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            parts = _split_line(line)

            if len(coords) == 0 and not all(_is_float(x) for x in parts[-3:]):
                continue

            if len(parts) == 3 and all(_is_float(x) for x in parts):
                sid = f"PT_{len(coords) + 1:02d}"
                vals = [float(x) for x in parts]
            elif len(parts) == 4 and all(_is_float(x) for x in parts[1:]):
                sid = parts[0]
                vals = [float(x) for x in parts[1:]]
            else:
                raise ValueError(
                    f"Invalid format on line {line_num} of '{path.name}'.\n"
                    "Expected 3 columns (X,Y,Z) or 4 columns (ID,X,Y,Z)."
                )

            station_ids.append(sid)
            coords.append(vals)

    if len(coords) < 3:
        raise ValueError(f"The file '{path.name}' must contain at least 3 valid stations.")

    return station_ids, np.asarray(coords, dtype=np.float64)


# =============================================================================
# GEODETIC COMPUTATIONS
# =============================================================================

def get_ellipsoid_params(ellipsoid=DEFAULT_ELLIPSOID):
    key = ellipsoid.upper()
    if key not in ELLIPSOIDS:
        raise ValueError(f"Unrecognized ellipsoid '{ellipsoid}'.")
    a, inv_f = ELLIPSOIDS[key]
    f = 1.0 / inv_f
    e2 = 2.0 * f - f ** 2
    return key, float(a), float(f), float(e2)


def ecef_to_geodetic(xyz, ellipsoid=DEFAULT_ELLIPSOID):
    xyz = np.asarray(xyz, dtype=np.float64)
    _, a, f, e2 = get_ellipsoid_params(ellipsoid)

    x, y, z = xyz[:, 0], xyz[:, 1], xyz[:, 2]
    p = np.hypot(x, y)
    lon = np.arctan2(y, x)

    b = a * (1.0 - f)
    ep2 = (a ** 2 - b ** 2) / (b ** 2)
    theta = np.arctan2(z * a, p * b)
    lat = np.arctan2(
        z + ep2 * b * (np.sin(theta) ** 3),
        p - e2 * a * (np.cos(theta) ** 3),
    )

    for _ in range(4):
        sin_lat = np.sin(lat)
        N = a / np.sqrt(1.0 - e2 * (sin_lat ** 2))
        h = p / np.cos(lat) - N
        lat = np.arctan2(z, p * (1.0 - e2 * N / (N + h)))

    sin_lat = np.sin(lat)
    N = a / np.sqrt(1.0 - e2 * (sin_lat ** 2))
    h = p / np.cos(lat) - N
    return lat, lon, h


def run_helmert_wls(
    datum1,
    datum2,
    station_ids=None,
    model="molodensky_badekas",
    ellipsoid=DEFAULT_ELLIPSOID,
    sigma0_apriori=1.0,
    w_critical=3.29,
    ellipse_confidence="95%",
):
    ellip_name, a, f, e2 = get_ellipsoid_params(ellipsoid)
    datum1 = np.asarray(datum1, dtype=np.float64)
    datum2 = np.asarray(datum2, dtype=np.float64)
    n = datum1.shape[0]

    if station_ids is None:
        station_ids = [f"PT_{i + 1:02d}" for i in range(n)]

    C_total = np.broadcast_to(np.eye(3), (n, 3, 3)).copy()
    P_blocks = (sigma0_apriori ** 2) * np.linalg.inv(C_total)

    model_key = model.lower()
    if model_key == "bursa_wolf":
        X0 = np.zeros(3, dtype=np.float64)
    elif model_key == "molodensky_badekas":
        P_sum = np.sum(P_blocks, axis=0)
        PX_sum = np.sum(P_blocks @ datum1[..., None], axis=0).ravel()
        X0 = np.linalg.solve(P_sum, PX_sum)
    else:
        raise ValueError("model must be 'bursa_wolf' or 'molodensky_badekas'.")

    pts = datum1 - X0
    A = np.zeros((3 * n, 7), dtype=np.float64)
    L = (datum2 - datum1).reshape(-1)
    P = np.zeros((3 * n, 3 * n), dtype=np.float64)
    P_inv = np.zeros((3 * n, 3 * n), dtype=np.float64)

    for i in range(n):
        x, y, z = pts[i]
        r = 3 * i
        A[r]     = [1.0, 0.0, 0.0,  0.0,   z,  -y, x]
        A[r + 1] = [0.0, 1.0, 0.0,  -z,  0.0,   x, y]
        A[r + 2] = [0.0, 0.0, 1.0,   y,  -x,  0.0, z]
        P[r : r + 3, r : r + 3] = P_blocks[i]
        P_inv[r : r + 3, r : r + 3] = C_total[i] / (sigma0_apriori ** 2)

    N = A.T @ P @ A
    N_inv = np.linalg.inv(N)
    x_hat = N_inv @ (A.T @ P @ L)

    v = A @ x_hat - L
    dof = 3 * n - 7
    vtv = float(v.T @ P @ v)
    sigma0_post_sq = vtv / dof
    sigma0_post = float(np.sqrt(sigma0_post_sq))

    cov_x = sigma0_post_sq * N_inv
    se_raw = np.sqrt(np.diag(cov_x))
    corr_x = cov_x / np.outer(se_raw, se_raw)

    off_diag_mask = ~np.eye(7, dtype=bool)
    max_off_corr = float(np.max(np.abs(corr_x[off_diag_mask])))

    Q_vv = P_inv - A @ N_inv @ A.T
    redundancy = np.diag(Q_vv @ P).reshape(n, 3)
    Pv = P @ v
    denom_unit = np.sqrt(np.diag(P @ Q_vv @ P))
    w_test = (Pv / (sigma0_apriori * denom_unit)).reshape(n, 3)

    lat_rad, lon_rad, h_m = ecef_to_geodetic(datum2, ellipsoid=ellipsoid)
    res_xyz = (-v).reshape(n, 3)

    res_enu = np.zeros((n, 3), dtype=np.float64)
    se_enu = np.zeros((n, 3), dtype=np.float64)
    semi_major = np.zeros(n, dtype=np.float64)
    semi_minor = np.zeros(n, dtype=np.float64)
    azimuth_deg = np.zeros(n, dtype=np.float64)
    k_ellipse = float(ELLIPSE_SCALE_FACTORS[ellipse_confidence])

    for i in range(n):
        slat, clat = np.sin(lat_rad[i]), np.cos(lat_rad[i])
        slon, clon = np.sin(lon_rad[i]), np.cos(lon_rad[i])
        R_e2u = np.array([
            [-slon,         clon,        0.0],
            [-slat * clon, -slat * slon, clat],
            [ clat * clon,  clat * slon, slat],
        ], dtype=np.float64)

        res_enu[i] = R_e2u @ res_xyz[i]
        J_i = A[3 * i : 3 * i + 3, :]
        C_xyz_i = J_i @ cov_x @ J_i.T
        C_enu_i = R_e2u @ C_xyz_i @ R_e2u.T
        se_enu[i] = np.sqrt(np.maximum(np.diag(C_enu_i), 0.0))

        sE2, sN2, sEN = C_enu_i[0, 0], C_enu_i[1, 1], C_enu_i[0, 1]
        avg = 0.5 * (sE2 + sN2)
        rad = np.hypot(0.5 * (sE2 - sN2), sEN)
        semi_major[i] = k_ellipse * np.sqrt(max(avg + rad, 0.0))
        semi_minor[i] = k_ellipse * np.sqrt(max(avg - rad, 0.0))
        azimuth_deg[i] = np.rad2deg(0.5 * np.arctan2(2.0 * sEN, sN2 - sE2)) % 180.0

    rad2arcsec = 180.0 / np.pi * 3600.0
    scale_units = np.array([1.0, 1.0, 1.0, rad2arcsec, rad2arcsec, rad2arcsec, 1e6])

    res_3d_norms = np.linalg.norm(res_xyz, axis=1)
    res_2d_norms = np.hypot(res_enu[:, 0], res_enu[:, 1])

    return {
        "model": model_key,
        "ellipsoid": ellip_name,
        "ellipsoid_a": a,
        "ellipsoid_inv_f": 1.0 / f,
        "ellipsoid_e2": e2,
        "origin": X0,
        "parameters": x_hat * scale_units,
        "std_errors": se_raw * scale_units,
        "covariance_matrix": cov_x,
        "correlation_matrix": corr_x,
        "max_off_corr": max_off_corr,
        "cond_A": float(np.linalg.cond(A)),
        "vtv": vtv,
        "sigma0_apriori": float(sigma0_apriori),
        "sigma0_post": sigma0_post,
        "dof": dof,
        "rmse_3d": float(np.sqrt(np.mean(res_3d_norms ** 2))),
        "rmse_2d": float(np.sqrt(np.mean(res_2d_norms ** 2))),
        "rmse_xyz": np.sqrt(np.mean(res_xyz ** 2, axis=0)),
        "rmse_enu": np.sqrt(np.mean(res_enu ** 2, axis=0)),
        "res_3d_norms": res_3d_norms,
        "res_2d_norms": res_2d_norms,
        "station_ids": station_ids,
        "datum1": datum1,
        "datum2": datum2,
        "lat_deg": np.rad2deg(lat_rad),
        "lon_deg": np.rad2deg(lon_rad),
        "h_m": h_m,
        "res_xyz": res_xyz,
        "res_enu": res_enu,
        "redundancy": redundancy,
        "w_test": w_test,
        "w_critical": float(w_critical),
        "se_enu": se_enu,
        "semi_major": semi_major,
        "semi_minor": semi_minor,
        "azimuth_deg": azimuth_deg,
        "ellipse_confidence": str(ellipse_confidence),
    }


# =============================================================================
# DETAILED REPORTS AND STATISTICAL COMPARISON
# =============================================================================

def build_detailed_text_report(res, data_source_desc="N/A"):
    """Builds the complete plain-text report for a single transformation model."""
    lines = []
    sep = "=" * 96
    sub = "-" * 96
    names = ["Tx (m)", "Ty (m)", "Tz (m)", 'Rx (")', 'Ry (")', 'Rz (")', "ds (ppm)"]
    short = ["Tx", "Ty", "Tz", "Rx", "Ry", "Rz", "ds"]

    title = (
        "BURSA-WOLF (7 PARAMETERS — EPSG:9606 / GEOCENTRIC ORIGIN)"
        if res["model"] == "bursa_wolf"
        else "HELMERT — MOLODENSKY-BADEKAS (7 PARAMETERS — WLS / WEIGHTED CENTROID)"
    )

    lines.append(sep)
    lines.append("DETAILED 3D GEODETIC TRANSFORMATION REPORT (7 PARAMETERS)")
    lines.append("Instituto Geográfico Militar, 2026. WHSP")
    lines.append(sep)
    lines.append(f"Date and time       : {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    lines.append(f"Adjustment model    : {title}")
    lines.append(f"Data source         : {data_source_desc}")
    lines.append(f"Number of stations  : {len(res['station_ids'])} ({3 * len(res['station_ids'])} equations, DOF = {res['dof']})")
    lines.append(
        f"Geodetic System     : {res['ellipsoid']} "
        f"(a = {res['ellipsoid_a']:.3f} m, 1/f = {res['ellipsoid_inv_f']:.9f}, e² = {res['ellipsoid_e2']:.12f})"
    )
    lines.append(
        f"Reduction origin    : X0 = [{res['origin'][0]:.4f}, {res['origin'][1]:.4f}, {res['origin'][2]:.4f}] m"
    )
    lines.append(f"Ellipse confidence  : {res['ellipse_confidence']} | Baarda threshold |w_crit| = {res['w_critical']:.2f}")

    lines.append("")
    lines.append(sep)
    lines.append("1. ESTIMATED PARAMETERS BY WEIGHTED LEAST SQUARES (WLS)")
    lines.append(sub)
    lines.append(f"{'Parameter':<14} {'Estimate':>18} {'Std. Error (1σ)':>18} {'95% CI (±1.96σ)':>18} {'t-stat (|val/σ|)':>18}")
    lines.append(sub)
    for name, val, err in zip(names, res["parameters"], res["std_errors"]):
        t_stat = abs(val / err) if err > 0 else np.inf
        lines.append(f"{name:<14} {val:+18.6f} {err:18.6f} {1.96 * err:18.6f} {t_stat:18.2f}")

    outlier_mask = np.any(np.abs(res["w_test"]) > res["w_critical"], axis=1)
    n_outliers = int(np.sum(outlier_mask))
    lines.append("")
    lines.append(sep)
    lines.append("2. GLOBAL ADJUSTMENT STATISTICS")
    lines.append(sub)
    lines.append(f"  Weighted sum v^T P v       : {res['vtv']:.6f}")
    lines.append(f"  Degrees of freedom (DOF)   : {res['dof']}")
    lines.append(f"  Condition number cond(A)   : {res['cond_A']:.4e}")
    lines.append(f"  Max. correlation |r_ij|    : {res['max_off_corr']:.4f}")
    lines.append(f"  Sigma0 a priori            : {res['sigma0_apriori']:.6f}")
    lines.append(f"  Sigma0 a posteriori        : {res['sigma0_post']:.6f} m (variance = {res['sigma0_post']**2:.6f} m²)")
    lines.append(f"  RMSE 3D (spatial)          : {res['rmse_3d']:.4f} m")
    lines.append(f"  RMSE 2D (horizontal EN)    : {res['rmse_2d']:.4f} m")
    lines.append(
        f"  RMSE per XYZ component     : dX = {res['rmse_xyz'][0]:.4f} m | "
        f"dY = {res['rmse_xyz'][1]:.4f} m | dZ = {res['rmse_xyz'][2]:.4f} m"
    )
    lines.append(
        f"  RMSE per ENU component     : dE = {res['rmse_enu'][0]:.4f} m | "
        f"dN = {res['rmse_enu'][1]:.4f} m | dU = {res['rmse_enu'][2]:.4f} m"
    )
    lines.append(
        f"  3D Residual [min / med / max]: "
        f"{np.min(res['res_3d_norms']):.4f} m / {np.mean(res['res_3d_norms']):.4f} m / {np.max(res['res_3d_norms']):.4f} m"
    )
    lines.append(
        f"  Mean redundancy (r_i)      : {np.mean(res['redundancy']):.4f} "
        f"(total sum = {np.sum(res['redundancy']):.2f} ≈ DOF)"
    )
    lines.append(f"  Outlier stations (w-test)  : {n_outliers} of {len(res['station_ids'])}")

    lines.append("")
    lines.append(sep)
    lines.append("3. PARAMETER CORRELATION MATRIX (7x7)")
    lines.append(sub)
    lines.append(f"{'':<8}" + "".join(f"{s:>10}" for s in short))
    for s, row in zip(short, res["correlation_matrix"]):
        lines.append(f"{s:<8}" + "".join(f"{val:+10.4f}" for val in row))

    lines.append("")
    lines.append(sep)
    lines.append("4. STATION RESIDUALS (ECEF XYZ AND TOPOCENTRIC ENU)")
    lines.append(sub)
    lines.append(
        f"{'ID':<10} {'dX(m)':>9} {'dY(m)':>9} {'dZ(m)':>9} {'3D(m)':>9} | "
        f"{'dE(m)':>9} {'dN(m)':>9} {'dU(m)':>9} {'2D(m)':>9}"
    )
    lines.append(sub)
    for i, sid in enumerate(res["station_ids"]):
        dx, dy, dz = res["res_xyz"][i]
        de, dn, du = res["res_enu"][i]
        lines.append(
            f"{sid:<10} {dx:+9.4f} {dy:+9.4f} {dz:+9.4f} {res['res_3d_norms'][i]:9.4f} | "
            f"{de:+9.4f} {dn:+9.4f} {du:+9.4f} {res['res_2d_norms'][i]:9.4f}"
        )

    lines.append("")
    lines.append(sep)
    lines.append(f"5. STATISTICAL DIAGNOSTICS (BAARDA w-TEST, REDUNDANCY, AND {res['ellipse_confidence']} ELLIPSES)")
    lines.append(sub)
    lines.append(
        f"{'ID':<10} {'w_X':>7} {'w_Y':>7} {'w_Z':>7} {'Status':<8} | "
        f"{'r_mean':>6} | {'a(m)':>8} {'b(m)':>8} {'Az(°)':>7} {'σ_U(m)':>8}"
    )
    lines.append(sub)
    for i, sid in enumerate(res["station_ids"]):
        wx, wy, wz = res["w_test"][i]
        status = "OUTLIER" if outlier_mask[i] else "OK"
        r_med = float(np.mean(res["redundancy"][i]))
        lines.append(
            f"{sid:<10} {wx:+7.2f} {wy:+7.2f} {wz:+7.2f} {status:<8} | "
            f"{r_med:6.3f} | {res['semi_major'][i]:8.4f} {res['semi_minor'][i]:8.4f} "
            f"{res['azimuth_deg'][i]:7.2f} {res['se_enu'][i, 2]:8.4f}"
        )

    lines.append(sep)
    return "\n".join(lines)


def build_comparison_report(res_mb, res_bw, data_source_desc="N/A"):
    """Builds a statistical comparison report between Molodensky-Badekas and Bursa-Wolf."""
    lines = []
    sep = "=" * 104
    sub = "-" * 104
    names = ["Tx (m)", "Ty (m)", "Tz (m)", 'Rx (")', 'Ry (")', 'Rz (")', "ds (ppm)"]

    out_mb = int(np.sum(np.any(np.abs(res_mb["w_test"]) > res_mb["w_critical"], axis=1)))
    out_bw = int(np.sum(np.any(np.abs(res_bw["w_test"]) > res_bw["w_critical"], axis=1)))
    max_diff_res = float(np.max(np.abs(res_mb["res_xyz"] - res_bw["res_xyz"])))
    cond_ratio = res_bw["cond_A"] / res_mb["cond_A"] if res_mb["cond_A"] > 0 else np.inf

    lines.append(sep)
    lines.append("STATISTICAL COMPARISON: HELMERT (MOLODENSKY-BADEKAS) vs BURSA-WOLF")
    lines.append("Instituto Geográfico Militar, 2026. WHSP")
    lines.append(sep)
    lines.append(f"Date and time       : {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    lines.append(f"Data source         : {data_source_desc}")
    lines.append(f"Stations / DOF      : {len(res_mb['station_ids'])} stations | DOF = {res_mb['dof']}")
    lines.append(f"Geodetic System     : {res_mb['ellipsoid']} (a={res_mb['ellipsoid_a']} m, 1/f={res_mb['ellipsoid_inv_f']:.9f})")
    lines.append(f"MB Origin (X0) [m]  : [{res_mb['origin'][0]:.4f}, {res_mb['origin'][1]:.4f}, {res_mb['origin'][2]:.4f}]")
    lines.append(f"BW Origin (X0) [m]  : [0.0000, 0.0000, 0.0000]")

    lines.append("")
    lines.append(sep)
    lines.append("1. COMPARISON OF ESTIMATED PARAMETERS AND STANDARD ERRORS (1σ)")
    lines.append(sub)
    lines.append(
        f"{'Parameter':<11} | {'MB Estimate':>15} {'MB (1σ)':>12} | "
        f"{'BW Estimate':>15} {'BW (1σ)':>12} | {'Δ(MB-BW)':>14} {'Ratio σ(BW/MB)':>14}"
    )
    lines.append(sub)
    for i, name in enumerate(names):
        v_mb, s_mb = res_mb["parameters"][i], res_mb["std_errors"][i]
        v_bw, s_bw = res_bw["parameters"][i], res_bw["std_errors"][i]
        diff = v_mb - v_bw
        ratio_s = (s_bw / s_mb) if s_mb > 0 else np.inf
        lines.append(
            f"{name:<11} | {v_mb:+15.6f} {s_mb:12.6f} | "
            f"{v_bw:+15.6f} {s_bw:12.6f} | {diff:+14.6f} {ratio_s:14.2f}x"
        )

    lines.append("")
    lines.append(sep)
    lines.append("2. COMPARISON OF GLOBAL STATISTICS AND NUMERICAL STABILITY")
    lines.append(sub)
    lines.append(f"{'Statistical metric':<36} | {'Molodensky-Badekas':>20} | {'Bursa-Wolf':>20} | {'Difference / Notes':<20}")
    lines.append(sub)
    lines.append(f"{'Condition number cond(A)':<36} | {res_mb['cond_A']:20.4e} | {res_bw['cond_A']:20.4e} | BW is {cond_ratio:.2f}x larger")
    lines.append(f"{'Max. off-diagonal correlation |r|':<36} | {res_mb['max_off_corr']:20.4f} | {res_bw['max_off_corr']:20.4f} | Δ = {res_mb['max_off_corr'] - res_bw['max_off_corr']:+.4f}")
    lines.append(f"{'Weighted sum v^T P v':<36} | {res_mb['vtv']:20.6f} | {res_bw['vtv']:20.6f} | Δ = {res_mb['vtv'] - res_bw['vtv']:+.2e}")
    lines.append(f"{'Sigma0 a posteriori [m]':<36} | {res_mb['sigma0_post']:20.6f} | {res_bw['sigma0_post']:20.6f} | Δ = {res_mb['sigma0_post'] - res_bw['sigma0_post']:+.2e}")
    lines.append(f"{'RMSE 3D [m]':<36} | {res_mb['rmse_3d']:20.6f} | {res_bw['rmse_3d']:20.6f} | Δ = {res_mb['rmse_3d'] - res_bw['rmse_3d']:+.2e}")
    lines.append(f"{'RMSE 2D (Horizontal EN) [m]':<36} | {res_mb['rmse_2d']:20.6f} | {res_bw['rmse_2d']:20.6f} | Δ = {res_mb['rmse_2d'] - res_bw['rmse_2d']:+.2e}")
    lines.append(f"{'RMSE East [m]':<36} | {res_mb['rmse_enu'][0]:20.6f} | {res_bw['rmse_enu'][0]:20.6f} | Δ = {res_mb['rmse_enu'][0] - res_bw['rmse_enu'][0]:+.2e}")
    lines.append(f"{'RMSE North [m]':<36} | {res_mb['rmse_enu'][1]:20.6f} | {res_bw['rmse_enu'][1]:20.6f} | Δ = {res_mb['rmse_enu'][1] - res_bw['rmse_enu'][1]:+.2e}")
    lines.append(f"{'RMSE Up [m]':<36} | {res_mb['rmse_enu'][2]:20.6f} | {res_bw['rmse_enu'][2]:20.6f} | Δ = {res_mb['rmse_enu'][2] - res_bw['rmse_enu'][2]:+.2e}")
    lines.append(f"{'Outlier stations (Baarda test)':<36} | {out_mb:20d} | {out_bw:20d} | Match: {'Yes' if out_mb == out_bw else 'No'}")
    lines.append(f"{'Max. abs. diff. in XYZ residuals':<36} | {'-':>20} | {'-':>20} | {max_diff_res:.3e} m")

    lines.append("")
    lines.append(sep)
    lines.append("3. TECHNICAL INTERPRETATION OF THE COMPARISON")
    lines.append(sub)
    lines.append("  * Geometric equivalence: Both models yield identical residuals, RMSE, and rotations/scale")
    lines.append(f"    (maximum difference in XYZ residuals = {max_diff_res:.3e} m).")
    lines.append("  * Decorrelation and translation precision: Molodensky-Badekas reduces the maximum correlation")
    lines.append(f"    from {res_bw['max_off_corr']:.4f} (Bursa-Wolf) to {res_mb['max_off_corr']:.4f}, drastically lowering")
    lines.append("    the standard errors of Tx, Ty, and Tz and improving the condition number of design matrix A.")
    lines.append(sep)
    lines.append("\n\n>>> APPENDIX A: INDIVIDUAL REPORT — MOLODENSKY-BADEKAS\n")
    lines.append(build_detailed_text_report(res_mb, data_source_desc=data_source_desc))
    lines.append("\n\n>>> APPENDIX B: INDIVIDUAL REPORT — BURSA-WOLF\n")
    lines.append(build_detailed_text_report(res_bw, data_source_desc=data_source_desc))

    return "\n".join(lines)


def _build_ellipse_polygon_coords(
    lat_deg, lon_deg, a_m, b_m, az_deg, a_ellip, e2_ellip, visual_scale=1.0, n_vertices=64
):
    lat_r = np.deg2rad(lat_deg)
    sin_lat = np.sin(lat_r)
    W = np.sqrt(1.0 - e2_ellip * (sin_lat ** 2))
    N_curv = a_ellip / W
    M_curv = a_ellip * (1.0 - e2_ellip) / (W ** 3)

    t = np.linspace(0.0, 2.0 * np.pi, n_vertices, endpoint=False)
    u = (a_m * visual_scale) * np.cos(t)
    v = (b_m * visual_scale) * np.sin(t)

    az_r = np.deg2rad(az_deg)
    dE = u * np.sin(az_r) + v * np.cos(az_r)
    dN = u * np.cos(az_r) - v * np.sin(az_r)

    lons = lon_deg + np.rad2deg(dE / (N_curv * np.cos(lat_r)))
    lats = lat_deg + np.rad2deg(dN / M_curv)

    ring = [[round(float(lo), 9), round(float(la), 9)] for lo, la in zip(lons, lats)]
    ring.append(ring[0])
    return [ring]


def export_model_data_files(results, output_dir=OUTPUT_DIR, prefix="helmert", ellipse_visual_scale=10000.0):
    """Exports parameter CSV, station CSV, and GeoJSON network files for a model."""
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    params_csv = out_path / f"{prefix}_params.csv"
    stations_csv = out_path / f"{prefix}_stations.csv"
    geojson_path = out_path / f"{prefix}_network.geojson"
    param_names = ["Tx_m", "Ty_m", "Tz_m", "Rx_arcsec", "Ry_arcsec", "Rz_arcsec", "ds_ppm"]

    with open(params_csv, mode="w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["Section", "Key", "Value", "1Sigma_SE", "Notes"])
        writer.writerow(["Metadata", "Institution", "Instituto Geográfico Militar, 2026. WHSP", "", ""])
        writer.writerow(["Metadata", "Model", results["model"], "", "Position Vector convention"])
        writer.writerow(["Metadata", "Ellipsoid", results["ellipsoid"], "", f"a={results['ellipsoid_a']} m, 1/f={results['ellipsoid_inv_f']:.9f}"])
        writer.writerow(["Metadata", "Origin_X0_m", f"{results['origin'][0]:.4f}", "", ""])
        writer.writerow(["Metadata", "Origin_Y0_m", f"{results['origin'][1]:.4f}", "", ""])
        writer.writerow(["Metadata", "Origin_Z0_m", f"{results['origin'][2]:.4f}", "", ""])
        writer.writerow(["Metadata", "Sigma0_Posteriori", f"{results['sigma0_post']:.6f}", "", f"DOF={results['dof']}"])
        writer.writerow(["Metadata", "RMSE_3D_m", f"{results['rmse_3d']:.6f}", "", ""])
        writer.writerow([])
        writer.writerow(["Parameter", "Estimate", "1Sigma_SE"])
        for name, val, se in zip(param_names, results["parameters"], results["std_errors"]):
            writer.writerow([name, f"{val:.8f}", f"{se:.8f}"])
        writer.writerow([])
        writer.writerow(["Correlation_Matrix"] + param_names)
        for name, row in zip(param_names, results["correlation_matrix"]):
            writer.writerow([name] + [f"{c:.6f}" for c in row])

    station_headers = [
        "station_id", "ellipsoid", "lat_deg", "lon_deg", "h_m",
        "X2_m", "Y2_m", "Z2_m", "dX_m", "dY_m", "dZ_m", "res_3d_m",
        "dE_m", "dN_m", "dU_m", "res_2d_m", "r_X", "r_Y", "r_Z",
        "w_X", "w_Y", "w_Z", "outlier_flag", "se_E_m", "se_N_m", "se_U_m",
        "ellipse_conf", "semi_major_m", "semi_minor_m", "azimuth_deg",
    ]
    with open(stations_csv, mode="w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(station_headers)
        for i, sid in enumerate(results["station_ids"]):
            dx, dy, dz = results["res_xyz"][i]
            de, dn, du = results["res_enu"][i]
            rx, ry, rz = results["redundancy"][i]
            wx, wy, wz = results["w_test"][i]
            se_e, se_n, se_u = results["se_enu"][i]
            x2, y2, z2 = results["datum2"][i]
            is_outlier = any(abs(w) > results["w_critical"] for w in (wx, wy, wz))
            writer.writerow([
                sid, results["ellipsoid"],
                f"{results['lat_deg'][i]:.8f}", f"{results['lon_deg'][i]:.8f}", f"{results['h_m'][i]:.4f}",
                f"{x2:.4f}", f"{y2:.4f}", f"{z2:.4f}",
                f"{dx:.4f}", f"{dy:.4f}", f"{dz:.4f}", f"{results['res_3d_norms'][i]:.4f}",
                f"{de:.4f}", f"{dn:.4f}", f"{du:.4f}", f"{results['res_2d_norms'][i]:.4f}",
                f"{rx:.4f}", f"{ry:.4f}", f"{rz:.4f}",
                f"{wx:.3f}", f"{wy:.3f}", f"{wz:.3f}", "OUTLIER" if is_outlier else "OK",
                f"{se_e:.5f}", f"{se_n:.5f}", f"{se_u:.5f}",
                results["ellipse_confidence"],
                f"{results['semi_major'][i]:.5f}", f"{results['semi_minor'][i]:.5f}", f"{results['azimuth_deg'][i]:.3f}",
            ])

    features = []
    for i, sid in enumerate(results["station_ids"]):
        lat_d, lon_d, h_val = float(results["lat_deg"][i]), float(results["lon_deg"][i]), float(results["h_m"][i])
        de, dn, du = results["res_enu"][i]
        wx, wy, wz = results["w_test"][i]
        is_outlier = any(abs(w) > results["w_critical"] for w in (wx, wy, wz))

        shared_props = {
            "station_id": sid,
            "ellipsoid": results["ellipsoid"],
            "lat_deg": round(lat_d, 8),
            "lon_deg": round(lon_d, 8),
            "h_m": round(h_val, 3),
            "dE_m": round(float(de), 4),
            "dN_m": round(float(dn), 4),
            "dU_m": round(float(du), 4),
            "res_2d_m": round(float(results["res_2d_norms"][i]), 4),
            "res_3d_m": round(float(results["res_3d_norms"][i]), 4),
            "w_max_abs": round(float(np.max(np.abs([wx, wy, wz]))), 3),
            "status": "OUTLIER" if is_outlier else "OK",
            "ellipse_confidence": results["ellipse_confidence"],
            "semi_major_m": round(float(results["semi_major"][i]), 5),
            "semi_minor_m": round(float(results["semi_minor"][i]), 5),
            "azimuth_deg": round(float(results["azimuth_deg"][i]), 3),
        }
        features.append({
            "type": "Feature",
            "geometry": {"type": "Point", "coordinates": [round(lon_d, 8), round(lat_d, 8), round(h_val, 3)]},
            "properties": {**shared_props, "feature_role": "control_station"},
        })
        poly_coords = _build_ellipse_polygon_coords(
            lat_d, lon_d, float(results["semi_major"][i]), float(results["semi_minor"][i]),
            float(results["azimuth_deg"][i]), results["ellipsoid_a"], results["ellipsoid_e2"],
            visual_scale=ellipse_visual_scale,
        )
        features.append({
            "type": "Feature",
            "geometry": {"type": "Polygon", "coordinates": poly_coords},
            "properties": {**shared_props, "feature_role": "error_ellipse", "visual_exaggeration": ellipse_visual_scale},
        })

    geojson_obj = {
        "type": "FeatureCollection",
        "name": f"{prefix}_adjustment_network",
        "properties": {
            "institution": "Instituto Geográfico Militar, 2026. WHSP",
            "model": results["model"],
            "ellipsoid": results["ellipsoid"],
            "sigma0_posteriori": round(results["sigma0_post"], 6),
            "rmse_3d_m": round(results["rmse_3d"], 4),
            "parameters": {name: round(float(val), 8) for name, val in zip(param_names, results["parameters"])},
        },
        "features": features,
    }
    with open(geojson_path, mode="w", encoding="utf-8") as f:
        json.dump(geojson_obj, f, indent=2)

    return {
        f"{prefix}_params_csv": str(params_csv.resolve()),
        f"{prefix}_stations_csv": str(stations_csv.resolve()),
        f"{prefix}_geojson": str(geojson_path.resolve()),
    }


# =============================================================================
# GRAPHICAL USER INTERFACE (TKINTER)
# =============================================================================

class HelmertGUI(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title(PROGRAM_TITLE)
        self.geometry("1000x780")
        self.minsize(880, 660)

        self.data_source_var = tk.StringVar(value="demo")
        self.combined_path_var = tk.StringVar()
        self.datum1_path_var = tk.StringVar()
        self.datum2_path_var = tk.StringVar()

        self.model_var = tk.StringVar(value="mb")
        self.ellipsoid_var = tk.StringVar(value=DEFAULT_ELLIPSOID)
        self.confidence_var = tk.StringVar(value="95%")
        self.prefix_var = tk.StringVar(value="helmert_mb")

        self._build_ui()
        self._toggle_file_inputs()

    def _build_ui(self):
        main_frame = ttk.Frame(self, padding=12)
        main_frame.pack(fill=tk.BOTH, expand=True)

        # --- INSTITUTIONAL HEADER ---
        ttk.Label(
            main_frame,
            text=PROGRAM_TITLE,
            font=("", 11, "bold"),
        ).pack(anchor=tk.W, pady=(0, 8))

        # --- SECTION 1: DATA SOURCE ---
        data_frame = ttk.LabelFrame(main_frame, text="1. Coordinate Source (Datum 1 and Datum 2)", padding=10)
        data_frame.pack(fill=tk.X, pady=(0, 8))

        ttk.Radiobutton(
            data_frame, text="Use built-in sample data (11 points)",
            variable=self.data_source_var, value="demo", command=self._toggle_file_inputs
        ).grid(row=0, column=0, columnspan=3, sticky=tk.W, pady=2)

        ttk.Radiobutton(
            data_frame, text="Single combined file (.csv / .txt) — [ID,] X1, Y1, Z1, X2, Y2, Z2",
            variable=self.data_source_var, value="combined", command=self._toggle_file_inputs
        ).grid(row=1, column=0, columnspan=3, sticky=tk.W, pady=(6, 2))

        self.entry_combined = ttk.Entry(data_frame, textvariable=self.combined_path_var, width=70)
        self.entry_combined.grid(row=2, column=0, columnspan=2, sticky=tk.EW, padx=(20, 6), pady=2)
        self.btn_combined = ttk.Button(
            data_frame, text="Browse...", command=lambda: self._browse_file(self.combined_path_var)
        )
        self.btn_combined.grid(row=2, column=2, sticky=tk.E, pady=2)

        ttk.Radiobutton(
            data_frame, text="Two separate files (.csv / .txt) — [ID,] X, Y, Z",
            variable=self.data_source_var, value="separate", command=self._toggle_file_inputs
        ).grid(row=3, column=0, columnspan=3, sticky=tk.W, pady=(6, 2))

        ttk.Label(data_frame, text="Datum 1:").grid(row=4, column=0, sticky=tk.W, padx=(20, 4))
        self.entry_d1 = ttk.Entry(data_frame, textvariable=self.datum1_path_var, width=60)
        self.entry_d1.grid(row=4, column=1, sticky=tk.EW, padx=(0, 6), pady=2)
        self.btn_d1 = ttk.Button(
            data_frame, text="Browse...", command=lambda: self._browse_file(self.datum1_path_var)
        )
        self.btn_d1.grid(row=4, column=2, sticky=tk.E, pady=2)

        ttk.Label(data_frame, text="Datum 2:").grid(row=5, column=0, sticky=tk.W, padx=(20, 4))
        self.entry_d2 = ttk.Entry(data_frame, textvariable=self.datum2_path_var, width=60)
        self.entry_d2.grid(row=5, column=1, sticky=tk.EW, padx=(0, 6), pady=2)
        self.btn_d2 = ttk.Button(
            data_frame, text="Browse...", command=lambda: self._browse_file(self.datum2_path_var)
        )
        self.btn_d2.grid(row=5, column=2, sticky=tk.E, pady=2)

        data_frame.columnconfigure(1, weight=1)

        # --- SECTION 2: TRANSFORMATION SETTINGS ---
        cfg_frame = ttk.LabelFrame(main_frame, text="2. Transformation Settings", padding=10)
        cfg_frame.pack(fill=tk.X, pady=(0, 8))

        ttk.Label(cfg_frame, text="Transformation system:", font=("", 9, "bold")).grid(row=0, column=0, sticky=tk.W)
        ttk.Radiobutton(
            cfg_frame, text="1 - Helmert (Molodensky-Badekas — WLS, weighted centroid)",
            variable=self.model_var, value="mb", command=self._update_default_prefix
        ).grid(row=1, column=0, sticky=tk.W, pady=2)
        ttk.Radiobutton(
            cfg_frame, text="2 - Bursa-Wolf (Geocentric origin)",
            variable=self.model_var, value="bw", command=self._update_default_prefix
        ).grid(row=2, column=0, sticky=tk.W, pady=2)
        ttk.Radiobutton(
            cfg_frame, text="3 - Run both methods and compare statistically",
            variable=self.model_var, value="both", command=self._update_default_prefix
        ).grid(row=3, column=0, sticky=tk.W, pady=2)

        right_cfg = ttk.Frame(cfg_frame)
        right_cfg.grid(row=0, column=1, rowspan=4, sticky=tk.NSEW, padx=(25, 0))

        ttk.Label(right_cfg, text="Ellipsoid:").grid(row=0, column=0, sticky=tk.W, pady=3)
        ttk.Combobox(
            right_cfg, textvariable=self.ellipsoid_var, values=list(ELLIPSOIDS.keys()), state="readonly", width=18
        ).grid(row=0, column=1, sticky=tk.W, padx=(8, 0), pady=3)

        ttk.Label(right_cfg, text="Error ellipse:").grid(row=1, column=0, sticky=tk.W, pady=3)
        ttk.Combobox(
            right_cfg, textvariable=self.confidence_var, values=list(ELLIPSE_SCALE_FACTORS.keys()), state="readonly", width=18
        ).grid(row=1, column=1, sticky=tk.W, padx=(8, 0), pady=3)

        ttk.Label(right_cfg, text="Output prefix:").grid(row=2, column=0, sticky=tk.W, pady=3)
        ttk.Entry(right_cfg, textvariable=self.prefix_var, width=21).grid(row=2, column=1, sticky=tk.W, padx=(8, 0), pady=3)

        cfg_frame.columnconfigure(0, weight=1)

        # --- SECTION 3: ACTION BUTTONS ---
        btn_frame = ttk.Frame(main_frame)
        btn_frame.pack(fill=tk.X, pady=(0, 8))

        ttk.Button(btn_frame, text="Run Transformation", command=self._run_calculation).pack(side=tk.LEFT, padx=(0, 8))
        ttk.Button(btn_frame, text="Clear Results", command=self._clear_output).pack(side=tk.LEFT)

        # --- SECTION 4: RESULTS ---
        res_frame = ttk.LabelFrame(main_frame, text="3. Adjustment Results (also exported as .txt)", padding=8)
        res_frame.pack(fill=tk.BOTH, expand=True)

        self.output_text = scrolledtext.ScrolledText(
            res_frame, wrap=tk.NONE, font=("Consolas", 9), state=tk.DISABLED
        )
        self.output_text.pack(fill=tk.BOTH, expand=True)

    def _toggle_file_inputs(self):
        mode = self.data_source_var.get()
        state_comb = tk.NORMAL if mode == "combined" else tk.DISABLED
        state_sep = tk.NORMAL if mode == "separate" else tk.DISABLED

        self.entry_combined.config(state=state_comb)
        self.btn_combined.config(state=state_comb)
        self.entry_d1.config(state=state_sep)
        self.btn_d1.config(state=state_sep)
        self.entry_d2.config(state=state_sep)
        self.btn_d2.config(state=state_sep)

    def _update_default_prefix(self):
        mapping = {
            "mb": "helmert_mb",
            "bw": "bursawolf",
            "both": "comparison_mb_bw",
        }
        self.prefix_var.set(mapping.get(self.model_var.get(), "helmert"))

    def _browse_file(self, target_var):
        filepath = filedialog.askopenfilename(
            title="Select coordinate file",
            filetypes=[("CSV and Text Files", "*.csv *.txt"), ("All Files", "*.*")],
        )
        if filepath:
            target_var.set(filepath)

    def _clear_output(self):
        self.output_text.config(state=tk.NORMAL)
        self.output_text.delete("1.0", tk.END)
        self.output_text.config(state=tk.DISABLED)

    def _run_calculation(self):
        try:
            mode = self.data_source_var.get()
            if mode == "demo":
                station_ids = None
                datum1 = np.asarray(DEFAULT_DATUM1, dtype=np.float64)
                datum2 = np.asarray(DEFAULT_DATUM2, dtype=np.float64)
                source_desc = "Built-in sample data (11 stations)"
            elif mode == "combined":
                path = self.combined_path_var.get().strip()
                if not path:
                    raise ValueError("Please select a combined file (.csv or .txt).")
                station_ids, datum1, datum2 = load_combined_file(path)
                source_desc = f"Combined file: {Path(path).name}"
            else:
                p1 = self.datum1_path_var.get().strip()
                p2 = self.datum2_path_var.get().strip()
                if not p1 or not p2:
                    raise ValueError("Please select files for both Datum 1 and Datum 2.")
                ids1, datum1 = load_single_datum_file(p1)
                _, datum2 = load_single_datum_file(p2)
                if datum1.shape != datum2.shape:
                    raise ValueError(
                        f"Point count mismatch: Datum 1 ({len(datum1)}) vs Datum 2 ({len(datum2)})."
                    )
                station_ids = ids1
                source_desc = f"Datum 1: {Path(p1).name} | Datum 2: {Path(p2).name}"

            model_choice = self.model_var.get()
            ellipsoid = self.ellipsoid_var.get()
            confidence = self.confidence_var.get()
            prefix = self.prefix_var.get().strip() or "helmert"

            OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
            exported_files = {}

            if model_choice == "both":
                res_mb = run_helmert_wls(
                    datum1, datum2, station_ids=station_ids,
                    model="molodensky_badekas", ellipsoid=ellipsoid, ellipse_confidence=confidence
                )
                res_bw = run_helmert_wls(
                    datum1, datum2, station_ids=station_ids,
                    model="bursa_wolf", ellipsoid=ellipsoid, ellipse_confidence=confidence
                )
                report_text = build_comparison_report(res_mb, res_bw, data_source_desc=source_desc)
                report_path = OUTPUT_DIR / f"{prefix}_report.txt"
                with open(report_path, mode="w", encoding="utf-8") as f:
                    f.write(report_text + "\n")

                exported_files["report_txt"] = str(report_path.resolve())
                exported_files.update(export_model_data_files(res_mb, output_dir=OUTPUT_DIR, prefix=f"{prefix}_mb"))
                exported_files.update(export_model_data_files(res_bw, output_dir=OUTPUT_DIR, prefix=f"{prefix}_bw"))
            else:
                wls_model = "bursa_wolf" if model_choice == "bw" else "molodensky_badekas"
                results = run_helmert_wls(
                    datum1, datum2, station_ids=station_ids,
                    model=wls_model, ellipsoid=ellipsoid, ellipse_confidence=confidence
                )
                report_text = build_detailed_text_report(results, data_source_desc=source_desc)
                report_path = OUTPUT_DIR / f"{prefix}_report.txt"
                with open(report_path, mode="w", encoding="utf-8") as f:
                    f.write(report_text + "\n")

                exported_files["report_txt"] = str(report_path.resolve())
                exported_files.update(export_model_data_files(results, output_dir=OUTPUT_DIR, prefix=prefix))

            files_summary = "\n\nEXPORTED FILES:\n" + "\n".join(
                f"  - {k:<24}: {p}" for k, p in exported_files.items()
            )

            self.output_text.config(state=tk.NORMAL)
            self.output_text.delete("1.0", tk.END)
            self.output_text.insert(tk.END, report_text + files_summary)
            self.output_text.config(state=tk.DISABLED)

            messagebox.showinfo(
                "Calculation Completed",
                f"Transformation executed successfully.\n\n"
                f"Report saved to:\n{exported_files['report_txt']}",
            )

        except Exception as exc:
            messagebox.showerror("Error", str(exc))


if __name__ == "__main__":
    app = HelmertGUI()
    app.mainloop()
