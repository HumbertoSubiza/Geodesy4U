# -*- coding: utf-8 -*-
"""
Transformador Geodésico 3D en Lote (Directo e Inverso) — Instituto Geográfico Militar, 2026. WHSP
- Interfaz gráfica moderna en Tkinter (sin dependencia de consola, listo para PyInstaller --windowed)
- Permite cargar parámetros desde *_params.txt / *_params.csv O introducirlos manualmente en la aplicación
  (Molodensky-Badekas con centroide X0 o Bursa-Wolf con origen geocéntrico X0 = [0, 0, 0]^T)
- Permite guardar los parámetros introducidos manualmente en un archivo .txt en ./output para reutilizarlos
- Dirige todas las salidas (parámetros .txt y resultados .csv / .txt) a la carpeta ./output
- Soporta archivos con o sin encabezado, comentarios (#), delimitadores auto-detectados (,, ;, espacios/tabs)
- Autodetecta coordenadas cartesianas (ECEF XYZ) o geodésicas en Grados Decimales (DD) y DMS
- Resuelve ambigüedades de columnas (X1/X2, X_in/X_out) según la dirección seleccionada (Directa o Inversa)
- Permite configurar de forma independiente el elipsoide de Datum 1 y Datum 2 (GRS80, WGS84, INTL1924, CLARKE1866, BESSEL1841)
- Exporta resultados completos en CSV (ECEF + Geodésicas DD y DMS), archivo de texto plano TXT (3 bloques de
  coordenadas destino con 25 espacios reservados para la identificación de estación) y reporte resumen en pantalla
"""

import csv
import math
import re
from datetime import datetime
from pathlib import Path
import tkinter as tk
from tkinter import ttk, filedialog, messagebox, scrolledtext
import numpy as np

PROGRAM_TITLE = "Transformador Geodésico 3D en Lote (7 Parámetros) | Instituto Geográfico Militar, 2026. WHSP"
OUTPUT_DIR = Path("./output")
DEFAULT_ELLIPSOID = "GRS80"

# Catálogo de elipsoides de referencia (semieje mayor a [m], inverso del achatamiento 1/f)
ELLIPSOIDS = {
    "GRS80": (6378137.0, 298.257222101),
    "WGS84": (6378137.0, 298.257223563),
    "INTL1924": (6378388.0, 297.0),
    "CLARKE1866": (6378206.4, 294.9786982),
    "BESSEL1841": (6377397.155, 299.1528128),
}


def _resolve_in_output_dir(target_path, default_ext=None):
    """
    Asegura que la carpeta ./output exista y dirige allí cualquier ruta relativa
    sin directorio explícito (o con directorio padre '.').
    """
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    p = Path(target_path)
    if default_ext and not p.suffix:
        p = p.with_suffix(default_ext)
    if not p.is_absolute() and p.parent == Path("."):
        p = OUTPUT_DIR / p.name
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


# =============================================================================
# PARSEO DE ÁNGULOS (DD Y DMS) Y UTILIDADES GEODÉSICAS
# =============================================================================

def parse_angle_to_deg(text):
    """
    Identifica automáticamente si el valor está en Grados Decimales (DD) o
    Grados, Minutos y Segundos (DMS), devolviendo (valor_en_grados, 'DD' | 'DMS').
    """
    raw = str(text).strip().replace(",", ".")
    if not raw:
        raise ValueError("Campo angular vacío.")

    try:
        val_dd = float(raw)
        if not math.isfinite(val_dd):
            raise ValueError("Valor numérico no finito.")
        return val_dd, "DD"
    except ValueError:
        pass

    s = raw.upper()
    sign = 1.0
    if s.startswith("-"):
        sign = -1.0
        s = s[1:].strip()
    elif s.startswith("+"):
        s = s[1:].strip()

    hemi_match = re.search(r"([NSEWO])", s)
    if hemi_match:
        hemi = hemi_match.group(1)
        if hemi in ("S", "W", "O"):
            sign = -1.0
        s = re.sub(r"[NSEWO]", " ", s).strip()

    patron_sep = r"[°ºdDmM'\u2019\u2032\x22\u201d\u2033:\s]+"
    tokens = [t for t in re.split(patron_sep, s) if t]

    if len(tokens) < 2 or len(tokens) > 3:
        raise ValueError(f"Formato angular no reconocido: '{text}'.")

    deg = float(tokens[0])
    minutes = float(tokens[1])
    seconds = float(tokens[2]) if len(tokens) == 3 else 0.0

    if deg < 0:
        sign = -1.0
        deg = abs(deg)

    if minutes < 0 or minutes >= 60 or seconds < 0 or seconds >= 60:
        raise ValueError(f"Minutos o segundos fuera de rango [0, 60) en '{text}'.")

    return sign * (deg + minutes / 60.0 + seconds / 3600.0), "DMS"


def format_deg_to_dms(deg_val, is_lat=True):
    """Formatea un ángulo en grados decimales a cadena DMS con hemisferio."""
    hemi = ("N" if deg_val >= 0 else "S") if is_lat else ("E" if deg_val >= 0 else "W")
    v = abs(deg_val)
    d = int(v)
    rem = (v - d) * 60.0
    m = int(rem)
    s = (rem - m) * 60.0
    if round(s, 5) >= 60.0:
        s = 0.0
        m += 1
    if m >= 60:
        m = 0
        d += 1
    return f"{d}° {m:02d}' {s:08.5f}\x22 {hemi}"


def _is_float(val):
    try:
        float(str(val).strip().replace(",", "."))
        return True
    except ValueError:
        return False


def _is_float_or_angle(val):
    if _is_float(val):
        return True
    try:
        parse_angle_to_deg(val)
        return True
    except ValueError:
        return False


def get_ellipsoid_params(ellipsoid=DEFAULT_ELLIPSOID):
    key = ellipsoid.upper()
    if key not in ELLIPSOIDS:
        raise ValueError(f"Elipsoide '{ellipsoid}' no reconocido.")
    a, inv_f = ELLIPSOIDS[key]
    f = 1.0 / inv_f
    e2 = 2.0 * f - f ** 2
    return key, float(a), float(f), float(e2)


def geodetic_to_ecef(llh_deg, ellipsoid=DEFAULT_ELLIPSOID):
    """Convierte geodésicas decimales [lat_deg, lon_deg, h_m] (n, 3) a ECEF [X, Y, Z] (m)."""
    llh = np.atleast_2d(np.asarray(llh_deg, dtype=np.float64))
    _, a, _, e2 = get_ellipsoid_params(ellipsoid)

    lat = np.deg2rad(llh[:, 0])
    lon = np.deg2rad(llh[:, 1])
    h = llh[:, 2]

    sin_lat, cos_lat = np.sin(lat), np.cos(lat)
    N = a / np.sqrt(1.0 - e2 * (sin_lat ** 2))

    X = (N + h) * cos_lat * np.cos(lon)
    Y = (N + h) * cos_lat * np.sin(lon)
    Z = (N * (1.0 - e2) + h) * sin_lat
    return np.column_stack([X, Y, Z])


def ecef_to_geodetic(xyz, ellipsoid=DEFAULT_ELLIPSOID):
    """Convierte ECEF [X, Y, Z] (m) (n, 3) a geodésicas decimales [lat_deg, lon_deg, h_m]."""
    xyz = np.atleast_2d(np.asarray(xyz, dtype=np.float64))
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
    return np.column_stack([np.rad2deg(lat), np.rad2deg(lon), h])


# =============================================================================
# CARGA / GUARDADO DE PARÁMETROS (.TXT Y .CSV) Y MOTOR HELMERT 3D (EPSG:9606)
# =============================================================================

def save_helmert_params_txt(txt_path, param_dict, ellipsoid1=None, ellipsoid2=None):
    """Guarda los parámetros de transformación en un archivo .txt dentro de ./output."""
    path = _resolve_in_output_dir(txt_path, default_ext=".txt")

    model = param_dict.get("model", "bursa_wolf")
    e1 = (ellipsoid1 or param_dict.get("ellipsoid1") or param_dict.get("ellipsoid", DEFAULT_ELLIPSOID)).upper()
    e2 = (ellipsoid2 or param_dict.get("ellipsoid2") or e1).upper()

    tx, ty, tz = param_dict["translation"]
    rx, ry, rz = param_dict["rotations_arcsec"]
    ds_ppm = float(param_dict["ds_ppm"])
    x0, y0, z0 = param_dict.get("origin", np.zeros(3, dtype=np.float64))
    if model == "bursa_wolf":
        x0 = y0 = z0 = 0.0

    lines = [
        "# =============================================================================",
        "# PARÁMETROS DE TRANSFORMACIÓN GEODÉSICA 3D (7 PARÁMETROS)",
        "# Convención de rotación: Position Vector (EPSG:9606)",
        "# Instituto Geográfico Militar, 2026. WHSP",
        f"# Generado: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
        "# =============================================================================",
        f"MODEL = {model}",
        f"ELLIPSOID_1 = {e1}",
        f"ELLIPSOID_2 = {e2}",
        "",
        "# Traslaciones (metros)",
        f"TX_M = {tx:.8f}",
        f"TY_M = {ty:.8f}",
        f"TZ_M = {tz:.8f}",
        "",
        "# Rotaciones (segundos de arco - Position Vector)",
        f"RX_ARCSEC = {rx:.8f}",
        f"RY_ARCSEC = {ry:.8f}",
        f"RZ_ARCSEC = {rz:.8f}",
        "",
        "# Factor de escala diferencial (partes por millón)",
        f"DS_PPM = {ds_ppm:.8f}",
        "",
        "# Origen de reducción / Centroide (metros - usado en Molodensky-Badekas)",
        f"ORIGIN_X0_M = {x0:.6f}",
        f"ORIGIN_Y0_M = {y0:.6f}",
        f"ORIGIN_Z0_M = {z0:.6f}",
    ]

    with open(path, mode="w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

    return str(path.resolve())


def load_helmert_params_txt(txt_path):
    """Lee un archivo .txt de parámetros con formato clave = valor (ignorando comentarios #)."""
    path = Path(txt_path)
    if not path.is_file():
        raise FileNotFoundError(f"No se encontró el archivo de parámetros:\n{txt_path}")

    kv = {}
    with open(path, mode="r", encoding="utf-8-sig") as f:
        for line_num, raw_line in enumerate(f, start=1):
            line = raw_line.split("#", 1)[0].strip()
            if not line:
                continue
            if "=" in line:
                key, val = line.split("=", 1)
            elif ":" in line:
                key, val = line.split(":", 1)
            else:
                parts = re.split(r"[\s,;]+", line)
                if len(parts) >= 2:
                    key, val = parts[0], parts[1]
                else:
                    raise ValueError(f"Línea {line_num} no válida en '{path.name}': '{raw_line.strip()}'")
            kv[key.strip().upper()] = val.strip()

    def _get_req_float(aliases, label):
        for k in aliases:
            if k in kv:
                return float(kv[k].replace(",", "."))
        raise ValueError(f"Falta el parámetro '{label}' en '{path.name}'.")

    def _get_opt_float(aliases, default=0.0):
        for k in aliases:
            if k in kv:
                return float(kv[k].replace(",", "."))
        return default

    tx = _get_req_float(["TX_M", "TX"], "TX_M")
    ty = _get_req_float(["TY_M", "TY"], "TY_M")
    tz = _get_req_float(["TZ_M", "TZ"], "TZ_M")
    rx = _get_req_float(["RX_ARCSEC", "RX"], "RX_ARCSEC")
    ry = _get_req_float(["RY_ARCSEC", "RY"], "RY_ARCSEC")
    rz = _get_req_float(["RZ_ARCSEC", "RZ"], "RZ_ARCSEC")
    ds_ppm = _get_req_float(["DS_PPM", "DS"], "DS_PPM")

    model_raw = kv.get("MODEL", kv.get("MODELO", "bursa_wolf")).lower().strip()
    if "molodensky" in model_raw or model_raw == "mb":
        model = "molodensky_badekas"
    else:
        model = "bursa_wolf"

    x0 = _get_opt_float(["ORIGIN_X0_M", "X0_M", "X0"], 0.0)
    y0 = _get_opt_float(["ORIGIN_Y0_M", "Y0_M", "Y0"], 0.0)
    z0 = _get_opt_float(["ORIGIN_Z0_M", "Z0_M", "Z0"], 0.0)
    origin = np.array([x0, y0, z0], dtype=np.float64) if model == "molodensky_badekas" else np.zeros(3, dtype=np.float64)

    e1 = kv.get("ELLIPSOID_1", kv.get("ELLIPSOID", DEFAULT_ELLIPSOID)).upper()
    if e1 not in ELLIPSOIDS:
        e1 = DEFAULT_ELLIPSOID
    e2 = kv.get("ELLIPSOID_2", e1).upper()
    if e2 not in ELLIPSOIDS:
        e2 = e1

    return {
        "model": model,
        "ellipsoid": e1,
        "ellipsoid1": e1,
        "ellipsoid2": e2,
        "origin": origin,
        "translation": np.array([tx, ty, tz], dtype=np.float64),
        "rotations_arcsec": np.array([rx, ry, rz], dtype=np.float64),
        "ds_ppm": ds_ppm,
        "scale": 1.0 + ds_ppm * 1e-6,
    }


def load_helmert_params_csv(csv_path):
    """Lee el archivo *_params.csv con los 7 parámetros y metadatos del ajuste."""
    path = Path(csv_path)
    if not path.is_file():
        raise FileNotFoundError(f"No se encontró el archivo de parámetros:\n{csv_path}")

    metadata = {}
    params = {}
    param_order = ["Tx_m", "Ty_m", "Tz_m", "Rx_arcsec", "Ry_arcsec", "Rz_arcsec", "ds_ppm"]

    with open(path, mode="r", encoding="utf-8-sig") as f:
        reader = csv.reader(f)
        section = None
        for row in reader:
            if not row or all(cell.strip() == "" for cell in row):
                continue

            first = row[0].strip()
            if first == "Section":
                section = "metadata"
                continue
            elif first == "Parameter":
                section = "parameters"
                continue
            elif first == "Correlation_Matrix":
                section = "correlation"
                continue

            if section == "metadata" and first == "Metadata":
                metadata[row[1].strip()] = row[2].strip()
            elif section == "parameters" and first in param_order:
                params[first] = float(row[1])

    missing = [k for k in param_order if k not in params]
    if missing:
        raise ValueError(f"Faltan parámetros requeridos en '{path.name}': {missing}")

    origin = np.array([
        float(metadata.get("Origin_X0_m", 0.0)),
        float(metadata.get("Origin_Y0_m", 0.0)),
        float(metadata.get("Origin_Z0_m", 0.0)),
    ], dtype=np.float64)

    translation = np.array([
        params["Tx_m"],
        params["Ty_m"],
        params["Tz_m"],
    ], dtype=np.float64)

    rotations_arcsec = np.array([
        params["Rx_arcsec"],
        params["Ry_arcsec"],
        params["Rz_arcsec"],
    ], dtype=np.float64)

    ds_ppm = float(params["ds_ppm"])
    scale = 1.0 + ds_ppm * 1e-6
    ellipsoid_name = metadata.get("Ellipsoid", DEFAULT_ELLIPSOID).upper()
    if ellipsoid_name not in ELLIPSOIDS:
        ellipsoid_name = DEFAULT_ELLIPSOID

    return {
        "model": metadata.get("Model", "molodensky_badekas"),
        "ellipsoid": ellipsoid_name,
        "ellipsoid1": ellipsoid_name,
        "ellipsoid2": ellipsoid_name,
        "origin": origin,
        "translation": translation,
        "rotations_arcsec": rotations_arcsec,
        "ds_ppm": ds_ppm,
        "scale": scale,
    }


def load_helmert_params(param_path):
    """Carga parámetros desde .txt o .csv detectando el formato automáticamente."""
    path = Path(param_path)
    if path.suffix.lower() == ".csv":
        return load_helmert_params_csv(path)
    return load_helmert_params_txt(path)


def build_manual_param_dict(
    tx_m, ty_m, tz_m,
    rx_arcsec, ry_arcsec, rz_arcsec,
    ds_ppm,
    x0_m=0.0, y0_m=0.0, z0_m=0.0,
    model="bursa_wolf",
    ellipsoid=DEFAULT_ELLIPSOID,
    ellipsoid2=None,
):
    """Construye el diccionario de parámetros a partir de valores introducidos en la interfaz."""
    origin = np.array([float(x0_m), float(y0_m), float(z0_m)], dtype=np.float64)
    if model == "bursa_wolf":
        origin = np.zeros(3, dtype=np.float64)

    e1 = ellipsoid.upper()
    e2 = ellipsoid2.upper() if ellipsoid2 else e1

    return {
        "model": model,
        "ellipsoid": e1,
        "ellipsoid1": e1,
        "ellipsoid2": e2,
        "origin": origin,
        "translation": np.array([float(tx_m), float(ty_m), float(tz_m)], dtype=np.float64),
        "rotations_arcsec": np.array([float(rx_arcsec), float(ry_arcsec), float(rz_arcsec)], dtype=np.float64),
        "ds_ppm": float(ds_ppm),
        "scale": 1.0 + float(ds_ppm) * 1e-6,
    }


def _build_rotation_matrix(rx_arcsec, ry_arcsec, rz_arcsec):
    """Construye la matriz ortogonal exacta R = Rz(Rz) @ Ry(Ry) @ Rx(Rx) (Position Vector)."""
    arcsec2rad = np.pi / (180.0 * 3600.0)
    rx = rx_arcsec * arcsec2rad
    ry = ry_arcsec * arcsec2rad
    rz = rz_arcsec * arcsec2rad

    cx, sx = np.cos(rx), np.sin(rx)
    cy, sy = np.cos(ry), np.sin(ry)
    cz, sz = np.cos(rz), np.sin(rz)

    Rx = np.array([[1.0, 0.0, 0.0], [0.0, cx, -sx], [0.0, sx, cx]], dtype=np.float64)
    Ry = np.array([[cy, 0.0, sy], [0.0, 1.0, 0.0], [-sy, 0.0, cy]], dtype=np.float64)
    Rz = np.array([[cz, -sz, 0.0], [sz, cz, 0.0], [0.0, 0.0, 1.0]], dtype=np.float64)
    return Rz @ Ry @ Rx


class HelmertTransformer:
    """Transformador Helmert de 7 parámetros (Bursa-Wolf y Molodensky-Badekas)."""

    def __init__(self, param_dict):
        self.model = param_dict["model"]
        self.ellipsoid = param_dict.get("ellipsoid", DEFAULT_ELLIPSOID)
        self.X0 = np.asarray(param_dict["origin"], dtype=np.float64)
        self.T = np.asarray(param_dict["translation"], dtype=np.float64)
        self.rotations_arcsec = np.asarray(param_dict["rotations_arcsec"], dtype=np.float64)
        self.ds_ppm = float(param_dict.get("ds_ppm", (param_dict["scale"] - 1.0) * 1e6))
        self.s = float(param_dict["scale"])
        rx, ry, rz = self.rotations_arcsec
        self.R = _build_rotation_matrix(rx, ry, rz)

    @classmethod
    def from_file(cls, param_path):
        return cls(load_helmert_params(param_path))

    @classmethod
    def from_csv(cls, csv_path):
        return cls(load_helmert_params_csv(csv_path))

    def transform_ecef(self, coords_xyz, direction="forward"):
        pts = np.atleast_2d(np.asarray(coords_xyz, dtype=np.float64))
        dir_key = direction.lower()
        if dir_key == "forward":
            return self.X0 + self.T + self.s * ((pts - self.X0) @ self.R.T)
        elif dir_key == "inverse":
            return self.X0 + (1.0 / self.s) * ((pts - self.X0 - self.T) @ self.R)
        raise ValueError("direction debe ser 'forward' o 'inverse'.")


# =============================================================================
# PARSEO ROBUSTO DE ENTRADAS (CON/SIN ENCABEZADO, DD/DMS, ECEF, X1/X2)
# =============================================================================

def _tokenize_line(line):
    if ";" in line:
        return [c.strip() for c in line.split(";")]
    if "," in line:
        return [c.strip() for c in line.split(",")]
    if "\t" in line:
        return [c.strip() for c in line.split("\t")]
    return re.split(r"\s+", line.strip())


def _select_columns_from_header(header_lower, coord_type="auto", direction="forward"):
    """
    Resuelve índices de ID y 3 coordenadas (c1, c2, c3) evitando ambigüedades
    cuando el archivo contiene pares de datums (X1/X2, lat1/lat2) o columnas _in/_out.
    """
    id_candidates = ("id", "station", "station_id", "estacion", "punto", "nombre", "name", "vertice")
    id_col = next((i for i, c in enumerate(header_lower) if c in id_candidates), None)

    detected_type = coord_type.lower()
    if detected_type == "auto":
        geo_keys = ("lat", "latitud", "latitude", "lat_deg", "phi")
        cart_keys = ("x", "x_m", "x1", "x2", "x1_m", "x2_m", "x_in_m", "ecef_x")
        if any(any(k == col or col.startswith(k + "_") for k in geo_keys) for col in header_lower):
            detected_type = "geodetic"
        elif any(any(k == col or col.startswith(k + "_") for k in cart_keys) for col in header_lower):
            detected_type = "cartesian"
        else:
            raise ValueError(
                f"No se pudo determinar el tipo de coordenadas desde el encabezado {header_lower}."
            )

    dir_key = direction.lower()
    prefer_datum2 = (dir_key == "inverse")

    def _pick_axis(candidates_priority):
        for target in candidates_priority:
            for idx, col in enumerate(header_lower):
                if idx != id_col and col == target:
                    return idx
        for target in candidates_priority:
            for idx, col in enumerate(header_lower):
                if idx != id_col and col.startswith(target):
                    return idx
        return None

    if detected_type == "cartesian":
        col_indices = []
        for axis in ("x", "y", "z"):
            if prefer_datum2:
                prio = [f"{axis}2_m", f"{axis}2", f"{axis}_in_m", f"{axis}_m", f"ecef_{axis}", axis]
            else:
                prio = [f"{axis}1_m", f"{axis}1", f"{axis}_in_m", f"{axis}_m", f"ecef_{axis}", axis]
            found = _pick_axis(prio)
            if found is None:
                raise ValueError(f"No se encontró columna para el eje '{axis.upper()}' en {header_lower}.")
            col_indices.append(found)
    elif detected_type == "geodetic":
        if prefer_datum2:
            lat_prio = ["lat2_deg", "lat2", "lat_in_deg", "lat_deg", "latitud", "latitude", "lat", "phi"]
            lon_prio = ["lon2_deg", "lon2", "lon_in_deg", "lon_deg", "longitud", "longitude", "lon", "lam"]
            h_prio = ["h2_m", "h2", "h_in_m", "h_m", "h_elip_m", "alt", "altura", "height", "h"]
        else:
            lat_prio = ["lat1_deg", "lat1", "lat_in_deg", "lat_deg", "latitud", "latitude", "lat", "phi"]
            lon_prio = ["lon1_deg", "lon1", "lon_in_deg", "lon_deg", "longitud", "longitude", "lon", "lam"]
            h_prio = ["h1_m", "h1", "h_in_m", "h_m", "h_elip_m", "alt", "altura", "height", "h"]

        lat_idx = _pick_axis(lat_prio)
        lon_idx = _pick_axis(lon_prio)
        h_idx = _pick_axis(h_prio)
        if lat_idx is None or lon_idx is None:
            raise ValueError(f"Faltan columnas de latitud/longitud en {header_lower}.")
        col_indices = [lat_idx, lon_idx, h_idx]
    else:
        raise ValueError("coord_type debe ser 'auto', 'cartesian' o 'geodetic'.")

    return id_col, col_indices, detected_type


def _infer_type_from_values(c1_val, c2_val, c3_val, ang_fmt):
    """Infiere si las 3 coordenadas son geodésicas o cartesianas ECEF cuando no hay encabezado."""
    if ang_fmt == "DMS":
        return "geodetic"
    if -90.0 <= c1_val <= 90.0 and -180.0 <= c2_val <= 360.0 and math.hypot(c1_val, c2_val) < 1000.0:
        return "geodetic"
    return "cartesian"


def parse_input_coordinates_file(input_path, coord_type="auto", direction="forward"):
    """
    Lee archivos CSV o TXT con o sin encabezado, ignorando líneas en blanco y comentarios (#).
    """
    path = Path(input_path)
    if not path.is_file():
        raise FileNotFoundError(f"No se encontró el archivo de entrada:\n{input_path}")

    raw_rows = []
    with open(path, mode="r", encoding="utf-8-sig") as f:
        for line_num, raw_line in enumerate(f, start=1):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            tokens = _tokenize_line(line)
            if tokens and any(t != "" for t in tokens):
                raw_rows.append((line_num, tokens))

    if not raw_rows:
        raise ValueError(f"El archivo '{path.name}' no contiene registros válidos.")

    first_line_num, first_tokens = raw_rows[0]
    has_header = not any(_is_float_or_angle(tok) for tok in first_tokens[-3:])

    station_ids = []
    coords = []
    angular_formats = set()

    if has_header:
        header_lower = [col.lower() for col in first_tokens]
        id_col, col_indices, detected_type = _select_columns_from_header(
            header_lower, coord_type=coord_type, direction=direction
        )
        data_rows = raw_rows[1:]
        for row_num, row in data_rows:
            sid = row[id_col].strip() if (id_col is not None and id_col < len(row) and row[id_col].strip()) else f"PT{len(station_ids) + 1:02d}"
            if detected_type == "cartesian":
                x_v = float(row[col_indices[0]].replace(",", "."))
                y_v = float(row[col_indices[1]].replace(",", "."))
                z_v = float(row[col_indices[2]].replace(",", "."))
                coords.append([x_v, y_v, z_v])
                angular_formats.add("ECEF")
            else:
                lat_v, fmt1 = parse_angle_to_deg(row[col_indices[0]])
                lon_v, fmt2 = parse_angle_to_deg(row[col_indices[1]])
                h_idx = col_indices[2]
                h_v = float(row[h_idx].replace(",", ".")) if (h_idx is not None and h_idx < len(row) and row[h_idx].strip() != "") else 0.0
                coords.append([lat_v, lon_v, h_v])
                angular_formats.add("DMS" if ("DMS" in (fmt1, fmt2)) else "DD")
            station_ids.append(sid)
    else:
        detected_type = coord_type.lower() if coord_type.lower() != "auto" else None
        for row_num, tokens in raw_rows:
            id_auto = f"PT{len(station_ids) + 1:02d}"
            if len(tokens) == 8 and not _is_float_or_angle(tokens[0]):
                parts = [tokens[0], f"{tokens[1]} {tokens[2]} {tokens[3]}", f"{tokens[4]} {tokens[5]} {tokens[6]}", tokens[7]]
            elif len(tokens) == 7 and _is_float_or_angle(tokens[0]):
                parts = [id_auto, f"{tokens[0]} {tokens[1]} {tokens[2]}", f"{tokens[3]} {tokens[4]} {tokens[5]}", tokens[6]]
            elif len(tokens) == 3 and all(_is_float_or_angle(t) for t in tokens):
                parts = [id_auto, tokens[0], tokens[1], tokens[2]]
            elif len(tokens) >= 4:
                parts = tokens[:4]
            else:
                raise ValueError(f"Línea {row_num} inválida en '{path.name}': {tokens}")

            sid = parts[0].strip() or id_auto
            c1, fmt1 = parse_angle_to_deg(parts[1])
            c2, fmt2 = parse_angle_to_deg(parts[2])
            c3 = float(parts[3].replace(",", "."))
            row_ang = "DMS" if ("DMS" in (fmt1, fmt2)) else "DD"

            if detected_type is None:
                detected_type = _infer_type_from_values(c1, c2, c3, row_ang)

            angular_formats.add("ECEF" if detected_type == "cartesian" else row_ang)
            station_ids.append(sid)
            coords.append([c1, c2, c3])

    if not coords:
        raise ValueError(f"No se encontraron estaciones válidas en '{path.name}'.")

    fmt_label = "/".join(sorted(angular_formats))
    return station_ids, np.asarray(coords, dtype=np.float64), detected_type, fmt_label


# =============================================================================
# PIPELINE DE TRANSFORMACIÓN Y EXPORTACIÓN (CSV + TXT EN ./output)
# =============================================================================

def _format_dms_parts_for_txt(deg_val, is_lat=True):
    """
    Formatea un ángulo en grados decimales a componentes separados para TXT fijo:
    (signo_o_hemisferio, grados_int, minutos_int, segundos_float) y cadena DMS alineada.
    """
    hemi = ("N" if deg_val >= 0 else "S") if is_lat else ("E" if deg_val >= 0 else "W")
    v = abs(deg_val)
    d = int(v)
    rem = (v - d) * 60.0
    m = int(rem)
    s = (rem - m) * 60.0
    if round(s, 5) >= 60.0:
        s = 0.0
        m += 1
    if m >= 60:
        m = 0
        d += 1
    return f"{d:3d}° {m:02d}' {s:08.5f}\x22 {hemi}"


def write_destination_coordinates_txt(txt_path, res):
    """
    Exporta un archivo de texto plano (.txt) con formato de ancho fijo que contiene
    ÚNICAMENTE las coordenadas destino separadas en tres bloques independientes:
      - Bloque 1: Coordenadas Cartesianas Geocéntricas ECEF (X, Y, Z) [m]
      - Bloque 2: Coordenadas Geodésicas en Grados Decimales (Lat, Lon, h)
      - Bloque 3: Coordenadas Geodésicas en Grados, Minutos y Segundos (Lat DMS, Lon DMS, h)
    Reservando exactamente 25 espacios de ancho fijo para la identificación de cada estación.
    """
    out_txt_path = _resolve_in_output_dir(txt_path, default_ext=".txt")

    sentido_txt = (
        "Datum 1 -> Datum 2 (DIRECTA)"
        if res["direction"] == "forward"
        else "Datum 2 -> Datum 1 (INVERSA)"
    )
    tx, ty, tz = res["translation"]
    rx, ry, rz = res["rotations_arcsec"]
    x0, y0, z0 = res["origin"]

    sep = "=" * 102
    sub = "-" * 102

    lines = [
        sep,
        "RESULTADOS DE TRANSFORMACIÓN GEODÉSICA 3D — COORDENADAS DESTINO",
        "Instituto Geográfico Militar, 2026. WHSP",
        sep,
        f"Fecha y hora          : {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
        f"Archivo de entrada    : {res['input_name']}",
        f"Sentido transformación: {sentido_txt}",
        f"Sistema Destino (Out) : {res['ellip_dst']}",
        f"Modelo / Origen datos : {res['model']} ({res['params_source']})",
        f"Centroide X0 (m)      : [{x0:.4f}, {y0:.4f}, {z0:.4f}]",
        f"Parámetros (EPSG:9606): Tx={tx:+.6f} m | Ty={ty:+.6f} m | Tz={tz:+.6f} m | "
        f"Rx={rx:+.6f}\x22 | Ry={ry:+.6f}\x22 | Rz={rz:+.6f}\x22 | ds={res['ds_ppm']:+.6f} ppm",
        f"Total estaciones      : {len(res['station_ids'])}",
        sep,
        "",
        # ---------------------------------------------------------------------
        # BLOQUE 1: COORDENADAS CARTESIANAS GEOCÉNTRICAS ECEF (DESTINO)
        # ---------------------------------------------------------------------
        "BLOQUE 1: COORDENADAS CARTESIANAS GEOCÉNTRICAS ECEF DESTINO (X, Y, Z) [metros]",
        sub,
        f"{'ESTACION':<25}{'X_DEST (m)':>18}{'Y_DEST (m)':>18}{'Z_DEST (m)':>18}",
        sub,
    ]

    for i, sid in enumerate(res["station_ids"]):
        sid_25 = str(sid)[:25]
        xo, yo, zo = res["xyz_out"][i]
        lines.append(f"{sid_25:<25}{xo:18.4f}{yo:18.4f}{zo:18.4f}")

    lines.extend([
        sub,
        "",
        # ---------------------------------------------------------------------
        # BLOQUE 2: COORDENADAS GEODÉSICAS EN GRADOS DECIMALES (DESTINO)
        # ---------------------------------------------------------------------
        "BLOQUE 2: COORDENADAS GEODÉSICAS DESTINO — GRADOS DECIMALES (Latitud, Longitud, h)",
        sub,
        f"{'ESTACION':<25}{'LAT_DEST (deg)':>18}{'LON_DEST (deg)':>18}{'h_ELIP_DEST (m)':>18}",
        sub,
    ])

    for i, sid in enumerate(res["station_ids"]):
        sid_25 = str(sid)[:25]
        lao, loo, ho = res["llh_out"][i]
        lines.append(f"{sid_25:<25}{lao:18.9f}{loo:18.9f}{ho:18.4f}")

    lines.extend([
        sub,
        "",
        # ---------------------------------------------------------------------
        # BLOQUE 3: COORDENADAS GEODÉSICAS EN GRADOS, MINUTOS Y SEGUNDOS (DESTINO)
        # ---------------------------------------------------------------------
        "BLOQUE 3: COORDENADAS GEODÉSICAS DESTINO — GRADOS, MINUTOS Y SEGUNDOS (DMS)",
        sub,
        f"{'ESTACION':<25}{'LATITUD_DEST (DMS)':>22}{'LONGITUD_DEST (DMS)':>23}{'h_ELIP_DEST (m)':>18}",
        sub,
    ])

    for i, sid in enumerate(res["station_ids"]):
        sid_25 = str(sid)[:25]
        lao, loo, ho = res["llh_out"][i]
        lat_dms_str = _format_dms_parts_for_txt(lao, is_lat=True)
        lon_dms_str = _format_dms_parts_for_txt(loo, is_lat=False)
        lines.append(f"{sid_25:<25}{lat_dms_str:>22}{lon_dms_str:>23}{ho:18.4f}")

    lines.extend([
        sub,
        "",
    ])

    with open(out_txt_path, mode="w", encoding="utf-8") as f:
        f.write("\n".join(lines))

    return str(out_txt_path.resolve())


def transform_coordinates_file(
    input_csv,
    output_csv,
    output_txt=None,
    params_csv=None,
    param_dict=None,
    params_source_label=None,
    direction="forward",
    coord_type="auto",
    ellipsoid1=None,
    ellipsoid2=None,
):
    """
    Transforma coordenadas entre Datum 1 y Datum 2 aplicando parámetros de 7 incógnitas
    leídos desde `params_csv` (.txt/.csv) o suministrados directamente en `param_dict`.
    Genera tanto el archivo CSV completo como el archivo TXT de coordenadas destino
    en ./output.
    """
    input_path = Path(input_csv)

    if param_dict is not None:
        transformer = HelmertTransformer(param_dict)
        source_label = params_source_label or f"Introducidos manualmente ({transformer.model})"
    elif params_csv:
        params_path = Path(params_csv)
        transformer = HelmertTransformer.from_file(params_path)
        source_label = params_source_label or params_path.name
    else:
        raise ValueError("Debe proporcionar un archivo de parámetros (.txt/.csv) o ingresarlos manualmente.")

    station_ids, coords_in, detected_type, fmt_label = parse_input_coordinates_file(
        input_path, coord_type=coord_type, direction=direction
    )

    ref_ellipsoid = transformer.ellipsoid if transformer.ellipsoid in ELLIPSOIDS else DEFAULT_ELLIPSOID
    e1 = ellipsoid1.upper() if ellipsoid1 else ref_ellipsoid
    e2 = ellipsoid2.upper() if ellipsoid2 else ref_ellipsoid

    dir_key = direction.lower()
    ellip_src = e1 if dir_key == "forward" else e2
    ellip_dst = e2 if dir_key == "forward" else e1

    if detected_type == "cartesian":
        xyz_in = coords_in
        llh_in = ecef_to_geodetic(xyz_in, ellipsoid=ellip_src)
    else:
        llh_in = coords_in
        xyz_in = geodetic_to_ecef(llh_in, ellipsoid=ellip_src)

    xyz_out = transformer.transform_ecef(xyz_in, direction=dir_key)
    llh_out = ecef_to_geodetic(xyz_out, ellipsoid=ellip_dst)

    out_path = _resolve_in_output_dir(output_csv, default_ext=".csv")
    if output_txt:
        out_txt_target = _resolve_in_output_dir(output_txt, default_ext=".txt")
    else:
        out_txt_target = out_path.with_suffix(".txt")

    headers = [
        "station_id",
        "direction",
        "ellipsoid_in",
        "X_in_m", "Y_in_m", "Z_in_m",
        "lat_in_deg", "lon_in_deg", "h_in_m",
        "ellipsoid_out",
        "X_out_m", "Y_out_m", "Z_out_m",
        "lat_out_deg", "lon_out_deg",
        "lat_out_dms", "lon_out_dms",
        "h_out_m",
    ]

    with open(out_path, mode="w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(headers)
        for i, sid in enumerate(station_ids):
            xi, yi, zi = xyz_in[i]
            lai, loi, hi = llh_in[i]
            xo, yo, zo = xyz_out[i]
            lao, loo, ho = llh_out[i]
            writer.writerow([
                sid,
                dir_key,
                ellip_src,
                f"{xi:.4f}", f"{yi:.4f}", f"{zi:.4f}",
                f"{lai:.9f}", f"{loi:.9f}", f"{hi:.4f}",
                ellip_dst,
                f"{xo:.4f}", f"{yo:.4f}", f"{zo:.4f}",
                f"{lao:.9f}", f"{loo:.9f}",
                format_deg_to_dms(lao, True), format_deg_to_dms(loo, False),
                f"{ho:.4f}",
            ])

    res = {
        "station_ids": station_ids,
        "xyz_in": xyz_in,
        "llh_in": llh_in,
        "xyz_out": xyz_out,
        "llh_out": llh_out,
        "direction": dir_key,
        "model": transformer.model,
        "origin": transformer.X0,
        "translation": transformer.T,
        "rotations_arcsec": transformer.rotations_arcsec,
        "ds_ppm": transformer.ds_ppm,
        "ellip_src": ellip_src,
        "ellip_dst": ellip_dst,
        "detected_type": detected_type,
        "fmt_label": fmt_label,
        "params_source": source_label,
        "input_name": input_path.name,
        "output_path": str(out_path.resolve()),
    }

    txt_saved_path = write_destination_coordinates_txt(out_txt_target, res)
    res["output_txt_path"] = txt_saved_path
    return res


def build_summary_report(res):
    """Construye el reporte tabular detallado para mostrar en la interfaz gráfica."""
    sep = "=" * 124
    sub = "-" * 124
    sentido_txt = "Datum 1 -> Datum 2 (DIRECTA)" if res["direction"] == "forward" else "Datum 2 -> Datum 1 (INVERSA)"
    tx, ty, tz = res["translation"]
    rx, ry, rz = res["rotations_arcsec"]
    x0, y0, z0 = res["origin"]

    lines = [
        sep,
        "REPORTE DE TRANSFORMACIÓN DE COORDENADAS 3D EN LOTE (7 PARÁMETROS — EPSG:9606)",
        "Instituto Geográfico Militar, 2026. WHSP",
        sep,
        f"Fecha y hora          : {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
        f"Sentido transformación: {sentido_txt}",
        f"Modelo / Origen datos : {res['model']} ({res['params_source']})",
        f"Origen de reducción X0: [{x0:.4f}, {y0:.4f}, {z0:.4f}] m",
        f"Parámetros aplicados  : Tx={tx:+.6f} m, Ty={ty:+.6f} m, Tz={tz:+.6f} m | "
        f"Rx={rx:+.6f}\x22, Ry={ry:+.6f}\x22, Rz={rz:+.6f}\x22 | ds={res['ds_ppm']:+.6f} ppm",
        f"Elipsoide Origen (In) : {res['ellip_src']}  --->  Elipsoide Destino (Out): {res['ellip_dst']}",
        f"Archivo de entrada    : {res['input_name']} (Tipo: {res['detected_type'].upper()} | Formato: {res['fmt_label']})",
        f"Estaciones procesadas : {len(res['station_ids'])}",
        "",
        sep,
        f"{'ID':<25}{'X_out (m)':>15} {'Y_out (m)':>15} {'Z_out (m)':>15} | "
        f"{'Lat_out (deg)':>15} {'Lon_out (deg)':>15} {'h_out (m)':>11} | {'Sist.Out':<8}",
        sub,
    ]

    for i, sid in enumerate(res["station_ids"]):
        sid_25 = str(sid)[:25]
        xo, yo, zo = res["xyz_out"][i]
        lao, loo, ho = res["llh_out"][i]
        lines.append(
            f"{sid_25:<25}{xo:15.4f} {yo:15.4f} {zo:15.4f} | "
            f"{lao:15.8f} {loo:15.8f} {ho:11.3f} | {res['ellip_dst']:<8}"
        )

    lines.append(sep)
    lines.append(f"ARCHIVO CSV GUARDADO EN:\n  {res['output_path']}")
    if res.get("output_txt_path"):
        lines.append(f"ARCHIVO TXT (3 BLOQUES DESTINO) GUARDADO EN:\n  {res['output_txt_path']}")
    lines.append(sep)
    return "\n".join(lines)


# =============================================================================
# INTERFAZ GRÁFICA (TKINTER — SOPORTE ARCHIVO O ENTRADA MANUAL DE PARÁMETROS)
# =============================================================================

class BatchTransformerGUI(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title(PROGRAM_TITLE)
        self.geometry("1060x860")
        self.minsize(920, 750)

        OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

        # Variables de parámetros (archivo vs manual)
        self.param_mode_var = tk.StringVar(value="file")
        self.params_path_var = tk.StringVar()
        self.manual_model_var = tk.StringVar(value="bursa_wolf")

        self.tx_var = tk.StringVar(value="0.000000")
        self.ty_var = tk.StringVar(value="0.000000")
        self.tz_var = tk.StringVar(value="0.000000")
        self.rx_var = tk.StringVar(value="0.000000")
        self.ry_var = tk.StringVar(value="0.000000")
        self.rz_var = tk.StringVar(value="0.000000")
        self.ds_var = tk.StringVar(value="0.000000")

        self.x0_var = tk.StringVar(value="0.0000")
        self.y0_var = tk.StringVar(value="0.0000")
        self.z0_var = tk.StringVar(value="0.0000")

        # Variables de archivos y configuración geodésica
        self.input_path_var = tk.StringVar()
        self.output_path_var = tk.StringVar()
        self.output_txt_path_var = tk.StringVar()
        self.direction_var = tk.StringVar(value="forward")
        self.coord_type_var = tk.StringVar(value="auto")
        self.ellip1_var = tk.StringVar(value=DEFAULT_ELLIPSOID)
        self.ellip2_var = tk.StringVar(value=DEFAULT_ELLIPSOID)

        self._build_ui()
        self._detect_default_params()
        self._toggle_param_inputs()

    def _detect_default_params(self):
        """Busca automáticamente *_params.txt o *_params.csv en ./output/; si no existe, activa entrada manual."""
        encontrado = None
        if OUTPUT_DIR.is_dir():
            for candidato in (
                "helmert_mb_params.txt",
                "helmert_mb_params.csv",
                "comparacion_mb_bw_mb_params.csv",
                "fiji_helmert_params.csv",
            ):
                p = OUTPUT_DIR / candidato
                if p.is_file():
                    encontrado = p
                    break
            if encontrado is None:
                lista = sorted(OUTPUT_DIR.glob("*_params.txt")) + sorted(OUTPUT_DIR.glob("*_params.csv"))
                if lista:
                    encontrado = lista[0]

        if encontrado is not None:
            self.param_mode_var.set("file")
            self.params_path_var.set(str(encontrado.resolve()))
            self._populate_fields_from_file(encontrado)
        else:
            self.param_mode_var.set("manual")

    def _populate_fields_from_file(self, param_path):
        """Rellena los campos visibles con los valores del archivo (.txt o .csv) cargado."""
        try:
            info = load_helmert_params(param_path)
            tx, ty, tz = info["translation"]
            rx, ry, rz = info["rotations_arcsec"]
            x0, y0, z0 = info["origin"]
            self.tx_var.set(f"{tx:.6f}")
            self.ty_var.set(f"{ty:.6f}")
            self.tz_var.set(f"{tz:.6f}")
            self.rx_var.set(f"{rx:.6f}")
            self.ry_var.set(f"{ry:.6f}")
            self.rz_var.set(f"{rz:.6f}")
            self.ds_var.set(f"{info['ds_ppm']:.6f}")
            self.x0_var.set(f"{x0:.4f}")
            self.y0_var.set(f"{y0:.4f}")
            self.z0_var.set(f"{z0:.4f}")
            self.manual_model_var.set(
                "molodensky_badekas" if info["model"] == "molodensky_badekas" else "bursa_wolf"
            )
            e1 = info.get("ellipsoid1", info["ellipsoid"])
            e2 = info.get("ellipsoid2", e1)
            if e1 in ELLIPSOIDS:
                self.ellip1_var.set(e1)
            if e2 in ELLIPSOIDS:
                self.ellip2_var.set(e2)
        except Exception:
            pass

    def _build_ui(self):
        main_frame = ttk.Frame(self, padding=12)
        main_frame.pack(fill=tk.BOTH, expand=True)

        ttk.Label(main_frame, text=PROGRAM_TITLE, font=("", 11, "bold")).pack(anchor=tk.W, pady=(0, 8))

        # --- PANEL 1: PARÁMETROS DE TRANSFORMACIÓN (ARCHIVO O MANUAL) ---
        param_frame = ttk.LabelFrame(
            main_frame, text="1. Parámetros de Transformación (7 Parámetros — Convención Position Vector EPSG:9606)", padding=10
        )
        param_frame.pack(fill=tk.X, pady=(0, 8))

        mode_row = ttk.Frame(param_frame)
        mode_row.pack(fill=tk.X, pady=(0, 6))

        ttk.Radiobutton(
            mode_row, text="Cargar desde archivo (.txt / *_params.csv)",
            variable=self.param_mode_var, value="file", command=self._toggle_param_inputs
        ).pack(side=tk.LEFT, padx=(0, 20))

        ttk.Radiobutton(
            mode_row, text="Introducir parámetros manualmente en la aplicación",
            variable=self.param_mode_var, value="manual", command=self._toggle_param_inputs
        ).pack(side=tk.LEFT)

        # Fila de archivo de parámetros
        file_row = ttk.Frame(param_frame)
        file_row.pack(fill=tk.X, pady=(0, 8))

        ttk.Label(file_row, text="Archivo parámetros (.txt/.csv):").pack(side=tk.LEFT)
        self.entry_params = ttk.Entry(file_row, textvariable=self.params_path_var)
        self.entry_params.pack(side=tk.LEFT, fill=tk.X, expand=True, padx=6)
        self.btn_params = ttk.Button(file_row, text="Examinar...", command=self._browse_params)
        self.btn_params.pack(side=tk.LEFT)

        # Cuadrícula de parámetros manuales (siempre visible para inspección o edición)
        grid_frame = ttk.Frame(param_frame)
        grid_frame.pack(fill=tk.X)

        # Modelo (BW vs MB)
        ttk.Label(grid_frame, text="Modelo:", font=("", 8, "bold")).grid(row=0, column=0, sticky=tk.W, pady=2)
        self.rb_bw = ttk.Radiobutton(
            grid_frame, text="Bursa-Wolf (X0 = 0)",
            variable=self.manual_model_var, value="bursa_wolf", command=self._toggle_origin_inputs
        )
        self.rb_bw.grid(row=0, column=1, columnspan=2, sticky=tk.W, pady=2)

        self.rb_mb = ttk.Radiobutton(
            grid_frame, text="Molodensky-Badekas (con centroide X0)",
            variable=self.manual_model_var, value="molodensky_badekas", command=self._toggle_origin_inputs
        )
        self.rb_mb.grid(row=0, column=3, columnspan=3, sticky=tk.W, pady=2)

        # Fila 1: Traslaciones + Escala
        ttk.Label(grid_frame, text="Tx (m):").grid(row=1, column=0, sticky=tk.W, pady=3)
        self.ent_tx = ttk.Entry(grid_frame, textvariable=self.tx_var, width=14)
        self.ent_tx.grid(row=1, column=1, sticky=tk.W, padx=(4, 14), pady=3)

        ttk.Label(grid_frame, text="Ty (m):").grid(row=1, column=2, sticky=tk.W, pady=3)
        self.ent_ty = ttk.Entry(grid_frame, textvariable=self.ty_var, width=14)
        self.ent_ty.grid(row=1, column=3, sticky=tk.W, padx=(4, 14), pady=3)

        ttk.Label(grid_frame, text="Tz (m):").grid(row=1, column=4, sticky=tk.W, pady=3)
        self.ent_tz = ttk.Entry(grid_frame, textvariable=self.tz_var, width=14)
        self.ent_tz.grid(row=1, column=5, sticky=tk.W, padx=(4, 14), pady=3)

        ttk.Label(grid_frame, text="ds (ppm):").grid(row=1, column=6, sticky=tk.W, pady=3)
        self.ent_ds = ttk.Entry(grid_frame, textvariable=self.ds_var, width=14)
        self.ent_ds.grid(row=1, column=7, sticky=tk.W, padx=(4, 0), pady=3)

        # Fila 2: Rotaciones
        ttk.Label(grid_frame, text='Rx ("):').grid(row=2, column=0, sticky=tk.W, pady=3)
        self.ent_rx = ttk.Entry(grid_frame, textvariable=self.rx_var, width=14)
        self.ent_rx.grid(row=2, column=1, sticky=tk.W, padx=(4, 14), pady=3)

        ttk.Label(grid_frame, text='Ry ("):').grid(row=2, column=2, sticky=tk.W, pady=3)
        self.ent_ry = ttk.Entry(grid_frame, textvariable=self.ry_var, width=14)
        self.ent_ry.grid(row=2, column=3, sticky=tk.W, padx=(4, 14), pady=3)

        ttk.Label(grid_frame, text='Rz ("):').grid(row=2, column=4, sticky=tk.W, pady=3)
        self.ent_rz = ttk.Entry(grid_frame, textvariable=self.rz_var, width=14)
        self.ent_rz.grid(row=2, column=5, sticky=tk.W, padx=(4, 14), pady=3)

        # Fila 3: Centroide X0 (solo Molodensky-Badekas)
        ttk.Label(grid_frame, text="X0 (m):").grid(row=3, column=0, sticky=tk.W, pady=3)
        self.ent_x0 = ttk.Entry(grid_frame, textvariable=self.x0_var, width=14)
        self.ent_x0.grid(row=3, column=1, sticky=tk.W, padx=(4, 14), pady=3)

        ttk.Label(grid_frame, text="Y0 (m):").grid(row=3, column=2, sticky=tk.W, pady=3)
        self.ent_y0 = ttk.Entry(grid_frame, textvariable=self.y0_var, width=14)
        self.ent_y0.grid(row=3, column=3, sticky=tk.W, padx=(4, 14), pady=3)

        ttk.Label(grid_frame, text="Z0 (m):").grid(row=3, column=4, sticky=tk.W, pady=3)
        self.ent_z0 = ttk.Entry(grid_frame, textvariable=self.z0_var, width=14)
        self.ent_z0.grid(row=3, column=5, sticky=tk.W, padx=(4, 14), pady=3)

        self.manual_widgets = [
            self.rb_bw, self.rb_mb,
            self.ent_tx, self.ent_ty, self.ent_tz,
            self.ent_rx, self.ent_ry, self.ent_rz,
            self.ent_ds,
        ]
        self.origin_widgets = [self.ent_x0, self.ent_y0, self.ent_z0]

        # --- PANEL 2: ARCHIVOS DE COORDENADAS Y CONFIGURACIÓN ---
        io_frame = ttk.LabelFrame(main_frame, text="2. Archivos de Coordenadas y Configuración Geodésica (Salidas en ./output)", padding=10)
        io_frame.pack(fill=tk.X, pady=(0, 8))

        ttk.Label(io_frame, text="Coordenadas entrada (.csv/.txt):").grid(row=0, column=0, sticky=tk.W, pady=3)
        ttk.Entry(io_frame, textvariable=self.input_path_var).grid(row=0, column=1, columnspan=3, sticky=tk.EW, padx=6, pady=3)
        ttk.Button(io_frame, text="Examinar...", command=self._browse_input).grid(row=0, column=4, pady=3)

        ttk.Label(io_frame, text="Archivo CSV de salida (./output):").grid(row=1, column=0, sticky=tk.W, pady=3)
        ttk.Entry(io_frame, textvariable=self.output_path_var).grid(row=1, column=1, columnspan=3, sticky=tk.EW, padx=6, pady=3)
        ttk.Button(io_frame, text="Guardar como...", command=self._browse_output).grid(row=1, column=4, pady=3)

        ttk.Label(io_frame, text="Archivo TXT destino (./output):").grid(row=2, column=0, sticky=tk.W, pady=3)
        ttk.Entry(io_frame, textvariable=self.output_txt_path_var).grid(row=2, column=1, columnspan=3, sticky=tk.EW, padx=6, pady=3)
        ttk.Button(io_frame, text="Guardar TXT...", command=self._browse_output_txt).grid(row=2, column=4, pady=3)

        # Dirección y elipsoides
        dir_box = ttk.Frame(io_frame)
        dir_box.grid(row=3, column=0, columnspan=2, sticky=tk.W, pady=(6, 0))
        ttk.Label(dir_box, text="Dirección:", font=("", 9, "bold")).pack(side=tk.LEFT, padx=(0, 8))
        ttk.Radiobutton(
            dir_box, text="Directa (Datum 1 → Datum 2)",
            variable=self.direction_var, value="forward", command=self._update_default_output
        ).pack(side=tk.LEFT, padx=(0, 12))
        ttk.Radiobutton(
            dir_box, text="Inversa (Datum 2 → Datum 1)",
            variable=self.direction_var, value="inverse", command=self._update_default_output
        ).pack(side=tk.LEFT)

        elip_box = ttk.Frame(io_frame)
        elip_box.grid(row=3, column=2, columnspan=3, sticky=tk.E, pady=(6, 0))
        ttk.Label(elip_box, text="Datum 1:").pack(side=tk.LEFT)
        ttk.Combobox(
            elip_box, textvariable=self.ellip1_var, values=list(ELLIPSOIDS.keys()), state="readonly", width=11
        ).pack(side=tk.LEFT, padx=(4, 10))

        ttk.Label(elip_box, text="Datum 2:").pack(side=tk.LEFT)
        ttk.Combobox(
            elip_box, textvariable=self.ellip2_var, values=list(ELLIPSOIDS.keys()), state="readonly", width=11
        ).pack(side=tk.LEFT, padx=(4, 10))

        ttk.Label(elip_box, text="Entrada:").pack(side=tk.LEFT)
        ttk.Combobox(
            elip_box, textvariable=self.coord_type_var, values=["auto", "cartesian", "geodetic"], state="readonly", width=10
        ).pack(side=tk.LEFT, padx=(4, 0))

        io_frame.columnconfigure(1, weight=1)

        # --- PANEL 3: ACCIONES ---
        btn_frame = ttk.Frame(main_frame)
        btn_frame.pack(fill=tk.X, pady=(0, 8))

        ttk.Button(btn_frame, text="Transformar Coordenadas", command=self._run_transformation).pack(side=tk.LEFT, padx=(0, 8))
        self.btn_save_params = ttk.Button(
            btn_frame, text="Guardar Parámetros en ./output (.txt)...", command=self._save_manual_params_txt
        )
        self.btn_save_params.pack(side=tk.LEFT, padx=(0, 8))
        ttk.Button(btn_frame, text="Restablecer Parámetros a Cero", command=self._reset_manual_params).pack(side=tk.LEFT, padx=(0, 8))
        ttk.Button(btn_frame, text="Limpiar Visor", command=self._clear_output).pack(side=tk.LEFT)

        # --- PANEL 4: RESULTADOS ---
        res_frame = ttk.LabelFrame(main_frame, text="3. Resultados de la Transformación", padding=8)
        res_frame.pack(fill=tk.BOTH, expand=True)

        self.output_text = scrolledtext.ScrolledText(
            res_frame, wrap=tk.NONE, font=("Consolas", 9), state=tk.DISABLED
        )
        self.output_text.pack(fill=tk.BOTH, expand=True)

    def _toggle_param_inputs(self):
        is_file = (self.param_mode_var.get() == "file")
        self.entry_params.config(state=tk.NORMAL if is_file else tk.DISABLED)
        self.btn_params.config(state=tk.NORMAL if is_file else tk.DISABLED)
        self.btn_save_params.config(state=tk.DISABLED if is_file else tk.NORMAL)

        state_manual = tk.DISABLED if is_file else tk.NORMAL
        for w in self.manual_widgets:
            w.config(state=state_manual)

        self._toggle_origin_inputs()

    def _toggle_origin_inputs(self):
        is_file = (self.param_mode_var.get() == "file")
        is_mb = (self.manual_model_var.get() == "molodensky_badekas")
        state_orig = tk.NORMAL if (not is_file and is_mb) else tk.DISABLED
        for w in self.origin_widgets:
            w.config(state=state_orig)

    def _reset_manual_params(self):
        self.param_mode_var.set("manual")
        for var in (self.tx_var, self.ty_var, self.tz_var, self.rx_var, self.ry_var, self.rz_var, self.ds_var):
            var.set("0.000000")
        for var in (self.x0_var, self.y0_var, self.z0_var):
            var.set("0.0000")
        self._toggle_param_inputs()

    def _parse_float_field(self, var, label):
        try:
            val = float(var.get().strip().replace(",", "."))
            if not math.isfinite(val):
                raise ValueError
            return val
        except ValueError:
            raise ValueError(f"Valor numérico inválido en el parámetro '{label}': '{var.get()}'.")

    def _get_manual_param_dict(self):
        model = self.manual_model_var.get()
        tx = self._parse_float_field(self.tx_var, "Tx (m)")
        ty = self._parse_float_field(self.ty_var, "Ty (m)")
        tz = self._parse_float_field(self.tz_var, "Tz (m)")
        rx = self._parse_float_field(self.rx_var, 'Rx (")')
        ry = self._parse_float_field(self.ry_var, 'Ry (")')
        rz = self._parse_float_field(self.rz_var, 'Rz (")')
        ds = self._parse_float_field(self.ds_var, "ds (ppm)")

        if model == "molodensky_badekas":
            x0 = self._parse_float_field(self.x0_var, "X0 (m)")
            y0 = self._parse_float_field(self.y0_var, "Y0 (m)")
            z0 = self._parse_float_field(self.z0_var, "Z0 (m)")
        else:
            x0 = y0 = z0 = 0.0

        return build_manual_param_dict(
            tx_m=tx, ty_m=ty, tz_m=tz,
            rx_arcsec=rx, ry_arcsec=ry, rz_arcsec=rz,
            ds_ppm=ds,
            x0_m=x0, y0_m=y0, z0_m=z0,
            model=model,
            ellipsoid=self.ellip1_var.get(),
            ellipsoid2=self.ellip2_var.get(),
        )

    def _save_manual_params_txt(self):
        """Valida los parámetros manuales y guarda el archivo .txt en ./output."""
        try:
            manual_dict = self._get_manual_param_dict()
            OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
            init_dir = str(OUTPUT_DIR.resolve())
            default_name = f"parametros_{manual_dict['model']}.txt"

            filepath = filedialog.asksaveasfilename(
                title="Guardar parámetros de transformación en ./output (.txt)",
                initialdir=init_dir,
                initialfile=default_name,
                defaultextension=".txt",
                filetypes=[("Archivo de texto (*.txt)", "*.txt"), ("Todos los archivos", "*.*")],
            )
            if not filepath:
                return

            saved_path = save_helmert_params_txt(
                filepath,
                manual_dict,
                ellipsoid1=self.ellip1_var.get(),
                ellipsoid2=self.ellip2_var.get(),
            )
            self.params_path_var.set(saved_path)
            messagebox.showinfo(
                "Parámetros guardados en ./output",
                f"Los parámetros se guardaron correctamente en:\n{saved_path}\n\n"
                "Ahora puedes volver a cargarlos en cualquier momento desde 'Cargar desde archivo'.",
            )
        except Exception as exc:
            messagebox.showerror("Error al guardar parámetros", str(exc))

    def _browse_params(self):
        OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
        init_dir = str(OUTPUT_DIR.resolve())
        filepath = filedialog.askopenfilename(
            title="Seleccionar archivo de parámetros (.txt o *_params.csv)",
            initialdir=init_dir,
            filetypes=[
                ("Archivos de parámetros (*.txt;*.csv)", "*.txt *.csv"),
                ("Archivos de texto (*.txt)", "*.txt"),
                ("Archivos CSV (*.csv)", "*.csv"),
                ("Todos los archivos", "*.*"),
            ],
        )
        if filepath:
            self.params_path_var.set(filepath)
            self._populate_fields_from_file(filepath)

    def _browse_input(self):
        init_dir = str(OUTPUT_DIR.resolve()) if OUTPUT_DIR.is_dir() else "."
        filepath = filedialog.askopenfilename(
            title="Seleccionar archivo de coordenadas a transformar",
            initialdir=init_dir,
            filetypes=[("Archivos CSV y Texto", "*.csv *.txt"), ("Todos los archivos", "*.*")],
        )
        if filepath:
            self.input_path_var.set(filepath)
            self._update_default_output()

    def _browse_output(self):
        OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
        init_dir = str(OUTPUT_DIR.resolve())
        current_out = self.output_path_var.get().strip()
        init_file = Path(current_out).name if current_out else "coordenadas_transformadas.csv"

        filepath = filedialog.asksaveasfilename(
            title="Guardar archivo CSV transformado en ./output",
            initialdir=init_dir,
            initialfile=init_file,
            defaultextension=".csv",
            filetypes=[("Archivo CSV", "*.csv")],
        )
        if filepath:
            resolved = _resolve_in_output_dir(filepath, default_ext=".csv")
            self.output_path_var.set(str(resolved.resolve()))

    def _browse_output_txt(self):
        OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
        init_dir = str(OUTPUT_DIR.resolve())
        current_txt = self.output_txt_path_var.get().strip()
        init_file = Path(current_txt).name if current_txt else "coordenadas_transformadas.txt"

        filepath = filedialog.asksaveasfilename(
            title="Guardar archivo TXT de coordenadas destino en ./output",
            initialdir=init_dir,
            initialfile=init_file,
            defaultextension=".txt",
            filetypes=[("Archivo de texto (*.txt)", "*.txt")],
        )
        if filepath:
            resolved = _resolve_in_output_dir(filepath, default_ext=".txt")
            self.output_txt_path_var.set(str(resolved.resolve()))

    def _update_default_output(self):
        in_str = self.input_path_var.get().strip()
        if not in_str:
            return
        in_path = Path(in_str)
        sufijo = "directa" if self.direction_var.get() == "forward" else "inversa"
        OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
        out_default_csv = OUTPUT_DIR / f"{in_path.stem}_transformado_{sufijo}.csv"
        out_default_txt = OUTPUT_DIR / f"{in_path.stem}_transformado_{sufijo}.txt"
        self.output_path_var.set(str(out_default_csv.resolve()))
        self.output_txt_path_var.set(str(out_default_txt.resolve()))

    def _clear_output(self):
        self.output_text.config(state=tk.NORMAL)
        self.output_text.delete("1.0", tk.END)
        self.output_text.config(state=tk.DISABLED)

    def _run_transformation(self):
        try:
            input_p = self.input_path_var.get().strip()
            if not input_p:
                raise ValueError("Seleccione el archivo de coordenadas de entrada.")

            output_p = self.output_path_var.get().strip()
            if not output_p:
                self._update_default_output()
                output_p = self.output_path_var.get().strip()
            else:
                resolved_out = _resolve_in_output_dir(output_p, default_ext=".csv")
                output_p = str(resolved_out.resolve())
                self.output_path_var.set(output_p)

            output_txt_p = self.output_txt_path_var.get().strip()
            if not output_txt_p:
                resolved_txt = Path(output_p).with_suffix(".txt")
                output_txt_p = str(resolved_txt.resolve())
                self.output_txt_path_var.set(output_txt_p)
            else:
                resolved_txt = _resolve_in_output_dir(output_txt_p, default_ext=".txt")
                output_txt_p = str(resolved_txt.resolve())
                self.output_txt_path_var.set(output_txt_p)

            mode = self.param_mode_var.get()
            params_p = self.params_path_var.get().strip()

            # Si está en modo archivo pero no se indicó ruta, cambiar o pedir parámetros manuales
            if mode == "file" and not params_p:
                if messagebox.askyesno(
                    "Sin archivo de parámetros",
                    "No se ha proporcionado un archivo de parámetros (.txt / .csv).\n\n"
                    "¿Deseas utilizar los parámetros introducidos manualmente en la aplicación?"
                ):
                    self.param_mode_var.set("manual")
                    self._toggle_param_inputs()
                    mode = "manual"
                else:
                    return

            if mode == "file":
                res = transform_coordinates_file(
                    input_csv=input_p,
                    output_csv=output_p,
                    output_txt=output_txt_p,
                    params_csv=params_p,
                    direction=self.direction_var.get(),
                    coord_type=self.coord_type_var.get(),
                    ellipsoid1=self.ellip1_var.get(),
                    ellipsoid2=self.ellip2_var.get(),
                )
            else:
                manual_dict = self._get_manual_param_dict()
                res = transform_coordinates_file(
                    input_csv=input_p,
                    output_csv=output_p,
                    output_txt=output_txt_p,
                    param_dict=manual_dict,
                    params_source_label="Parámetros introducidos manualmente",
                    direction=self.direction_var.get(),
                    coord_type=self.coord_type_var.get(),
                    ellipsoid1=self.ellip1_var.get(),
                    ellipsoid2=self.ellip2_var.get(),
                )

            report = build_summary_report(res)
            self.output_text.config(state=tk.NORMAL)
            self.output_text.delete("1.0", tk.END)
            self.output_text.insert(tk.END, report)
            self.output_text.config(state=tk.DISABLED)

            messagebox.showinfo(
                "Transformación completada",
                f"Se transformaron {len(res['station_ids'])} estaciones correctamente.\n\n"
                f"Archivo CSV guardado en:\n{res['output_path']}\n\n"
                f"Archivo TXT (3 bloques destino) guardado en:\n{res['output_txt_path']}",
            )
        except Exception as exc:
            messagebox.showerror("Error", str(exc))


if __name__ == "__main__":
    app = BatchTransformerGUI()
    app.mainloop()
