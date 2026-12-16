import argparse
import calendar
import csv
from dataclasses import dataclass
from datetime import date
import html
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

# ==============================================================================
# CONFIGURACIÓN DE RUTAS TCL/TK PARA EJECUTABLES PYINSTALLER (CONDA / SPYDER)
# ==============================================================================
if getattr(sys, "frozen", False) and hasattr(sys, "_MEIPASS"):
    meipass_dir = Path(sys._MEIPASS)
    for tcl_candidate in (
        meipass_dir / "tcl" / "tcl8.6",
        meipass_dir / "_tcl_data",
        meipass_dir / "tcl8.6",
    ):
        if tcl_candidate.is_dir():
            os.environ["TCL_LIBRARY"] = str(tcl_candidate)
            break

    for tk_candidate in (
        meipass_dir / "tcl" / "tk8.6",
        meipass_dir / "_tk_data",
        meipass_dir / "tk8.6",
    ):
        if tk_candidate.is_dir():
            os.environ["TK_LIBRARY"] = str(tk_candidate)
            break

import tkinter as tk
from tkinter import filedialog, messagebox, scrolledtext, ttk

# ==============================================================================
# CONSTANTES GEODÉSICAS Y POLO DE EULER PLACA SUDAMERICANA (SOAM)
# ==============================================================================
GRS80_A = 6378137.0  # Semieje mayor GRS80 (m)
GRS80_F = 1.0 / 298.257222101  # Aplanamiento GRS80
GRS80_E2 = 2 * GRS80_F - GRS80_F**2  # Primera excentricidad al cuadrado

MAS_TO_RAD = math.pi / (180.0 * 3600.0 * 1000.0)
DEG_MYR_TO_RAD_YR = math.radians(1.0) * 1e-6
MM_TO_M = 1e-3
PPB_TO_UNIT = 1e-9

# Polo de Euler Placa Sudamericana (ITRF2014-PMM - Altamimi et al., 2017)
SOAM_POLE_LAT_DEG = -22.58
SOAM_POLE_LON_DEG = -112.83
SOAM_OMEGA_DEG_MYR = 0.109

KNOWN_HEADERS = {
    "id",
    "punto",
    "estacion",
    "nombre",
    "sta",
    "station",
    "lat",
    "latitud",
    "lon",
    "longitud",
    "h",
    "altura",
    "x",
    "y",
    "z",
    "c1",
    "c2",
    "c3",
    "desc",
    "descripcion",
    "comentario",
    "obs",
    "observacion",
    "nota",
}

DEFAULT_EPOCH_DATE_BY_FRAME = {
    "ITRF94": "26.05.1995",    # ~1995.4
    "ITRF2014": "01.01.2010",  # 2010.0
    "ITRF2020": "01.01.2015",  # 2015.0
}

DEFAULT_TARGET_EPOCH_DATE = "30.05.2026"  # ~2026.4096


@dataclass
class Helmert14Params:
    """Parámetros de transformación de 14 parámetros (convención Position Vector)."""

    t0: float
    tx: float
    ty: float
    tz: float
    d: float
    rx: float
    ry: float
    rz: float
    dtx: float
    dty: float
    dtz: float
    dd: float
    drx: float
    dry: float
    drz: float


# Parámetros oficiales IERS (Marco Nuevo -> Marco Viejo)
PARAMS_ITRF2014_TO_ITRF94 = Helmert14Params(
    t0=2010.0,
    tx=7.4,
    ty=-0.5,
    tz=-62.8,
    d=3.80,
    rx=0.00,
    ry=0.00,
    rz=0.26,
    dtx=0.1,
    dty=-0.5,
    dtz=-3.3,
    dd=0.12,
    drx=0.00,
    dry=0.00,
    drz=0.02,
)

PARAMS_ITRF2020_TO_ITRF2014 = Helmert14Params(
    t0=2015.0,
    tx=-1.4,
    ty=-0.9,
    tz=1.4,
    d=-0.42,
    rx=0.00,
    ry=0.00,
    rz=0.00,
    dtx=0.0,
    dty=-0.1,
    dtz=0.2,
    dd=0.00,
    drx=0.00,
    dry=0.00,
    drz=0.00,
)


def parse_epoch_input(raw_epoch: str | float) -> tuple[float, str]:
    """
    Convierte una fecha en formato DD.MM.YYYY (o época decimal si se provee así)
    a (epoca_decimal, etiqueta_formateada_DD_MM_YYYY).
    """
    if isinstance(raw_epoch, (int, float)):
        ep_dec = float(raw_epoch)
        return ep_dec, decimal_epoch_to_ddmmyyyy(ep_dec)

    s = str(raw_epoch).strip()
    if not s:
        raise ValueError("La época no puede estar vacía. Use el formato DD.MM.YYYY (ej. 26.05.1995).")

    match_date = re.fullmatch(r"(\d{1,2})[./-](\d{1,2})[./-](\d{4})", s)
    if match_date:
        day = int(match_date.group(1))
        month = int(match_date.group(2))
        year = int(match_date.group(3))
        try:
            dt_obj = date(year, month, day)
        except ValueError as exc:
            raise ValueError(
                f"Fecha inválida '{s}': {exc}. Verifique día, mes y año en formato DD.MM.YYYY."
            ) from exc

        days_in_year = 366 if calendar.isleap(year) else 365
        doy = dt_obj.timetuple().tm_yday
        ep_dec = year + (doy - 0.5) / days_in_year
        return ep_dec, f"{day:02d}.{month:02d}.{year:04d}"

    if re.fullmatch(r"\d{4}(?:[.,]\d+)?", s):
        ep_dec = float(s.replace(",", "."))
        return ep_dec, decimal_epoch_to_ddmmyyyy(ep_dec)

    raise ValueError(
        f"Formato de época no reconocido: '{s}'. Ingrese la fecha como DD.MM.YYYY (ej. 26.05.1995)."
    )


def decimal_epoch_to_ddmmyyyy(ep_dec: float) -> str:
    """Convierte una época decimal (ej. 1995.4) a su fecha aproximada DD.MM.YYYY."""
    year = int(math.floor(ep_dec))
    frac = ep_dec - year
    days_in_year = 366 if calendar.isleap(year) else 365
    day_offset = int(round(frac * days_in_year))
    day_offset = max(0, min(days_in_year - 1, day_offset))
    dt_obj = date.fromordinal(date(year, 1, 1).toordinal() + day_offset)
    return f"{dt_obj.day:02d}.{dt_obj.month:02d}.{dt_obj.year:04d}"


def geodetic_to_cartesian(
    lat_deg: float, lon_deg: float, h: float
) -> tuple[float, float, float]:
    lat = math.radians(lat_deg)
    lon = math.radians(lon_deg)
    sin_lat, cos_lat = math.sin(lat), math.cos(lat)
    sin_lon, cos_lon = math.sin(lon), math.cos(lon)

    N = GRS80_A / math.sqrt(1.0 - GRS80_E2 * sin_lat**2)
    X = (N + h) * cos_lat * cos_lon
    Y = (N + h) * cos_lat * sin_lon
    Z = (N * (1.0 - GRS80_E2) + h) * sin_lat
    return X, Y, Z


def cartesian_to_geodetic(
    X: float, Y: float, Z: float
) -> tuple[float, float, float]:
    lon = math.atan2(Y, X)
    p = math.hypot(X, Y)
    lat = math.atan2(Z, p * (1.0 - GRS80_E2))

    for _ in range(10):
        sin_lat = math.sin(lat)
        N = GRS80_A / math.sqrt(1.0 - GRS80_E2 * sin_lat**2)
        h = p / math.cos(lat) - N
        lat_new = math.atan2(Z, p * (1.0 - GRS80_E2 * (N / (N + h))))
        if abs(lat_new - lat) < 1e-14:
            lat = lat_new
            break
        lat = lat_new

    sin_lat = math.sin(lat)
    N = GRS80_A / math.sqrt(1.0 - GRS80_E2 * sin_lat**2)
    h = p / math.cos(lat) - N
    return math.degrees(lat), math.degrees(lon), h


def deg_to_dms_str(deg_val: float, sec_decimals: int = 5) -> str:
    """Convierte grados decimales con signo a formato GMS (ej. -34° 52' 33.03156\")."""
    sign = "-" if deg_val < 0 else ""
    abs_val = abs(deg_val)

    d = int(abs_val)
    rem_min = (abs_val - d) * 60.0
    m = int(rem_min)
    s = round((rem_min - m) * 60.0, sec_decimals)

    if s >= 60.0:
        s = 0.0
        m += 1
    if m >= 60:
        m = 0
        d += 1

    return f"{sign}{d}° {m:02d}' {s:0{sec_decimals + 3}.{sec_decimals}f}\""


def velocity_south_american_plate(
    X: float, Y: float, Z: float
) -> tuple[float, float, float]:
    """Calcula la velocidad geocéntrica (Vx, Vy, Vz) en m/año para la Placa Sudamericana."""
    lat_p = math.radians(SOAM_POLE_LAT_DEG)
    lon_p = math.radians(SOAM_POLE_LON_DEG)
    omega = SOAM_OMEGA_DEG_MYR * DEG_MYR_TO_RAD_YR

    ox = omega * math.cos(lat_p) * math.cos(lon_p)
    oy = omega * math.cos(lat_p) * math.sin(lon_p)
    oz = omega * math.sin(lat_p)

    vx = oy * Z - oz * Y
    vy = oz * X - ox * Z
    vz = ox * Y - oy * X
    return vx, vy, vz


def xyz_vector_to_enu(
    lat_deg: float, lon_deg: float, dx: float, dy: float, dz: float
) -> tuple[float, float, float]:
    """Proyecta un vector geocéntrico (dx, dy, dz) al sistema topocéntrico local (E, N, U)."""
    lat = math.radians(lat_deg)
    lon = math.radians(lon_deg)
    sin_lat, cos_lat = math.sin(lat), math.cos(lat)
    sin_lon, cos_lon = math.sin(lon), math.cos(lon)

    de = -sin_lon * dx + cos_lon * dy
    dn = -sin_lat * cos_lon * dx - sin_lat * sin_lon * dy + cos_lat * dz
    du = cos_lat * cos_lon * dx + cos_lat * sin_lon * dy + sin_lat * dz
    return de, dn, du


def propagate_epoch(
    X: float,
    Y: float,
    Z: float,
    vx: float,
    vy: float,
    vz: float,
    epoch_from: float,
    epoch_to: float,
) -> tuple[float, float, float]:
    dt = epoch_to - epoch_from
    return (X + vx * dt, Y + vy * dt, Z + vz * dt)


def apply_helmert_14(
    X: float,
    Y: float,
    Z: float,
    epoch: float,
    params: Helmert14Params,
    inverse: bool = False,
) -> tuple[float, float, float]:
    dt = epoch - params.t0
    sign = -1.0 if inverse else 1.0

    tx = sign * (params.tx + params.dtx * dt) * MM_TO_M
    ty = sign * (params.ty + params.dty * dt) * MM_TO_M
    tz = sign * (params.tz + params.dtz * dt) * MM_TO_M
    d = sign * (params.d + params.dd * dt) * PPB_TO_UNIT
    rx = sign * (params.rx + params.drx * dt) * MAS_TO_RAD
    ry = sign * (params.ry + params.dry * dt) * MAS_TO_RAD
    rz = sign * (params.rz + params.drz * dt) * MAS_TO_RAD

    X_out = X + tx + d * X - rz * Y + ry * Z
    Y_out = Y + ty + rz * X + d * Y - rx * Z
    Z_out = Z + tz - ry * X + rx * Y + d * Z
    return X_out, Y_out, Z_out


def normalize_frame_name(raw_frame: str) -> str:
    """Normaliza el nombre del marco de referencia a 'ITRF94', 'ITRF2014' o 'ITRF2020'."""
    val = raw_frame.strip().upper().replace("-", "").replace("_", "").replace(" ", "")
    if val in ("ITRF94", "ITRF1994", "94", "1994"):
        return "ITRF94"
    if val in ("ITRF2014", "ITRF14", "2014", "14"):
        return "ITRF2014"
    if val in ("ITRF2020", "ITRF20", "2020", "20"):
        return "ITRF2020"
    raise ValueError(
        f"Marco de referencia no soportado: '{raw_frame}'. Use 'ITRF94', 'ITRF2014' o 'ITRF2020'."
    )


def parse_angle_to_deg(raw_val: str) -> tuple[float, bool]:
    """Convierte una cadena angular en grados decimales o GMS (DMS) a float en grados."""
    s = raw_val.strip()
    if not s:
        raise ValueError("Valor de coordenada vacío.")

    try:
        val = float(s)
        if math.isnan(val) or math.isinf(val):
            raise ValueError("Valor numérico no finito.")
        return val, False
    except ValueError:
        pass

    if not re.search(r"\d", s):
        raise ValueError(f"Sin dígitos numéricos: '{raw_val}'")

    alpha_words = re.findall(r"[A-Za-zÁÉÍÓÚÜÑáéíóúüñ]{2,}", s)
    if alpha_words:
        raise ValueError(f"Texto no angular: '{raw_val}'")

    hemi_sign = 1.0
    hemi_match = re.search(r"([NSEWO])\s*$", s, re.IGNORECASE) or re.match(
        r"^\s*([NSEWO])\b", s, re.IGNORECASE
    )
    if hemi_match:
        hemi = hemi_match.group(1).upper()
        if hemi in ("S", "W", "O"):
            hemi_sign = -1.0
        s = re.sub(r"[NSEWO]", " ", s, flags=re.IGNORECASE).strip()

    neg_sign = -1.0 if s.startswith("-") else 1.0
    s_clean = s.lstrip("+-").strip()

    partes = re.findall(r"\d+(?:\.\d+)?", s_clean)
    if not partes or len(partes) > 3:
        raise ValueError(f"Formato angular o numérico no reconocido: '{raw_val}'")

    deg = float(partes[0])
    minutes = float(partes[1]) if len(partes) >= 2 else 0.0
    seconds = float(partes[2]) if len(partes) == 3 else 0.0

    if minutes >= 60.0 or seconds >= 60.0:
        raise ValueError(
            f"Minutos o segundos fuera de rango (<60) en '{raw_val}'."
        )

    total_sign = -1.0 if (hemi_sign * neg_sign) < 0 else 1.0
    val_deg = total_sign * (deg + minutes / 60.0 + seconds / 3600.0)
    return val_deg, True


def is_comment_line(line: str, is_semicolon_delimited: bool = False) -> bool:
    """Detecta automáticamente líneas de comentarios, separadores visuales o metadatos."""
    s = line.strip()
    if not s:
        return True

    if s.startswith(("#", "//", "%", "!", "*", "--", "/*")):
        return True

    if not is_semicolon_delimited and s.startswith(";"):
        return True

    if re.fullmatch(r"[-=*_~#+./\\|:\s]{3,}", s):
        return True

    return False


def strip_inline_comment(line: str) -> tuple[str, str]:
    """Separa un comentario al final de la línea (# ... o // ...) respetando comillas."""
    in_quotes = False
    quote_char = ""
    i = 0
    n = len(line)
    while i < n:
        ch = line[i]
        if ch in ('"', "'"):
            if in_quotes and ch == quote_char:
                in_quotes = False
            elif not in_quotes and (i == 0 or line[i - 1] in (" ", "\t", ",", ";")):
                in_quotes = True
                quote_char = ch
        elif not in_quotes:
            if ch == "#" and (i == 0 or line[i - 1].isspace()):
                return line[:i].rstrip(), line[i + 1 :].strip()
            if ch == "/" and i + 1 < n and line[i + 1] == "/" and (i == 0 or line[i - 1].isspace()):
                return line[:i].rstrip(), line[i + 2 :].strip()
        i += 1
    return line.rstrip(), ""


def split_whitespace_line(line: str) -> list[str]:
    """Divide una línea delimitada por espacios/tabulaciones preservando valores GMS y textos entre comillas."""
    stripped = line.strip()
    if not stripped:
        return []

    if re.search(r"\s{2,}", stripped):
        parts = re.split(r"\s{2,}", stripped)
        expanded: list[str] = []
        for p in parts:
            subtokens = p.split()
            if (
                len(subtokens) >= 2
                and not any(sym in p for sym in ("°", "'", '"'))
                and all(re.fullmatch(r"[+-]?\d+(?:\.\d+)?", t) for t in subtokens)
            ):
                if (
                    len(subtokens) == 3
                    and re.fullmatch(r"[+-]?\d{1,3}", subtokens[0])
                    and re.fullmatch(r"\d{1,2}", subtokens[1])
                    and abs(float(subtokens[0])) <= 180
                    and float(subtokens[1]) < 60
                    and float(subtokens[2]) < 60
                ):
                    expanded.append(p)
                else:
                    expanded.extend(subtokens)
            else:
                expanded.append(p)
        return expanded

    raw_tokens = re.findall(r'"[^"]*"|\S+', stripped)
    merged: list[str] = []
    i = 0
    while i < len(raw_tokens):
        tok = raw_tokens[i].strip('"')

        if "°" in tok and not tok.endswith('"'):
            grupo = [tok]
            i += 1
            while i < len(raw_tokens):
                nxt = raw_tokens[i].strip('"')
                if "'" in nxt or '"' in nxt or nxt.upper() in ("N", "S", "E", "W", "O"):
                    grupo.append(nxt)
                    i += 1
                    if nxt.endswith('"') or nxt.upper() in ("N", "S", "E", "W", "O"):
                        break
                else:
                    break
            merged.append(" ".join(grupo))
            continue

        if (
            i + 2 < len(raw_tokens)
            and re.fullmatch(r"[+-]?\d{1,3}", tok)
            and re.fullmatch(r"\d{1,2}", raw_tokens[i + 1])
            and re.fullmatch(r"\d{1,2}(?:\.\d+)?", raw_tokens[i + 2])
            and abs(int(tok)) <= 180
            and int(raw_tokens[i + 1]) < 60
            and float(raw_tokens[i + 2]) < 60.0
        ):
            grupo = [tok, raw_tokens[i + 1], raw_tokens[i + 2]]
            i += 3
            if i < len(raw_tokens) and raw_tokens[i].upper() in ("N", "S", "E", "W", "O"):
                grupo.append(raw_tokens[i])
                i += 1
            merged.append(" ".join(grupo))
            continue

        merged.append(tok)
        i += 1

    return merged


def count_valid_coord_tokens(cells: list[str]) -> int:
    """Cuenta cuántas celdas de una fila pueden interpretarse como coordenadas válidas."""
    count = 0
    for c in cells:
        try:
            parse_angle_to_deg(c)
            count += 1
        except ValueError:
            pass
    return count


def is_header_or_non_data_row(cells: list[str]) -> bool:
    """Determina si una fila es cabecera o línea descriptiva sin coordenadas (requiere >= 3 coordenadas)."""
    cleaned = [c.strip().lower() for c in cells if c.strip()]
    if not cleaned:
        return True

    valid_nums = count_valid_coord_tokens(cells)
    if valid_nums < 3:
        return True

    if any(c in KNOWN_HEADERS for c in cleaned) and valid_nums < 3:
        return True

    return False


def read_station_rows(
    input_file: str | Path,
) -> tuple[str, list[tuple[int, list[str], str]]]:
    """
    Lee el archivo detectando automáticamente delimitadores, filtrando comentarios/encabezados
    y devolviendo tuplas (numero_linea, lista_celdas, comentario_inline).
    """
    ruta = Path(input_file)
    ext = ruta.suffix.lower()

    with open(ruta, mode="r", encoding="utf-8-sig", newline="") as f_in:
        raw_lines = f_in.readlines()

    candidate_lines = [ln for ln in raw_lines if not is_comment_line(ln, is_semicolon_delimited=False)]
    sample_text = "".join(candidate_lines[:25])

    has_comma = "," in sample_text
    has_semicolon = ";" in sample_text
    has_tab = "\t" in sample_text
    has_explicit_delim = has_comma or has_semicolon or has_tab

    if ext == ".csv":
        detected_file_format = "CSV"
    elif ext == ".txt":
        detected_file_format = "TXT"
    else:
        detected_file_format = "CSV (delimitado)" if has_explicit_delim else "TXT (espacios)"

    dialect = None
    if has_explicit_delim:
        try:
            dialect = csv.Sniffer().sniff(sample_text, delimiters=",;\t")
            dialect.skipinitialspace = True
        except csv.Error:
            dialect = csv.excel
            if has_semicolon and not has_comma:
                dialect.delimiter = ";"
            elif has_tab and not has_comma:
                dialect.delimiter = "\t"

    is_semi = bool(dialect and getattr(dialect, "delimiter", "") == ";")

    parsed_rows: list[tuple[int, list[str], str]] = []
    for line_num, raw_ln in enumerate(raw_lines, start=1):
        if is_comment_line(raw_ln, is_semicolon_delimited=is_semi):
            continue

        clean_ln, inline_comment = strip_inline_comment(raw_ln)
        if not clean_ln.strip() or is_comment_line(clean_ln, is_semicolon_delimited=is_semi):
            continue

        if has_explicit_delim and dialect is not None:
            cells = [c.strip() for c in next(csv.reader([clean_ln], dialect=dialect))]
        else:
            cells = split_whitespace_line(clean_ln)

        if is_header_or_non_data_row(cells):
            continue

        parsed_rows.append((line_num, cells, inline_comment))

    return detected_file_format, parsed_rows


def _classify_triplet(
    raw_c1: str, raw_c2: str, raw_c3: str
) -> tuple[str, tuple[float, float, float]] | None:
    """Evalúa si 3 celdas contiguas forman una terna válida (Geodésica DD/GMS o Cartesiana XYZ)."""
    try:
        c1, ang1 = parse_angle_to_deg(raw_c1)
        c2, ang2 = parse_angle_to_deg(raw_c2)
        c3, ang3 = parse_angle_to_deg(raw_c3)
        if ang3:
            return None
    except ValueError:
        return None

    if ang1 or ang2:
        if abs(c1) <= 90.0 and abs(c2) <= 360.0 and -12_000.0 <= c3 <= 100_000.0:
            return "geodetic_gms", (c1, c2, c3)
        return None

    radio_3d = math.sqrt(c1**2 + c2**2 + c3**2)
    if (
        abs(c1) <= 90.0
        and abs(c2) <= 360.0
        and -12_000.0 <= c3 <= 100_000.0
        and radio_3d < 100_000.0
    ):
        return "geodetic_dd", (c1, c2, c3)

    if 5_500_000.0 <= radio_3d <= 7_000_000.0:
        return "cartesian_xyz", (c1, c2, c3)

    return None


def extract_and_detect_coords(
    cells: list[str], inline_comment: str, seq_idx: int
) -> tuple[str, str, tuple[str, str, str], tuple[float, float, float], str]:
    """
    Detecta automáticamente la terna de coordenadas dentro de las celdas de la fila,
    extrae el ID de la estación y consolida el comentario/descripción final.
    """
    n = len(cells)
    best_match = None

    search_order = list(range(1, n - 2)) + ([0] if n >= 3 else [])
    for idx in search_order:
        res = _classify_triplet(cells[idx], cells[idx + 1], cells[idx + 2])
        if res is not None:
            best_match = (idx, res[0], res[1])
            break

    if best_match is None:
        raise ValueError(
            f"No se detectó una terna válida de coordenadas (XYZ o Lat/Lon/h) en: {cells}"
        )

    start_idx, detected_type, coords = best_match
    raw_tuple = (cells[start_idx], cells[start_idx + 1], cells[start_idx + 2])

    before_cells = [c.strip() for c in cells[:start_idx] if c.strip()]
    after_cells = [c.strip() for c in cells[start_idx + 3 :] if c.strip()]

    if before_cells:
        punto_id = before_cells[0]
        extra_before = before_cells[1:]
    else:
        punto_id = f"PTO_{seq_idx}"
        extra_before = []

    desc_parts = extra_before + after_cells
    if inline_comment.strip():
        desc_parts.append(inline_comment.strip())

    descripcion = " | ".join(desc_parts)
    return punto_id, detected_type, raw_tuple, coords, descripcion


def transform_point_soam(
    coords: tuple[float, float, float],
    epoch_from: float,
    epoch_to: float,
    coord_type: str,
    input_frame: str = "ITRF94",
    target_frame: str = "ITRF2020",
) -> dict:
    """Transforma y propaga un punto entre ITRF94, ITRF2014 e ITRF2020 (Placa SOAM)."""
    frame_in = normalize_frame_name(input_frame)
    frame_out = normalize_frame_name(target_frame)

    if coord_type.startswith("geodetic"):
        X_in_t1, Y_in_t1, Z_in_t1 = geodetic_to_cartesian(*coords)
        lat_1, lon_1, h_1 = coords
    elif coord_type.startswith("cartesian"):
        X_in_t1, Y_in_t1, Z_in_t1 = coords
        lat_1, lon_1, h_1 = cartesian_to_geodetic(X_in_t1, Y_in_t1, Z_in_t1)
    else:
        raise ValueError("coord_type debe ser geodésico o cartesiano")

    vx, vy, vz = velocity_south_american_plate(X_in_t1, Y_in_t1, Z_in_t1)
    ve, vn, vu = xyz_vector_to_enu(lat_1, lon_1, vx, vy, vz)

    # 1. Propagación temporal en el marco de entrada (epoch_from -> epoch_to)
    X_in_t2, Y_in_t2, Z_in_t2 = propagate_epoch(
        X_in_t1, Y_in_t1, Z_in_t1, vx, vy, vz, epoch_from, epoch_to
    )

    # 2. Evaluación simultánea en ITRF94, ITRF2014 e ITRF2020 en epoch_to
    if frame_in == "ITRF94":
        X_94, Y_94, Z_94 = X_in_t2, Y_in_t2, Z_in_t2
        X_14, Y_14, Z_14 = apply_helmert_14(
            X_94, Y_94, Z_94, epoch_to, PARAMS_ITRF2014_TO_ITRF94, inverse=True
        )
        X_20, Y_20, Z_20 = apply_helmert_14(
            X_14, Y_14, Z_14, epoch_to, PARAMS_ITRF2020_TO_ITRF2014, inverse=True
        )
    elif frame_in == "ITRF2014":
        X_14, Y_14, Z_14 = X_in_t2, Y_in_t2, Z_in_t2
        X_94, Y_94, Z_94 = apply_helmert_14(
            X_14, Y_14, Z_14, epoch_to, PARAMS_ITRF2014_TO_ITRF94, inverse=False
        )
        X_20, Y_20, Z_20 = apply_helmert_14(
            X_14, Y_14, Z_14, epoch_to, PARAMS_ITRF2020_TO_ITRF2014, inverse=True
        )
    else:  # frame_in == "ITRF2020"
        X_20, Y_20, Z_20 = X_in_t2, Y_in_t2, Z_in_t2
        X_14, Y_14, Z_14 = apply_helmert_14(
            X_20, Y_20, Z_20, epoch_to, PARAMS_ITRF2020_TO_ITRF2014, inverse=False
        )
        X_94, Y_94, Z_94 = apply_helmert_14(
            X_14, Y_14, Z_14, epoch_to, PARAMS_ITRF2014_TO_ITRF94, inverse=False
        )

    frames_map = {
        "ITRF94": (X_94, Y_94, Z_94),
        "ITRF2014": (X_14, Y_14, Z_14),
        "ITRF2020": (X_20, Y_20, Z_20),
    }
    X_tgt, Y_tgt, Z_tgt = frames_map[frame_out]

    # 3. Diferencia total entre posición original (frame_in, t1) y marco destino (frame_out, t2)
    dx_total = X_tgt - X_in_t1
    dy_total = Y_tgt - Y_in_t1
    dz_total = Z_tgt - Z_in_t1

    de_total, dn_total, du_total = xyz_vector_to_enu(
        lat_1, lon_1, dx_total, dy_total, dz_total
    )
    d3d_total = math.sqrt(dn_total**2 + de_total**2 + du_total**2)

    return {
        "input_frame": frame_in,
        "target_frame": frame_out,
        "velocity_xyz_m_yr": (vx, vy, vz),
        "velocity_enu_mm_yr": (ve * 1000.0, vn * 1000.0, vu * 1000.0),
        "shift_enu_m": (dn_total, de_total, du_total, d3d_total),
        "ORIGINAL": {
            "cartesian": (X_in_t1, Y_in_t1, Z_in_t1),
            "geodetic": (lat_1, lon_1, h_1),
        },
        "TARGET": {
            "cartesian": (X_tgt, Y_tgt, Z_tgt),
            "geodetic": cartesian_to_geodetic(X_tgt, Y_tgt, Z_tgt),
        },
        "ITRF94": {
            "cartesian": (X_94, Y_94, Z_94),
            "geodetic": cartesian_to_geodetic(X_94, Y_94, Z_94),
        },
        "ITRF2014": {
            "cartesian": (X_14, Y_14, Z_14),
            "geodetic": cartesian_to_geodetic(X_14, Y_14, Z_14),
        },
        "ITRF2020": {
            "cartesian": (X_20, Y_20, Z_20),
            "geodetic": cartesian_to_geodetic(X_20, Y_20, Z_20),
        },
    }


def export_to_coords_only_txt(
    records: list[dict],
    output_coords_txt: Path,
    input_file_name: str,
    input_frame: str,
    target_frame: str,
    epoch_from: float,
    epoch_to: float,
    epoch_from_str: str,
    epoch_to_str: str,
) -> None:
    """
    Exporta un archivo de texto plano (.txt) únicamente con las coordenadas transformadas
    (marco y época destino) organizadas en tres bloques independientes:
      - Bloque 1: Coordenadas Cartesianas Geocéntricas (X, Y, Z) [m]
      - Bloque 2: Coordenadas Geodésicas en Grados Decimales (Lat, Lon, h)
      - Bloque 3: Coordenadas Geodésicas en GGMMSS / GMS (Lat_GMS, Lon_GMS, h)
    Reservando exactamente 25 caracteres para la identificación de cada estación.
    """
    sep_line = "=" * 104
    dash_line = "-" * 104
    lines = [
        sep_line,
        "COORDENADAS TRANSFORMADAS (PLACA SUDAMERICANA - SOAM / ELIPSOIDE GRS80)",
        sep_line,
        f"Archivo de entrada   : {input_file_name}",
        f"Transformación       : {input_frame} ({epoch_from_str} / t1={epoch_from:.4f})  --->  {target_frame} ({epoch_to_str} / t2={epoch_to:.4f})",
        f"Marco / Época Destino: {target_frame} ({epoch_to_str} / t2={epoch_to:.4f})",
        f"Total estaciones     : {len(records)}",
        sep_line,
        "",
        "BLOQUE 1: COORDENADAS CARTESIANAS GEOCÉNTRICAS DESTINO (X, Y, Z) [metros]",
        dash_line,
        f"{'ESTACION':<25}{'X_DEST (m)':>18}{'Y_DEST (m)':>18}{'Z_DEST (m)':>18}",
        dash_line,
    ]

    for rec in records:
        sid_25 = str(rec["id"])[:25]
        lines.append(
            f"{sid_25:<25}{rec['TARGET_X']:18.4f}{rec['TARGET_Y']:18.4f}{rec['TARGET_Z']:18.4f}"
        )

    lines.extend([
        dash_line,
        "",
        "BLOQUE 2: COORDENADAS GEODÉSICAS DESTINO — GRADOS DECIMALES (Latitud, Longitud, h)",
        dash_line,
        f"{'ESTACION':<25}{'LAT_DEST (deg)':>18}{'LON_DEST (deg)':>18}{'h_ELIP_DEST (m)':>18}",
        dash_line,
    ])

    for rec in records:
        sid_25 = str(rec["id"])[:25]
        lines.append(
            f"{sid_25:<25}{rec['TARGET_lat']:18.9f}{rec['TARGET_lon']:18.9f}{rec['TARGET_h']:18.4f}"
        )

    lines.extend([
        dash_line,
        "",
        "BLOQUE 3: COORDENADAS GEODÉSICAS DESTINO — GGMMSS (Latitud, Longitud, h)",
        dash_line,
        f"{'ESTACION':<25}{'LATITUD_DEST (GGMMSS)':>23}{'LONGITUD_DEST (GGMMSS)':>24}{'h_ELIP_DEST (m)':>18}",
        dash_line,
    ])

    for rec in records:
        sid_25 = str(rec["id"])[:25]
        lines.append(
            f"{sid_25:<25}{rec['TARGET_lat_dms']:>23}{rec['TARGET_lon_dms']:>24}{rec['TARGET_h']:18.4f}"
        )

    lines.extend([
        dash_line,
        "",
    ])

    output_coords_txt.write_text("\n".join(lines), encoding="utf-8")


def export_to_txt(
    records: list[dict],
    output_txt: Path,
    input_file_name: str,
    file_format: str,
    input_frame: str,
    target_frame: str,
    epoch_from: float,
    epoch_to: float,
    epoch_from_str: str,
    epoch_to_str: str,
) -> None:
    """Exporta un archivo de texto plano (.txt) formateado en columnas alineadas con coordenadas y descripción."""
    sep_line = "=" * 191
    dash_line = "-" * 191
    lines = [
        sep_line,
        "REPORTE DE TRANSFORMACIÓN GEODÉSICA Y PROPAGACIÓN TEMPORAL (PLACA SUDAMERICANA - SOAM)",
        sep_line,
        f"Archivo de entrada   : {input_file_name} (Formato detectado: {file_format})",
        f"Elipsoide referencia : GRS80 (a = {GRS80_A:.1f} m, 1/f = 298.257222101)",
        f"Polo de Euler SOAM   : Lat = {SOAM_POLE_LAT_DEG}°, Lon = {SOAM_POLE_LON_DEG}°, Omega = {SOAM_OMEGA_DEG_MYR} °/Ma (Altamimi et al., 2017)",
        f"Transformación       : {input_frame} ({epoch_from_str} / t1={epoch_from:.4f})  --->  {target_frame} ({epoch_to_str} / t2={epoch_to:.4f}) | Δt = {epoch_to - epoch_from:.4f} años",
        f"Estaciones procesadas: {len(records)}",
        sep_line,
        "",
        "1. TABLA RESUMEN: COORDENADAS ORIGINALES Y TRANSFORMADAS (CARTESIANAS Y GEODÉSICAS)",
        dash_line,
        f"{'ID_ESTACION':<25} {'TIPO_ENT':<13} {'MARCO':<14} {'X (m)':>13} {'Y (m)':>13} {'Z (m)':>13} {'LATITUD (deg)':>14} {'LONGITUD (deg)':>14} {'h (m)':>9}  {'DESCRIPCION'}",
        dash_line,
    ]

    for rec in records:
        sid_25 = str(rec["id"])[:25]
        desc_txt = rec.get("descripcion", "")
        lines.append(
            f"{sid_25:<25} {rec['detected_input_type']:<13} {rec['input_frame'] + ' (ORIG)':<14} "
            f"{rec['ORIG_X']:13.4f} {rec['ORIG_Y']:13.4f} {rec['ORIG_Z']:13.4f} "
            f"{rec['ORIG_lat']:14.9f} {rec['ORIG_lon']:14.9f} {rec['ORIG_h']:9.4f}  {desc_txt}"
        )
        lines.append(
            f"{'':<25} {'':<13} {rec['target_frame'] + ' (DEST)':<14} "
            f"{rec['TARGET_X']:13.4f} {rec['TARGET_Y']:13.4f} {rec['TARGET_Z']:13.4f} "
            f"{rec['TARGET_lat']:14.9f} {rec['TARGET_lon']:14.9f} {rec['TARGET_h']:9.4f}"
        )
        lines.append(dash_line)

    lines.extend([
        "",
        "2. COORDENADAS GEOGRÁFICAS EN FORMATO SEXAGESIMAL (GMS) Y DESPLAZAMIENTOS TOPOCÉNTRICOS (ENU)",
        dash_line,
        f"{'ID_ESTACION':<25} {'LATITUD_ORIG (GMS)':<20} {'LONGITUD_ORIG (GMS)':<21} {'LATITUD_DEST (GMS)':<20} {'LONGITUD_DEST (GMS)':<21} {'dN (m)':>8} {'dE (m)':>8} {'dU (m)':>8} {'d3D (m)':>8}",
        dash_line,
    ])

    for rec in records:
        sid_25 = str(rec["id"])[:25]
        lines.append(
            f"{sid_25:<25} {rec['ORIG_lat_dms']:<20} {rec['ORIG_lon_dms']:<21} "
            f"{rec['TARGET_lat_dms']:<20} {rec['TARGET_lon_dms']:<21} "
            f"{rec['dN_m']:8.4f} {rec['dE_m']:8.4f} {rec['dU_m']:8.4f} {rec['d3D_m']:8.4f}"
        )

    lines.extend([
        dash_line,
        "",
        f"3. EQUIVALENCIA COMPLETA EN LOS TRES MARCOS DE REFERENCIA EN LA ÉPOCA DESTINO ({epoch_to_str} / t2 = {epoch_to:.4f})",
        dash_line,
        f"{'ID_ESTACION':<25} {'MARCO (EPOCA)':<22} {'X (m)':>13} {'Y (m)':>13} {'Z (m)':>13} {'LATITUD (deg)':>14} {'LONGITUD (deg)':>14} {'LATITUD (GMS)':<20} {'LONGITUD (GMS)':<21} {'h (m)':>9}  {'DESCRIPCION'}",
        dash_line,
    ])

    for rec in records:
        sid_25 = str(rec["id"])[:25]
        desc_txt = rec.get("descripcion", "")
        orig_label = f"{rec['input_frame']} ({epoch_from_str})"
        lines.append(
            f"{sid_25:<25} {orig_label:<22} "
            f"{rec['ORIG_X']:13.4f} {rec['ORIG_Y']:13.4f} {rec['ORIG_Z']:13.4f} "
            f"{rec['ORIG_lat']:14.9f} {rec['ORIG_lon']:14.9f} "
            f"{rec['ORIG_lat_dms']:<20} {rec['ORIG_lon_dms']:<21} "
            f"{rec['ORIG_h']:9.4f}  {desc_txt}"
        )
        for fr_key in ("ITRF94", "ITRF2014", "ITRF2020"):
            dst_label = f"{fr_key} ({epoch_to_str})"
            lines.append(
                f"{'':<25} {dst_label:<22} "
                f"{rec[f'{fr_key}_X']:13.4f} {rec[f'{fr_key}_Y']:13.4f} {rec[f'{fr_key}_Z']:13.4f} "
                f"{rec[f'{fr_key}_lat']:14.9f} {rec[f'{fr_key}_lon']:14.9f} "
                f"{rec[f'{fr_key}_lat_dms']:<20} {rec[f'{fr_key}_lon_dms']:<21} "
                f"{rec[f'{fr_key}_h']:9.4f}"
            )
        lines.append(dash_line)

    output_txt.write_text("\n".join(lines) + "\n", encoding="utf-8")


def export_to_geojson(records: list[dict], output_geojson: Path, target_frame: str) -> None:
    """Exporta los puntos transformados a un archivo GeoJSON (incluyendo coordenadas originales, transformadas y descripción)."""
    features = []
    for rec in records:
        features.append({
            "type": "Feature",
            "geometry": {
                "type": "Point",
                "coordinates": [
                    round(rec["TARGET_lon"], 10),
                    round(rec["TARGET_lat"], 10),
                    round(rec["TARGET_h"], 4),
                ],
            },
            "properties": {
                "id": rec["id"],
                "descripcion": rec.get("descripcion", ""),
                "file_format": rec["file_format"],
                "detected_input_type": rec["detected_input_type"],
                "input_frame": rec["input_frame"],
                "target_frame": rec["target_frame"],
                "epoch_from_date": rec["epoch_from_str"],
                "epoch_to_date": rec["epoch_to_str"],
                "epoch_from": round(rec["epoch_from"], 6),
                "epoch_to": round(rec["epoch_to"], 6),
                "delta_t": round(rec["epoch_to"] - rec["epoch_from"], 6),
                "orig_raw_c1": rec["orig_raw_c1"],
                "orig_raw_c2": rec["orig_raw_c2"],
                "orig_raw_c3": rec["orig_raw_c3"],
                "ORIG_X_m": round(rec["ORIG_X"], 4),
                "ORIG_Y_m": round(rec["ORIG_Y"], 4),
                "ORIG_Z_m": round(rec["ORIG_Z"], 4),
                "ORIG_lat_deg": round(rec["ORIG_lat"], 9),
                "ORIG_lon_deg": round(rec["ORIG_lon"], 9),
                "ORIG_lat_dms": rec["ORIG_lat_dms"],
                "ORIG_lon_dms": rec["ORIG_lon_dms"],
                "ORIG_h_m": round(rec["ORIG_h"], 4),
                "ve_mm_yr": round(rec["ve_mm_yr"], 2),
                "vn_mm_yr": round(rec["vn_mm_yr"], 2),
                "vu_mm_yr": round(rec["vu_mm_yr"], 2),
                "dN_m": round(rec["dN_m"], 4),
                "dE_m": round(rec["dE_m"], 4),
                "dU_m": round(rec["dU_m"], 4),
                "d3D_m": round(rec["d3D_m"], 4),
                "TARGET_X_m": round(rec["TARGET_X"], 4),
                "TARGET_Y_m": round(rec["TARGET_Y"], 4),
                "TARGET_Z_m": round(rec["TARGET_Z"], 4),
                "TARGET_lat_deg": round(rec["TARGET_lat"], 9),
                "TARGET_lon_deg": round(rec["TARGET_lon"], 9),
                "TARGET_lat_dms": rec["TARGET_lat_dms"],
                "TARGET_lon_dms": rec["TARGET_lon_dms"],
                "TARGET_h_m": round(rec["TARGET_h"], 4),
                "ITRF94_X_m": round(rec["ITRF94_X"], 4),
                "ITRF94_Y_m": round(rec["ITRF94_Y"], 4),
                "ITRF94_Z_m": round(rec["ITRF94_Z"], 4),
                "ITRF94_lat_deg": round(rec["ITRF94_lat"], 9),
                "ITRF94_lon_deg": round(rec["ITRF94_lon"], 9),
                "ITRF94_lat_dms": rec["ITRF94_lat_dms"],
                "ITRF94_lon_dms": rec["ITRF94_lon_dms"],
                "ITRF94_h_m": round(rec["ITRF94_h"], 4),
                "ITRF2014_X_m": round(rec["ITRF2014_X"], 4),
                "ITRF2014_Y_m": round(rec["ITRF2014_Y"], 4),
                "ITRF2014_Z_m": round(rec["ITRF2014_Z"], 4),
                "ITRF2014_lat_deg": round(rec["ITRF2014_lat"], 9),
                "ITRF2014_lon_deg": round(rec["ITRF2014_lon"], 9),
                "ITRF2014_lat_dms": rec["ITRF2014_lat_dms"],
                "ITRF2014_lon_dms": rec["ITRF2014_lon_dms"],
                "ITRF2014_h_m": round(rec["ITRF2014_h"], 4),
                "ITRF2020_X_m": round(rec["ITRF2020_X"], 4),
                "ITRF2020_Y_m": round(rec["ITRF2020_Y"], 4),
                "ITRF2020_Z_m": round(rec["ITRF2020_Z"], 4),
                "ITRF2020_lat_deg": round(rec["ITRF2020_lat"], 9),
                "ITRF2020_lon_deg": round(rec["ITRF2020_lon"], 9),
                "ITRF2020_lat_dms": rec["ITRF2020_lat_dms"],
                "ITRF2020_lon_dms": rec["ITRF2020_lon_dms"],
                "ITRF2020_h_m": round(rec["ITRF2020_h"], 4),
            },
        })

    geojson_obj = {
        "type": "FeatureCollection",
        "name": f"{output_geojson.stem}_{target_frame}",
        "features": features,
    }
    output_geojson.write_text(
        json.dumps(geojson_obj, ensure_ascii=False, indent=2), encoding="utf-8"
    )


def export_to_kml(records: list[dict], output_kml: Path) -> None:
    """Exporta los puntos transformados a un archivo KML para Google Earth."""
    placemarks = []
    for rec in records:
        safe_id = html.escape(str(rec["id"]))
        safe_desc = html.escape(str(rec.get("descripcion", "")))
        tgt_frame = html.escape(rec["target_frame"])
        in_frame = html.escape(rec["input_frame"])
        desc_row = (
            f"<tr><td><b>Descripción</b></td><td>{safe_desc}</td></tr>"
            if safe_desc
            else ""
        )
        tabla_html = f"""<![CDATA[
<table border="1" cellpadding="4" cellspacing="0" style="border-collapse:collapse;font-family:Arial,sans-serif;font-size:12px;">
  <tr style="background:#1b4f72;color:#ffffff;"><th colspan="2">Estación: {safe_id}</th></tr>
  {desc_row}
  <tr><td><b>Entrada Detectada</b></td><td>{html.escape(rec["file_format"])} | {html.escape(rec["detected_input_type"])}</td></tr>
  <tr><td><b>Origen → Destino</b></td><td>{in_frame} ({html.escape(rec["epoch_from_str"])} / t₁={rec["epoch_from"]:.4f}) → <b>{tgt_frame}</b> ({html.escape(rec["epoch_to_str"])} / t₂={rec["epoch_to"]:.4f})</td></tr>
  <tr style="background:#f2f4f4;"><th colspan="2">Coordenadas Originales ({in_frame}, {html.escape(rec["epoch_from_str"])})</th></tr>
  <tr><td><b>Valores Leídos</b></td><td>{html.escape(rec["orig_raw_c1"])} | {html.escape(rec["orig_raw_c2"])} | {html.escape(rec["orig_raw_c3"])}</td></tr>
  <tr><td><b>Geodésicas Orig.</b></td><td>{rec["ORIG_lat"]:.9f}°, {rec["ORIG_lon"]:.9f}°, h={rec["ORIG_h"]:.4f} m</td></tr>
  <tr><td><b>Cartesianas Orig.</b></td><td>{rec["ORIG_X"]:.4f}, {rec["ORIG_Y"]:.4f}, {rec["ORIG_Z"]:.4f} m</td></tr>
  <tr style="background:#d4e6f1;"><th colspan="2">Resultado Transformado: {tgt_frame} ({html.escape(rec["epoch_to_str"])})</th></tr>
  <tr><td><b>Latitud</b></td><td>{rec["TARGET_lat"]:.9f}° ({html.escape(rec["TARGET_lat_dms"])})</td></tr>
  <tr><td><b>Longitud</b></td><td>{rec["TARGET_lon"]:.9f}° ({html.escape(rec["TARGET_lon_dms"])})</td></tr>
  <tr><td><b>Altura Elip. (h)</b></td><td>{rec["TARGET_h"]:.4f} m</td></tr>
  <tr><td><b>XYZ Geocéntrico</b></td><td>{rec["TARGET_X"]:.4f}, {rec["TARGET_Y"]:.4f}, {rec["TARGET_Z"]:.4f} m</td></tr>
  <tr style="background:#ebf5fb;"><th colspan="2">Cinemática SOAM y Desplazamiento</th></tr>
  <tr><td><b>Velocidad ENU</b></td><td>E: {rec["ve_mm_yr"]:.2f} | N: {rec["vn_mm_yr"]:.2f} | U: {rec["vu_mm_yr"]:.2f} mm/año</td></tr>
  <tr><td><b>Desplazamiento Total</b></td><td>dN: {rec["dN_m"]:.4f} | dE: {rec["dE_m"]:.4f} | dU: {rec["dU_m"]:.4f} m (3D: {rec["d3D_m"]:.4f} m)</td></tr>
</table>
]]>"""

        placemark = f"""    <Placemark>
      <name>{safe_id}</name>
      <styleUrl>#stationStyle</styleUrl>
      <description>{tabla_html}</description>
      <Point>
        <altitudeMode>clampToGround</altitudeMode>
        <coordinates>{rec["TARGET_lon"]:.10f},{rec["TARGET_lat"]:.10f},{rec["TARGET_h"]:.4f}</coordinates>
      </Point>
    </Placemark>"""
        placemarks.append(placemark)

    kml_content = f"""<?xml version="1.0" encoding="UTF-8"?>
<kml xmlns="http://www.opengis.net/kml/2.2">
  <Document>
    <name>{html.escape(output_kml.stem)}</name>
    <Style id="stationStyle">
      <IconStyle>
        <color>ff0055ff</color>
        <scale>1.1</scale>
        <Icon>
          <href>http://maps.google.com/mapfiles/kml/shapes/placemark_circle.png</href>
        </Icon>
      </IconStyle>
      <LabelStyle>
        <scale>0.85</scale>
      </LabelStyle>
    </Style>
{chr(10).join(placemarks)}
  </Document>
</kml>
"""
    output_kml.write_text(kml_content, encoding="utf-8")


def process_station_file(
    input_file: str | Path,
    output_csv: str | Path,
    input_frame: str = "ITRF94",
    target_frame: str = "ITRF2020",
    epoch_from: str | float = "26.05.1995",
    epoch_to: str | float = DEFAULT_TARGET_EPOCH_DATE,
    log_callback=None,
) -> tuple[int, str, Path, Path, Path, Path]:
    """Lee un archivo CSV o TXT, detecta comentarios/coordenadas, agrega 'descripcion' al final y exporta."""
    fieldnames_out = [
        "id",
        "file_format",
        "detected_input_type",
        "input_frame",
        "target_frame",
        "epoch_from_date",
        "epoch_to_date",
        "epoch_from",
        "epoch_to",
        "delta_t",
        "orig_raw_c1",
        "orig_raw_c2",
        "orig_raw_c3",
        "ORIG_X_m",
        "ORIG_Y_m",
        "ORIG_Z_m",
        "ORIG_lat_deg",
        "ORIG_lon_deg",
        "ORIG_lat_dms",
        "ORIG_lon_dms",
        "ORIG_h_m",
        "vx_m_yr",
        "vy_m_yr",
        "vz_m_yr",
        "ve_mm_yr",
        "vn_mm_yr",
        "vu_mm_yr",
        "dN_m",
        "dE_m",
        "dU_m",
        "d3D_m",
        "TARGET_X_m",
        "TARGET_Y_m",
        "TARGET_Z_m",
        "TARGET_lat_deg",
        "TARGET_lon_deg",
        "TARGET_lat_dms",
        "TARGET_lon_dms",
        "TARGET_h_m",
        "ITRF94_X_m",
        "ITRF94_Y_m",
        "ITRF94_Z_m",
        "ITRF94_lat_deg",
        "ITRF94_lon_deg",
        "ITRF94_lat_dms",
        "ITRF94_lon_dms",
        "ITRF94_h_m",
        "ITRF2014_X_m",
        "ITRF2014_Y_m",
        "ITRF2014_Z_m",
        "ITRF2014_lat_deg",
        "ITRF2014_lon_deg",
        "ITRF2014_lat_dms",
        "ITRF2014_lon_dms",
        "ITRF2014_h_m",
        "ITRF2020_X_m",
        "ITRF2020_Y_m",
        "ITRF2020_Z_m",
        "ITRF2020_lat_deg",
        "ITRF2020_lon_deg",
        "ITRF2020_lat_dms",
        "ITRF2020_lon_dms",
        "ITRF2020_h_m",
        "descripcion",
    ]

    norm_in = normalize_frame_name(input_frame)
    norm_target = normalize_frame_name(target_frame)
    ep_from_dec, ep_from_str = parse_epoch_input(epoch_from)
    ep_to_dec, ep_to_str = parse_epoch_input(epoch_to)

    input_path = Path(input_file)
    output_csv_path = Path(output_csv)
    output_txt_path = output_csv_path.with_suffix(".txt")
    output_coords_txt_path = output_csv_path.with_name(f"{output_csv_path.stem}_coordenadas.txt")
    output_geojson_path = output_csv_path.with_suffix(".geojson")
    output_kml_path = output_csv_path.with_suffix(".kml")

    file_format, filas = read_station_rows(input_path)
    registros_gis: list[dict] = []

    with open(output_csv_path, mode="w", encoding="utf-8-sig", newline="") as f_out:
        writer = csv.DictWriter(f_out, fieldnames=fieldnames_out)
        writer.writeheader()

        for seq_idx, (row_num, cells, inline_comment) in enumerate(filas, start=1):
            try:
                if not any(c.strip() for c in cells):
                    continue

                (
                    punto_id,
                    detected_type,
                    raw_tuple,
                    coords,
                    descripcion,
                ) = extract_and_detect_coords(cells, inline_comment, seq_idx)

                res = transform_point_soam(
                    coords=coords,
                    epoch_from=ep_from_dec,
                    epoch_to=ep_to_dec,
                    coord_type=detected_type,
                    input_frame=norm_in,
                    target_frame=norm_target,
                )

                vx, vy, vz = res["velocity_xyz_m_yr"]
                ve, vn, vu = res["velocity_enu_mm_yr"]
                dn_m, de_m, du_m, d3d_m = res["shift_enu_m"]

                X_orig, Y_orig, Z_orig = res["ORIGINAL"]["cartesian"]
                lat_orig, lon_orig, h_orig = res["ORIGINAL"]["geodetic"]

                X_tgt, Y_tgt, Z_tgt = res["TARGET"]["cartesian"]
                lat_tgt, lon_tgt, h_tgt = res["TARGET"]["geodetic"]

                X_94, Y_94, Z_94 = res["ITRF94"]["cartesian"]
                lat_94, lon_94, h_94 = res["ITRF94"]["geodetic"]

                X_14, Y_14, Z_14 = res["ITRF2014"]["cartesian"]
                lat_14, lon_14, h_14 = res["ITRF2014"]["geodetic"]

                X_20, Y_20, Z_20 = res["ITRF2020"]["cartesian"]
                lat_20, lon_20, h_20 = res["ITRF2020"]["geodetic"]

                lat_orig_dms = deg_to_dms_str(lat_orig)
                lon_orig_dms = deg_to_dms_str(lon_orig)
                lat_tgt_dms = deg_to_dms_str(lat_tgt)
                lon_tgt_dms = deg_to_dms_str(lon_tgt)
                lat_94_dms = deg_to_dms_str(lat_94)
                lon_94_dms = deg_to_dms_str(lon_94)
                lat_14_dms = deg_to_dms_str(lat_14)
                lon_14_dms = deg_to_dms_str(lon_14)
                lat_20_dms = deg_to_dms_str(lat_20)
                lon_20_dms = deg_to_dms_str(lon_20)

                writer.writerow({
                    "id": punto_id,
                    "file_format": file_format,
                    "detected_input_type": detected_type,
                    "input_frame": res["input_frame"],
                    "target_frame": res["target_frame"],
                    "epoch_from_date": ep_from_str,
                    "epoch_to_date": ep_to_str,
                    "epoch_from": f"{ep_from_dec:.6f}",
                    "epoch_to": f"{ep_to_dec:.6f}",
                    "delta_t": f"{ep_to_dec - ep_from_dec:.6f}",
                    "orig_raw_c1": raw_tuple[0],
                    "orig_raw_c2": raw_tuple[1],
                    "orig_raw_c3": raw_tuple[2],
                    "ORIG_X_m": f"{X_orig:.4f}",
                    "ORIG_Y_m": f"{Y_orig:.4f}",
                    "ORIG_Z_m": f"{Z_orig:.4f}",
                    "ORIG_lat_deg": f"{lat_orig:.9f}",
                    "ORIG_lon_deg": f"{lon_orig:.9f}",
                    "ORIG_lat_dms": lat_orig_dms,
                    "ORIG_lon_dms": lon_orig_dms,
                    "ORIG_h_m": f"{h_orig:.4f}",
                    "vx_m_yr": f"{vx:.6f}",
                    "vy_m_yr": f"{vy:.6f}",
                    "vz_m_yr": f"{vz:.6f}",
                    "ve_mm_yr": f"{ve:.2f}",
                    "vn_mm_yr": f"{vn:.2f}",
                    "vu_mm_yr": f"{vu:.2f}",
                    "dN_m": f"{dn_m:.4f}",
                    "dE_m": f"{de_m:.4f}",
                    "dU_m": f"{du_m:.4f}",
                    "d3D_m": f"{d3d_m:.4f}",
                    "TARGET_X_m": f"{X_tgt:.4f}",
                    "TARGET_Y_m": f"{Y_tgt:.4f}",
                    "TARGET_Z_m": f"{Z_tgt:.4f}",
                    "TARGET_lat_deg": f"{lat_tgt:.9f}",
                    "TARGET_lon_deg": f"{lon_tgt:.9f}",
                    "TARGET_lat_dms": lat_tgt_dms,
                    "TARGET_lon_dms": lon_tgt_dms,
                    "TARGET_h_m": f"{h_tgt:.4f}",
                    "ITRF94_X_m": f"{X_94:.4f}",
                    "ITRF94_Y_m": f"{Y_94:.4f}",
                    "ITRF94_Z_m": f"{Z_94:.4f}",
                    "ITRF94_lat_deg": f"{lat_94:.9f}",
                    "ITRF94_lon_deg": f"{lon_94:.9f}",
                    "ITRF94_lat_dms": lat_94_dms,
                    "ITRF94_lon_dms": lon_94_dms,
                    "ITRF94_h_m": f"{h_94:.4f}",
                    "ITRF2014_X_m": f"{X_14:.4f}",
                    "ITRF2014_Y_m": f"{Y_14:.4f}",
                    "ITRF2014_Z_m": f"{Z_14:.4f}",
                    "ITRF2014_lat_deg": f"{lat_14:.9f}",
                    "ITRF2014_lon_deg": f"{lon_14:.9f}",
                    "ITRF2014_lat_dms": lat_14_dms,
                    "ITRF2014_lon_dms": lon_14_dms,
                    "ITRF2014_h_m": f"{h_14:.4f}",
                    "ITRF2020_X_m": f"{X_20:.4f}",
                    "ITRF2020_Y_m": f"{Y_20:.4f}",
                    "ITRF2020_Z_m": f"{Z_20:.4f}",
                    "ITRF2020_lat_deg": f"{lat_20:.9f}",
                    "ITRF2020_lon_deg": f"{lon_20:.9f}",
                    "ITRF2020_lat_dms": lat_20_dms,
                    "ITRF2020_lon_dms": lon_20_dms,
                    "ITRF2020_h_m": f"{h_20:.4f}",
                    "descripcion": descripcion,
                })

                registros_gis.append({
                    "id": punto_id,
                    "descripcion": descripcion,
                    "file_format": file_format,
                    "detected_input_type": detected_type,
                    "input_frame": res["input_frame"],
                    "target_frame": res["target_frame"],
                    "epoch_from_str": ep_from_str,
                    "epoch_to_str": ep_to_str,
                    "epoch_from": ep_from_dec,
                    "epoch_to": ep_to_dec,
                    "orig_raw_c1": raw_tuple[0],
                    "orig_raw_c2": raw_tuple[1],
                    "orig_raw_c3": raw_tuple[2],
                    "ORIG_X": X_orig,
                    "ORIG_Y": Y_orig,
                    "ORIG_Z": Z_orig,
                    "ORIG_lat": lat_orig,
                    "ORIG_lon": lon_orig,
                    "ORIG_lat_dms": lat_orig_dms,
                    "ORIG_lon_dms": lon_orig_dms,
                    "ORIG_h": h_orig,
                    "ve_mm_yr": ve,
                    "vn_mm_yr": vn,
                    "vu_mm_yr": vu,
                    "dN_m": dn_m,
                    "dE_m": de_m,
                    "dU_m": du_m,
                    "d3D_m": d3d_m,
                    "TARGET_X": X_tgt,
                    "TARGET_Y": Y_tgt,
                    "TARGET_Z": Z_tgt,
                    "TARGET_lat": lat_tgt,
                    "TARGET_lon": lon_tgt,
                    "TARGET_lat_dms": lat_tgt_dms,
                    "TARGET_lon_dms": lon_tgt_dms,
                    "TARGET_h": h_tgt,
                    "ITRF94_X": X_94,
                    "ITRF94_Y": Y_94,
                    "ITRF94_Z": Z_94,
                    "ITRF94_lat": lat_94,
                    "ITRF94_lon": lon_94,
                    "ITRF94_lat_dms": lat_94_dms,
                    "ITRF94_lon_dms": lon_94_dms,
                    "ITRF94_h": h_94,
                    "ITRF2014_X": X_14,
                    "ITRF2014_Y": Y_14,
                    "ITRF2014_Z": Z_14,
                    "ITRF2014_lat": lat_14,
                    "ITRF2014_lon": lon_14,
                    "ITRF2014_lat_dms": lat_14_dms,
                    "ITRF2014_lon_dms": lon_14_dms,
                    "ITRF2014_h": h_14,
                    "ITRF2020_X": X_20,
                    "ITRF2020_Y": Y_20,
                    "ITRF2020_Z": Z_20,
                    "ITRF2020_lat": lat_20,
                    "ITRF2020_lon": lon_20,
                    "ITRF2020_lat_dms": lat_20_dms,
                    "ITRF2020_lon_dms": lon_20_dms,
                    "ITRF2020_h": h_20,
                })

            except Exception as e:
                msg = f"[ADVERTENCIA] Línea {row_num}: {e}"
                if log_callback:
                    log_callback(msg)
                else:
                    print(msg)

    export_to_txt(
        registros_gis,
        output_txt_path,
        input_path.name,
        file_format,
        norm_in,
        norm_target,
        ep_from_dec,
        ep_to_dec,
        ep_from_str,
        ep_to_str,
    )
    export_to_coords_only_txt(
        registros_gis,
        output_coords_txt_path,
        input_path.name,
        norm_in,
        norm_target,
        ep_from_dec,
        ep_to_dec,
        ep_from_str,
        ep_to_str,
    )
    export_to_geojson(registros_gis, output_geojson_path, norm_target)
    export_to_kml(registros_gis, output_kml_path)
    return (
        len(registros_gis),
        file_format,
        output_txt_path,
        output_coords_txt_path,
        output_geojson_path,
        output_kml_path,
    )


def get_execution_dir() -> Path:
    """Devuelve la carpeta real donde reside el ejecutable (.exe) o el script (.py)."""
    if getattr(sys, "frozen", False):
        return Path(sys.executable).resolve().parent
    return Path(__file__).resolve().parent


def create_uruguay_example_file(base_dir: Path) -> Path:
    """Genera un archivo de ejemplo con comentarios, coordenadas (DD, GMS y XYZ) y descripciones."""
    ejemplo_in = base_dir / "ejemplo_estaciones_uruguay.csv"
    datos_uruguay = """# Archivo de ejemplo - Red Geodésica Nacional (Uruguay)
# Soporta comentarios (#, //, %, !), encabezados automáticos, DD, GMS, XYZ y descripción final
id,c1,c2,c3,descripcion
UYMO,-34.875842100,-56.175341200,52.4500,Estación Permanente Montevideo (SGM)
UYSA,-31° 23' 17.9538",-57° 57' 40.4669",78.1200,Estación Salto - Pilar Geodésico
UYRI,30° 54' 09.0410" S,55° 33' 02.9491" W,245.6000,Estación Rivera - Frontera Norte
UYCO,2841215.4820,-4458312.7190,-3589104.2350,Estación Colonia del Sacramento # Coordenadas XYZ
UYRO,3063321.1040,-4273198.6520,-3591285.3740,Estación Rocha - Costa Atlántica
UYPA,-32 19 17.2200,-58 04 32.1960,61.3000,Estación Paysandú - GMS sin símbolos
"""
    ejemplo_in.write_text(datos_uruguay.strip(), encoding="utf-8")
    return ejemplo_in


def open_path_in_os(target: Path) -> None:
    """Abre un archivo o carpeta en el explorador del sistema operativo."""
    try:
        if sys.platform.startswith("win"):
            os.startfile(str(target))
        elif sys.platform == "darwin":
            subprocess.run(["open", str(target)], check=False)
        else:
            subprocess.run(["xdg-open", str(target)], check=False)
    except Exception:
        pass


# ==============================================================================
# INTERFAZ GRÁFICA (TKINTER)
# ==============================================================================
def launch_gui() -> None:
    base_dir = get_execution_dir()
    last_output_csv: Path | None = None
    last_output_txt: Path | None = None
    last_output_coords_txt: Path | None = None

    root = tk.Tk()
    root.title("Transformación Geodésica ITRF94 ↔ ITRF2014 ↔ ITRF2020 (Placa SOAM)")
    root.geometry("820x590")
    root.minsize(720, 520)

    style = ttk.Style()
    if "clam" in style.theme_names():
        style.theme_use("clam")

    style.configure("Header.TLabel", font=("Segoe UI", 12, "bold"), foreground="#1B4F72")
    style.configure("Sub.TLabel", font=("Segoe UI", 9), foreground="#475569")
    style.configure("Primary.TButton", font=("Segoe UI", 10, "bold"))

    main_frame = ttk.Frame(root, padding=16)
    main_frame.pack(fill=tk.BOTH, expand=True)

    # Encabezado
    ttk.Label(
        main_frame,
        text="Transformación Geodésica y Propagación Temporal (SOAM / GRS80)",
        style="Header.TLabel",
    ).pack(anchor="w")
    ttk.Label(
        main_frame,
        text="Detección automática de comentarios, coordenadas (XYZ, DD, GMS) y descripción | Salida: CSV, TXT, GeoJSON y KML",
        style="Sub.TLabel",
    ).pack(anchor="w", pady=(2, 12))

    # Variables de control
    var_input = tk.StringVar()
    var_output_dir = tk.StringVar()
    var_frame_in = tk.StringVar(value="ITRF94")
    var_frame_out = tk.StringVar(value="ITRF2020")
    var_ep_from = tk.StringVar(value=DEFAULT_EPOCH_DATE_BY_FRAME["ITRF94"])
    var_ep_to = tk.StringVar(value=DEFAULT_TARGET_EPOCH_DATE)

    # Panel 1: Archivo de entrada y carpeta de salida
    lf_files = ttk.LabelFrame(main_frame, text=" 1. Archivos de Entrada y Salida ", padding=10)
    lf_files.pack(fill=tk.X, pady=(0, 10))
    lf_files.columnconfigure(1, weight=1)

    ttk.Label(lf_files, text="Archivo CSV / TXT:").grid(row=0, column=0, sticky="w", padx=(0, 8), pady=4)
    ttk.Entry(lf_files, textvariable=var_input).grid(row=0, column=1, sticky="ew", pady=4)

    def seleccionar_archivo():
        ruta = filedialog.askopenfilename(
            initialdir=str(base_dir),
            title="Seleccionar archivo de estaciones (CSV o TXT)",
            filetypes=[
                ("Archivos de coordenadas", "*.csv *.txt"),
                ("Archivos CSV", "*.csv"),
                ("Archivos de texto", "*.txt"),
                ("Todos los archivos", "*.*"),
            ],
        )
        if ruta:
            var_input.set(ruta)
            if not var_output_dir.get():
                var_output_dir.set(str(Path(ruta).parent))

    ttk.Button(lf_files, text="Examinar...", command=seleccionar_archivo).grid(
        row=0, column=2, padx=(8, 0), pady=4
    )

    ttk.Label(lf_files, text="Carpeta de salida:").grid(row=1, column=0, sticky="w", padx=(0, 8), pady=4)
    ttk.Entry(lf_files, textvariable=var_output_dir).grid(row=1, column=1, sticky="ew", pady=4)

    def seleccionar_carpeta():
        carpeta = filedialog.askdirectory(
            initialdir=var_output_dir.get() or str(base_dir),
            title="Seleccionar carpeta de salida",
        )
        if carpeta:
            var_output_dir.set(carpeta)

    ttk.Button(lf_files, text="Carpeta...", command=seleccionar_carpeta).grid(
        row=1, column=2, padx=(8, 0), pady=4
    )

    # Panel 2: Parámetros geodésicos (Marco origen, Marco destino y Épocas en DD.MM.YYYY)
    lf_params = ttk.LabelFrame(main_frame, text=" 2. Marcos de Referencia y Épocas (DD.MM.YYYY) ", padding=10)
    lf_params.pack(fill=tk.X, pady=(0, 10))

    ttk.Label(lf_params, text="Marco de origen:").grid(row=0, column=0, sticky="w", padx=(0, 6), pady=4)
    cb_frame_in = ttk.Combobox(
        lf_params,
        textvariable=var_frame_in,
        values=["ITRF94", "ITRF2014", "ITRF2020"],
        state="readonly",
        width=12,
    )
    cb_frame_in.grid(row=0, column=1, sticky="w", padx=(0, 24), pady=4)

    def on_frame_in_change(*_args):
        seleccion = var_frame_in.get()
        if seleccion in DEFAULT_EPOCH_DATE_BY_FRAME:
            var_ep_from.set(DEFAULT_EPOCH_DATE_BY_FRAME[seleccion])

    cb_frame_in.bind("<<ComboboxSelected>>", on_frame_in_change)

    ttk.Label(lf_params, text="Época origen (DD.MM.YYYY):").grid(row=0, column=2, sticky="w", padx=(0, 6), pady=4)
    ttk.Entry(lf_params, textvariable=var_ep_from, width=14).grid(row=0, column=3, sticky="w", pady=4)

    ttk.Label(lf_params, text="Marco de destino:").grid(row=1, column=0, sticky="w", padx=(0, 6), pady=4)
    cb_frame_out = ttk.Combobox(
        lf_params,
        textvariable=var_frame_out,
        values=["ITRF94", "ITRF2014", "ITRF2020"],
        state="readonly",
        width=12,
    )
    cb_frame_out.grid(row=1, column=1, sticky="w", padx=(0, 24), pady=4)

    ttk.Label(lf_params, text="Época destino (DD.MM.YYYY):").grid(row=1, column=2, sticky="w", padx=(0, 6), pady=4)
    ttk.Entry(lf_params, textvariable=var_ep_to, width=14).grid(row=1, column=3, sticky="w", pady=4)

    # Área de log
    lf_log = ttk.LabelFrame(main_frame, text=" 3. Registro de Procesamiento ", padding=8)
    lf_log.pack(fill=tk.BOTH, expand=True, pady=(0, 10))

    txt_log = scrolledtext.ScrolledText(lf_log, height=11, font=("Consolas", 9), state="disabled")
    txt_log.pack(fill=tk.BOTH, expand=True)

    def log_msg(texto: str):
        txt_log.configure(state="normal")
        txt_log.insert(tk.END, texto + "\n")
        txt_log.see(tk.END)
        txt_log.configure(state="disabled")
        root.update_idletasks()

    # Botonera inferior
    btn_frame = ttk.Frame(main_frame)
    btn_frame.pack(fill=tk.X)

    btn_open_folder = ttk.Button(
        btn_frame,
        text="Abrir carpeta",
        state="disabled",
        command=lambda: open_path_in_os(last_output_csv.parent) if last_output_csv else None,
    )
    btn_open_folder.pack(side=tk.RIGHT, padx=(6, 0))

    btn_open_coords_txt = ttk.Button(
        btn_frame,
        text="Abrir TXT Coords",
        state="disabled",
        command=lambda: open_path_in_os(last_output_coords_txt) if last_output_coords_txt else None,
    )
    btn_open_coords_txt.pack(side=tk.RIGHT, padx=(6, 0))

    btn_open_txt = ttk.Button(
        btn_frame,
        text="Abrir TXT Reporte",
        state="disabled",
        command=lambda: open_path_in_os(last_output_txt) if last_output_txt else None,
    )
    btn_open_txt.pack(side=tk.RIGHT, padx=(6, 0))

    btn_open_csv = ttk.Button(
        btn_frame,
        text="Abrir CSV",
        state="disabled",
        command=lambda: open_path_in_os(last_output_csv) if last_output_csv else None,
    )
    btn_open_csv.pack(side=tk.RIGHT, padx=(6, 0))

    def ejecutar_transformacion(usar_ejemplo: bool = False):
        nonlocal last_output_csv, last_output_txt, last_output_coords_txt
        txt_log.configure(state="normal")
        txt_log.delete("1.0", tk.END)
        txt_log.configure(state="disabled")

        try:
            ep_from_dec, ep_from_str = parse_epoch_input(var_ep_from.get())
            ep_to_dec, ep_to_str = parse_epoch_input(var_ep_to.get())
        except ValueError as err_ep:
            messagebox.showerror("Error en formato de época", str(err_ep))
            return

        marco_in = normalize_frame_name(var_frame_in.get())
        marco_out = normalize_frame_name(var_frame_out.get())

        if usar_ejemplo:
            ruta_in = create_uruguay_example_file(base_dir)
            var_input.set(str(ruta_in))
            if not var_output_dir.get().strip():
                var_output_dir.set(str(base_dir))
            log_msg(f"[INFO] Archivo de ejemplo generado: {ruta_in.name}")
        else:
            raw_in = var_input.get().strip().strip('"').strip("'")
            if not raw_in:
                messagebox.showwarning(
                    "Archivo requerido",
                    "Seleccione un archivo CSV/TXT de entrada o pulse 'Ejecutar Ejemplo Uruguay'.",
                )
                return
            ruta_in = Path(raw_in)
            if not ruta_in.is_file():
                messagebox.showerror("Archivo no encontrado", f"No existe el archivo:\n{ruta_in}")
                return

        carpeta_out = Path(var_output_dir.get().strip()) if var_output_dir.get().strip() else ruta_in.parent
        carpeta_out.mkdir(parents=True, exist_ok=True)
        ruta_out_csv = carpeta_out / f"{ruta_in.stem}_{marco_out}.csv"

        log_msg(f"Procesando archivo : {ruta_in.name}")
        log_msg(
            f"Transformación     : {marco_in} ({ep_from_str} / t₁={ep_from_dec:.4f}) -> "
            f"{marco_out} ({ep_to_str} / t₂={ep_to_dec:.4f})"
        )
        log_msg("-" * 72)

        try:
            total, formato_detectado, txt_out, coords_txt_out, geojson_out, kml_out = process_station_file(
                input_file=ruta_in,
                output_csv=ruta_out_csv,
                input_frame=marco_in,
                target_frame=marco_out,
                epoch_from=ep_from_str,
                epoch_to=ep_to_str,
                log_callback=log_msg,
            )
            last_output_csv = ruta_out_csv
            last_output_txt = txt_out
            last_output_coords_txt = coords_txt_out
            btn_open_folder.configure(state="normal")
            btn_open_coords_txt.configure(state="normal")
            btn_open_txt.configure(state="normal")
            btn_open_csv.configure(state="normal")

            log_msg("-" * 72)
            log_msg(f"[ÉXITO] Formato detectado: {formato_detectado} | Estaciones procesadas: {total}")
            log_msg(f"  -> CSV        : {ruta_out_csv}")
            log_msg(f"  -> TXT Reporte: {txt_out}")
            log_msg(f"  -> TXT Coords : {coords_txt_out}")
            log_msg(f"  -> GeoJSON    : {geojson_out}")
            log_msg(f"  -> KML        : {kml_out}")
            messagebox.showinfo(
                "Proceso completado",
                f"Formato detectado: {formato_detectado}\n"
                f"Estaciones transformadas hacia {marco_out} ({ep_to_str}): {total}\n\n"
                f"Archivos generados:\n• {ruta_out_csv.name}\n• {txt_out.name}\n• {coords_txt_out.name}\n• {geojson_out.name}\n• {kml_out.name}",
            )
        except Exception as exc:
            log_msg(f"[ERROR CRÍTICO] {exc}")
            messagebox.showerror("Error durante el procesamiento", str(exc))

    ttk.Button(
        btn_frame,
        text="Transformar Archivo",
        style="Primary.TButton",
        command=lambda: ejecutar_transformacion(usar_ejemplo=False),
    ).pack(side=tk.LEFT)

    ttk.Button(
        btn_frame,
        text="Ejecutar Ejemplo Uruguay",
        command=lambda: ejecutar_transformacion(usar_ejemplo=True),
    ).pack(side=tk.LEFT, padx=(8, 0))

    log_msg(f"Listo. Carpeta de trabajo: {base_dir}")
    log_msg("Seleccione un archivo CSV o TXT, marcos de referencia y épocas en formato DD.MM.YYYY.")
    root.mainloop()


# ==============================================================================
# PUNTO DE ENTRADA BLINDADO: CLI SI HAY ARGUMENTOS REALES, GUI EN CASO CONTRARIO
# ==============================================================================
if __name__ == "__main__":
    try:
        args_limpios = [
            a for a in sys.argv[1:] if a not in ("--wdir",) and not a.startswith("--ip=")
        ]

        if args_limpios:
            parser = argparse.ArgumentParser(
                description="Transforma coordenadas entre ITRF94, ITRF2014 e ITRF2020 (Placa Sudamericana)."
            )
            parser.add_argument("input_file", help="Ruta del archivo CSV o TXT de entrada.")
            parser.add_argument("-o", "--output", help="Ruta del archivo CSV de salida.")
            parser.add_argument(
                "-f",
                "--frame",
                default="ITRF94",
                help="Marco de entrada: ITRF94, ITRF2014 o ITRF2020 (defecto: ITRF94).",
            )
            parser.add_argument(
                "-t",
                "--target-frame",
                default="ITRF2020",
                help="Marco de destino: ITRF94, ITRF2014 o ITRF2020 (defecto: ITRF2020).",
            )
            parser.add_argument(
                "--epoch-from",
                default="26.05.1995",
                help="Época origen en formato DD.MM.YYYY (defecto: 26.05.1995).",
            )
            parser.add_argument(
                "--epoch-to",
                default=DEFAULT_TARGET_EPOCH_DATE,
                help=f"Época destino en formato DD.MM.YYYY (defecto: {DEFAULT_TARGET_EPOCH_DATE}).",
            )
            args = parser.parse_args(args_limpios)

            ruta_in = Path(args.input_file.strip('"').strip("'"))
            frame_in_cli = normalize_frame_name(args.frame)
            frame_out_cli = normalize_frame_name(args.target_frame)
            ruta_out = (
                Path(args.output)
                if args.output
                else ruta_in.with_name(f"{ruta_in.stem}_{frame_out_cli}.csv")
            )
            total, fmt, txt_out, coords_txt_out, geojson_out, kml_out = process_station_file(
                ruta_in,
                ruta_out,
                frame_in_cli,
                frame_out_cli,
                args.epoch_from,
                args.epoch_to,
            )
            print(f"Proceso completado ({total} puntos [{fmt}] -> {frame_out_cli}):")
            print(f"  -> CSV        : {ruta_out.resolve()}")
            print(f"  -> TXT Reporte: {txt_out.resolve()}")
            print(f"  -> TXT Coords : {coords_txt_out.resolve()}")
            print(f"  -> GeoJSON    : {geojson_out.resolve()}")
            print(f"  -> KML        : {kml_out.resolve()}")
        else:
            launch_gui()

    except Exception:
        import traceback
        log_path = get_execution_dir() / "error_7_trans_ITRF.log"
        log_path.write_text(traceback.format_exc(), encoding="utf-8")