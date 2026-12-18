"""User configuration file discovery, loading, validation, and scaffolding.

Valyte reads optional TOML config files so users can set preferred defaults
(style, dpi, format, font, palette, POTCAR functional, per-command tweaks)
once instead of passing the same flags on every run.

Precedence, lowest to highest:
    1. Built-in defaults
    2. Global user config ($VALYTE_CONFIG, else first found of
       ~/.config/valyte/config.toml, ~/.valyte.toml, ~/.valyterc)
    3. Project-local config (./.valyte.toml in the working directory)
    4. Command-line flags

Passing ``--config PATH`` loads only that file; ``--no-config`` skips all
config files.
"""

from __future__ import annotations

import os
import re
import sys
from typing import Any

from valyte.colors import (
    PALETTE_NAMES,
    get_palette,
    normalize_color,
    normalize_mapping,
)
from valyte.style import STYLE_NAMES

VALID_FORMATS = ("png", "pdf", "svg")
VALID_PANEL_BY = ("element", "orbital")
VALID_KPATH_MODES = (
    "bradcrack",
    "seekpath",
    "hinuma",
    "setyawan_curtarolo",
    "latimer_munro",
)
VALID_SCHEMES = ("gamma", "g", "mp", "monkhorst", "monkhorst-pack", "monkhorst_pack")

# Keys accepted at the top level of the config file (shared across commands
# that support them).
TOP_LEVEL_KEYS = {
    "style",
    "format",
    "dpi",
    "font",
    "fontsize",
    "bold",
    "no_bold",
    "save_data",
    "palette",
    "colors_file",
    "functional",
}

# Canonical command sections and the extra keys each one accepts (in addition
# to whichever top-level keys apply to that command).
_PLOT_SHARED = {"style", "format", "dpi", "font", "fontsize", "bold", "no_bold"}

COMMAND_KEYS = {
    "dos": _PLOT_SHARED | {
        "save_data", "palette", "colors_file",
        "xlim", "ylim", "scale", "fermi", "pdos",
        "legend_cutoff", "width", "height", "panels", "panel_by",
    },
    "band": _PLOT_SHARED | {
        "save_data",
        "ylim", "width", "height", "lw", "tricolors",
        "spin_resolved", "spin_cmap",
    },
    "band.kpt_gen": {"npoints", "symprec", "mode", "potcar", "no_potcar"},
    "combined": _PLOT_SHARED | {
        "save_data", "palette", "colors_file",
        "ylim", "scale", "fermi", "legend_cutoff",
        "width", "height", "spin_resolved",
    },
    "effmass": _PLOT_SHARED | {"save_data", "npoints", "tol", "plot"},
    "bz": _PLOT_SHARED | {"mode", "symprec", "elev", "azim", "width", "height"},
    "kpt": {"spacing", "scheme", "potcar", "no_potcar"},
    "potcar": {"functional", "overrides"},
    "slab": {
        "thickness", "layers", "vacuum", "repeat",
        "fix_layers", "fix_frac",
        "symmetrize", "center", "orthogonal", "standardize", "primitive",
        "layer_tol", "symprec",
    },
    "ipr": {"details"},
    "converge": {"save_data"},
    "diff": {"symprec", "top", "remove_drift", "bond_cutoff", "save_data"},
    "xrd": _PLOT_SHARED | {
        "save_data", "wavelength", "two_theta", "fwhm", "profile",
        "annotate", "label_cutoff", "top", "symprec", "plot",
        "width", "height",
    },
    "fetch": {
        "api_key", "cell", "output_format", "limit", "stable",
        "experimental", "ehull_max", "sort", "symprec", "timeout", "force",
    },
}

SECTION_ALIASES = {
    "kpt_gen": "band.kpt_gen",
    "kpt-gen": "band.kpt_gen",
    "band.kpt-gen": "band.kpt_gen",
    "band.kpt_gen": "band.kpt_gen",
}

CONFIG_TEMPLATE = """\
# Valyte user configuration
# CLI flags always override settings in this file.
# Project-local ./.valyte.toml files override your global config.

# Shared defaults (applied to every command that supports them)
# style = "default"        # default, xkcd, legacy, lines, dark, neon, grid
# format = "png"           # png, pdf, svg
# dpi = 400
# font = "Arial"           # Arial, Helvetica, Times New Roman
# fontsize = 12
# bold = true              # set to false for journal-style normal weight
# save_data = false
# palette = "wong"         # wong, bright, muted (or a list of colours)
# colors_file = ""         # path to a JSON or text colour mapping file

# Global element/orbital colours for DOS and combined plots.
# Unused entries for elements absent from a calculation are ignored silently.
# [colors]
# "Fe(d)" = "#D55E00"
# "O(p)" = "#0072B2"

# Per-command overrides
# [dos]
# xlim = [-6, 6]
# fermi = false
# pdos = false
# legend_cutoff = 0.10
# panels = false
# panel_by = "element"     # element or orbital
# width = 4.45
# height = 4.2

# [band]
# ylim = [-4, 4]
# width = 4.2
# height = 4.2
# lw = 2.0
# spin_resolved = false
# spin_cmap = "seismic"
# tricolors = ["#E63946", "#3A86FF", "#2DC653"]

# [band.kpt-gen]
# npoints = 40
# symprec = 0.01
# mode = "bradcrack"       # bradcrack, seekpath, hinuma, setyawan_curtarolo, latimer_munro

# [combined]
# ylim = [-4, 4]
# fermi = false
# width = 3.2
# height = 3.2

# [effmass]
# npoints = 3
# tol = 1e-3
# plot = false

# [bz]
# mode = "bradcrack"
# elev = 22
# azim = 30
# width = 5.5
# height = 5.5

# [kpt]
# spacing = 0.04
# scheme = "gamma"         # gamma or mp
# potcar = true            # auto-generate POTCAR when missing

# [potcar]
# functional = "PBE_64"    # PBE_64, PBE_54, PBE_52, PBE, LDA_64, ...
# [potcar.overrides]
# Fe = "Fe_pv"

# [slab]
# thickness = 10.0         # minimum slab thickness in Angstrom
# vacuum = 15.0            # vacuum thickness in Angstrom
# symmetrize = false
# center = true
# orthogonal = true
# standardize = true
# primitive = true
# layer_tol = 0.25

# [xrd]
# wavelength = "CuKa"      # CuKa, MoKa, CoKa, FeKa, ... or wavelength in Angstrom
# two_theta = [10, 90]
# profile = "voigt"        # voigt, gaussian, lorentzian, sticks
# fwhm = 0.25
# annotate = true
# label_cutoff = 10.0

# [fetch]
# Prefer setting MP_API_KEY in your environment instead of storing keys here.
# api_key = ""
# cell = "primitive"       # primitive, conventional, raw
# output_format = "poscar" # poscar, cif, json
# limit = 10
# experimental = false
# stable = false
# sort = "ehull"           # ehull, gap, nsites, eform
"""


class ConfigError(ValueError):
    """Raised when a Valyte config file cannot be read or contains invalid values."""


# ── TOML loading (stdlib tomllib → tomli → minimal built-in fallback) ────────

def _loads_toml(text: str, source: str = "<config>") -> dict[str, Any]:
    """Parse TOML text into a nested dict.

    Uses stdlib ``tomllib`` on Python 3.11+, ``tomli`` if installed on older
    Pythons, and falls back to a lightweight pure-Python parser covering the
    subset used by Valyte config files (tables, dotted/quoted keys, strings,
    numbers, booleans, arrays, inline tables, and comments).
    """
    loader = None
    try:
        import tomllib  # type: ignore[import-not-found]
        loader = tomllib.loads
    except ImportError:
        try:
            import tomli  # type: ignore[import-not-found]
            loader = tomli.loads
        except ImportError:
            loader = None

    if loader is not None:
        try:
            return loader(text)
        except Exception as exc:
            raise ConfigError(f"{source}: invalid TOML ({exc})") from None

    return _parse_toml_fallback(text, source)


def _strip_comment(line: str) -> str:
    """Remove a trailing '#' comment outside single or double quotes."""
    in_quote = None
    escaped = False
    for idx, ch in enumerate(line):
        if escaped:
            escaped = False
            continue
        if in_quote == '"' and ch == "\\":
            escaped = True
            continue
        if ch in ('"', "'"):
            if in_quote is None:
                in_quote = ch
            elif in_quote == ch:
                in_quote = None
            continue
        if ch == "#" and in_quote is None:
            return line[:idx]
    return line


def _split_top_level(text: str, sep: str) -> list[str]:
    """Split *text* on *sep* outside quotes, brackets, and braces."""
    parts = []
    buf = []
    in_quote = None
    escaped = False
    depth = 0
    for ch in text:
        if escaped:
            buf.append(ch)
            escaped = False
            continue
        if in_quote == '"' and ch == "\\":
            buf.append(ch)
            escaped = True
            continue
        if ch in ('"', "'"):
            if in_quote is None:
                in_quote = ch
            elif in_quote == ch:
                in_quote = None
            buf.append(ch)
            continue
        if in_quote is None:
            if ch in "[{":
                depth += 1
            elif ch in "]}":
                depth -= 1
            elif ch == sep and depth == 0:
                parts.append("".join(buf))
                buf = []
                continue
        buf.append(ch)
    parts.append("".join(buf))
    return parts


def _unquote_string(raw: str, source: str, lineno: int) -> str:
    if raw.startswith("'") and raw.endswith("'") and len(raw) >= 2:
        return raw[1:-1]
    if raw.startswith('"') and raw.endswith('"') and len(raw) >= 2:
        inner = raw[1:-1]
        out = []
        i = 0
        escapes = {
            '"': '"', "\\": "\\", "n": "\n", "t": "\t", "r": "\r", "b": "\b", "f": "\f"
        }
        while i < len(inner):
            ch = inner[i]
            if ch == "\\" and i + 1 < len(inner):
                nxt = inner[i + 1]
                if nxt in escapes:
                    out.append(escapes[nxt])
                    i += 2
                    continue
                if nxt == "u" and i + 5 < len(inner):
                    out.append(chr(int(inner[i + 2:i + 6], 16)))
                    i += 6
                    continue
                raise ConfigError(f"{source}, line {lineno}: unknown escape '\\{nxt}'")
            out.append(ch)
            i += 1
        return "".join(out)
    raise ConfigError(f"{source}, line {lineno}: invalid string literal {raw!r}")


def _parse_key_path(raw: str, source: str, lineno: int) -> list[str]:
    segments = _split_top_level(raw.strip(), ".")
    keys = []
    for seg in segments:
        s = seg.strip()
        if not s:
            raise ConfigError(f"{source}, line {lineno}: empty key segment in {raw!r}")
        if (s.startswith('"') and s.endswith('"')) or (s.startswith("'") and s.endswith("'")):
            keys.append(_unquote_string(s, source, lineno))
        elif re.match(r"^[A-Za-z0-9_-]+$", s):
            keys.append(s)
        else:
            raise ConfigError(f"{source}, line {lineno}: invalid key {s!r}")
    return keys


def _parse_value(raw: str, source: str, lineno: int) -> Any:
    s = raw.strip()
    if not s:
        raise ConfigError(f"{source}, line {lineno}: missing value")
    if (s.startswith('"') and s.endswith('"')) or (s.startswith("'") and s.endswith("'")):
        return _unquote_string(s, source, lineno)
    if s == "true":
        return True
    if s == "false":
        return False
    if s.startswith("["):
        if not s.endswith("]"):
            raise ConfigError(f"{source}, line {lineno}: unclosed array")
        inner = s[1:-1].strip()
        if not inner:
            return []
        items = _split_top_level(inner, ",")
        result = []
        for idx, item in enumerate(items):
            item = item.strip()
            if not item:
                if idx == len(items) - 1:
                    continue  # trailing comma
                raise ConfigError(f"{source}, line {lineno}: empty element in array")
            result.append(_parse_value(item, source, lineno))
        return result
    if s.startswith("{"):
        if not s.endswith("}"):
            raise ConfigError(f"{source}, line {lineno}: unclosed inline table")
        inner = s[1:-1].strip()
        table: dict[str, Any] = {}
        if not inner:
            return table
        for entry in _split_top_level(inner, ","):
            entry = entry.strip()
            if not entry:
                continue
            eq_parts = _split_top_level(entry, "=")
            if len(eq_parts) != 2:
                raise ConfigError(f"{source}, line {lineno}: invalid inline table entry {entry!r}")
            kpath = _parse_key_path(eq_parts[0], source, lineno)
            val = _parse_value(eq_parts[1], source, lineno)
            _assign_nested(table, kpath, val, source, lineno)
        return table

    num = s.replace("_", "")
    if re.match(r"^[+-]?\d+$", num):
        return int(num)
    if re.match(r"^[+-]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][+-]?\d+)?$", num):
        return float(num)

    raise ConfigError(f"{source}, line {lineno}: invalid value {s!r}")


def _assign_nested(root: dict[str, Any], path: list[str], value: Any, source: str, lineno: int):
    target = root
    for part in path[:-1]:
        nxt = target.setdefault(part, {})
        if not isinstance(nxt, dict):
            raise ConfigError(f"{source}, line {lineno}: cannot nest under non-table key {part!r}")
        target = nxt
    target[path[-1]] = value


def _bracket_balance(text: str) -> int:
    """Count open minus closed '[' and '{' outside quotes."""
    in_quote = None
    escaped = False
    depth = 0
    for ch in text:
        if escaped:
            escaped = False
            continue
        if in_quote == '"' and ch == "\\":
            escaped = True
            continue
        if ch in ('"', "'"):
            if in_quote is None:
                in_quote = ch
            elif in_quote == ch:
                in_quote = None
            continue
        if in_quote is None:
            if ch in "[{":
                depth += 1
            elif ch in "]}":
                depth -= 1
    return depth


def _parse_toml_fallback(text: str, source: str) -> dict[str, Any]:
    root: dict[str, Any] = {}
    current = root
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        lineno = i + 1
        line = _strip_comment(lines[i]).strip()
        i += 1
        if not line:
            continue

        if line.startswith("[") and line.endswith("]") and not line.startswith("[["):
            header = line[1:-1].strip()
            path = _parse_key_path(header, source, lineno)
            target = root
            for part in path:
                nxt = target.setdefault(part, {})
                if not isinstance(nxt, dict):
                    raise ConfigError(
                        f"{source}, line {lineno}: section [{header}] conflicts with existing value"
                    )
                target = nxt
            current = target
            continue

        # Join multi-line arrays / inline tables
        buf = line
        while _bracket_balance(buf) > 0 and i < len(lines):
            buf += " " + _strip_comment(lines[i]).strip()
            i += 1

        eq_parts = _split_top_level(buf, "=")
        if len(eq_parts) < 2:
            raise ConfigError(f"{source}, line {lineno}: expected 'key = value', got {line!r}")
        key_raw = eq_parts[0]
        val_raw = "=".join(eq_parts[1:])
        kpath = _parse_key_path(key_raw, source, lineno)
        val = _parse_value(val_raw, source, lineno)
        _assign_nested(current, kpath, val, source, lineno)

    return root


# ── Path discovery ───────────────────────────────────────────────────────────

def default_config_path() -> str:
    """Canonical path for the user-global config file."""
    xdg = os.environ.get("XDG_CONFIG_HOME")
    base = os.path.expanduser(xdg) if xdg else os.path.join(os.path.expanduser("~"), ".config")
    return os.path.join(base, "valyte", "config.toml")


def global_config_candidates() -> list[str]:
    """Ordered candidate paths for the user-global config file."""
    home = os.path.expanduser("~")
    candidates = [
        default_config_path(),
        os.path.join(home, ".valyte.toml"),
        os.path.join(home, ".valyterc"),
    ]
    seen = set()
    unique = []
    for path in candidates:
        norm = os.path.abspath(path)
        if norm not in seen:
            seen.add(norm)
            unique.append(path)
    return unique


def local_config_path(cwd: str | None = None) -> str:
    """Path to the optional project-local config file in *cwd*."""
    base = os.path.abspath(cwd or os.getcwd())
    return os.path.join(base, ".valyte.toml")


def find_config_files(cwd: str | None = None) -> list[str]:
    """Return existing config files in load order (global, then local).

    If ``$VALYTE_CONFIG`` is set, it replaces the global search list (and
    raises ``ConfigError`` if the pointed-to file does not exist).
    """
    found: list[str] = []

    env_path = os.environ.get("VALYTE_CONFIG")
    if env_path:
        expanded = os.path.expanduser(env_path)
        if not os.path.isfile(expanded):
            raise ConfigError(f"VALYTE_CONFIG file not found: {env_path}")
        found.append(os.path.abspath(expanded))
    else:
        for candidate in global_config_candidates():
            if os.path.isfile(candidate):
                found.append(os.path.abspath(candidate))
                break

    local = os.path.abspath(local_config_path(cwd))
    if os.path.isfile(local) and local not in found:
        found.append(local)

    return found


# ── Validation helpers ───────────────────────────────────────────────────────

def _norm_key(key: str) -> str:
    return key.strip().lower().replace("-", "_")


def _check_bool(val: Any, name: str, source: str) -> bool:
    if not isinstance(val, bool):
        raise ConfigError(f"{source}: '{name}' must be a boolean (true or false), got {val!r}")
    return val


def _check_int(val: Any, name: str, source: str, *, min_val: int | None = None) -> int:
    if isinstance(val, bool) or not isinstance(val, int):
        raise ConfigError(f"{source}: '{name}' must be an integer, got {val!r}")
    if min_val is not None and val < min_val:
        raise ConfigError(f"{source}: '{name}' must be >= {min_val}, got {val}")
    return val


def _check_float(
    val: Any,
    name: str,
    source: str,
    *,
    min_val: float | None = None,
    max_val: float | None = None,
    gt: float | None = None,
) -> float:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        raise ConfigError(f"{source}: '{name}' must be a number, got {val!r}")
    fval = float(val)
    if gt is not None and not (fval > gt):
        raise ConfigError(f"{source}: '{name}' must be > {gt}, got {val}")
    if min_val is not None and fval < min_val:
        raise ConfigError(f"{source}: '{name}' must be >= {min_val}, got {val}")
    if max_val is not None and fval > max_val:
        raise ConfigError(f"{source}: '{name}' must be <= {max_val}, got {val}")
    return fval


def _check_str(val: Any, name: str, source: str) -> str:
    if not isinstance(val, str) or not val.strip():
        raise ConfigError(f"{source}: '{name}' must be a non-empty string, got {val!r}")
    return val.strip()


def _check_pair(val: Any, name: str, source: str) -> list[float]:
    if not isinstance(val, (list, tuple)) or len(val) != 2:
        raise ConfigError(f"{source}: '{name}' must be a 2-element list [min, max], got {val!r}")
    lo = _check_float(val[0], f"{name}[0]", source)
    hi = _check_float(val[1], f"{name}[1]", source)
    return [lo, hi]


def _resolve_path(raw: str, source_file: str) -> str:
    expanded = os.path.expanduser(raw)
    if os.path.isabs(expanded):
        return expanded
    if os.path.isfile(source_file):
        rel_to_cfg = os.path.join(os.path.dirname(os.path.abspath(source_file)), expanded)
        if os.path.exists(rel_to_cfg):
            return rel_to_cfg
    return expanded


def _validate_value(key: str, val: Any, source: str) -> Any:
    if key == "style":
        s = _check_str(val, key, source).lower()
        if s not in STYLE_NAMES:
            raise ConfigError(
                f"{source}: unknown style {val!r}. Choose from: {', '.join(STYLE_NAMES)}"
            )
        return s

    if key == "format":
        s = _check_str(val, key, source).lower()
        if s not in VALID_FORMATS:
            raise ConfigError(
                f"{source}: unknown format {val!r}. Choose from: {', '.join(VALID_FORMATS)}"
            )
        return s

    if key == "dpi":
        return _check_int(val, key, source, min_val=1)

    if key == "font":
        return _check_str(val, key, source)

    if key == "fontsize":
        return _check_float(val, key, source, gt=0)

    if key in ("bold", "no_bold", "save_data", "fermi", "pdos", "panels",
               "spin_resolved", "plot", "potcar", "no_potcar", "details",
               "symmetrize", "center", "orthogonal", "standardize", "primitive",
               "remove_drift", "annotate", "stable", "experimental", "force"):
        return _check_bool(val, key, source)

    if key == "palette":
        if isinstance(val, str):
            s = _check_str(val, key, source).lower()
            if s not in PALETTE_NAMES:
                raise ConfigError(
                    f"{source}: unknown palette {val!r}. Choose from: {', '.join(PALETTE_NAMES)}"
                )
            return s
        if isinstance(val, list):
            try:
                return get_palette(val)
            except ValueError as exc:
                raise ConfigError(f"{source}: invalid palette ({exc})") from None
        raise ConfigError(
            f"{source}: 'palette' must be a palette name ({', '.join(PALETTE_NAMES)}) "
            f"or a list of colours, got {val!r}"
        )

    if key == "colors_file":
        if not isinstance(val, str):
            raise ConfigError(f"{source}: 'colors_file' must be a file path string, got {val!r}")
        cleaned = val.strip()
        return _resolve_path(cleaned, source) if cleaned else None

    if key in ("xlim", "ylim", "two_theta"):
        pair = _check_pair(val, key, source)
        if key == "two_theta" and (pair[0] < 0 or pair[1] > 180 or pair[0] >= pair[1]):
            raise ConfigError(
                f"{source}: 'two_theta' must satisfy 0 <= min < max <= 180, got {val!r}"
            )
        return pair

    if key in ("scale", "width", "height", "lw", "symprec",
               "thickness", "vacuum", "layer_tol", "timeout"):
        return _check_float(val, key, source, gt=0)

    if key in ("fwhm", "bond_cutoff", "ehull_max"):
        return _check_float(val, key, source, min_val=0.0)

    if key == "label_cutoff":
        return _check_float(val, key, source, min_val=0.0, max_val=100.0)

    if key == "profile":
        s = _check_str(val, key, source).lower()
        if s not in ("voigt", "gaussian", "lorentzian", "sticks"):
            raise ConfigError(
                f"{source}: unknown XRD profile {val!r}. "
                "Choose from: voigt, gaussian, lorentzian, sticks"
            )
        return s

    if key == "api_key":
        if not isinstance(val, str):
            raise ConfigError(f"{source}: 'api_key' must be a string")
        cleaned = val.strip()
        return cleaned or None

    if key == "cell":
        s = _check_str(val, key, source).lower()
        if s not in ("primitive", "conventional", "raw"):
            raise ConfigError(
                f"{source}: 'cell' must be 'primitive', 'conventional', or 'raw', got {val!r}"
            )
        return s

    if key == "output_format":
        s = _check_str(val, key, source).lower()
        if s not in ("poscar", "cif", "json"):
            raise ConfigError(
                f"{source}: 'output_format' must be 'poscar', 'cif', or 'json', got {val!r}"
            )
        return s

    if key == "limit":
        n = _check_int(val, key, source, min_val=1)
        if n > 1000:
            raise ConfigError(f"{source}: 'limit' must be <= 1000, got {val}")
        return n

    if key == "sort":
        s = _check_str(val, key, source).lower()
        if s not in ("ehull", "gap", "nsites", "eform"):
            raise ConfigError(
                f"{source}: 'sort' must be 'ehull', 'gap', 'nsites', or 'eform', got {val!r}"
            )
        return s

    if key == "wavelength":
        if isinstance(val, (int, float)) and not isinstance(val, bool):
            return _check_float(val, key, source, gt=0)
        return _check_str(val, key, source)

    if key in ("legend_cutoff", "fix_frac"):
        return _check_float(val, key, source, min_val=0.0, max_val=1.0)

    if key == "panel_by":
        s = _check_str(val, key, source).lower()
        if s not in VALID_PANEL_BY:
            raise ConfigError(
                f"{source}: 'panel_by' must be 'element' or 'orbital', got {val!r}"
            )
        return s

    if key == "tricolors":
        if not isinstance(val, list) or len(val) != 3:
            raise ConfigError(f"{source}: 'tricolors' must be a list of 3 colours, got {val!r}")
        try:
            return [normalize_color(c, "tricolor") for c in val]
        except ValueError as exc:
            raise ConfigError(f"{source}: {exc}") from None

    if key == "spin_cmap":
        return _check_str(val, key, source)

    if key in ("npoints", "layers"):
        return _check_int(val, key, source, min_val=1)

    if key in ("fix_layers", "top"):
        return _check_int(val, key, source, min_val=0)

    if key == "repeat":
        if not isinstance(val, (list, tuple)) or len(val) != 2:
            raise ConfigError(f"{source}: 'repeat' must be a 2-element list [nx, ny], got {val!r}")
        return [
            _check_int(val[0], "repeat[0]", source, min_val=1),
            _check_int(val[1], "repeat[1]", source, min_val=1),
        ]

    if key == "mode":
        s = _check_str(val, key, source).lower()
        if s not in VALID_KPATH_MODES:
            raise ConfigError(
                f"{source}: unknown k-path mode {val!r}. "
                f"Choose from: {', '.join(VALID_KPATH_MODES)}"
            )
        return s

    if key == "tol":
        return _check_float(val, key, source, min_val=0.0)

    if key in ("elev", "azim"):
        return _check_float(val, key, source)

    if key == "spacing":
        return _check_float(val, key, source, min_val=0.0)

    if key == "scheme":
        s = _check_str(val, key, source).lower()
        if s not in VALID_SCHEMES:
            raise ConfigError(f"{source}: 'scheme' must be 'gamma' or 'mp', got {val!r}")
        return "mp" if s.startswith("m") else "gamma"

    if key == "functional":
        return _check_str(val, key, source)

    if key == "overrides":
        if not isinstance(val, dict):
            raise ConfigError(f"{source}: 'potcar.overrides' must be a table of Element = POTCAR")
        out = {}
        for el, pot in val.items():
            out[_check_str(str(el), "potcar.overrides key", source)] = _check_str(
                pot, f"potcar.overrides.{el}", source
            )
        return out

    return val


def _canonicalize_negated_bools(mapping: dict[str, Any], source: str, scope: str):
    """Fold ``no_bold`` into ``bold`` and ``no_potcar`` into ``potcar``."""
    for pos, neg in (("bold", "no_bold"), ("potcar", "no_potcar")):
        if neg in mapping:
            neg_val = mapping.pop(neg)
            if pos in mapping and mapping[pos] == neg_val:
                raise ConfigError(
                    f"{source}: conflicting '{pos}' and '{neg}' settings in {scope}"
                )
            mapping.setdefault(pos, not neg_val)


# ── ValyteConfig container ───────────────────────────────────────────────────

class ValyteConfig:
    """Resolved Valyte configuration merged from zero or more config files."""

    def __init__(
        self,
        sources: list[str] | None = None,
        shared: dict[str, Any] | None = None,
        sections: dict[str, dict[str, Any]] | None = None,
        colors: dict[str, str] | None = None,
    ):
        self.sources: list[str] = list(sources or [])
        self.shared: dict[str, Any] = dict(shared or {})
        self.sections: dict[str, dict[str, Any]] = {
            k: dict(v) for k, v in (sections or {}).items()
        }
        self.colors: dict[str, str] = dict(colors or {})

    def for_command(self, command: str) -> dict[str, Any]:
        """Return effective config defaults for *command* (shared + section)."""
        allowed = COMMAND_KEYS.get(command, set())
        merged: dict[str, Any] = {}
        for k, v in self.shared.items():
            if k in allowed:
                merged[k] = v
        merged.update(self.sections.get(command, {}))
        return merged

    def get(self, command: str, key: str, fallback: Any = None) -> Any:
        """Look up a single setting for *command*, falling back to *fallback*."""
        section = self.sections.get(command, {})
        if key in section:
            return section[key]
        if key in self.shared and key in COMMAND_KEYS.get(command, set()):
            return self.shared[key]
        return fallback

    def potcar_settings(self) -> tuple[str | None, dict[str, str]]:
        """Return ``(functional_or_None, overrides_dict)`` for POTCAR generation."""
        sec = self.for_command("potcar")
        return sec.get("functional"), dict(sec.get("overrides", {}))

    def is_empty(self) -> bool:
        return not self.shared and not any(self.sections.values()) and not self.colors

    def merge_raw(self, raw: dict[str, Any], source: str, warn=None):
        """Validate and merge a parsed TOML dict from *source* on top of self."""
        if warn is None:
            warn = lambda msg: print(msg, file=sys.stderr)

        new_shared: dict[str, Any] = {}
        for raw_key, val in raw.items():
            key = _norm_key(raw_key)

            # Colour mapping section
            if key == "colors":
                if not isinstance(val, dict):
                    raise ConfigError(f"{source}: '[colors]' must be a table of series = colour")
                try:
                    self.colors.update(normalize_mapping(val))
                except ValueError as exc:
                    raise ConfigError(f"{source}: [colors]: {exc}") from None
                continue

            # Command section table
            if isinstance(val, dict):
                section_name = SECTION_ALIASES.get(key, key)
                if section_name not in COMMAND_KEYS:
                    warn(f"Warning: unknown config section [{raw_key}] in {source} (ignored)")
                    continue
                self._merge_section(section_name, val, source, warn)
                continue

            # Top-level shared key
            if key not in TOP_LEVEL_KEYS:
                warn(f"Warning: unknown config key '{raw_key}' in {source} (ignored)")
                continue
            new_shared[key] = _validate_value(key, val, source)

        _canonicalize_negated_bools(new_shared, source, "top-level config")
        self.shared.update(new_shared)

    def _merge_section(self, section_name: str, table: dict[str, Any], source: str, warn):
        allowed = COMMAND_KEYS[section_name]
        parsed: dict[str, Any] = {}

        for raw_key, val in table.items():
            key = _norm_key(raw_key)

            # Nested [band.kpt-gen] inside [band]
            if section_name == "band" and key in ("kpt_gen", "kpt-gen") and isinstance(val, dict):
                self._merge_section("band.kpt_gen", val, source, warn)
                continue

            if key not in allowed:
                warn(
                    f"Warning: unknown key '{raw_key}' in [{section_name}] "
                    f"of {source} (ignored)"
                )
                continue

            parsed[key] = _validate_value(key, val, source)

        _canonicalize_negated_bools(parsed, source, f"[{section_name}]")
        target = self.sections.setdefault(section_name, {})
        if "overrides" in parsed and "overrides" in target:
            merged_ov = dict(target["overrides"])
            merged_ov.update(parsed["overrides"])
            parsed["overrides"] = merged_ov
        target.update(parsed)

    def format_summary(self) -> str:
        """Render active config sources and settings for ``valyte config``."""
        lines = ["Valyte configuration", "═" * 20, ""]
        if self.sources:
            lines.append("  Active config files (lowest → highest precedence):")
            for path in self.sources:
                lines.append(f"    • {path}")
        else:
            lines.append("  Active config files: none (using built-in defaults)")
            lines.append(f"  Default global path: {default_config_path()}")
            lines.append("  Run 'valyte config init' to create a starter config file.")

        if not self.is_empty():
            lines.append("")
            if self.shared:
                lines.append("  [shared]")
                for k, v in sorted(self.shared.items()):
                    lines.append(f"    {k} = {v!r}")
            if self.colors:
                lines.append("  [colors]")
                for k, v in sorted(self.colors.items()):
                    lines.append(f"    {k} = {v!r}")
            for sec_name in sorted(self.sections):
                sec = self.sections[sec_name]
                if not sec:
                    continue
                display = "band.kpt-gen" if sec_name == "band.kpt_gen" else sec_name
                lines.append(f"  [{display}]")
                for k, v in sorted(sec.items()):
                    if k == "api_key" and isinstance(v, str) and v:
                        shown = f"***{v[-4:]}" if len(v) > 8 else "***"
                        lines.append(f"    {k} = {shown!r}")
                    else:
                        lines.append(f"    {k} = {v!r}")

        lines.append("")
        return "\n".join(lines)


def load_config(
    config_path: str | None = None,
    no_config: bool = False,
    cwd: str | None = None,
    warn=None,
) -> ValyteConfig:
    """Discover, parse, validate, and merge Valyte config file(s)."""
    cfg = ValyteConfig()
    if no_config:
        return cfg

    if config_path is not None:
        expanded = os.path.expanduser(config_path)
        if not os.path.isfile(expanded):
            raise ConfigError(f"Config file not found: {config_path}")
        files = [os.path.abspath(expanded)]
    else:
        files = find_config_files(cwd=cwd)

    for path in files:
        try:
            with open(path, "r", encoding="utf-8") as fh:
                text = fh.read()
        except OSError as exc:
            raise ConfigError(f"Could not read config file {path}: {exc}") from None
        raw = _loads_toml(text, source=path)
        cfg.merge_raw(raw, source=path, warn=warn)
        cfg.sources.append(path)

    return cfg


def init_config(
    path: str | None = None,
    local: bool = False,
    force: bool = False,
    cwd: str | None = None,
) -> str:
    """Write a commented starter config file and return its path."""
    if path:
        target = os.path.expanduser(path)
    elif local:
        target = local_config_path(cwd)
    else:
        target = default_config_path()

    if os.path.exists(target) and not force:
        raise FileExistsError(
            f"Config file already exists: {target} (pass --force to overwrite)"
        )

    parent = os.path.dirname(os.path.abspath(target))
    if parent:
        os.makedirs(parent, exist_ok=True)

    with open(target, "w", encoding="utf-8") as fh:
        fh.write(CONFIG_TEMPLATE)

    return target
