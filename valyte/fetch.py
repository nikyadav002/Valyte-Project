"""Fetch crystal structures from the Materials Project REST API (v2)."""

from __future__ import annotations

import gzip
import json
import math
import os
import re
import urllib.error
import urllib.parse
import urllib.request
from typing import Any

from pymatgen.core import Structure
from pymatgen.io.vasp.inputs import Poscar
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from valyte import __version__

MP_API_BASE = "https://api.materialsproject.org/materials/summary/"
MP_API_DOCS_URL = "https://next-gen.materialsproject.org/api"

VALID_CELLS = ("primitive", "conventional", "raw")
VALID_OUTPUT_FORMATS = ("poscar", "cif", "json")
VALID_SORT_FIELDS = {
    "ehull": "energy_above_hull",
    "gap": "band_gap",
    "nsites": "nsites",
    "eform": "formation_energy_per_atom",
}

_MP_ID_RE = re.compile(r"^(?:mp|mvc)-\d+$", re.IGNORECASE)
_META_FIELDS = (
    "material_id",
    "formula_pretty",
    "symmetry",
    "nsites",
    "volume",
    "energy_above_hull",
    "formation_energy_per_atom",
    "band_gap",
    "is_stable",
    "theoretical",
)


def resolve_api_key(
    cli_key: str | None = None,
    config_key: str | None = None,
) -> str:
    """Resolve a Materials Project API key without printing or logging its value.

    Precedence (highest to lowest):
      1. Explicit ``cli_key`` (``--api-key``)
      2. ``MP_API_KEY`` environment variable
      3. ``PMG_MAPI_KEY`` environment variable
      4. Valyte user config (``[fetch].api_key``)
      5. Pymatgen settings (``PMG_MAPI_KEY`` in ``~/.pmgrc.yaml``)
    """
    candidates = [
        cli_key,
        os.environ.get("MP_API_KEY"),
        os.environ.get("PMG_MAPI_KEY"),
        config_key,
    ]
    for candidate in candidates:
        if candidate and str(candidate).strip():
            return str(candidate).strip()

    try:
        from pymatgen.core import SETTINGS

        pmg_key = SETTINGS.get("PMG_MAPI_KEY")
        if pmg_key and str(pmg_key).strip():
            return str(pmg_key).strip()
    except Exception:
        pass

    raise ValueError(
        "No Materials Project API key found.\n"
        f"Get a free API key at {MP_API_DOCS_URL} and set it with:\n"
        "  export MP_API_KEY=\"your_api_key\"\n"
        "or add `api_key` under `[fetch]` in ~/.config/valyte/config.toml "
        "(or `PMG_MAPI_KEY` in ~/.pmgrc.yaml)."
    )


def classify_queries(queries: list[str]) -> tuple[str, list[str]]:
    """Classify CLI query token(s) as ``'ids'``, ``'chemsys'``, or ``'formula'``."""
    cleaned = [q.strip() for q in queries if q and q.strip()]
    if not cleaned:
        raise ValueError("Provide a Materials Project ID (e.g. mp-149), formula (e.g. SrTiO3), or chemical system (e.g. Fe-O).")

    is_id = [bool(_MP_ID_RE.match(q)) for q in cleaned]
    if all(is_id):
        return "ids", [q.lower() for q in cleaned]
    if any(is_id):
        raise ValueError("Cannot mix Materials Project IDs with formulas or chemical systems in one query.")
    if len(cleaned) > 1:
        raise ValueError("Pass a single formula or chemical system, or multiple Materials Project IDs.")

    token = cleaned[0]
    if "-" in token:
        parts = [p.strip() for p in token.split("-") if p.strip()]
        if len(parts) < 2:
            raise ValueError(f"Invalid chemical system {token!r}; expected e.g. 'Fe-O'.")
        canon = "-".join(sorted(p[0].upper() + p[1:].lower() for p in parts))
        return "chemsys", [canon]

    return "formula", [token]


def _request_mp_summary(
    params: dict[str, str],
    api_key: str,
    timeout: float = 30.0,
) -> list[dict[str, Any]]:
    """Perform a GET request against the Materials Project summary endpoint."""
    if not math.isfinite(timeout) or timeout <= 0:
        raise ValueError(f"timeout must be a positive number, got {timeout}")

    url = f"{MP_API_BASE}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(
        url,
        headers={
            "X-API-KEY": api_key,
            "Accept": "application/json",
            "Accept-Encoding": "gzip",
            "User-Agent": f"valyte/{__version__}",
        },
        method="GET",
    )

    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            raw = resp.read()
            encoding = (resp.headers.get("Content-Encoding") or "").lower()
            if "gzip" in encoding:
                raw = gzip.decompress(raw)
    except urllib.error.HTTPError as exc:
        body_text = ""
        try:
            err_bytes = exc.read()
            if err_bytes[:2] == b"\x1f\x8b":
                err_bytes = gzip.decompress(err_bytes)
            body_text = err_bytes.decode("utf-8", errors="replace").strip()
        except Exception:
            pass

        if exc.code in (401, 403):
            raise RuntimeError(
                f"Materials Project authentication failed (HTTP {exc.code}). "
                f"Verify your API key at {MP_API_DOCS_URL}."
            ) from None
        if exc.code == 404:
            return []
        if exc.code == 429:
            raise RuntimeError(
                "Materials Project rate limit exceeded (HTTP 429). Wait a moment and retry."
            ) from None

        detail = ""
        if body_text:
            try:
                parsed = json.loads(body_text)
                detail = f": {parsed.get('detail', body_text)}"
            except Exception:
                detail = f": {body_text[:200]}"
        raise RuntimeError(f"Materials Project API error (HTTP {exc.code}){detail}") from None
    except urllib.error.URLError as exc:
        raise RuntimeError(f"Could not reach Materials Project API: {exc.reason}") from None
    except TimeoutError:
        raise RuntimeError(f"Materials Project API request timed out after {timeout:g} s.") from None

    try:
        payload = json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise RuntimeError(f"Invalid JSON response from Materials Project API: {exc}") from None

    data = payload.get("data")
    if not isinstance(data, list):
        raise RuntimeError("Unexpected response format from Materials Project API.")
    return data


def query_materials(
    queries: list[str],
    api_key: str,
    include_structure: bool = True,
    limit: int = 10,
    stable_only: bool = False,
    experimental_only: bool = False,
    ehull_max: float | None = None,
    sort_by: str = "ehull",
    timeout: float = 30.0,
) -> tuple[str, list[dict[str, Any]]]:
    """Query the Materials Project summary API and return ``(query_kind, docs)``."""
    kind, tokens = classify_queries(queries)

    if isinstance(limit, bool) or not isinstance(limit, int) or limit < 1 or limit > 1000:
        raise ValueError(f"limit must be an integer between 1 and 1000, got {limit}")
    if sort_by not in VALID_SORT_FIELDS:
        raise ValueError(
            f"Unknown sort field {sort_by!r}. Choose from: {', '.join(VALID_SORT_FIELDS)}"
        )
    if ehull_max is not None and (not math.isfinite(ehull_max) or ehull_max < 0):
        raise ValueError(f"ehull_max must be a finite number >= 0, got {ehull_max}")

    fields = list(_META_FIELDS)
    if include_structure:
        fields.append("structure")

    params: dict[str, str] = {"_fields": ",".join(fields)}

    if kind == "ids":
        params["material_ids"] = ",".join(tokens)
        params["_per_page"] = str(max(limit, len(tokens)))
    elif kind == "chemsys":
        params["chemsys"] = tokens[0]
        params["_per_page"] = str(limit)
        params["_sort_fields"] = VALID_SORT_FIELDS[sort_by]
    else:
        params["formula"] = tokens[0]
        params["_per_page"] = str(limit)
        params["_sort_fields"] = VALID_SORT_FIELDS[sort_by]

    if stable_only:
        params["is_stable"] = "true"
    if experimental_only:
        params["theoretical"] = "false"
    if ehull_max is not None:
        params["energy_above_hull_max"] = f"{ehull_max:g}"

    docs = _request_mp_summary(params, api_key=api_key, timeout=timeout)

    if kind == "ids":
        # Preserve the order the user listed the MP IDs
        order = {mp_id: idx for idx, mp_id in enumerate(tokens)}
        docs.sort(key=lambda d: order.get(str(d.get("material_id", "")).lower(), len(order)))
    else:
        sort_key = VALID_SORT_FIELDS[sort_by]
        docs.sort(
            key=lambda d: (
                d.get(sort_key) is None,
                d.get(sort_key) if d.get(sort_key) is not None else float("inf"),
                str(d.get("material_id", "")),
            )
        )

    return kind, docs


def _convert_cell(structure: Structure, cell: str, symprec: float = 0.01) -> Structure:
    cell = (cell or "primitive").lower()
    if cell not in VALID_CELLS:
        raise ValueError(f"Unknown cell type {cell!r}. Choose from: {', '.join(VALID_CELLS)}")
    if cell == "raw":
        return structure
    try:
        sga = SpacegroupAnalyzer(structure, symprec=symprec)
        if cell == "conventional":
            return sga.get_conventional_standard_structure()
        return sga.get_primitive_standard_structure()
    except Exception:
        return structure


def _infer_output_format(output: str, explicit_fmt: str | None) -> str:
    if explicit_fmt:
        fmt = explicit_fmt.strip().lower()
        if fmt not in VALID_OUTPUT_FORMATS:
            raise ValueError(
                f"Unknown output format {explicit_fmt!r}. "
                f"Choose from: {', '.join(VALID_OUTPUT_FORMATS)}"
            )
        return fmt
    ext = os.path.splitext(output)[1].lower()
    if ext == ".cif":
        return "cif"
    if ext == ".json":
        return "json"
    return "poscar"


def _apply_structure_ext(output: str, explicit_fmt: str | None) -> str:
    if not explicit_fmt:
        return output
    fmt = explicit_fmt.strip().lower()
    stem, ext = os.path.splitext(output)
    known = {".cif", ".json", ".vasp"}
    base = stem if ext.lower() in known else output
    if fmt == "cif":
        return f"{base}.cif"
    if fmt == "json":
        return f"{base}.json"
    return output


def _output_path_for_id(base_output: str, material_id: str, multiple: bool) -> str:
    if not multiple:
        return base_output
    stem, ext = os.path.splitext(base_output)
    if ext:
        return f"{stem}_{material_id}{ext}"
    return f"{base_output}_{material_id}"


def _write_structure(
    structure: Structure,
    path: str,
    fmt: str,
    doc: dict[str, Any],
    force: bool = False,
):
    if os.path.exists(path) and not force:
        raise FileExistsError(f"Output file already exists: {path} (pass --force to overwrite)")

    parent = os.path.dirname(os.path.abspath(path))
    if parent:
        os.makedirs(parent, exist_ok=True)

    sorted_struct = structure.get_sorted_structure()
    if fmt == "cif":
        sorted_struct.to(filename=path, fmt="cif")
    elif fmt == "json":
        sorted_struct.to(filename=path, fmt="json")
    else:
        mp_id = doc.get("material_id", "")
        formula = doc.get("formula_pretty", sorted_struct.composition.reduced_formula)
        sym = doc.get("symmetry") or {}
        spg = sym.get("symbol", "")
        comment = f"Valyte fetch | {mp_id} | {formula}" + (f" | {spg}" if spg else "")
        Poscar(sorted_struct, comment=comment).write_file(path)


def print_materials_table(docs: list[dict[str, Any]], query_label: str, sort_by: str):
    """Print a compact summary table of matching Materials Project entries."""
    title = f"Materials Project — {query_label}"
    print(title)
    print("═" * len(title))
    print(f"  Matches: {len(docs)} (sorted by {sort_by})")
    print()
    hdr = (
        f"  {'ID':<11s}  {'Formula':<12s}  {'Space Group':<18s}  "
        f"{'Sites':>5s}  {'E_hull (eV/at)':>14s}  {'Gap (eV)':>8s}  {'Exp?':>4s}"
    )
    print(hdr)
    print("  " + "─" * (len(hdr) - 2))
    for doc in docs:
        mp_id = str(doc.get("material_id", "—"))
        formula = str(doc.get("formula_pretty", "—"))
        sym = doc.get("symmetry") or {}
        symbol = sym.get("symbol")
        number = sym.get("number")
        spg = f"{symbol} (#{number})" if symbol and number else (symbol or "—")
        nsites = doc.get("nsites")
        sites_str = f"{int(nsites):5d}" if nsites is not None else "    —"
        ehull = doc.get("energy_above_hull")
        ehull_str = f"{float(ehull):14.3f}" if ehull is not None else "             —"
        gap = doc.get("band_gap")
        gap_str = f"{float(gap):8.3f}" if gap is not None else "       —"
        theo = doc.get("theoretical")
        exp_str = "yes" if theo is False else ("no" if theo is True else "—")
        print(
            f"  {mp_id:<11s}  {formula:<12s}  {spg:<18s}  "
            f"{sites_str}  {ehull_str}  {gap_str}  {exp_str:>4s}"
        )
    print()


def fetch_materials(
    queries: list[str],
    output: str = "POSCAR",
    output_format: str | None = None,
    cell: str = "primitive",
    list_only: bool = False,
    write_all: bool = False,
    limit: int = 10,
    stable_only: bool = False,
    experimental_only: bool = False,
    ehull_max: float | None = None,
    sort_by: str = "ehull",
    symprec: float = 0.01,
    force: bool = False,
    api_key: str | None = None,
    config_api_key: str | None = None,
    timeout: float = 30.0,
) -> list[str]:
    """Fetch structure(s) from Materials Project, print metadata, and write file(s)."""
    fmt = _infer_output_format(output, output_format)
    base_output = _apply_structure_ext(output, output_format)
    cell_norm = (cell or "primitive").lower()
    if cell_norm not in VALID_CELLS:
        raise ValueError(f"Unknown cell type {cell!r}. Choose from: {', '.join(VALID_CELLS)}")

    key = resolve_api_key(cli_key=api_key, config_key=config_api_key)
    kind, docs = query_materials(
        queries=queries,
        api_key=key,
        include_structure=not list_only,
        limit=limit,
        stable_only=stable_only,
        experimental_only=experimental_only,
        ehull_max=ehull_max,
        sort_by=sort_by,
        timeout=timeout,
    )

    query_label = ", ".join(q.strip() for q in queries if q.strip())
    if not docs:
        raise ValueError(f"No Materials Project entries found matching: {query_label}")

    print_materials_table(docs, query_label=query_label, sort_by=sort_by)

    if kind == "ids":
        returned_ids = {str(d.get("material_id", "")).lower() for d in docs}
        missing = [q.strip().lower() for q in queries if q.strip().lower() not in returned_ids]
        if missing:
            print(f"Warning: ID(s) not found: {', '.join(missing)}")

    if list_only:
        return []

    if kind == "ids" or write_all:
        selected = docs
    else:
        selected = [docs[0]]

    multiple = len(selected) > 1
    if not force:
        existing = [
            _output_path_for_id(base_output, str(doc.get("material_id", "unknown")), multiple=multiple)
            for doc in selected
            if doc.get("structure")
        ]
        clashes = [p for p in existing if os.path.exists(p)]
        if clashes:
            raise FileExistsError(
                f"Output file(s) already exist: {', '.join(clashes)} (pass --force to overwrite)"
            )

    written: list[str] = []
    for doc in selected:
        raw_struct = doc.get("structure")
        mp_id = str(doc.get("material_id", "unknown"))
        if not raw_struct:
            print(f"Warning: {mp_id} has no structure data; skipped.")
            continue

        struct = Structure.from_dict(raw_struct)
        struct = _convert_cell(struct, cell=cell_norm, symprec=symprec)
        out_path = _output_path_for_id(base_output, mp_id, multiple=multiple)
        _write_structure(struct, out_path, fmt=fmt, doc=doc, force=force)
        written.append(out_path)

        lat = struct.lattice
        formula = doc.get("formula_pretty", struct.composition.reduced_formula)
        print(
            f"Wrote {out_path} ({mp_id}, {formula}, {cell_norm}, {len(struct)} atoms, "
            f"a={lat.a:.2f} Å, b={lat.b:.2f} Å, c={lat.c:.2f} Å)"
        )

    if kind != "ids" and not write_all and len(docs) > 1:
        print(
            f"Note: wrote lowest-{sort_by} entry ({docs[0].get('material_id')}). "
            "Pass a specific mp-ID, --list to browse, or --all to write all matches."
        )

    return written
