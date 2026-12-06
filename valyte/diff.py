"""Compare two crystal structures (e.g. POSCAR vs CONTCAR after relaxation)."""

from __future__ import annotations

import math
import os
from typing import Any

import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp.inputs import Poscar
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

# All 27 neighboring lattice translation shifts in {-1, 0, 1}^3 for exact MIC
# on arbitrary (including non-orthogonal / skewed) crystal lattices.
_MIC_SHIFTS = np.array(
    [(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)],
    dtype=float,
)


def _load_structure(path: str) -> Structure:
    """Load a crystal structure, falling back to POSCAR format for extensionless names."""
    try:
        return Structure.from_file(path)
    except ValueError:
        return Poscar.from_file(path).structure


def _resolve_structure_pair(
    first: str | None = None,
    second: str | None = None,
) -> tuple[str, str]:
    """Resolve CLI path arguments into ``(initial_path, final_path)``.

    Supported invocations:
      - ``()`` or ``(".",)``  → ``./POSCAR`` vs ``./CONTCAR``
      - ``(dir,)``            → ``<dir>/POSCAR`` vs ``<dir>/CONTCAR``
      - ``(file1, file2)``    → ``file1`` vs ``file2``
    """
    if first is None and second is None:
        base = "."
        p1, p2 = os.path.join(base, "POSCAR"), os.path.join(base, "CONTCAR")
    elif second is None:
        if os.path.isdir(first):
            p1 = os.path.join(first, "POSCAR")
            p2 = os.path.join(first, "CONTCAR")
        else:
            raise ValueError(
                f"Expected two structure files or a calculation directory, got single file: {first}"
            )
    else:
        p1, p2 = first, second

    if not os.path.isfile(p1):
        raise FileNotFoundError(f"Initial structure not found: {p1}")
    if not os.path.isfile(p2):
        raise FileNotFoundError(f"Final structure not found: {p2}")
    return p1, p2


def _species_list(structure: Structure) -> list[str]:
    """Return site species labels, handling disordered / partial-occupancy sites."""
    labels: list[str] = []
    for site in structure:
        if site.is_ordered:
            sp = site.specie
            labels.append(sp.symbol if hasattr(sp, "symbol") else str(sp))
        else:
            labels.append(site.species_string)
    return labels


def _atomic_weights(structure: Structure) -> np.ndarray:
    """Normalized atomic-mass weights for center-of-mass drift calculations."""
    weights: list[float] = []
    for site in structure:
        try:
            w = float(site.species.weight)
        except Exception:
            w = 0.0
        weights.append(w if math.isfinite(w) and w > 0 else 0.0)
    arr = np.asarray(weights, dtype=float)
    total = float(arr.sum())
    if total <= 0.0:
        return np.full(len(structure), 1.0 / len(structure), dtype=float)
    return arr / total


def _align_lattice(mat1: np.ndarray, mat2: np.ndarray) -> np.ndarray:
    """Rotate *mat2* into *mat1*'s Cartesian orientation via proper Kabsch alignment.

    Prevents averaging rotated representations of the same lattice (e.g.
    POSCAR vs upper-triangular CIF) from collapsing lattice vectors.
    """
    u, _, vt = np.linalg.svd(mat2.T @ mat1)
    det = float(np.linalg.det(u @ vt))
    rot = u @ np.diag([1.0, 1.0, 1.0 if det >= 0 else -1.0]) @ vt
    return mat2 @ rot


def _exact_mic(df: np.ndarray, matrix: np.ndarray) -> np.ndarray:
    """Exact minimum-image fractional displacements for general (skewed) lattices."""
    wrapped = df - np.round(df)
    candidates = wrapped[:, None, :] + _MIC_SHIFTS[None, :, :]  # (N, 27, 3)
    cart = candidates @ matrix                                   # (N, 27, 3)
    dist2 = np.einsum("ijk,ijk->ij", cart, cart)                 # (N, 27)
    best = np.argmin(dist2, axis=1)
    return candidates[np.arange(len(df)), best]


def _circular_com_shift(raw_df: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """Mass-weighted circular mean fractional shift on the periodic torus."""
    angles = 2.0 * np.pi * raw_df
    sin_mean = (weights[:, None] * np.sin(angles)).sum(axis=0)
    cos_mean = (weights[:, None] * np.cos(angles)).sum(axis=0)
    return np.where(
        np.hypot(sin_mean, cos_mean) > 1e-12,
        np.arctan2(sin_mean, cos_mean) / (2.0 * np.pi),
        0.0,
    )


def _symmetry_info(structure: Structure, symprec: float = 0.01) -> tuple[str, int] | None:
    try:
        sga = SpacegroupAnalyzer(structure, symprec=symprec)
        return sga.get_space_group_symbol(), int(sga.get_space_group_number())
    except Exception:
        return None


def _compute_bond_changes(
    s1: Structure,
    s2: Structure,
    f2_unwrapped: np.ndarray,
    cutoff: float | None = None,
) -> list[dict[str, Any]]:
    """Track first-shell nearest-neighbor bonds from *s1* to *s2* by pair/image.

    Uses *f2_unwrapped* (continuously unwrapped from ``s1.frac_coords``) so
    atoms crossing periodic cell boundaries never cause full-lattice bond jumps.
    """
    if len(s1) == 0 or len(s1) != len(s2) or _species_list(s1) != _species_list(s2):
        return []

    if cutoff is None:
        neighbors = s1.get_all_neighbors(3.5)
        if not any(neighbors):
            neighbors = s1.get_all_neighbors(5.0)
            if not any(neighbors):
                return []
    else:
        if not math.isfinite(cutoff) or cutoff < 0:
            raise ValueError(f"bond_cutoff must be a finite number >= 0, got {cutoff}")
        if cutoff == 0:
            return []
        neighbors = s1.get_all_neighbors(cutoff)
        if not any(neighbors):
            return []

    species = _species_list(s1)
    # Find shortest distance per canonical element pair (A <= B)
    pair_bonds: dict[tuple[str, str], list[tuple[int, int, tuple[int, int, int], float]]] = {}
    for i, nlist in enumerate(neighbors):
        for nb in nlist:
            j = int(nb.index)
            img = tuple(int(x) for x in nb.image)
            # Deduplicate undirected bonds: keep (i < j) or (i == j and img > (0,0,0))
            if j < i or (j == i and img <= (0, 0, 0)):
                continue
            d1 = float(nb.nn_distance)
            if d1 < 1e-6:
                continue
            pair = tuple(sorted((species[i], species[j])))
            pair_bonds.setdefault(pair, []).append((i, j, img, d1))

    if not pair_bonds:
        return []

    lat2 = s2.lattice
    summaries: list[dict[str, Any]] = []

    for pair in sorted(pair_bonds):
        bonds = pair_bonds[pair]
        d_min = min(b[3] for b in bonds)
        shell_max = d_min * 1.15 + 0.05
        first_shell = [b for b in bonds if b[3] <= shell_max]
        if not first_shell:
            continue

        d1_vals = []
        d2_vals = []
        for i, j, img, d1 in first_shell:
            df = (f2_unwrapped[j] + np.asarray(img, dtype=float)) - f2_unwrapped[i]
            d2 = float(np.linalg.norm(lat2.get_cartesian_coords(df)))
            d1_vals.append(d1)
            d2_vals.append(d2)

        a1 = np.asarray(d1_vals)
        a2 = np.asarray(d2_vals)
        deltas = a2 - a1
        mean1 = float(a1.mean())
        mean2 = float(a2.mean())
        summaries.append({
            "pair": f"{pair[0]}–{pair[1]}",
            "count": len(first_shell),
            "mean_initial": mean1,
            "mean_final": mean2,
            "mean_delta": mean2 - mean1,
            "mean_pct": (100.0 * (mean2 - mean1) / mean1) if mean1 > 0 else 0.0,
            "max_abs_delta": float(np.max(np.abs(deltas))),
        })

    return summaries


def compare_structures(
    first: str | None = None,
    second: str | None = None,
    symprec: float = 0.01,
    remove_drift: bool = False,
    bond_cutoff: float | None = None,
) -> dict[str, Any]:
    """Compare two crystal structures and return lattice, symmetry, and displacement data."""
    if bond_cutoff is not None and (not math.isfinite(bond_cutoff) or bond_cutoff < 0):
        raise ValueError(f"bond_cutoff must be a finite number >= 0, got {bond_cutoff}")

    path1, path2 = _resolve_structure_pair(first, second)
    s1 = _load_structure(path1)
    s2 = _load_structure(path2)

    lat1, lat2 = s1.lattice, s2.lattice
    lattice_diff = {
        "a": (lat1.a, lat2.a, lat2.a - lat1.a, 100.0 * (lat2.a - lat1.a) / lat1.a),
        "b": (lat1.b, lat2.b, lat2.b - lat1.b, 100.0 * (lat2.b - lat1.b) / lat1.b),
        "c": (lat1.c, lat2.c, lat2.c - lat1.c, 100.0 * (lat2.c - lat1.c) / lat1.c),
        "alpha": (lat1.alpha, lat2.alpha, lat2.alpha - lat1.alpha, None),
        "beta": (lat1.beta, lat2.beta, lat2.beta - lat1.beta, None),
        "gamma": (lat1.gamma, lat2.gamma, lat2.gamma - lat1.gamma, None),
        "volume": (lat1.volume, lat2.volume, lat2.volume - lat1.volume,
                   100.0 * (lat2.volume - lat1.volume) / lat1.volume),
    }

    spg1 = _symmetry_info(s1, symprec=symprec)
    spg2 = _symmetry_info(s2, symprec=symprec)

    sp1 = _species_list(s1)
    sp2 = _species_list(s2)
    sites_comparable = len(s1) == len(s2) and sp1 == sp2

    displacements: list[dict[str, Any]] = []
    per_species: dict[str, dict[str, float]] = {}
    drift_mag = 0.0
    max_disp = rms_disp = mean_disp = 0.0
    max_atom = None
    f2_unwrapped = s2.frac_coords

    if sites_comparable and len(s1) > 0:
        # Align lat2 into lat1's Cartesian frame before averaging so rotated
        # representations (e.g. POSCAR vs CIF) do not cancel lattice vectors.
        aligned_mat2 = _align_lattice(lat1.matrix, lat2.matrix)
        avg_matrix = 0.5 * (lat1.matrix + aligned_mat2)

        f1 = s1.frac_coords
        f2 = s2.frac_coords
        raw_df = f2 - f1

        weights = _atomic_weights(s1)
        df_com = _circular_com_shift(raw_df, weights)
        df_rel = _exact_mic(raw_df - df_com[None, :], avg_matrix)

        # Continuous final fractional coordinates for PBC-safe bond tracking
        f2_unwrapped = f1 + df_com[None, :] + df_rel

        # True mass-weighted COM drift vector in Cartesian coordinates
        df_com_exact = df_com + (weights[:, None] * df_rel).sum(axis=0)
        drift_vec = df_com_exact @ avg_matrix
        drift_mag = float(np.linalg.norm(drift_vec))

        if remove_drift:
            dr = df_rel @ avg_matrix
            dr = dr - (weights[:, None] * dr).sum(axis=0)
        else:
            df_mic = _exact_mic(raw_df, avg_matrix)
            dr = df_mic @ avg_matrix

        mags = np.linalg.norm(dr, axis=1)
        max_idx = int(np.argmax(mags))
        max_disp = float(mags[max_idx])
        rms_disp = float(np.sqrt(np.mean(mags ** 2)))
        mean_disp = float(np.mean(mags))
        max_atom = (max_idx + 1, sp1[max_idx])

        for idx in range(len(s1)):
            displacements.append({
                "index": idx + 1,
                "element": sp1[idx],
                "dx": float(dr[idx, 0]),
                "dy": float(dr[idx, 1]),
                "dz": float(dr[idx, 2]),
                "dr": float(mags[idx]),
            })

        # Per-species stats preserving input order
        seen_el: list[str] = []
        for el in sp1:
            if el not in seen_el:
                seen_el.append(el)
        for el in seen_el:
            el_mags = np.array([d["dr"] for d in displacements if d["element"] == el])
            per_species[el] = {
                "count": int(len(el_mags)),
                "max": float(el_mags.max()),
                "rms": float(np.sqrt(np.mean(el_mags ** 2))),
                "mean": float(el_mags.mean()),
            }

    bond_changes = (
        _compute_bond_changes(s1, s2, f2_unwrapped, cutoff=bond_cutoff)
        if sites_comparable
        else []
    )

    return {
        "initial_path": path1,
        "final_path": path2,
        "formula_initial": s1.composition.reduced_formula,
        "formula_final": s2.composition.reduced_formula,
        "natoms_initial": len(s1),
        "natoms_final": len(s2),
        "symmetry_initial": spg1,
        "symmetry_final": spg2,
        "lattice": lattice_diff,
        "sites_comparable": sites_comparable,
        "remove_drift": remove_drift,
        "drift_magnitude": drift_mag,
        "max_disp": max_disp,
        "rms_disp": rms_disp,
        "mean_disp": mean_disp,
        "max_atom": max_atom,
        "per_species": per_species,
        "displacements": displacements,
        "bonds": bond_changes,
    }


def _fmt_spg(spg: tuple[str, int] | None) -> str:
    if spg is None:
        return "unknown"
    return f"{spg[0]} (#{spg[1]})"


def print_diff_summary(
    result: dict[str, Any],
    top: int = 5,
    show_all: bool = False,
):
    """Print a clean terminal report comparing two structures."""
    print("Structure Diff")
    print("═" * 14)
    print()
    print(f"  Initial:      {result['initial_path']}  ({result['formula_initial']}, {result['natoms_initial']} atoms)")
    print(f"  Final:        {result['final_path']}  ({result['formula_final']}, {result['natoms_final']} atoms)")

    spg1, spg2 = result["symmetry_initial"], result["symmetry_final"]
    if spg1 == spg2:
        print(f"  Symmetry:     {_fmt_spg(spg1)}  (unchanged)")
    else:
        print(f"  Symmetry:     {_fmt_spg(spg1)}  →  {_fmt_spg(spg2)}")

    # Lattice table
    print()
    hdr = f"  {'Param':<8s}  {'Initial':>11s}  {'Final':>11s}  {'Δ':>11s}  {'Δ%':>8s}"
    print(hdr)
    print("  " + "─" * (len(hdr) - 2))
    rows = [
        ("a (Å)", "a"),
        ("b (Å)", "b"),
        ("c (Å)", "c"),
        ("α (°)", "alpha"),
        ("β (°)", "beta"),
        ("γ (°)", "gamma"),
        ("V (Å³)", "volume"),
    ]
    for label, key in rows:
        v1, v2, dv, pct = result["lattice"][key]
        pct_str = f"{pct:+7.2f}%" if pct is not None else "       —"
        print(f"  {label:<8s}  {v1:11.4f}  {v2:11.4f}  {dv:+11.4f}  {pct_str}")

    if not result["sites_comparable"]:
        print()
        print("  Note: atom counts or species ordering differ; per-atom displacements skipped.")
        print()
        return

    # Atomic displacements summary
    print()
    drift_note = " (COM drift removed)" if result["remove_drift"] else ""
    print(f"  Atomic displacements{drift_note}:")
    if result["max_atom"] is not None:
        idx, el = result["max_atom"]
        print(f"    Max |Δr|:   {result['max_disp']:.4f} Å   (Atom {idx}, {el})")
    print(f"    RMS |Δr|:   {result['rms_disp']:.4f} Å")
    print(f"    Mean |Δr|:  {result['mean_disp']:.4f} Å")
    if result["drift_magnitude"] > 1e-2 and not result["remove_drift"]:
        print(f"    COM drift:  {result['drift_magnitude']:.4f} Å   (pass --remove-drift to subtract)")

    if len(result["per_species"]) > 1:
        print()
        shdr = f"  {'Species':<8s}  {'Count':>5s}  {'Max |Δr| (Å)':>12s}  {'RMS |Δr| (Å)':>12s}"
        print(shdr)
        print("  " + "─" * (len(shdr) - 2))
        for el, st in result["per_species"].items():
            print(f"  {el:<8s}  {st['count']:5d}  {st['max']:12.4f}  {st['rms']:12.4f}")

    # Largest movers (or all atoms)
    disps = result["displacements"]
    if disps and (show_all or (top > 0 and result["max_disp"] > 1e-5)):
        ordered = disps if show_all else sorted(disps, key=lambda d: -d["dr"])[:top]
        section_label = "All atoms:" if show_all else f"Largest atomic displacements (top {len(ordered)}):"
        print()
        print(f"  {section_label}")
        ahdr = f"  {'Atom':>5s}  {'El':<4s}  {'Δx (Å)':>9s}  {'Δy (Å)':>9s}  {'Δz (Å)':>9s}  {'|Δr| (Å)':>9s}"
        print(ahdr)
        print("  " + "─" * (len(ahdr) - 2))
        for d in ordered:
            print(
                f"  {d['index']:5d}  {d['element']:<4s}  {d['dx']:+9.4f}  "
                f"{d['dy']:+9.4f}  {d['dz']:+9.4f}  {d['dr']:9.4f}"
            )

    # First-shell bond length changes
    if result["bonds"]:
        print()
        print("  Nearest-neighbor bonds:")
        bhdr = f"  {'Pair':<8s}  {'Bonds':>5s}  {'Initial (Å)':>11s}  {'Final (Å)':>11s}  {'Δd (Å)':>9s}  {'Δ%':>8s}"
        print(bhdr)
        print("  " + "─" * (len(bhdr) - 2))
        for b in result["bonds"]:
            print(
                f"  {b['pair']:<8s}  {b['count']:5d}  {b['mean_initial']:11.4f}  "
                f"{b['mean_final']:11.4f}  {b['mean_delta']:+9.4f}  {b['mean_pct']:+7.2f}%"
            )

    print()


def save_diff_dat(result: dict[str, Any], filepath: str = "valyte_diff.dat"):
    """Save per-atom displacements and summary header to a plain-text .dat file."""
    with open(filepath, "w", encoding="utf-8") as fh:
        fh.write("# Valyte Structure Diff\n")
        fh.write(f"# Initial: {result['initial_path']} ({result['formula_initial']})\n")
        fh.write(f"# Final:   {result['final_path']} ({result['formula_final']})\n")
        v1, v2, dv, vpct = result["lattice"]["volume"]
        fh.write(f"# Volume:  {v1:.4f} -> {v2:.4f} A^3 ({dv:+.4f}, {vpct:+.2f}%)\n")
        if result["sites_comparable"]:
            fh.write(f"# Max |dr| = {result['max_disp']:.6f} A, RMS |dr| = {result['rms_disp']:.6f} A\n")
            fh.write("#\n")
            fh.write(f"# {'Atom':>4s}  {'El':<4s}  {'dx(A)':>10s}  {'dy(A)':>10s}  {'dz(A)':>10s}  {'|dr|(A)':>10s}\n")
            for d in result["displacements"]:
                fh.write(
                    f"  {d['index']:4d}  {d['element']:<4s}  {d['dx']:+10.6f}  "
                    f"{d['dy']:+10.6f}  {d['dz']:+10.6f}  {d['dr']:10.6f}\n"
                )
        else:
            fh.write("# Per-atom displacements skipped (atom counts or species ordering differ)\n")
    print(f"Saved data: {filepath}")


def run_diff(
    first: str | None = None,
    second: str | None = None,
    symprec: float = 0.01,
    top: int = 5,
    show_all: bool = False,
    remove_drift: bool = False,
    bond_cutoff: float | None = None,
    save_data: bool = False,
    output: str = "valyte_diff.dat",
) -> dict[str, Any]:
    """Compare two structures, print the summary table, and optionally write a .dat file."""
    result = compare_structures(
        first=first,
        second=second,
        symprec=symprec,
        remove_drift=remove_drift,
        bond_cutoff=bond_cutoff,
    )
    print_diff_summary(result, top=top, show_all=show_all)
    if save_data:
        save_diff_dat(result, filepath=output)
    return result
