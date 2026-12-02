"""Surface slab generation from bulk crystal structures."""

from __future__ import annotations

import os
from typing import Any

import numpy as np
from pymatgen.core import Lattice, Structure
from pymatgen.core.surface import SlabGenerator
from pymatgen.io.vasp.inputs import Poscar
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer


def _ordered_species(structure: Structure) -> list[str]:
    """Return unique element symbols in order of first appearance."""
    seen: set[str] = set()
    ordered: list[str] = []
    for site in structure:
        sym = site.specie.symbol if hasattr(site.specie, "symbol") else str(site.specie)
        if sym not in seen:
            seen.add(sym)
            ordered.append(sym)
    return ordered


def _surface_normal(lattice: Lattice) -> np.ndarray:
    """Unit normal to the (a, b) surface plane oriented along +c."""
    a, b, c = lattice.matrix
    normal = np.cross(a, b)
    norm = np.linalg.norm(normal)
    if norm < 1e-12:
        raise ValueError("Degenerate surface lattice vectors a and b.")
    normal = normal / norm
    if np.dot(normal, c) < 0:
        normal = -normal
    return normal


def _site_heights(structure: Structure) -> np.ndarray:
    """Cartesian projection of every site along the surface normal."""
    normal = _surface_normal(structure.lattice)
    return np.array([float(np.dot(site.coords, normal)) for site in structure])


def group_z_layers(structure: Structure, tol: float = 0.25) -> list[list[int]]:
    """Group site indices into atomic layers ordered from bottom to top.

    Sites whose height along the surface normal lies within *tol* (Å) of a
    layer's running mean height are placed in the same layer.
    """
    if len(structure) == 0:
        return []
    heights = _site_heights(structure)
    order = np.argsort(heights)
    layers: list[list[Any]] = []
    for idx in order:
        z = float(heights[idx])
        if not layers or z - layers[-1][0] > tol:
            layers.append([z, [int(idx)]])
        else:
            layers[-1][1].append(int(idx))
            layers[-1][0] = float(np.mean(heights[layers[-1][1]]))
    return [idxs for _, idxs in layers]


def _layer_composition_label(structure: Structure, indices: list[int]) -> str:
    """Compact label for the species present in one surface layer."""
    counts: dict[str, int] = {}
    for idx in indices:
        sym = structure[idx].specie.symbol if hasattr(structure[idx].specie, "symbol") else str(structure[idx].specie)
        counts[sym] = counts.get(sym, 0) + 1
    parts = [f"{el}{n}" if n > 1 else el for el, n in sorted(counts.items())]
    return "".join(parts)


def _sort_slab_sites(structure: Structure, species_order: list[str]) -> Structure:
    """Group sites by species (matching bulk order), then ascending height."""
    rank = {sym: i for i, sym in enumerate(species_order)}
    heights = _site_heights(structure)

    def _key(idx: int):
        site = structure[idx]
        sym = site.specie.symbol if hasattr(site.specie, "symbol") else str(site.specie)
        return (rank.get(sym, len(rank)), float(heights[idx]))

    order = sorted(range(len(structure)), key=_key)
    return Structure(
        structure.lattice,
        [structure[i].specie for i in order],
        [structure[i].coords for i in order],
        coords_are_cartesian=True,
    )


def _set_exact_vacuum(structure: Structure, vacuum: float, center: bool = True) -> Structure:
    """Resize an orthogonal c vector so vacuum equals *vacuum* Å exactly."""
    heights = _site_heights(structure)
    z_min, z_max = float(heights.min()), float(heights.max())
    thickness = z_max - z_min
    new_c = thickness + vacuum

    mat = structure.lattice.matrix.copy()
    c_vec = mat[2]
    c_norm = float(np.linalg.norm(c_vec))
    c_unit = c_vec / c_norm
    mat[2] = c_unit * new_c
    new_lat = Lattice(mat)

    # Keep a small bottom offset when uncentered so floating-point noise never
    # wraps bottom-layer atoms across z = 0 to the top of the cell.
    target_min = (vacuum / 2.0) if center else min(0.5, vacuum / 4.0)
    dz = target_min - z_min
    coords = np.array([site.coords for site in structure]) + dz * c_unit
    return Structure(
        new_lat,
        [site.specie for site in structure],
        coords,
        coords_are_cartesian=True,
    )


def _shift_non_orthogonal(structure: Structure, center: bool) -> Structure:
    """Position a slab along a non-orthogonal c vector without changing the lattice."""
    if center or len(structure) == 0:
        return structure
    fcoords = structure.frac_coords.copy()
    min_fc = float(fcoords[:, 2].min())
    fcoords[:, 2] -= min_fc
    return Structure(
        structure.lattice,
        [site.specie for site in structure],
        fcoords,
        coords_are_cartesian=False,
    )


def _trim_to_layers(
    structure: Structure,
    nlayers: int,
    layer_tol: float,
    symmetrize: bool,
) -> tuple[Structure, bool]:
    """Trim *structure* to *nlayers* atomic layers.

    Returns ``(trimmed_structure, symmetry_warning)`` where ``symmetry_warning``
    is True if ``symmetrize=True`` was requested but *nlayers* cannot keep the
    top and bottom surface layer compositions identical.
    """
    layers = group_z_layers(structure, tol=layer_tol)
    if len(layers) < nlayers:
        raise ValueError(
            f"Requested {nlayers} layers, but only {len(layers)} were generated."
        )

    keep_layers = layers[:nlayers]
    sym_warning = False
    if symmetrize:
        top_a = _layer_composition_label(structure, keep_layers[-1])
        bot_a = _layer_composition_label(structure, keep_layers[0])
        if top_a != bot_a:
            alt_layers = layers[-nlayers:]
            top_b = _layer_composition_label(structure, alt_layers[-1])
            bot_b = _layer_composition_label(structure, alt_layers[0])
            if top_b == bot_b:
                keep_layers = alt_layers
            else:
                sym_warning = True

    keep_idxs = [idx for layer in keep_layers for idx in layer]
    trimmed = Structure(
        structure.lattice,
        [structure[i].specie for i in keep_idxs],
        [structure[i].coords for i in keep_idxs],
        coords_are_cartesian=True,
    )
    return trimmed, sym_warning


def _compute_selective_dynamics(
    structure: Structure,
    fix_layers: int | None = None,
    fix_frac: float | None = None,
    layer_tol: float = 0.25,
) -> tuple[list[list[bool]] | None, int]:
    """Build VASP Selective Dynamics flags (F F F for fixed, T T T for free)."""
    if fix_layers is None and fix_frac is None:
        return None, 0

    n_sites = len(structure)
    fixed: set[int] = set()

    if fix_layers is not None:
        if fix_layers < 0:
            raise ValueError(f"fix_layers must be >= 0, got {fix_layers}")
        layers = group_z_layers(structure, tol=layer_tol)
        if fix_layers > len(layers):
            raise ValueError(
                f"Cannot fix {fix_layers} layers: slab only has {len(layers)} layer(s)."
            )
        if fix_layers == 0:
            return None, 0
        for layer in layers[:fix_layers]:
            fixed.update(layer)
    elif fix_frac is not None:
        if not 0.0 <= fix_frac <= 1.0:
            raise ValueError(f"fix_frac must be between 0 and 1, got {fix_frac}")
        if fix_frac == 0.0:
            return None, 0
        heights = _site_heights(structure)
        z_min, z_max = float(heights.min()), float(heights.max())
        cutoff = z_min + fix_frac * (z_max - z_min) + 1e-6
        for idx, z in enumerate(heights):
            if z <= cutoff:
                fixed.add(idx)

    flags = [[False, False, False] if i in fixed else [True, True, True] for i in range(n_sites)]
    return flags, len(fixed)


def _generate_raw_slabs(
    bulk: Structure,
    miller_index: tuple[int, int, int],
    min_slab_size: float,
    vacuum: float,
    primitive: bool,
    symmetrize: bool,
):
    max_search = max(abs(x) for x in miller_index)
    gen = SlabGenerator(
        bulk,
        miller_index=miller_index,
        min_slab_size=min_slab_size,
        min_vacuum_size=max(vacuum, 10.0),
        lll_reduce=True,
        center_slab=True,
        in_unit_planes=False,
        primitive=primitive,
        max_normal_search=max_search,
        reorient_lattice=True,
    )
    slabs = gen.get_slabs(symmetrize=symmetrize)
    if not slabs:
        raise ValueError(
            f"No slab terminations could be generated for Miller index {miller_index}."
        )
    return slabs


def build_slabs(
    poscar_path: str = "POSCAR",
    miller_index: tuple[int, int, int] = (0, 0, 1),
    thickness: float = 10.0,
    layers: int | None = None,
    vacuum: float = 15.0,
    repeat: tuple[int, int] = (1, 1),
    fix_layers: int | None = None,
    fix_frac: float | None = None,
    symmetrize: bool = False,
    center: bool = True,
    orthogonal: bool = True,
    standardize: bool = True,
    primitive: bool = True,
    layer_tol: float = 0.25,
    symprec: float = 0.01,
) -> list[dict[str, Any]]:
    """Generate unique surface slab terminations from a bulk structure.

    Returns a list of metadata dicts, one per unique termination, each holding:
        ``index``, ``structure``, ``selective_dynamics``, ``n_fixed``,
        ``shift``, ``symmetric``, ``n_layers``, ``thickness``, ``vacuum``,
        ``area``, ``top_surface``, ``bottom_surface``, ``sym_warning``.
    """
    if not os.path.exists(poscar_path):
        raise FileNotFoundError(f"{poscar_path} not found")

    h, k, l = miller_index
    if h == 0 and k == 0 and l == 0:
        raise ValueError("Miller index (0, 0, 0) is invalid.")

    if vacuum <= 0:
        raise ValueError(f"vacuum must be positive, got {vacuum}")
    if layers is not None:
        if layers < 1:
            raise ValueError(f"layers must be >= 1, got {layers}")
    elif thickness <= 0:
        raise ValueError(f"thickness must be positive, got {thickness}")

    rx, ry = repeat
    if rx < 1 or ry < 1:
        raise ValueError(f"repeat must be positive integers, got {repeat}")
    if fix_layers is not None and fix_frac is not None:
        raise ValueError("Use either --fix-layers or --fix-frac, not both.")
    if layer_tol <= 0:
        raise ValueError(f"layer_tol must be positive, got {layer_tol}")

    structure = Structure.from_file(poscar_path)
    species_order = _ordered_species(structure)

    if standardize:
        try:
            sga = SpacegroupAnalyzer(structure, symprec=symprec)
            bulk = sga.get_conventional_standard_structure()
        except Exception:
            bulk = structure
    else:
        bulk = structure

    if layers is not None:
        d_hkl = bulk.lattice.d_hkl(miller_index)
        min_slab_size = max(layers * max(d_hkl, 2.5), 10.0)
    else:
        min_slab_size = float(thickness)

    raw_slabs = _generate_raw_slabs(
        bulk, miller_index, min_slab_size, vacuum, primitive, symmetrize
    )

    # If --layers was requested and any termination yielded fewer z-layers than
    # asked, rescale using the actual observed interlayer spacing and regenerate.
    if layers is not None:
        counts = []
        for raw in raw_slabs:
            sample = raw.get_orthogonal_c_slab() if orthogonal else raw
            counts.append((len(group_z_layers(sample, tol=layer_tol)), sample))
        min_count, sample = min(counts, key=lambda t: t[0])
        if min_count < layers:
            heights = _site_heights(sample)
            span = float(heights.max() - heights.min())
            avg_dz = span / max(min_count - 1, 1) if min_count > 1 else max(d_hkl, 3.0)
            min_slab_size = max(min_slab_size * 2.0, (layers + 2) * avg_dz)
            raw_slabs = _generate_raw_slabs(
                bulk, miller_index, min_slab_size, vacuum, primitive, symmetrize
            )

    results: list[dict[str, Any]] = []
    for idx, raw in enumerate(raw_slabs):
        is_sym = bool(raw.is_symmetric())
        shift = float(raw.shift)

        slab_struct: Structure = raw.get_orthogonal_c_slab() if orthogonal else raw.copy()
        sym_warning = False

        if layers is not None:
            slab_struct, sym_warning = _trim_to_layers(
                slab_struct, layers, layer_tol=layer_tol, symmetrize=symmetrize
            )

        if orthogonal:
            slab_struct = _set_exact_vacuum(slab_struct, vacuum=vacuum, center=center)
        else:
            slab_struct = _shift_non_orthogonal(slab_struct, center=center)

        if rx > 1 or ry > 1:
            slab_struct.make_supercell([rx, ry, 1])

        slab_struct = _sort_slab_sites(slab_struct, species_order)

        z_layers = group_z_layers(slab_struct, tol=layer_tol)
        top_surf = _layer_composition_label(slab_struct, z_layers[-1]) if z_layers else ""
        bot_surf = _layer_composition_label(slab_struct, z_layers[0]) if z_layers else ""

        if layers is not None and symmetrize:
            is_sym = top_surf == bot_surf

        sd, n_fixed = _compute_selective_dynamics(
            slab_struct, fix_layers=fix_layers, fix_frac=fix_frac, layer_tol=layer_tol
        )

        heights = _site_heights(slab_struct)
        actual_thick = float(heights.max() - heights.min()) if len(heights) else 0.0
        c_proj = float(abs(np.dot(slab_struct.lattice.matrix[2], _surface_normal(slab_struct.lattice))))
        actual_vac = max(0.0, c_proj - actual_thick)
        area = float(np.linalg.norm(np.cross(slab_struct.lattice.matrix[0], slab_struct.lattice.matrix[1])))

        results.append({
            "index": idx,
            "structure": slab_struct,
            "selective_dynamics": sd,
            "n_fixed": n_fixed,
            "shift": shift,
            "symmetric": is_sym,
            "n_layers": len(z_layers),
            "thickness": actual_thick,
            "vacuum": actual_vac,
            "area": area,
            "top_surface": top_surf,
            "bottom_surface": bot_surf,
            "sym_warning": sym_warning,
        })

    return results


def _output_path_for_index(output: str, idx: int) -> str:
    stem, ext = os.path.splitext(output)
    if ext:
        return f"{stem}_{idx}{ext}"
    return f"{output}_{idx}"


def _write_slab_poscar(entry: dict[str, Any], miller_index: tuple[int, int, int], path: str):
    h, k, l = miller_index
    struct = entry["structure"]
    comment = (
        f"Valyte ({h} {k} {l}) slab | {struct.composition.reduced_formula} | "
        f"{entry['n_layers']} layers | vac={entry['vacuum']:.2f} A"
    )
    poscar = Poscar(struct, comment=comment, selective_dynamics=entry["selective_dynamics"])
    poscar.write_file(path)


def print_terminations_table(
    slabs: list[dict[str, Any]],
    miller_index: tuple[int, int, int],
    bulk_formula: str | None = None,
):
    """Print a compact summary table of generated surface terminations."""
    h, k, l = miller_index
    title = f"Slab ({h} {k} {l})" + (f" — {bulk_formula}" if bulk_formula else "")
    print(title)
    print("═" * len(title))
    print()
    hdr = (
        f"  {'#':>2s}  {'Shift':>6s}  {'Formula':<12s}  {'Atoms':>5s}  "
        f"{'Layers':>6s}  {'Thick (Å)':>9s}  {'Vac (Å)':>7s}  {'Sym':>3s}  {'Top / Bottom'}"
    )
    print(hdr)
    print("  " + "─" * (len(hdr) - 2))
    for s in slabs:
        formula = s["structure"].composition.reduced_formula
        sym_str = "yes" if s["symmetric"] else "no"
        faces = f"{s['top_surface']} / {s['bottom_surface']}"
        print(
            f"  {s['index']:2d}  {s['shift']:6.3f}  {formula:<12s}  "
            f"{len(s['structure']):5d}  {s['n_layers']:6d}  {s['thickness']:9.2f}  "
            f"{s['vacuum']:7.2f}  {sym_str:>3s}  {faces}"
        )
    print()


def create_slab(
    poscar_path: str = "POSCAR",
    miller_index: tuple[int, int, int] = (0, 0, 1),
    output: str = "POSCAR_slab",
    thickness: float = 10.0,
    layers: int | None = None,
    vacuum: float = 15.0,
    repeat: tuple[int, int] = (1, 1),
    fix_layers: int | None = None,
    fix_frac: float | None = None,
    symmetrize: bool = False,
    center: bool = True,
    orthogonal: bool = True,
    standardize: bool = True,
    primitive: bool = True,
    termination: int = 0,
    write_all: bool = False,
    list_only: bool = False,
    layer_tol: float = 0.25,
    symprec: float = 0.01,
) -> list[str]:
    """Build surface slab(s) from a POSCAR, print a summary, and write POSCAR file(s)."""
    slabs = build_slabs(
        poscar_path=poscar_path,
        miller_index=miller_index,
        thickness=thickness,
        layers=layers,
        vacuum=vacuum,
        repeat=repeat,
        fix_layers=fix_layers,
        fix_frac=fix_frac,
        symmetrize=symmetrize,
        center=center,
        orthogonal=orthogonal,
        standardize=standardize,
        primitive=primitive,
        layer_tol=layer_tol,
        symprec=symprec,
    )

    bulk_formula = Structure.from_file(poscar_path).composition.reduced_formula
    print_terminations_table(slabs, miller_index, bulk_formula=bulk_formula)

    if list_only:
        return []

    if write_all:
        selected = slabs
    else:
        if termination < 0 or termination >= len(slabs):
            raise ValueError(
                f"Termination index {termination} out of range "
                f"(found {len(slabs)} termination(s): 0..{len(slabs) - 1})."
            )
        selected = [slabs[termination]]

    written: list[str] = []
    for entry in selected:
        out_path = _output_path_for_index(output, entry["index"]) if (write_all and len(slabs) > 1) else output
        _write_slab_poscar(entry, miller_index, out_path)
        written.append(out_path)

        struct = entry["structure"]
        lat = struct.lattice
        fixed_note = (
            f", {entry['n_fixed']}/{len(struct)} atoms fixed (Selective dynamics)"
            if entry["n_fixed"] > 0
            else ""
        )
        print(
            f"Wrote {out_path} ({len(struct)} atoms, area={entry['area']:.2f} Å², "
            f"a={lat.a:.2f} Å, b={lat.b:.2f} Å, c={lat.c:.2f} Å{fixed_note})"
        )
        if entry["n_fixed"] == len(struct) and entry["n_fixed"] > 0:
            print("Warning: all atoms in the slab are fixed (nothing left free to relax).")
        if entry["sym_warning"]:
            print(
                f"Warning: {entry['n_layers']} layers cannot preserve identical top/bottom "
                "terminations; try an adjacent layer count or use --thickness."
            )

    if not write_all and len(slabs) > 1:
        others = ", ".join(str(s["index"]) for s in slabs if s["index"] != termination)
        print(
            f"Note: {len(slabs)} unique terminations found. "
            f"Use --termination <N> ({others}) or --all to write the others."
        )

    return written
