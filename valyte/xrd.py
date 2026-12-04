"""Powder X-ray diffraction (XRD) simulation and plotting."""

from __future__ import annotations

import os
from typing import Any

import matplotlib as mpl
mpl.use("agg")
mpl.rcParams["axes.unicode_minus"] = False
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator
import numpy as np
from pymatgen.analysis.diffraction.xrd import WAVELENGTHS, XRDCalculator
from pymatgen.core import Structure
from pymatgen.io.vasp.inputs import Poscar
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from valyte.dos_plot import gradient_fill
from valyte.style import apply_style, finish_figure, font_scale, get_font_weight

VALID_PROFILES = ("voigt", "gaussian", "lorentzian", "sticks")

_WAVELENGTH_LOOKUP = {k.lower(): k for k in WAVELENGTHS}

_RADIATION_LABELS = {
    "CuKa": ("Cu Kα", r"Cu K$\alpha$"),
    "CuKa1": ("Cu Kα1", r"Cu K$\alpha_1$"),
    "CuKa2": ("Cu Kα2", r"Cu K$\alpha_2$"),
    "CuKb1": ("Cu Kβ1", r"Cu K$\beta_1$"),
    "MoKa": ("Mo Kα", r"Mo K$\alpha$"),
    "MoKa1": ("Mo Kα1", r"Mo K$\alpha_1$"),
    "MoKa2": ("Mo Kα2", r"Mo K$\alpha_2$"),
    "MoKb1": ("Mo Kβ1", r"Mo K$\beta_1$"),
    "CoKa": ("Co Kα", r"Co K$\alpha$"),
    "CoKa1": ("Co Kα1", r"Co K$\alpha_1$"),
    "CoKa2": ("Co Kα2", r"Co K$\alpha_2$"),
    "CoKb1": ("Co Kβ1", r"Co K$\beta_1$"),
    "FeKa": ("Fe Kα", r"Fe K$\alpha$"),
    "FeKa1": ("Fe Kα1", r"Fe K$\alpha_1$"),
    "FeKa2": ("Fe Kα2", r"Fe K$\alpha_2$"),
    "FeKb1": ("Fe Kβ1", r"Fe K$\beta_1$"),
    "CrKa": ("Cr Kα", r"Cr K$\alpha$"),
    "CrKa1": ("Cr Kα1", r"Cr K$\alpha_1$"),
    "CrKa2": ("Cr Kα2", r"Cr K$\alpha_2$"),
    "CrKb1": ("Cr Kβ1", r"Cr K$\beta_1$"),
    "AgKa": ("Ag Kα", r"Ag K$\alpha$"),
    "AgKa1": ("Ag Kα1", r"Ag K$\alpha_1$"),
    "AgKa2": ("Ag Kα2", r"Ag K$\alpha_2$"),
    "AgKb1": ("Ag Kβ1", r"Ag K$\beta_1$"),
}


def _load_structure(path: str) -> Structure:
    """Load a crystal structure, falling back to POSCAR for extensionless filenames."""
    if not os.path.isfile(path):
        raise FileNotFoundError(f"Structure file not found: {path}")
    try:
        return Structure.from_file(path)
    except ValueError:
        return Poscar.from_file(path).structure


def resolve_wavelength(value: str | float = "CuKa") -> tuple[str | float, float, str, str]:
    """Resolve a radiation name (e.g. 'CuKa') or numeric wavelength in Å.

    Returns ``(calc_arg, wavelength_ang, terminal_label, plot_label)``.
    """
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        wl = float(value)
        if wl <= 0:
            raise ValueError(f"Wavelength must be positive, got {value}")
        return wl, wl, f"λ = {wl:.4f} Å", rf"$\lambda$ = {wl:.4f} Å"

    text = str(value).strip()
    if text.lower() in _WAVELENGTH_LOOKUP:
        canon = _WAVELENGTH_LOOKUP[text.lower()]
        wl = float(WAVELENGTHS[canon])
        term_name, plot_name = _RADIATION_LABELS.get(canon, (canon, canon))
        return (
            canon,
            wl,
            f"{term_name} (λ = {wl:.4f} Å)",
            rf"{plot_name} ($\lambda$ = {wl:.4f} Å)",
        )

    try:
        wl = float(text)
    except ValueError:
        known = ", ".join(sorted(WAVELENGTHS))
        raise ValueError(
            f"Unknown wavelength {value!r}. Pass a positive number in Å "
            f"or one of: {known}"
        ) from None

    if wl <= 0:
        raise ValueError(f"Wavelength must be positive, got {value}")
    return wl, wl, f"λ = {wl:.4f} Å", rf"$\lambda$ = {wl:.4f} Å"


def format_hkl_plain(hkl: tuple[int, ...]) -> str:
    """Format a Miller index tuple as plain text, e.g. '(111)' or '(1 0 -1 1)'."""
    if all(0 <= idx <= 9 for idx in hkl):
        return "(" + "".join(str(idx) for idx in hkl) + ")"
    return "(" + " ".join(str(idx) for idx in hkl) + ")"


def format_hkl_plot(hkl: tuple[int, ...], bold: bool = True) -> str:
    """Format a Miller index tuple for Matplotlib annotations (with overbars for negatives)."""
    has_neg = any(idx < 0 for idx in hkl)
    need_space = any(abs(idx) >= 10 for idx in hkl)
    if not has_neg:
        return format_hkl_plain(hkl)
    sep = r"\," if need_space else ""
    parts = [f"\\bar{{{abs(idx)}}}" if idx < 0 else str(idx) for idx in hkl]
    inner = sep.join(parts)
    if bold:
        return f"$\\mathbf{{({inner})}}$"
    return f"$({inner})$"


def compute_xrd(
    filepath: str = "POSCAR",
    wavelength: str | float = "CuKa",
    two_theta: tuple[float, float] = (10.0, 90.0),
    symprec: float = 0.01,
) -> dict[str, Any]:
    """Compute Bragg reflections for a crystal structure."""
    lo, hi = float(two_theta[0]), float(two_theta[1])
    if lo < 0 or hi > 180 or lo >= hi:
        raise ValueError(f"Invalid 2θ range {two_theta}; expected 0 <= min < max <= 180.")

    calc_arg, wl_ang, wl_label, wl_plot_label = resolve_wavelength(wavelength)
    structure = _load_structure(filepath)

    spg_str = None
    try:
        sga = SpacegroupAnalyzer(structure, symprec=symprec)
        spg_str = f"{sga.get_space_group_symbol()} (#{sga.get_space_group_number()})"
    except Exception:
        pass

    calc = XRDCalculator(wavelength=calc_arg, symprec=symprec)
    pattern = calc.get_pattern(structure, scaled=True, two_theta_range=(lo, hi))

    peaks: list[dict[str, Any]] = []
    for x, y, hkls, d in zip(pattern.x, pattern.y, pattern.hkls, pattern.d_hkls):
        if hkls:
            # Pick highest-multiplicity family as the representative label
            primary = max(hkls, key=lambda h: h.get("multiplicity", 1))
            hkl_tuple = tuple(int(v) for v in primary["hkl"])
            mult = sum(int(h.get("multiplicity", 1)) for h in hkls)
        else:
            hkl_tuple = ()
            mult = 1
        peaks.append({
            "two_theta": float(x),
            "intensity": float(y),
            "d_spacing": float(d),
            "hkl": hkl_tuple,
            "hkl_text": format_hkl_plain(hkl_tuple) if hkl_tuple else "",
            "multiplicity": mult,
        })

    return {
        "path": filepath,
        "label": os.path.basename(os.path.abspath(filepath)),
        "formula": structure.composition.reduced_formula,
        "space_group": spg_str,
        "wavelength": calc_arg,
        "wavelength_ang": wl_ang,
        "wavelength_label": wl_label,
        "wavelength_plot_label": wl_plot_label,
        "two_theta_range": (lo, hi),
        "peaks": peaks,
    }


def broaden_pattern(
    peaks: list[dict[str, Any]],
    two_theta_range: tuple[float, float],
    fwhm: float = 0.25,
    profile: str = "voigt",
    step: float | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Synthesize a broadened continuous 2θ intensity profile (scaled 0–100)."""
    profile = profile.lower()
    if profile not in VALID_PROFILES:
        raise ValueError(f"Unknown profile {profile!r}. Choose from: {', '.join(VALID_PROFILES)}")
    if fwhm <= 0:
        raise ValueError(f"fwhm must be positive for broadened profiles, got {fwhm}")

    lo, hi = two_theta_range
    if step is None:
        step = min(0.02, fwhm / 10.0)
    n_pts = max(200, int(round((hi - lo) / step)) + 1)
    grid = np.linspace(lo, hi, n_pts)
    intensity = np.zeros_like(grid)

    if not peaks:
        return grid, intensity

    sigma = fwhm / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    gamma = fwhm / 2.0
    eta = 0.5  # 50/50 Pseudo-Voigt mixing parameter

    for pk in peaks:
        dx = grid - pk["two_theta"]
        amp = pk["intensity"]
        if profile == "gaussian":
            shape = np.exp(-0.5 * (dx / sigma) ** 2)
        elif profile == "lorentzian":
            shape = (gamma ** 2) / (dx ** 2 + gamma ** 2)
        else:  # voigt (pseudo-Voigt)
            g = np.exp(-0.5 * (dx / sigma) ** 2)
            l = (gamma ** 2) / (dx ** 2 + gamma ** 2)
            shape = eta * l + (1.0 - eta) * g
        intensity += amp * shape

    max_val = float(intensity.max())
    if max_val > 0:
        intensity = 100.0 * intensity / max_val
    return grid, intensity


def print_xrd_table(pattern_data: dict[str, Any], top: int = 15):
    """Print a compact summary of the strongest Bragg reflections."""
    spg = f"  [{pattern_data['space_group']}]" if pattern_data["space_group"] else ""
    lo, hi = pattern_data["two_theta_range"]
    print(f"XRD — {pattern_data['formula']}{spg}  ({pattern_data['path']})")
    print("═" * 44)
    print(f"  Radiation:  {pattern_data['wavelength_label']}")
    print(f"  2θ range:   {lo:g}° – {hi:g}°  ({len(pattern_data['peaks'])} reflections)")

    peaks = pattern_data["peaks"]
    if not peaks:
        print("  No Bragg peaks found in this 2θ range.\n")
        return

    shown = sorted(peaks, key=lambda p: -p["intensity"])[:top] if top > 0 else list(peaks)
    shown.sort(key=lambda p: p["two_theta"])

    print()
    hdr = f"  {'2θ (°)':>8s}   {'d (Å)':>8s}   {'I (%)':>7s}   {'(hkl)':<12s}   {'Mult':>4s}"
    print(hdr)
    print("  " + "─" * (len(hdr) - 2))
    for pk in shown:
        print(
            f"  {pk['two_theta']:8.3f}   {pk['d_spacing']:8.4f}   "
            f"{pk['intensity']:7.2f}   {pk['hkl_text']:<12s}   {pk['multiplicity']:4d}"
        )
    if top > 0 and len(peaks) > top:
        print(f"  … showing top {top} of {len(peaks)} peaks by intensity (use --top 0 for all)")
    print()


def _annotate_peaks(
    ax,
    peaks: list[dict[str, Any]],
    x_range: tuple[float, float],
    label_cutoff: float,
    color: str,
    fscale: float,
    bold: bool,
    weight: str,
    curve: tuple[np.ndarray, np.ndarray] | None = None,
):
    """Place non-overlapping (hkl) labels above the strongest Bragg reflections."""
    span = x_range[1] - x_range[0]
    min_sep = 0.032 * span
    candidates = [p for p in peaks if p["intensity"] >= label_cutoff and p["hkl"]]
    candidates.sort(key=lambda p: -p["intensity"])

    placed_x: list[float] = []
    for pk in candidates:
        x0 = pk["two_theta"]
        if any(abs(x0 - px) < min_sep for px in placed_x):
            continue
        if curve is not None:
            gx, gy = curve
            y0 = float(np.interp(x0, gx, gy))
        else:
            y0 = pk["intensity"]
        label = format_hkl_plot(pk["hkl"], bold=bold)
        ax.text(
            x0,
            y0 + 3.0,
            label,
            ha="center",
            va="bottom",
            rotation=90,
            fontsize=8.5 * fscale,
            fontweight=weight,
            color=color,
        )
        placed_x.append(x0)


def _save_xrd_dat(
    patterns: list[dict[str, Any]],
    filepath: str,
    fwhm: float = 0.25,
    profile: str = "voigt",
):
    """Save plotted XRD data to a plain-text .dat file (numeric columns)."""
    use_sticks = profile == "sticks" or fwhm <= 0
    if use_sticks and len(patterns) == 1:
        p = patterns[0]
        with open(filepath, "w", encoding="utf-8") as fh:
            fh.write(f"# Valyte XRD peaks: {p['formula']} ({p['wavelength_label']})\n")
            fh.write("# 2theta(deg)  d(A)  Intensity(%)  Multiplicity  hkl\n")
            for pk in p["peaks"]:
                fh.write(
                    f"  {pk['two_theta']:10.4f}  {pk['d_spacing']:10.5f}  "
                    f"{pk['intensity']:8.3f}  {pk['multiplicity']:4d}  # {pk['hkl_text']}\n"
                )
        print(f"Saved data: {filepath}")
        return

    # Continuous broadened profile(s) on a shared 2theta grid
    eff_fwhm = fwhm if fwhm > 0 else 0.1
    eff_profile = "gaussian" if profile == "sticks" else profile
    lo, hi = patterns[0]["two_theta_range"]
    cols = []
    labels = ["2theta(deg)"]
    for idx, p in enumerate(patterns):
        grid, y = broaden_pattern(p["peaks"], (lo, hi), fwhm=eff_fwhm, profile=eff_profile)
        if idx == 0:
            cols.append(grid)
        cols.append(y)
        tag = p["formula"] if len(patterns) == 1 else f"{p['formula']}_{idx + 1}"
        labels.append(f"I_{tag}(%)")

    header = (
        f"Valyte XRD ({patterns[0]['wavelength_label']}, profile={eff_profile}, FWHM={eff_fwhm:g} deg)\n"
        + "  ".join(labels)
    )
    np.savetxt(filepath, np.column_stack(cols), header=header, fmt="%.6f")
    print(f"Saved data: {filepath}")


def plot_xrd(
    patterns: list[dict[str, Any]],
    output: str = "valyte_xrd.png",
    fwhm: float = 0.25,
    profile: str = "voigt",
    annotate: bool = True,
    label_cutoff: float = 10.0,
    figsize: tuple[float, float] | None = None,
    dpi: int = 400,
    font: str | None = None,
    bold: bool = True,
    fontsize: float | None = None,
    style: str | None = None,
    save_data: bool = False,
):
    """Plot one or more simulated powder XRD patterns in Valyte's style."""
    if not patterns:
        raise ValueError("No XRD patterns provided to plot.")

    n_panels = len(patterns)
    _fsbase = fontsize if fontsize is not None else (12 if n_panels == 1 else 11)
    _fscale = font_scale(fontsize, 12 if n_panels == 1 else 11)
    st = apply_style(font=font, bold=bold, fontsize=_fsbase, style=style)
    bold = bold and st.bold
    _weight = get_font_weight(bold)

    if figsize is None:
        figsize = (6.0, 3.8) if n_panels == 1 else (6.0, 2.5 * n_panels + 0.7)

    use_sticks = profile == "sticks" or fwhm <= 0
    palette = list(st.palette)
    lo, hi = patterns[0]["two_theta_range"]

    fig, axes = plt.subplots(
        n_panels,
        1,
        figsize=figsize,
        sharex=True,
        gridspec_kw={"hspace": 0.0} if n_panels > 1 else None,
    )
    if n_panels == 1:
        axes = [axes]

    y_top = 128.0 if annotate else 112.0

    for idx, (ax, p) in enumerate(zip(axes, patterns)):
        color = palette[idx % len(palette)]
        peaks = p["peaks"]
        curve = None

        if use_sticks:
            if peaks:
                xs = [pk["two_theta"] for pk in peaks]
                ys = [pk["intensity"] for pk in peaks]
                ax.vlines(xs, 0.0, ys, color=color, lw=1.6 if bold else 1.2)
        else:
            gx, gy = broaden_pattern(peaks, (lo, hi), fwhm=fwhm, profile=profile)
            curve = (gx, gy)
            gradient_fill(gx, gy, ax=ax, color=color, alpha=0.9, fill=st.fill)

        if annotate and peaks:
            _annotate_peaks(
                ax,
                peaks,
                (lo, hi),
                label_cutoff=label_cutoff,
                color=st.fg,
                fscale=_fscale,
                bold=bold,
                weight=_weight,
                curve=curve,
            )

        ax.set_xlim(lo, hi)
        ax.set_ylim(0.0, y_top)
        ax.set_yticks([])
        ax.tick_params(axis="x", direction="in", which="both", bottom=True, top=False)
        ax.tick_params(axis="y", which="both", left=False, right=False)
        ax.xaxis.set_minor_locator(AutoMinorLocator(2))

        if n_panels > 1:
            panel_tag = f"{p['formula']} ({p['label']})"
            ax.text(
                0.98,
                0.88,
                panel_tag,
                transform=ax.transAxes,
                ha="right",
                va="top",
                fontsize=10.5 * _fscale,
                fontweight=_weight,
                color=color,
                bbox=dict(facecolor=st.bg, edgecolor="none", alpha=0.75, boxstyle="round,pad=0.2"),
            )
            if idx < n_panels - 1:
                ax.tick_params(axis="x", labelbottom=False)
            for spine in ("top", "bottom"):
                ax.spines[spine].set_linewidth(0.6)
                ax.spines[spine].set_color(st.separator)
        else:
            info_tag = f"{p['formula']}  |  {p['wavelength_plot_label']}"
            ax.text(
                0.98,
                0.94,
                info_tag,
                transform=ax.transAxes,
                ha="right",
                va="top",
                fontsize=10.5 * _fscale,
                fontweight=_weight,
                color=st.fg,
                bbox=dict(facecolor=st.bg, edgecolor="none", alpha=0.75, boxstyle="round,pad=0.2"),
            )

    bottom_ax = axes[-1]
    bottom_ax.set_xlabel(r"2$\theta$ (degrees)", fontsize=14 * _fscale, fontweight=_weight, labelpad=6)
    plt.setp(bottom_ax.get_xticklabels(), fontweight=_weight)

    if n_panels == 1:
        axes[0].set_ylabel("Intensity (a.u.)", fontsize=14 * _fscale, fontweight=_weight, labelpad=6)
        plt.tight_layout(pad=0.5)
    else:
        fig.text(
            0.02,
            0.5,
            "Intensity (a.u.)",
            va="center",
            ha="left",
            rotation="vertical",
            fontsize=14 * _fscale,
            fontweight=_weight,
        )
        fig.subplots_adjust(left=0.09, right=0.97, top=0.97, bottom=0.11)

    finish_figure(fig, dpi)
    fig.savefig(output, dpi=dpi)
    plt.close(fig)
    print(f"Saved: {output}")

    if save_data:
        _save_xrd_dat(patterns, os.path.splitext(output)[0] + ".dat", fwhm=fwhm, profile=profile)


def run_xrd(
    filepaths: list[str] | None = None,
    output: str = "valyte_xrd.png",
    wavelength: str | float = "CuKa",
    two_theta: tuple[float, float] = (10.0, 90.0),
    fwhm: float = 0.25,
    profile: str = "voigt",
    annotate: bool = True,
    label_cutoff: float = 10.0,
    top: int = 15,
    symprec: float = 0.01,
    do_plot: bool = True,
    figsize: tuple[float, float] | None = None,
    dpi: int = 400,
    font: str | None = None,
    bold: bool = True,
    fontsize: float | None = None,
    style: str | None = None,
    save_data: bool = False,
) -> list[dict[str, Any]]:
    """Compute XRD pattern(s), print Bragg peak table(s), and plot/export."""
    paths = list(filepaths) if filepaths else ["POSCAR"]
    patterns = [
        compute_xrd(p, wavelength=wavelength, two_theta=two_theta, symprec=symprec)
        for p in paths
    ]

    for p in patterns:
        print_xrd_table(p, top=top)

    if do_plot:
        plot_xrd(
            patterns,
            output=output,
            fwhm=fwhm,
            profile=profile,
            annotate=annotate,
            label_cutoff=label_cutoff,
            figsize=figsize,
            dpi=dpi,
            font=font,
            bold=bold,
            fontsize=fontsize,
            style=style,
            save_data=save_data,
        )
    elif save_data:
        _save_xrd_dat(patterns, os.path.splitext(output)[0] + ".dat", fwhm=fwhm, profile=profile)

    return patterns
