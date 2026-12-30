#!/usr/bin/env python3
"""Valyte CLI entry point."""

import os
import sys
import argparse
import re
import warnings

# Suppress pymatgen warnings
warnings.filterwarnings("ignore", category=UserWarning, module="pymatgen")

from valyte import __version__
from valyte.supercell import create_supercell
from valyte.slab import create_slab
from valyte.fetch import (
    VALID_CELLS,
    VALID_OUTPUT_FORMATS,
    VALID_SORT_FIELDS,
    fetch_materials,
)
from valyte.band import generate_band_kpoints, resolve_kpath
from valyte.bz_plot import plot_brillouin_zone
from valyte.band_plot import (
    DEFAULT_TRICOLORS,
    plot_band_structure,
    plot_orbital_band_structure,
    plot_spin_texture_band_structure,
)
from valyte.dos_plot import load_dos, plot_dos, plot_dos_panels
from valyte.colors import (PALETTE_NAMES, load_color_file,
                           normalize_color, normalize_mapping)
from valyte.config import (
    ConfigError,
    VALID_KPATH_MODES,
    default_config_path,
    find_config_files,
    global_config_candidates,
    init_config,
    load_config,
    local_config_path,
)
from matplotlib.colors import is_color_like
from pymatgen.core.periodic_table import Element
from valyte.combined_plot import plot_combined
from valyte.kpoints import generate_kpoints, generate_kpoints_interactive
from valyte.potcar import DEFAULT_FUNCTIONAL, generate_potcar, parse_potcar_overrides
from valyte.ipr import run_ipr, run_ipr_interactive
from valyte.effmass import compute_effective_masses, print_results, save_results_dat
from valyte.effmass_plot import plot_effective_mass
from valyte.converge import run_converge
from valyte.diff import run_diff
from valyte.xrd import VALID_PROFILES, run_xrd
from valyte.bandgap import get_bandgap
from valyte.style import STYLE_NAMES

# seekpath still reads spglib datasets as dicts, which spglib >= 2.5 deprecates.
# spglib registers its own filter for this on import, so ours must come after
# the imports above (which pull in spglib) to take precedence.
warnings.filterwarnings("ignore", category=DeprecationWarning, message=r"dict interface")


def _apply_format(output, fmt):
    if not fmt:
        return output
    base, _ = os.path.splitext(output)
    return f"{base}.{fmt}"


def _opt(cli_val, cfg, command, key, fallback):
    """Resolve an option with precedence: CLI flag > user config > built-in default."""
    if cli_val is not None:
        return cli_val
    return cfg.get(command, key, fallback)


def _add_config_flags(subparser):
    """Allow --config / --no-config after a subcommand as well as before it."""
    subparser.add_argument(
        "--config",
        default=argparse.SUPPRESS,
        help="Path to a Valyte TOML config file (overrides auto-discovery)",
    )
    subparser.add_argument(
        "--no-config",
        action="store_true",
        default=argparse.SUPPRESS,
        help="Ignore all user and local config files",
    )


def _normalize_element(symbol: str) -> str:
    if not symbol:
        return symbol
    return symbol[0].upper() + symbol[1:].lower()


_SELECTION = re.compile(
    r"^([A-Za-z]{1,3})"                                  # element
    r"(?:\(\s*([spdfSPDF])\s*\)|:([spdfSPDF])(?=$|[:=]))?"  # (orb) or :orb
    r"(?:[:=](.+))?$"                                    # optional :colour or =colour
)


def parse_element_selection(inputs):
    """Parse -e selections: "Fe", "Fe(d)", "Fe:d", optionally with a colour
    ("Fe(d):red", "Fe:d=#0072B2", "O=0072B2").

    Returns (elements_to_load, plotting_config, inline_colors). Raises
    ValueError for anything that is not an element symbol, so a typo is
    reported instead of silently dropped.
    """
    if not inputs:
        return None, None, {}

    elements_to_load = []
    plotting_config = []
    inline_colors = {}

    for item in inputs:
        match = _SELECTION.match(item.strip())
        el = _normalize_element(match.group(1)) if match else None
        if not match or not Element.is_valid_symbol(el):
            raise ValueError(
                f"Could not read -e entry {item!r}. Use an element (Fe), an element "
                "and orbital (Fe(d) or Fe:d), optionally with a colour (Fe(d):red).")

        orb = (match.group(2) or match.group(3) or "").lower() or None
        color = match.group(4)

        if el not in elements_to_load:
            elements_to_load.append(el)

        orb_str = orb or "total"
        if (el, orb_str) not in plotting_config:
            plotting_config.append((el, orb_str))

        if color:
            label = el if orb_str == "total" else f"{el}({orb_str})"
            inline_colors[label] = normalize_color(color, f"colour for {item!r}")

    return elements_to_load, plotting_config, inline_colors


def _build_colors(colors_file, colors_args, inline_colors):
    """Combine --colors-file, -c/--colors and inline -e colours.

    Returns (mapping, palette): mapping is {series: colour} or None; palette is
    the list of plain colours given to -c (which replaces the palette) or None.
    Later sources win: file, then -c mappings, then inline -e colours.
    """
    mapping = dict(load_color_file(colors_file)) if colors_file else {}
    positional = []
    for item in colors_args or []:
        item = item.strip()
        if "=" in item:
            key, value = item.split("=", 1)
        elif is_color_like(item) or is_color_like("#" + item):
            positional.append(normalize_color(item))
            continue
        elif ":" in item:
            key, value = item.rsplit(":", 1)
        else:
            raise ValueError(
                f"Could not read -c entry {item!r}: not a colour, and not a "
                "mapping like Fe(d)=red.")
        mapping[key] = value
    mapping.update(inline_colors or {})
    return (normalize_mapping(mapping) or None), (positional or None)


def _fraction(text):
    """argparse type for values between 0 and 1."""
    value = float(text)
    if not 0 <= value <= 1:
        raise argparse.ArgumentTypeError(f"must be between 0 and 1, got {text}")
    return value


def _dos_colour_args(args, cfg, command):
    """Parse -e, -c, --colors-file, --palette and config [colors] for dos/combined.

    Returns (elements, plotting_config, colors, palette, default_colors).
    Errors in any of them are reported as a single "Error:" line and exit,
    never a traceback.
    """
    cfg_colors_file = cfg.get(command, "colors_file", None)
    try:
        elements, plotting_config, inline_colors = parse_element_selection(args.elements)
        colors, custom_palette = _build_colors(args.colors_file, args.colors, inline_colors)
        default_colors = dict(load_color_file(cfg_colors_file)) if cfg_colors_file else {}
        default_colors.update(cfg.colors)
    except (ValueError, FileNotFoundError) as e:
        print(f"Error: {e}")
        sys.exit(1)
    if custom_palette and args.palette:
        print(f"Note: the colours given to -c replace --palette {args.palette}.")
    # None lets the plot use the style's own palette (wong for the default style)
    resolved_palette = custom_palette or _opt(args.palette, cfg, command, "palette", None)
    return elements, plotting_config, colors, resolved_palette, (default_colors or None)


def _load_runtime_config(args):
    """Load the active user configuration or exit cleanly on ConfigError."""
    config_path = getattr(args, "config", None)
    no_config = getattr(args, "no_config", False)
    if config_path and no_config:
        print("Error: --config and --no-config cannot be used together.")
        sys.exit(1)
    try:
        return load_config(config_path=config_path, no_config=no_config)
    except ConfigError as e:
        print(f"Error: {e}")
        sys.exit(1)


def _build_parser():
    parser = argparse.ArgumentParser(description="Valyte: VASP Post-Processing Tool")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    parser.add_argument(
        "--config",
        default=None,
        help="Path to a Valyte TOML config file (overrides auto-discovery)",
    )
    parser.add_argument(
        "--no-config",
        action="store_true",
        default=False,
        help="Ignore all user and local config files",
    )
    subparsers = parser.add_subparsers(dest="command", help="Available commands")

    # Config
    config_parser = subparsers.add_parser("config", help="Inspect or create user configuration")
    _add_config_flags(config_parser)
    config_subparsers = config_parser.add_subparsers(dest="config_command", help="Config actions")

    config_show_parser = config_subparsers.add_parser("show", help="Show active config files and settings")
    _add_config_flags(config_show_parser)

    config_path_parser = config_subparsers.add_parser("path", help="Print config file search paths")
    _add_config_flags(config_path_parser)

    config_init_parser = config_subparsers.add_parser("init", help="Create a commented starter config file")
    config_init_parser.add_argument(
        "--local",
        action="store_true",
        help="Create ./.valyte.toml in the current directory instead of the global config",
    )
    config_init_parser.add_argument("-o", "--output", default=None, help="Explicit output path for the config file")
    config_init_parser.add_argument("--force", action="store_true", help="Overwrite an existing config file")

    # DOS
    dos_parser = subparsers.add_parser("dos", help="Plot Density of States (DOS)")
    _add_config_flags(dos_parser)
    dos_parser.add_argument("filepath", nargs="?", help="Path to vasprun.xml or directory containing it")
    dos_parser.add_argument("--vasprun", help="Explicit path to vasprun.xml (alternative to positional argument)")
    dos_parser.add_argument("-e", "--elements", nargs="+", help="Elements/Orbitals to plot (e.g., 'Fe O' or 'Fe(d) O(p)')")
    dos_parser.add_argument("-o", "--output", default="valyte_dos.png", help="Output filename")
    dos_parser.add_argument("--xlim", nargs=2, type=float, default=None, help="Energy range (min max, default: -6 6)")
    dos_parser.add_argument("--ylim", nargs=2, type=float, default=None, help="DOS range (min max)")
    dos_parser.add_argument("--scale", type=float, default=None, help="Scaling factor for Y-axis (zoom in, default: 1.0)")
    dos_parser.add_argument("--fermi", action=argparse.BooleanOptionalAction, default=None, help="Draw dashed line at Fermi level (E=0)")
    dos_parser.add_argument("--pdos", action=argparse.BooleanOptionalAction, default=None, help="Plot only Projected DOS (hide Total DOS)")
    dos_parser.add_argument("--legend-cutoff", type=_fraction, default=None, help="Smallest peak, as a fraction of the largest, that gets a colour and a legend entry; smaller channels are drawn grey (0.0-1.0, default 0.10). Ignored for channels named with -e")
    dos_parser.add_argument("--font", default=None, help="Font family (default: Arial, or the style's own font)")
    dos_parser.add_argument("--width", type=float, default=None, help="Plot width in inches (default: 4.45)")
    dos_parser.add_argument("--height", type=float, default=None, help="Plot height in inches (default: 4.2)")
    dos_parser.add_argument("--save-data", action=argparse.BooleanOptionalAction, default=None, help="Also save DOS data as a .dat named after -o")
    dos_parser.add_argument("--format", choices=["png", "pdf", "svg"], default=None, help="Output figure format")
    dos_parser.add_argument("--panels", action=argparse.BooleanOptionalAction, default=None,
                            help="Split DOS into stacked panels (one per element)")
    dos_parser.add_argument("--panel-by", choices=["element", "orbital"], default=None,
                            help="Grouping mode for panels: 'element' (default) or 'orbital'")
    dos_parser.add_argument("--bold", action=argparse.BooleanOptionalAction, default=None, help="Use bold font weight and thicker lines/ticks (use --no-bold for journal style)")
    dos_parser.add_argument("--dpi", type=int, default=None, help="Output figure resolution DPI (default: 400)")
    dos_parser.add_argument("--fontsize", type=float, default=None, help="Base font size in points; all labels scale with it")
    dos_parser.add_argument("--style", choices=STYLE_NAMES, default=None, help="Plot style: default, xkcd (hand-drawn), legacy (classic boxed axes, outward ticks), lines (no DOS fills), dark (for dark slides), neon (glowing lines on dark), grid (light grid lines)")
    dos_parser.add_argument("--colors-file", default=None, help="Path to JSON or text file mapping elements/orbitals to colors")
    dos_parser.add_argument("-c", "--colors", nargs="+", help="Custom colours: per series (Fe(d)=red O(p)=0072B2) and/or a plain list that replaces the palette (red blue)")
    dos_parser.add_argument("--palette", choices=PALETTE_NAMES, default=None, help="Colour palette for the projected DOS: wong (colour-blind safe), bright, or muted. Default: the style's own palette (wong for --style default and lines). -c/--colors and --colors-file override single series")

    # Supercell
    supercell_parser = subparsers.add_parser("supercell", help="Create a supercell")
    _add_config_flags(supercell_parser)
    supercell_parser.add_argument("nx", type=int, help="Supercell size x")
    supercell_parser.add_argument("ny", type=int, help="Supercell size y")
    supercell_parser.add_argument("nz", type=int, help="Supercell size z")
    supercell_parser.add_argument("-i", "--input", default="POSCAR", help="Input POSCAR file")
    supercell_parser.add_argument("-o", "--output", default="POSCAR_supercell", help="Output filename")

    # Fetch from Materials Project
    fetch_parser = subparsers.add_parser(
        "fetch",
        help="Download crystal structure(s) from the Materials Project",
    )
    _add_config_flags(fetch_parser)
    fetch_parser.add_argument(
        "queries",
        nargs="+",
        metavar="QUERY",
        help="MP ID(s) (e.g. mp-149 mp-13), chemical formula (e.g. SrTiO3), or chemical system (e.g. Fe-O)",
    )
    fetch_parser.add_argument("-o", "--output", default="POSCAR", help="Output filename (default: POSCAR; suffixed with _<id> for multiple structures)")
    fetch_parser.add_argument("--format", choices=list(VALID_OUTPUT_FORMATS), default=None, help="Output structure format: poscar, cif, or json (inferred from -o extension by default)")
    fetch_parser.add_argument("--cell", choices=list(VALID_CELLS), default=None, help="Unit cell representation: primitive (default), conventional, or raw")
    fetch_parser.add_argument("-l", "--list", dest="list_only", action="store_true", help="List matching entries without writing files")
    fetch_parser.add_argument("--all", dest="write_all", action="store_true", help="Write all matching structures instead of only the top result")
    fetch_parser.add_argument("-n", "--limit", type=int, default=None, help="Maximum number of matches for formula/chemsys queries (1-1000, default: 10)")
    fetch_parser.add_argument("--stable", action=argparse.BooleanOptionalAction, default=None, help="Keep only thermodynamically stable entries (is_stable=true)")
    fetch_parser.add_argument("--experimental", action=argparse.BooleanOptionalAction, default=None, help="Keep only experimentally observed entries (theoretical=false)")
    fetch_parser.add_argument("--ehull-max", type=float, default=None, help="Maximum energy above hull in eV/atom")
    fetch_parser.add_argument("--sort", choices=list(VALID_SORT_FIELDS), default=None, help="Sort order for formula/chemsys matches: ehull (default), gap, nsites, or eform")
    fetch_parser.add_argument("--symprec", type=float, default=None, help="Symmetry precision for primitive/conventional cell standardization (default: 0.01)")
    fetch_parser.add_argument("--force", action=argparse.BooleanOptionalAction, default=None, help="Overwrite existing output file(s)")
    fetch_parser.add_argument("--api-key", default=None, help="Materials Project API key (prefer setting MP_API_KEY env var)")
    fetch_parser.add_argument("--timeout", type=float, default=None, help="HTTP request timeout in seconds (default: 30)")

    # Slab
    slab_parser = subparsers.add_parser("slab", help="Generate a surface slab from a bulk structure")
    _add_config_flags(slab_parser)
    slab_parser.add_argument("h", type=int, help="Miller index h")
    slab_parser.add_argument("k", type=int, help="Miller index k")
    slab_parser.add_argument("l", type=int, help="Miller index l")
    slab_parser.add_argument("-i", "--input", default="POSCAR", help="Input bulk structure file (default: POSCAR)")
    slab_parser.add_argument("-o", "--output", default="POSCAR_slab", help="Output POSCAR filename (default: POSCAR_slab)")
    slab_parser.add_argument("--thickness", type=float, default=None, help="Minimum slab thickness in Angstrom (default: 10.0)")
    slab_parser.add_argument("--layers", type=int, default=None, help="Exact number of atomic layers along the surface normal")
    slab_parser.add_argument("--vacuum", type=float, default=None, help="Vacuum thickness in Angstrom (default: 15.0)")
    slab_parser.add_argument("--repeat", nargs=2, type=int, metavar=("NX", "NY"), default=None, help="In-plane supercell repeat along a and b (default: 1 1)")
    slab_parser.add_argument("--fix-layers", type=int, default=None, help="Freeze the bottom N atomic layers via Selective Dynamics (F F F)")
    slab_parser.add_argument("--fix-frac", type=_fraction, default=None, help="Freeze atoms in the bottom fraction (0-1) of slab thickness via Selective Dynamics")
    slab_parser.add_argument("--symmetrize", action=argparse.BooleanOptionalAction, default=None, help="Generate symmetric top/bottom surface terminations")
    slab_parser.add_argument("--center", action=argparse.BooleanOptionalAction, default=None, help="Center slab along the c-axis (default: on)")
    slab_parser.add_argument("--orthogonal", action=argparse.BooleanOptionalAction, default=None, help="Make the c vector perpendicular to the surface plane (default: on)")
    slab_parser.add_argument("--standardize", action=argparse.BooleanOptionalAction, default=None, help="Standardize input bulk to conventional cell before slicing (default: on)")
    slab_parser.add_argument("--primitive", action=argparse.BooleanOptionalAction, default=None, help="Reduce slab to its primitive 2D surface cell (default: on)")
    slab_parser.add_argument("-t", "--termination", type=int, default=0, help="Termination index to write when multiple exist (default: 0)")
    slab_parser.add_argument("--all", dest="write_all", action="store_true", help="Write all unique terminations (<output>_0, <output>_1, ...)")
    slab_parser.add_argument("--list", dest="list_only", action="store_true", help="List unique terminations without writing POSCAR files")
    slab_parser.add_argument("--layer-tol", type=float, default=None, help="Height tolerance in Angstrom for grouping atomic layers (default: 0.25)")
    slab_parser.add_argument("--symprec", type=float, default=None, help="Symmetry precision for standardization (default: 0.01)")

    # Band
    band_parser = subparsers.add_parser("band", help="Band structure utilities")
    _add_config_flags(band_parser)
    band_subparsers = band_parser.add_subparsers(dest="band_command", help="Band commands")

    # Band plotting (default)
    band_parser.add_argument("--vasprun", default=".", help="Path to vasprun.xml or directory")
    band_parser.add_argument("--kpoints", help="Path to KPOINTS file (for labels)")
    band_parser.add_argument("-o", "--output", default="valyte_band.png", help="Output filename")
    band_parser.add_argument("--ylim", nargs=2, type=float, default=None, help="Energy range (min max)")
    band_parser.add_argument("--font", default=None, help="Font family (default: Arial, or the style's own font)")
    band_parser.add_argument(
        "--tricolor", nargs=3, metavar=("SPEC1", "SPEC2", "SPEC3"),
        help="Enable tricolor orbital-resolved mode with 3 orbital/element specs. "
             "Formats: 's'|'p'|'d'|'f', 'Fe', 'Fe:d', 'O(p)'. Example: --tricolor s p d",
    )
    band_parser.add_argument(
        "--tricolors", "--colors", nargs=3, metavar=("COLOR1", "COLOR2", "COLOR3"),
        default=None,
        help="Colors for the 3 tricolor specs (default: red blue green)",
    )
    band_parser.add_argument(
        "--tri-labels", nargs=3, metavar=("LBL1", "LBL2", "LBL3"),
        help="Labels for the triangle legend (defaults to the spec strings)",
    )
    band_parser.add_argument("--lw", type=float, default=None, help="Line width for tricolor bands (default: 2.0)")
    band_parser.add_argument("--width", type=float, default=None, help="Plot width in inches (default: 4.2)")
    band_parser.add_argument("--height", type=float, default=None, help="Plot height in inches (default: 4.2)")
    band_parser.add_argument("--save-data", action=argparse.BooleanOptionalAction, default=None, help="Also save band data as a .dat named after -o")
    band_parser.add_argument("--format", choices=["png", "pdf", "svg"], default=None, help="Output figure format")
    band_parser.add_argument(
        "--spin-resolved", action=argparse.BooleanOptionalAction, default=None,
        help="Plot spin-up and spin-down channels in distinct colors (blue/red). "
             "Only effective for spin-polarized calculations.",
    )
    band_parser.add_argument(
        "--spin-texture", choices=["sx", "sy", "sz"], metavar="COMPONENT",
        help="Plot non-collinear spin texture colored by the chosen component "
             "(sx, sy, or sz). Requires LSORBIT=.TRUE. and LORBIT>=11.",
    )
    band_parser.add_argument(
        "--spin-cmap", default=None,
        help="Colormap for --spin-texture (default: seismic).",
    )
    band_parser.add_argument("--bold", action=argparse.BooleanOptionalAction, default=None, help="Use bold font weight and thicker lines/ticks (use --no-bold for journal style)")
    band_parser.add_argument("--dpi", type=int, default=None, help="Output figure resolution DPI (default: 400)")
    band_parser.add_argument("--fontsize", type=float, default=None, help="Base font size in points; all labels scale with it")
    band_parser.add_argument("--style", choices=STYLE_NAMES, default=None, help="Plot style: default, xkcd (hand-drawn), legacy (classic boxed axes, outward ticks), dark (for dark slides), neon (glowing lines on dark), grid (light grid lines). lines only changes DOS plots")

    # Band KPOINTS generation
    kpt_gen_parser = band_subparsers.add_parser("kpt-gen", help="Generate KPOINTS for band structure")
    _add_config_flags(kpt_gen_parser)
    kpt_gen_parser.add_argument("-i", "--input", default="POSCAR", help="Input POSCAR file")
    kpt_gen_parser.add_argument("-n", "--npoints", type=int, default=None, help="Points per segment (default: 40)")
    kpt_gen_parser.add_argument("-o", "--output", default="KPOINTS", help="Output filename")
    kpt_gen_parser.add_argument("--symprec", type=float, default=None, help="Symmetry precision (default: 0.01)")
    kpt_gen_parser.add_argument("--mode", choices=list(VALID_KPATH_MODES), default=None, help="Standardization mode (default: bradcrack)")
    kpt_gen_parser.add_argument("--potcar", action=argparse.BooleanOptionalAction, default=None, help="Auto-generate POTCAR (use --no-potcar to skip)")

    # KPOINTS
    kpt_parser = subparsers.add_parser("kpt", help="Generate KPOINTS for SCF/relaxation")
    _add_config_flags(kpt_parser)
    kpt_parser.add_argument("-i", "--input", help="Input POSCAR file (default: POSCAR)")
    kpt_parser.add_argument("-o", "--output", help="Output KPOINTS file (default: KPOINTS)")
    kpt_parser.add_argument("--spacing", type=float, help="K-spacing in 2*pi/A (default: 0.04)")
    kpt_parser.add_argument("--scheme", help="K-mesh scheme: gamma or mp (default: gamma)")
    kpt_parser.add_argument("--potcar", action=argparse.BooleanOptionalAction, default=None, help="Auto-generate POTCAR if missing (use --no-potcar to skip)")

    # POTCAR
    potcar_parser = subparsers.add_parser("potcar", help="Generate POTCAR")
    _add_config_flags(potcar_parser)
    potcar_parser.add_argument("-i", "--input", default="POSCAR", help="Input POSCAR file")
    potcar_parser.add_argument("-o", "--output", default="POTCAR", help="Output filename")
    potcar_parser.add_argument("--functional", default=None, help=f"POTCAR set (default: {DEFAULT_FUNCTIONAL})")
    potcar_parser.add_argument("--potcar", nargs="+", metavar="EL=NAME",
                               help="Override the VASP-recommended POTCAR per element, e.g. Fe=Fe_pv O=O_h")

    # IPR
    ipr_parser = subparsers.add_parser("ipr", help="Compute IPR from PROCAR")
    _add_config_flags(ipr_parser)
    ipr_parser.add_argument("-i", "--input", default="PROCAR", help="Input PROCAR file")
    ipr_parser.add_argument(
        "-b", "--bands", nargs="+",
        help="Band indices/ranges, e.g. '5', '5-8', or '5 8-10'",
    )
    ipr_parser.add_argument("-o", "--output", default="ipr_procar.dat", help="Output data filename")
    ipr_parser.add_argument("--details", action=argparse.BooleanOptionalAction, default=None, help="Print per-k-point IPR values")

    # Brillouin zone
    bz_parser = subparsers.add_parser("bz", help="Plot the suggested k-path in the first Brillouin zone")
    _add_config_flags(bz_parser)
    bz_parser.add_argument("-i", "--input", default="POSCAR", help="Input POSCAR file")
    bz_parser.add_argument("-o", "--output", default="valyte_bz.png", help="Output plot filename")
    bz_parser.add_argument("--symprec", type=float, default=None, help="Symmetry precision (default: 0.01)")
    bz_parser.add_argument("--mode", default=None,
                           choices=list(VALID_KPATH_MODES),
                           help="K-path convention (default: bradcrack)")
    bz_parser.add_argument("--elev", type=float, default=None, help="Viewing elevation in degrees (default: 22)")
    bz_parser.add_argument("--azim", type=float, default=None, help="Viewing azimuth in degrees (default: 30)")
    bz_parser.add_argument("--width", type=float, default=None, help="Plot width in inches (default: 5.5)")
    bz_parser.add_argument("--height", type=float, default=None, help="Plot height in inches (default: 5.5)")
    bz_parser.add_argument("--format", choices=["png", "pdf", "svg"], default=None, help="Output figure format")
    bz_parser.add_argument("--font", default=None, help="Font family: Arial, Helvetica, Times New Roman (default: matplotlib math font)")
    bz_parser.add_argument("--bold", action=argparse.BooleanOptionalAction, default=None, help="Use bold font weight and thicker lines/ticks (use --no-bold for journal style)")
    bz_parser.add_argument("--dpi", type=int, default=None, help="Output figure resolution DPI (default: 400)")
    bz_parser.add_argument("--fontsize", type=float, default=None, help="Base font size in points; all labels scale with it")
    bz_parser.add_argument("--style", choices=STYLE_NAMES, default=None, help="Plot style: default, xkcd (hand-drawn), legacy (classic boxed axes, outward ticks), dark (for dark slides), neon (glowing lines on dark), grid (light grid lines). lines only changes DOS plots")

    # Convergence monitor
    conv_parser = subparsers.add_parser("converge", help="Monitor VASP structural relaxation convergence")
    _add_config_flags(conv_parser)
    conv_parser.add_argument("path", nargs="?", default=".", help="Directory or OSZICAR path (default: .)")
    conv_parser.add_argument("--save-data", action=argparse.BooleanOptionalAction, default=None, help="Save parsed data to valyte_converge.dat")

    # Structure diff
    diff_parser = subparsers.add_parser("diff", help="Compare two crystal structures (default: POSCAR vs CONTCAR)")
    _add_config_flags(diff_parser)
    diff_parser.add_argument("first", nargs="?", default=None, help="Initial structure file or calculation directory (default: POSCAR)")
    diff_parser.add_argument("second", nargs="?", default=None, help="Final structure file (default: CONTCAR)")
    diff_parser.add_argument("--symprec", type=float, default=None, help="Symmetry precision for space-group detection (default: 0.01)")
    diff_parser.add_argument("--top", type=int, default=None, help="Number of largest atomic displacements to print (default: 5)")
    diff_parser.add_argument("--all", dest="show_all", action="store_true", help="Print displacements for every atom")
    diff_parser.add_argument("--remove-drift", action=argparse.BooleanOptionalAction, default=None, help="Subtract global center-of-mass drift from atomic displacements")
    diff_parser.add_argument("--bond-cutoff", type=float, default=None, help="Neighbor search cutoff in Angstrom for bond-length comparison (default: 3.5)")
    diff_parser.add_argument("--save-data", action=argparse.BooleanOptionalAction, default=None, help="Save per-atom displacements to a .dat file")
    diff_parser.add_argument("-o", "--output", default="valyte_diff.dat", help="Output data filename with --save-data (default: valyte_diff.dat)")

    # Powder XRD
    xrd_parser = subparsers.add_parser("xrd", help="Simulate and plot powder X-ray diffraction (XRD) pattern")
    _add_config_flags(xrd_parser)
    xrd_parser.add_argument("filepaths", nargs="*", help="Structure file(s) (default: POSCAR; pass multiple to compare in stacked panels)")
    xrd_parser.add_argument("-o", "--output", default="valyte_xrd.png", help="Output plot filename (default: valyte_xrd.png)")
    xrd_parser.add_argument("-w", "--wavelength", default=None, help="Radiation name (CuKa, MoKa, CoKa, FeKa, ...) or wavelength in Angstrom (default: CuKa)")
    xrd_parser.add_argument("--two-theta", nargs=2, type=float, metavar=("MIN", "MAX"), default=None, help="2theta range in degrees (default: 10 90)")
    xrd_parser.add_argument("--fwhm", type=float, default=None, help="Peak broadening FWHM in degrees (default: 0.25; 0 for sticks)")
    xrd_parser.add_argument("--profile", choices=list(VALID_PROFILES), default=None, help="Peak shape: voigt (default), gaussian, lorentzian, or sticks")
    xrd_parser.add_argument("--annotate", action=argparse.BooleanOptionalAction, default=None, help="Annotate strong Bragg peaks with (hkl) indices (default: on)")
    xrd_parser.add_argument("--label-cutoff", type=float, default=None, help="Minimum relative intensity (0-100%%) for (hkl) peak labels (default: 10)")
    xrd_parser.add_argument("--top", type=int, default=None, help="Number of strongest peaks printed in the terminal table (0 for all, default: 15)")
    xrd_parser.add_argument("--symprec", type=float, default=None, help="Symmetry precision for space group and reflection grouping (default: 0.01)")
    xrd_parser.add_argument("--plot", action=argparse.BooleanOptionalAction, default=None, help="Save XRD plot image (use --no-plot for table only)")
    xrd_parser.add_argument("--width", type=float, default=None, help="Plot width in inches (default: 6.0)")
    xrd_parser.add_argument("--height", type=float, default=None, help="Plot height in inches (default: 3.8)")
    xrd_parser.add_argument("--save-data", action=argparse.BooleanOptionalAction, default=None, help="Also save XRD data as a .dat named after -o")
    xrd_parser.add_argument("--format", choices=["png", "pdf", "svg"], default=None, help="Output figure format")
    xrd_parser.add_argument("--font", default=None, help="Font family (default: Arial, or the style's own font)")
    xrd_parser.add_argument("--bold", action=argparse.BooleanOptionalAction, default=None, help="Use bold font weight and thicker lines/ticks (use --no-bold for journal style)")
    xrd_parser.add_argument("--dpi", type=int, default=None, help="Output figure resolution DPI (default: 400)")
    xrd_parser.add_argument("--fontsize", type=float, default=None, help="Base font size in points; all labels scale with it")
    xrd_parser.add_argument("--style", choices=STYLE_NAMES, default=None, help="Plot style: default, xkcd, legacy, lines, dark, neon, grid")

    # Effective mass
    effmass_parser = subparsers.add_parser("effmass", help="Compute carrier effective masses at VBM/CBM")
    _add_config_flags(effmass_parser)
    effmass_parser.add_argument("--vasprun", default=".", help="Path to vasprun.xml or directory containing it")
    effmass_parser.add_argument("--kpoints", default=None, help="Path to KPOINTS file for high-symmetry labels")
    effmass_parser.add_argument("--npoints", type=int, default=None, help="Fitting points on each side of extremum (default: 3)")
    effmass_parser.add_argument("--band-index", type=int, nargs="+", default=None, help="Manual 1-indexed band indices to fit")
    effmass_parser.add_argument("--plot", action=argparse.BooleanOptionalAction, default=None, help="Save parabolic fit plot")
    effmass_parser.add_argument("-o", "--output", default="valyte_effmass.png", help="Output plot filename (with --plot)")
    effmass_parser.add_argument("--save-data", action=argparse.BooleanOptionalAction, default=None, help="Save results as a .dat named after -o (default: valyte_effmass.dat)")
    effmass_parser.add_argument("--tol", type=float, default=None, help="Degeneracy tolerance in eV (default: 1e-3)")
    effmass_parser.add_argument("--format", choices=["png", "pdf", "svg"], default=None, help="Output figure format")
    effmass_parser.add_argument("--font", default=None, help="Font family (default: Arial, or the style's own font)")
    effmass_parser.add_argument("--bold", action=argparse.BooleanOptionalAction, default=None, help="Use bold font weight and thicker lines/ticks (use --no-bold for journal style)")
    effmass_parser.add_argument("--dpi", type=int, default=None, help="Output figure resolution DPI (default: 400)")
    effmass_parser.add_argument("--fontsize", type=float, default=None, help="Base font size in points; all labels scale with it")
    effmass_parser.add_argument("--style", choices=STYLE_NAMES, default=None, help="Plot style: default, xkcd (hand-drawn), legacy (classic boxed axes, outward ticks), dark (for dark slides), neon (glowing lines on dark), grid (light grid lines). lines only changes DOS plots")

    # Bandgap
    bandgap_parser = subparsers.add_parser("bandgap", help="Print electronic bandgap")
    _add_config_flags(bandgap_parser)
    bandgap_parser.add_argument("filepath", nargs="?", default=".", help="Path to vasprun.xml or directory containing it")

    # Combined Band + DOS Plot
    combined_parser = subparsers.add_parser("combined", help="Plot Band Structure and DOS side-by-side")
    _add_config_flags(combined_parser)
    combined_parser.add_argument("filepath", nargs="?", help="Path to vasprun.xml or directory containing it")
    combined_parser.add_argument("--vasprun", help="Explicit path to vasprun.xml (alternative to positional argument)")
    combined_parser.add_argument("--kpoints", help="Path to KPOINTS file (for labels)")
    combined_parser.add_argument("--dos", help="Path to vasprun.xml or directory for DOS data (if different from band structure)")
    combined_parser.add_argument("-e", "--elements", nargs="+", help="Elements/Orbitals to plot in DOS (e.g., 'Fe' or 'Fe(d)')")
    combined_parser.add_argument("-o", "--output", default="valyte_combined.png", help="Output filename")
    combined_parser.add_argument("--ylim", nargs=2, type=float, default=None, help="Energy range (min max, default: -4 4)")
    combined_parser.add_argument("--scale", type=float, default=None, help="Scaling factor for DOS axis (default: 1.0)")
    combined_parser.add_argument("--fermi", action=argparse.BooleanOptionalAction, default=None, help="Draw dashed horizontal line at Fermi level (E=0)")
    combined_parser.add_argument("--legend-cutoff", type=_fraction, default=None, help="Smallest peak, as a fraction of the largest, that gets a colour and a legend entry; smaller channels are drawn grey (0.0-1.0, default 0.10). Ignored for channels named with -e")
    combined_parser.add_argument("--font", default=None, help="Font family (default: Arial, or the style's own font)")
    combined_parser.add_argument("--width", type=float, default=None, help="Plot width in inches (default: 3.2)")
    combined_parser.add_argument("--height", type=float, default=None, help="Plot height in inches (default: 3.2)")
    combined_parser.add_argument("--save-data", action=argparse.BooleanOptionalAction, default=None, help="Save band and DOS data to text files")
    combined_parser.add_argument("--format", choices=["png", "pdf", "svg"], default=None, help="Output figure format")
    combined_parser.add_argument("--spin-resolved", action=argparse.BooleanOptionalAction, default=None, help="Plot spin-up/spin-down channels in distinct colors")
    combined_parser.add_argument("--bold", action=argparse.BooleanOptionalAction, default=None, help="Use bold font weight and thicker lines/ticks (use --no-bold for journal style)")
    combined_parser.add_argument("--dpi", type=int, default=None, help="Output figure resolution DPI (default: 400)")
    combined_parser.add_argument("--fontsize", type=float, default=None, help="Base font size in points; all labels scale with it")
    combined_parser.add_argument("--style", choices=STYLE_NAMES, default=None, help="Plot style: default, xkcd (hand-drawn), legacy (classic boxed axes, outward ticks), lines (no DOS fills), dark (for dark slides), neon (glowing lines on dark), grid (light grid lines)")
    combined_parser.add_argument("--colors-file", default=None, help="Path to JSON or text file mapping elements/orbitals to colors")
    combined_parser.add_argument("-c", "--colors", nargs="+", help="Custom colours: per series (Fe(d)=red O(p)=0072B2) and/or a plain list that replaces the palette (red blue)")
    combined_parser.add_argument("--palette", choices=PALETTE_NAMES, default=None, help="Colour palette for the projected DOS: wong (colour-blind safe), bright, or muted. Default: the style's own palette (wong for --style default and lines). -c/--colors and --colors-file override single series")

    return parser


def _handle_config_command(args):
    sub = args.config_command or "show"

    if sub == "init":
        try:
            written = init_config(
                path=args.output,
                local=args.local,
                force=args.force,
            )
            print(f"Created config file: {written}")
        except (FileExistsError, OSError) as e:
            print(f"Error: {e}")
            sys.exit(1)
        return

    if sub == "path":
        config_path = getattr(args, "config", None)
        no_config = getattr(args, "no_config", False)
        if config_path and no_config:
            print("Error: --config and --no-config cannot be used together.")
            sys.exit(1)

        env_path = os.environ.get("VALYTE_CONFIG")
        try:
            if no_config:
                active = []
            elif config_path:
                expanded = os.path.expanduser(config_path)
                if not os.path.isfile(expanded):
                    raise ConfigError(f"Config file not found: {config_path}")
                active = [os.path.abspath(expanded)]
            else:
                active = find_config_files()
        except ConfigError as e:
            print(f"Error: {e}")
            sys.exit(1)

        if active:
            print("Active config files (lowest → highest precedence):")
            for p in active:
                print(f"  {p}")
        else:
            print("Active config files: none")

        print(f"Default global path: {default_config_path()}")
        print(f"Local project path:  {local_config_path()}")
        if env_path:
            print(f"VALYTE_CONFIG:       {env_path}")
        else:
            extras = [p for p in global_config_candidates()[1:]]
            print(f"Also checked:        {', '.join(extras)}")
        return

    # show
    cfg = _load_runtime_config(args)
    print(cfg.format_summary(), end="")


def main(argv=None):
    parser = _build_parser()
    args = parser.parse_args(argv)

    if not args.command:
        parser.print_help()
        return

    if args.command == "config":
        _handle_config_command(args)
        return

    cfg = _load_runtime_config(args)

    if args.command == "dos":
        target_path = args.filepath if args.filepath else args.vasprun
        if not target_path:
            target_path = "."

        elements, plotting_config, colors_map, palette, default_colors = _dos_colour_args(
            args, cfg, "dos"
        )

        xlim = tuple(_opt(args.xlim, cfg, "dos", "xlim", [-6, 6]))
        ylim_val = _opt(args.ylim, cfg, "dos", "ylim", None)
        ylim = tuple(ylim_val) if ylim_val else None
        scale = _opt(args.scale, cfg, "dos", "scale", 1.0)
        fermi = _opt(args.fermi, cfg, "dos", "fermi", False)
        pdos_only = _opt(args.pdos, cfg, "dos", "pdos", False)
        legend_cutoff = _opt(args.legend_cutoff, cfg, "dos", "legend_cutoff", 0.10)
        font = _opt(args.font, cfg, "dos", "font", None)
        width_set = args.width is not None or cfg.get("dos", "width") is not None
        height_set = args.height is not None or cfg.get("dos", "height") is not None
        width = _opt(args.width, cfg, "dos", "width", 4.45)
        height = _opt(args.height, cfg, "dos", "height", 4.2)
        save_data = _opt(args.save_data, cfg, "dos", "save_data", False)
        fmt = _opt(args.format, cfg, "dos", "format", None)
        panels = _opt(args.panels, cfg, "dos", "panels", False)
        panel_by = _opt(args.panel_by, cfg, "dos", "panel_by", "element")
        bold = _opt(args.bold, cfg, "dos", "bold", True)
        dpi = _opt(args.dpi, cfg, "dos", "dpi", 400)
        fontsize = _opt(args.fontsize, cfg, "dos", "fontsize", None)
        style = _opt(args.style, cfg, "dos", "style", "default")

        try:
            dos_data, pdos_data = load_dos(target_path, elements)

            if panels:
                default_out = "valyte_dos_panels.png"
                out_file = args.output if args.output != "valyte_dos.png" else default_out
                panel_figsize = (
                    (width if width_set else None, height if height_set else None)
                    if (width_set or height_set)
                    else None
                )
                plot_dos_panels(
                    dos_data,
                    pdos_data,
                    out=_apply_format(out_file, fmt),
                    xlim=xlim,
                    ylim=ylim,
                    figsize=panel_figsize,
                    font=font,
                    show_fermi=fermi,
                    show_total=not pdos_only,
                    plotting_config=plotting_config,
                    scale_factor=scale,
                    save_data=save_data,
                    group_by=panel_by,
                    bold=bold,
                    dpi=dpi,
                    colors=colors_map,
                    palette=palette,
                    fontsize=fontsize,
                    style=style,
                    default_colors=default_colors,
                )
            else:
                plot_dos(
                    dos_data,
                    pdos_data,
                    out=_apply_format(args.output, fmt),
                    xlim=xlim,
                    ylim=ylim,
                    figsize=(width, height),
                    font=font,
                    show_fermi=fermi,
                    show_total=not pdos_only,
                    plotting_config=plotting_config,
                    legend_cutoff=legend_cutoff,
                    scale_factor=scale,
                    save_data=save_data,
                    bold=bold,
                    dpi=dpi,
                    colors=colors_map,
                    palette=palette,
                    fontsize=fontsize,
                    style=style,
                    default_colors=default_colors,
                )
        except Exception as e:
            print(f"Error: {e}")
            sys.exit(1)

    elif args.command == "supercell":
        try:
            create_supercell(
                poscar_path=args.input,
                nx=args.nx,
                ny=args.ny,
                nz=args.nz,
                output=args.output,
            )
        except Exception as e:
            print(f"Error: {e}")
            sys.exit(1)

    elif args.command == "fetch":
        output_format = _opt(args.format, cfg, "fetch", "output_format", None)
        cell = _opt(args.cell, cfg, "fetch", "cell", "primitive")
        limit = _opt(args.limit, cfg, "fetch", "limit", 10)
        stable = _opt(args.stable, cfg, "fetch", "stable", False)
        experimental = _opt(args.experimental, cfg, "fetch", "experimental", False)
        ehull_max = _opt(args.ehull_max, cfg, "fetch", "ehull_max", None)
        sort_by = _opt(args.sort, cfg, "fetch", "sort", "ehull")
        symprec = _opt(args.symprec, cfg, "fetch", "symprec", 0.01)
        force = _opt(args.force, cfg, "fetch", "force", False)
        timeout = _opt(args.timeout, cfg, "fetch", "timeout", 30.0)
        config_api_key = cfg.get("fetch", "api_key", None)

        try:
            fetch_materials(
                queries=args.queries,
                output=args.output,
                output_format=output_format,
                cell=cell,
                list_only=args.list_only,
                write_all=args.write_all,
                limit=limit,
                stable_only=stable,
                experimental_only=experimental,
                ehull_max=ehull_max,
                sort_by=sort_by,
                symprec=symprec,
                force=force,
                api_key=args.api_key,
                config_api_key=config_api_key,
                timeout=timeout,
            )
        except Exception as e:
            print(f"Error: {e}")
            sys.exit(1)

    elif args.command == "slab":
        if args.thickness is not None and args.layers is None:
            layers = None
            thickness = args.thickness
        else:
            layers = _opt(args.layers, cfg, "slab", "layers", None)
            thickness = _opt(args.thickness, cfg, "slab", "thickness", 10.0)

        if args.fix_layers is not None or args.fix_frac is not None:
            fix_layers = args.fix_layers
            fix_frac = args.fix_frac
        else:
            fix_layers = cfg.get("slab", "fix_layers", None)
            fix_frac = cfg.get("slab", "fix_frac", None)

        vacuum = _opt(args.vacuum, cfg, "slab", "vacuum", 15.0)
        repeat = tuple(_opt(args.repeat, cfg, "slab", "repeat", [1, 1]))
        symmetrize = _opt(args.symmetrize, cfg, "slab", "symmetrize", False)
        center = _opt(args.center, cfg, "slab", "center", True)
        orthogonal = _opt(args.orthogonal, cfg, "slab", "orthogonal", True)
        standardize = _opt(args.standardize, cfg, "slab", "standardize", True)
        primitive = _opt(args.primitive, cfg, "slab", "primitive", True)
        layer_tol = _opt(args.layer_tol, cfg, "slab", "layer_tol", 0.25)
        symprec = _opt(args.symprec, cfg, "slab", "symprec", 0.01)

        try:
            create_slab(
                poscar_path=args.input,
                miller_index=(args.h, args.k, args.l),
                output=args.output,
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
                termination=args.termination,
                write_all=args.write_all,
                list_only=args.list_only,
                layer_tol=layer_tol,
                symprec=symprec,
            )
        except Exception as e:
            print(f"Error: {e}")
            sys.exit(1)

    elif args.command == "kpt":
        potcar_func, potcar_overrides = cfg.potcar_settings()
        cfg_spacing = cfg.get("kpt", "spacing", 0.04)
        cfg_scheme = cfg.get("kpt", "scheme", "gamma")
        cfg_potcar = cfg.get("kpt", "potcar", True)
        try:
            noninteractive = any([
                args.input is not None,
                args.output is not None,
                args.spacing is not None,
                args.scheme is not None,
                args.potcar is not None,
            ])
            if noninteractive:
                generate_kpoints(
                    poscar_path=args.input or "POSCAR",
                    kspacing=args.spacing if args.spacing is not None else cfg_spacing,
                    scheme=args.scheme or cfg_scheme,
                    output=args.output or "KPOINTS",
                    generate_potcar_if_missing=args.potcar if args.potcar is not None else cfg_potcar,
                    potcar_functional=potcar_func,
                    potcar_overrides=potcar_overrides or None,
                )
            else:
                generate_kpoints_interactive(
                    default_spacing=cfg_spacing,
                    default_scheme=cfg_scheme,
                    generate_potcar_if_missing=cfg_potcar,
                    potcar_functional=potcar_func,
                    potcar_overrides=potcar_overrides or None,
                )
        except Exception as e:
            print(f"Error: {e}")
            sys.exit(1)

    elif args.command == "potcar":
        cfg_func, cfg_overrides = cfg.potcar_settings()
        functional = args.functional if args.functional is not None else (cfg_func or DEFAULT_FUNCTIONAL)
        try:
            overrides = {**cfg_overrides, **parse_potcar_overrides(args.potcar)}
            generate_potcar(
                poscar_path=args.input,
                functional=functional,
                output=args.output,
                overrides=overrides or None,
            )
        except Exception as e:
            print(f"Error: {e}")
            sys.exit(1)

    elif args.command == "ipr":
        details_opt = args.details if args.details is not None else cfg.get("ipr", "details", None)
        try:
            if args.bands:
                run_ipr(
                    procar_file=args.input,
                    band_text=" ".join(args.bands),
                    output=args.output,
                    show_details=bool(details_opt) if details_opt is not None else False,
                )
            else:
                run_ipr_interactive(
                    procar_file=args.input,
                    output=args.output,
                    show_details=details_opt,
                )
        except Exception as e:
            print(f"Error: {e}")
            sys.exit(1)

    elif args.command == "effmass":
        npoints = _opt(args.npoints, cfg, "effmass", "npoints", 3)
        tol = _opt(args.tol, cfg, "effmass", "tol", 1e-3)
        do_plot = _opt(args.plot, cfg, "effmass", "plot", False)
        save_data = _opt(args.save_data, cfg, "effmass", "save_data", False)
        fmt = _opt(args.format, cfg, "effmass", "format", None)
        font = _opt(args.font, cfg, "effmass", "font", None)
        bold = _opt(args.bold, cfg, "effmass", "bold", True)
        dpi = _opt(args.dpi, cfg, "effmass", "dpi", 400)
        fontsize = _opt(args.fontsize, cfg, "effmass", "fontsize", None)
        style = _opt(args.style, cfg, "effmass", "style", "default")

        try:
            results = compute_effective_masses(
                vasprun_path=args.vasprun,
                kpoints_path=args.kpoints,
                npoints=npoints,
                band_index=args.band_index,
                tol=tol,
            )
            print_results(results)

            if do_plot:
                plot_effective_mass(
                    results,
                    output=_apply_format(args.output, fmt),
                    dpi=dpi,
                    font=font,
                    bold=bold,
                    fontsize=fontsize,
                    style=style,
                )

            if save_data:
                save_results_dat(results, os.path.splitext(args.output)[0] + ".dat")
        except Exception as e:
            print(f"Error: {e}")
            sys.exit(1)

    elif args.command == "bz":
        symprec = _opt(args.symprec, cfg, "bz", "symprec", 0.01)
        mode = _opt(args.mode, cfg, "bz", "mode", "bradcrack")
        elev = _opt(args.elev, cfg, "bz", "elev", 22)
        azim = _opt(args.azim, cfg, "bz", "azim", 30)
        width = _opt(args.width, cfg, "bz", "width", 5.5)
        height = _opt(args.height, cfg, "bz", "height", 5.5)
        fmt = _opt(args.format, cfg, "bz", "format", None)
        font = _opt(args.font, cfg, "bz", "font", None)
        bold = _opt(args.bold, cfg, "bz", "bold", True)
        dpi = _opt(args.dpi, cfg, "bz", "dpi", 400)
        fontsize = _opt(args.fontsize, cfg, "bz", "fontsize", None)
        style = _opt(args.style, cfg, "bz", "style", "default")

        try:
            prim_std, path, kpoints = resolve_kpath(
                args.input, symprec=symprec, mode=mode)
            plot_brillouin_zone(
                prim_std, path, kpoints,
                output=_apply_format(args.output, fmt),
                figsize=(width, height),
                dpi=dpi,
                bold=bold,
                fontsize=fontsize,
                font=font,
                style=style,
                elev=elev,
                azim=azim,
            )
        except Exception as e:
            print(f"Error: {e}")
            sys.exit(1)

    elif args.command == "converge":
        save_data = _opt(args.save_data, cfg, "converge", "save_data", False)
        try:
            run_converge(
                path=args.path,
                save_data=save_data,
            )
        except Exception as e:
            print(f"Error: {e}")
            sys.exit(1)

    elif args.command == "diff":
        symprec = _opt(args.symprec, cfg, "diff", "symprec", 0.01)
        top = _opt(args.top, cfg, "diff", "top", 5)
        remove_drift = _opt(args.remove_drift, cfg, "diff", "remove_drift", False)
        bond_cutoff = _opt(args.bond_cutoff, cfg, "diff", "bond_cutoff", None)
        save_data = _opt(args.save_data, cfg, "diff", "save_data", False)
        try:
            run_diff(
                first=args.first,
                second=args.second,
                symprec=symprec,
                top=top,
                show_all=args.show_all,
                remove_drift=remove_drift,
                bond_cutoff=bond_cutoff,
                save_data=save_data,
                output=args.output,
            )
        except Exception as e:
            print(f"Error: {e}")
            sys.exit(1)

    elif args.command == "xrd":
        wavelength = _opt(args.wavelength, cfg, "xrd", "wavelength", "CuKa")
        two_theta = tuple(_opt(args.two_theta, cfg, "xrd", "two_theta", [10.0, 90.0]))
        fwhm = _opt(args.fwhm, cfg, "xrd", "fwhm", 0.25)
        profile = _opt(args.profile, cfg, "xrd", "profile", "voigt")
        annotate = _opt(args.annotate, cfg, "xrd", "annotate", True)
        label_cutoff = _opt(args.label_cutoff, cfg, "xrd", "label_cutoff", 10.0)
        top = _opt(args.top, cfg, "xrd", "top", 15)
        symprec = _opt(args.symprec, cfg, "xrd", "symprec", 0.01)
        do_plot = _opt(args.plot, cfg, "xrd", "plot", True)
        width_set = args.width is not None or cfg.get("xrd", "width") is not None
        height_set = args.height is not None or cfg.get("xrd", "height") is not None
        width = _opt(args.width, cfg, "xrd", "width", 6.0)
        height = _opt(args.height, cfg, "xrd", "height", 3.8)
        save_data = _opt(args.save_data, cfg, "xrd", "save_data", False)
        fmt = _opt(args.format, cfg, "xrd", "format", None)
        font = _opt(args.font, cfg, "xrd", "font", None)
        bold = _opt(args.bold, cfg, "xrd", "bold", True)
        dpi = _opt(args.dpi, cfg, "xrd", "dpi", 400)
        fontsize = _opt(args.fontsize, cfg, "xrd", "fontsize", None)
        style = _opt(args.style, cfg, "xrd", "style", "default")

        try:
            run_xrd(
                filepaths=args.filepaths or None,
                output=_apply_format(args.output, fmt),
                wavelength=wavelength,
                two_theta=two_theta,
                fwhm=fwhm,
                profile=profile,
                annotate=annotate,
                label_cutoff=label_cutoff,
                top=top,
                symprec=symprec,
                do_plot=do_plot,
                figsize=(width, height) if (width_set or height_set) else None,
                dpi=dpi,
                font=font,
                bold=bold,
                fontsize=fontsize,
                style=style,
                save_data=save_data,
            )
        except Exception as e:
            print(f"Error: {e}")
            sys.exit(1)

    elif args.command == "bandgap":
        try:
            bg = get_bandgap(args.filepath)
            print(f"Bandgap = {bg:.4f} eV")
        except Exception as e:
            print(f"Error: {e}")
            sys.exit(1)

    elif args.command == "combined":
        target_path = args.filepath if args.filepath else args.vasprun
        if not target_path:
            target_path = "."

        elements, plotting_config, colors_map, palette, default_colors = _dos_colour_args(
            args, cfg, "combined"
        )

        ylim = tuple(_opt(args.ylim, cfg, "combined", "ylim", [-4, 4]))
        scale = _opt(args.scale, cfg, "combined", "scale", 1.0)
        fermi = _opt(args.fermi, cfg, "combined", "fermi", False)
        legend_cutoff = _opt(args.legend_cutoff, cfg, "combined", "legend_cutoff", 0.10)
        font = _opt(args.font, cfg, "combined", "font", None)
        width = _opt(args.width, cfg, "combined", "width", 3.2)
        height = _opt(args.height, cfg, "combined", "height", 3.2)
        save_data = _opt(args.save_data, cfg, "combined", "save_data", False)
        fmt = _opt(args.format, cfg, "combined", "format", None)
        spin_resolved = _opt(args.spin_resolved, cfg, "combined", "spin_resolved", False)
        bold = _opt(args.bold, cfg, "combined", "bold", True)
        dpi = _opt(args.dpi, cfg, "combined", "dpi", 400)
        fontsize = _opt(args.fontsize, cfg, "combined", "fontsize", None)
        style = _opt(args.style, cfg, "combined", "style", "default")

        if os.path.isdir(target_path):
            vasprun_file = os.path.join(target_path, "vasprun.xml")
        else:
            vasprun_file = target_path

        kpoints_file = args.kpoints
        if not kpoints_file:
            base_dir = os.path.dirname(vasprun_file) or "."
            potential_kpoints = os.path.join(base_dir, "KPOINTS")
            if os.path.exists(potential_kpoints):
                kpoints_file = potential_kpoints

        try:
            plot_combined(
                vasprun_path=vasprun_file,
                kpoints_path=kpoints_file,
                dos_path=args.dos,
                elements=elements,
                plotting_config=plotting_config,
                output=_apply_format(args.output, fmt),
                ylim=ylim,
                figsize=(width, height),
                font=font,
                show_fermi=fermi,
                scale_factor=scale,
                legend_cutoff=legend_cutoff,
                save_data=save_data,
                spin_resolved=spin_resolved,
                bold=bold,
                dpi=dpi,
                colors=colors_map,
                palette=palette,
                fontsize=fontsize,
                style=style,
                default_colors=default_colors,
            )

        except Exception:
            import traceback
            traceback.print_exc()
            sys.exit(1)

    elif args.command == "band":
        if args.band_command == "kpt-gen":
            potcar_func, potcar_overrides = cfg.potcar_settings()
            npoints = _opt(args.npoints, cfg, "band.kpt_gen", "npoints", 40)
            symprec = _opt(args.symprec, cfg, "band.kpt_gen", "symprec", 0.01)
            mode = _opt(args.mode, cfg, "band.kpt_gen", "mode", "bradcrack")
            do_potcar = _opt(args.potcar, cfg, "band.kpt_gen", "potcar", True)
            try:
                generate_band_kpoints(
                    poscar_path=args.input,
                    npoints=npoints,
                    output=args.output,
                    symprec=symprec,
                    mode=mode,
                    generate_potcar_if_missing=do_potcar,
                    potcar_functional=potcar_func,
                    potcar_overrides=potcar_overrides or None,
                )
            except Exception as e:
                print(f"Error: {e}")
                sys.exit(1)
        else:
            ylim_val = _opt(args.ylim, cfg, "band", "ylim", None)
            ylim = tuple(ylim_val) if ylim_val else None
            font = _opt(args.font, cfg, "band", "font", None)
            tricolors = _opt(args.tricolors, cfg, "band", "tricolors", DEFAULT_TRICOLORS)
            lw = _opt(args.lw, cfg, "band", "lw", 2.0)
            width = _opt(args.width, cfg, "band", "width", 4.2)
            height = _opt(args.height, cfg, "band", "height", 4.2)
            save_data = _opt(args.save_data, cfg, "band", "save_data", False)
            fmt = _opt(args.format, cfg, "band", "format", None)
            spin_resolved = _opt(args.spin_resolved, cfg, "band", "spin_resolved", False)
            spin_cmap = _opt(args.spin_cmap, cfg, "band", "spin_cmap", "seismic")
            bold = _opt(args.bold, cfg, "band", "bold", True)
            dpi = _opt(args.dpi, cfg, "band", "dpi", 400)
            fontsize = _opt(args.fontsize, cfg, "band", "fontsize", None)
            style = _opt(args.style, cfg, "band", "style", "default")

            try:
                target_path = args.vasprun or "."
                if os.path.isdir(target_path):
                    target_path = os.path.join(target_path, "vasprun.xml")

                kpoints_path = args.kpoints
                if not kpoints_path:
                    base_dir = os.path.dirname(target_path)
                    potential_kpoints = os.path.join(base_dir, "KPOINTS")
                    if os.path.exists(potential_kpoints):
                        kpoints_path = potential_kpoints

                if args.spin_texture:
                    output = args.output if args.output != "valyte_band.png" \
                        else f"valyte_band_{args.spin_texture}.png"
                    plot_spin_texture_band_structure(
                        vasprun_path=target_path,
                        kpoints_path=kpoints_path,
                        output=_apply_format(output, fmt),
                        ylim=ylim,
                        figsize=(width, height),
                        font=font,
                        save_data=save_data,
                        spin_component=args.spin_texture,
                        cmap=spin_cmap,
                        bold=bold,
                        dpi=dpi,
                        fontsize=fontsize,
                        style=style,
                    )
                elif args.tricolor:
                    tri_labels = args.tri_labels if args.tri_labels else list(args.tricolor)
                    output = args.output if args.output != "valyte_band.png" else "valyte_band_orbital.png"
                    plot_orbital_band_structure(
                        vasprun_path=target_path,
                        kpoints_path=kpoints_path,
                        output=_apply_format(output, fmt),
                        ylim=ylim,
                        tricolor=args.tricolor,
                        tricolors=tricolors,
                        tri_labels=tri_labels,
                        lw=lw,
                        figsize=(width, height),
                        font=font,
                        save_data=save_data,
                        bold=bold,
                        dpi=dpi,
                        fontsize=fontsize,
                        style=style,
                    )
                else:
                    plot_band_structure(
                        vasprun_path=target_path,
                        kpoints_path=kpoints_path,
                        output=_apply_format(args.output, fmt),
                        ylim=ylim,
                        figsize=(width, height),
                        font=font,
                        save_data=save_data,
                        spin_resolved=spin_resolved,
                        bold=bold,
                        dpi=dpi,
                        fontsize=fontsize,
                        style=style,
                    )
            except Exception:
                import traceback

                traceback.print_exc()
                sys.exit(1)


if __name__ == "__main__":
    main()
