# CLI Reference

A complete reference for every Valyte command and flag. Use `valyte --help` or `valyte <command> --help` at any time for quick help.

---

## Global options

```bash
valyte [OPTIONS] COMMAND [ARGS]...
```

| Option | Description |
|---|---|
| `--version` | Show the Valyte version and exit |
| `--help` | Show available commands and exit |
| `--config PATH` | Load a specific TOML config file instead of auto-discovery (accepted before or after a subcommand) |
| `--no-config` | Ignore all user and local config files (accepted before or after a subcommand) |

---

## `valyte fetch`

Download crystal structure(s) from the Materials Project REST API (v2) by MP ID, chemical formula, or chemical system.

```bash
valyte fetch QUERY [QUERY ...] [options]
```

| Argument / Option | Default | Description |
|---|---|---|
| `QUERY` | *(required)* | MP ID(s) (`mp-149`), formula (`SrTiO3`), or chemical system (`Fe-O`) |
| `-o`, `--output` | `POSCAR` | Output filename (suffixed with `_<id>` for multiple structures) |
| `--format` | from `-o` extension | `poscar`, `cif`, or `json` |
| `--cell` | `primitive` | `primitive`, `conventional`, or `raw` |
| `-l`, `--list` | off | List matching entries without writing files |
| `--all` | off | Write all matching entries instead of only the top hit |
| `-n`, `--limit` | `10` | Max matches for formula/chemsys queries (1–1000) |
| `--stable` / `--no-stable` | off | Only thermodynamically stable entries |
| `--experimental` / `--no-experimental` | off | Only experimentally observed entries |
| `--ehull-max` | — | Maximum energy above hull (eV/atom) |
| `--sort` | `ehull` | Sort order: `ehull`, `gap`, `nsites`, or `eform` |
| `--symprec` | `0.01` | Symmetry precision for cell standardization |
| `--force` / `--no-force` | off | Overwrite existing output file(s) |
| `--api-key` | env/config | Materials Project API key (prefer `MP_API_KEY`) |
| `--timeout` | `30` | HTTP request timeout in seconds |

**Examples:**

```bash
valyte fetch mp-149
valyte fetch mp-149 --cell conventional -o POSCAR_Si
valyte fetch TiO2 --experimental --list
valyte fetch Fe-O --stable --all
```

---

## `valyte supercell`

Generate a supercell from a POSCAR file.

```bash
valyte supercell nx ny nz [options]
```

| Argument / Option | Default | Description |
|---|---|---|
| `nx ny nz` | *(required)* | Supercell dimensions along a, b, c |
| `-i`, `--input` | `POSCAR` | Input POSCAR file |
| `-o`, `--output` | `POSCAR_supercell` | Output filename |

**Examples:**

```bash
valyte supercell 2 2 2
valyte supercell 3 3 1 -i POSCAR_primitive -o POSCAR_3x3x1
```

---

## `valyte slab`

Generate surface slab(s) from a bulk structure along Miller indices `(h k l)`.

```bash
valyte slab h k l [options]
```

| Argument / Option | Default | Description |
|---|---|---|
| `h k l` | *(required)* | Miller indices (e.g. `1 1 1` or `1 -1 0`) |
| `-i`, `--input` | `POSCAR` | Input bulk structure file |
| `-o`, `--output` | `POSCAR_slab` | Output POSCAR filename |
| `--thickness` | `10.0` | Minimum slab thickness in Å |
| `--layers` | — | Exact number of atomic layers along the surface normal |
| `--vacuum` | `15.0` | Vacuum thickness in Å |
| `--repeat NX NY` | `1 1` | In-plane supercell repeat along `a` and `b` |
| `--fix-layers N` | — | Freeze the bottom `N` atomic layers via Selective Dynamics (`F F F`) |
| `--fix-frac F` | — | Freeze atoms in the bottom fraction (`0`–`1`) of the slab thickness |
| `--symmetrize` / `--no-symmetrize` | off | Generate symmetric top/bottom terminations |
| `--center` / `--no-center` | on | Center slab along `c` |
| `--orthogonal` / `--no-orthogonal` | on | Make `c` perpendicular to the surface plane |
| `--standardize` / `--no-standardize` | on | Standardize bulk input to conventional cell before slicing |
| `--primitive` / `--no-primitive` | on | Reduce to the primitive 2D surface cell |
| `-t`, `--termination` | `0` | Termination index to write when multiple exist |
| `--all` | off | Write all unique terminations (`<output>_0`, `<output>_1`, …) |
| `--list` | off | Print unique terminations without writing files |
| `--layer-tol` | `0.25` | Height tolerance in Å for grouping atomic layers |
| `--symprec` | `0.01` | Symmetry precision for standardization |

**Examples:**

```bash
valyte slab 1 1 1 --layers 4 --vacuum 15 --repeat 3 3 --fix-layers 2
valyte slab 0 0 1 --symmetrize --list
valyte slab 0 0 1 --symmetrize --all
valyte slab 1 -1 0 --thickness 12 --fix-frac 0.5 -o POSCAR_110
```

---

## `valyte kpt`

Generate KPOINTS for SCF or relaxation calculations.

```bash
valyte kpt [options]
```

With no options, `valyte kpt` runs interactively and prompts for:

1. K-mesh scheme — Monkhorst-Pack or Gamma
2. K-spacing in 2π/Å (e.g., `0.04`)

The optimal grid is calculated from the lattice vectors in your `POSCAR`.

| Option | Default | Description |
|---|---|---|
| `-i`, `--input` | `POSCAR` | Input POSCAR file |
| `-o`, `--output` | `KPOINTS` | Output KPOINTS file |
| `--spacing` | `0.04` | K-spacing in 2π/Å |
| `--scheme` | `gamma` | K-mesh scheme: `gamma` or `mp` |
| `--no-potcar` | off | Do not auto-generate POTCAR if missing |

**Examples:**

```bash
valyte kpt
valyte kpt --spacing 0.04 --scheme gamma
valyte kpt -i POSCAR_relaxed -o KPOINTS_scf --spacing 0.03 --scheme mp
valyte kpt --spacing 0.05 --no-potcar
```

---

## `valyte potcar`

Generate a POTCAR file from the species listed in your POSCAR.

```bash
valyte potcar [options]
```

| Option | Default | Description |
|---|---|---|
| `-i`, `--input` | `POSCAR` | Input POSCAR file |
| `-o`, `--output` | `POTCAR` | Output filename |
| `--functional` | `PBE_64` | POTCAR set: `PBE_64`, `PBE_54`, `PBE_52`, `PBE`, `LDA_64`, `LDA_54`, `LDA`, `PW91`, etc. |
| `--potcar` | — | Override the VASP-recommended POTCAR per element, e.g. `Fe=Fe_pv O=O_h` |

!!! important "Pymatgen configuration required"
    Set `PMG_VASP_PSP_DIR` in `~/.pmgrc.yaml`. See [pymatgen docs](https://pymatgen.org/installation.html#potcar-setup).

**Examples:**

```bash
valyte potcar
valyte potcar --potcar Fe=Fe_pv
valyte potcar --functional PBE_54
valyte potcar -i POSCAR_relaxed -o POTCAR_new
```

---

## `valyte band kpt-gen`

Generate a line-mode KPOINTS file with high-symmetry paths.

```bash
valyte band kpt-gen [options]
```

| Option | Default | Description |
|---|---|---|
| `-i`, `--input` | `POSCAR` | Input POSCAR file |
| `-n`, `--npoints` | `40` | K-points per segment |
| `-o`, `--output` | `KPOINTS` | Output filename |
| `--mode` | `bradcrack` | Path convention: `bradcrack`, `seekpath`, `latimer_munro`, `setyawan_curtarolo` |
| `--symprec` | `0.01` | Symmetry precision |

!!! important "Use POSCAR_standard for the calculation"
    If the input is not already the standard primitive cell, a `POSCAR_standard` file is written and a warning printed. You **must** then use this standardized cell for your band calculation — the k-path corresponds to this specific cell orientation.

**Examples:**

```bash
valyte band kpt-gen
valyte band kpt-gen -n 60
valyte band kpt-gen --mode seekpath
```

---

## `valyte band`

Plot the electronic band structure from `vasprun.xml`.

```bash
valyte band [options]
```

### Common options (all band modes)

| Option | Default | Description |
|---|---|---|
| `--vasprun` | `.` | Path to `vasprun.xml` or its parent directory |
| `--kpoints` | auto-detected | Path to `KPOINTS` file for high-symmetry labels |
| `--ylim` | `-4 4` | Energy window in eV |
| `-o`, `--output` | `valyte_band.png` | Output filename |
| `--font` | `Arial` (or the style's font) | Font family: `Arial`, `Helvetica`, `Times New Roman` |
| `--format` | from `-o` extension | Output figure format: `png`, `pdf`, or `svg` |
| `--dpi` | `400` | Output figure resolution in DPI |
| `--save-data` | off | Save band data to a `.dat` named after `-o` (default `valyte_band.dat`) |
| `--no-bold` | off | Use normal font weight and thinner lines/ticks (scientific style) |
| `--style` | `default` | Plot style: `default`, `xkcd` (hand-drawn), `legacy` (classic boxed axes, outward ticks, saturated colours), `dark`, `neon` or `grid`. See [Styles](dos.md#styles) |

### Tricolor mode

```bash
valyte band --tricolor SPEC1 SPEC2 SPEC3 [options]
```

| Option | Default | Description |
|---|---|---|
| `--tricolor` | — | 3 projection specs (required) |
| `--tricolors` | `#e74c3c #2ecc71 #3498db` | 3 colors for the triangle legend |
| `--tri-labels` | spec strings | Labels at triangle legend vertices |
| `--lw` | `2.0` | Band line width |

Spec formats: `s`, `p`, `d`, `f` (orbital), `Fe`, `O` (element), `Fe:d`, `O(p)` (element + orbital).

!!! note "Requires `LORBIT = 11` (or ≥ 10) in INCAR."

### Spin-resolved mode

```bash
valyte band --spin-resolved [options]
```

| Option | Default | Description |
|---|---|---|
| `--spin-resolved` | off | Enable spin-resolved mode |

Spin-up: solid blue. Spin-down: dashed red. Falls back to standard plot for non-magnetic calculations.

### Spin-texture mode

```bash
valyte band --spin-texture {sx,sy,sz} [options]
```

| Option | Default | Description |
|---|---|---|
| `--spin-texture` | — | Component to visualize: `sx`, `sy`, or `sz` |
| `--spin-cmap` | `seismic` | Diverging colormap (any matplotlib name) |
| `--lw` | `2.0` | Band line width |

!!! note "Requires `LSORBIT = .TRUE.` and `LORBIT ≥ 11` in INCAR."

**Examples:**

```bash
# Standard plot
valyte band --ylim -3 3 -o my_bands.png

# Tricolor orbital-resolved
valyte band --tricolor s p d --ylim -4 4

# Element-resolved
valyte band --tricolor Mo S Se --tricolors "#e74c3c" "#2ecc71" "#3498db" --ylim -3 3

# Spin-resolved
valyte band --spin-resolved --ylim -3 3

# Spin texture
valyte band --spin-texture sz --spin-cmap RdBu_r --ylim -2 2

# Vector output for publication
valyte band --format pdf

# Export data
valyte band --save-data
```

---

## `valyte dos`

Plot total and projected density of states from `vasprun.xml`.

```bash
valyte dos [path/to/vasprun.xml] [options]
```

| Option | Default | Description |
|---|---|---|
| `-e`, `--elements` | all | Elements/orbitals to plot (e.g. `Fe`, `Fe(d)`, `Fe(d):red`, `O(p):#2a9d8f`) |
| `--colors-file` | none | Path to JSON or text file mapping elements/orbitals to colors |
| `-c`, `--colors` | none | Custom colours: per series (`Fe(d)=red O(p)=0072B2`) and/or a plain list that replaces the palette (`red blue`) |
| `--palette` | `wong` | Colour palette for the projected DOS: `wong`, `bright` or `muted` (see [Colours](dos.md#colours)) |
| `--xlim` | `-6 6` | Energy range in eV |
| `--ylim` | auto | DOS range |
| `--scale` | `1.0` | Divide DOS values by this factor |
| `--fermi` | off | Draw dashed line at E = 0 |
| `--pdos` | off | Show only projected DOS (hide total) |
| `--legend-cutoff` | `0.10` | Channels whose peak is below this fraction of the largest are drawn grey and left out of the legend. Channels named with `-e` are always shown |
| `-o`, `--output` | `valyte_dos.png` | Output filename |
| `--font` | `Arial` (or the style's font) | Font family |
| `--format` | from `-o` extension | Output figure format: `png`, `pdf`, or `svg` |
| `--dpi` | `400` | Output figure resolution in DPI |
| `--save-data` | off | Save DOS data to a `.dat` named after `-o` (default `valyte_dos.dat`) |
| `--panels` | off | Split DOS into stacked panels (one per element) |
| `--panel-by` | `element` | Grouping for panels: `element` or `orbital` |
| `--no-bold` | off | Use normal font weight and thinner lines/ticks (scientific style) |
| `--style` | `default` | Plot style: `default`, `xkcd` (hand-drawn), `legacy` (classic boxed axes, outward ticks, saturated colours), `lines` (no DOS fills), `dark`, `neon` or `grid`. See [Styles](dos.md#styles) |

Element/orbital formats: `Fe` (element total), `Fe(d)` or `Fe:d` (specific orbital), `-e Fe O` (multiple elements), `Fe(d):D55E00` (inline colour/hex).

**Examples:**

```bash
valyte dos
valyte dos -e Fe O
valyte dos -e "Fe(d)" "O(p)" --colors-file colors.json
valyte dos -e Fe(d):D55E00 O(p):0072B2
valyte dos --palette bright
valyte dos ./run --xlim -5 5 --fermi -o my_dos.png
valyte dos -e Fe O --format svg
valyte dos -e Fe O --save-data
valyte dos --panels --colors-file colors.json
valyte dos --panels --panel-by orbital
valyte dos --panels --fermi -e Fe O
```


---

## `valyte ipr`

Compute the Inverse Participation Ratio from a `PROCAR` file.

```bash
valyte ipr [options]
```

Interactive mode — reads `PROCAR`, shows system info, prompts for band indices, and saves results to `ipr_procar.dat`.

Use `--bands` for non-interactive/batch runs.

| Option | Default | Description |
|---|---|---|
| `-i`, `--input` | `PROCAR` | Input PROCAR file |
| `-b`, `--bands` | interactive prompt | Band indices/ranges, e.g. `5`, `5-8`, or `5 8-10` |
| `-o`, `--output` | `ipr_procar.dat` | Output data filename |
| `--details` | off | Print per-k-point IPR values |

Band index input formats:

```
5           → single band
5 6 7       → multiple bands
5-7         → range (inclusive)
5 8-10 13   → mixed
```

Output columns: `Band`, `Energy (eV)`, `IPR`, `N_eff (= 1/IPR)`.

!!! note "Requires `LORBIT = 11` (or ≥ 10) to write atom-projected orbital weights into PROCAR."

**Examples:**

```bash
valyte ipr
valyte ipr --bands 5-8
valyte ipr -i PROCAR -b 5 8-10 13 -o defect_ipr.dat
valyte ipr --bands 6 --details
```

---

## `valyte effmass`

Compute carrier effective masses at VBM and CBM by parabolic fitting.

```bash
valyte effmass [options]
```

| Option | Default | Description |
|---|---|---|
| `--vasprun` | `.` | Path to `vasprun.xml` or directory |
| `--kpoints` | auto-detected | Path to `KPOINTS` file |
| `--npoints` | `3` | K-points on each side of extremum for fitting |
| `--band-index` | auto | Manual 1-indexed band indices to fit |
| `--tol` | `1e-3` | Degeneracy tolerance in eV |
| `--plot` | off | Save parabolic fit plot |
| `-o`, `--output` | `valyte_effmass.png` | Output plot filename (with `--plot`) |
| `--format` | from `-o` extension | Output figure format: `png`, `pdf`, or `svg` |
| `--dpi` | `400` | Output figure resolution in DPI (used with `--plot`) |
| `--save-data` | off | Save results to a `.dat` named after `-o` (default `valyte_effmass.dat`) |
| `--no-bold` | off | Use normal font weight and thinner lines/ticks (scientific style) |
| `--style` | `default` | Plot style: `default`, `xkcd` (hand-drawn), `legacy` (classic boxed axes, outward ticks, saturated colours), `dark`, `neon` or `grid`. See [Styles](dos.md#styles) |
| `--font` | `Arial` (or the style's font) | Font family |

!!! warning "Requires a line-mode band structure calculation. SCF calculations will raise an error."

**Examples:**

```bash
valyte effmass
valyte effmass --npoints 5
valyte effmass --plot -o effmass.png
valyte effmass --plot --format pdf
valyte effmass --save-data
```

---

## `valyte converge`

Print a per-ionic-step convergence table for a structural relaxation, from
`OSZICAR` and `OUTCAR`.

```bash
valyte converge [path] [options]
```

| Option | Default | Description |
|---|---|---|
| `path` | `.` | Directory or path to `OSZICAR` |
| `--save-data` | off | Save data to `valyte_converge.dat` |

The convergence criterion is read from `EDIFFG` (`INCAR` first, then the
`OUTCAR` echo): negative is a force threshold in eV/Å, positive an energy
threshold in eV.

**Examples:**

```bash
valyte converge
valyte converge /path/to/run
valyte converge /path/to/run/OSZICAR
valyte converge --save-data
```

---

## `valyte diff`

Compare two crystal structures (`POSCAR` vs `CONTCAR` by default) to inspect structural changes after a relaxation: space group, lattice parameters and volume, minimum-image atomic displacements, and first-shell nearest-neighbor bond lengths.

```bash
valyte diff [first] [second] [options]
```

| Argument / Option | Default | Description |
|---|---|---|
| `first` | `POSCAR` | Initial structure file, or a calculation directory containing `POSCAR` and `CONTCAR` |
| `second` | `CONTCAR` | Final structure file (omit when passing a directory or using the current directory) |
| `--symprec` | `0.01` | Symmetry precision for space-group detection |
| `--top` | `5` | Number of largest atomic movers to display |
| `--all` | off | Print displacements for every atom |
| `--remove-drift` / `--no-remove-drift` | off | Subtract global center-of-mass drift before reporting displacements |
| `--bond-cutoff` | `3.5` | Neighbor search cutoff in Å for first-shell bond-length comparison |
| `--save-data` | off | Save per-atom displacements to a `.dat` file |
| `-o`, `--output` | `valyte_diff.dat` | Output data filename used with `--save-data` |

**Examples:**

```bash
valyte diff
valyte diff /path/to/relax
valyte diff POSCAR CONTCAR --all --save-data
valyte diff struct_a.vasp struct_b.vasp --remove-drift
```

---

## `valyte xrd`

Simulate and plot powder X-ray diffraction (XRD) patterns from one or more crystal structures (`POSCAR`, `CONTCAR`, `CIF`, etc.), with `(hkl)` Bragg reflection labels and a terminal peak table. Passing multiple files stacks their patterns in aligned panels for comparison.

```bash
valyte xrd [file1 file2 ...] [options]
```

| Argument / Option | Default | Description |
|---|---|---|
| `filepaths` | `POSCAR` | One or more structure files |
| `-o`, `--output` | `valyte_xrd.png` | Output figure filename |
| `-w`, `--wavelength` | `CuKa` | Radiation name (`CuKa`, `MoKa`, `CoKa`, `FeKa`, `CrKa`, `AgKa`, `CuKa1`, …) or custom wavelength in Å |
| `--two-theta MIN MAX` | `10 90` | $2\theta$ range in degrees |
| `--profile` | `voigt` | Peak shape: `voigt` (pseudo-Voigt), `gaussian`, `lorentzian`, or `sticks` |
| `--fwhm` | `0.25` | Peak FWHM broadening in degrees (`0` draws sticks) |
| `--annotate` / `--no-annotate` | on | Label strong Bragg peaks with `(hkl)` indices |
| `--label-cutoff` | `10` | Minimum relative intensity (0–100%) to annotate |
| `--top` | `15` | Number of strongest peaks printed in the terminal table (`0` for all) |
| `--symprec` | `0.01` | Symmetry precision for space group and reflection grouping |
| `--plot` / `--no-plot` | on | Save XRD figure (`--no-plot` prints only the peak table) |
| `--width`, `--height` | `6.0`, `3.8` | Plot dimensions in inches |
| `--save-data` | off | Save plotted profile (or stick peaks) to a `.dat` file named after `-o` |
| `--format` | from `-o` extension | Output figure format: `png`, `pdf`, or `svg` |
| `--dpi` | `400` | Output figure resolution in DPI |
| `--font` | `Arial` (or style font) | Font family |
| `--fontsize` | `12` | Base font size in points |
| `--bold` / `--no-bold` | on | Bold vs normal journal font weight |
| `--style` | `default` | Plot style (`default`, `xkcd`, `legacy`, `lines`, `dark`, `neon`, `grid`) |

**Examples:**

```bash
valyte xrd
valyte xrd POSCAR --wavelength MoKa --two-theta 5 60
valyte xrd phase_a.cif phase_b.cif --style legacy --format pdf
valyte xrd POSCAR --profile sticks --save-data
valyte xrd POSCAR --no-plot --top 25
```

---

## `valyte combined`

Plot the electronic band structure and the projected DOS side-by-side. The energy axes are automatically aligned relative to the Fermi level (E = 0). Total DOS is never shown; only the projected DOS (PDOS) is plotted.

```bash
valyte combined [path] [options]
```

| Option | Default | Description |
|---|---|---|
| `path` | `.` | Directory containing `vasprun.xml` or direct path to `vasprun.xml` |
| `--vasprun` | — | Explicit path to `vasprun.xml` (alternative to positional argument) |
| `--kpoints` | auto-detected | Path to `KPOINTS` file (for high-symmetry labels) |
| `--dos` | same as band | Path to `vasprun.xml` or directory for DOS data (if different from band structure) |
| `-e`, `--elements` | all | Elements/orbitals to plot in the DOS panel |
| `--colors-file` | none | Path to JSON or text file mapping elements/orbitals to colors |
| `-c`, `--colors` | none | Custom colours: per series (`Fe(d)=red O(p)=0072B2`) and/or a plain list that replaces the palette (`red blue`) |
| `--palette` | `wong` | Colour palette for the projected DOS: `wong`, `bright` or `muted` (see [Colours](dos.md#colours)) |
| `-o`, `--output` | `valyte_combined.png` | Output plot filename |
| `--ylim` | `-4 4` | Shared energy range in eV |
| `--scale` | `1.0` | Scaling factor for the DOS axis |
| `--fermi` | off | Draw dashed horizontal line at the Fermi level (E = 0) |
| `--legend-cutoff` | `0.10` | Channels whose peak is below this fraction of the largest are drawn grey and left out of the legend. Channels named with `-e` are always shown |
| `--font` | `Arial` (or the style's font) | Font family |
| `--width` | `3.2` | Plot width in inches |
| `--height` | `3.2` | Plot height in inches |
| `--save-data` | off | Save both band and DOS data to text files |
| `--format` | from `-o` extension | Output figure format: `png`, `pdf`, or `svg` |
| `--dpi` | `400` | Output figure resolution in DPI |
| `--spin-resolved` | off | Plot spin-up/spin-down channels in distinct colors |
| `--no-bold` | off | Use normal font weight and thinner lines/ticks (scientific style) |
| `--style` | `default` | Plot style: `default`, `xkcd` (hand-drawn), `legacy` (classic boxed axes, outward ticks, saturated colours), `lines` (no DOS fills), `dark`, `neon` or `grid`. See [Styles](dos.md#styles) |

**Examples:**

```bash
valyte combined
valyte combined -e Fe O --ylim -3 3
valyte combined -e "Fe(d)" "O(p)" --colors-file colors.json
valyte combined --fermi --no-bold
valyte combined --palette muted
valyte combined --save-data --format pdf
```

---

## `valyte bz`

Draw the first Brillouin zone with the suggested high-symmetry k-path.

```bash
valyte bz [options]
```

| Option | Default | Description |
|---|---|---|
| `-i`, `--input` | `POSCAR` | Input structure |
| `-o`, `--output` | `valyte_bz.png` | Output plot filename |
| `--mode` | `bradcrack` | `bradcrack`, `seekpath`, `hinuma`, `setyawan_curtarolo`, `latimer_munro` |
| `--symprec` | `0.01` | Symmetry precision |
| `--elev` | `22` | Viewing elevation in degrees |
| `--azim` | `30` | Viewing azimuth in degrees |
| `--width` | `5.5` | Plot width in inches |
| `--height` | `5.5` | Plot height in inches |
| `--format` | from `-o` extension | `png`, `pdf`, or `svg` |
| `--dpi` | `400` | Output figure resolution |
| `--fontsize` | per-plot default | Base font size in points |
| `--no-bold` | off | Normal font weight and thinner lines |
| `--style` | `default` | Plot style: `default`, `xkcd` (hand-drawn), `legacy` (classic boxed axes, outward ticks, saturated colours), `dark`, `neon` or `grid`. See [Styles](dos.md#styles) |
| `--font` | — | Font family for labels (`Arial`, `Helvetica`, `Times New Roman`); unset keeps the default math font |

**Examples:**

```bash
valyte bz
valyte bz --mode seekpath
valyte bz --elev 60 --azim 120
valyte bz --fontsize 18 --format pdf
```

---

## `valyte bandgap`

Print the band gap read from `vasprun.xml` and nothing else.

```bash
valyte bandgap [filepath]
```

| Option | Default | Description |
|---|---|---|
| `filepath` | `.` | Directory or path to `vasprun.xml` |

There are no other flags. The output is a single line:

```
Bandgap = 1.1743 eV
```

Only the magnitude is reported. For the VBM and CBM positions, or for whether
the gap is direct, use [`valyte effmass`](#valyte-effmass) or read the band
structure with [`valyte band`](#valyte-band).

**Examples:**

```bash
valyte bandgap
valyte bandgap /path/to/run
valyte bandgap /path/to/run/vasprun.xml
```

---

## `valyte config`

Inspect or generate a TOML user configuration file for persistent defaults.

```bash
valyte config [show|init|path] [options]
```

| Subcommand / Option | Default | Description |
|---|---|---|
| `show` *(default)* | — | Print active config files and merged settings |
| `path` | — | Print active config files and search paths |
| `init` | — | Write a commented starter config file |
| `--local` | off | With `init`: create `./.valyte.toml` instead of the global config |
| `-o`, `--output` | `~/.config/valyte/config.toml` | With `init`: explicit path to write |
| `--force` | off | With `init`: overwrite an existing file |

**Precedence (lowest → highest):**

1. Built-in Valyte defaults
2. Global config: `$VALYTE_CONFIG`, else first found of `~/.config/valyte/config.toml` (respecting `$XDG_CONFIG_HOME`), `~/.valyte.toml`, `~/.valyterc`
3. Project-local config: `./.valyte.toml`
4. Command-line flags (`--bold`/`--no-bold`, `--save-data`/`--no-save-data`, etc.)

**Supported sections:** top-level shared keys (`style`, `format`, `dpi`, `font`, `fontsize`, `bold`, `save_data`, `palette`, `colors_file`, `functional`), `[colors]`, `[dos]`, `[band]`, `[band.kpt-gen]`, `[combined]`, `[effmass]`, `[bz]`, `[kpt]`, `[potcar]` (and `[potcar.overrides]`), `[fetch]`, `[slab]`, `[diff]`, `[xrd]`, `[ipr]`, `[converge]`.

**Examples:**

```bash
valyte config init
valyte config init --local
valyte config show
valyte config path
valyte --no-config dos
valyte dos --config paper.toml
```
