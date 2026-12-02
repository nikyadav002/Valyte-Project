# Pre-processing

Valyte provides four pre-processing utilities for setting up VASP calculations — supercell generation, surface slab construction, k-point grids, and automatic POTCAR generation.

!!! tip "Band structure k-paths"
    For line-mode KPOINTS (band structure calculations), see [`valyte band kpt-gen`](band.md#1-generate-kpoints) instead.

---

## Supercell

Generate a supercell from a POSCAR file.

```bash
valyte supercell nx ny nz [options]
```

| Option | Default | Description |
|---|---|---|
| `-i`, `--input` | `POSCAR` | Input POSCAR file |
| `-o`, `--output` | `POSCAR_supercell` | Output filename |

```bash
# 2×2×2 supercell
valyte supercell 2 2 2

# 3×3×1 slab supercell with custom filenames
valyte supercell 3 3 1 -i POSCAR_primitive -o POSCAR_3x3x1
```

---

## Surface Slab

Slice a surface slab along Miller indices `(h k l)` from a bulk structure (`POSCAR`, `CONTCAR`, or `CIF`).

```bash
valyte slab h k l [options]
```

By default, the input bulk cell is standardized to its conventional cell before slicing, the `c`-axis is made orthogonal to the surface plane, the slab is centered with exact vacuum thickness, and sites are grouped by species in the same order as the input `POSCAR`.

| Option | Default | Description |
|---|---|---|
| `h k l` | *(required)* | Miller indices (negative values like `1 -1 0` are supported) |
| `-i`, `--input` | `POSCAR` | Input bulk structure file |
| `-o`, `--output` | `POSCAR_slab` | Output POSCAR filename |
| `--thickness` | `10.0` | Minimum slab thickness in Å (ignored if `--layers` is set) |
| `--layers` | — | Exact number of atomic layers along the surface normal |
| `--vacuum` | `15.0` | Vacuum thickness in Å |
| `--repeat NX NY` | `1 1` | In-plane supercell repeat along `a` and `b` |
| `--fix-layers N` | — | Freeze the bottom `N` atomic layers with Selective Dynamics (`F F F`) |
| `--fix-frac F` | — | Freeze atoms in the bottom fraction (`0`–`1`) of the slab thickness |
| `--symmetrize` | off | Generate symmetric top and bottom surface terminations |
| `--center` / `--no-center` | on | Center the slab along `c` |
| `--orthogonal` / `--no-orthogonal` | on | Make `c` perpendicular to the surface plane |
| `--standardize` / `--no-standardize` | on | Standardize bulk input to conventional cell before slicing |
| `--primitive` / `--no-primitive` | on | Reduce to the primitive 2D surface cell |
| `-t`, `--termination` | `0` | Termination index to write when multiple exist |
| `--all` | off | Write all unique terminations (`<output>_0`, `<output>_1`, …) |
| `--list` | off | Print the terminations table without writing any files |
| `--layer-tol` | `0.25` | Height tolerance in Å for grouping atoms into layers |
| `--symprec` | `0.01` | Symmetry precision for standardization |

```bash
# 4-layer (111) slab with 15 Å vacuum, 3×3 surface supercell, bottom 2 layers frozen
valyte slab 1 1 1 --layers 4 --vacuum 15 --repeat 3 3 --fix-layers 2

# Inspect all symmetric (001) terminations of a compound before writing
valyte slab 0 0 1 --symmetrize --list

# Write all unique terminations to POSCAR_slab_0, POSCAR_slab_1, ...
valyte slab 0 0 1 --symmetrize --all

# Freeze bottom half of a 12 Å slab
valyte slab 1 1 0 --thickness 12 --vacuum 18 --fix-frac 0.5 -o POSCAR_110
```

---

## K-Points — SCF grid

Generate a `KPOINTS` file for SCF or relaxation calculations.

```bash
valyte kpt
```

With no flags, the command runs interactively and prompts for:

1. **K-mesh scheme** — Monkhorst-Pack or Gamma
2. **K-spacing** — in units of 2π/Å (e.g. `0.04`)

The optimal k-grid dimensions are automatically calculated from the lattice vectors in your `POSCAR`.

For batch scripts or cluster workflows, provide the settings directly:

```bash
valyte kpt --spacing 0.04 --scheme gamma
valyte kpt -i POSCAR_relaxed -o KPOINTS_scf --spacing 0.03 --scheme mp
valyte kpt --spacing 0.05 --no-potcar
```

| Option | Default | Description |
|---|---|---|
| `-i`, `--input` | `POSCAR` | Input POSCAR file |
| `-o`, `--output` | `KPOINTS` | Output KPOINTS file |
| `--spacing` | `0.04` | K-spacing in 2π/Å |
| `--scheme` | `gamma` | K-mesh scheme: `gamma` or `mp` |
| `--no-potcar` | off | Skip automatic POTCAR generation |

!!! tip
    A k-spacing of 0.03–0.05 (2π/Å) is typical for DFT calculations. Use smaller values (denser grids) for metals or accurate total energy convergence.

---

## POTCAR

Generate a `POTCAR` file from the species listed in your POSCAR.

```bash
valyte potcar [options]
```

| Option | Default | Description |
|---|---|---|
| `-i`, `--input` | `POSCAR` | Input POSCAR file |
| `-o`, `--output` | `POTCAR` | Output filename |
| `--functional` | `PBE_64` | POTCAR set |
| `--potcar` | — | Per-element overrides, e.g. `Fe=Fe_pv O=O_h` |

Each element gets the potential VASP recommends in the [potpaw.64 PBE table](https://www.vasp.at/wiki/index.php/Available_pseudopotentials) (for example `Ti_sv`, `Ga_d`, `Ba_sv`, `Gd_3`); elements without a recommended variant use the plain symbol. The choice for each element is printed when the POTCAR is written.

**Available functionals:** `PBE_64`, `PBE_54`, `PBE_52`, `PBE`, `LDA_64`, `LDA_54`, `LDA`, `PW91`, and others supported by Pymatgen.

```bash
# VASP-recommended potentials, PBE_64
valyte potcar

# Use Fe_pv instead of the recommended Fe
valyte potcar --potcar Fe=Fe_pv

# Use PBE_54
valyte potcar --functional PBE_54

# Custom input and output
valyte potcar -i POSCAR_relaxed -o POTCAR_new
```

!!! important "Pymatgen configuration required"
    This command uses Pymatgen to locate your VASP pseudopotential files. You must set `PMG_VASP_PSP_DIR` in `~/.pmgrc.yaml` to point to the directory containing your PAW potentials.

    ```yaml
    PMG_VASP_PSP_DIR: /path/to/your/pseudopotentials
    ```

    See the [pymatgen documentation](https://pymatgen.org/installation.html#potcar-setup) for full setup instructions, or the [FAQ → POTCAR errors](faq.md#valueerror-no-potcar-for-element--or-pymatgen-errors) for troubleshooting.
