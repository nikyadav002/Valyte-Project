"""Inverse participation ratio (IPR) from VASP PROCAR."""

import math
import os
import re
import numpy as np


_RE_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?"
_RE_WEIGHT = re.compile(rf"weight\s*=\s*({_RE_NUM})")
_RE_ENERGY = re.compile(rf"energy\s*({_RE_NUM})")


def _resolve_procar(filename="PROCAR"):
    """Resolve a PROCAR file path or directory (supporting PROCAR.gz)."""
    if os.path.isdir(filename):
        for name in ("PROCAR", "PROCAR.gz"):
            candidate = os.path.join(filename, name)
            if os.path.isfile(candidate):
                return candidate
        raise FileNotFoundError(f"{os.path.join(filename, 'PROCAR')} not found")
    if os.path.exists(filename):
        return filename
    if filename == "PROCAR" and os.path.isfile("PROCAR.gz"):
        return "PROCAR.gz"
    raise FileNotFoundError(f"{filename} not found")


def _open_procar(filename):
    if filename.endswith(".gz"):
        import gzip
        return gzip.open(filename, "rt", errors="replace")
    return open(filename, "r", errors="replace")


def _parse_float(token):
    val = float(token.replace("D", "e").replace("d", "e"))
    if not math.isfinite(val):
        raise ValueError(f"Non-finite float: {token!r}")
    return val


def _parse_header_counts(line):
    nums = [int(x) for x in re.findall(r"\d+", line)]
    if len(nums) < 3 or any(n <= 0 for n in nums[:3]):
        raise ValueError(
            "PROCAR header does not contain positive k-points, bands, and ions"
        )
    return nums[0], nums[1], nums[2]


def _read_procar_first_header(filename="PROCAR"):
    """Read only the first PROCAR header line: (nkpts, nbands, natoms).

    Stops immediately once the first header line is found (O(1) on multi-GB files).
    """
    resolved = _resolve_procar(filename)
    with _open_procar(resolved) as fh:
        for line in fh:
            if "k-points" in line and "bands" in line:
                return _parse_header_counts(line)
    raise ValueError("Could not find PROCAR header with k-points/bands/ions")


def read_procar_header(filename="PROCAR"):
    """Read the PROCAR header: (nkpts, nbands, natoms, nspin).

    `nspin` counts how many times the header repeats, which is 2 for ISPIN=2.
    """
    resolved = _resolve_procar(filename)

    first = None
    nspin = 0
    with _open_procar(resolved) as fh:
        for line in fh:
            if "k-points" in line and "bands" in line:
                nspin += 1
                if first is None:
                    first = _parse_header_counts(line)
            elif first is not None and nspin >= 2:
                break

    if first is None:
        raise ValueError("Could not find PROCAR header with k-points/bands/ions")

    nkpts, nbands, natoms = first
    return nkpts, nbands, natoms, min(max(nspin, 1), 2)


def read_procar(filename="PROCAR", wanted_bands=None, return_seen=False):
    """Stream a PROCAR in a single pass and extract per-atom charge projections.

    Returns (proj, energies, weights, nkpts, nbands, natoms, nspin) — or an
    8-tuple appending `bands_seen` when ``return_seen=True`` — where
    proj[spin][ik][ib] is a list of natoms per-atom weights (empty for bands
    that were not requested) and energies[spin][ik][ib] is the eigenvalue.

    `wanted_bands` is a set of 0-indexed band numbers; anything else is skipped
    without being stored, which keeps memory flat on large files.

    Handles ISPIN=2 (discovering the second spin channel dynamically during the
    single pass), non-collinear runs (ignoring mx/my/mz blocks even when
    NIONS == 1 omits "tot" rows), LORBIT=12 phase blocks, fused energy columns
    (e.g. ``energy-1234.56789012``), and truncated/overrun files.
    """
    resolved = _resolve_procar(filename)

    nkpts = nbands = natoms = 0
    header_seen = False
    header_count = 0

    proj = []
    energies = []
    bands_seen = []
    weights = []

    cur_spin = -1
    spin_kcount = 0
    ik = ib = -1
    in_charge_block = False      # only the first ion block per band is charge
    ion_rows_in_band = 0
    overrun = extra_headers = bad_rows = bad_energies = 0

    with _open_procar(resolved) as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue

            if "k-points" in line and "bands" in line:
                header_count += 1
                if not header_seen:
                    nkpts, nbands, natoms = _parse_header_counts(line)
                    header_seen = True
                    weights = [None] * nkpts
                    proj.append([[[] for _ in range(nbands)] for _ in range(nkpts)])
                    energies.append([[0.0 for _ in range(nbands)] for _ in range(nkpts)])
                    bands_seen.append([0] * nkpts)
                    cur_spin = 0
                    spin_kcount = 0
                    ik = ib = -1
                    in_charge_block = False
                    ion_rows_in_band = 0
                elif header_count == 2:
                    proj.append([[[] for _ in range(nbands)] for _ in range(nkpts)])
                    energies.append([[0.0 for _ in range(nbands)] for _ in range(nkpts)])
                    bands_seen.append([0] * nkpts)
                    cur_spin = 1
                    spin_kcount = 0
                    ik = ib = -1
                    in_charge_block = False
                    ion_rows_in_band = 0
                else:
                    extra_headers += 1
                    cur_spin = -1
                    ik = ib = -1
                    in_charge_block = False
                continue

            if not header_seen or cur_spin < 0:
                continue

            if line.startswith("k-point"):
                if spin_kcount >= nkpts:
                    overrun += 1
                    ik = ib = -1          # refuse to wrap onto earlier data
                    in_charge_block = False
                    continue
                ik = spin_kcount
                spin_kcount += 1
                ib = -1
                in_charge_block = False
                ion_rows_in_band = 0
                m = _RE_WEIGHT.search(line)
                if m and cur_spin == 0:
                    try:
                        weights[ik] = _parse_float(m.group(1))
                    except ValueError:
                        pass
                continue

            if ik < 0:
                continue                    # inside an overrun block

            if line.startswith("band"):
                ib += 1
                in_charge_block = True
                ion_rows_in_band = 0
                if 0 <= ib < nbands and (wanted_bands is None or ib in wanted_bands):
                    me = _RE_ENERGY.search(line)
                    if me:
                        try:
                            energies[cur_spin][ik][ib] = _parse_float(me.group(1))
                        except ValueError:
                            bad_energies += 1
                    else:
                        bad_energies += 1
                continue

            # A "tot" line closes the charge block; later blocks are mx/my/mz
            # or phase factors and must not be mixed into the charge weights.
            if line.startswith("tot"):
                if in_charge_block and 0 <= ib < nbands and ion_rows_in_band > 0:
                    if ib + 1 > bands_seen[cur_spin][ik]:
                        bands_seen[cur_spin][ik] = ib + 1
                in_charge_block = False
                continue

            if in_charge_block and line[0].isdigit():
                ion_rows_in_band += 1
                if 0 <= ib < nbands and (wanted_bands is None or ib in wanted_bands):
                    parts = line.split()
                    try:
                        proj[cur_spin][ik][ib].append(_parse_float(parts[-1]))
                    except (ValueError, IndexError):
                        bad_rows += 1
                # Stop after `natoms` rows so NIONS == 1 (where VASP omits "tot")
                # never mixes subsequent mx/my/mz or LORBIT=12 phase blocks into charge.
                if ion_rows_in_band >= natoms:
                    if 0 <= ib < nbands and ib + 1 > bands_seen[cur_spin][ik]:
                        bands_seen[cur_spin][ik] = ib + 1
                    in_charge_block = False

    if not header_seen:
        raise ValueError("Could not find PROCAR header with k-points/bands/ions")

    nspin = len(proj)

    if extra_headers:
        print(f"Warning: PROCAR contains {extra_headers} unexpected extra spin "
              "header(s); extra blocks were ignored.")
    if overrun:
        print(f"Warning: PROCAR holds {overrun} more k-point block(s) than the "
              f"header declares ({nspin} x {nkpts}); the extra blocks were ignored.")
    if bad_rows:
        print(f"Warning: {bad_rows} ion row(s) could not be parsed and were skipped.")
    if bad_energies:
        print(f"Warning: {bad_energies} band energ(ies) could not be parsed "
              f"and are reported as 0.0 eV.")

    parsed = [w for w in weights if w is not None]
    if not parsed or any(w == 0 for w in parsed):
        # No weights, or a hybrid run where the band-structure k-points carry
        # weight 0.  Weighting there would silently drop exactly the k-points
        # of interest, so fall back to a plain mean.
        if parsed and any(w == 0 for w in parsed):
            print("Note: PROCAR contains zero-weight k-points; using an "
                  "unweighted average over k-points.")
        weights = [1.0 / nkpts] * nkpts
    else:
        mean_w = sum(parsed) / len(parsed)
        weights = [mean_w if w is None else w for w in weights]
        total = sum(weights)
        if total > 0:
            weights = [w / total for w in weights]
        else:
            weights = [1.0 / nkpts] * nkpts

    if return_seen:
        return proj, energies, weights, nkpts, nbands, natoms, nspin, bands_seen
    return proj, energies, weights, nkpts, nbands, natoms, nspin


def compute_ipr_atomic(projections):
    """Compute atomic IPR from atomic projections."""
    projections = np.asarray(projections, dtype=float)
    if projections.size == 0:
        return 0.0
    tot = float(projections.sum())
    if tot < 1e-12:
        return 0.0
    weights = projections / tot
    return float(np.sum(weights ** 2))


def analyze_bands(proj, energies, weights, nkpts, band_indices,
                  nspin=1, verbose=True, seen_k=None):
    """Compute k-averaged atomic IPR for selected bands.

    The average over k-points is weighted by the k-point weights, so an
    irreducible-wedge mesh is handled correctly.  When ``seen_k`` (either a
    ``[nspin][nkpts]`` matrix of bools or completed-band counts) indicates a
    truncated PROCAR, missing k-points are excluded rather than averaged as 0.
    """
    results = []
    spin_labels = [None] if nspin == 1 else ["up", "dn"]

    for isp, spin_label in enumerate(spin_labels):
        warned_trunc = False

        for iband in band_indices:
            if seen_k is not None:
                row = seen_k[isp]
                present_ks = [
                    ik for ik in range(nkpts)
                    if (row[ik] is True) or (not isinstance(row[ik], bool) and row[ik] >= iband)
                ]
                if len(present_ks) < nkpts and not warned_trunc:
                    tag_s = "" if spin_label is None else f" (spin {spin_label})"
                    print(
                        f"Warning: PROCAR appears truncated{tag_s}: only {len(present_ks)} "
                        f"of {nkpts} k-point(s) present; averaging over present k-points only."
                    )
                    warned_trunc = True
            else:
                present_ks = list(range(nkpts))

            ipr_k = []
            e_k = []
            w_k = []

            if verbose:
                tag = f"Band {iband}" if spin_label is None \
                    else f"Band {iband} (spin {spin_label})"
                print(f"\n{tag}")

            for ik in present_ks:
                ipr = compute_ipr_atomic(proj[isp][ik][iband - 1])
                ipr_k.append(ipr)
                e_k.append(energies[isp][ik][iband - 1])
                w_k.append(weights[ik])

                if verbose:
                    neff = (1 / ipr) if ipr > 0 else 0.0
                    print(
                        f"  k-point {ik + 1:3d}  "
                        f"E = {energies[isp][ik][iband - 1]:8.4f} eV  "
                        f"IPR = {ipr:8.4f}  "
                        f"N_eff = {neff:8.2f}"
                    )

            if ipr_k:
                w = np.asarray(w_k, dtype=float)
                if float(w.sum()) > 0:
                    avg_ipr = float(np.average(np.asarray(ipr_k), weights=w))
                    avg_e = float(np.average(np.asarray(e_k), weights=w))
                else:
                    avg_ipr = float(np.mean(ipr_k))
                    avg_e = float(np.mean(e_k))
            else:
                avg_ipr = avg_e = 0.0
            neff = (1 / avg_ipr) if avg_ipr > 0 else 0.0

            if verbose:
                print("  ------------------------------")
                print(f"  Avg IPR = {avg_ipr:.4f}")
                print(f"  N_eff  = {neff:.2f}")

            results.append((iband, spin_label, avg_e, avg_ipr, neff))

    return results


def save_results(results, filename="ipr_procar.dat"):
    """Save IPR results to a file."""
    with open(filename, "w") as f:
        has_spin = any(sp is not None for _, sp, _, _, _ in results)
        if has_spin:
            f.write("# Band  Spin  Energy(eV)   IPR   N_eff\n")
        else:
            f.write("# Band  Energy(eV)   IPR   N_eff\n")
        for band, spin, e, ipr, neff in results:
            if has_spin:
                f.write(f"{band:5d}  {spin or '-':>4s}  "
                        f"{e:10.6f}  {ipr:8.4f}  {neff:8.2f}\n")
            else:
                f.write(f"{band:5d}  {e:10.6f}  {ipr:8.4f}  {neff:8.2f}\n")

    print(f"\nResults written to {filename}")


def print_summary(results):
    """Print a compact IPR summary table."""
    has_spin = any(sp is not None for _, sp, _, _, _ in results)
    print("\nIPR summary")
    if has_spin:
        print("  Band  Spin    Energy(eV)      IPR      N_eff")
        for band, spin, e, ipr, neff in results:
            print(f"  {band:4d}  {spin or '-':>4s}    "
                  f"{e:10.6f}   {ipr:7.4f}   {neff:8.2f}")
    else:
        print("  Band    Energy(eV)      IPR      N_eff")
        for band, _spin, e, ipr, neff in results:
            print(f"  {band:4d}    {e:10.6f}   {ipr:7.4f}   {neff:8.2f}")


def _parse_band_tokens(text):
    """Parse band specs into a list of (start, end) inclusive tuples."""
    # Collapse spaces around range hyphens between digits: "5 - 8" -> "5-8"
    normalized = re.sub(r"(?<=\d)\s*-\s*(?=\d)", "-", text.strip())
    tokens = re.split(r"[\s,]+", normalized)
    ranges = []

    for token in tokens:
        if not token:
            continue
        # Plain integer (including negative, so e.g. "-3" is caught as out-of-range)
        try:
            i = int(token)
            ranges.append((i, i))
            continue
        except ValueError:
            pass

        if "-" in token:
            parts = token.split("-")
            if len(parts) != 2:
                continue
            try:
                start = int(parts[0])
                end = int(parts[1])
            except ValueError:
                continue
            if start > end:
                start, end = end, start
            ranges.append((start, end))

    return ranges


def _parse_band_indices(text, max_band=None):
    """Parse band index specifications like ``'5 8-10, 12 - 14'`` into unique ints.

    When ``max_band`` is given, ranges are clamped to ``1..max_band`` before
    expansion so huge spans never exhaust memory.
    """
    ranges = _parse_band_tokens(text)
    indices = []
    seen = set()

    for start, end in ranges:
        lo, hi = start, end
        if max_band is not None:
            lo = max(lo, 1)
            hi = min(hi, max_band)
            if lo > hi:
                continue
        for i in range(lo, hi + 1):
            if i not in seen:
                indices.append(i)
                seen.add(i)

    return indices


def _parse_and_filter_bands(text, nbands):
    """Parse band text and clamp to 1..nbands without expanding huge out-of-range spans."""
    ranges = _parse_band_tokens(text)
    if not ranges:
        raise ValueError("No valid band indices found.")

    filtered = []
    seen = set()
    had_out_of_range = False

    for start, end in ranges:
        if start < 1 or end > nbands:
            had_out_of_range = True
        lo = max(start, 1)
        hi = min(end, nbands)
        if lo > hi:
            continue
        for i in range(lo, hi + 1):
            if i not in seen:
                filtered.append(i)
                seen.add(i)

    if not filtered:
        raise ValueError(f"No bands in range 1..{nbands}.")

    if had_out_of_range:
        print("Warning: some bands were out of range and were skipped.")

    return filtered


def _print_procar_info(nkpts, nbands, natoms, nspin=1):
    print("PROCAR info")
    print(f"  k-points : {nkpts}")
    print(f"  bands    : {nbands}")
    print(f"  atoms    : {natoms}")
    if nspin == 2:
        print("  spin     : collinear (2 channels)")


def _filter_band_indices(band_indices, nbands):
    """Keep valid 1-indexed band numbers and warn about skipped values."""
    filtered = [b for b in band_indices if 1 <= b <= nbands]
    if not filtered:
        raise ValueError(f"No bands in range 1..{nbands}.")

    if len(filtered) != len(band_indices):
        print("Warning: some bands were out of range and were skipped.")

    return filtered


def run_ipr(
    procar_file="PROCAR",
    band_text=None,
    output="ipr_procar.dat",
    show_details=False,
):
    """Run IPR analysis without prompting (single streaming pass over PROCAR)."""
    resolved = _resolve_procar(procar_file)
    nkpts, nbands, natoms = _read_procar_first_header(resolved)

    if not band_text:
        _print_procar_info(nkpts, nbands, natoms)
        raise ValueError("No band indices provided.")

    filtered = _parse_and_filter_bands(band_text, nbands)

    proj, energies, weights, nkpts, nbands, natoms, nspin, bands_seen = read_procar(
        resolved, wanted_bands={b - 1 for b in filtered}, return_seen=True
    )
    _print_procar_info(nkpts, nbands, natoms, nspin)

    results = analyze_bands(
        proj, energies, weights, nkpts, filtered,
        nspin=nspin, verbose=show_details, seen_k=bands_seen,
    )
    if not show_details:
        print_summary(results)
    save_results(results, output)
    return results


def run_ipr_interactive(procar_file="PROCAR", output="ipr_procar.dat", show_details=None):
    """Interactive IPR workflow (O(1) header check, then one streaming pass)."""
    resolved = _resolve_procar(procar_file)
    nkpts, nbands, natoms = _read_procar_first_header(resolved)
    _print_procar_info(nkpts, nbands, natoms)

    band_text = input("Band indices (e.g., 5 6 7 or 5-7): ").strip()
    if not band_text:
        raise ValueError("No band indices provided.")

    if show_details is None:
        show_details = input("Show per-k-point values? [y/N]: ").strip().lower() == "y"

    filtered = _parse_and_filter_bands(band_text, nbands)
    proj, energies, weights, nkpts, nbands, natoms, nspin, bands_seen = read_procar(
        resolved, wanted_bands={b - 1 for b in filtered}, return_seen=True
    )
    if nspin == 2:
        print("  spin     : collinear (2 channels)")

    results = analyze_bands(
        proj, energies, weights, nkpts, filtered,
        nspin=nspin, verbose=show_details, seen_k=bands_seen,
    )
    if not show_details:
        print_summary(results)
    save_results(results, output)
    return results
