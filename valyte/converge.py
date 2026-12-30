"""VASP convergence monitoring — OSZICAR/OUTCAR parsing."""

import gzip
import math
import os
import re
import sys


# ── File helpers ──────────────────────────────────────────────────────────────

def _open(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", errors="replace")
    return open(path, "r", errors="replace")


def _find_file(directory, name):
    for candidate in (name, name + ".gz"):
        p = os.path.join(directory, candidate)
        if os.path.isfile(p):
            return p
    return None


# ── Numeric & OSZICAR parsing ─────────────────────────────────────────────────

_RE_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?"

# Standard ionic relaxation / static summary line:
#   1 F= -.10500000E+02 E0= -.10490000E+02  d E =-.100000E-01  mag=  1.2345
_RE_IONIC = re.compile(
    rf"^\s*(\d+)\s+F=\s*({_RE_NUM})"
    rf"\s+E0=\s*({_RE_NUM})"
    rf"(?:\s+d\s*E\s*=\s*({_RE_NUM}))?"
)

# Molecular dynamics (IBRION = 0) summary line:
#   1 T=   300. E= -.10400000E+02 F= -.10450000E+02 E0= -.10440000E+02  EK= ...
_RE_MD = re.compile(
    rf"^\s*(\d+)\s+T=\s*{_RE_NUM}.*?"
    rf"\bF=\s*({_RE_NUM}).*?\bE0=\s*({_RE_NUM})"
)

# Scalar (ISPIN = 2) or 3-component vector (non-collinear) magnetic moment:
_RE_MAG = re.compile(
    rf"\bmag\s*=\s*({_RE_NUM})(?:\s+({_RE_NUM})\s+({_RE_NUM}))?"
)


def _float(s):
    val = float(s.replace("D", "e").replace("d", "e"))
    if not math.isfinite(val):
        raise ValueError(f"Non-finite float: {s!r}")
    return val


def _parse_mag(line):
    mm = _RE_MAG.search(line)
    if not mm:
        return None
    if mm.group(2) is not None and mm.group(3) is not None:
        mx, my, mz = _float(mm.group(1)), _float(mm.group(2)), _float(mm.group(3))
        return math.sqrt(mx * mx + my * my + mz * mz)
    return _float(mm.group(1))


def parse_oszicar(path):
    """Parse an OSZICAR file (plain or ``.gz``).

    Returns a list of ionic step dicts, each containing:
        number      int            VASP ionic step counter (1-based)
        F           float          free energy (eV)
        E0          float          energy sigma→0 (eV)
        dE          float or None  energy change (eV); None for MD lines
        mag         float or None  scalar moment or |m| norm for non-collinear runs

    Supports both structural relaxation / static lines and ``IBRION = 0`` MD
    lines.  Trailing incomplete SCF cycles with no ionic summary are ignored.
    """
    steps = []

    with _open(path) as fh:
        for raw in fh:
            line = raw.rstrip()

            m = _RE_IONIC.match(line)
            if m:
                try:
                    step = {
                        "number": int(m.group(1)),
                        "F": _float(m.group(2)),
                        "E0": _float(m.group(3)),
                        "dE": _float(m.group(4)) if m.group(4) is not None else None,
                        "mag": _parse_mag(line),
                    }
                except ValueError:
                    continue
                steps.append(step)
                continue

            md = _RE_MD.match(line)
            if md:
                try:
                    step = {
                        "number": int(md.group(1)),
                        "F": _float(md.group(2)),
                        "E0": _float(md.group(3)),
                        "dE": None,
                        "mag": _parse_mag(line),
                    }
                except ValueError:
                    continue
                steps.append(step)

    return steps


# ── Selective dynamics helper ─────────────────────────────────────────────────

def _read_selective_dynamics(directory):
    """Read a per-atom Selective Dynamics mask ``[[bx, by, bz], ...]`` if present.

    Checks ``CONTCAR`` then ``POSCAR`` (and ``.gz`` variants) in *directory*.
    Returns ``None`` when Selective Dynamics is not enabled or unreadable.
    """
    for name in ("CONTCAR", "POSCAR"):
        p = _find_file(directory, name)
        if not p:
            continue
        try:
            with _open(p) as fh:
                # Read the header lines (comment, scale, 3 lattice vectors,
                # optional species line, counts, optional Selective dynamics,
                # coordinate mode).
                header = [fh.readline() for _ in range(10)]
                if len(header) < 8 or not header[5].strip():
                    continue
                toks5 = header[5].split()
                try:
                    counts = [int(t) for t in toks5]
                    idx = 6
                except ValueError:
                    toks6 = header[6].split()
                    counts = [int(t) for t in toks6]
                    idx = 7
                natoms = sum(counts)
                if natoms <= 0:
                    continue
                if not header[idx].strip().lower().startswith("s"):
                    return None
                coord_idx = idx + 1
                if coord_idx >= len(header) or not header[coord_idx].strip():
                    return None

                coord_lines = [l for l in header[coord_idx + 1:] if l.strip()]
                while len(coord_lines) < natoms:
                    nxt = fh.readline()
                    if not nxt:
                        break
                    if nxt.strip():
                        coord_lines.append(nxt)

                if len(coord_lines) < natoms:
                    continue

                mask = []
                valid = True
                for row in coord_lines[:natoms]:
                    parts = row.split()
                    if len(parts) < 6:
                        valid = False
                        break
                    flags = []
                    for tok in parts[3:6]:
                        ch = tok.upper()[0]
                        if ch == "T":
                            flags.append(True)
                        elif ch == "F":
                            flags.append(False)
                        else:
                            valid = False
                            break
                    if not valid:
                        break
                    mask.append(flags)
                if valid and len(mask) == natoms:
                    return mask
        except Exception:
            continue
    return None


# ── OUTCAR parser ─────────────────────────────────────────────────────────────

_RE_IBRION = re.compile(r"\bIBRION\s*=\s*(-?\d+)")
_RE_NSW    = re.compile(r"\bNSW\s*=\s*(\d+)")
_RE_EDIFF  = re.compile(rf"\bEDIFF\s*=\s*({_RE_NUM})")
_RE_EDIFFG = re.compile(rf"\bEDIFFG\s*=\s*({_RE_NUM})")
_RE_NIONS  = re.compile(r"\bNIONS\s*=\s*(\d+)")
_RE_PRESSURE = re.compile(rf"external pressure\s*=\s*({_RE_NUM})\s*kB")
_RE_SEP = re.compile(r"^-{10,}$")


def parse_outcar(path, selective_dynamics=None):
    """Single pass over OUTCAR for both the job parameters and per-step data.

    Returns ``(info, steps)`` where ``info`` holds ``ibrion``, ``nsw``,
    ``ediff``, ``ediffg``, ``nions``, ``reached_accuracy``, and
    ``selective_dynamics_applied``, and ``steps`` is a list of
    ``{"max_force": float | None, "pressure": float | None}``, one per
    ``TOTAL-FORCE`` block.

    If ``selective_dynamics`` (a list of ``[bx, by, bz]`` booleans per atom) is
    provided and matches ``NIONS``, frozen force components are zeroed before
    computing ``max_force``.  Corrupted or non-finite force rows (e.g.
    ``********`` or ``NaN``) yield ``max_force = None`` for that step instead
    of being silently ignored.
    """
    info = {
        "ibrion": None,
        "nsw": None,
        "ediff": None,
        "ediffg": None,
        "nions": None,
        "reached_accuracy": False,
        "selective_dynamics_applied": False,
    }

    re_force_hdr = re.compile(r"TOTAL-FORCE \(eV/Angst\)")

    header_done = False
    steps = []
    in_block = False
    skip_sep = False
    buf = []
    bad_force_row = False
    ion_idx = 0
    pending_p = None
    corrupt_steps = 0

    with _open(path) as fh:
        for line in fh:
            # ── per-step forces and pressure ──────────────────────────────
            if re_force_hdr.search(line):
                in_block = True
                skip_sep = True
                buf = []
                bad_force_row = False
                ion_idx = 0
                continue

            if in_block:
                if skip_sep:
                    skip_sep = False
                    continue
                stripped = line.strip()
                if _RE_SEP.match(stripped):
                    in_block = False
                    if bad_force_row:
                        corrupt_steps += 1
                    steps.append({
                        "max_force": None if bad_force_row else (max(buf) if buf else None),
                        "pressure": pending_p,
                    })
                    pending_p = None
                    continue

                parts = stripped.split()
                if len(parts) >= 6:
                    try:
                        fx = _float(parts[3])
                        fy = _float(parts[4])
                        fz = _float(parts[5])
                        if (
                            selective_dynamics is not None
                            and (info["nions"] is None or len(selective_dynamics) == info["nions"])
                            and ion_idx < len(selective_dynamics)
                        ):
                            mx, my, mz = selective_dynamics[ion_idx]
                            if not mx:
                                fx = 0.0
                            if not my:
                                fy = 0.0
                            if not mz:
                                fz = 0.0
                            if not (mx and my and mz):
                                info["selective_dynamics_applied"] = True
                        buf.append((fx * fx + fy * fy + fz * fz) ** 0.5)
                    except ValueError:
                        bad_force_row = True
                    ion_idx += 1
                elif stripped:
                    bad_force_row = True
                    ion_idx += 1
                continue

            m = _RE_PRESSURE.search(line)
            if m:
                try:
                    pending_p = _float(m.group(1))
                except ValueError:
                    pass
                continue

            if "reached required accuracy" in line:
                info["reached_accuracy"] = True
                continue

            # ── INCAR echo, only until every field is found ───────────────
            if header_done:
                continue

            if info["ibrion"] is None:
                m = _RE_IBRION.search(line)
                if m:
                    info["ibrion"] = int(m.group(1))

            if info["nsw"] is None:
                m = _RE_NSW.search(line)
                if m:
                    info["nsw"] = int(m.group(1))

            if info["ediff"] is None:
                m = _RE_EDIFF.search(line)
                if m:
                    try:
                        info["ediff"] = _float(m.group(1))
                    except ValueError:
                        pass

            if info["ediffg"] is None:
                m = _RE_EDIFFG.search(line)
                if m:
                    try:
                        info["ediffg"] = _float(m.group(1))
                    except ValueError:
                        pass

            if info["nions"] is None:
                m = _RE_NIONS.search(line)
                if m:
                    info["nions"] = int(m.group(1))

            if all(info[k] is not None
                   for k in ("ibrion", "nsw", "ediff", "ediffg", "nions")):
                header_done = True

    if corrupt_steps:
        print(
            f"Warning: {corrupt_steps} OUTCAR force block(s) contained "
            "unparseable/non-finite entries and are reported as —."
        )

    return info, steps


# ── INCAR fallback ────────────────────────────────────────────────────────────

def _parse_incar(path):
    # VASP tags are case-insensitive, "!" and "#" start comments, and ";"
    # separates several tags on one line.
    info = {}
    re_tag = re.compile(r"^\s*([A-Za-z]\w*)\s*=\s*(.+?)\s*$")
    with _open(path) as fh:
        for raw in fh:
            for stmt in re.split(r"[!#]", raw, maxsplit=1)[0].split(";"):
                m = re_tag.match(stmt)
                if m:
                    _set_incar_tag(info, m.group(1).upper(), m.group(2))
    return info


def _set_incar_tag(info, tag, val):
    try:
        tok = val.split()[0]
        if tag == "IBRION":
            info["ibrion"] = int(tok)
        elif tag == "NSW":
            info["nsw"] = int(tok)
        elif tag == "EDIFF":
            info["ediff"] = _float(tok)
        elif tag == "EDIFFG":
            info["ediffg"] = _float(tok)
    except (ValueError, IndexError):
        pass


# ── Utilities ─────────────────────────────────────────────────────────────────

def _effective_ibrion(ibrion, nsw):
    """IBRION as VASP applies it: unset means -1 for NSW = 0, else 0 (MD)."""
    if ibrion is None and nsw is not None:
        return -1 if nsw == 0 else 0
    return ibrion


def _is_relaxation(ibrion, nsw, n_steps=None):
    """Return True if the calculation is a structural relaxation.

    In VASP, omitting NSW defaults to NSW = 0 (static), so an unset NSW with
    at most 1 ionic step is treated as static rather than a relaxation.
    """
    if ibrion not in (1, 2, 3):
        return False
    if nsw is not None:
        return nsw > 0
    return n_steps is not None and n_steps > 1


def _calc_type(ibrion, nsw, n_steps=None):
    ibrion = _effective_ibrion(ibrion, nsw)
    if ibrion is None:
        return "Unknown (IBRION/NSW not found)"
    if nsw == 0 or ibrion == -1:
        kind = "Static"
    elif ibrion in (1, 2, 3):
        if nsw is None and (n_steps is None or n_steps <= 1):
            kind = "Static"
        else:
            kind = "Relaxation"
    elif ibrion == 0:
        kind = "Molecular dynamics"
    elif ibrion in (5, 6, 7, 8):
        kind = "Phonons"
    else:
        kind = "Ionic run"
    if nsw:
        return f"{kind} (IBRION = {ibrion}, NSW = {nsw})"
    if nsw == 0:
        return f"{kind} (IBRION = {ibrion}, NSW = 0)"
    return f"{kind} (IBRION = {ibrion})"


# ── Terminal summary ──────────────────────────────────────────────────────────

def print_summary(steps, outcar_info, force_steps=None):
    ionic = steps
    ibrion = outcar_info.get("ibrion")
    nsw    = outcar_info.get("nsw")
    ediffg = outcar_info.get("ediffg")
    reached = bool(outcar_info.get("reached_accuracy"))
    sd_applied = bool(outcar_info.get("selective_dynamics_applied"))

    # EDIFFG sets the criterion: negative is a force threshold in eV/Å,
    # positive is an energy threshold in eV, and 0 disables early stopping.
    fthresh = abs(ediffg) if ediffg is not None and ediffg < 0 else None
    ethresh = ediffg if ediffg is not None and ediffg > 0 else None
    ediffg_zero = ediffg is not None and ediffg == 0

    n_done = len(ionic)
    last_f = (
        force_steps[n_done - 1]
        if (force_steps is not None and n_done > 0 and len(force_steps) >= n_done)
        else None
    )

    print("Convergence")
    print("═" * 11)
    print()
    print(f"  Calculation type:   {_calc_type(ibrion, nsw, n_steps=n_done)}")

    if nsw:
        print(f"  Ionic steps:        {n_done} / {nsw}")
    else:
        print(f"  Ionic steps:        {n_done}")

    if sd_applied:
        print("  Selective dynamics: active (frozen force components excluded)")

    if ionic:
        last = ionic[-1]
        eff_ibrion = _effective_ibrion(ibrion, nsw)
        # EDIFFG only means something for a relaxation
        not_relaxing = (
            eff_ibrion is not None and not _is_relaxation(eff_ibrion, nsw, n_steps=n_done)
        )

        if not_relaxing:
            mark = "— (not a relaxation)"
        elif ediffg_zero:
            if nsw and n_done >= nsw:
                mark = "✓ Complete (EDIFFG = 0)"
            elif nsw:
                mark = "Running / incomplete (EDIFFG = 0)"
            else:
                mark = "— (EDIFFG = 0; no stopping threshold)"
        elif fthresh is not None:
            if reached:
                mark = "✓ Converged"
            elif force_steps is None:
                mark = "— (OUTCAR missing; cannot verify force threshold)"
            elif last_f is None or last_f["max_force"] is None:
                mark = "— (final step force unavailable)"
            elif last_f["max_force"] < fthresh:
                mark = "✓ Converged"
            else:
                mark = "✗ Not converged"
        elif ethresh is not None:
            if reached:
                mark = "✓ Converged"
            elif last["dE"] is None:
                mark = "— (final ΔE unavailable)"
            elif abs(last["dE"]) < ethresh:
                mark = "✓ Converged"
            else:
                mark = "✗ Not converged"
        elif reached:
            mark = "✓ Converged"
        elif nsw and n_done < nsw:
            mark = "Running / incomplete"
        else:
            mark = "—"
        print(f"  Status:             {mark}")

        if force_steps is not None and len(force_steps) != n_done:
            print(
                f"  Note:               OUTCAR has {len(force_steps)} force block(s) "
                f"vs {n_done} OSZICAR step(s)."
            )

        # ── Per-step table ────────────────────────────────────────────────
        # Step/E0/ΔE come from OSZICAR; Max |F| and P need OUTCAR and show
        # "—" when it is absent or does not carry the value.
        print()
        hdr = (f"  {'Step':>5s}   {'E0 (eV)':>16s}   {'ΔE (eV)':>14s}"
               f"   {'Max |F| (eV/Å)':>16s}   {'P (kB)':>10s}")
        print(hdr)
        print("  " + "─" * (len(hdr) - 2))

        for i, s in enumerate(ionic):
            e0_str = f"{s['E0']:.8f}" if s["E0"] is not None else "—"

            if s["dE"] is not None:
                de_str = f"{s['dE']:.2e}"
                if ethresh is not None and abs(s["dE"]) < ethresh:
                    de_str += " ✓"
            else:
                de_str = "—"

            fs = force_steps[i] if force_steps and i < len(force_steps) else None
            if fs and fs["max_force"] is not None:
                f_val = fs["max_force"]
                f_str = f"{f_val:.4f}"
                if fthresh is not None and f_val < fthresh:
                    f_str += " ✓"
            else:
                f_str = "—"

            p_str = f"{fs['pressure']:.2f}" if fs and fs["pressure"] is not None else "—"

            print(f"  {s['number']:5d}   {e0_str:>16s}   {de_str:>14s}"
                  f"   {f_str:>16s}   {p_str:>10s}")

        # ── Criterion footer ──────────────────────────────────────────────
        if not_relaxing:
            pass                     # no convergence criterion to report
        elif ediffg_zero:
            print()
            print("  EDIFFG           =  0  →  no early stopping criterion (runs all NSW steps)")
        elif fthresh is not None:
            print()
            print(f"  EDIFFG           =  {ediffg:g}  →  force criterion")
            print(f"  Force threshold  =  {fthresh:.4f} eV/Å")
            if last_f and last_f["max_force"] is not None:
                tick = "✓" if (reached or last_f["max_force"] < fthresh) else "✗"
                print(f"  Final Max |F|    =  {last_f['max_force']:.4f} eV/Å    {tick}")
            elif reached:
                print("  OUTCAR status    =  reached required accuracy    ✓")
        elif ethresh is not None:
            print()
            print(f"  EDIFFG           =  {ediffg:g}  →  energy criterion")
            print(f"  Energy threshold =  {ethresh:.2e} eV")
            if last["dE"] is not None:
                tick = "✓" if (reached or abs(last["dE"]) < ethresh) else "✗"
                print(f"  Final ΔE         =  {last['dE']:.2e} eV       {tick}")
        else:
            print()
            if reached:
                print("  OUTCAR status    =  reached required accuracy    ✓")
            else:
                print("  EDIFFG not found in INCAR or OUTCAR — no convergence criterion.")

    print()


# ── Data export ───────────────────────────────────────────────────────────────

def save_converge_dat(steps, force_steps=None, filepath="valyte_converge.dat"):
    ionic = [s for s in steps if s["E0"] is not None]
    with open(filepath, "w") as f:
        f.write("# Step  E0(eV)  dE(eV)  F_max(eV/A)  P(kB)  mag\n")
        for i, s in enumerate(ionic):
            fmax = pres = "nan"
            if force_steps and i < len(force_steps):
                fs = force_steps[i]
                if fs["max_force"] is not None:
                    fmax = f"{fs['max_force']:.6f}"
                if fs["pressure"] is not None:
                    pres = f"{fs['pressure']:.3f}"
            # "nan" keeps every column numeric for np.loadtxt
            mag = f"{s['mag']:.4f}" if s["mag"] is not None else "nan"
            dE  = f"{s['dE']:.6e}"  if s["dE"]  is not None else "nan"
            e0  = f"{s['E0']:.8f}"  if s["E0"]  is not None else "nan"
            f.write(f"  {s['number']:5d}  {e0}  {dE}  {fmax}  {pres}  {mag}\n")
    print(f"Saved data: {filepath}")


# ── Main entry point ──────────────────────────────────────────────────────────

def run_converge(path=".", save_data=False):

    # Resolve paths
    if os.path.isfile(path):
        directory = os.path.dirname(os.path.abspath(path))
        oszicar_path = path
    else:
        directory = os.path.abspath(path)
        oszicar_path = _find_file(directory, "OSZICAR")

    if oszicar_path is None:
        print(f"Error: no OSZICAR found in {directory}")
        sys.exit(1)

    outcar_path = _find_file(directory, "OUTCAR")
    incar_path  = _find_file(directory, "INCAR")

    steps = parse_oszicar(oszicar_path)
    if not steps:
        print("No data found in OSZICAR.")
        sys.exit(1)

    outcar_info = {
        "ibrion": None,
        "nsw": None,
        "ediff": None,
        "ediffg": None,
        "nions": None,
        "reached_accuracy": False,
        "selective_dynamics_applied": False,
    }

    sd_mask = _read_selective_dynamics(directory)

    force_steps = None
    if outcar_path:
        try:
            outcar_info, force_steps = parse_outcar(outcar_path, selective_dynamics=sd_mask)
        except Exception as e:
            print(f"Warning: could not read OUTCAR: {e}")

    if incar_path:
        try:
            incar_info = _parse_incar(incar_path)
            # EDIFFG is read from INCAR when present; the OUTCAR echo is the
            # fallback for directories where only OUTCAR was kept.
            if incar_info.get("ediffg") is not None:
                outcar_info["ediffg"] = incar_info["ediffg"]
            for k in ("ibrion", "nsw", "ediff"):
                if outcar_info.get(k) is None:
                    outcar_info[k] = incar_info.get(k)
        except Exception:
            pass

    print_summary(steps, outcar_info, force_steps=force_steps)

    if save_data:
        save_converge_dat(steps, force_steps, "valyte_converge.dat")
