"""Extract the electronic bandgap from a VASP vasprun.xml."""

import os
from pymatgen.io.vasp import BSVasprun


def _resolve_vasprun(path):
    """Resolve a directory or file path to vasprun.xml (or vasprun.xml.gz)."""
    if os.path.isdir(path):
        for name in ("vasprun.xml", "vasprun.xml.gz"):
            candidate = os.path.join(path, name)
            if os.path.isfile(candidate):
                return candidate
        raise FileNotFoundError(f"{os.path.join(path, 'vasprun.xml')} not found")
    if not os.path.exists(path):
        raise FileNotFoundError(f"{path} not found")
    return path


def get_bandgap(vasprun_path="."):
    """Return the bandgap in eV from a vasprun.xml (or vasprun.xml.gz) file.

    Parameters
    ----------
    vasprun_path : str
        Path to vasprun.xml (or vasprun.xml.gz), or a directory containing it.

    Returns
    -------
    float
        Band gap in eV.
    """
    resolved = _resolve_vasprun(vasprun_path)
    vr = BSVasprun(resolved, parse_projected_eigen=False, parse_potcar_file=False)

    if vr.efermi is not None:
        try:
            try:
                bs = vr.get_band_structure(efermi="smart", ignore_kpoints_opt=True)
            except TypeError:
                bs = vr.get_band_structure(efermi="smart")
        except Exception:
            return float(vr.eigenvalue_band_properties[0])

        if bs.is_metal():
            return 0.0
        cbm = bs.get_cbm()
        # Guard against exact efermi == VBM (where pymatgen's >= efermi picks VBM as CBM)
        if cbm.get("energy") == bs.efermi:
            return float(vr.eigenvalue_band_properties[0])
        return float(bs.get_band_gap()["energy"])

    return float(vr.eigenvalue_band_properties[0])
