#!/usr/bin/env python3
"""
compute_spillage.py  --  spin-orbit spillage from two Quantum ESPRESSO runs.

Implements Liu & Vanderbilt's spillage (PRB 90, 125133, Eq. 4):

    gamma(k) = N_occ - sum_{m,n} |<psi_so_m(k) | psi_no_n(k)>|^2
    eta      = max_k gamma(k)

Usage:
    SPILLAGE_NELEC=60 python3 compute_spillage.py  NOSOC.save  SOC.save

where NOSOC.save / SOC.save are the QE output directories (outdir/prefix.save)
of the non-SOC (scalar-relativistic) and SOC (fully-relativistic, noncolin +
lspinorb) runs.  Both runs must use nosym=.true., noinv=.true., the same cell,
the same cutoffs and the same k-grid, and NORM-CONSERVING pseudopotentials
(so that the plane-wave dot product is the exact overlap).

Reads either wfcN.hdf5 (QE built with HDF5, e.g. conda-forge) or wfcN.dat
(QE without HDF5, e.g. the Ubuntu apt package).  Needs numpy; h5py only for hdf5.

Env:
    SPILLAGE_NELEC   number of valence electrons = N_occ (default: read <nelec>
                     from the SOC run's data-file-schema.xml)
"""
import glob
import os
import re
import sys
import xml.etree.ElementTree as ET

import numpy as np

HARTREE_EV = 27.211386245988


# ----------------------------------------------------------------------------
# Readers
# ----------------------------------------------------------------------------
def read_wfc_dat(path):
    """QE Fortran-unformatted wfcN.dat (sequential access, 4-byte record markers)."""
    with open(path, "rb") as f:
        def rec():
            n = int(np.fromfile(f, dtype=np.int32, count=1)[0])
            data = f.read(n)
            n2 = int(np.fromfile(f, dtype=np.int32, count=1)[0])
            if n != n2:
                raise IOError(f"{path}: corrupt Fortran record ({n} != {n2})")
            return data
        r = rec()
        ik = int(np.frombuffer(r[0:4], np.int32)[0])
        xk = np.frombuffer(r[4:28], np.float64).copy()
        ispin = int(np.frombuffer(r[28:32], np.int32)[0])
        gamma_only = bool(np.frombuffer(r[32:36], np.int32)[0])
        scalef = float(np.frombuffer(r[36:44], np.float64)[0])
        ngw, igwx, npol, nbnd = (int(v) for v in np.frombuffer(rec(), np.int32))
        b = np.frombuffer(rec(), np.float64).reshape(3, 3)
        mill = np.frombuffer(rec(), np.int32).reshape(igwx, 3).copy()   # mill(3,igwx) col-major
        c = np.empty((nbnd, npol * igwx), dtype=np.complex128)
        for ib in range(nbnd):
            c[ib] = np.frombuffer(rec(), np.complex128)
    return dict(ik=ik, xk=xk, ispin=ispin, gamma_only=gamma_only, scalef=scalef,
                ngw=ngw, igwx=igwx, npol=npol, nbnd=nbnd, b=b, mill=mill, c=c)


def read_wfc_hdf5(path):
    """QE wfcN.hdf5 written when QE is compiled with HDF5 support."""
    import h5py
    with h5py.File(path, "r") as f:
        a = dict(f.attrs)
        mill = f["MillerIndices"][...].astype(np.int32)            # (igwx, 3)
        evc = f["evc"][...]                                         # (nbnd, 2*npol*igwx) real
        c = np.ascontiguousarray(evc).view(np.complex128)           # (nbnd, npol*igwx)
        ma = dict(f["MillerIndices"].attrs)
        b = np.array([ma["bg1"], ma["bg2"], ma["bg3"]], dtype=float)
    return dict(ik=int(a["ik"]), xk=np.array(a["xk"], float), ispin=int(a["ispin"]),
                gamma_only=bool(a["gamma_only"]), scalef=float(a["scale_factor"]),
                ngw=int(a["ngw"]), igwx=int(a["igwx"]), npol=int(a["npol"]),
                nbnd=int(a["nbnd"]), b=b, mill=mill, c=c)


def read_wfc(path):
    return read_wfc_hdf5(path) if path.endswith(".hdf5") else read_wfc_dat(path)


def list_wfc_files(savedir):
    files = (glob.glob(os.path.join(savedir, "wfc*.hdf5"))
             or glob.glob(os.path.join(savedir, "wfc*.dat")))
    if not files:
        sys.exit(f"no wfc*.hdf5 / wfc*.dat in {savedir} (did the run finish? is wf_collect on?)")

    def key(p):
        return int(re.search(r"wfc(\d+)\.", os.path.basename(p)).group(1))
    return sorted(files, key=key)


def read_schema(savedir):
    """nelec and per-k eigenvalues (eV) from data-file-schema.xml, if present."""
    p = os.path.join(savedir, "data-file-schema.xml")
    if not os.path.exists(p):
        return None, None
    root = ET.parse(p).getroot()
    nelec = float(root.find(".//band_structure/nelec").text)
    eigs = [np.array(ks.find("eigenvalues").text.split(), float) * HARTREE_EV
            for ks in root.findall(".//band_structure/ks_energies")]
    return nelec, eigs


# ----------------------------------------------------------------------------
# Linear algebra
# ----------------------------------------------------------------------------
def gkey(mill):
    m = mill.astype(np.int64) + 2048
    return (m[:, 0] * 4096 + m[:, 1]) * 4096 + m[:, 2]


def align(no, so):
    """Permutations that put both runs' plane waves in the same (sorted) G order."""
    k1, k2 = gkey(no["mill"]), gkey(so["mill"])
    if k1.size != k2.size:
        raise ValueError(f"plane-wave counts differ: {k1.size} vs {k2.size} "
                         "(cutoffs / cell / nosym mismatch between the runs?)")
    p1, p2 = np.argsort(k1), np.argsort(k2)
    if not np.array_equal(k1[p1], k2[p2]):
        raise ValueError("G-vector sets differ between runs")
    return p1, p2


def lowdin(M):
    """Rows of M -> orthonormal rows spanning the same space (M = U S Vh -> U Vh)."""
    u, _, vh = np.linalg.svd(M, full_matrices=False)
    return u @ vh


def spillage_at_k(no, so, nelec):
    nocc = int(round(nelec))
    if no["npol"] != 1 or so["npol"] != 2:
        raise ValueError("first argument must be the non-SOC run (npol=1), second the SOC run (npol=2)")
    if nocc % 2:
        raise ValueError("odd electron count; spin-degenerate non-SOC run needs an even N_occ")
    if not np.allclose(no["xk"], so["xk"], atol=1e-6):
        raise ValueError(f"k-points differ: {no['xk']} vs {so['xk']}")
    p1, p2 = align(no, so)
    g = no["igwx"]
    Cns = no["c"][: nocc // 2][:, p1]                       # (N_occ/2, npw)  spatial orbitals
    up = so["c"][:nocc, :g][:, p2]                          # (N_occ, npw)    spin-up block
    dn = so["c"][:nocc, g:2 * g][:, p2]                     # (N_occ, npw)    spin-down block

    def gamma(Cns, up, dn):
        A_up = up.conj() @ Cns.T                            # <u_m | phi_a>
        A_dn = dn.conj() @ Cns.T                            # <d_m | phi_a>
        return nocc - (np.abs(A_up) ** 2 + np.abs(A_dn) ** 2).sum()

    g_raw = gamma(Cns, up, dn)
    Cns_o = lowdin(Cns)
    S = lowdin(np.hstack([up, dn]))
    g_low = gamma(Cns_o, S[:, :g], S[:, g:])
    return g_raw, g_low, g


def main(argv):
    if len(argv) != 3:
        sys.exit(__doc__)
    nosoc_dir, soc_dir = argv[1], argv[2]
    nelec_xml, eig_so = read_schema(soc_dir)
    _, eig_no = read_schema(nosoc_dir)
    nelec = float(os.environ.get("SPILLAGE_NELEC", nelec_xml if nelec_xml is not None else 0))
    if nelec <= 0:
        sys.exit("set SPILLAGE_NELEC (no data-file-schema.xml found)")
    nocc = int(round(nelec))

    f_no, f_so = list_wfc_files(nosoc_dir), list_wfc_files(soc_dir)
    if len(f_no) != len(f_so):
        sys.exit(f"k-point counts differ: {len(f_no)} vs {len(f_so)}")
    print(f"# N_occ = {nocc}   k-points = {len(f_so)}   format = {os.path.splitext(f_so[0])[1]}")
    print(f"# {'ik':>4} {'kx':>9} {'ky':>9} {'kz':>9} {'npw':>7} {'gamma_raw':>11} {'gamma_lowdin':>13}")
    rows = []
    for a, b in zip(f_no, f_so):
        no, so = read_wfc(a), read_wfc(b)
        g_raw, g_low, npw = spillage_at_k(no, so, nelec)
        rows.append((so["ik"], *so["xk"], g_raw, g_low))
        print(f"  {so['ik']:>4} {so['xk'][0]:>9.5f} {so['xk'][1]:>9.5f} {so['xk'][2]:>9.5f} "
              f"{npw:>7} {g_raw:>11.4f} {g_low:>13.4f}")
    rows = np.array(rows)
    i = int(np.argmax(rows[:, 4]))
    print(f"\nmax gamma_raw    = {rows[i, 4]:.4f}  at ik={int(rows[i, 0])}  "
          f"k = ({rows[i, 1]:.4f}, {rows[i, 2]:.4f}, {rows[i, 3]:.4f})  [units of 2pi/alat]")
    print(f"max gamma_lowdin = {rows[:, 5].max():.4f}")
    print(f"max |raw - lowdin| over k = {np.abs(rows[:, 4] - rows[:, 5]).max():.2e}"
          "  (should be ~0 for norm-conserving pseudopotentials)")

    # Independent sanity check: is there a gap between state N_occ and N_occ+1 at every k?
    if eig_no and eig_so:
        gap_no = np.array([e[nocc // 2] - e[nocc // 2 - 1] for e in eig_no])
        gap_so = np.array([e[nocc] - e[nocc - 1] for e in eig_so])
        print(f"\nband-gap check (E{nocc // 2 + 1}-E{nocc // 2} no-SOC, E{nocc + 1}-E{nocc} SOC):")
        print(f"  no-SOC : min direct gap = {gap_no.min():.3f} eV at ik={gap_no.argmin() + 1};"
              f"  k-points where it closes: {(gap_no <= 0).sum()} of {len(gap_no)}")
        print(f"  SOC    : min direct gap = {gap_so.min():.3f} eV at ik={gap_so.argmin() + 1};"
              f"  k-points where it closes: {(gap_so <= 0).sum()} of {len(gap_so)}")
        print("  (paper: 0.455 eV and 0.040 eV, both at Gamma, 0 closures)")


if __name__ == "__main__":
    main(sys.argv)
