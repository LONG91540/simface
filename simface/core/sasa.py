# -*- coding: utf-8 -*-
"""Minimal Shrake-Rupley SASA (numpy only)."""
import numpy as np

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "H": 1.20, "D": 1.20}
PROBE = 1.4
POINTS = 200


def _sphere(n):
    pts = np.zeros((n, 3))
    ga = np.pi * (3.0 - np.sqrt(5.0))
    for i in range(n):
        z = 1.0 - 2.0 * (i + 0.5) / n
        r = np.sqrt(max(0.0, 1.0 - z * z))
        t = ga * i
        pts[i] = (r * np.cos(t), r * np.sin(t), z)
    return pts


def shrake_rupley(coords, radii):
    """Per-atom SASA for heavy atoms."""
    n = len(coords)
    if n == 0:
        return np.zeros(0)
    sphere = _sphere(POINTS)
    sasa = np.zeros(n)
    for i in range(n):
        ri = radii[i] + PROBE
        d2 = np.einsum("ij,ij->i", coords - coords[i], coords - coords[i])
        nb = np.where(d2 < (ri + radii + PROBE) ** 2)[0]
        nb = nb[nb != i]
        pts = coords[i] + sphere * ri
        occl = np.zeros(POINTS, dtype=bool)
        for j in nb:
            occl |= np.linalg.norm(pts - coords[j], axis=1) < radii[j]
        sasa[i] = 4.0 * np.pi * ri * ri * (1.0 - occl.mean())
    return sasa


def per_residue(coords, radii, res_index):
    """Sum per-atom SASA into residues. res_index: int array of residue ids."""
    sasa = shrake_rupley(coords, radii)
    out = {}
    for v, r in zip(sasa, res_index):
        out[int(r)] = out.get(int(r), 0.0) + float(v)
    return out
