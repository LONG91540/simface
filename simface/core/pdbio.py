# -*- coding: utf-8 -*-
"""PDB parsing and interface definition."""
from dataclasses import dataclass, field

import numpy as np
from scipy.spatial import cKDTree

from .sasa import VDW, per_residue

AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
       "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
       "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
       "MSE": "M", "SEC": "U", "PYL": "O"}
BACKBONE = {"N", "CA", "C", "O"}


@dataclass
class Atom:
    x: float
    y: float
    z: float
    element: str
    name: str
    resseq: int
    icode: str
    resname: str
    chain: str


@dataclass
class Structure:
    atoms: list = field(default_factory=list)
    chains: dict = field(default_factory=dict)      # chain -> list[Aatom]

    def chain_atoms(self, ch):
        return [a for a in self.atoms if a.chain == ch]

    def sequence(self, ch):
        seq, last = [], None
        for a in self.atoms:
            if a.chain != ch or a.name != "CA":
                continue
            key = (a.resseq, a.icode)
            if key != last:
                seq.append(AA3.get(a.resname.upper(), "X"))
                last = key
        return "".join(seq)

    def residue_numbers(self, ch):
        out, last = [], None
        for a in self.atoms:
            if a.chain != ch or a.name != "CA":
                continue
            key = (a.resseq, a.icode)
            if key != last:
                out.append(a.resseq)
                last = key
        return out

    def residue_aa(self, ch):
        """{resseq: one-letter}"""
        out = {}
        for a in self.atoms:
            if a.chain == ch and a.name == "CA":
                out[int(a.resseq)] = AA3.get(a.resname.upper(), "X")
        return out


def read_pdb(path, chains=None):
    st = Structure()
    for line in open(path, errors="ignore"):
        if not line.startswith("ATOM"):
            continue
        ch = line[21]
        if chains and ch not in chains:
            continue
        el = (line[76:78].strip() or line[12:16].strip()[0]).upper()
        if el in ("H", "D"):
            continue
        st.atoms.append(Atom(
            x=float(line[30:38]), y=float(line[38:46]), z=float(line[46:54]),
            element=el, name=line[12:16].strip(), resseq=int(line[22:26]),
            icode=line[26].strip(), resname=line[17:20].strip(), chain=ch))
    st.chains = {}
    for a in st.atoms:
        st.chains.setdefault(a.chain, []).append(a)
    return st


def _arrays(atoms):
    xyz = np.array([(a.x, a.y, a.z) for a in atoms], dtype=float)
    rad = np.array([VDW.get(a.element, 1.70) for a in atoms], dtype=float)
    res = np.array([a.resseq for a in atoms], dtype=int)
    return xyz, rad, res


def interface_by_contact(st, target_chain, binder_chain, cutoff=4.0):
    """Target residues with any heavy atom within `cutoff` of the binder."""
    t_atoms = [a for a in st.atoms if a.chain == target_chain]
    b_atoms = [a for a in st.atoms if a.chain == binder_chain]
    if not t_atoms or not b_atoms:
        return {}
    tx, _, tres = _arrays(t_atoms)
    bx, _, _ = _arrays(b_atoms)
    tree = cKDTree(bx)
    hit = tree.query_ball_point(tx, cutoff)
    out = {}
    for r, h in zip(tres, hit):
        if h:
            out[int(r)] = True
    return out


def buried_area(st, target_chain, binder_chain=None):
    """ΔASA per target residue (isolated target minus complex)."""
    t_atoms = [a for a in st.atoms if a.chain == target_chain]
    if not t_atoms:
        return {}
    tx, trad, tres = _arrays(t_atoms)
    alone = per_residue(tx, trad, tres)
    if binder_chain is None:
        return alone                       # 返回绝对 SASA
    b_atoms = [a for a in st.atoms if a.chain == binder_chain]
    bx, brad, bres = _arrays(b_atoms)
    merged = per_residue(np.vstack([tx, bx]), np.concatenate([trad, brad]),
                         np.concatenate([tres, bres + 100000]))
    return {int(r): max(0.0, alone.get(int(r), 0.0) - merged.get(int(r), 0.0))
            for r in alone}


def surface_residues(st, chain, min_rel_sasa=0.25):
    """Exposed residues (relative SASA) — used in apo mode without a binder."""
    atoms = [a for a in st.atoms if a.chain == chain]
    if not atoms:
        return {}
    xyz, rad, res = _arrays(atoms)
    sasa = per_residue(xyz, rad, res)
    max_sasa = {"A": 129, "R": 274, "N": 195, "D": 193, "C": 167, "Q": 225,
                "E": 223, "G": 104, "H": 224, "I": 197, "L": 201, "K": 236,
                "M": 224, "F": 228, "P": 159, "S": 155, "T": 172, "W": 285,
                "Y": 263, "V": 174}
    aa = st.residue_aa(chain)
    out = {}
    for r, v in sasa.items():
        ref = max_sasa.get(aa.get(int(r), "A"), 200)
        if ref > 0 and v / ref >= min_rel_sasa:
            out[int(r)] = True
    return out
