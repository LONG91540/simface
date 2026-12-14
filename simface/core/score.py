# -*- coding: utf-8 -*-
"""Interface similarity S: per-residue similarity and per-species scores."""
import numpy as np

SIGMA = 0.35

# Kyte–Doolittle hydrophobicity, side-chain volume, formal charge
HYDRO = {"I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
         "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
         "H": -3.2, "N": -3.5, "Q": -3.5, "D": -3.5, "E": -3.5, "K": -3.9, "R": -4.5}
VOLUME = {"G": 0, "A": 19, "V": 42, "L": 53, "I": 53, "M": 54, "F": 61, "W": 72,
          "P": 29, "S": 23, "T": 30, "C": 30, "Y": 64, "N": 34, "Q": 42, "D": 27,
          "E": 39, "K": 59, "R": 68, "H": 48}
CHARGE = {"K": 1, "R": 1, "H": 1, "D": -1, "E": -1}


def props(a):
    return np.array([(HYDRO.get(a, 0.0) + 4.5) / 9.0,
                     VOLUME.get(a, 40) / 72.0,
                     (CHARGE.get(a, 0) + 1) / 2.0])


def kernel(a, b):
    """Physicochemical similarity, 0–1."""
    if a == b:
        return 1.0
    if a not in HYDRO or b not in HYDRO or a == "X" or b == "X":
        return float(np.exp(-0.36 / SIGMA ** 2))
    return float(np.exp(-np.linalg.norm(props(a) - props(b)) ** 2 / SIGMA ** 2))


def conservation(human_seq, species_seqs, pos_map):
    """Fraction of species identical to human at each human position."""
    cons, counts = {}, {}
    for i, h in enumerate(human_seq, start=1):
        seen = [h]
        for sp, mp in pos_map.items():
            j = mp.get(i)
            if j and j - 1 < len(species_seqs[sp]):
                seen.append(species_seqs[sp][j - 1])
        cons[i] = sum(1 for x in seen if x == h) / len(seen)
        counts[i] = len(seen)
    return cons, counts


def residue_table(interface, aa_human, seq_species, pos_map, dasa, cons,
                  species):
    """Build per-residue per-species similarity records."""
    rows = []
    for sp in species:
        seq = seq_species[sp]
        mp = pos_map[sp]
        for r in sorted(interface):
            h = aa_human.get(r, "X")
            if h == "X":
                continue
            j = mp.get(r)
            s = seq[j - 1] if j and j - 1 < len(seq) else "-"
            w = dasa.get(r, 0.0)
            rows.append({"residue": int(r), "aa_human": h, "aa_species": s,
                         "aligned": int(bool(j)), "same": int(s == h),
                         "kernel": round(kernel(h, s), 4),
                         "dASA": round(w, 2), "cons": round(cons.get(r, 1.0), 3),
                         "species": sp})
    return rows


def score(rows, species, weighted_identity=False):
    """Aggregate to S per species."""
    out = []
    for sp in species:
        rs = [r for r in rows if r["species"] == sp and r["aligned"]]
        if len(rs) < 3:
            out.append({"species": sp, "n_res": len(rs), "S_identity": np.nan,
                        "S_chem": np.nan, "S": np.nan, "alignment_coverage": 0.0})
            continue
        if weighted_identity:
            w = sum(r["dASA"] for r in rs)
            sid = sum(r["dASA"] * r["same"] for r in rs) / w if w > 0 else np.nan
        else:
            sid = sum(r["same"] for r in rs) / len(rs)
        wc = sum(r["dASA"] * r["cons"] for r in rs)
        sch = (sum(r["dASA"] * r["cons"] * r["kernel"] for r in rs) / wc
               if wc > 0 else np.nan)
        allr = [r for r in rows if r["species"] == sp]
        cov = len(rs) / len(allr) if allr else 0.0
        out.append({"species": sp, "n_res": len(rs),
                    "S_identity": round(sid, 4), "S_chem": round(sch, 4),
                    "S": round(0.5 * sid + 0.5 * sch, 4),
                    "alignment_coverage": round(cov, 3)})
    return out


def verdict(s):
    """Plain-language recommendation."""
    if s >= 0.90:
        return "高度相似，跨种属成功率预期高"
    if s >= 0.80:
        return "较相似，多数设计可用"
    if s >= 0.70:
        return "中等，建议单独验证"
    if s >= 0.60:
        return "偏低，预计多数设计失效"
    return "低，不建议直接移植"
