# -*- coding: utf-8 -*-
"""Global sequence alignment and position mapping."""
import numpy as np

MATCH, MISMATCH, GAP = 2.0, -1.0, -2.0


def needleman_wunsch(a, b):
    """Global alignment of two sequences. Returns (aligned_a, aligned_b)."""
    n, m = len(a), len(b)
    if n == 0 or m == 0:
        return a + "-" * m, "-" * n + b
    # 用 numpy 建分矩阵，回溯用列表
    score = np.zeros((n + 1, m + 1), dtype=np.float32)
    score[:, 0] = np.arange(n + 1) * GAP
    score[0, :] = np.arange(m + 1) * GAP
    for i in range(1, n + 1):
        ai = a[i - 1]
        row, prev = score[i], score[i - 1]
        for j in range(1, m + 1):
            d = prev[j - 1] + (MATCH if ai == b[j - 1] else MISMATCH)
            u = prev[j] + GAP
            l = row[j - 1] + GAP
            row[j] = max(d, u, l)
    i, j = n, m
    out_a, out_b = [], []
    while i > 0 and j > 0:
        s = score[i][j]
        if s == score[i - 1][j - 1] + (MATCH if a[i - 1] == b[j - 1] else MISMATCH):
            out_a.append(a[i - 1]); out_b.append(b[j - 1]); i -= 1; j -= 1
        elif s == score[i - 1][j] + GAP:
            out_a.append(a[i - 1]); out_b.append("-"); i -= 1
        else:
            out_a.append("-"); out_b.append(b[j - 1]); j -= 1
    while i > 0:
        out_a.append(a[i - 1]); out_b.append("-"); i -= 1
    while j > 0:
        out_a.append("-"); out_b.append(b[j - 1]); j -= 1
    return "".join(reversed(out_a)), "".join(reversed(out_b))


def map_positions(seq_human, seq_species, human_numbers=None):
    """Map 1-based human sequence positions to 1-based species positions.

    human_numbers: optional list of residue numbers parallel to seq_human
                   (use when the structure omits the N-terminus).
    Returns {human_index_1based: species_index_1based or None}
    """
    al_h, al_s = needleman_wunsch(seq_human, seq_species)
    mapping, hi, si = {}, 0, 0
    for ch, cs in zip(al_h, al_s):
        if ch != "-":
            hi += 1
        if cs != "-":
            si += 1
        if ch != "-":
            mapping[hi] = si if cs != "-" else None
    return mapping
