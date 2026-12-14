# -*- coding: utf-8 -*-
"""Unit tests for simface core."""
from pathlib import Path

import numpy as np
import pytest

from simface.core.align import map_positions, needleman_wunsch
from simface.core.pdbio import (buried_area, interface_by_contact, read_pdb,
                                surface_residues)
from simface.core.score import conservation, kernel, residue_table, score

EX = Path(__file__).resolve().parents[1] / "examples"


def test_needleman_wunsch_identical():
    a, b = needleman_wunsch("ACDEF", "ACDEF")
    assert a == b == "ACDEF"


def test_needleman_wunsch_indel():
    a, b = needleman_wunsch("ACDEF", "ACDEF")
    assert "-" not in a
    a2, b2 = needleman_wunsch("ACDEF", "ACDEFF")
    assert len(a2) == len(b2)


def test_map_positions_identity():
    m = map_positions("ACDEF", "ACDEF")
    assert m[1] == 1 and m[5] == 5


def test_map_positions_offset():
    # species 序列多出两个 N 端残基
    m = map_positions("ACDEF", "GGACDEF")
    assert m[1] == 3 and m[5] == 7


def test_kernel_identical_is_one():
    assert kernel("W", "W") == 1.0


def test_kernel_bounds():
    for a in "ACDEFGHIKLMNPQRSTVWY":
        for b in "ACDEFGHIKLMNPQRSTVWY":
            v = kernel(a, b)
            assert 0.0 <= v <= 1.0


def test_read_example_structure():
    st = read_pdb(EX / "pdl1_complex.pdb")
    assert set(st.chains) == {"A", "B"}
    assert len(st.sequence("A")) > 50
    assert len(st.sequence("B")) > 50


def test_interface_nonempty():
    st = read_pdb(EX / "pdl1_complex.pdb")
    iface = interface_by_contact(st, "A", "B", 4.0)
    assert 5 <= len(iface) <= 60


def test_buried_area_positive():
    st = read_pdb(EX / "pdl1_complex.pdb")
    iface = interface_by_contact(st, "A", "B", 4.0)
    dasa = buried_area(st, "A", "B")
    values = [dasa[r] for r in iface]
    assert np.mean(values) > 0


def test_surface_residues():
    st = read_pdb(EX / "pdl1_complex.pdb")
    surf = surface_residues(st, "A", 0.25)
    assert len(surf) > 0


def test_score_self_identity():
    st = read_pdb(EX / "pdl1_complex.pdb")
    seq = st.sequence("A")
    m = map_positions(seq, seq)
    pos = dict(m)
    cons, _ = conservation(seq, {"self": seq}, {"self": pos})
    rows = residue_table(set(range(1, len(seq) + 1)), st.residue_aa("A"),
                         {"self": seq}, {"self": pos},
                         {i: 10.0 for i in range(1, len(seq) + 1)}, cons, ["self"])
    s = score(rows, ["self"])[0]
    assert s["S_identity"] == pytest.approx(1.0)
    assert s["S"] == pytest.approx(1.0)


def test_end_to_end_example(tmp_path):
    """跑一遍 CLI，检查关键输出是否存在且 human 的 S = 1。"""
    import csv
    import json
    import sys

    from simface.cli import main

    argv = ["-i", str(EX / "pdl1_complex.pdb"), "--target-chain", "A",
            "--binder-chain", "B", "--orthologs", str(EX / "pdl1_orthologs.json"),
            "-o", str(tmp_path), "--no-render"]
    old = sys.argv
    sys.argv = ["simface"] + argv
    try:
        main(argv)
    finally:
        sys.argv = old

    assert (tmp_path / "S_summary.csv").exists()
    assert (tmp_path / "residue_similarity.csv").exists()
    assert (tmp_path / "similarity_summary.png").exists()

    with open(tmp_path / "S_summary.csv", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    human = [r for r in rows if r["species"] == "human"][0]
    assert float(human["S"]) == pytest.approx(1.0, abs=1e-6)
    # 近缘种应高于远缘种
    d = {r["species"]: float(r["S"]) for r in rows}
    assert d["rhesus"] > d["dog"]
    assert d["marmoset"] > d["mouse"]
