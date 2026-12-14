#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""simface —— 界面相似度预检：判断靶点结合面在别的物种里像不像。"""
import argparse
import json
import sys
from pathlib import Path

from . import __version__
from .core.align import map_positions
from .core.pdbio import (buried_area, interface_by_contact, read_pdb,
                         surface_residues)
from .core.report import (write_colored_pdb, write_csvs, write_figure,
                          write_pymol)
from .core.score import conservation, residue_table, score, verdict


# ---------------------------------------------------------------- helpers
def read_fasta(path):
    seq, name = [], None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = name or line[1:].split()[0]
        elif line:
            seq.append(line)
    return name or Path(path).stem, "".join(seq).upper()


def load_orthologs(args):
    if args.orthologs:
        raw = json.loads(Path(args.orthologs).read_text(encoding="utf-8"))
        return {k: (v if isinstance(v, str) else v.get("sequence", "")).upper()
                for k, v in raw.items() if (v or "")}
    out = {}
    for spec, fasta in zip(args.species, args.species_seq):
        _, seq = read_fasta(fasta)
        out[spec] = seq
    return out


def resolve_orthologs(args):
    """--orthologs / --species-seq / --fetch-uniprot 三种来源。"""
    if args.fetch_uniprot:
        from .core.fetch import COMMON_TAXIDS, build_orthologs
        names = args.fetch_species or ["rhesus", "mouse", "rat", "rabbit", "dog"]
        unknown = [n for n in names if n not in COMMON_TAXIDS]
        if unknown:
            sys.exit("未知物种名：%s\n可用：%s"
                     % (", ".join(unknown), ", ".join(COMMON_TAXIDS)))
        print("从 UniProt 下载 %s 的同源序列……" % args.fetch_uniprot)
        orth, symbol = build_orthologs(
            args.fetch_uniprot, [(n, COMMON_TAXIDS[n]) for n in names])
        if args.save_orthologs:
            Path(args.save_orthologs).write_text(
                json.dumps(orth, ensure_ascii=False, indent=1), encoding="utf-8")
            print("  已保存到 %s" % args.save_orthologs)
        return orth
    return load_orthologs(args)


# ---------------------------------------------------------------- core run
def run_one(pdb_path, args, orth, outdir, quiet=False):
    st = read_pdb(pdb_path)
    if args.target_chain not in st.chains:
        raise SystemExit("PDB 中没有链 %s（可选：%s）"
                         % (args.target_chain, ", ".join(sorted(st.chains))))

    if args.binder_chain:
        if args.binder_chain not in st.chains:
            raise SystemExit("PDB 中没有 binder 链 %s" % args.binder_chain)
        interface = interface_by_contact(st, args.target_chain, args.binder_chain,
                                         args.cutoff)
        dasa = buried_area(st, args.target_chain, args.binder_chain)
        mode = "complex (contact %.1f A)" % args.cutoff
    else:
        interface = surface_residues(st, args.target_chain, args.surface_min_rel)
        dasa = buried_area(st, args.target_chain, None)
        mode = "apo (relative SASA >= %.2f)" % args.surface_min_rel

    if not interface:
        raise SystemExit("没有找到界面/表面残基，检查链 ID 或降低 --surface-min-rel")

    aa_human = st.residue_aa(args.target_chain)
    seq_human = st.sequence(args.target_chain)
    resnums = st.residue_numbers(args.target_chain)
    idx_to_resnum = dict(enumerate(resnums, start=1))

    pos_map = {}
    for sp, seq in orth.items():
        mp = map_positions(seq_human, seq)
        pos_map[sp] = {idx_to_resnum[i]: j for i, j in mp.items()
                       if i in idx_to_resnum}

    species = list(orth)
    cons, _ = conservation(seq_human, orth, pos_map)
    rows = residue_table(interface, aa_human, orth, pos_map, dasa, cons, species)
    summary = score(rows, species, weighted_identity=args.weighted_identity)

    outdir.mkdir(parents=True, exist_ok=True)
    write_csvs(outdir, rows, summary, {
        "tool": "simface %s" % __version__,
        "input": str(pdb_path),
        "target_chain": args.target_chain,
        "binder_chain": args.binder_chain or "-",
        "mode": mode,
        "cutoff_A": args.cutoff,
        "n_interface_residues": len(interface),
        "species": ", ".join(species),
        "identity_weighting": "dASA" if args.weighted_identity else "unweighted",
    })

    if not args.no_pdb:
        pdb_text = Path(pdb_path).read_text(errors="ignore")
        for sp in species:
            sim = {r["residue"]: r["kernel"] for r in rows if r["species"] == sp}
            write_colored_pdb(outdir, pdb_text, args.target_chain, sim, sp)
            write_pymol(outdir, args.target_chain, sim, sp)

    if not args.no_figure:
        write_figure(outdir, rows, summary, args.target_chain,
                     args.name or Path(pdb_path).stem)

    if not args.no_render:
        from .core.render import render_all
        render_all(outdir, st, args.target_chain, rows, species,
                   args.name or Path(pdb_path).stem)

    if not quiet:
        print("\n界面相似度预检  simface %s" % __version__)
        print("  输入      %s" % Path(pdb_path).name)
        print("  模式      %s" % mode)
        print("  靶点链    %s（%d 个界面残基）"
              % (args.target_chain, len(interface)))
        print()
        print("  %-12s %9s %8s %8s  %s"
              % ("物种", "S_identity", "S_chem", "S", "判断"))
        print("  " + "-" * 68)
        for s in sorted(summary, key=lambda x: -(x["S"] if x["S"] == x["S"] else -1)):
            v = s["S"] if s["S"] == s["S"] else 0.0
            print("  %-12s %9.3f %8.3f %8.3f  %s"
                  % (s["species"], s["S_identity"], s["S_chem"], s["S"], verdict(v)))
        print("\n  输出目录  %s" % outdir.resolve())

    return summary, len(interface)


# ---------------------------------------------------------------- main
def build_parser():
    ap = argparse.ArgumentParser(
        prog="simface",
        description="界面相似度预检：输入 PDB，输出各物种的界面相似度 S 与相似位点着色",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""示例
  # 复合物（有 binder）
  simface -i design.pdb --target-chain A --binder-chain B \\
          --orthologs orthologs.json -o out/

  # 只有靶点（设计前）
  simface -i target.pdb --target-chain A --orthologs orthologs.json -o out/

  # 自动从 UniProt 下载同源序列
  simface -i target.pdb --target-chain A --fetch-uniprot Q15116 \\
          --fetch-species rhesus,mouse,rat,dog -o out/

  # 批量
  simface --batch designs/ --target-chain A --binder-chain B \\
          --orthologs orthologs.json -o out/
""")
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("-i", "--input", help="单个 PDB 文件")
    src.add_argument("--batch", help="目录：批量处理其中所有 PDB")

    ap.add_argument("--target-chain", required=True, help="靶点链 ID")
    ap.add_argument("--binder-chain", help="binder 链 ID（省略则用靶点表面）")
    ap.add_argument("-o", "--outdir", default="simface_out", help="输出目录")

    g = ap.add_argument_group("物种序列来源（三选一）")
    g.add_argument("--orthologs", help="JSON：{物种: 序列}")
    g.add_argument("--species", action="append", default=[], help="物种名（配 --species-seq）")
    g.add_argument("--species-seq", action="append", default=[], help="物种序列 FASTA")
    g.add_argument("--fetch-uniprot", metavar="ACC",
                   help="人源 UniProt 编号，自动检索同源序列")
    g.add_argument("--fetch-species", help="逗号分隔的物种名，默认 rhesus,mouse,rat,rabbit,dog")
    g.add_argument("--save-orthologs", metavar="JSON", help="把抓到的序列存成 JSON")

    p = ap.add_argument_group("参数")
    p.add_argument("--cutoff", type=float, default=4.0, help="界面接触阈值（Å），默认 4.0")
    p.add_argument("--surface-min-rel", type=float, default=0.25,
                   help="无 binder 时暴露残基的相对 SASA 下限，默认 0.25")
    p.add_argument("--weighted-identity", action="store_true",
                   help="S_identity 用 ΔASA 加权（默认等权）")
    p.add_argument("--name", help="图中显示的靶点名")
    p.add_argument("--pattern", default="*.pdb", help="批量模式的文件通配符")

    q = ap.add_argument_group("输出开关")
    q.add_argument("--no-pdb", action="store_true", help="不写着色 PDB / PyMOL 脚本")
    q.add_argument("--no-figure", action="store_true", help="不写二维汇总图")
    q.add_argument("--no-render", action="store_true", help="不写三维 PNG")
    q.add_argument("--version", action="version", version="simface %s" % __version__)
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.fetch_species:
        args.fetch_species = [s.strip() for s in args.fetch_species.split(",") if s.strip()]

    orth = resolve_orthologs(args)
    if not orth:
        sys.exit("请提供物种序列：--orthologs / --species-seq / --fetch-uniprot")

    if args.batch:
        files = sorted(Path(args.batch).glob(args.pattern))
        if not files:
            sys.exit("目录里没有匹配 %s 的文件" % args.pattern)
        print("批量处理 %d 个文件" % len(files))
        import csv
        agg = []
        for f in files:
            sub = Path(args.outdir) / f.stem
            try:
                summary, nint = run_one(f, args, orth, sub, quiet=True)
            except SystemExit as e:
                print("  跳过 %s：%s" % (f.name, e))
                continue
            for s in summary:
                agg.append({"file": f.name, "target_chain": args.target_chain,
                            "binder_chain": args.binder_chain or "-",
                            "n_interface": nint, **s})
            print("  %-40s %d 个物种" % (f.name, len(summary)))
        out = Path(args.outdir)
        out.mkdir(parents=True, exist_ok=True)
        if agg:
            with open(out / "batch_summary.csv", "w", newline="",
                      encoding="utf-8-sig") as fh:
                w = csv.DictWriter(fh, fieldnames=list(agg[0]))
                w.writeheader()
                w.writerows(agg)
            print("\n汇总：%s" % (out / "batch_summary.csv").resolve())
        return

    out = Path(args.outdir)
    run_one(Path(args.input), args, orth, out)
    print("    residue_similarity.csv   逐残基明细")
    print("    S_summary.csv            各种属的 S")
    if not args.no_pdb:
        print("    similarity_<物种>.pdb    B-factor 写为相似度")
        print("    color_<物种>.pml         PyMOL 着色脚本")
    if not args.no_figure:
        print("    similarity_summary.png   二维汇总图")
    if not args.no_render:
        print("    structure_png/<物种>.png 三维预览（无需 PyMOL）")


if __name__ == "__main__":
    main()
