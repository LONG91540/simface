# -*- coding: utf-8 -*-
"""3D structure preview without PyMOL (matplotlib only)."""
from pathlib import Path

import numpy as np


def _pca_view(xyz):
    """Rotate coordinates so the two largest variance axes face the viewer."""
    c = xyz - xyz.mean(axis=0)
    u, s, vt = np.linalg.svd(c, full_matrices=False)
    return c @ vt.T


def render_structure(outfile, st, chain, sim_by_res, title, species,
                     width=5.2, dpi=300):
    """Grey CA trace + space-filling dots, interface residues coloured by similarity."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from .report import sim_to_rgb

    for f in ("Microsoft YaHei", "SimHei", "Noto Sans CJK SC", "DejaVu Sans"):
        if any(f.lower() in x.name.lower() for x in font_manager.fontManager.ttflist):
            plt.rcParams["font.family"] = f
            break

    atoms = [a for a in st.atoms if a.chain == chain]
    if not atoms:
        return False
    xyz = np.array([(a.x, a.y, a.z) for a in atoms])
    res = np.array([a.resseq for a in atoms])
    names = np.array([a.name for a in atoms])
    xyz = _pca_view(xyz)

    ca = names == "CA"
    fig = plt.figure(figsize=(width, width * 0.92))
    ax = fig.add_subplot(111)
    ax.set_axis_off()

    # 主链淡灰
    ax.plot(xyz[ca, 0], xyz[ca, 1], "-", color="#c9c9c9", lw=1.1, zorder=1)
    # 全部重原子淡灰点
    ax.scatter(xyz[:, 0], xyz[:, 1], s=2.5, color="#cfcfcf", alpha=0.55,
               linewidths=0, zorder=2)

    # 界面残基按相似度着色（按 z 排序，远的先画）
    order = np.argsort(xyz[:, 2])
    for r, v in sorted(sim_by_res.items()):
        m = (res == r) & ~ca
        if not m.any():
            continue
        c = sim_to_rgb(v)
        ax.scatter(xyz[m, 0], xyz[m, 1], s=42 if v >= 0.5 else 34, color=c,
                   edgecolors="#4a4a4a", linewidths=0.3, zorder=4, alpha=0.9)
        ax.text(xyz[m, 0].mean(), xyz[m, 1].mean(), str(r), fontsize=4.6,
                color="#1a1a1a", ha="center", va="center", zorder=6)
    del order

    ax.set_title("%s · %s\n界面相似度（红=相似，蓝=不相似）" % (title, species),
                 fontsize=9, pad=4)
    ax.set_aspect("equal")

    # 色标
    import matplotlib as mpl
    sm = mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(0, 1),
                               cmap=mpl.colors.LinearSegmentedColormap.from_list(
                                   "sim", [sim_to_rgb(i / 10) for i in range(11)]))
    cb = fig.colorbar(sm, ax=ax, fraction=0.035, pad=0.01)
    cb.set_label("相似度", fontsize=7.5)
    cb.ax.tick_params(labelsize=6.5)

    fig.savefig(outfile, dpi=dpi, bbox_inches="tight",
                facecolor="white")
    plt.close(fig)
    return True


def render_all(outdir, st, chain, rows, species_list, title):
    """One PNG per species."""
    out = Path(outdir) / "structure_png"
    out.mkdir(exist_ok=True)
    made = []
    for sp in species_list:
        sim = {r["residue"]: r["kernel"] for r in rows if r["species"] == sp}
        if not sim:
            continue
        f = out / ("%s.png" % sp)
        if render_structure(f, st, chain, sim, title, sp):
            made.append(f)
    return made
