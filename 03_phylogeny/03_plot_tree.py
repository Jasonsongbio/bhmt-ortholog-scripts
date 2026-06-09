#!/usr/bin/env python3
"""
03_plot_tree.py

绘制 45 物种 cladogram + BHMT 有/无标注。
  - 拓扑树，所有分支等长，末端右对齐
  - 根在左，末端向右
  - 无时间轴
  - BHMT 圆点: 绿=Present, 橙=Fragment, 红空心=Absent
  - 物种标签: 拉丁名（斜体）+ 中文名（正体）
  - 100% 矢量 PDF
"""

import json
from pathlib import Path

import matplotlib
import matplotlib.font_manager as fm

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from Bio import Phylo

# ── 路径 ──
BASE = Path("/home/ug1708/workspace/mothgenome/project_bhmt/transcriptome")
DATA = BASE / "results/phylogeny"
FIGS = BASE / "figures"
FIGS.mkdir(parents=True, exist_ok=True)

NWK = DATA / "species_topology_tree.nwk"
META = DATA / "species_metadata.json"

# ── 中文字体 ──
_CN_FONT_PATH = "/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf"
_cn_prop = fm.FontProperties(fname=_CN_FONT_PATH)

# ── 矢量设置 ──
matplotlib.rcParams.update(
    {
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
        "font.size": 7,
    }
)

# ── 颜色 & 线宽 ──
BHMT_C = {"Present": "#2ca02c", "Absent": "#d62728", "Fragment": "#ff7f0e"}
BRANCH = "#333333"
BLW = 0.8


# ────────────────────────────────────────────────
def short_name(s):
    """Homo_sapiens → H. sapiens"""
    p = s.split("_")
    return f"{p[0][0]}. {' '.join(p[1:])}" if len(p) >= 2 else s


def calc_depths(tree):
    """累积分支长度（= 边数，因为每条 BL=1.0）"""
    d = {}

    def walk(clade, depth):
        d[clade] = depth
        for ch in clade.clades:
            walk(ch, depth + (ch.branch_length or 0))

    walk(tree.root, 0)
    return d


def draw_cladogram(tree, meta, prefix, highlight="Locusta_migratoria"):
    """
    Cladogram: 所有末端右对齐，内部节点按自然深度定位。
    """
    tips = tree.get_terminals()
    n = len(tips)
    D = calc_depths(tree)
    MAX_X = max(D.values())  # 最深末端深度

    # ── 布局参数 ──
    gap = 1.0
    rpad = MAX_X * 0.35  # 右侧留白（物种名 + 图例）
    fig_w = 14
    fig_h = max(7, n * 0.26)

    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    fig.subplots_adjust(left=0.03, right=0.97, top=0.97, bottom=0.05)

    # ── y 坐标 (等间距, 早分化在上) ──
    # tips 按 Newick 深度优先序: 第一个 = 最基干类群 → 翻转使其在上方
    ty = {t.name: (n - 1 - i) * gap for i, t in enumerate(tips)}
    H = (n - 1) * gap

    def yof(c):
        if c.is_terminal():
            return ty.get(c.name, 0)
        ch = c.clades
        return sum(yof(x) for x in ch) / len(ch)

    # ── 递归绘制分支 ──
    def draw_clade(clade):
        if clade.is_terminal():
            return
        px = D[clade]
        ys = []
        for ch in clade.clades:
            cy = yof(ch)
            ys.append(cy)
            # 末端对齐到 MAX_X，内部节点用自然深度
            cx = MAX_X if ch.is_terminal() else D[ch]
            ax.plot(
                [px, cx], [cy, cy],
                color=BRANCH, lw=BLW, solid_capstyle="round",
            )
            draw_clade(ch)
        # 垂直线连接兄弟
        if len(ys) >= 2:
            ax.plot(
                [px, px], [min(ys), max(ys)],
                color=BRANCH, lw=BLW, solid_capstyle="round",
            )

    draw_clade(tree.root)

    # ── 末端标注: BHMT 圆点 + 拉丁名（斜体）+ 中文名（正体） ──
    dot_x = MAX_X + MAX_X * 0.015
    nm_x = dot_x + MAX_X * 0.025

    for t in tips:
        yi = ty[t.name]
        bhmt = meta.get(t.name, {}).get("bhmt", "Absent")
        col = BHMT_C.get(bhmt, "#888")
        fc = col if bhmt != "Absent" else "none"
        ax.plot(dot_x, yi, "o", ms=4.5, mfc=fc, mec=col, mew=0.8)

        nm = short_name(t.name)
        cn = meta.get(t.name, {}).get("cn_name", "")
        is_hl = t.name == highlight
        nm_color = "#D55E00" if is_hl else "#333"
        nm_weight = "bold" if is_hl else "normal"

        # 拉丁名（斜体）
        txt_lat = ax.text(
            nm_x, yi, nm, fontsize=6.5,
            va="center", ha="left", style="italic",
            fontweight=nm_weight, color=nm_color,
        )
        # 中文名（正体，紧跟拉丁名之后）
        if cn:
            fig.canvas.draw()
            lat_w = txt_lat.get_window_extent(
                renderer=fig.canvas.get_renderer()
            ).transformed(ax.transData.inverted()).width
            cn_prop_s = fm.FontProperties(
                fname=_CN_FONT_PATH, size=6, weight=nm_weight,
            )
            ax.text(
                nm_x + lat_w + MAX_X * 0.008, yi, cn,
                fontproperties=cn_prop_s,
                va="center", ha="left",
                color=nm_color,
            )

    # ── x 轴 ──
    ax.set_xlim(-MAX_X * 0.02, MAX_X + rpad)
    ax.set_ylim(-1.5, H + 1.5)
    ax.set_xticks([])  # 无时间刻度

    # ── 节点标签（内部类群名） ──
    label_set = {
        # 后生动物大类群
        "Eumetazoa", "ParaHoxozoa", "Bilateria",
        "Deuterostomia", "Protostomia",
        "Spiralia", "Ecdysozoa",
        # 节肢动物
        "Arthropoda", "Pancrustacea",
        "Hexapoda", "Dicondylia", "Pterygota",
        "Palaeoptera", "Neoptera",
        "Polyneoptera", "Dictyoptera",
        "Eumetabola", "Holometabola",
        "Paraneoptera",
        "Amphiesmenoptera", "Antliophora",
        "Aparaglossata", "Neuropteroidea",
    }
    for c in tree.get_nonterminals():
        if c.name in label_set:
            cx = D[c]
            cy = yof(c)
            # 标签放在节点正上方
            ax.text(
                cx, cy - 0.45, c.name, fontsize=4.8,
                ha="center", va="top", color="#777",
                style="italic", alpha=0.9,
            )

    # ── 右侧大类群色带 + 标签 ──
    # 计算每个大类群覆盖的 y 范围
    group_defs = [
        ("Porifera", ["Amphimedon_queenslandica"], "#a6cee3"),
        ("Placozoa", ["Trichoplax_adhaerens"], "#b2df8a"),
        ("Cnidaria", ["Nematostella_vectensis"], "#fb9a99"),
        ("Deuterostomia", ["Danio_rerio", "Xenopus_tropicalis", "Gallus_gallus", "Homo_sapiens"], "#fdbf6f"),
        ("Spiralia", ["Capitella_teleta", "Lottia_gigantea"], "#cab2d6"),
        ("Ecdysozoa", None, "#ffffb2"),  # 自动覆盖其余物种
    ]

    label_x = MAX_X + rpad * 0.70  # 类群标签位置
    for gname, species_list, gcol in group_defs:
        if species_list is None:
            # Ecdysozoa = 从 C. elegans 到 A. aegypti
            continue  # 稍后手动处理
        ys_group = [ty[s] for s in species_list if s in ty]
        if not ys_group:
            continue
        ymin, ymax = min(ys_group) - 0.35, max(ys_group) + 0.35
        # 半透明背景色带
        ax.axhspan(ymin, ymax, xmin=0.92, xmax=0.98,
                    color=gcol, alpha=0.35, zorder=0)
        ax.text(label_x, (ymin + ymax) / 2, gname,
                fontsize=5.5, ha="center", va="center",
                color="#555", fontstyle="normal", fontweight="bold",
                rotation=90 if (ymax - ymin) < 1.5 else 0)

    # ── 隐藏 y 轴装饰 ──
    ax.set_yticks([])
    for sp in ("left", "top", "right"):
        ax.spines[sp].set_visible(False)

    # ── BHMT 图例 ──
    handles = [
        Line2D([0], [0], marker="o", color="w",
               mfc=BHMT_C["Present"], ms=6, label="Present"),
        Line2D([0], [0], marker="o", color="w",
               mfc=BHMT_C["Fragment"], ms=6, label="Fragment"),
        Line2D([0], [0], marker="o", color="w", mfc="none",
               mec=BHMT_C["Absent"], mew=1, ms=6, label="Absent"),
    ]
    ax.legend(
        handles=handles, loc="lower right",
        fontsize=6, title="BHMT", title_fontsize=6.5,
        frameon=False,
    )

    # ── 保存 ──
    pdf_path = FIGS / f"{prefix}.pdf"
    png_path = FIGS / f"{prefix}.png"
    fig.savefig(pdf_path, dpi=300, bbox_inches="tight")
    fig.savefig(png_path, dpi=150, bbox_inches="tight")
    print(f"PDF: {pdf_path}")
    print(f"PNG: {png_path}")
    plt.close(fig)

    # ── 矢量验证 ──
    try:
        import fitz

        doc = fitz.open(str(pdf_path))
        ni = sum(len(p.get_images(full=True)) for p in doc)
        np_ = sum(len(p.get_drawings()) for p in doc)
        tag = "OK pure vector" if ni == 0 else f"WARN {ni} raster"
        print(f"  {tag}: {ni} img / {np_} paths")
        doc.close()
    except ImportError:
        print("  (PyMuPDF not installed, skip validation)")


# ────────────────────────────────────────────────
def main():
    meta = json.loads(META.read_text())
    full = Phylo.read(str(NWK), "newick")

    # ── 1) 完整后生动物树 (45 物种) ──
    print("=" * 50)
    print("1. Full metazoa cladogram (45 species)")
    print("=" * 50)
    draw_cladogram(full, meta, "E1_bhmt_species_tree")

    # ── 2) 节肢动物子树 ──
    print("\n" + "=" * 50)
    print("2. Arthropoda subtree")
    print("=" * 50)
    arthro = next(
        (c for c in full.find_clades() if c.name == "Arthropoda"), None
    )
    if arthro:
        TreeCls = full.__class__
        at = TreeCls(root=arthro)
        n_at = len(at.get_terminals())
        print(f"  Arthropoda tips: {n_at}")
        draw_cladogram(at, meta, "E2_bhmt_arthropoda_tree")
    else:
        print("  Arthropoda node not found")


if __name__ == "__main__":
    main()
