#!/usr/bin/env python3
"""
05_simplified_tree.py

精简树：每目保留 1 个代表物种（共 32 种），生成 4 张图。
  F1: Cladogram 全树（32 种）
  F2: Cladogram 节肢动物子树（24 种）
  F3: Proportional 全树（32 种）
  F4: Proportional 节肢动物子树（24 种）

保留特性:
  - 双语标签（拉丁斜体 + 中文正体）
  - 早分化在上，晚分化在下
  - 末端分支虚线（proportional 树）
  - BHMT 圆点标注
  - 100% 矢量 PDF
"""

import json
from pathlib import Path

import matplotlib
import matplotlib.font_manager as fm

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from Bio import Phylo

# ── 路径 ──
BASE = Path("/home/ug1708/workspace/mothgenome/project_bhmt/transcriptome")
DATA = BASE / "results/phylogeny"
FIGS = BASE / "figures"
FIGS.mkdir(parents=True, exist_ok=True)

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

# ── 颜色 ──
BHMT_C = {"Present": "#2ca02c", "Absent": "#d62728", "Fragment": "#ff7f0e"}
BRANCH = "#333333"
BLW = 0.8

HIGHLIGHT = "Locusta_migratoria"


# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
# 树定义（含分歧时间，仅用于视觉比例）
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
#
# Metazoa
# ├── Amphimedon_queenslandica (Porifera)
# └── Eumetazoa
#     ├── Trichoplax_adhaerens (Placozoa)
#     └── ParaHoxozoa
#         ├── Nematostella_vectensis (Cnidaria)
#         └── Bilateria
#             ├── Deuterostomia
#             │   ├── Danio_rerio (Actinopterygii)
#             │   └── Sarcopterygii
#             │       ├── Xenopus_tropicalis (Amphibia)
#             │       └── Amniota
#             │           ├── Gallus_gallus (Aves)
#             │           └── Homo_sapiens (Mammalia)
#             └── Protostomia
#                 ├── Spiralia
#                 │   ├── Capitella_teleta (Annelida)
#                 │   └── Lottia_gigantea (Mollusca)
#                 └── Ecdysozoa
#                     ├── Caenorhabditis_elegans (Nematoda)
#                     └── Arthropoda
#                         ├── Chelicerata
#                         │   └── Ixodes_scapularis
#                         ├── Myriapoda
#                         │   └── Strigamia_maritima
#                         └── Pancrustacea
#                             ├── Crustacea
#                             │   └── Daphnia_pulex
#                             └── Hexapoda
#                                 ├── Archaeognatha
#                                 │   └── Machilis_hrabei
#                                 └── Dicondylia
#                                     ├── Zygentoma
#                                     │   └── Lepisma_saccharinum
#                                     └── Pterygota
#                                         ├── Palaeoptera
#                                         │   ├── Odonata
#                                         │   │   └── Ischnura_elegans
#                                         │   └── Ephemeroptera
#                                         │       └── Cloeon_dipterum
#                                         └── Neoptera
#                                             ├── Polyneoptera
#                                             │   ├── Plecoptera
#                                             │   │   └── Brachyptera_putata
#                                             │   ├── Orthoptera
#                                             │   │   └── Locusta_migratoria
#                                             │   ├── Embia_tyrrhenica (Embioptera)
#                                             │   ├── Phasmatodea
#                                             │   │   └── Timema_cristinae
#                                             │   ├── Dictyoptera
#                                             │   │   ├── Blattodea_s.s.
#                                             │   │   │   └── Periplaneta_americana
#                                             │   │   └── Tenodera_sinensis (Mantodea)
#                                             │   └── Labia_minor (Dermaptera)
#                                             └── Eumetabola
#                                                 ├── Paraneoptera
#                                                 │   ├── Condylognatha
#                                                 │   │   ├── Acyrthosiphon_pisum (Hemiptera)
#                                                 │   │   └── Frankliniella_fusca (Thysanoptera)
#                                                 │   └── Liposcelis_bostrychophila (Psocodea)
#                                                 └── Holometabola
#                                                     ├── Hymenoptera
#                                                     │   └── Apis_mellifera
#                                                     └── Aparaglossata
#                                                         ├── Coleopterida
#                                                         │   ├── Coleoptera
#                                                         │   │   └── Tribolium_castaneum
#                                                         │   └── Stylops_aterrimus (Strepsiptera)
#                                                         └── Neuropteroidea
#                                                             ├── Neuropterida
#                                                             │   ├── Xanthostigma_xanthostigma (Raphidioptera)
#                                                             │   └── Euneuroptera
#                                                             │       ├── Sialis_lutaria (Megaloptera)
#                                                             │       └── Chrysoperla_carnea (Neuroptera)
#                                                             └── Euneuropteroidea
#                                                                 ├── Amphiesmenoptera
#                                                                 │   ├── Lepidoptera
#                                                                 │   │   └── Bombyx_mori
#                                                                 │   └── Trichoptera
#                                                                 │       └── Agapetus_fuscipes
#                                                                 └── Antliophora
#                                                                     ├── Mecopteroidea
#                                                                     │   ├── Panorpa_liui (Mecoptera)
#                                                                     │   └── Ctenocephalides_felis (Siphonaptera)
#                                                                     └── Diptera
#                                                                         └── Drosophila_melanogaster


def tip(name, bhmt, order, cls, phylum):
    return {
        "name": name,
        "age": 0,
        "bhmt": bhmt,
        "order": order,
        "class": cls,
        "phylum": phylum,
    }


def node(name, age, children):
    return {"name": name, "age": age, "children": children}


# ── 38 物种比例树（含 6 个小目） ──
TREE_PROP = node("Metazoa", 800, [
    tip("Amphimedon_queenslandica", "Present", "", "Demospongiae", "Porifera"),
    node("Eumetazoa", 740, [
        tip("Trichoplax_adhaerens", "Present", "", "", "Placozoa"),
        node("ParaHoxozoa", 700, [
            tip("Nematostella_vectensis", "Present", "", "Anthozoa", "Cnidaria"),
            node("Bilateria", 680, [
                node("Deuterostomia", 630, [
                    tip("Danio_rerio", "Present", "", "Actinopterygii", "Chordata"),
                    node("Sarcopterygii", 420, [
                        tip("Xenopus_tropicalis", "Present", "", "Amphibia", "Chordata"),
                        node("Amniota", 350, [
                            tip("Gallus_gallus", "Present", "", "Aves", "Chordata"),
                            tip("Homo_sapiens", "Present", "", "Mammalia", "Chordata"),
                        ]),
                    ]),
                ]),
                node("Protostomia", 630, [
                    node("Spiralia", 600, [
                        tip("Capitella_teleta", "Present", "", "Polychaeta", "Annelida"),
                        tip("Lottia_gigantea", "Present", "", "Gastropoda", "Mollusca"),
                    ]),
                    node("Ecdysozoa", 600, [
                        tip("Caenorhabditis_elegans", "Absent", "", "Chromadorea", "Nematoda"),
                        node("Arthropoda", 540, [
                            node("Chelicerata", 530, [
                                tip("Ixodes_scapularis", "Present", "", "Arachnida", "Arthropoda"),
                            ]),
                            node("Myriapoda", 510, [
                                tip("Strigamia_maritima", "Present", "", "Chilopoda", "Arthropoda"),
                            ]),
                            node("Pancrustacea", 490, [
                                node("Crustacea", 485, [
                                    tip("Daphnia_pulex", "Present", "", "Branchiopoda", "Arthropoda"),
                                ]),
                                node("Hexapoda", 479, [
                                    node("Archaeognatha", 470, [
                                        tip("Machilis_hrabei", "Present", "Archaeognatha", "Insecta", "Arthropoda"),
                                    ]),
                                    node("Dicondylia", 460, [
                                        node("Zygentoma", 450, [
                                            tip("Lepisma_saccharinum", "Present", "Zygentoma", "Insecta", "Arthropoda"),
                                        ]),
                                        node("Pterygota", 406, [
                                            node("Palaeoptera", 400, [
                                                node("Odonata", 380, [
                                                    tip("Ischnura_elegans", "Present", "Odonata", "Insecta", "Arthropoda"),
                                                ]),
                                                tip("Cloeon_dipterum", "Absent", "Ephemeroptera", "Insecta", "Arthropoda"),
                                            ]),
                                            node("Neoptera", 390, [
                                                node("Polyneoptera", 350, [
                                                    node("Plecoptera", 300, [
                                                        tip("Brachyptera_putata", "Present", "Plecoptera", "Insecta", "Arthropoda"),
                                                    ]),
                                                    node("Orthoptera", 280, [
                                                        tip("Locusta_migratoria", "Present", "Orthoptera", "Insecta", "Arthropoda"),
                                                    ]),
                                                    tip("Embia_tyrrhenica", "Present", "Embioptera", "Insecta", "Arthropoda"),
                                                    node("Phasmatodea", 280, [
                                                        tip("Timema_cristinae", "Present", "Phasmatodea", "Insecta", "Arthropoda"),
                                                    ]),
                                                    node("Dictyoptera", 300, [
                                                        node("Blattodea_sensu_stricto", 250, [
                                                            tip("Periplaneta_americana", "Absent", "Blattodea", "Insecta", "Arthropoda"),
                                                        ]),
                                                        tip("Tenodera_sinensis", "Absent", "Mantodea", "Insecta", "Arthropoda"),
                                                    ]),
                                                    tip("Labia_minor", "Absent", "Dermaptera", "Insecta", "Arthropoda"),
                                                ]),
                                                node("Eumetabola", 375, [
                                                    node("Paraneoptera", 330, [
                                                        node("Condylognatha", 310, [
                                                            tip("Acyrthosiphon_pisum", "Absent", "Hemiptera", "Insecta", "Arthropoda"),
                                                            tip("Frankliniella_fusca", "Absent", "Thysanoptera", "Insecta", "Arthropoda"),
                                                        ]),
                                                        tip("Liposcelis_bostrychophila", "Absent", "Psocodea", "Insecta", "Arthropoda"),
                                                    ]),
                                                    node("Holometabola", 359, [
                                                        node("Hymenoptera", 280, [
                                                            tip("Apis_mellifera", "Absent", "Hymenoptera", "Insecta", "Arthropoda"),
                                                        ]),
                                                        node("Aparaglossata", 305, [
                                                            # Coleopterida: Coleoptera + Strepsiptera
                                                            node("Coleopterida", 295, [
                                                                node("Coleoptera", 280, [
                                                                    tip("Tribolium_castaneum", "Absent", "Coleoptera", "Insecta", "Arthropoda"),
                                                                ]),
                                                                tip("Stylops_aterrimus", "Absent", "Strepsiptera", "Insecta", "Arthropoda"),
                                                            ]),
                                                            node("Neuropteroidea", 295, [
                                                                # Neuropterida: Raphidioptera + Megaloptera + Neuroptera
                                                                node("Neuropterida", 280, [
                                                                    tip("Xanthostigma_xanthostigma", "Absent", "Raphidioptera", "Insecta", "Arthropoda"),
                                                                    node("Euneuroptera", 265, [
                                                                        tip("Sialis_lutaria", "Absent", "Megaloptera", "Insecta", "Arthropoda"),
                                                                        tip("Chrysoperla_carnea", "Absent", "Neuroptera", "Insecta", "Arthropoda"),
                                                                    ]),
                                                                ]),
                                                                # Amphiesmenoptera + Antliophora
                                                                node("Euneuropteroidea", 275, [
                                                                    node("Amphiesmenoptera", 250, [
                                                                        node("Lepidoptera", 200, [
                                                                            tip("Bombyx_mori", "Absent", "Lepidoptera", "Insecta", "Arthropoda"),
                                                                        ]),
                                                                        node("Trichoptera", 200, [
                                                                            tip("Agapetus_fuscipes", "Absent", "Trichoptera", "Insecta", "Arthropoda"),
                                                                        ]),
                                                                    ]),
                                                                    node("Antliophora", 260, [
                                                                        # Mecopteroidea: Mecoptera + Siphonaptera
                                                                        node("Mecopteroidea", 248, [
                                                                            tip("Panorpa_liui", "Absent", "Mecoptera", "Insecta", "Arthropoda"),
                                                                            tip("Ctenocephalides_felis", "Absent", "Siphonaptera", "Insecta", "Arthropoda"),
                                                                        ]),
                                                                        node("Diptera", 220, [
                                                                            tip("Drosophila_melanogaster", "Absent", "Diptera", "Insecta", "Arthropoda"),
                                                                        ]),
                                                                    ]),
                                                                ]),
                                                            ]),
                                                        ]),
                                                    ]),
                                                ]),
                                            ]),
                                        ]),
                                    ]),
                                ]),
                            ]),
                        ]),
                    ]),
                ]),
            ]),
        ]),
    ]),
])


# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
# Newick 生成
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

def prop_to_newick(n):
    """比例树 → Newick（BL = 父子年龄差）"""
    if "children" not in n:
        return n["name"]
    parts = []
    for c in n["children"]:
        bl = n["age"] - c["age"]
        if bl <= 0:
            bl = 0.01
        parts.append(prop_to_newick(c) + f":{bl:.1f}")
    return f"({','.join(parts)}){n['name']}"


def clad_to_newick(n):
    """Cladogram → Newick（BL = 1.0）"""
    if "children" not in n:
        return n["name"]
    parts = [clad_to_newick(c) + ":1.0" for c in n["children"]]
    return f"({','.join(parts)}){n['name']}"


def collect_tips(n):
    if "children" not in n:
        return [n]
    result = []
    for c in n["children"]:
        result.extend(collect_tips(c))
    return result


# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
# 通用绘图工具
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

def short_name(s):
    p = s.split("_")
    return f"{p[0][0]}. {' '.join(p[1:])}" if len(p) >= 2 else s


def calc_depths(tree):
    d = {}
    def walk(clade, depth):
        d[clade] = depth
        for ch in clade.clades:
            walk(ch, depth + (ch.branch_length or 0))
    walk(tree.root, 0)
    return d


def _taxon_label(meta_entry):
    """从元数据中提取分类标签：优先目 → 纲 → 门"""
    order = meta_entry.get("order", "")
    if order:
        return order
    cls = meta_entry.get("class", "")
    if cls:
        return cls
    return meta_entry.get("phylum", "")


def add_bilingual_labels(tips, ty, meta, ax, fig, label_x, RA):
    """添加双语物种标签 + 分类目名 + BHMT 圆点"""
    dot_x = label_x - RA * 0.025
    nm_x = label_x
    gap_em = RA * 0.008  # 元素间最小间距

    for t in tips:
        yi = ty[t.name]
        entry = meta.get(t.name, {})
        bhmt = entry.get("bhmt", "Absent")
        col = BHMT_C.get(bhmt, "#888")
        fc = col if bhmt != "Absent" else "none"
        ax.plot(dot_x, yi, "o", ms=4.5, mfc=fc, mec=col, mew=0.8)

        nm = short_name(t.name)
        cn = entry.get("cn_name", "")
        taxon = _taxon_label(entry)
        is_hl = t.name == HIGHLIGHT
        nm_color = "#D55E00" if is_hl else "#333"
        nm_weight = "bold" if is_hl else "normal"

        # 1) 拉丁名（斜体）
        txt_lat = ax.text(nm_x, yi, nm, fontsize=6.5,
                          va="center", ha="left", style="italic",
                          fontweight=nm_weight, color=nm_color)

        fig.canvas.draw()
        lat_w = txt_lat.get_window_extent(
            renderer=fig.canvas.get_renderer()
        ).transformed(ax.transData.inverted()).width

        cur_x = nm_x + lat_w + gap_em

        # 2) 中文名（正体）
        if cn:
            cn_prop_s = fm.FontProperties(
                fname=_CN_FONT_PATH, size=6, weight=nm_weight,
            )
            txt_cn = ax.text(cur_x, yi, cn,
                             fontproperties=cn_prop_s,
                             va="center", ha="left", color=nm_color)
            fig.canvas.draw()
            cn_w = txt_cn.get_window_extent(
                renderer=fig.canvas.get_renderer()
            ).transformed(ax.transData.inverted()).width
            cur_x += cn_w + gap_em

        # 3) 目/纲/门名（正体，较小，浅色）
        if taxon:
            ax.text(cur_x, yi, taxon, fontsize=5.5,
                    va="center", ha="left", color="#888",
                    fontstyle="normal")


def add_node_labels(tree, D, yof, ax):
    """添加内部节点标签"""
    label_set = {
        "Eumetazoa", "Bilateria",
        "Deuterostomia", "Protostomia",
        "Spiralia", "Ecdysozoa",
        "Arthropoda", "Pancrustacea",
        "Hexapoda", "Pterygota",
        "Neoptera", "Polyneoptera",
        "Eumetabola", "Holometabola",
        "Paraneoptera",
    }
    for c in tree.get_nonterminals():
        if c.name in label_set:
            ax.text(D[c], yof(c) - 0.45, c.name, fontsize=4.8,
                    ha="center", va="top", color="#777",
                    style="italic", alpha=0.9)


def add_legend(ax):
    handles = [
        Line2D([0], [0], marker="o", color="w",
               mfc=BHMT_C["Present"], ms=6, label="Present"),
        Line2D([0], [0], marker="o", color="w",
               mfc=BHMT_C["Fragment"], ms=6, label="Fragment"),
        Line2D([0], [0], marker="o", color="w", mfc="none",
               mec=BHMT_C["Absent"], mew=1, ms=6, label="Absent"),
    ]
    ax.legend(handles=handles, loc="lower right",
              fontsize=6, title="BHMT", title_fontsize=6.5,
              frameon=False)


def save_and_validate(fig, prefix):
    pdf_path = FIGS / f"{prefix}.pdf"
    png_path = FIGS / f"{prefix}.png"
    fig.savefig(pdf_path, dpi=300, bbox_inches="tight")
    fig.savefig(png_path, dpi=150, bbox_inches="tight")
    print(f"PDF: {pdf_path}")
    print(f"PNG: {png_path}")
    plt.close(fig)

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


# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
# F1/F2: Cladogram（等长分支，末端右对齐）
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

def draw_cladogram(tree, meta, prefix):
    tips = tree.get_terminals()
    n = len(tips)
    D = calc_depths(tree)
    MAX_X = max(D.values())

    gap = 1.0
    rpad = MAX_X * 0.72  # 加宽右侧放分类标注
    fig_w = 16
    fig_h = max(7, n * 0.30)

    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    fig.subplots_adjust(left=0.03, right=0.99, top=0.97, bottom=0.05)

    ty = {t.name: (n - 1 - i) * gap for i, t in enumerate(tips)}
    H = (n - 1) * gap

    def yof(c):
        if c.is_terminal():
            return ty.get(c.name, 0)
        ch = c.clades
        return sum(yof(x) for x in ch) / len(ch)

    def draw_clade(clade):
        if clade.is_terminal():
            return
        px = D[clade]
        ys = []
        for ch in clade.clades:
            cy = yof(ch)
            ys.append(cy)
            cx = MAX_X if ch.is_terminal() else D[ch]
            ax.plot([px, cx], [cy, cy],
                    color=BRANCH, lw=BLW, solid_capstyle="round")
            draw_clade(ch)
        if len(ys) >= 2:
            ax.plot([px, px], [min(ys), max(ys)],
                    color=BRANCH, lw=BLW, solid_capstyle="round")

    draw_clade(tree.root)

    # 标签
    label_x = MAX_X + MAX_X * 0.04
    add_bilingual_labels(tips, ty, meta, ax, fig, label_x, MAX_X)
    add_node_labels(tree, D, yof, ax)

    # 右侧分类标注
    add_right_annotations(ty, ax, MAX_X)

    ax.set_xlim(-MAX_X * 0.02, MAX_X + rpad)
    ax.set_ylim(-1.5, H + 1.5)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ("left", "top", "right"):
        ax.spines[sp].set_visible(False)

    add_legend(ax)
    save_and_validate(fig, prefix)


# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
# F3/F4: Proportional（比例分支 + 末端虚线 + 色带）
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

# ── 右侧分类标注（Neoptera 分支体系） ──
# 色带: 昆虫用系统发育分支 (Apterygota→Palaeoptera→Polyneoptera→Eumetabola)
#       非昆虫用门/亚门/纲
# 括号: 高阶元 (Deuterostomia / Spiralia / Ecdysozoa / Arthropoda / Hexapoda / Eumetabola)
#
# 颜色逻辑: 蓝(保留) → 绿(过渡) → 红(丢失)，反映 BHMT 分布梯度

RIGHT_BARS = [
    # ── 非昆虫后生动物 (按门/纲) ──
    ("Porifera",       ["Amphimedon_queenslandica"],                  "#8dd3c7"),
    ("Placozoa",       ["Trichoplax_adhaerens"],                      "#ffffb3"),
    ("Cnidaria",       ["Nematostella_vectensis"],                    "#bebada"),
    ("Chordata",       ["Danio_rerio", "Xenopus_tropicalis",
                        "Gallus_gallus", "Homo_sapiens"],             "#fb8072"),
    ("Annelida",       ["Capitella_teleta"],                          "#80b1d3"),
    ("Mollusca",       ["Lottia_gigantea"],                           "#fdb462"),
    ("Nematoda",       ["Caenorhabditis_elegans"],                    "#b3de69"),
    # ── 节肢动物非六足 (按亚门/纲) ──
    ("Chelicerata",    ["Ixodes_scapularis"],                         "#ccebc5"),
    ("Myriapoda",      ["Strigamia_maritima"],                        "#d9d9d9"),
    ("Crustacea",      ["Daphnia_pulex"],                             "#bc80bd"),
    # ── 昆虫纲 Neoptera 分支体系 ──
    ("Apterygota",     ["Machilis_hrabei", "Lepisma_saccharinum"],    "#4393c3"),
    ("Palaeoptera",    ["Ischnura_elegans", "Cloeon_dipterum"],       "#91bfdb"),
    ("Polyneoptera",   ["Brachyptera_putata", "Locusta_migratoria",
                        "Embia_tyrrhenica", "Timema_cristinae",
                        "Periplaneta_americana", "Tenodera_sinensis",
                        "Labia_minor"],                                "#5aae61"),
    ("Paraneoptera",   ["Acyrthosiphon_pisum", "Frankliniella_fusca",
                        "Liposcelis_bostrychophila"],                  "#f4a582"),
    ("Holometabola",   ["Apis_mellifera",
                        "Tribolium_castaneum", "Stylops_aterrimus",
                        "Xanthostigma_xanthostigma", "Sialis_lutaria",
                        "Chrysoperla_carnea",
                        "Bombyx_mori", "Agapetus_fuscipes",
                        "Panorpa_liui", "Ctenocephalides_felis",
                        "Drosophila_melanogaster"],                    "#d6604d"),
]

RIGHT_BRACKETS = [
    ("Deuterostomia",  ["Homo_sapiens", "Danio_rerio",
                        "Xenopus_tropicalis", "Gallus_gallus"],       "#d62728"),
    ("Spiralia",       ["Capitella_teleta", "Lottia_gigantea"],       "#1f78b4"),
    ("Ecdysozoa",      ["Caenorhabditis_elegans", "Ixodes_scapularis",
                        "Strigamia_maritima", "Daphnia_pulex",
                        "Machilis_hrabei", "Lepisma_saccharinum",
                        "Ischnura_elegans", "Cloeon_dipterum",
                        "Brachyptera_putata", "Locusta_migratoria",
                        "Embia_tyrrhenica", "Timema_cristinae",
                        "Periplaneta_americana", "Tenodera_sinensis",
                        "Labia_minor",
                        "Acyrthosiphon_pisum", "Frankliniella_fusca",
                        "Liposcelis_bostrychophila",
                        "Apis_mellifera",
                        "Tribolium_castaneum", "Stylops_aterrimus",
                        "Xanthostigma_xanthostigma", "Sialis_lutaria",
                        "Chrysoperla_carnea",
                        "Bombyx_mori", "Agapetus_fuscipes",
                        "Panorpa_liui", "Ctenocephalides_felis",
                        "Drosophila_melanogaster"],                    "#2ca02c"),
    ("Arthropoda",     ["Ixodes_scapularis", "Strigamia_maritima",
                        "Daphnia_pulex", "Machilis_hrabei",
                        "Lepisma_saccharinum",
                        "Ischnura_elegans", "Cloeon_dipterum",
                        "Brachyptera_putata", "Locusta_migratoria",
                        "Embia_tyrrhenica", "Timema_cristinae",
                        "Periplaneta_americana", "Tenodera_sinensis",
                        "Labia_minor",
                        "Acyrthosiphon_pisum", "Frankliniella_fusca",
                        "Liposcelis_bostrychophila",
                        "Apis_mellifera",
                        "Tribolium_castaneum", "Stylops_aterrimus",
                        "Xanthostigma_xanthostigma", "Sialis_lutaria",
                        "Chrysoperla_carnea",
                        "Bombyx_mori", "Agapetus_fuscipes",
                        "Panorpa_liui", "Ctenocephalides_felis",
                        "Drosophila_melanogaster"],                    "#ff7f0e"),
    ("Hexapoda",       ["Machilis_hrabei", "Lepisma_saccharinum",
                        "Ischnura_elegans", "Cloeon_dipterum",
                        "Brachyptera_putata", "Locusta_migratoria",
                        "Embia_tyrrhenica", "Timema_cristinae",
                        "Periplaneta_americana", "Tenodera_sinensis",
                        "Labia_minor",
                        "Acyrthosiphon_pisum", "Frankliniella_fusca",
                        "Liposcelis_bostrychophila",
                        "Apis_mellifera",
                        "Tribolium_castaneum", "Stylops_aterrimus",
                        "Xanthostigma_xanthostigma", "Sialis_lutaria",
                        "Chrysoperla_carnea",
                        "Bombyx_mori", "Agapetus_fuscipes",
                        "Panorpa_liui", "Ctenocephalides_felis",
                        "Drosophila_melanogaster"],                    "#e41a1c"),
    ("Eumetabola",     ["Acyrthosiphon_pisum", "Frankliniella_fusca",
                        "Liposcelis_bostrychophila",
                        "Apis_mellifera",
                        "Tribolium_castaneum", "Stylops_aterrimus",
                        "Xanthostigma_xanthostigma", "Sialis_lutaria",
                        "Chrysoperla_carnea",
                        "Bombyx_mori", "Agapetus_fuscipes",
                        "Panorpa_liui", "Ctenocephalides_felis",
                        "Drosophila_melanogaster"],                    "#4daf4a"),
]


def add_right_annotations(ty, ax, RA):
    """右侧分类标注：色带（分支/门级）+ 括号（高阶元）"""
    bar_x0 = RA + RA * 0.34
    bar_w = RA * 0.018

    for label, species, color in RIGHT_BARS:
        ys = [ty[s] for s in species if s in ty]
        if not ys:
            continue
        ymin, ymax = min(ys) - 0.3, max(ys) + 0.3
        rect = Rectangle((bar_x0, ymin), bar_w, ymax - ymin,
                          facecolor=color, edgecolor="none", alpha=0.65,
                          zorder=0)
        ax.add_patch(rect)
        mid_y = (ymin + ymax) / 2
        ax.text(bar_x0 + bar_w + RA * 0.003, mid_y, label,
                fontsize=5, va="center", ha="left", color="#444",
                fontweight="bold")

    bkt_x0 = bar_x0 + bar_w + RA * 0.14
    bkt_cap = RA * 0.008

    for label, species, color in RIGHT_BRACKETS:
        ys = [ty[s] for s in species if s in ty]
        if not ys:
            continue
        ymin, ymax = min(ys) - 0.3, max(ys) + 0.3
        ax.plot([bkt_x0, bkt_x0], [ymin, ymax],
                color=color, lw=1.2, solid_capstyle="butt")
        ax.plot([bkt_x0 - bkt_cap, bkt_x0], [ymin, ymin],
                color=color, lw=1.2, solid_capstyle="butt")
        ax.plot([bkt_x0 - bkt_cap, bkt_x0], [ymax, ymax],
                color=color, lw=1.2, solid_capstyle="butt")
        mid_y = (ymin + ymax) / 2
        ax.text(bkt_x0 + bkt_cap, mid_y, label,
                fontsize=5.5, va="center", ha="left", color=color,
                fontweight="bold", fontstyle="italic")


def draw_proportional(tree, meta, prefix):
    tips = tree.get_terminals()
    n = len(tips)
    D = calc_depths(tree)
    RA = max(D.values())

    gap = 1.0
    rpad = RA * 0.72  # 加宽右侧放分类标注
    fig_w = 16
    fig_h = max(7, n * 0.30)

    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    fig.subplots_adjust(left=0.03, right=0.99, top=0.97, bottom=0.05)

    ty = {t.name: (n - 1 - i) * gap for i, t in enumerate(tips)}
    H = (n - 1) * gap

    def yof(c):
        if c.is_terminal():
            return ty.get(c.name, 0)
        ch = c.clades
        return sum(yof(x) for x in ch) / len(ch)

    def draw_clade(clade):
        if clade.is_terminal():
            return
        px = D[clade]
        ys = []
        for ch in clade.clades:
            cx, cy = D[ch], yof(ch)
            ys.append(cy)
            is_tip_branch = ch.is_terminal()
            kw = dict(color=BRANCH, lw=BLW, solid_capstyle="round")
            if is_tip_branch:
                kw["linestyle"] = "--"
                kw["dashes"] = (4, 2)
            ax.plot([px, cx], [cy, cy], **kw)
            draw_clade(ch)
        if len(ys) >= 2:
            ax.plot([px, px], [min(ys), max(ys)],
                    color=BRANCH, lw=BLW, solid_capstyle="round")

    draw_clade(tree.root)

    # 标签
    label_x = RA + RA * 0.04
    add_bilingual_labels(tips, ty, meta, ax, fig, label_x, RA)
    add_node_labels(tree, D, yof, ax)

    # 右侧分类标注（共享函数）
    add_right_annotations(ty, ax, RA)

    ax.set_xlim(-RA * 0.01, RA + rpad)
    ax.set_ylim(-1.5, H + 1.5)
    ax.set_xticks([])
    ax.set_xlabel("")
    ax.set_yticks([])
    for sp in ("left", "top", "right"):
        ax.spines[sp].set_visible(False)

    add_legend(ax)
    save_and_validate(fig, prefix)


# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
# 主程序
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

def main():
    meta = json.loads(META.read_text())

    # 统计精简树物种
    tips_s = collect_tips(TREE_PROP)
    print(f"Simplified tree: {len(tips_s)} species (38 expected)")
    status = {}
    for t in tips_s:
        s = t["bhmt"]
        status[s] = status.get(s, 0) + 1
    print(f"BHMT status: {status}")

    # ── 生成 Newick ──
    nwk_clad = DATA / "simplified_cladogram.nwk"
    nwk_prop = DATA / "simplified_proportional.nwk"
    nwk_clad.write_text(clad_to_newick(TREE_PROP) + ";")
    nwk_prop.write_text(prop_to_newick(TREE_PROP) + ";")
    print(f"Cladogram Newick: {nwk_clad}")
    print(f"Proportional Newick: {nwk_prop}")

    tree_clad = Phylo.read(str(nwk_clad), "newick")
    tree_prop = Phylo.read(str(nwk_prop), "newick")
    print(f"Cladogram: {len(tree_clad.get_terminals())} tips")
    print(f"Proportional: {len(tree_prop.get_terminals())} tips")

    # ── F1: Cladogram 全树 ──
    print("\n" + "=" * 50)
    print("F1: Simplified cladogram (38 species)")
    print("=" * 50)
    draw_cladogram(tree_clad, meta, "F1_bhmt_simplified_cladogram")

    # ── F2: Cladogram 节肢动物子树 ──
    print("\n" + "=" * 50)
    print("F2: Simplified cladogram - Arthropoda subtree")
    print("=" * 50)
    arthro_c = next(
        (c for c in tree_clad.find_clades() if c.name == "Arthropoda"), None
    )
    if arthro_c:
        TreeCls = tree_clad.__class__
        at_c = TreeCls(root=arthro_c)
        print(f"  Arthropoda tips: {len(at_c.get_terminals())}")
        draw_cladogram(at_c, meta, "F2_bhmt_simplified_arthropoda_cladogram")
    else:
        print("  Arthropoda node not found")

    # ── F3: Proportional 全树 ──
    print("\n" + "=" * 50)
    print("F3: Simplified proportional (38 species)")
    print("=" * 50)
    draw_proportional(tree_prop, meta, "F3_bhmt_simplified_proportional")

    # ── F4: Proportional 节肢动物子树 ──
    print("\n" + "=" * 50)
    print("F4: Simplified proportional - Arthropoda subtree")
    print("=" * 50)
    arthro_p = next(
        (c for c in tree_prop.find_clades() if c.name == "Arthropoda"), None
    )
    if arthro_p:
        TreeCls = tree_prop.__class__
        at_p = TreeCls(root=arthro_p)
        print(f"  Arthropoda tips: {len(at_p.get_terminals())}")
        draw_proportional(at_p, meta, "F4_bhmt_simplified_arthropoda_proportional")
    else:
        print("  Arthropoda node not found")


if __name__ == "__main__":
    main()
