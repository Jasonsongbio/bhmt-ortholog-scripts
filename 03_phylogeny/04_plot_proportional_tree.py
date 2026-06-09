#!/usr/bin/env python3
"""
04_plot_proportional_tree.py

45 物种比例分支树（无时间轴），另存为 E3/E4。
  - 分支长度基于文献分歧时间（仅用于视觉比例）
  - 不画时间轴/刻度
  - BHMT 圆点标注
  - 物种标签: 拉丁名（斜体）+ 中文名（正体）
  - 100% 矢量 PDF

分歧时间来源:
  - Metazoa 深层节点: Erwin et al. 2011; dos Reis et al. 2015
  - 昆虫: Misof et al. 2014, Science
  - 泛节肢动物: Edgecombe & Giribet 2015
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

NWK_OUT = DATA / "species_proportional_tree.nwk"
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


# ────────────────────────────────────────────────
# 树定义（含分歧时间，仅用于视觉比例）
# ────────────────────────────────────────────────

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


TREE = node("Metazoa", 800, [
    # ── Porifera ──
    tip("Amphimedon_queenslandica", "Present", "", "Demospongiae", "Porifera"),
    # ── Eumetazoa ──
    node("Eumetazoa", 740, [
        # Placozoa
        tip("Trichoplax_adhaerens", "Present", "", "", "Placozoa"),
        # ParaHoxozoa
        node("ParaHoxozoa", 700, [
            # Cnidaria
            tip("Nematostella_vectensis", "Present", "", "Anthozoa", "Cnidaria"),
            # Bilateria
            node("Bilateria", 680, [
                # ── Deuterostomia ──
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
                # ── Protostomia ──
                node("Protostomia", 630, [
                    # Spiralia
                    node("Spiralia", 600, [
                        tip("Capitella_teleta", "Present", "", "Polychaeta", "Annelida"),
                        tip("Lottia_gigantea", "Present", "", "Gastropoda", "Mollusca"),
                    ]),
                    # Ecdysozoa
                    node("Ecdysozoa", 600, [
                        tip("Caenorhabditis_elegans", "Absent", "", "Chromadorea", "Nematoda"),
                        # ── Arthropoda ──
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
                                                    node("Zygoptera", 250, [
                                                        tip("Ischnura_elegans", "Present", "Odonata", "Insecta", "Arthropoda"),
                                                        tip("Pantala_flavescens", "Present", "Odonata", "Insecta", "Arthropoda"),
                                                    ]),
                                                    tip("Cordulegaster_boltonii", "Present", "Odonata", "Insecta", "Arthropoda"),
                                                ]),
                                                tip("Cloeon_dipterum", "Absent", "Ephemeroptera", "Insecta", "Arthropoda"),
                                            ]),
                                            node("Neoptera", 390, [
                                                node("Polyneoptera", 350, [
                                                    node("Plecoptera", 300, [
                                                        tip("Brachyptera_putata", "Present", "Plecoptera", "Insecta", "Arthropoda"),
                                                        tip("Pteronarcys_californica", "Present", "Plecoptera", "Insecta", "Arthropoda"),
                                                    ]),
                                                    node("Orthoptera", 280, [
                                                        node("Ensifera", 220, [
                                                            tip("Acheta_domesticus", "Present", "Orthoptera", "Insecta", "Arthropoda"),
                                                            tip("Gryllus_assimilis", "Present", "Orthoptera", "Insecta", "Arthropoda"),
                                                            tip("Teleogryllus_oceanicus", "Present", "Orthoptera", "Insecta", "Arthropoda"),
                                                        ]),
                                                        node("Caelifera", 220, [
                                                            node("Acrididae", 150, [
                                                                tip("Locusta_migratoria", "Present", "Orthoptera", "Insecta", "Arthropoda"),
                                                                tip("Schistocerca_gregaria", "Present", "Orthoptera", "Insecta", "Arthropoda"),
                                                            ]),
                                                            tip("Schizodactylus_jimo", "Present", "Orthoptera", "Insecta", "Arthropoda"),
                                                        ]),
                                                    ]),
                                                    tip("Embia_tyrrhenica", "Present", "Embioptera", "Insecta", "Arthropoda"),
                                                    node("Phasmatodea", 280, [
                                                        tip("Timema_cristinae", "Present", "Phasmatodea", "Insecta", "Arthropoda"),
                                                        tip("Bacillus_rossius", "Absent", "Phasmatodea", "Insecta", "Arthropoda"),
                                                    ]),
                                                    node("Dictyoptera", 300, [
                                                        node("Blattodea_sensu_stricto", 250, [
                                                            tip("Periplaneta_americana", "Absent", "Blattodea", "Insecta", "Arthropoda"),
                                                        ]),
                                                        node("Isoptera", 200, [
                                                            tip("Mastotermes_darwiniensis", "Absent", "Blattodea", "Insecta", "Arthropoda"),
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
                                                            tip("Nasonia_vitripennis", "Absent", "Hymenoptera", "Insecta", "Arthropoda"),
                                                        ]),
                                                        node("Aparaglossata", 305, [
                                                            node("Coleoptera", 280, [
                                                                tip("Tribolium_castaneum", "Absent", "Coleoptera", "Insecta", "Arthropoda"),
                                                            ]),
                                                            node("Neuropteroidea", 290, [
                                                                node("Amphiesmenoptera", 250, [
                                                                    node("Lepidoptera", 200, [
                                                                        tip("Plutella_xylostella", "Absent", "Lepidoptera", "Insecta", "Arthropoda"),
                                                                        node("Bombycoidea", 120, [
                                                                            tip("Bombyx_mori", "Absent", "Lepidoptera", "Insecta", "Arthropoda"),
                                                                            tip("Manduca_sexta", "Absent", "Lepidoptera", "Insecta", "Arthropoda"),
                                                                        ]),
                                                                        tip("Helicoverpa_armigera", "Absent", "Lepidoptera", "Insecta", "Arthropoda"),
                                                                    ]),
                                                                    node("Trichoptera", 200, [
                                                                        tip("Agapetus_fuscipes", "Absent", "Trichoptera", "Insecta", "Arthropoda"),
                                                                    ]),
                                                                ]),
                                                                node("Antliophora", 260, [
                                                                    node("Diptera", 220, [
                                                                        tip("Drosophila_melanogaster", "Absent", "Diptera", "Insecta", "Arthropoda"),
                                                                        tip("Aedes_aegypti", "Absent", "Diptera", "Insecta", "Arthropoda"),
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


# ── Newick 生成（比例分支长度） ──
def tree_to_newick(n):
    if "children" not in n:
        return n["name"]
    parts = []
    for c in n["children"]:
        bl = n["age"] - c["age"]
        if bl <= 0:
            bl = 0.01
        parts.append(tree_to_newick(c) + f":{bl:.1f}")
    inner = ",".join(parts)
    label = n.get("name", "")
    return f"({inner}){label}"


def collect_tips(n):
    if "children" not in n:
        return [n]
    result = []
    for c in n["children"]:
        result.extend(collect_tips(c))
    return result


# ────────────────────────────────────────────────
# 绘图
# ────────────────────────────────────────────────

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


# ── 类群色带定义（内层：目/纲级） ──
# (label, [species], color)
INNER_BARS = [
    ("Porifera",       ["Amphimedon_queenslandica"],                           "#8dd3c7"),
    ("Placozoa",       ["Trichoplax_adhaerens"],                               "#ffffb3"),
    ("Cnidaria",       ["Nematostella_vectensis"],                             "#bebada"),
    ("Chordata",       ["Danio_rerio", "Xenopus_tropicalis",
                        "Gallus_gallus", "Homo_sapiens"],                     "#fb8072"),
    ("Annelida",       ["Capitella_teleta"],                                   "#80b1d3"),
    ("Mollusca",       ["Lottia_gigantea"],                                    "#fdb462"),
    ("Nematoda",       ["Caenorhabditis_elegans"],                             "#b3de69"),
    ("Chelicerata",    ["Ixodes_scapularis"],                                  "#fccde5"),
    ("Myriapoda",      ["Strigamia_maritima"],                                 "#d9d9d9"),
    ("Crustacea",      ["Daphnia_pulex"],                                      "#bc80bd"),
    ("Archaeognatha",  ["Machilis_hrabei"],                                    "#ccebc5"),
    ("Zygentoma",      ["Lepisma_saccharinum"],                                "#ffed6f"),
    ("Palaeoptera",    ["Ischnura_elegans", "Pantala_flavescens",
                        "Cordulegaster_boltonii", "Cloeon_dipterum"],          "#a6cee3"),
    ("Polyneoptera",   ["Brachyptera_putata", "Pteronarcys_californica",
                        "Acheta_domesticus", "Gryllus_assimilis",
                        "Teleogryllus_oceanicus", "Locusta_migratoria",
                        "Schistocerca_gregaria", "Schizodactylus_jimo",
                        "Embia_tyrrhenica",
                        "Timema_cristinae", "Bacillus_rossius",
                        "Periplaneta_americana", "Mastotermes_darwiniensis",
                        "Tenodera_sinensis", "Labia_minor"],                   "#33a02c"),
    ("Paraneoptera",   ["Acyrthosiphon_pisum", "Frankliniella_fusca",
                        "Liposcelis_bostrychophila"],                          "#e31a1c"),
    ("Holometabola",   ["Apis_mellifera", "Nasonia_vitripennis",
                        "Tribolium_castaneum",
                        "Plutella_xylostella", "Bombyx_mori",
                        "Manduca_sexta", "Helicoverpa_armigera",
                        "Agapetus_fuscipes", "Drosophila_melanogaster",
                        "Aedes_aegypti"],                                       "#6a3d9a"),
]

# ── 高阶元括号（外层） ──
# (label, [species], color)
OUTER_BRACKETS = [
    ("Deuterostomia",  ["Homo_sapiens", "Danio_rerio"],                        "#d62728"),
    ("Spiralia",       ["Capitella_teleta", "Lottia_gigantea"],                "#1f78b4"),
    ("Ecdysozoa",      ["Caenorhabditis_elegans", "Ixodes_scapularis",
                        "Strigamia_maritima", "Daphnia_pulex",
                        "Machilis_hrabei", "Lepisma_saccharinum",
                        "Ischnura_elegans", "Pantala_flavescens",
                        "Cordulegaster_boltonii", "Cloeon_dipterum",
                        "Brachyptera_putata", "Pteronarcys_californica",
                        "Acheta_domesticus", "Gryllus_assimilis",
                        "Teleogryllus_oceanicus", "Locusta_migratoria",
                        "Schistocerca_gregaria", "Schizodactylus_jimo",
                        "Embia_tyrrhenica",
                        "Timema_cristinae", "Bacillus_rossius",
                        "Periplaneta_americana", "Mastotermes_darwiniensis",
                        "Tenodera_sinensis", "Labia_minor",
                        "Acyrthosiphon_pisum", "Frankliniella_fusca",
                        "Liposcelis_bostrychophila",
                        "Apis_mellifera", "Nasonia_vitripennis",
                        "Tribolium_castaneum",
                        "Plutella_xylostella", "Bombyx_mori",
                        "Manduca_sexta", "Helicoverpa_armigera",
                        "Agapetus_fuscipes", "Drosophila_melanogaster",
                        "Aedes_aegypti"],                                        "#2ca02c"),
    ("Arthropoda",     ["Ixodes_scapularis", "Strigamia_maritima",
                        "Daphnia_pulex", "Machilis_hrabei",
                        "Lepisma_saccharinum",
                        "Ischnura_elegans", "Pantala_flavescens",
                        "Cordulegaster_boltonii", "Cloeon_dipterum",
                        "Brachyptera_putata", "Pteronarcys_californica",
                        "Acheta_domesticus", "Gryllus_assimilis",
                        "Teleogryllus_oceanicus", "Locusta_migratoria",
                        "Schistocerca_gregaria", "Schizodactylus_jimo",
                        "Embia_tyrrhenica",
                        "Timema_cristinae", "Bacillus_rossius",
                        "Periplaneta_americana", "Mastotermes_darwiniensis",
                        "Tenodera_sinensis", "Labia_minor",
                        "Acyrthosiphon_pisum", "Frankliniella_fusca",
                        "Liposcelis_bostrychophila",
                        "Apis_mellifera", "Nasonia_vitripennis",
                        "Tribolium_castaneum",
                        "Plutella_xylostella", "Bombyx_mori",
                        "Manduca_sexta", "Helicoverpa_armigera",
                        "Agapetus_fuscipes", "Drosophila_melanogaster",
                        "Aedes_aegypti"],                                        "#ff7f0e"),
    ("Pancrustacea",   ["Daphnia_pulex", "Machilis_hrabei",
                        "Lepisma_saccharinum",
                        "Ischnura_elegans", "Pantala_flavescens",
                        "Cordulegaster_boltonii", "Cloeon_dipterum",
                        "Brachyptera_putata", "Pteronarcys_californica",
                        "Acheta_domesticus", "Gryllus_assimilis",
                        "Teleogryllus_oceanicus", "Locusta_migratoria",
                        "Schistocerca_gregaria", "Schizodactylus_jimo",
                        "Embia_tyrrhenica",
                        "Timema_cristinae", "Bacillus_rossius",
                        "Periplaneta_americana", "Mastotermes_darwiniensis",
                        "Tenodera_sinensis", "Labia_minor",
                        "Acyrthosiphon_pisum", "Frankliniella_fusca",
                        "Liposcelis_bostrychophila",
                        "Apis_mellifera", "Nasonia_vitripennis",
                        "Tribolium_castaneum",
                        "Plutella_xylostella", "Bombyx_mori",
                        "Manduca_sexta", "Helicoverpa_armigera",
                        "Agapetus_fuscipes", "Drosophila_melanogaster",
                        "Aedes_aegypti"],                                        "#984ea3"),
    ("Hexapoda",       ["Machilis_hrabei", "Lepisma_saccharinum",
                        "Ischnura_elegans", "Pantala_flavescens",
                        "Cordulegaster_boltonii", "Cloeon_dipterum",
                        "Brachyptera_putata", "Pteronarcys_californica",
                        "Acheta_domesticus", "Gryllus_assimilis",
                        "Teleogryllus_oceanicus", "Locusta_migratoria",
                        "Schistocerca_gregaria", "Schizodactylus_jimo",
                        "Embia_tyrrhenica",
                        "Timema_cristinae", "Bacillus_rossius",
                        "Periplaneta_americana", "Mastotermes_darwiniensis",
                        "Tenodera_sinensis", "Labia_minor",
                        "Acyrthosiphon_pisum", "Frankliniella_fusca",
                        "Liposcelis_bostrychophila",
                        "Apis_mellifera", "Nasonia_vitripennis",
                        "Tribolium_castaneum",
                        "Plutella_xylostella", "Bombyx_mori",
                        "Manduca_sexta", "Helicoverpa_armigera",
                        "Agapetus_fuscipes", "Drosophila_melanogaster",
                        "Aedes_aegypti"],                                        "#e41a1c"),
    ("Neoptera",       ["Brachyptera_putata", "Pteronarcys_californica",
                        "Acheta_domesticus", "Gryllus_assimilis",
                        "Teleogryllus_oceanicus", "Locusta_migratoria",
                        "Schistocerca_gregaria", "Schizodactylus_jimo",
                        "Embia_tyrrhenica",
                        "Timema_cristinae", "Bacillus_rossius",
                        "Periplaneta_americana", "Mastotermes_darwiniensis",
                        "Tenodera_sinensis", "Labia_minor",
                        "Acyrthosiphon_pisum", "Frankliniella_fusca",
                        "Liposcelis_bostrychophila",
                        "Apis_mellifera", "Nasonia_vitripennis",
                        "Tribolium_castaneum",
                        "Plutella_xylostella", "Bombyx_mori",
                        "Manduca_sexta", "Helicoverpa_armigera",
                        "Agapetus_fuscipes", "Drosophila_melanogaster",
                        "Aedes_aegypti"],                                        "#377eb8"),
    ("Eumetabola",     ["Acyrthosiphon_pisum", "Frankliniella_fusca",
                        "Liposcelis_bostrychophila",
                        "Apis_mellifera", "Nasonia_vitripennis",
                        "Tribolium_castaneum",
                        "Plutella_xylostella", "Bombyx_mori",
                        "Manduca_sexta", "Helicoverpa_armigera",
                        "Agapetus_fuscipes", "Drosophila_melanogaster",
                        "Aedes_aegypti"],                                        "#4daf4a"),
]


def draw_proportional_tree(tree, meta, prefix, highlight="Locusta_migratoria"):
    """
    比例分支树，无时间轴。
    x = 累积分支长度（根在左，末端在右），但刻度不显示。
    右侧标注类群色带（内层）+ 高阶元括号（外层）。
    """
    from matplotlib.patches import Rectangle, FancyBboxPatch

    tips = tree.get_terminals()
    n = len(tips)
    D = calc_depths(tree)
    RA = max(D.values())

    # ── 布局参数 ──
    gap = 1.0
    rpad = RA * 0.55  # 加宽右侧留白（放类群标注）
    fig_w = 16
    fig_h = max(7, n * 0.26)

    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    fig.subplots_adjust(left=0.03, right=0.99, top=0.97, bottom=0.05)

    # ── y 坐标 (早分化在上) ──
    ty = {t.name: (n - 1 - i) * gap for i, t in enumerate(tips)}
    H = (n - 1) * gap

    def yof(c):
        if c.is_terminal():
            return ty.get(c.name, 0)
        ch = c.clades
        return sum(yof(x) for x in ch) / len(ch)

    # ── 递归绘制分支 ──
    # 内部分支（节点→节点）：实线；末端分支（节点→叶尖）：虚线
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

    # ── 末端标注: BHMT 圆点 + 拉丁名（斜体）+ 中文名（正体） ──
    dot_x = RA + RA * 0.012
    nm_x = dot_x + RA * 0.025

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
        txt_lat = ax.text(nm_x, yi, nm, fontsize=6.5,
                          va="center", ha="left", style="italic",
                          fontweight=nm_weight, color=nm_color)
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
                nm_x + lat_w + RA * 0.008, yi, cn,
                fontproperties=cn_prop_s,
                va="center", ha="left",
                color=nm_color,
            )

    # ── 内层色带（目/纲级，紧贴物种名右侧） ──
    bar_x0 = RA + RA * 0.32
    bar_w = RA * 0.018

    for label, species, color in INNER_BARS:
        ys = [ty[s] for s in species if s in ty]
        if not ys:
            continue
        ymin, ymax = min(ys) - 0.3, max(ys) + 0.3
        rect = Rectangle((bar_x0, ymin), bar_w, ymax - ymin,
                          facecolor=color, edgecolor="none", alpha=0.65,
                          zorder=0)
        ax.add_patch(rect)
        # 标签（竖排或横排取决于色带高度）
        mid_y = (ymin + ymax) / 2
        ax.text(bar_x0 + bar_w + RA * 0.003, mid_y, label,
                fontsize=5, va="center", ha="left", color="#444",
                fontweight="bold")

    # ── 外层括号（高阶元，更右侧） ──
    bkt_x0 = bar_x0 + bar_w + RA * 0.14
    bkt_w = RA * 0.006  # 括号线宽
    bkt_cap = RA * 0.008  # 横帽长度

    for label, species, color in OUTER_BRACKETS:
        ys = [ty[s] for s in species if s in ty]
        if not ys:
            continue
        ymin, ymax = min(ys) - 0.3, max(ys) + 0.3
        # 竖线
        ax.plot([bkt_x0, bkt_x0], [ymin, ymax],
                color=color, lw=1.2, solid_capstyle="butt")
        # 上下横帽
        ax.plot([bkt_x0 - bkt_cap, bkt_x0], [ymin, ymin],
                color=color, lw=1.2, solid_capstyle="butt")
        ax.plot([bkt_x0 - bkt_cap, bkt_x0], [ymax, ymax],
                color=color, lw=1.2, solid_capstyle="butt")
        # 标签
        mid_y = (ymin + ymax) / 2
        ax.text(bkt_x0 + bkt_cap, mid_y, label,
                fontsize=5.5, va="center", ha="left", color=color,
                fontweight="bold", fontstyle="italic")

    # ── 坐标范围 ──
    ax.set_xlim(-RA * 0.01, RA + rpad)
    ax.set_ylim(-1.5, H + 1.5)

    # 无时间轴刻度
    ax.set_xticks([])
    ax.set_xlabel("")

    # ── 节点标签（仅保留核心节点） ──
    label_set = {
        "Bilateria",
        "Deuterostomia", "Protostomia",
        "Arthropoda", "Pancrustacea",
        "Hexapoda", "Pterygota",
        "Neoptera",
        "Polyneoptera", "Eumetabola", "Holometabola",
        "Paraneoptera",
    }
    for c in tree.get_nonterminals():
        if c.name in label_set:
            ax.text(D[c], yof(c) - 0.45, c.name, fontsize=4.8,
                    ha="center", va="top", color="#777",
                    style="italic", alpha=0.9)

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
    ax.legend(handles=handles, loc="lower right",
              fontsize=6, title="BHMT", title_fontsize=6.5,
              frameon=False)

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
    # 生成 Newick
    nwk = tree_to_newick(TREE) + ";"
    NWK_OUT.write_text(nwk)
    print(f"Proportional Newick: {NWK_OUT}")

    tips = collect_tips(TREE)
    print(f"Total species: {len(tips)}")

    # 读取元数据
    meta = json.loads(META.read_text())
    tree = Phylo.read(str(NWK_OUT), "newick")
    print(f"Newick: {len(tree.get_terminals())} tips, {len(tree.get_nonterminals())} internal")

    # ── E3: 完整 45 物种树 ──
    print("\n" + "=" * 50)
    print("E3: Full 45-species proportional tree (no time axis)")
    print("=" * 50)
    draw_proportional_tree(tree, meta, "E3_bhmt_proportional_tree")

    # ── E4: 节肢动物子树 ──
    print("\n" + "=" * 50)
    print("E4: Arthropoda subtree")
    print("=" * 50)
    arthro = next(
        (c for c in tree.find_clades() if c.name == "Arthropoda"), None
    )
    if arthro:
        TreeCls = tree.__class__
        at = TreeCls(root=arthro)
        print(f"  Arthropoda tips: {len(at.get_terminals())}")
        draw_proportional_tree(at, meta, "E4_bhmt_arthropoda_proportional")
    else:
        print("  Arthropoda node not found")


if __name__ == "__main__":
    main()
