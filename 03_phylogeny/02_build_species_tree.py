#!/usr/bin/env python3
"""
02_build_species_tree.py

构建 45 物种拓扑树（Newick），不使用时间校准。
所有分支长度 = 1.0，绘图时末端对齐为 cladogram。

物种变更（v2）:
  - 移除: Tetrix_japonica, Papilio_machaon, Spodoptera_exigua
  - 新增: Plutella_xylostella, Manduca_sexta, Helicoverpa_armigera

拓扑来源:
  - Misof et al. 2014, Science (昆虫系统发育)
  - Edgecombe & Giribet 2015 (泛节肢动物)
  - Zhang et al. 2019, MBE (后生动物深层节点)
  - Ryan et al. 2013; Schierwater et al. 2009 (基底后生动物)
"""

import json
from pathlib import Path

OUT_DIR = Path(
    "/home/ug1708/workspace/mothgenome/project_bhmt/transcriptome/results/phylogeny"
)
OUT_DIR.mkdir(parents=True, exist_ok=True)


# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
# 拓扑结构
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
#             │   ├── Homo_sapiens
#             │   └── Danio_rerio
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
#                                         │   │   ├── Zygoptera
#                                         │   │   │   ├── Ischnura_elegans
#                                         │   │   │   └── Pantala_flavescens
#                                         │   │   └── Cordulegaster_boltonii
#                                         │   └── Cloeon_dipterum (Ephemeroptera)
#                                         └── Neoptera
#                                             ├── Polyneoptera
#                                             │   ├── Plecoptera
#                                             │   │   ├── Brachyptera_putata
#                                             │   │   └── Pteronarcys_californica
#                                             │   ├── Orthoptera
#                                             │   │   ├── Ensifera
#                                             │   │   │   ├── Acheta_domesticus
#                                             │   │   │   ├── Gryllus_assimilis
#                                             │   │   │   └── Teleogryllus_oceanicus
#                                             │   │   └── Caelifera
#                                             │   │       ├── Acrididae
#                                             │   │       │   ├── Locusta_migratoria
#                                             │   │       │   └── Schistocerca_gregaria
#                                             │   │       └── Schizodactylus_jimo
#                                             │   ├── Embia_tyrrhenica (Embioptera)
#                                             │   ├── Phasmatodea
#                                             │   │   ├── Timema_cristinae
#                                             │   │   └── Bacillus_rossius
#                                             │   ├── Dictyoptera
#                                             │   │   ├── Blattodea_s.s.
#                                             │   │   │   └── Periplaneta_americana
#                                             │   │   ├── Isoptera
#                                             │   │   │   └── Mastotermes_darwiniensis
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
#                                                     │   ├── Apis_mellifera
#                                                     │   └── Nasonia_vitripennis
#                                                     └── Aparaglossata
#                                                         ├── Coleoptera
#                                                         │   └── Tribolium_castaneum
#                                                         └── Neuropteroidea
#                                                             ├── Amphiesmenoptera
#                                                             │   ├── Lepidoptera
#                                                             │   │   ├── Plutella_xylostella
#                                                             │   │   ├── Bombycoidea
#                                                             │   │   │   ├── Bombyx_mori
#                                                             │   │   │   └── Manduca_sexta
#                                                             │   │   └── Helicoverpa_armigera
#                                                             │   └── Trichoptera
#                                                             │       └── Agapetus_fuscipes
#                                                             └── Antliophora
#                                                                 └── Diptera
#                                                                     ├── Drosophila_melanogaster
#                                                                     └── Aedes_aegypti

# ── 末端节点辅助 ──
def tip(name, bhmt, order, cls, phylum):
    return {
        "name": name,
        "bhmt": bhmt,
        "order": order,
        "class": cls,
        "phylum": phylum,
    }


def node(name, children):
    return {"name": name, "children": children}


# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
# 完整 45 物种树
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

TREE = node("Metazoa", [
    # ── Porifera ──
    tip("Amphimedon_queenslandica", "Present", "", "Demospongiae", "Porifera"),
    # ── Eumetazoa ──
    node("Eumetazoa", [
        # Placozoa
        tip("Trichoplax_adhaerens", "Present", "", "", "Placozoa"),
        # ParaHoxozoa = Cnidaria + Bilateria
        node("ParaHoxozoa", [
            # Cnidaria
            tip("Nematostella_vectensis", "Present", "", "Anthozoa", "Cnidaria"),
            # Bilateria
            node("Bilateria", [
                # ── Deuterostomia ──
                node("Deuterostomia", [
                    tip("Danio_rerio", "Present", "", "Actinopterygii", "Chordata"),
                    node("Sarcopterygii", [
                        tip("Xenopus_tropicalis", "Present", "", "Amphibia", "Chordata"),
                        node("Amniota", [
                            tip("Gallus_gallus", "Present", "", "Aves", "Chordata"),
                            tip("Homo_sapiens", "Present", "", "Mammalia", "Chordata"),
                        ]),
                    ]),
                ]),
                # ── Protostomia ──
                node("Protostomia", [
                    # Spiralia
                    node("Spiralia", [
                        tip("Capitella_teleta", "Present", "", "Polychaeta", "Annelida"),
                        tip("Lottia_gigantea", "Present", "", "Gastropoda", "Mollusca"),
                    ]),
                    # Ecdysozoa
                    node("Ecdysozoa", [
                        tip("Caenorhabditis_elegans", "Absent", "", "Chromadorea", "Nematoda"),
                        # ── Arthropoda ──
                        node("Arthropoda", [
                            # Chelicerata
                            tip("Ixodes_scapularis", "Present", "", "Arachnida", "Arthropoda"),
                            # Myriapoda
                            tip("Strigamia_maritima", "Present", "", "Chilopoda", "Arthropoda"),
                            # Pancrustacea
                            node("Pancrustacea", [
                                # Crustacea
                                tip("Daphnia_pulex", "Present", "", "Branchiopoda", "Arthropoda"),
                                # Hexapoda
                                node("Hexapoda", [
                                    # Archaeognatha
                                    tip("Machilis_hrabei", "Present", "Archaeognatha", "Insecta", "Arthropoda"),
                                    # Dicondylia
                                    node("Dicondylia", [
                                        # Zygentoma
                                        tip("Lepisma_saccharinum", "Present", "Zygentoma", "Insecta", "Arthropoda"),
                                        # Pterygota
                                        node("Pterygota", [
                                            # Palaeoptera
                                            node("Palaeoptera", [
                                                # Odonata
                                                node("Odonata", [
                                                    node("Zygoptera", [
                                                        tip("Ischnura_elegans", "Present", "Odonata", "Insecta", "Arthropoda"),
                                                        tip("Pantala_flavescens", "Present", "Odonata", "Insecta", "Arthropoda"),
                                                    ]),
                                                    tip("Cordulegaster_boltonii", "Present", "Odonata", "Insecta", "Arthropoda"),
                                                ]),
                                                # Ephemeroptera
                                                tip("Cloeon_dipterum", "Absent", "Ephemeroptera", "Insecta", "Arthropoda"),
                                            ]),
                                            # Neoptera
                                            node("Neoptera", [
                                                # Polyneoptera
                                                node("Polyneoptera", [
                                                    # Plecoptera
                                                    node("Plecoptera", [
                                                        tip("Brachyptera_putata", "Present", "Plecoptera", "Insecta", "Arthropoda"),
                                                        tip("Pteronarcys_californica", "Present", "Plecoptera", "Insecta", "Arthropoda"),
                                                    ]),
                                                    # Orthoptera
                                                    node("Orthoptera", [
                                                        node("Ensifera", [
                                                            tip("Acheta_domesticus", "Present", "Orthoptera", "Insecta", "Arthropoda"),
                                                            tip("Gryllus_assimilis", "Present", "Orthoptera", "Insecta", "Arthropoda"),
                                                            tip("Teleogryllus_oceanicus", "Present", "Orthoptera", "Insecta", "Arthropoda"),
                                                        ]),
                                                        node("Caelifera", [
                                                            node("Acrididae", [
                                                                tip("Locusta_migratoria", "Present", "Orthoptera", "Insecta", "Arthropoda"),
                                                                tip("Schistocerca_gregaria", "Present", "Orthoptera", "Insecta", "Arthropoda"),
                                                            ]),
                                                            tip("Schizodactylus_jimo", "Present", "Orthoptera", "Insecta", "Arthropoda"),
                                                        ]),
                                                    ]),
                                                    # Embioptera
                                                    tip("Embia_tyrrhenica", "Present", "Embioptera", "Insecta", "Arthropoda"),
                                                    # Phasmatodea
                                                    node("Phasmatodea", [
                                                        tip("Timema_cristinae", "Present", "Phasmatodea", "Insecta", "Arthropoda"),
                                                        tip("Bacillus_rossius", "Absent", "Phasmatodea", "Insecta", "Arthropoda"),
                                                    ]),
                                                    # Dictyoptera
                                                    node("Dictyoptera", [
                                                        node("Blattodea_sensu_stricto", [
                                                            tip("Periplaneta_americana", "Absent", "Blattodea", "Insecta", "Arthropoda"),
                                                        ]),
                                                        node("Isoptera", [
                                                            tip("Mastotermes_darwiniensis", "Absent", "Blattodea", "Insecta", "Arthropoda"),
                                                        ]),
                                                        tip("Tenodera_sinensis", "Absent", "Mantodea", "Insecta", "Arthropoda"),
                                                    ]),
                                                    # Dermaptera
                                                    tip("Labia_minor", "Absent", "Dermaptera", "Insecta", "Arthropoda"),
                                                ]),
                                                # Eumetabola
                                                node("Eumetabola", [
                                                    # Paraneoptera
                                                    node("Paraneoptera", [
                                                        node("Condylognatha", [
                                                            tip("Acyrthosiphon_pisum", "Absent", "Hemiptera", "Insecta", "Arthropoda"),
                                                            tip("Frankliniella_fusca", "Absent", "Thysanoptera", "Insecta", "Arthropoda"),
                                                        ]),
                                                        tip("Liposcelis_bostrychophila", "Absent", "Psocodea", "Insecta", "Arthropoda"),
                                                    ]),
                                                    # Holometabola
                                                    node("Holometabola", [
                                                        node("Hymenoptera", [
                                                            tip("Apis_mellifera", "Absent", "Hymenoptera", "Insecta", "Arthropoda"),
                                                            tip("Nasonia_vitripennis", "Absent", "Hymenoptera", "Insecta", "Arthropoda"),
                                                        ]),
                                                        node("Aparaglossata", [
                                                            node("Coleoptera", [
                                                                tip("Tribolium_castaneum", "Absent", "Coleoptera", "Insecta", "Arthropoda"),
                                                            ]),
                                                            node("Neuropteroidea", [
                                                                node("Amphiesmenoptera", [
                                                                    node("Lepidoptera", [
                                                                        tip("Plutella_xylostella", "Absent", "Lepidoptera", "Insecta", "Arthropoda"),
                                                                        node("Bombycoidea", [
                                                                            tip("Bombyx_mori", "Absent", "Lepidoptera", "Insecta", "Arthropoda"),
                                                                            tip("Manduca_sexta", "Absent", "Lepidoptera", "Insecta", "Arthropoda"),
                                                                        ]),
                                                                        tip("Helicoverpa_armigera", "Absent", "Lepidoptera", "Insecta", "Arthropoda"),
                                                                    ]),
                                                                    node("Trichoptera", [
                                                                        tip("Agapetus_fuscipes", "Absent", "Trichoptera", "Insecta", "Arthropoda"),
                                                                    ]),
                                                                ]),
                                                                node("Antliophora", [
                                                                    node("Diptera", [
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


# ── Newick 生成 ──
def tree_to_newick(n):
    """递归转换为 Newick，所有分支长度 = 1.0"""
    if "children" not in n:
        return n["name"]
    parts = [tree_to_newick(c) + ":1.0" for c in n["children"]]
    inner = ",".join(parts)
    label = n.get("name", "")
    return f"({inner}){label}"


# ── 统计 ──
def collect_tips(n):
    if "children" not in n:
        return [n]
    result = []
    for c in n["children"]:
        result.extend(collect_tips(c))
    return result


def count_depth(n, d=0):
    """返回从根到最深末端的边数"""
    if "children" not in n:
        return d
    return max(count_depth(c, d + 1) for c in n["children"])


def main():
    # 生成 Newick
    nwk = tree_to_newick(TREE) + ";"
    nwk_file = OUT_DIR / "species_topology_tree.nwk"
    nwk_file.write_text(nwk)
    print(f"Newick 树已保存: {nwk_file}")

    # 统计
    tips = collect_tips(TREE)
    max_d = count_depth(TREE)
    print(f"\n总物种数: {len(tips)}")
    print(f"最大深度: {max_d}")

    # BHMT 状态统计
    status_counts = {}
    for t in tips:
        s = t["bhmt"]
        status_counts[s] = status_counts.get(s, 0) + 1
    print(f"BHMT 状态: {status_counts}")

    # 按门统计
    phylum_counts = {}
    for t in tips:
        p = t["phylum"]
        if p not in phylum_counts:
            phylum_counts[p] = {"Present": 0, "Absent": 0, "Fragment": 0}
        phylum_counts[p][t["bhmt"]] += 1
    print("\n按门统计:")
    for p, c in phylum_counts.items():
        print(f"  {p}: {c}")

    # 注意：物种元数据（含 cn_name）由手动维护，此处不再覆盖
    # meta = {t["name"]: t for t in tips}
    # meta_file = OUT_DIR / "species_metadata.json"
    # meta_file.write_text(json.dumps(meta, indent=2))
    # print(f"\n物种元数据已保存: {meta_file}")

    # 验证 Newick 可解析
    from Bio import Phylo
    tree = Phylo.read(str(nwk_file), "newick")
    nt = len(tree.get_terminals())
    ni = len(tree.get_nonterminals())
    print(f"\nNewick 验证: {nt} tips, {ni} internal nodes")


if __name__ == "__main__":
    main()
