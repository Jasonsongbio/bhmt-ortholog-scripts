#!/usr/bin/env python3
"""
query_timetree.py
查询 TimeTree 获取物种间分歧时间，用于构建时间校准物种树。
通过 NCBI taxonomy + TimeTree 公共数据获取。
"""

import json
import urllib.request
import urllib.parse
import time
import csv
import sys
from pathlib import Path

OUT_DIR = Path("/home/ug1708/workspace/mothgenome/project_bhmt/transcriptome/results/phylogeny")
OUT_DIR.mkdir(parents=True, exist_ok=True)

# ── 最终物种列表 ──
# (species_name, common_name, order, class, phylum, bhmt_status)
SPECIES = [
    # 非昆虫外群
    ("Homo sapiens",           "Human",           "",              "Mammalia",       "Chordata",    "Present"),
    ("Danio rerio",            "Zebrafish",       "",              "Actinopterygii", "Chordata",    "Present"),
    ("Daphnia pulex",          "Water flea",      "",              "Branchiopoda",   "Arthropoda",  "Present"),
    ("Ixodes scapularis",      "Deer tick",       "",              "Arachnida",      "Arthropoda",  "Present"),  # 假定，待确认
    ("Strigamia maritima",     "Centipede",       "",              "Chilopoda",      "Arthropoda",  "Present"),  # 假定，待确认
    ("Caenorhabditis elegans", "Nematode",        "",              "Chromadorea",    "Nematoda",    "Absent"),
    # 基干昆虫 — Present
    ("Machilis hrabei",             "Bristletail",     "Archaeognatha", "Insecta",  "Arthropoda",  "Present"),
    ("Lepisma saccharinum",         "Silverfish",      "Zygentoma",     "Insecta",  "Arthropoda",  "Present"),
    # 古翅类
    ("Cordulegaster boltonii",      "Dragonfly",       "Odonata",       "Insecta",  "Arthropoda",  "Present"),
    ("Ischnura elegans",            "Damselfly",       "Odonata",       "Insecta",  "Arthropoda",  "Present"),
    ("Pantala flavescens",          "Wandering glider","Odonata",       "Insecta",  "Arthropoda",  "Present"),
    ("Cloeon dipterum",             "Mayfly",          "Ephemeroptera", "Insecta",  "Arthropoda",  "Absent"),
    # 多新翅类 Present
    ("Brachyptera putata",          "Stonefly",        "Plecoptera",    "Insecta",  "Arthropoda",  "Present"),
    ("Pteronarcys californica",     "Giant stonefly",  "Plecoptera",    "Insecta",  "Arthropoda",  "Present"),
    ("Locusta migratoria",          "Migratory locust", "Orthoptera",  "Insecta",  "Arthropoda",  "Present"),
    ("Schistocerca gregaria",       "Desert locust",   "Orthoptera",    "Insecta",  "Arthropoda",  "Present"),
    ("Acheta domesticus",           "House cricket",   "Orthoptera",    "Insecta",  "Arthropoda",  "Present"),
    ("Gryllus assimilis",           "Field cricket",   "Orthoptera",    "Insecta",  "Arthropoda",  "Present"),
    ("Teleogryllus oceanicus",      "Cricket",         "Orthoptera",    "Insecta",  "Arthropoda",  "Present"),
    ("Schizodactylus jimo",         "Jerusalem cricket","Orthoptera",   "Insecta",  "Arthropoda",  "Present"),
    ("Embia tyrrhenica",            "Webspinner",      "Embioptera",    "Insecta",  "Arthropoda",  "Present"),
    ("Timema cristinae",            "Stick insect",    "Phasmatodea",   "Insecta",  "Arthropoda",  "Present"),
    # 多新翅类 Absent
    ("Periplaneta americana",       "Cockroach",       "Blattodea",     "Insecta",  "Arthropoda",  "Absent"),
    ("Mastotermes darwiniensis",    "Giant termite",   "Blattodea",     "Insecta",  "Arthropoda",  "Absent"),
    ("Tenodera sinensis",           "Praying mantis",  "Mantodea",      "Insecta",  "Arthropoda",  "Absent"),
    ("Labia minor",                 "Earwig",          "Dermaptera",    "Insecta",  "Arthropoda",  "Absent"),
    # 副新翅类 — Absent
    ("Acyrthosiphon pisum",         "Pea aphid",       "Hemiptera",     "Insecta",  "Arthropoda",  "Absent"),
    ("Frankliniella fusca",         "Thrips",          "Thysanoptera",  "Insecta",  "Arthropoda",  "Absent"),
    ("Liposcelis bostrychophila",   "Booklouse",       "Psocodea",      "Insecta",  "Arthropoda",  "Absent"),
    # 全变态类 — Absent
    ("Tribolium castaneum",         "Flour beetle",    "Coleoptera",    "Insecta",  "Arthropoda",  "Absent"),
    ("Drosophila melanogaster",     "Fruit fly",       "Diptera",       "Insecta",  "Arthropoda",  "Absent"),
    ("Aedes aegypti",               "Yellow fever mosquito","Diptera",   "Insecta",  "Arthropoda",  "Absent"),
    ("Bombyx mori",                 "Silkworm",        "Lepidoptera",   "Insecta",  "Absent"),  # identity 25%, ambiguous
    ("Papilio machaon",             "Swallowtail",     "Lepidoptera",   "Insecta",  "Arthropoda",  "Fragment"),
    ("Spodoptera exigua",           "Beet armyworm",   "Lepidoptera",   "Insecta",  "Arthropoda",  "Fragment"),
    ("Apis mellifera",              "Honey bee",       "Hymenoptera",   "Insecta",  "Arthropoda",  "Absent"),
    ("Nasonia vitripennis",         "Jewel wasp",      "Hymenoptera",   "Insecta",  "Arthropoda",  "Absent"),
    ("Agapetus fuscipes",           "Caddisfly",       "Trichoptera",   "Insecta",  "Arthropoda",  "Absent"),
    # 直翅目 Absent 对照
    ("Tetrix japonica",             "Pygmy grasshopper","Orthoptera",   "Insecta",  "Arthropoda",  "Absent"),
    # 竹节虫目 Absent 对照
    ("Bacillus rossius",            "Stick insect",    "Phasmatodea",   "Insecta",  "Arthropoda",  "Absent"),
]


def query_timetree(taxon1: str, taxon2: str) -> float | None:
    """查询 TimeTree 两个分类群之间的分歧时间（Mya）"""
    base_url = "https://timetree.org/api"
    # TimeTree 的 API 端点
    url = f"{base_url}/pairwise/{urllib.parse.quote(taxon1)}/{urllib.parse.quote(taxon2)}"
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=15) as resp:
            data = json.loads(resp.read().decode())
            # TimeTree 返回格式: {"data": [{"mean_time": XX, ...}]}
            if "data" in data and len(data["data"]) > 0:
                return float(data["data"][0].get("mean_time", 0))
    except Exception as e:
        pass
    return None


def query_timetree_page(taxon1: str, taxon2: str) -> dict | None:
    """尝试从 TimeTree 网页 API 获取完整分歧时间数据"""
    url = f"https://timetree.org/api/pairwise/{taxon1}/{taxon2}"
    headers = {
        "User-Agent": "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36",
        "Accept": "application/json",
    }
    try:
        req = urllib.request.Request(url, headers=headers)
        with urllib.request.urlopen(req, timeout=20) as resp:
            return json.loads(resp.read().decode())
    except Exception:
        return None


def main():
    species_names = [s[0] for s in SPECIES]
    n = len(species_names)

    print(f"共 {n} 个物种")
    print("查询 TimeTree 分歧时间矩阵...\n")

    # 用一组关键配对查询分歧时间
    # 查询策略：每个物种与 Homo sapiens 配对（获得到外群的距离）
    # 然后查询同目内物种对
    # 最后查询目间代表物种对

    # 关键节点：查询代表物种对
    key_pairs = [
        # 深层节点
        ("Homo sapiens", "Danio rerio", "Vertebrata split"),
        ("Homo sapiens", "Daphnia pulex", "Deuterostomia-Protostomia"),
        ("Homo sapiens", "Caenorhabditis elegans", "Deuterostomia-Ecdysozoa"),
        ("Daphnia pulex", "Ixodes scapularis", "Crustacea-Chelicerata"),
        ("Daphnia pulex", "Strigamia maritima", "Crustacea-Myriapoda"),
        ("Daphnia pulex", "Machilis hrabei", "Crustacea-Insecta"),
        ("Ixodes scapularis", "Strigamia maritima", "Chelicerata-Myriapoda"),
        ("Ixodes scapularis", "Machilis hrabei", "Chelicerata-Hexapoda"),
        ("Strigamia maritima", "Machilis hrabei", "Myriapoda-Hexapoda"),
        # 昆虫基干
        ("Machilis hrabei", "Lepisma saccharinum", "Archaeognatha-Zygentoma"),
        ("Lepisma saccharinum", "Cordulegaster boltonii", "Zygentoma-Pterygota"),
        # 古翅类
        ("Cordulegaster boltonii", "Cloeon dipterum", "Odonata-Ephemeroptera"),
        ("Cordulegaster boltonii", "Brachyptera putata", "Palaeoptera-Neoptera"),
        # 多新翅类
        ("Brachyptera putata", "Locusta migratoria", "Plecoptera-Orthoptera"),
        ("Brachyptera putata", "Periplaneta americana", "Plecoptera-Blattodea"),
        ("Brachyptera putata", "Embia tyrrhenica", "Plecoptera-Embioptera"),
        ("Brachyptera putata", "Timema cristinae", "Plecoptera-Phasmatodea"),
        ("Brachyptera putata", "Tenodera sinensis", "Plecoptera-Mantodea"),
        ("Brachyptera putata", "Labia minor", "Plecoptera-Dermaptera"),
        ("Locusta migratoria", "Embia tyrrhenica", "Orthoptera-Embioptera"),
        ("Locusta migratoria", "Periplaneta americana", "Orthoptera-Blattodea"),
        # Eumetabola
        ("Periplaneta americana", "Acyrthosiphon pisum", "Polyneoptera-Paraneoptera"),
        ("Acyrthosiphon pisum", "Tribolium castaneum", "Paraneoptera-Holometabola"),
        # 副新翅类内部
        ("Acyrthosiphon pisum", "Frankliniella fusca", "Hemiptera-Thysanoptera"),
        ("Acyrthosiphon pisum", "Liposcelis bostrychophila", "Hemiptera-Psocodea"),
        # 全变态类内部
        ("Tribolium castaneum", "Drosophila melanogaster", "Coleoptera-Diptera"),
        ("Tribolium castaneum", "Bombyx mori", "Coleoptera-Lepidoptera"),
        ("Tribolium castaneum", "Apis mellifera", "Coleoptera-Hymenoptera"),
        ("Drosophila melanogaster", "Bombyx mori", "Diptera-Lepidoptera"),
        ("Drosophila melanogaster", "Apis mellifera", "Diptera-Hymenoptera"),
        ("Bombyx mori", "Agapetus fuscipes", "Lepidoptera-Trichoptera"),
        # 直翅目内部
        ("Locusta migratoria", "Schistocerca gregaria", "Locusta-Schistocerca"),
        ("Locusta migratoria", "Acheta domesticus", "Acrididae-Gryllidae"),
        ("Locusta migratoria", "Schizodactylus jimo", "Orthoptera-deep"),
        ("Locusta migratoria", "Tetrix japonica", "Orthoptera-Tetrigidae"),
        # 蜻蜓目内部
        ("Cordulegaster boltonii", "Ischnura elegans", "Anisoptera-Zygoptera"),
        ("Cordulegaster boltonii", "Pantala flavescens", "Dragonfly within"),
        # 蜚蠊目内部
        ("Periplaneta americana", "Mastotermes darwiniensis", "Blattodea-termites"),
        # 襀翅目内部
        ("Brachyptera putata", "Pteronarcys californica", "Plecoptera within"),
        # 鳞翅目内部
        ("Bombyx mori", "Papilio machaon", "Lepidoptera within"),
        ("Bombyx mori", "Spodoptera exigua", "Lepidoptera within"),
        # 膜翅目内部
        ("Apis mellifera", "Nasonia vitripennis", "Hymenoptera within"),
        # 双翅目内部
        ("Drosophila melanogaster", "Aedes aegypti", "Diptera within"),
        # 竹节虫内部
        ("Timema cristinae", "Bacillus rossius", "Phasmatodea within"),
    ]

    results = {}
    for i, (t1, t2, label) in enumerate(key_pairs):
        print(f"[{i+1}/{len(key_pairs)}] {label}: {t1} × {t2}")
        data = query_timetree_page(t1, t2)
        if data:
            # 尝试多种数据格式
            if "data" in data and len(data["data"]) > 0:
                entry = data["data"][0]
                mean_time = entry.get("mean_time") or entry.get("time") or entry.get("median_time")
                if mean_time:
                    results[label] = {
                        "pair": (t1, t2),
                        "mean_mya": float(mean_time),
                        "raw": entry,
                    }
                    print(f"  → {float(mean_time):.1f} Mya")
                else:
                    print(f"  → no time data: {list(entry.keys())}")
                    results[label] = {"pair": (t1, t2), "mean_mya": None, "raw": data}
            else:
                print(f"  → no data returned: {list(data.keys())}")
                results[label] = {"pair": (t1, t2), "mean_mya": None, "raw": data}
        else:
            print(f"  → query failed")
            results[label] = {"pair": (t1, t2), "mean_mya": None, "raw": None}
        time.sleep(0.5)

    # 保存结果
    out_file = OUT_DIR / "timetree_divergence_times.json"
    with open(out_file, "w") as f:
        json.dump(results, f, indent=2, default=str)
    print(f"\n结果已保存: {out_file}")

    # 汇总
    found = sum(1 for v in results.values() if v["mean_mya"] is not None)
    print(f"\n查询成功: {found}/{len(key_pairs)}")


if __name__ == "__main__":
    main()
