#!/usr/bin/env python3
"""
01_compile_species_table.py
读取所有 FINAL_BHMT_REPORT CSV，去重，用 ncbi-datasets-cli 解析 GCA → 物种名 + 分类。
输出 master_species_table.csv
"""

import csv
import json
import os
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

# ── 路径 ──
BASE = Path("/home/ug1708/workspace/mothgenome/project_bhmt")
CSV_DIR = BASE / "out_csv_log"
OUT_DIR = Path("/home/ug1708/workspace/mothgenome/project_bhmt/transcriptome/results/phylogeny")
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_CSV = OUT_DIR / "master_species_table.csv"

CONDA_ENV = "bhmt_ident"
DATASETS = f"conda run -n {CONDA_ENV} datasets"

# ── Step 1: 读取所有 CSV，提取 GCA + status ──
print("Step 1: 读取 CSV 文件...")

records = []  # [(gca, bhmt_status, identity, report_source)]
for csv_path in sorted(CSV_DIR.glob("FINAL_BHMT_REPORT_*.csv")):
    report_name = csv_path.stem.replace("FINAL_BHMT_REPORT_", "")
    with open(csv_path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            # Species 列格式: GCA_026315105.1_CAU_Lmig_1.0_genomic
            species_field = row.get("Species", "").strip()
            if not species_field:
                continue
            # 提取 GCA 编号 (GCA_XXXXXX.X)
            m = re.match(r"(GCA_\d+\.\d+)", species_field)
            if not m:
                # 有些可能是纯 GCA 编号
                m = re.match(r"(GCA_\d+)", species_field)
            if not m:
                print(f"  WARNING: 无法解析 GCA: {species_field}")
                continue
            gca = m.group(1)
            status = row.get("Final_Status", "").strip()
            identity = row.get("Best_Identity", "").strip()
            records.append((gca, status, identity, report_name))

print(f"  总记录数: {len(records)}")

# ── Step 2: 按 GCA 去重，保留最优状态 ──
# 优先级: Present > Fragment > Absent
STATUS_PRIORITY = {
    "Present (Confirmed Structure)": 3,
    "Fragment/Pseudogene": 2,
    "Likely Absent": 1,
}

gca_data = {}  # gca -> {status, identity, reports}
for gca, status, identity, report in records:
    if gca not in gca_data:
        gca_data[gca] = {"status": status, "identity": identity, "reports": [report]}
    else:
        # 保留优先级更高的状态
        old_pri = STATUS_PRIORITY.get(gca_data[gca]["status"], 0)
        new_pri = STATUS_PRIORITY.get(status, 0)
        if new_pri > old_pri:
            gca_data[gca]["status"] = status
            gca_data[gca]["identity"] = identity
        gca_data[gca]["reports"].append(report)

unique_gcas = sorted(gca_data.keys())
print(f"  去重后 GCA 数: {len(unique_gcas)}")

# 统计
status_counts = defaultdict(int)
for d in gca_data.values():
    status_counts[d["status"]] += 1
for s, c in sorted(status_counts.items(), key=lambda x: -x[1]):
    print(f"    {s}: {c}")

# ── Step 3: 批量查询 ncbi-datasets genome → 获取 tax_id + species_name ──
print("\nStep 3: 查询 NCBI genome metadata...")

# 写 GCA 列表到临时文件
gca_list_file = OUT_DIR / "_gca_list.txt"
with open(gca_list_file, "w") as f:
    for gca in unique_gcas:
        f.write(gca + "\n")

# 分批查询（每批 50 个，避免超时）
BATCH_SIZE = 50
gca_taxid = {}  # gca -> {tax_id, species_name}

for i in range(0, len(unique_gcas), BATCH_SIZE):
    batch = unique_gcas[i:i + BATCH_SIZE]
    batch_file = OUT_DIR / f"_gca_batch_{i}.txt"
    with open(batch_file, "w") as f:
        for gca in batch:
            f.write(gca + "\n")

    cmd = f'{DATASETS} summary genome accession --inputfile {batch_file} --as-json-lines 2>/dev/null'
    print(f"  批次 {i//BATCH_SIZE + 1}: {len(batch)} 个 GCA...")

    try:
        result = subprocess.run(
            cmd, shell=True, capture_output=True, text=True, timeout=120
        )
        for line in result.stdout.strip().split("\n"):
            if not line.strip():
                continue
            try:
                data = json.loads(line)
                gca_acc = data.get("accession", "")
                organism = data.get("organism", {})
                tax_id = organism.get("tax_id", "")
                species_name = organism.get("organism_name", "")
                if gca_acc and tax_id:
                    gca_taxid[gca_acc] = {
                        "tax_id": tax_id,
                        "species_name": species_name,
                    }
            except json.JSONDecodeError:
                pass
    except subprocess.TimeoutExpired:
        print(f"    WARNING: 批次超时，尝试逐个查询...")
        for gca in batch:
            try:
                cmd_single = f'{DATASETS} summary genome accession {gca} --as-json-lines 2>/dev/null'
                r = subprocess.run(cmd_single, shell=True, capture_output=True, text=True, timeout=30)
                if r.stdout.strip():
                    data = json.loads(r.stdout.strip())
                    organism = data.get("organism", {})
                    gca_taxid[gca] = {
                        "tax_id": organism.get("tax_id", ""),
                        "species_name": organism.get("organism_name", ""),
                    }
            except Exception:
                print(f"    FAILED: {gca}")

resolved = len(gca_taxid)
print(f"  解析成功: {resolved}/{len(unique_gcas)}")
if resolved < len(unique_gcas):
    missing = set(unique_gcas) - set(gca_taxid.keys())
    print(f"  未解析 ({len(missing)}): {list(missing)[:10]}...")

# ── Step 4: 批量查询 taxonomy → 获取 order/class/phylum ──
print("\nStep 4: 查询 NCBI taxonomy...")

tax_ids = set()
for v in gca_taxid.values():
    if v["tax_id"]:
        tax_ids.add(str(v["tax_id"]))

# 分批查询 taxonomy
taxid_class = {}  # tax_id -> {phylum, class, order, family, genus}
tax_list = sorted(tax_ids)

for i in range(0, len(tax_list), BATCH_SIZE):
    batch = tax_list[i:i + BATCH_SIZE]
    # datasets summary taxonomy taxon 支持多个 tax_id
    taxon_args = " ".join(batch)
    cmd = f'{DATASETS} summary taxonomy taxon {taxon_args} 2>/dev/null'
    print(f"  taxonomy 批次 {i//BATCH_SIZE + 1}: {len(batch)} 个 tax_id...")

    try:
        result = subprocess.run(
            cmd, shell=True, capture_output=True, text=True, timeout=120
        )
        data = json.loads(result.stdout)
        for report in data.get("reports", []):
            tax = report.get("taxonomy", {})
            classification = tax.get("classification", {})
            query_id = report.get("query", [""])[0] if report.get("query") else ""
            current_name = tax.get("current_scientific_name", {}).get("name", "")

            taxid_class[query_id] = {
                "phylum": classification.get("phylum", {}).get("name", ""),
                "class": classification.get("class", {}).get("name", ""),
                "order": classification.get("order", {}).get("name", ""),
                "family": classification.get("family", {}).get("name", ""),
                "genus": classification.get("genus", {}).get("name", ""),
                "species": current_name,
            }
    except (json.JSONDecodeError, subprocess.TimeoutExpired) as e:
        print(f"    WARNING: taxonomy 查询失败: {e}")
        # 逐个重试
        for tid in batch:
            try:
                cmd_single = f'{DATASETS} summary taxonomy taxon {tid} 2>/dev/null'
                r = subprocess.run(cmd_single, shell=True, capture_output=True, text=True, timeout=30)
                d = json.loads(r.stdout)
                for rep in d.get("reports", []):
                    t = rep.get("taxonomy", {})
                    cl = t.get("classification", {})
                    qid = rep.get("query", [""])[0]
                    taxid_class[qid] = {
                        "phylum": cl.get("phylum", {}).get("name", ""),
                        "class": cl.get("class", {}).get("name", ""),
                        "order": cl.get("order", {}).get("name", ""),
                        "family": cl.get("family", {}).get("name", ""),
                        "genus": cl.get("genus", {}).get("name", ""),
                        "species": t.get("current_scientific_name", {}).get("name", ""),
                    }
            except Exception:
                print(f"    FAILED taxonomy: {tid}")

print(f"  taxonomy 解析成功: {len(taxid_class)}/{len(tax_ids)}")

# ── Step 5: 合并输出 ──
print(f"\nStep 5: 写入 {OUT_CSV}...")

header = [
    "gca", "species_name", "phylum", "class", "order", "family", "genus",
    "bhmt_status", "best_identity", "report_source", "tax_id"
]

rows = []
for gca in unique_gcas:
    d = gca_data[gca]
    tax_info = gca_taxid.get(gca, {})
    tax_id = str(tax_info.get("tax_id", ""))
    species_name = tax_info.get("species_name", "")
    classification = taxid_class.get(tax_id, {})

    rows.append({
        "gca": gca,
        "species_name": species_name or classification.get("species", ""),
        "phylum": classification.get("phylum", ""),
        "class": classification.get("class", ""),
        "order": classification.get("order", ""),
        "family": classification.get("family", ""),
        "genus": classification.get("genus", ""),
        "bhmt_status": d["status"],
        "best_identity": d["identity"],
        "report_source": ";".join(set(d["reports"])),
        "tax_id": tax_id,
    })

# 按 phylum → class → order → species 排序
status_order = {"Present (Confirmed Structure)": 0, "Fragment/Pseudogene": 1, "Likely Absent": 2}
rows.sort(key=lambda r: (
    r["phylum"] or "zzz",
    r["class"] or "zzz",
    r["order"] or "zzz",
    status_order.get(r["bhmt_status"], 9),
    r["species_name"] or "zzz",
))

with open(OUT_CSV, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=header)
    writer.writeheader()
    writer.writerows(rows)

print(f"\n完成! 输出: {OUT_CSV}")
print(f"  总物种数: {len(rows)}")
print(f"  有物种名: {sum(1 for r in rows if r['species_name'])}")
print(f"  有分类信息: {sum(1 for r in rows if r['order'])}")

# 按目统计
order_stats = defaultdict(lambda: {"present": 0, "fragment": 0, "absent": 0})
for r in rows:
    order = r["order"] or "Unknown"
    s = r["bhmt_status"]
    if "Present" in s:
        order_stats[order]["present"] += 1
    elif "Fragment" in s:
        order_stats[order]["fragment"] += 1
    else:
        order_stats[order]["absent"] += 1

print("\n按目统计:")
print(f"{'Order':<25} {'Present':>8} {'Fragment':>8} {'Absent':>8} {'Total':>8}")
print("-" * 60)
for order in sorted(order_stats.keys()):
    s = order_stats[order]
    total = s["present"] + s["fragment"] + s["absent"]
    print(f"{order:<25} {s['present']:>8} {s['fragment']:>8} {s['absent']:>8} {total:>8}")
