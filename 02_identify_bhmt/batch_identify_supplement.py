#!/usr/bin/env python3
"""
batch_identify_supplement.py
为物种树补充物种：下载基因组 → TBLASTN + miniprot 鉴定 BHMT
使用 wget 下载，不依赖 aria2c
"""

import os
import subprocess
import sys
import time
import json
import urllib.request
from pathlib import Path

# ── 配置 ──
BASE_DIR = Path("/home/ug1708/workspace/mothgenome/project_bhmt")
GENOME_DIR = BASE_DIR / "genomes" / "supplement_species"
QUERY_FILE = BASE_DIR / "queries" / "bhmt_query.faa"
RESULTS_DIR = BASE_DIR / "results"
THREADS = 4

GENOME_DIR.mkdir(parents=True, exist_ok=True)

# ── 待鉴定物种 ──
SPECIES = [
    # (accession, display_name)
    ("GCA_000001215.4", "Drosophila_melanogaster"),
    ("GCF_002204515.2", "Aedes_aegypti"),
    ("GCA_003254395.2", "Apis_mellifera"),
    ("GCA_009193385.2", "Nasonia_vitripennis"),
    ("GCF_021134715.1", "Daphnia_pulex"),
    ("GCF_016920785.2", "Ixodes_scapularis"),
    ("GCA_000239455.1", "Strigamia_maritima"),
    ("GCF_000002985.6", "Caenorhabditis_elegans"),
]


def get_ftp_url(accession: str) -> str | None:
    """通过 NCBI E-utilities 获取基因组 FTP 下载链接"""
    try:
        # Step 1: 搜索 Assembly DB 获取 UID
        search_url = (
            f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
            f"?db=assembly&term={accession}&retmode=json"
        )
        with urllib.request.urlopen(search_url) as resp:
            data = json.loads(resp.read().decode())
            id_list = data.get("esearchresult", {}).get("idlist", [])

        if not id_list:
            print(f"  [WARN] UID not found for {accession}")
            return None
        uid = id_list[0]

        # Step 2: 获取 FTP 路径
        summary_url = (
            f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
            f"?db=assembly&id={uid}&retmode=json"
        )
        with urllib.request.urlopen(summary_url) as resp:
            data = json.loads(resp.read().decode())
            info = data.get("result", {}).get(uid, {})
            ftp_base = (
                info.get("ftppath_genbank", "")
                or info.get("ftppath_refseq", "")
            )

        if ftp_base:
            folder = ftp_base.split("/")[-1]
            url = f"{ftp_base}/{folder}_genomic.fna.gz"
            # ftp → https
            url = url.replace("ftp://", "https://")
            return url
        else:
            print(f"  [WARN] No FTP path for {accession}")
            return None
    except Exception as e:
        print(f"  [ERROR] {accession}: {e}")
        return None


def download_genome(url: str, output_path: Path) -> bool:
    """wget 下载 + gunzip 解压"""
    gz_path = output_path.with_suffix(".fna.gz")
    fna_path = output_path.with_suffix(".fna")

    if fna_path.exists():
        print(f"  已存在: {fna_path.name}")
        return True

    print(f"  下载: {url}")
    cmd = f'wget -q --show-progress -c -O "{gz_path}" "{url}"'
    ret = subprocess.run(cmd, shell=True)

    if ret.returncode != 0 and not gz_path.exists():
        print(f"  [ERROR] 下载失败")
        return False

    # 解压
    print(f"  解压...")
    subprocess.run(f'gunzip -f "{gz_path}"', shell=True)

    if fna_path.exists():
        size_mb = fna_path.stat().st_size / 1024 / 1024
        print(f"  完成: {fna_path.name} ({size_mb:.1f} MB)")
        return True
    else:
        print(f"  [ERROR] 解压失败")
        return False


def run_identification(genome_path: Path) -> dict:
    """对单个基因组跑 TBLASTN + miniprot"""
    name = genome_path.stem
    print(f"\n--- 鉴定: {name} ---")

    # 1. Make BLAST DB
    db_name = RESULTS_DIR / f"{name}_db"
    cmd_db = (
        f'makeblastdb -in "{genome_path}" -dbtype nucl -out "{db_name}" '
        f'-logfile /dev/null'
    )
    print("  makeblastdb...")
    subprocess.run(cmd_db, shell=True)

    # 2. TBLASTN
    blast_out = RESULTS_DIR / f"{name}_supp.tblastn"
    cmd_blast = (
        f'tblastn -query "{QUERY_FILE}" -db "{db_name}" '
        f'-out "{blast_out}" -outfmt 6 -evalue 1e-5 -num_threads {THREADS}'
    )
    print("  tblastn...")
    subprocess.run(cmd_blast, shell=True)

    # 3. 解析 BLAST 结果
    has_hit = False
    top_pident = 0.0
    try:
        import pandas as pd
        df = pd.read_csv(blast_out, sep="\t", header=None)
        best_hit = df.sort_values(11, ascending=False).iloc[0]
        has_hit = True
        top_pident = best_hit[2]
        print(f"  BLAST hit: identity={top_pident}%")
    except (pd.errors.EmptyDataError, IndexError):
        print("  BLAST: no hit")

    # 4. Miniprot (if hit)
    gene_status = "Likely Absent"
    if has_hit:
        gff_out = RESULTS_DIR / f"{name}_supp.gff"
        cmd_mp = (
            f'miniprot -I --gff "{genome_path}" "{QUERY_FILE}" > "{gff_out}"'
        )
        print("  miniprot...")
        subprocess.run(cmd_mp, shell=True)

        with open(gff_out) as f:
            content = f.read()
            if "mRNA" in content:
                gene_status = "Present (Confirmed Structure)"
            else:
                gene_status = "Fragment/Pseudogene"

    print(f"  >>> Status: {gene_status} (identity={top_pident}%)")

    # 清理 BLAST DB
    for ext in [".nhr", ".nin", ".nsq"]:
        p = Path(f"{db_name}{ext}")
        if p.exists():
            p.unlink()

    return {
        "species": name,
        "tblastn_hit": has_hit,
        "best_identity": top_pident,
        "final_status": gene_status,
    }


def main():
    results = []

    # Phase 1: 获取 FTP 链接
    print("=" * 60)
    print("Phase 1: 获取下载链接")
    print("=" * 60)
    download_tasks = []
    for acc, name in SPECIES:
        url = get_ftp_url(acc)
        if url:
            download_tasks.append((acc, name, url))
            print(f"  ✓ {name}: {url[:80]}...")
        else:
            print(f"  ✗ {name}: 无法获取链接")
        time.sleep(0.3)

    print(f"\n成功获取 {len(download_tasks)}/{len(SPECIES)} 个下载链接")

    # Phase 2: 下载基因组
    print("\n" + "=" * 60)
    print("Phase 2: 下载基因组")
    print("=" * 60)
    downloaded = []
    for acc, name, url in download_tasks:
        print(f"\n[{name}]")
        output_path = GENOME_DIR / f"{name}.fna"
        if download_genome(url, output_path):
            downloaded.append(output_path)
        time.sleep(1)

    print(f"\n成功下载 {len(downloaded)}/{len(download_tasks)} 个基因组")

    # Phase 3: 鉴定
    print("\n" + "=" * 60)
    print("Phase 3: BHMT 鉴定 (TBLASTN + miniprot)")
    print("=" * 60)
    for genome_path in downloaded:
        result = run_identification(genome_path)
        results.append(result)

    # Phase 4: 输出报告
    print("\n" + "=" * 60)
    print("结果汇总")
    print("=" * 60)
    print(f"{'Species':<30} {'Status':<35} {'Identity':>10}")
    print("-" * 80)
    for r in results:
        print(f"{r['species']:<30} {r['final_status']:<35} {r['best_identity']:>10}%")

    # 保存 CSV
    import csv
    report_path = RESULTS_DIR / "SUPPLEMENT_BHMT_REPORT.csv"
    with open(report_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["species", "tblastn_hit", "best_identity", "final_status"])
        writer.writeheader()
        writer.writerows(results)
    print(f"\n报告已保存: {report_path}")


if __name__ == "__main__":
    main()
