import time
import json
import urllib.request
import urllib.error

# 1. 读取你的 GCA 列表
input_file = "acc_list_1.txt"
output_file = "ftp_links_1.txt"

def get_ftp_path(accession):
    """
    通过 NCBI E-utilities API 获取 FTP 链接
    """
    try:
        # Step 1: 搜索 Assembly DB 获取内部 ID (UID)
        search_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=assembly&term={accession}&retmode=json"
        with urllib.request.urlopen(search_url) as response:
            data = json.loads(response.read().decode())
            id_list = data.get("esearchresult", {}).get("idlist", [])
            
        if not id_list:
            print(f"[Warning] 找不到对应的 ID: {accession}")
            return None
            
        uid = id_list[0]
        
        # Step 2: 使用 UID 获取详细信息 (包括 FTP 路径)
        summary_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=assembly&id={uid}&retmode=json"
        with urllib.request.urlopen(summary_url) as response:
            data = json.loads(response.read().decode())
            # 解析 JSON 结构找到 ftp_path
            # 路径通常在 result -> uid -> ftppath_genbank 或 ftppath_refseq
            info = data.get("result", {}).get(uid, {})
            ftp_base = info.get("ftppath_genbank", "")
            
            # 如果 GenBank 为空，尝试 RefSeq
            if not ftp_base:
                ftp_base = info.get("ftppath_refseq", "")
                
            if ftp_base:
                # 拼接完整文件名: ftp_base + "/" + 文件夹名 + "_genomic.fna.gz"
                folder_name = ftp_base.split("/")[-1]
                full_url = f"{ftp_base}/{folder_name}_genomic.fna.gz"
                return full_url
            else:
                print(f"[Error] 有 ID 但无 FTP 记录: {accession}")
                return None

    except Exception as e:
        print(f"[Exception] 处理 {accession} 时出错: {e}")
        return None

# --- 主程序 ---
print("正在读取 acc_list.txt ...")
with open(input_file, "r") as f:
    acc_ids = [line.strip() for line in f if line.strip()]

print(f"开始获取 {len(acc_ids)} 个基因组的 FTP 链接...")
valid_urls = []

for i, acc in enumerate(acc_ids):
    print(f"[{i+1}/{len(acc_ids)}] 查询: {acc}")
    url = get_ftp_path(acc)
    if url:
        print(f"   -> 成功: {url}")
        valid_urls.append(url)
    # 礼貌性延迟，防止被 API 封锁
    time.sleep(0.5)

# 保存结果
with open(output_file, "w") as f:
    for url in valid_urls:
        f.write(url + "\n")

print(f"\n完成！成功获取 {len(valid_urls)} 条链接，已保存至 {output_file}")
