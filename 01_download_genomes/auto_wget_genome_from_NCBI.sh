#!/bin/bash

# ==========================================
# 昆虫基因组自动化下载脚本 (Wget 稳定版)
# 特点: 单线程、自动重试、防封锁、支持断点续传
# 用法: ./auto_download_wget.sh <你的列表文件名>
# ==========================================

# 1. 检查参数
if [ "$#" -eq 0 ]; then
    echo -e "\033[0;31m[Error] 请指定输入列表文件！\033[0m"
    echo -e "用法: ./auto_download_wget.sh acc_list.txt"
    exit 1
fi

INPUT_FILE="$1"

if [ ! -f "$INPUT_FILE" ]; then
    echo -e "\033[0;31m[Error] 文件 '$INPUT_FILE' 不存在。\033[0m"
    exit 1
fi

# 提取基础文件名
BASENAME=$(basename "$INPUT_FILE" .txt)

# 定义变量
LINK_FILE="${BASENAME}_links.txt"
PY_SCRIPT="get_links_temp.py"
OUTPUT_DIR="genomes/$BASENAME"

# 颜色
GREEN='\033[0;32m'
RED='\033[0;31m'
YELLOW='\033[1;33m'
NC='\033[0m'

echo -e "${GREEN}>>> 任务启动: 使用 Wget 下载 $BASENAME ${NC}"
echo -e "${GREEN}>>> 保存目录: $OUTPUT_DIR ${NC}"

# 2. 生成 Python 脚本 (用于获取 FTP 链接)
echo -e "${YELLOW}[Step 1/5] 解析 GCA/GCF 编号对应的下载地址...${NC}"
cat << 'EOF' > $PY_SCRIPT
import sys
import time
import json
import urllib.request
import urllib.error

if len(sys.argv) < 3: sys.exit(1)
input_file, output_file = sys.argv[1], sys.argv[2]

def get_ftp_path(accession):
    try:
        search = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=assembly&term={accession}&retmode=json"
        with urllib.request.urlopen(search) as r:
            uid = json.loads(r.read().decode()).get("esearchresult", {}).get("idlist", [])[0]
        
        summary = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=assembly&id={uid}&retmode=json"
        with urllib.request.urlopen(summary) as r:
            info = json.loads(r.read().decode()).get("result", {}).get(uid, {})
            ftp = info.get("ftppath_genbank", "") or info.get("ftppath_refseq", "")
            if ftp:
                return f"{ftp}/{ftp.split('/')[-1]}_genomic.fna.gz"
    except:
        pass
    return None

print(f"Reading {input_file}...")
with open(input_file, "r") as f:
    ids = [line.strip() for line in f if line.strip()]

valid_urls = []
for i, acc in enumerate(ids):
    url = get_ftp_path(acc)
    if url: valid_urls.append(url)
    if (i+1)%5==0: print(f"  Progress: {i+1}/{len(ids)}")
    time.sleep(0.2)

with open(output_file, "w") as f:
    for url in valid_urls: f.write(url + "\n")
print(f"Done. Found {len(valid_urls)} links.")
EOF

# 运行 Python 脚本
python $PY_SCRIPT "$INPUT_FILE" "$LINK_FILE"

# 3. 强制转换为 HTTP (解决 protocol error 关键一步)
echo -e "${YELLOW}[Step 2/5] 将链接转换为 HTTP (避免 SSL 握手失败)...${NC}"
if [ -s "$LINK_FILE" ]; then
    # 无论是 ftp 还是 https，统统改成 http
    sed -i 's|^ftp://|http://|g' "$LINK_FILE"
    sed -i 's|^https://|http://|g' "$LINK_FILE"
else
    echo -e "${RED}[Error] 未找到有效链接，退出。${NC}"
    rm $PY_SCRIPT
    exit 1
fi

# 4. 启动 wget 下载
echo -e "${YELLOW}[Step 3/5] 启动 Wget 下载...${NC}"
echo -e "(如果速度较慢是正常的，但它非常稳定，请耐心等待)"

mkdir -p "$OUTPUT_DIR"

# Wget 参数解释：
# -c: 断点续传 (网络断了重连还能接着下)
# -i: 读取链接文件
# -P: 指定下载目录
# --tries=20: 如果失败，重试 20 次
# --wait=2: 每下载完一个文件等待 2 秒 (防封号)
# --random-wait: 随机等待时间 (0.5~1.5倍 wait 时间)
# --no-check-certificate: 不检查 SSL 证书 (防止报错)
# -q --show-progress: 显示进度条

wget -c \
     -i "$LINK_FILE" \
     -P "$OUTPUT_DIR" \
     --tries=20 \
     --wait=2 \
     --random-wait \
     --no-check-certificate \
     -q --show-progress

# 5. 解压
echo -e "${YELLOW}[Step 4/5] 正在解压...${NC}"
cd "$OUTPUT_DIR" || exit
if ls *.gz 1> /dev/null 2>&1; then
    gunzip -f *.gz
fi

# 6. 清理
echo -e "${YELLOW}[Step 5/5] 清理临时文件...${NC}"
cd ../..
rm -f $PY_SCRIPT $LINK_FILE

echo -e "${GREEN}==============================================${NC}"
echo -e "${GREEN}   下载完成！文件在: ./$OUTPUT_DIR ${NC}"
echo -e "${GREEN}==============================================${NC}"
