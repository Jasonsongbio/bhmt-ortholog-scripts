#!/bin/bash

# ==========================================
# 昆虫基因组自动化下载脚本 (V2 - 支持自定义输入)
# 用法: ./auto_download.sh <你的列表文件名>
# ==========================================

# 1. 检查是否输入了参数
if [ "$#" -eq 0 ]; then
    echo -e "\033[0;31m[Error] 请指定输入列表文件！\033[0m"
    echo -e "用法示例: ./auto_download.sh acc_list.txt"
    echo -e "用法示例: ./auto_download.sh beetles_list.txt"
    exit 1
fi

# 获取用户输入的文件名
INPUT_FILE="$1"

# 检查文件是否存在
if [ ! -f "$INPUT_FILE" ]; then
    echo -e "\033[0;31m[Error] 文件 '$INPUT_FILE' 不存在，请检查文件名。\033[0m"
    exit 1
fi

# 提取文件名主干 (例如 "moth_list.txt" -> "moth_list")
BASENAME=$(basename "$INPUT_FILE" .txt)

# 设置相关变量
LINK_FILE="${BASENAME}_links.txt"  # 链接列表也按名字区分
PY_SCRIPT="get_links_temp.py"
OUTPUT_DIR="genomes/$BASENAME"     # 结果会存放在 genomes/列表名/ 下

# 颜色定义
GREEN='\033[0;32m'
RED='\033[0;31m'
YELLOW='\033[1;33m'
NC='\033[0m'

echo -e "${GREEN}>>> 正在处理任务: $BASENAME ${NC}"
echo -e "${GREEN}>>> 输入文件: $INPUT_FILE ${NC}"
echo -e "${GREEN}>>> 输出目录: $OUTPUT_DIR ${NC}"

# 2. 生成 Python 解析脚本 (支持接收参数)
echo -e "${YELLOW}[Step 1/5] 正在生成链接解析脚本...${NC}"
cat << 'EOF' > $PY_SCRIPT
import sys
import time
import json
import urllib.request
import urllib.error

# 从命令行接收参数
if len(sys.argv) < 3:
    print("Error: Missing arguments for python script")
    sys.exit(1)

input_file = sys.argv[1]
output_file = sys.argv[2]

def get_ftp_path(accession):
    try:
        # 搜索 UID
        search_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=assembly&term={accession}&retmode=json"
        with urllib.request.urlopen(search_url) as response:
            data = json.loads(response.read().decode())
            id_list = data.get("esearchresult", {}).get("idlist", [])
        
        if not id_list: return None
        uid = id_list[0]
        
        # 获取详细信息
        summary_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=assembly&id={uid}&retmode=json"
        with urllib.request.urlopen(summary_url) as response:
            data = json.loads(response.read().decode())
            info = data.get("result", {}).get(uid, {})
            ftp_base = info.get("ftppath_genbank", "") or info.get("ftppath_refseq", "")
            
            if ftp_base:
                folder = ftp_base.split("/")[-1]
                return f"{ftp_base}/{folder}_genomic.fna.gz"
    except Exception:
        pass
    return None

print(f"正在读取 {input_file} 并查询 NCBI...")
with open(input_file, "r") as f:
    ids = [line.strip() for line in f if line.strip()]

valid_urls = []
for i, acc in enumerate(ids):
    url = get_ftp_path(acc)
    if url:
        valid_urls.append(url)
    # 简易进度条
    if (i+1) % 5 == 0:
        print(f"  已处理 {i+1}/{len(ids)}...")
    time.sleep(0.3) 

with open(output_file, "w") as f:
    for url in valid_urls:
        f.write(url + "\n")
print(f"解析完成。找到 {len(valid_urls)} 个有效链接。")
EOF

# 3. 运行 Python 脚本 (传入输入文件和输出文件)
python $PY_SCRIPT "$INPUT_FILE" "$LINK_FILE"

# 4. 转换协议 FTP -> HTTPS
echo -e "${YELLOW}[Step 2/5] 正在将 FTP 链接转换为 HTTPS...${NC}"
if [ -s "$LINK_FILE" ]; then
    sed -i 's|^ftp://|https://|g' "$LINK_FILE"
else
    echo -e "${RED}[Error] 未获取到任何有效链接，请检查 GCA 编号是否正确。${NC}"
    rm $PY_SCRIPT
    exit 1
fi

# 5. 调用 Aria2c 下载
echo -e "${YELLOW}[Step 3/5] 启动 Aria2c 下载 (输入: $LINK_FILE)...${NC}"
# 注意：这里我们让 aria2 把文件先下载到 OUTPUT_DIR 里，方便管理
mkdir -p "$OUTPUT_DIR"
aria2c -i "$LINK_FILE" -d "$OUTPUT_DIR" -c -x 8 -s 8

# 6. 解压并整理
echo -e "${YELLOW}[Step 4/5] 正在解压文件...${NC}"
cd "$OUTPUT_DIR" || exit

# 解压
if ls *.gz 1> /dev/null 2>&1; then
    gunzip *.gz
fi

# 7. 清理
echo -e "${YELLOW}[Step 5/5] 清理临时文件...${NC}"
# 删除 aria2 的缓存文件
rm -f *.aria2
cd ../.. # 回到主目录
rm -f $PY_SCRIPT $LINK_FILE

echo -e "${GREEN}==============================================${NC}"
echo -e "${GREEN}   任务完成！${NC}"
echo -e "${GREEN}   数据已保存在: ./$OUTPUT_DIR ${NC}"
echo -e "${GREEN}==============================================${NC}"
