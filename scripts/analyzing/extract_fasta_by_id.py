#!/usr/bin/env python3

import sys
from Bio import SeqIO

# ==== 检查参数 ====
if len(sys.argv) != 4:
    print("用法: python3 extract_fasta_by_id.py <id_file> <input_fasta> <output_fasta>")
    sys.exit(1)

id_file = sys.argv[1]
input_fasta = sys.argv[2]
output_fasta = sys.argv[3]

# ==== 读取 ID ====
with open(id_file) as f:
    id_set = set(line.strip() for line in f if line.strip())

# ==== 过滤并写入输出 ====
records = (r for r in SeqIO.parse(input_fasta, "fasta") if r.id in id_set)
count = SeqIO.write(records, output_fasta, "fasta")

print(f"✅ 共提取 {count} 条序列，保存至：{output_fasta}")

