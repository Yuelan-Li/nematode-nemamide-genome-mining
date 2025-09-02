#!/usr/bin/env python3
from Bio import SeqIO
import csv
import argparse
import os

# === 写死路径 ===
DEFAULT_MAPPING_PATH = "/wormg/20250829-nemamide_project/resources/domain_mapping.csv"
GENUS_MAP_FILE = "/wormg/20250829-nemamide_project/resources/proteinID2genus.txt"

# === 加载 KS 的 Signature_Acc 列表 ===
def load_ks_keywords(mapping_file):
    ks_keys = set()
    with open(mapping_file) as f:
        reader = csv.reader(f)
        for row in reader:
            if len(row) >= 3 and row[2].strip() == "KS":
                ks_keys.add(row[0].strip())
    return ks_keys

# === 合并重叠 KS 区域 ===
def merge_domains(domains):
    domains = sorted(domains, key=lambda x: x[0])
    merged = []
    for d in domains:
        s1, e1, desc1 = d
        if not merged:
            merged.append(d)
            continue
        s2, e2, desc2 = merged[-1]
        overlap = max(0, min(e1, e2) - max(s1, s2))
        min_len = min(e1 - s1 + 1, e2 - s2 + 1)
        if overlap / min_len > 0.5:
            merged[-1] = (min(s1, s2), max(e1, e2), desc2 + ";" + desc1)
        else:
            merged.append(d)
    return merged

# === 解析命令行参数 ===
parser = argparse.ArgumentParser(description="提取 KS domains 并生成 ID2genus 映射表")
parser.add_argument("--pks_tsv", required=True, help="InterProScan 注释文件")
parser.add_argument("--pks_fasta", required=True, help="蛋白 fasta 文件")
parser.add_argument("--output_fasta", required=True, help="输出 KS 序列 fasta 文件")
parser.add_argument("--mapping", default=DEFAULT_MAPPING_PATH, help="domain_mapping.csv 路径")
args = parser.parse_args()

# === 自动生成 ID2genus 文件路径 ===
output_id2genus = args.output_fasta.rsplit(".", 1)[0] + ".ID2genus.txt"

# === 加载蛋白和 genus map ===
protein_seqs = {r.id: r for r in SeqIO.parse(args.pks_fasta, "fasta")}
KS_domain_ids = load_ks_keywords(args.mapping)
genus_map = {}
with open(GENUS_MAP_FILE) as f:
    for line in f:
        parts = line.strip().split("\t")
        if len(parts) == 2:
            genus_map[parts[0]] = parts[1]

# === 扫描 KS 注释 ===
ks_hits = {}
with open(args.pks_tsv) as f:
    reader = csv.reader(f, delimiter="\t")
    for row in reader:
        if len(row) < 8:
            continue
        signature_acc = row[4].strip()
        if signature_acc not in KS_domain_ids:
            continue
        protein_id = row[0].strip()
        try:
            start = int(row[6])
            end = int(row[7])
        except ValueError:
            continue
        desc = row[11].strip() if len(row) > 11 else "KS"
        if start > end:
            start, end = end, start
        ks_hits.setdefault(protein_id, []).append((start, end, desc))

# === 输出 KS 序列和 ID2genus ===
with open(args.output_fasta, "w") as out_fasta, open(output_id2genus, "w") as out_map:
    for pid, domains in sorted(ks_hits.items()):
        if pid not in protein_seqs:
            continue
        merged = merge_domains(domains)
        for i, (s, e, desc) in enumerate(merged, start=1):
            header = f"PKS_{pid}_KS{i}_{s}-{e}_{desc}".replace("|", "_")
            seq = protein_seqs[pid].seq[s - 1:e]
            out_fasta.write(f">{header}\n{seq}\n")
            genus = genus_map.get(pid, "Unknown_genus")
            out_map.write(f"{header}\t{genus}\n")

print(f"✅ 提取完成，共包含 {sum(len(v) for v in ks_hits.values())} 个 KS 区域")
print(f"✅ 输出文件: {args.output_fasta}")
print(f"✅ 映射文件: {output_id2genus}")
