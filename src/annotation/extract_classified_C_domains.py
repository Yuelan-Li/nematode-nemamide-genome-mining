#!/usr/bin/env python3
from Bio import SeqIO
import csv
import argparse
import os

# === 写死的 genus 映射表路径 ===
GENUS_MAP_FILE = "/wormg/20250829-nemamide_project/resources/proteinID2genus.txt"

# === 解析参数 ===
parser = argparse.ArgumentParser(description="提取 C domain 蛋白并生成 ID2genus 映射")
parser.add_argument("--pks_tsv", required=True)
parser.add_argument("--nrps_tsv", required=True)
parser.add_argument("--pks_fasta", required=True)
parser.add_argument("--nrps_fasta", required=True)
parser.add_argument("--output_fasta", required=True)
args = parser.parse_args()

# === 自动推导 ID2genus 输出路径 ===
output_id2genus = args.output_fasta.rsplit(".", 1)[0] + ".ID2genus.txt"

# === 加载所有蛋白序列 ===
protein_seqs = {}
for record in SeqIO.parse(args.nrps_fasta, "fasta"):
    protein_seqs[record.id] = record
for record in SeqIO.parse(args.pks_fasta, "fasta"):
    protein_seqs[record.id] = record

# === 加载 genus 映射表 ===
genus_map = {}
with open(GENUS_MAP_FILE) as f:
    for line in f:
        parts = line.strip().split("\t")
        if len(parts) == 2:
            genus_map[parts[0]] = parts[1]

# === 读取并过滤 C domain 注释（第16列为 "C"） ===
def load_domains(tsv_file, type_tag):
    domain_hits = {}
    with open(tsv_file) as f:
        reader = csv.reader(f, delimiter="\t")
        for row in reader:
            if len(row) < 16 or row[15].strip() != "C":
                continue
            protein_id = row[0]
            try:
                start = int(row[6])
                end = int(row[7])
            except ValueError:
                continue
            desc = row[11] if len(row) > 11 else "C_domain"
            if start > end:
                start, end = end, start
            domain_hits.setdefault(protein_id, []).append((start, end, desc, type_tag))
    return domain_hits

# === 合并重叠 domain 区间 ===
def merge_domains(domains):
    domains = sorted(domains, key=lambda x: x[0])
    merged = []
    for d in domains:
        s1, e1, desc1, tag1 = d
        if not merged:
            merged.append(d)
            continue
        s2, e2, desc2, tag2 = merged[-1]
        overlap = max(0, min(e1, e2) - max(s1, s2))
        min_len = min(e1 - s1 + 1, e2 - s2 + 1)
        if overlap / min_len > 0.5:
            merged[-1] = (min(s1, s2), max(e1, e2), desc2 + ";" + desc1, tag2)
        else:
            merged.append(d)
    return merged

# === 加载注释信息 ===
pks_hits = load_domains(args.pks_tsv, "PKS")
nrps_hits = load_domains(args.nrps_tsv, "NRPS")

# === 写出 FASTA 和 ID2genus ===
with open(args.output_fasta, "w") as out_f, open(output_id2genus, "w") as id_map:
    # --- 写 PKS（每个蛋白最多提取一个 C1）---
    for pid, domains in sorted(pks_hits.items()):
        if pid not in protein_seqs:
            continue
        merged = merge_domains(domains)
        if not merged:
            continue
        s, e, desc, _ = merged[0]
        seq = protein_seqs[pid].seq[s - 1:e]
        header = f"PKS_{pid}_C1_{s}-{e}_{desc}".replace("|", "_")
        out_f.write(f">{header}\n{seq}\n")
        genus = genus_map.get(pid, "Unknown_genus")
        id_map.write(f"{header}\t{genus}\n")

    # --- 写 NRPS（从 C2 开始编号）---
    for pid, domains in sorted(nrps_hits.items()):
        if pid not in protein_seqs:
            continue
        merged = merge_domains(domains)
        for i, (s, e, desc, _) in enumerate(merged, start=2):
            seq = protein_seqs[pid].seq[s - 1:e]
            header = f"NRPS_{pid}_C{i}_{s}-{e}_{desc}".replace("|", "_")
            out_f.write(f">{header}\n{seq}\n")
            genus = genus_map.get(pid, "Unknown_genus")
            id_map.write(f"{header}\t{genus}\n")

print(f"✅ C domain 提取完成: {args.output_fasta}")
print(f"✅ ID2Genus 映射完成: {output_id2genus}")
