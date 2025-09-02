#!/usr/bin/env python3
import sys
import os
from Bio import SeqIO
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches


# ==== 参数 ====
target_id = sys.argv[1]  #"maker-CAAKNF010000196.1-exonerate_protein2genome-gene-238.30-mRNA-1"
interpro_file = sys.argv[2]  # .tsv
gff_file = sys.argv[3]      #f"/wormg/4_maker/6_annotation/2_maker/elite/20250613_generate_gb_fasta_cleaned/genemark-CM021146.1-processed-gene-92.14-mRNA-1.gff"
protein_fasta = sys.argv[4]     #"./GCA_000002995.5_B_malayi-4.0_genomic.all.maker.proteins.fasta"
output_file = sys.argv[5]   #f"{dir_home}/{genome_name}/result/{target_id}_gene_domain.png"
mapping_file = "/wormg/20250829-nemamide_project/resources/domain_mapping.csv"
species_map_file = "/wormg/20250829-nemamide_project/resources/proteinID2species.txt"

# ==== 提取蛋白质序列 ====
protein_seq = None
for record in SeqIO.parse(protein_fasta, "fasta"):
    if record.id == target_id:
        protein_seq = record.seq
        break
if protein_seq is None:
    raise ValueError(f"❌ Protein {target_id} not found.")
print(f"✅ Extracted protein: {target_id} ({len(protein_seq)} aa)")

# ==== 读取物种名称 ====
species = "Unknown Species"
if os.path.exists(species_map_file):
    species_df = pd.read_csv(species_map_file, sep="\t", header=None, names=["Protein_ID", "Species"])
    match = species_df[species_df["Protein_ID"] == target_id]
    if not match.empty:
        species = match.iloc[0]["Species"]
print(f"✅ Species: {species}")

# ==== 提取基因CDS坐标 ====
cds_coords = []
strand = "+"
with open(gff_file) as gff:
    for line in gff:
        if line.startswith("#"): continue
        cols = line.strip().split("\t")
        if len(cols) < 9: continue
        if cols[2] == "CDS" and f"Parent={target_id}" in cols[8]:
            start, end = int(cols[3]), int(cols[4])
            cds_coords.append((start, end))
            strand = cols[6]
cds_coords = sorted(cds_coords, key=lambda x: x[0], reverse=(strand == "-"))
print(f"✅ CDS coordinates ({strand}): {cds_coords}")

# ==== 加载 InterProScan 结果 ====
domain_df = pd.read_csv(interpro_file, sep="\t", header=None)
domain_df = domain_df[domain_df[0] == target_id]
domain_df = domain_df.iloc[:, [0, 4, 6, 7, 11]]  # 动态列选取
domain_df.columns = ["Protein_ID", "Signature_Acc", "Start", "End", "InterPro_ID"]

# ==== 加载 domain_mapping.csv ====
domain_map = pd.read_csv(mapping_file)
domain_df = domain_df.merge(domain_map, how="left", left_on=["Signature_Acc", "InterPro_ID"], right_on=["Database_ID", "InterPro_ID"])
domain_df["Domain_Group"] = domain_df["Domain_Group"].fillna("Unclassified")

# ==== 配色方案 ====
domain_colors = {
    "KS": "#E41A1C",         # 红
    "AT": "#377EB8",         # 蓝
    "A": "#4DAF4A",          # 绿
    "DH": "#984EA3",         # 紫
    "C": "#FF7F00",          # 橙
    "KR": "#FFFF90",         # 浅黄
    "ACP/PCP": "grey",       # 灰
    "TE": "#F781BF",         # 粉
    "TR": "#8DA0CB",         # 蓝灰
    "eIF2A": "#A65628",      # 棕
    "NA": "#999999",         # 深灰
    "P450": "#B3DE69",       # 黄绿
    "Peptidase": "#FB9A99",  # 淡红
    "SDR": "#CAB2D6",        # 淡紫
    "Transporter": "#FFD92F",# 金黄
    "Others": "#CCCCCC",     # 银灰
    "Unclassified": "white"  # 白
}
domain_df["Color"] = domain_df["Domain_Group"].map(domain_colors)

# ==== CDS 累积映射 ====
cds_map = []
current_nt = 0
for start, end in cds_coords:
    length = end - start + 1
    cds_map.append((start, end, current_nt, current_nt + length - 1))
    current_nt += length

# ==== 映射 domain 到 gene（支持跨 CDS） ====
domain_nt_segments = []
for _, row in domain_df.iterrows():
    aa_start, aa_end = int(row["Start"]), int(row["End"])
    nt_start, nt_end = (aa_start - 1) * 3, (aa_end) * 3 - 1
    remaining_start, remaining_end = nt_start, nt_end
    for start, end, nt_s, nt_e in cds_map:
        if remaining_start > nt_e or remaining_end < nt_s:
            continue
        seg_start = max(remaining_start, nt_s)
        seg_end = min(remaining_end, nt_e)
        offset_start = seg_start - nt_s
        offset_end = seg_end - nt_s
        gene_start = start + offset_start if strand == "+" else end - offset_start
        gene_end = start + offset_end if strand == "+" else end - offset_end
        domain_nt_segments.append((min(gene_start, gene_end), max(gene_start, gene_end), row["Domain_Group"], row["Color"]))

# # ==== 蛋白黑线长度 ====
# protein_nt_length = len(protein_seq) * 3
# if strand == "+":
#     protein_start = cds_coords[0][0]
#     protein_end = protein_start + protein_nt_length - 1
# else:
#     protein_start = cds_coords[0][1]
#     protein_end = protein_start - protein_nt_length + 1
#     if protein_end > protein_start:
#         protein_start, protein_end = protein_end, protein_start
# ==== 蛋白黑线长度（根据实际 domain 范围）====
# 避免画得太短，确保覆盖所有 domain 区域
if domain_nt_segments:
    protein_start = min(start for start, end, _, _ in domain_nt_segments)
    protein_end = max(end for start, end, _, _ in domain_nt_segments)
else:
    # 如果没有 domain，回退使用所有 CDS 范围
    protein_start = min(start for start, _ in cds_coords)
    protein_end = max(end for _, end in cds_coords)

# 可选：黑线边缘 padding，防止 domain 紧贴端口（推荐）
pad = 10
if strand == "+":
    protein_start -= pad
    protein_end += pad
else:
    protein_start += pad
    protein_end -= pad
    if protein_end > protein_start:
        protein_start, protein_end = protein_end, protein_start
# ==== 绘图 ====
fig, ax = plt.subplots(figsize=(12, 3))
all_coords = cds_coords + [(start, end) for start, end, _, _ in domain_nt_segments]
min_pos = min(start for start, _ in all_coords) - 100
max_pos = max(end for _, end in all_coords) + 100

# ==== 画 gene CDS ====
gene_y = 0.6
ax.hlines(gene_y, cds_coords[0][0], cds_coords[-1][1], colors='black', linewidth=1.5, zorder=0)
for start, end in cds_coords:
    ax.add_patch(patches.Rectangle((start, gene_y - 0.05), end - start, 0.1, edgecolor='black', facecolor='gold', zorder=1))

# ==== 画 protein domain ====
prot_y = 0.3
ax.hlines(prot_y, protein_start, protein_end, colors='black', linewidth=1.2, zorder=0)
for start, end, group, color in domain_nt_segments:
    ax.add_patch(patches.Rectangle((start, prot_y - 0.05), end - start, 0.1, edgecolor='black', facecolor=color, zorder=2))

# ==== 方向反转 ====
if strand == "-":
    ax.set_xlim(max_pos, min_pos)
else:
    ax.set_xlim(min_pos, max_pos)

# ==== 标题 ====
ax.set_title(species, fontsize=14, fontweight='bold', pad=20)

ax.set_ylim(0, 1)
ax.axis('off')
plt.tight_layout()
plt.savefig(output_file, dpi=300)
plt.close()
print(f"\n✅ 图保存: {output_file} （strand: {strand}）")
