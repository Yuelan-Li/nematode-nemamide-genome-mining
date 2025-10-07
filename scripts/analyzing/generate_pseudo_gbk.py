#!/usr/bin/env python3
import sys
import pandas as pd
from pathlib import Path
from collections import defaultdict
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation

# ==== 参数检查 ====
if len(sys.argv) != 6:
    print("Usage: python generate_pseudo_gbk_debug.py <pair_file.tsv> <pks_fasta> <nrps_fasta> <pks_annotation.tsv> <nrps_annotation.tsv>")
    sys.exit(1)

pair_file = sys.argv[1]
pks_fasta = sys.argv[2]
nrps_fasta = sys.argv[3]
pks_anno = sys.argv[4]
nrps_anno = sys.argv[5]
domain_map_file = "/wormg/script/domain_mapping.csv"  # 写死路径

output_dir = Path("pseudo_bgc_gbk")
output_dir.mkdir(exist_ok=True)

# ==== 清理 FASTA ID ====
def clean_fasta_ids(records):
    for record in records:
        record.id = record.id.split()[0]
        record.name = record.id
        record.description = ""
        yield record

pks_seqs = SeqIO.to_dict(clean_fasta_ids(SeqIO.parse(pks_fasta, "fasta")))
nrps_seqs = SeqIO.to_dict(clean_fasta_ids(SeqIO.parse(nrps_fasta, "fasta")))

# ==== 读取结构域注释 ====
def load_domains(tsv_file, domain_map_file):
    col_names = ["ProteinID", "MD5", "Length", "Source", "DomainID", "Description", "Start", "End"]
    df = pd.read_csv(tsv_file, sep="\t", header=None, usecols=range(8), names=col_names)
    domain_map = pd.read_csv(domain_map_file)
    id2group = dict(zip(domain_map["Database_ID"], domain_map["Domain_Group"].fillna("Other")))
    df["DomainGroup"] = df["DomainID"].map(lambda x: id2group.get(x, "Other"))
    df = df.dropna(subset=["Start", "End"])
    return df

pks_df = load_domains(pks_anno, domain_map_file)
nrps_df = load_domains(nrps_anno, domain_map_file)

# ==== 主处理 ====
df = pd.read_csv(pair_file, sep="\t")
genome_counters = defaultdict(int)
debug_log = []

for _, row in df.iterrows():
    genome = row["genome_name"]
    pks_id = str(row["PKS_ID"]).strip() if pd.notna(row["PKS_ID"]) else ""
    nrps_id = str(row["NRPS_ID"]).strip() if pd.notna(row["NRPS_ID"]) else ""
    organism = str(row["species"]).replace("_", " ")
    region_id = str(genome_counters[genome] + 1).zfill(3)

    features = []
    offset = [1]  # 用 list 包装，使可在内部修改
    orphan_cds = []

    def add_cds_block(pid, seqs, domains, label):
        if pid not in seqs:
            return
        seq = seqs[pid].seq
        cds_end = offset[0] + len(seq) * 3 - 1
        cds_feature = SeqFeature(FeatureLocation(offset[0], cds_end), type="CDS", qualifiers={
            "locus_tag": pid, "product": label, "translation": str(seq)
        })
        features.append(SeqFeature(FeatureLocation(offset[0], cds_end), type="gene", qualifiers={"locus_tag": pid}))
        features.append(SeqFeature(FeatureLocation(offset[0], cds_end), type="mRNA", qualifiers={"locus_tag": pid}))
        features.append(cds_feature)

        domain_rows = domains[domains["ProteinID"] == pid]
        if domain_rows.empty:
            orphan_cds.append(pid)
        for _, d in domain_rows.iterrows():
            dom_start = offset[0] + int(d["Start"]) - 1
            dom_end = offset[0] + int(d["End"]) - 1
            dom_feature = SeqFeature(FeatureLocation(dom_start, dom_end, strand=1), type="PFAM_domain", qualifiers={
                "locus_tag": pid,
                "product": label,
                "aSDomain": d["DomainGroup"],
                "db_xref": d["DomainID"],
                "translation": str(seq[int(d["Start"]) - 1:int(d["End"])]).strip()
            })
            features.append(dom_feature)

        offset[0] = cds_end + 100

    add_cds_block(pks_id, pks_seqs, pks_df, "PKS")
    add_cds_block(nrps_id, nrps_seqs, nrps_df, "NRPS")

    total_len = offset[0] + 100
    fake_dna = Seq("N" * total_len)
    record = SeqRecord(fake_dna,
        id=f"{genome}_region{region_id}",
        name="synthetic",
        description="",
        annotations={"molecule_type": "DNA", "source": organism, "organism": organism}
    )
    record.features = features
    genome_dir = output_dir / genome
    genome_dir.mkdir(exist_ok=True)
    out_path = genome_dir / f"{genome}_region{region_id}.gbk"
    SeqIO.write(record, out_path, "genbank")
    genome_counters[genome] += 1

    debug_log.append({
        "genome": genome,
        "region": region_id,
        "pks_id": pks_id,
        "nrps_id": nrps_id,
        "pks_has_seq": pks_id in pks_seqs,
        "nrps_has_seq": nrps_id in nrps_seqs,
        "pks_has_domain": not pks_df[pks_df["ProteinID"] == pks_id].empty,
        "nrps_has_domain": not nrps_df[nrps_df["ProteinID"] == nrps_id].empty,
        "orphan_cds": ";".join(orphan_cds)
    })

# ==== 输出 debug 表 ====
pd.DataFrame(debug_log).to_csv("bigscape_debug_summary.tsv", sep="\t", index=False)
print("✅ 所有伪BGC .gbk 生成完成，调试表输出为 bigscape_debug_summary.tsv")
