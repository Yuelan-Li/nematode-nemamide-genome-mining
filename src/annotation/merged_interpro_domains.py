#!/usr/bin/env python3
import pandas as pd
import sys
import os

print("current path=" + os.getcwd())

# ==== 参数 ====
if len(sys.argv) != 5:
    sys.exit("Usage: python3 merge_corrected_domains.py <td_file> <gene3d_file> <superf_file> <output_file>")

td_file = sys.argv[1]
gene3d_file = sys.argv[2]
superf_file = sys.argv[3]
output_file = sys.argv[4]
mapping_file = "/wormg/20250829-nemamide_project/resources/domain_mapping.csv"

# ==== InterProScan列 ====
columns = [
    "Protein_ID", "MD5", "Length", "Analysis", "Signature_Acc",
    "Signature_Desc", "Start", "End", "Score", "Status",
    "Date", "InterPro_ID", "Functional_Desc", "GO", "Pathway"
]

# ==== 读取数据 ====
td = pd.read_csv(td_file, sep="\t", names=columns, dtype=str)
gene3d = pd.read_csv(gene3d_file, sep="\t", names=columns, dtype=str)
superf = pd.read_csv(superf_file, sep="\t", names=columns, dtype=str)
domain_map = pd.read_csv(mapping_file, dtype=str)

# ==== 类型转换 ====
for df in [td, gene3d, superf]:
    df["Start"] = pd.to_numeric(df["Start"], errors="coerce")
    df["End"] = pd.to_numeric(df["End"], errors="coerce")
    df["Length"] = pd.to_numeric(df["Length"], errors="coerce")

# ==== 添加 Domain_Group ====
def assign_group(df):
    df = df.copy()
    df["_merge_key"] = df["Signature_Acc"].fillna("") + "|" + df["InterPro_ID"].fillna("")
    domain_map["_merge_key"] = domain_map["Database_ID"].fillna("") + "|" + domain_map["InterPro_ID"].fillna("")
    df = df.merge(domain_map[["_merge_key", "Domain_Group"]], on="_merge_key", how="left")

    unmatched = df["Domain_Group"].isna()
    if unmatched.any():
        fallback_map = domain_map[["Database_ID", "Domain_Group"]].drop_duplicates()
        fallback = df.loc[unmatched, ["Signature_Acc"]].merge(
            fallback_map, left_on="Signature_Acc", right_on="Database_ID", how="left"
        )
        df.loc[unmatched, "Domain_Group"] = fallback["Domain_Group"].values

    df["Group"] = df["Domain_Group"].fillna("Others")
    return df.drop(columns=["_merge_key", "Domain_Group"])

td = assign_group(td)
gene3d = assign_group(gene3d)
gene3d = gene3d[gene3d["Group"].isin(["TE", "DH", "KR"])]
gene3d_te = gene3d[gene3d["Group"] == "TE"]
gene3d_te = gene3d_te.sort_values(["Protein_ID", "End"]).drop_duplicates("Protein_ID", keep="last")
gene3d_te = gene3d_te[gene3d_te["Start"] > gene3d_te["Length"] * (2 / 3)]
gene3d_others = gene3d[gene3d["Group"].isin(["DH", "KR", "AT"])]
gene3d = pd.concat([gene3d_te, gene3d_others], ignore_index=True)

superf = assign_group(superf)
superf = superf[~superf["Group"].isin(["TE", "ACP/PCP"])]

# ==== 添加来源标签 ====
td["Source"] = "td"
gene3d["Source"] = "gene3d"
superf["Source"] = "superf"

# ==== 合并全部结构域 ====
all_domains = pd.concat([td, gene3d, superf], ignore_index=True)
priority = {"td": 1, "superf": 2, "gene3d": 3}
all_domains["Priority"] = all_domains["Source"].map(priority)

# ==== 新增：处理 KR+TR 合并特例 ====
def handle_kr_tr_merge(df):
    kr = df[df["Group"] == "KR"]
    tr = df[df["Group"] == "TR"]
    merged = []
    remove_indices = set()

    for pid in set(kr["Protein_ID"]) & set(tr["Protein_ID"]):
        kr_sub = kr[kr["Protein_ID"] == pid]
        tr_sub = tr[tr["Protein_ID"] == pid]

        for i, row_kr in kr_sub.iterrows():
            for j, row_tr in tr_sub.iterrows():
                overlap_start = max(row_kr["Start"], row_tr["Start"])
                overlap_end = min(row_kr["End"], row_tr["End"])
                overlap_len = max(0, overlap_end - overlap_start + 1)
                len_kr = row_kr["End"] - row_kr["Start"] + 1
                len_tr = row_tr["End"] - row_tr["Start"] + 1
                ratio = max(overlap_len / len_kr, overlap_len / len_tr)

                if ratio >= 0.5:
                    new_row = row_kr if row_kr["Priority"] <= row_tr["Priority"] else row_tr
                    new_row = new_row.copy()
                    new_row["Start"] = min(row_kr["Start"], row_tr["Start"])
                    new_row["End"] = max(row_kr["End"], row_tr["End"])
                    new_row["Group"] = "TR"
                    merged.append(new_row)
                    remove_indices.update([i, j])
                    break  # 一对合并后，跳出内层循环

    # 移除已合并的 KR 和 TR
    df = df.drop(index=remove_indices)
    df = pd.concat([df, pd.DataFrame(merged)], ignore_index=True)
    return df

all_domains = handle_kr_tr_merge(all_domains)

# ==== 主合并逻辑 ====
def merge_and_filter(df):
    MERGE_GAP = 100
    DEFAULT_MAX_LEN = 600
    SPECIAL_LEN = {"C": 600, "KS": 700}
    result = []

    for (prot, group), group_df in df.groupby(["Protein_ID", "Group"]):
        group_df = group_df.sort_values("Start").reset_index(drop=True)
        used = [False] * len(group_df)

        if group == "ACP/PCP":
            for i, row in group_df.iterrows():
                result.append(row.copy())
            continue

        full_prot_df = df[df["Protein_ID"] == prot]
        max_allowed_len = SPECIAL_LEN.get(group, DEFAULT_MAX_LEN)

        for i, row in group_df.iterrows():
            if used[i]:
                continue

            overlapping = [i]
            start_i = row["Start"]
            end_i = row["End"]
            group_i = row["Group"]

            for j in range(i+1, len(group_df)):
                if used[j]:
                    continue
                row_j = group_df.loc[j]
                group_j = row_j["Group"]

                overlap_start = max(start_i, row_j["Start"])
                overlap_end = min(end_i, row_j["End"])
                overlap_len = max(0, overlap_end - overlap_start + 1)
                len_i = end_i - start_i + 1
                len_j = row_j["End"] - row_j["Start"] + 1
                overlap_ratio = max(overlap_len / len_i, overlap_len / len_j)

                same_group = group_i == group_j
                different_source = row["Source"] != row_j["Source"]
                overlap = not (row_j["Start"] > end_i or row_j["End"] < start_i)
                gap_ok = row_j["Start"] <= end_i + MERGE_GAP and row_j["End"] >= start_i - MERGE_GAP
                merged_len = max(end_i, row_j["End"]) - min(start_i, row_j["Start"]) + 1

                merge_region_start = min(start_i, row_j["Start"])
                merge_region_end = max(end_i, row_j["End"])
                interferers = full_prot_df[
                    (full_prot_df["Start"] > merge_region_start) &
                    (full_prot_df["End"] < merge_region_end) &
                    (~full_prot_df["Group"].isin([group_i, group_j]))
                ]
                has_interference = not interferers.empty

                is_special_case = set([group_i, group_j]) == set(["KR", "TR"]) and overlap_ratio >= 0.5

                if same_group and overlap:
                    overlapping.append(j)
                    start_i = min(start_i, row_j["Start"])
                    end_i = max(end_i, row_j["End"])
                elif (
                    (gap_ok and merged_len <= max_allowed_len and different_source and not has_interference)
                    or is_special_case
                ):
                    overlapping.append(j)
                    start_i = min(start_i, row_j["Start"])
                    end_i = max(end_i, row_j["End"])

            merged_rows = group_df.loc[overlapping]
            top_row = merged_rows.sort_values("Priority").iloc[0].copy()
            top_row["Start"] = start_i
            top_row["End"] = end_i

            merged_groups = set(merged_rows["Group"])
            if merged_groups == set(["KR", "TR"]):
                top_row["Group"] = "TR"

            result.append(top_row)
            for j in overlapping:
                used[j] = True

    return pd.DataFrame(result)

merged_final = merge_and_filter(all_domains)

# ==== 输出 ====
merged_final.to_csv(output_file, sep="\t", index=False, header=False)
