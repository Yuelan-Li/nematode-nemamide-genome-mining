#!/usr/bin/env python3 
import pandas as pd
import sys

# ==== 参数 ====
input_file = sys.argv[1]
output_file = sys.argv[2]
rule_file = "/wormg/20250829-nemamide_project/resources/merge_rules.txt"

# ==== InterProScan列 ====
columns = [
    "Protein_ID", "MD5", "Length", "Analysis", "Signature_Acc",
    "Signature_Desc", "Start", "End", "Score", "Status",
    "Date", "InterPro_ID", "Functional_Desc", "GO", "Pathway"
]

# ==== 读取输入文件 ====
df = pd.read_csv(input_file, sep="\t", names=columns, header=None, dtype=str)
df["Start"] = pd.to_numeric(df["Start"], errors="coerce")
df["End"] = pd.to_numeric(df["End"], errors="coerce")
df["Length"] = pd.to_numeric(df["Length"], errors="coerce")
df["Signature_Acc"] = df["Signature_Acc"].str.strip()

# ==== 删除长度超过800的 SSF56801 条目 ====
df = df[~((df["Signature_Acc"] == "SSF56801") & ((df["End"] - df["Start"]) > 650))].reset_index(drop=True)

# ==== 特例过滤 ====
df = df[~((df["Signature_Acc"] == "PS52004") & ((df["End"] - df["Start"]) > 600))].reset_index(drop=True)

# ==== 从文件读取合并规则并排序 ====
merge_rules = []
with open(rule_file, "r") as f:
    for idx, line in enumerate(f):
        if line.strip() and not line.startswith("#"):
            parts = line.strip().split("\t")
            if len(parts) == 2:
                key_str = parts[0].strip()
                value = parts[1].strip()
                key = tuple(key_str.split("+"))
                count = key_str.count("+")
                merge_rules.append((key, value, count, idx))

# ==== 排序规则 ====
merge_rules.sort(key=lambda x: (-x[2], x[3]))
merge_rules = [(k, v) for k, v, _, _ in merge_rules]

# ==== 写回排序后的规则 ====
with open(rule_file, "w") as f_out:
    for rule, domain_type in merge_rules:
        f_out.write(f"{'+'.join(rule)}\t{domain_type}\n")

# ==== 特例：不设长度限制的组合 ====
special_unlimited_rules = {
    "PS52004+cd00833+PF00109+PS00606+PF02801+PF02801+PF16197",
    "PS52004+PF00109+cd00833+PS00606+PF02801+PF22621+PF22621",
    "PS52004+PF00109+cd00833+PS00606+PF02801+PF22336"
}

# ==== 合并函数 ====
def merge_domains(group):
    merged = []
    used = set()
    group_sorted = group.sort_values(by=["Start", "End"]).reset_index()
    sigs = group_sorted["Signature_Acc"].tolist()

    DEFAULT_MAX_LEN = 800
    MAX_MERGE_DISTANCE = 300

    i = 0
    while i < len(sigs):
        matched = False
        for rule, domain_type in merge_rules:
            rlen = len(rule)
            if i + rlen > len(sigs):
                continue
            if tuple(sigs[i:i + rlen]) == rule:
                window = group_sorted.iloc[i:i + rlen]
                window_indices = window["index"].tolist()
                if any(idx in used for idx in window_indices):
                    continue

                start = window["Start"].min()
                end = window["End"].max()
                total_len = end - start
                rule_str = "+".join(rule)
                is_special = rule_str in special_unlimited_rules

                # ==== 特例规则 ====
                skip_max_gap_check = False

                # PF00668 + PF00668: 距离必须 ≤ 100
                if rule == ("PF00668", "PF00668"):
                    dist = abs(window.iloc[1]["Start"] - window.iloc[0]["End"])
                    if dist > 101:
                        continue

                # PF00501 + PF13193: 距离 ≤ 100，且跳过 max_gap 限制
                if rule == ("PF00501", "PF13193"):
                    dist = abs(window.iloc[1]["Start"] - window.iloc[0]["End"])
                    if dist <= 100:
                        skip_max_gap_check = True
                    else:
                        continue

                # 各类 domain 的 total_len 限制
                if domain_type == "C" and total_len > 550:
                    continue
                if domain_type == "KS" and total_len > 700:
                    continue
                if domain_type == "ACP/PCP" and total_len > 90:
                    continue

                # 非特例且不跳过 max_gap 检查时统一限制
                if not is_special and not skip_max_gap_check:
                    if total_len > DEFAULT_MAX_LEN:
                        continue
                    sorted_starts = window.sort_values("Start")["Start"].tolist()
                    sorted_ends = window.sort_values("End")["End"].tolist()
                    max_gap = sorted_starts[-1] - sorted_ends[0]
                    if max_gap > MAX_MERGE_DISTANCE:
                        continue

                # 合并条目
                merged_row = window.iloc[0].copy()
                merged_row["Start"] = start
                merged_row["End"] = end
                merged_row["Signature_Acc"] = rule_str
                merged_row["Signature_Desc"] = f"{domain_type} merged domain"
                merged.append(merged_row)
                used.update(window_indices)
                i += rlen
                matched = True
                break
        if not matched:
            i += 1

    remaining = group_sorted[~group_sorted["index"].isin(used)].drop(columns="index")
    merged_df = pd.DataFrame(merged) if merged else pd.DataFrame(columns=group.columns)
    result_df = pd.concat([merged_df, remaining], ignore_index=True)
    return result_df

# ==== 应用合并 ====
merged_df = df.groupby("Protein_ID", group_keys=False).apply(merge_domains)

# ==== 类型还原 ====
merged_df["Start"] = merged_df["Start"].astype("Int64")
merged_df["End"] = merged_df["End"].astype("Int64")
merged_df["Length"] = merged_df["Length"].astype("Int64")

# ==== 输出结果 ====
merged_df[columns].to_csv(output_file, sep="\t", index=False, header=False)
print(f"✅ Output written to {output_file}")
