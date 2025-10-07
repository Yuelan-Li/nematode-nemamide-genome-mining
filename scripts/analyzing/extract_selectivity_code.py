#!/usr/bin/env python3
# 提取 A-domain 指定位点（10位/34位），并可对“坏位点”做就近替换修复
from Bio import AlignIO
import pandas as pd
import argparse, re, sys, os, math
from collections import Counter

# ===== 物种/属映射（保持你的路径）=====
species_map_file = "/wormg/script/proteinID2species.txt"
genus_map_file   = "/wormg/script/proteinID2genus.txt"

# ===== 预设位点集合（按 GrsA 残基编号）=====
STACHELHAUS10 = [235, 236, 239, 278, 299, 301, 322, 330, 331, 517]
POCKET34_GRSA = [
    229, 230, 235, 236, 239, 240, 241, 243, 244,
    260, 261, 265, 266, 268, 269, 270, 271,
    278, 279, 282, 285,
    299, 301, 304,
    322, 323, 324, 326,
    330, 331,
    517, 518, 519, 521
]  # 34

def load_two_col_map(path, col1, col2):
    try:
        df = pd.read_csv(path, sep="\t", header=None, names=[col1, col2],
                         usecols=[0,1], comment="#", dtype=str,
                         on_bad_lines="skip", engine="python")
    except TypeError:
        df = pd.read_csv(path, sep="\t", header=None, names=[col1, col2],
                         usecols=[0,1], comment="#", dtype=str, engine="python")
    df[col1] = df[col1].astype(str).str.strip()
    df[col2] = df[col2].astype(str).str.strip()
    df = df[(df[col1] != "") & (df[col2] != "")]
    df = df.drop_duplicates(subset=[col1], keep="last")
    return df

def parse_sites_text(txt):
    toks = re.split(r"[,\s]+", txt.strip())
    out = []
    for t in toks:
        if not t: continue
        if not t.isdigit():
            raise ValueError(f"非法位点号: {t}")
        out.append(int(t))
    if not out: raise ValueError("未解析到任何位点号")
    return sorted(set(out))

def load_sites_file(path):
    if not os.path.exists(path):
        raise FileNotFoundError(f"找不到位点文件: {path}")
    lines = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"): continue
            lines.append(s)
    return parse_sites_text(" ".join(lines))

def gap_frac_for_col(aln, col_idx):
    n = len(aln)
    gaps = 0
    for rec in aln:
        if str(rec.seq[col_idx]) == "-":
            gaps += 1
    return gaps / n if n > 0 else 1.0

def entropy_non_gap(aln, col_idx):
    cnt = Counter()
    for rec in aln:
        c = str(rec.seq[col_idx])
        if c != "-":
            cnt[c] += 1
    total = sum(cnt.values())
    if total == 0: return 0.0
    H = 0.0
    for v in cnt.values():
        p = v/total
        H -= p*math.log(p)
    return H  # nats

def main():
    parser = argparse.ArgumentParser(
        description="按 GrsA 残基编号提取 A-domain 位点（10/34可选），支持就近替换修复坏位点"
    )
    parser.add_argument("--alignment_file", required=True, help="FASTA 多序列对齐（含 GrsA）")
    parser.add_argument("--output_file", required=True, help="输出 CSV")
    parser.add_argument("--template_id", default="GrsA", help="模板 ID 关键词（默认 GrsA）")
    parser.add_argument("--preset", choices=["10","34"], default="34", help="位点预设：10 或 34（默认34）")
    parser.add_argument("--sites_file", default=None,
                        help="自定义位点清单（按 GrsA 残基编号；逗号/空格/换行均可），会覆盖 --preset")
    # —— 新增：坏位点就近修复控制 —— #
    parser.add_argument("--repair_missing", type=int, default=1,
                        help="对映射不到/缺口过大的位点进行就近替换（1=开，0=关，默认开）")
    parser.add_argument("--slide_window", type=int, default=3,
                        help="就近替换窗口（模板编号 ±window，默认3）")
    parser.add_argument("--gap_max", type=float, default=0.25,
                        help="允许的最大缺口率（超过则尝试替换；默认0.25）")
    args = parser.parse_args()

    aln = AlignIO.read(args.alignment_file, "fasta")

    # 物种/属映射（和你原逻辑一致）
    species_df = load_two_col_map(species_map_file, "Protein_ID", "Species")
    genus_df   = load_two_col_map(genus_map_file,   "Protein_ID", "Genus")
    species_map = dict(zip(species_df["Protein_ID"], species_df["Species"]))
    genus_map   = dict(zip(genus_df["Protein_ID"],   genus_df["Genus"]))

    # 选位点集合
    if args.sites_file:
        selectivity_sites = load_sites_file(args.sites_file)
    else:
        selectivity_sites = STACHELHAUS10 if args.preset == "10" else POCKET34_GRSA

    # 找模板
    ref_record = next((r for r in aln if args.template_id in r.id), None)
    if not ref_record:
        raise ValueError(f"❌ 找不到模板序列（ID需包含 '{args.template_id}'）")
    ref_seq = str(ref_record.seq)

    # 模板“非gap计数” -> 对齐列 映射（与你原脚本一致）
    ref_pos_map = {}
    aa_count = 0
    for i, aa in enumerate(ref_seq):  # i: 0-based 对齐列
        if aa != "-":
            aa_count += 1
            if aa_count not in ref_pos_map:
                ref_pos_map[aa_count] = i
    max_tpl = aa_count

    # —— 就近修复（可选）——
    used_sites = []      # 最终使用的“模板编号”列表（可被替换）
    site_to_col = {}     # 模板编号 -> 对齐列
    replacements = []    # 记录替换日志

    for s in selectivity_sites:
        cand_tpl = None
        cand_col = None

        # 1) 先看本位点能否映射 & 缺口是否可接受
        col = ref_pos_map.get(s, None)
        if col is not None:
            gp = gap_frac_for_col(aln, col)
            if gp <= args.gap_max or args.repair_missing == 0:
                cand_tpl, cand_col = s, col

        # 2) 需要修复：在模板编号±window里找“缺口小、信息量高”的邻近位点
        if cand_col is None and args.repair_missing == 1:
            best_tpl, best_col, best_score = None, None, -1e9
            for d in range(1, args.slide_window + 1):
                for t in (s - d, s + d):
                    if t < 1 or t > max_tpl: continue
                    c = ref_pos_map.get(t, None)
                    if c is None: continue
                    gp = gap_frac_for_col(aln, c)
                    if gp > args.gap_max: continue
                    # 用“熵”衡量多样性（简单稳健）
                    sc = entropy_non_gap(aln, c)
                    # 轻微偏好更近的列
                    sc = sc - 1e-6 * d
                    if sc > best_score:
                        best_tpl, best_col, best_score = t, c, sc
            if best_col is not None:
                cand_tpl, cand_col = best_tpl, best_col
                replacements.append((s, best_tpl))

        # 3) 兜底：还是找不到，就保留原位点，用 'X'（和你原逻辑一致）
        if cand_col is None:
            # 记个 None，后面导出会写 'X'
            used_sites.append(s)
            site_to_col[s] = None
        else:
            used_sites.append(cand_tpl)
            site_to_col[cand_tpl] = cand_col
            if cand_tpl != s:
                sys.stderr.write(f"↪︎ 替换位点 {s} → {cand_tpl} （就近修复）\n")

    # 注意：表头用“最终实际使用的模板编号”（去重且按出现顺序）
    used_sites_unique = []
    seen = set()
    for u in used_sites:
        if u not in seen:
            used_sites_unique.append(u)
            seen.add(u)

    # 导出
    output_lines = []
    included_unmatched = 0
    regex = re.compile(r"^(PKS|NRPS)_(.+)_(A\d+)_\d+-\d+_")

    for record in aln:
        full_id = record.id
        seq_str = str(record.seq)

        m = regex.match(full_id)
        if m:
            protein_id = m.group(2)
            label = m.group(3)
            species = species_map.get(protein_id, "Unknown_species")
            genus   = genus_map.get(protein_id,   "Unknown_genus")
        else:
            protein_id = None
            label = ""
            species = ""
            genus   = ""
            included_unmatched += 1

        row_vals = []
        for s in used_sites_unique:
            col = site_to_col.get(s, None)
            if col is None:
                aa = "X"
            else:
                aa = seq_str[col] if col < len(seq_str) else "-"
            row_vals.append(aa)

        output_lines.append(",".join([full_id, species, genus, label] + row_vals))

    with open(args.output_file, "w") as f:
        f.write("Full_ID,Species,Genus,Label," + ",".join(map(str, used_sites_unique)) + "\n")
        for line in output_lines:
            f.write(line + "\n")

    print(f"✅ 已输出 {len(output_lines)} 条记录 → {args.output_file}")
    if replacements:
        rep_s = ", ".join([f"{a}->{b}" for a,b in replacements])
        print(f"ℹ️ 就近替换的位点: {rep_s}")
    # 提示那些仍为 X 的位点（如果有）
    still_x = [s for s in used_sites_unique if site_to_col.get(s) is None]
    if still_x:
        print(f"⚠️ 这些位点在当前对齐映射不到（已用 'X'）：{still_x}")
    if included_unmatched > 0:
        print(f"ℹ️ 未匹配正则但已写出：{included_unmatched} 条（Species/Genus/Label 为空）。")

if __name__ == "__main__":
    main()
