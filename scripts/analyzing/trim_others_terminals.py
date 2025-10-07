#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Trim proteins by NON-Others protected window (strict "Others" column = column 15).
- 仅以第15列(0-based索引14)是否等于"Others"判定 Others/非Others（大小写不敏感）
- 脚本内部自动对每个蛋白的结构域按 Start(第7列)排序；不依赖输入TSV顺序
- 保护窗口：由非Others定义 [min(start_nonOthers), max(end_nonOthers)]；窗口内绝不裁
- N端：在窗口左侧找到“离窗口最近”的 Others（start < win_left 且 start 最大者），裁 [1 .. min(others.end, win_left-1)]
- C端：在窗口右侧找到“离窗口最近”的 Others（start > win_right 且 start 最小者），裁 [max(others.start, win_right+1) .. L]
- 仅各端裁一次；若双端冲突则回退为单端；仍冲突则不裁（conflict_noop）
- 仅对 --id-list 内的ID生效；修剪后长度 < --min-length 则回退原序列（too_short_noop）
"""

import argparse, sys
from collections import defaultdict

# ---------- I/O ----------
def read_id_set(path):
    s = set()
    with open(path, 'r', encoding='utf-8') as f:
        for line in f:
            x = line.strip()
            if x:
                s.add(x.split()[0])
    return s

def read_fasta(path):
    seqs = {}
    order = []
    with open(path, 'r') as f:
        cur_id, cur_seq = None, []
        for line in f:
            if line.startswith('>'):
                if cur_id is not None:
                    seqs[cur_id] = ''.join(cur_seq)
                    order.append(cur_id)
                cur_id = line[1:].strip().split()[0]
                cur_seq = []
            else:
                cur_seq.append(line.strip())
        if cur_id is not None:
            seqs[cur_id] = ''.join(cur_seq)
            order.append(cur_id)
    return seqs, order

def write_fasta(seqs_by_id, order, out_path):
    with open(out_path, 'w') as w:
        for pid in order:
            s = seqs_by_id[pid]
            w.write(f">{pid}\n")
            for i in range(0, len(s), 60):
                w.write(s[i:i+60] + "\n")

# ---------- TSV parsing (auto per-protein sort by Start) ----------
def parse_tsv_domains(tsv_path):
    """
    严格使用第15列(索引14)判断 Others；读取后按 Protein_ID 分组，并对每个蛋白按 Start(第7列,索引6)升序、End升序排序。
    返回: pid -> [(start, end, is_others)]
    """
    per_pid = defaultdict(list)
    with open(tsv_path, 'r', encoding='utf-8') as f:
        first = f.readline()
        if not first:
            return per_pid

        # 判断第一行是不是表头：看第7列能否转int；不能则视为表头，跳过
        def looks_like_header(line):
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 15:
                return False
            try:
                int(fields[6]); int(fields[7])
                return False
            except Exception:
                return True

        has_header = looks_like_header(first)
        if not has_header:
            # 第一行就是数据
            lines_iter = [first] + list(f)
        else:
            lines_iter = list(f)

        for line in lines_iter:
            if not line.strip() or line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 15:
                continue
            pid = fields[0].strip()
            try:
                st = int(fields[6]); en = int(fields[7])
            except Exception:
                continue
            if not (1 <= st <= en):
                continue
            col16 = fields[15].strip().lower()
            is_oth = (col16 == 'others')
            per_pid[pid].append((st, en, is_oth))

    # 每个蛋白内部排序（按 Start, End）
    for k in per_pid:
        per_pid[k].sort(key=lambda x: (x[0], x[1]))
    return per_pid

# ---------- helpers ----------
def protected_window(domains):
    """由非Others定义窗口；无非Others返回 (None, None)"""
    non = [(st,en) for (st,en,is_oth) in domains if not is_oth]
    if not non: return None, None
    return min(st for st,_ in non), max(en for _,en in non)

def nearest_others_before(domains, pos):
    """
    找到窗口左侧、离窗口最近的 Others：
    条件：start < pos；选择 start 最大的那一个
    返回 (st,en) 或 None
    """
    cand = None
    best_start = -1
    for (st,en,is_oth) in domains:
        if not is_oth:  # 只看 Others
            continue
        if st < pos and st > best_start:
            best_start = st
            cand = (st,en)
        if st >= pos:
            break  # 因为已按start排序，后面不会有更靠左的
    return cand

def nearest_others_after(domains, pos):
    """
    找到窗口右侧、离窗口最近的 Others：
    条件：start > pos；选择 start 最小的那一个
    返回 (st,en) 或 None
    """
    for (st,en,is_oth) in domains:
        if is_oth and st > pos:
            return (st,en)
    return None

# ---------- main ----------
def main():
    ap = argparse.ArgumentParser(description="Trim by NON-Others protected window (Others=column 15).")
    ap.add_argument('--fasta', required=True)
    ap.add_argument('--tsv', required=True)
    ap.add_argument('--id-list', required=True)
    ap.add_argument('--out-fasta', required=True)
    ap.add_argument('--log', default=None)
    ap.add_argument('--min-length', type=int, default=1)
    args = ap.parse_args()

    idset = read_id_set(args.id_list)
    seqs, order = read_fasta(args.fasta)
    dom_map = parse_tsv_domains(args.tsv)  # 内部已按每个蛋白 Start 排序

    out = {}
    report = []

    for pid in order:
        seq = seqs[pid]; L = len(seq)
        keepL, keepR = 0, L
        notes = []

        if pid not in idset:
            out[pid] = seq
            if args.log: report.append([pid, L, keepL, keepR, L, 'unchanged'])
            continue

        doms = dom_map.get(pid, [])
        if not doms:
            out[pid] = seq
            if args.log: report.append([pid, L, 0, L, L, 'unchanged(no_domains)'])
            continue

        winL, winR = protected_window(doms)
        if winL is None:
            out[pid] = seq
            if args.log: report.append([pid, L, 0, L, L, 'unchanged(no_nonothers)'])
            continue
        notes.append(f"window[{winL}-{winR}]")

        # N端：窗口左侧最近的 Others
        n_oth = nearest_others_before(doms, winL)
        if n_oth:
            stN, enN = n_oth
            cut_to = min(enN, winL - 1)           # 不跨窗
            if cut_to >= 1:
                keepL = max(keepL, min(cut_to, L))
                notes.append(f"Ntrim[1..{cut_to}]viaOthers({stN}-{enN})")

        # C端：窗口右侧最近的 Others
        c_oth = nearest_others_after(doms, winR)
        if c_oth:
            stC, enC = c_oth
            cut_from = max(stC, winR + 1)         # 不跨窗
            if cut_from <= L:
                keepR = min(keepR, max(cut_from - 1, 0))
                notes.append(f"Ctrim[{cut_from}..L]viaOthers({stC}-{enC})")

        # 规范 keepR（排他）
        if keepR < L:
            keepR = max(keepR, 0)
        else:
            keepR = L

        # 冲突回退
        if keepL >= keepR:
            rolled = False
            if n_oth:
                stN, enN = n_oth
                cut_to = min(enN, winL - 1)
                if cut_to >= 1:
                    keepL, keepR = min(cut_to, L), L
                    notes = [f"window[{winL}-{winR}]", f"Ntrim_only[1..{cut_to}]"]
                    rolled = True
            if (not rolled) and c_oth:
                stC, enC = c_oth
                cut_from = max(stC, winR + 1)
                if cut_from <= L:
                    keepL, keepR = 0, max(cut_from - 1, 0)
                    notes = [f"window[{winL}-{winR}]", f"Ctrim_only[{cut_from}..L]"]
                    rolled = True
            if not rolled:
                keepL, keepR = 0, L
                notes.append("conflict_noop")

        kept = seq[keepL:keepR]
        new_len = len(kept)
        if new_len < args.min_length:
            out[pid] = seq
            if args.log: report.append([pid, L, 0, L, L, 'too_short_noop'])
        else:
            out[pid] = kept
            if args.log:
                act = 'trimmed' if (keepL > 0 or keepR < L) else 'unchanged'
                act += '(' + ';'.join(notes) + ')'
                report.append([pid, L, keepL, keepR, new_len, act])

    write_fasta(out, [pid for pid in order if pid in out], args.out_fasta)

    if args.log:
        with open(args.log, 'w', encoding='utf-8') as w:
            w.write("Protein_ID\tOrigLen\tKeepStart(0b)\tKeepEnd(0b,excl)\tNewLen\tAction\n")
            for r in report:
                w.write("\t".join(map(str, r)) + "\n")

    print(f"[DONE] {args.out_fasta}")
    if args.log:
        print(f"[INFO] report => {args.log}")

if __name__ == '__main__':
    main()
