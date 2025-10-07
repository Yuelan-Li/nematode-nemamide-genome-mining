#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
bigscape_plot.py — Plot BiG-SCAPE .network as a graph (optionally color by .clustering)

Usage (最常用几种):
  # 1) 直接画，按相似度>=0.7过滤，输出PNG
  python3 bigscape_plot.py --network path/to/*.network --min-sim 0.7 -o out.png

  # 2) 加载 .clustering 给节点着色（按GCF）
  python3 bigscape_plot.py --network X.network --clustering X.clustering --min-sim 0.7 -o out.png

  # 3) 只画最大连通子图 + k-core(>=3) + 每个节点保留Top-10条边
  python3 bigscape_plot.py --network X.network --min-sim 0.6 --largest --kcore 3 --top-edges 10 -o out.png

  # 4) 关注某个cluster的1跳邻域
  python3 bigscape_plot.py --network X.network --focus "GCA_xxx_region001" --radius 1 --min-sim 0.65 -o out.png

  # 5) 输出高分辨矢量
  python3 bigscape_plot.py --network X.network --min-sim 0.7 -o out.svg

依赖:
  pip install pandas networkx matplotlib

输入列自适配:
  - 优先找 similarity 列；
  - 否则用 1 - adj_distance；
  - 否则用 1 - raw_distance；
  - 都没有则权重=1.0。
"""

import argparse, sys, math, random
from pathlib import Path
import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt

def read_network(net_path: Path):
    # 读TSV，自动识别分隔
    try:
        df = pd.read_csv(net_path, sep="\t", dtype=str)
    except Exception:
        df = pd.read_csv(net_path, sep=None, engine="python", dtype=str)
    if df.shape[1] < 2:
        raise ValueError("Network file must have at least two columns (cluster IDs).")

    cols = [c.lower() for c in df.columns]
    # 猜测两列cluster名
    cand = []
    for c in df.columns:
        cl = c.lower()
        if "cluster" in cl or "region" in cl or "clust" in cl or cl in ("gcf_a", "gcf_b"):
            cand.append(c)
    if len(cand) >= 2:
        n1, n2 = cand[0], cand[1]
    else:
        # 退化：取前两列
        n1, n2 = df.columns[0], df.columns[1]

    # 相似度
    sim_col = None
    for k in ["similarity", "sim", "edge_similarity"]:
        if k in cols:
            sim_col = df.columns[cols.index(k)]
            break

    def to_float_safe(x):
        try:
            return float(x)
        except Exception:
            return float("nan")

    if sim_col is None:
        # 距离 -> 相似度
        adj_col = df.columns[cols.index("adj_distance")] if "adj_distance" in cols else None
        raw_col = df.columns[cols.index("raw_distance")] if "raw_distance" in cols else None
        if adj_col is not None:
            df["__similarity__"] = 1.0 - df[adj_col].astype(float)
            sim_col = "__similarity__"
        elif raw_col is not None:
            df["__similarity__"] = 1.0 - df[raw_col].astype(float)
            sim_col = "__similarity__"
        else:
            df["__similarity__"] = 1.0
            sim_col = "__similarity__"
    else:
        df["__similarity__"] = df[sim_col].apply(to_float_safe)

    # 清理 NA 和自环
    df = df[[n1, n2, "__similarity__"]].rename(columns={n1:"u", n2:"v", "__similarity__":"sim"})
    df = df.dropna(subset=["u","v"]).query("u != v")
    return df

def read_clustering(clu_path: Path):
    """
    读取 .clustering，容忍不同格式。常见是两列：cluster \t gcf_id
    也有可能是多列或无表头，脚本会尽量猜测：
      - 若某列含 'gcf' 字样，取为GCF列；否则取最后一列为GCF列。
    返回: dict(cluster -> GCF)
    """
    df = pd.read_csv(clu_path, sep="\t", header=None, dtype=str)
    df = df.dropna(how="all")
    # 尝试识别 cluster 列：含 "region" 或 "cluster" 的优先
    cluster_col = None
    for i, c in enumerate(df.columns):
        colvals = df[c].astype(str)
        if colvals.str.contains("region", case=False, na=False).any() or \
           colvals.str.contains("cluster", case=False, na=False).any():
            cluster_col = c; break
    if cluster_col is None:
        cluster_col = df.columns[0]
    # GCF列
    gcf_col = None
    for i, c in enumerate(df.columns):
        colvals = df[c].astype(str)
        if colvals.str.contains("gcf", case=False, na=False).any():
            gcf_col = c; break
    if gcf_col is None:
        gcf_col = df.columns[-1]
    m = {}
    for _, r in df.iterrows():
        cl = str(r[cluster_col]).strip()
        g  = str(r[gcf_col]).strip()
        if cl and cl != "nan":
            m[cl] = g
    return m

def limit_top_edges_per_node(df_edges: pd.DataFrame, top_n: int):
    # 对每个节点，按相似度取Top-N边；保留并集
    if top_n <= 0: 
        return df_edges
    df_sorted = df_edges.sort_values("sim", ascending=False)
    keep = set()
    for col in ["u","v"]:
        grp = df_sorted.groupby(col, sort=False).head(top_n)
        keep.update(map(tuple, grp[["u","v"]].itertuples(index=False, name=None)))
        keep.update(map(lambda x:(x[1],x[0]), grp[["u","v"]].itertuples(index=False, name=None)))
    mask = df_edges.apply(lambda r: (r["u"], r["v"]) in keep or (r["v"], r["u"]) in keep, axis=1)
    return df_edges[mask]

def build_graph(df_edges: pd.DataFrame):
    G = nx.Graph()
    for _, r in df_edges.iterrows():
        u, v, w = r["u"], r["v"], float(r["sim"])
        if math.isnan(w): 
            continue
        # 边权=相似度
        if G.has_edge(u,v):
            # 保留最大相似度
            if w > G[u][v].get("weight", 0):
                G[u][v]["weight"] = w
        else:
            G.add_edge(u, v, weight=w)
    return G

def subgraph_focus(G, focus, radius):
    if focus not in G:
        return nx.Graph()
    nodes = set([focus])
    frontier = {focus}
    for _ in range(radius):
        nbrs = set()
        for n in frontier:
            nbrs.update(G.neighbors(n))
        nodes.update(nbrs)
        frontier = nbrs
    return G.subgraph(nodes).copy()

def largest_component(G):
    if G.number_of_nodes() == 0:
        return G
    comps = sorted(nx.connected_components(G), key=len, reverse=True)
    return G.subgraph(comps[0]).copy()

def apply_kcore(G, k):
    if k <= 0 or G.number_of_nodes() == 0:
        return G
    try:
        return nx.k_core(G, k)
    except Exception:
        return G

def choose_layout(G, layout, seed=13):
    if G.number_of_nodes() == 0:
        return {}
    if layout == "kamada":
        return nx.kamada_kawai_layout(G, weight="weight")
    # 默认 spring（FR）
    return nx.spring_layout(G, weight="weight", seed=seed, k=1.0/math.sqrt(max(G.number_of_nodes(), 1)))

def scale_series_to_range(s, lo, hi, eps=1e-9):
    s = pd.Series(s, dtype=float)
    mn, mx = s.min(), s.max()
    if math.isfinite(mn) and math.isfinite(mx) and mx - mn > eps:
        return lo + (s - mn) * (hi - lo) / (mx - mn)
    else:
        return pd.Series([ (lo+hi)/2.0 ] * len(s), index=s.index)

def color_by_groups(nodes, groups):
    # groups: dict node->group_id; 输出: 每个节点的颜色索引（int）与 group->color 映射
    # 为了简单起见，用一个固定的调色板循环
    palette = [
        "#1f77b4","#ff7f0e","#2ca02c","#d62728","#9467bd",
        "#8c564b","#e377c2","#7f7f7f","#bcbd22","#17becf"
    ]
    gids = []
    uniq = {}
    for n in nodes:
        g = groups.get(n, None)
        if g not in uniq:
            uniq[g] = len(uniq)
        gids.append(uniq[g])
    colors = [palette[i % len(palette)] for i in gids]
    legend = {}
    for g, idx in uniq.items():
        legend[g if g is not None else "unassigned"] = palette[idx % len(palette)]
    return colors, legend

def main():
    ap = argparse.ArgumentParser(description="Plot BiG-SCAPE .network as a graph")
    ap.add_argument("--network", required=True, type=str, help=".network file (TSV)")
    ap.add_argument("--clustering", type=str, default=None, help=".clustering file (optional)")
    ap.add_argument("--min-sim", type=float, default=0.0, help="Keep edges with similarity >= this")
    ap.add_argument("--top-edges", type=int, default=0, help="Per node keep top-N strongest edges (0=off)")
    ap.add_argument("--largest", action="store_true", help="Keep only largest connected component")
    ap.add_argument("--kcore", type=int, default=0, help="Take k-core subgraph (0=off)")
    ap.add_argument("--layout", type=str, default="spring", choices=["spring","kamada"], help="Layout algorithm")
    ap.add_argument("--focus", type=str, default=None, help="Focus on a given cluster id")
    ap.add_argument("--radius", type=int, default=1, help="Neighborhood radius for --focus (hops)")
    ap.add_argument("--node-size", type=str, default="degree", choices=["degree","betweenness","constant"], help="Node size metric")
    ap.add_argument("--edge-alpha", type=float, default=0.5, help="Edge transparency (0-1)")
    ap.add_argument("--label", action="store_true", help="Draw node labels")
    ap.add_argument("-o","--output", required=True, type=str, help="Output image (.png/.svg/.pdf)")
    ap.add_argument("--stats-prefix", type=str, default=None, help="Prefix to write node/edge stats TSV")
    args = ap.parse_args()

    net_path = Path(args.network)
    if not net_path.exists():
        print(f"ERR: network file not found: {net_path}", file=sys.stderr); sys.exit(2)

    # 1) 读网络 & 过滤
    df = read_network(net_path)
    df = df[df["sim"].astype(float) >= float(args.min_sim)].copy()
    if args.top_edges > 0:
        df = limit_top_edges_per_node(df, args.top_edges)

    # 2) 建图
    G = build_graph(df)

    # 3) 选择子图
    if args.focus:
        G = subgraph_focus(G, args.focus, max(0, args.radius))
    if args.largest:
        G = largest_component(G)
    if args.kcore and args.kcore > 0:
        G = apply_kcore(G, args.kcore)

    if G.number_of_nodes() == 0:
        print("No nodes left after filtering.", file=sys.stderr)
        sys.exit(0)

    # 4) 节点分组着色（优先clustering，否则用社区检测）
    group_map = {}
    if args.clustering:
        clu_path = Path(args.clustering)
        if not clu_path.exists():
            print(f"WARN: clustering file not found: {clu_path}", file=sys.stderr)
        else:
            group_map = read_clustering(clu_path)
    if not group_map:
        try:
            comms = nx.algorithms.community.greedy_modularity_communities(G, weight="weight")
            for i, cset in enumerate(comms):
                for n in cset:
                    group_map[n] = f"comm_{i+1}"
        except Exception:
            group_map = {n: "comm_1" for n in G.nodes()}

    node_colors, legend_map = color_by_groups(list(G.nodes()), group_map)

    # 5) 节点大小
    if args.node_size == "degree":
        metric = dict(G.degree())
    elif args.node_size == "betweenness":
        metric = nx.betweenness_centrality(G, weight="weight", normalized=True)
    else:
        metric = {n: 1.0 for n in G.nodes()}
    sizes = scale_series_to_range(pd.Series(metric), 80, 800).reindex(G.nodes()).tolist()

    # 6) 布局
    pos = choose_layout(G, args.layout)

    # 7) 边样式：按相似度映射线宽
    w_series = pd.Series({(u,v): d.get("weight",1.0) for u,v,d in G.edges(data=True)})
    widths = scale_series_to_range(w_series, 0.5, 4.0).tolist()

    # 8) 画图
    plt.figure(figsize=(12, 10))
    nx.draw_networkx_edges(G, pos, alpha=args.edge_alpha, width=widths)
    nx.draw_networkx_nodes(G, pos, node_size=sizes, node_color=node_colors, linewidths=0.5, edgecolors="#333333")
    if args.label:
        nx.draw_networkx_labels(G, pos, font_size=6)

    # 9) 图例（最多显示前10组，避免过长）
    if legend_map:
        import matplotlib.patches as mpatches
        patches = []
        for i, (gname, col) in enumerate(list(legend_map.items())[:10]):
            patches.append(mpatches.Patch(color=col, label=str(gname)))
        if patches:
            plt.legend(handles=patches, loc="best", fontsize=8, frameon=False)

    plt.axis("off")
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout()
    plt.savefig(out, dpi=300)
    print(f"[WRITE] {out}")

    # 10) 可选：输出节点/边统计
    if args.stats_prefix:
        pref = Path(args.stats_prefix)
        # 节点表
        nd = pd.DataFrame({
            "node": list(G.nodes()),
            "group": [group_map.get(n, "") for n in G.nodes()],
            "degree": [G.degree(n) for n in G.nodes()],
            "betweenness": [metric[n] if args.node_size=="betweenness" else nx.betweenness_centrality(G).get(n, float('nan')) for n in G.nodes()],
        }).sort_values(["group","degree"], ascending=[True, False])
        nd.to_csv(f"{pref}.nodes.tsv", sep="\t", index=False)
        # 边表
        ed = []
        for u, v, d in G.edges(data=True):
            ed.append({"u":u, "v":v, "similarity": d.get("weight", float('nan'))})
        pd.DataFrame(ed).sort_values("similarity", ascending=False).to_csv(f"{pref}.edges.tsv", sep="\t", index=False)
        print(f"[WRITE] {pref}.nodes.tsv / {pref}.edges.tsv")

if __name__ == "__main__":
    main()
