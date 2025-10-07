#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table); library(ape); library(ggplot2)
  library(ggtree); library(ggtreeExtra); library(ggnewscale)
  library(cowplot)
})
source("src/R/fig_bootstrap.R")  # 统一配置/路径/保存

# ================= CLI & 配置 =================
args <- commandArgs(trailingOnly = TRUE)
tre_file  <- ifelse(length(args) >= 1, args[1], DIR_PAPER_DATA("18SNemaBase.tre"))
map_file  <- ifelse(length(args) >= 2, args[2], DIR_PAPER_DATA("id2genus.txt"))
anno_file <- ifelse(length(args) >= 3, args[3], DIR_PAPER_DATA("genus_annotation_file.txt"))
out_dir   <- ifelse(length(args) >= 4, args[4], DIR_PAPER_DATA("tree_semicircle_run"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) message(sprintf(...))

# ================= 工具函数 =================
as_single_tree <- function(tr){
  if (inherits(tr, "multiPhylo")) tr[[ which.max(sapply(tr, Ntip)) ]] else tr
}
pat_av <- "([A-Za-z]{1,2}[A-Za-z0-9_]+\\.[0-9]+)"
extract_keys <- function(lbl){
  first <- sub(" .*","",lbl); first <- gsub("^[\"']|[\"']$","",first)
  key1 <- sub(";.*$","",first)
  key2 <- sub("_Eukaryota$","",key1,ignore.case=TRUE)
  key3 <- ifelse(grepl("^[A-Za-z]{1,2}[A-Za-z0-9_]+\\.[0-9]+\\.[0-9]+$", key2),
                 sub("\\.[0-9]+$","",key2), key2)
  key4 <- ifelse(grepl(pat_av,lbl), sub(paste0("^.*?",pat_av,".*$"),"\\1",lbl), NA_character_)
  data.table(key1=key1,key2=key2,key3=key3,key4=key4)
}
norm_yn <- function(x){
  y <- trimws(as.character(x)); y[y==""|is.na(y)] <- "Unknown"
  y <- ifelse(grepl("^y(es)?$",y,TRUE),"Yes", ifelse(grepl("^no?$",y,TRUE),"No","Unknown"))
  factor(y, levels=c("Yes","No","Unknown"))
}
.norm_key <- function(x){
  x <- trimws(as.character(x)); x[is.na(x)] <- ""
  x <- gsub("[\u00A0\u200B\u200C\u200D\uFEFF]", "", x, perl=TRUE)
  tolower(gsub("[^a-z]+", "", x, perl=TRUE))
}
std_str <- function(x){
  x <- gsub("[\u00A0\u200B\u200C\u200D\uFEFF]", "", x, perl=TRUE)  # 去不可见空白
  trimws(gsub("\\s+", " ", x))                                     # 合并空格
}
# Suborder 强规范
norm_suborder <- function(x){
  s <- std_str(x)
  map <- c(
    desmodorina  = "Desmodorina",
    monhysterina = "Monhysterina",
    plectina     = "Plectina",
    rhabditina   = "Rhabditina",
    spirurina    = "Spirurina",
    tylenchina   = "Tylenchina"
  )
  out <- unname(map[tolower(s)])
  out[is.na(out) | out==""] <- "Others"
  factor(out, levels=c("Desmodorina","Monhysterina","Plectina","Rhabditina","Spirurina","Tylenchina","Others"))
}

# 修复版“岛屿填补”
adjust_suborder_islands <- function(order_labels, df, max_run = 100,
                                    levels_keep = c("Desmodorina","Monhysterina","Plectina",
                                                    "Rhabditina","Spirurina","Tylenchina","Others"),
                                    fill_strategy = c("both_same","longer_block")) {
  fill_strategy <- match.arg(fill_strategy)
  s <- as.character(df$Suborder[match(order_labels, df$Genus)])
  s[is.na(s) | s==""] <- "Others"
  OTH <- c("Others","NA_suborder","Unknown")
  n <- length(s)
  if (n == 0L) {
    out <- factor(s, levels = levels_keep); names(out) <- order_labels; return(out)
  }
  lshift <- function(x, k){ if ((k <- k %% length(x)) == 0) x else c(x[(k+1):length(x)], x[1:k]) }
  rshift <- function(x, k){ if ((k <- k %% length(x)) == 0) x else c(x[(length(x)-k+1):length(x)], x[1:(length(x)-k)]) }
  start_idx <- which(!(s %in% OTH))[1]; if (is.na(start_idx)) start_idx <- 1
  s_rot <- lshift(s, start_idx - 1)

  r <- rle(s_rot); m <- length(r$values)
  if (m >= 2 && r$values[1] %in% OTH && r$values[m] %in% OTH) {
    r$lengths[m] <- r$lengths[m] + r$lengths[1]
    r$values  <- r$values[-1]
    r$lengths <- r$lengths[-1]
    m <- m - 1
  }

  dbg <- data.table(Genus=character(), from=character(), to=character(),
                    left_val=character(), right_val=character(),
                    left_len=integer(), right_len=integer())

  for (k in seq_len(m)) {
    if (r$values[k] %in% OTH && r$lengths[k] <= max_run) {
      lk <- if (k==1) m else k-1
      rk <- if (k==m) 1 else k+1
      left_val  <- r$values[lk]; right_val <- r$values[rk]
      left_len  <- r$lengths[lk]; right_len <- r$lengths[rk]
      if (!(left_val %in% OTH) && !(right_val %in% OTH)) {
        target <- NA_character_
        if (fill_strategy == "both_same") {
          if (identical(left_val, right_val)) target <- left_val
        } else {
          if (left_len > right_len) target <- left_val
          else if (right_len > left_len) target <- right_val
        }
        if (!is.na(target)) {
          dbg <- rbind(dbg, data.table(
            Genus = NA_character_, from = r$values[k], to = target,
            left_val = left_val, right_val = right_val,
            left_len = left_len, right_len = right_len
          ))
          r$values[k] <- target
        }
      }
    }
  }

  s_filled <- inverse.rle(r)
  s_new <- rshift(s_filled, start_idx - 1)
  out <- factor(s_new, levels = levels_keep); names(out) <- order_labels

  if (nrow(dbg)) {
    chg_idx <- which(s != s_new)
    if (length(chg_idx)) {
      dbg_genus <- order_labels[chg_idx]
      dbg$Genus[seq_len(min(nrow(dbg), length(dbg_genus)))] <- dbg_genus[seq_len(min(nrow(dbg), length(dbg_genus)))]
    }
  }
  attr(out, "debug") <- dbg
  return(out)
}

# ================= 读树 & 强制删除 =================
phy0 <- read.tree(tre_file); phy0 <- as_single_tree(phy0)
tip_raw  <- phy0$tip.label
keys_all <- extract_keys(tip_raw)

bad_raw <- c(
  "KU531722.1.1603_Eukaryota","AY593927.1.1719_Eukaryota","AJ966513.1.1756_Eukaryota",
  "AY552971.1.1601_Eukaryota","KJ636343.1.1710_Eukaryota","KJ636356.1.1710_Eukaryota",
  "AY284839.1.1715_Eukaryota","AY284838.1.1713_Eukaryota","AY593955.1.1693_Eukaryota",
  "KU180669.1.1723_Eukaryota", "KJ636341.1.1697_Eukaryota","FJ040449.1.1697_Eukaryota"
)
bad_raw <- gsub("^>\\s*", "", bad_raw)
bad_keys <- extract_keys(bad_raw)
drop_idx <- which(
  tip_raw %in% bad_raw |
    keys_all$key1 %in% bad_keys$key1 |
    keys_all$key2 %in% bad_keys$key2 |
    keys_all$key3 %in% bad_keys$key3 |
    (!is.na(keys_all$key4) & keys_all$key4 %in% bad_keys$key4)
)
if (length(drop_idx)) {
  fwrite(data.table(tip_raw=tip_raw[drop_idx]),
         file.path(out_dir,"dropped_tips_by_explicit_ids.tsv"), sep="\t")
  phy0 <- keep.tip(phy0, setdiff(seq_along(tip_raw), drop_idx))
  tip_raw  <- phy0$tip.label
  keys_all <- extract_keys(tip_raw)
  msg("[INFO] Force-dropped %d explicit tips; tips now: %d", length(drop_idx), Ntip(phy0))
} else {
  msg("[INFO] No explicit tips matched for dropping.")
}

# ================= 读映射 =================
id2g <- fread(map_file, header=FALSE, sep="\t", col.names=c("Key","Genus"))
id2g[, c("Key","Genus") := .(std_str(Key), std_str(Genus))]
acc2genus <- setNames(id2g$Genus, id2g$Key)
id2g[, accver := ifelse(grepl(pat_av, Key), sub(paste0("^.*?",pat_av,".*$"), "\\1", Key), NA_character_)]
id2g_av <- id2g[!is.na(accver) & accver!="" & !duplicated(accver)]
accver2genus <- setNames(id2g_av$Genus, id2g_av$accver)

# 每属代表
rep_tbl <- id2g[, .SD[1L], by=Genus][, .(Genus, rep_key=Key)]
rep_tbl[, rep_accver := ifelse(grepl(pat_av, rep_key),
                               sub(paste0("^.*?",pat_av,".*$"),"\\1",rep_key), NA_character_)]

# label → Genus
hit_genus <- rep(NA_character_, length(tip_raw))
for (k in c("key1","key2","key3")){
  todo <- which(is.na(hit_genus)); if (!length(todo)) break
  cand <- acc2genus[keys_all[[k]][todo]]; ok <- !is.na(cand) & nzchar(cand)
  hit_genus[todo[ok]] <- unname(cand[ok])
}
todo <- which(is.na(hit_genus))
if (length(todo)){
  cand <- accver2genus[keys_all$key4[todo]]; ok <- !is.na(cand) & nzchar(cand)
  hit_genus[todo[ok]] <- unname(cand[ok])
}
msg("[INFO] Mapping hit: %d/%d (%.2f%%); unique genus (pre)=%d",
    sum(!is.na(hit_genus)), length(hit_genus), 100*mean(!is.na(hit_genus)),
    data.table(g=hit_genus[!is.na(hit_genus)])[, uniqueN(g)])
keep_idx <- which(!is.na(hit_genus))
phy1 <- keep.tip(phy0, keep_idx)
keys_keep  <- keys_all[keep_idx,]
genus_keep <- hit_genus[keep_idx]
id_keep    <- tip_raw[keep_idx]

# 每属只留一个代表 tip
dt <- data.table(idx=seq_along(genus_keep),
                 Genus=genus_keep, TipID=id_keep,
                 key1=keys_keep$key1, key2=keys_keep$key2,
                 key3=keys_keep$key3, key4=keys_keep$key4)
dt <- merge(dt, rep_tbl, by="Genus", all.x=TRUE, sort=FALSE)
dt[, hit_rep := ( (!is.na(rep_key) & (key1==rep_key | key2==rep_key | key3==rep_key)) |
                  (!is.na(rep_accver) & !is.na(key4) & key4==rep_accver) )]
pick_idx <- dt[, {sel <- idx[which(hit_rep)]; if (length(sel)) sel[1L] else idx[1L]}, by=Genus]$V1
pick_idx <- sort(pick_idx)
phy <- keep.tip(phy1, pick_idx)
phy$tip.label <- dt$Genus[pick_idx]
msg("[INFO] Tips after genus-dedup: %d", Ntip(phy))

# ================= 注释 =================
anno <- fread(anno_file, sep="\t", header=TRUE, quote="")
setnames(anno, make.names(names(anno)))
need_cols <- c("Genus","NCBI.genomes","Nemamide","Highest.Busco.Annotation.Score","Subclass")
miss <- setdiff(need_cols, names(anno)); if (length(miss)>0) stop(paste("[ERR] 注释表缺列:", paste(miss,collapse=", ")))
anno[, Genus := std_str(Genus)]
if ("Suborder" %in% names(anno)) anno[, Suborder := std_str(Suborder)]
anno[, `NCBI.genomes` := norm_yn(`NCBI.genomes`)]
anno[, Nemamide := norm_yn(Nemamide)]
anno[, `Highest.Busco.Annotation.Score` := as.numeric(sub("%","", `Highest.Busco.Annotation.Score`))]
anno[, Subclass := ifelse(is.na(Subclass)|Subclass=="","Unknown",Subclass)]
anno[, Subclass := factor(Subclass)]
anno_pick <- merge(data.table(Genus=phy$tip.label), anno, by="Genus", all.x=TRUE, sort=FALSE)

# 删除非目标类群
bad_subclasses_raw <- c("Agaricomycetidae","Pterygota","NA_subclass","Neopterygii","Digenea")
bad_keys <- unique(.norm_key(bad_subclasses_raw))
if ("nasubclass" %in% bad_keys) bad_keys <- unique(c(bad_keys, "unknown", ""))
sub_keys  <- .norm_key(anno_pick$Subclass)
drop_mask <- (sub_keys %in% bad_keys)
if ("Suborder" %in% names(anno_pick)) {
  ord_keys  <- .norm_key(anno_pick$Suborder)
  drop_mask <- drop_mask | (ord_keys %in% bad_keys)
}
if (any(drop_mask)) {
  suborder_col <- if ("Suborder" %in% names(anno_pick)) anno_pick$Suborder else rep(NA_character_, nrow(anno_pick))
  fwrite(data.table(Genus=anno_pick$Genus[drop_mask],
                    Subclass=anno_pick$Subclass[drop_mask],
                    Suborder=suborder_col[drop_mask]),
         file.path(out_dir, "dropped_by_subclass.tsv"), sep="\t")
  keep_idx2 <- which(!drop_mask)
  phy       <- keep.tip(phy, keep_idx2)
  anno_pick <- anno_pick[keep_idx2]
  msg("[INFO] Dropped %d tips by subclass filter; Tips now: %d", sum(drop_mask), Ntip(phy))
} else {
  msg("[INFO] No tips matched subclass filter; Tips: %d", Ntip(phy))
}
fwrite(anno_pick[, .N, by=.(Subclass)][order(-N)],
       file.path(out_dir, "subclass_left.tsv"), sep="\t")

# ================= 颜色与环数据 =================
pal_subc_3 <- c(Chromadoria="#1F77B4", Enoplia="#2CA02C", Dorylaimia="#D62728")
pal_nema   <- c(Yes="#FFD400", No="#000000")
suborder_levels_fixed <- c("Desmodorina","Monhysterina","Plectina","Rhabditina","Spirurina","Tylenchina","Others")
pal_suborder <- c(Desmodorina="#7B1FA2", Monhysterina="#FBC02D", Plectina="#db6516ff",
                  Rhabditina="#D32F2F", Spirurina="#1976D2", Tylenchina="#388E3C", Others="#BDBDBD")
pal_assembly <- c("Complete Genome"="#1f78b4","Chromosome"="#33a02c","Scaffold"="#ff7f00","Contig"="#6a3d9a")
.norm_assembly <- function(x){
  x <- trimws(as.character(x)); x[is.na(x)] <- "Complete Genome"
  x <- sub("\\s*\\d+\\.*\\s*$", "", x); x[x==""] <- "Complete Genome"; x
}
assembly_raw  <- if ("Assembly.Level" %in% names(anno_pick)) anno_pick$Assembly.Level else NA_character_
assembly_norm <- factor(.norm_assembly(assembly_raw), levels = names(pal_assembly))
nemamide_vec <- as.character(anno_pick$Nemamide)
nemamide_vec[is.na(nemamide_vec) | nemamide_vec=="Unknown"] <- "No"
nemamide_fac <- factor(nemamide_vec, levels=c("Yes","No"))

# 核心数据表
df_ring <- data.table(
  Genus    = phy$tip.label,
  Subclass = droplevels(anno_pick$Subclass),
  Suborder = norm_suborder(if ("Suborder" %in% names(anno_pick)) anno_pick$Suborder else NA),
  Nemamide = nemamide_fac,
  BUSCO    = as.numeric(anno_pick$`Highest.Busco.Annotation.Score`),
  Assembly = assembly_norm
)
df_ring[is.na(BUSCO), BUSCO := 0]
df_ring[, BUSCO := pmin(pmax(BUSCO, 0), 100)]

# ================= 基底树（取圆周顺序） =================
p_base <- ggtree(phy, layout="fan", open.angle=180, size=0.15) +
  theme(plot.margin = margin(10, 10, 10, 10))
tip_tbl <- p_base$data[p_base$data$isTip, c("label","angle","y")]
ord <- tip_tbl$label[order(ifelse(is.na(tip_tbl$angle), tip_tbl$y, tip_tbl$angle))]

# ================= “小岛填补” → Suborder_vis =================
FILL_SUBORDER_ISLANDS <- TRUE
MAX_ISLAND_SIZE <- 100
if (FILL_SUBORDER_ISLANDS) {
  filled <- adjust_suborder_islands(
    order_labels = ord, df = df_ring, max_run = MAX_ISLAND_SIZE,
    levels_keep = suborder_levels_fixed, fill_strategy = "both_same"
  )
  df_ring[, Suborder_vis := as.character(Suborder)]
  df_ring[match(names(filled), Genus), Suborder_vis := as.character(filled)]
  df_ring[, Suborder_vis := factor(Suborder_vis, levels = suborder_levels_fixed)]
  dbg <- attr(filled, "debug")
  if (is.null(dbg)) dbg <- data.table(Genus=character(), from=character(), to=character(),
                                      left_val=character(), right_val=character(),
                                      left_len=integer(), right_len=integer())
  fwrite(dbg, file.path(out_dir, "debug_island_fills.tsv"), sep="\t")
} else {
  df_ring[, Suborder_vis := Suborder]
  fwrite(data.table(), file.path(out_dir, "debug_island_fills.tsv"), sep="\t")
}
diff_tbl <- df_ring[as.character(Suborder) != as.character(Suborder_vis),
                    .(Genus,
                      Suborder_raw = as.character(Suborder),
                      Suborder_vis = as.character(Suborder_vis))]
fwrite(diff_tbl, file.path(out_dir, "debug_suborder_changed_by_fill.tsv"), sep="\t")

# ================= 绘图：先环后树 =================
p <- p_base +
  geom_fruit(geom=geom_tile, data=df_ring,
             mapping=aes(y=Genus, x=1, fill=Subclass),
             width=0.95, pwidth=0.14, offset=-0.50,
             alpha=0.70, show.legend=FALSE) +
  scale_fill_manual(values = pal_subc_3) +
  ggnewscale::new_scale_fill() +
  geom_fruit(
    geom=geom_tile, data=df_ring,
    mapping=aes(y=Genus, x=1, fill=Nemamide),
    width=0.06, pwidth=0.06, offset=0.4,
    alpha=0.90, color="black", linewidth=0.10, show.legend=FALSE
  ) + scale_fill_manual(values = pal_nema, breaks=c("Yes","No")) +
  ggnewscale::new_scale_fill() +
  geom_fruit(
    geom=geom_tile, data=df_ring,
    mapping=aes(y=Genus, x=1, fill=Suborder_vis),
    width=0.06, pwidth=0.06, offset=-0.115,
    alpha=0.80, show.legend=FALSE
  ) + scale_fill_manual(values = pal_suborder, na.translate=FALSE) +
  ggnewscale::new_scale_fill() +
  geom_fruit(
    geom=geom_col, data=df_ring,
    mapping=aes(y=Genus, x=BUSCO, fill=Assembly),
    orientation="y",
    pwidth=0.12, offset=0.1,
    color="black", linewidth=0.10, show.legend=FALSE,
    axis.params=list(
      axis="x",
      nbreak=5,
      text=c("0%","25%","50%","75%","100%"),
      text.size=0.75,
      hjust=0.5, vjust=1.0,
      tick.length=0.8, tick.size=0.2, tick.colour="black",
      line.size=0.2, line.colour="black"
    ),
    grid.params=list(linetype="dashed", colour="gray75", size=0.2, nbreak=5)
  ) + scale_fill_manual(values = pal_assembly) +
  geom_tree(size=0.2, colour="black")

# ================= 仅对三个属添加亮黄色形状（无文字） =================
YELLOW <- "#FFD400"

# 取树上的 tip 坐标
tip_xy <- as.data.table(p_base$data)[isTip == TRUE, .(label, x, y)]

# 目标属（含 Caenorahbditis 的容错拼写）
targets <- c("Caenorhabditis","Caenorahbditis","Pristionchus","Steinernema")
tip_sel <- tip_xy[label %in% intersect(tip_xy$label, targets)]

# 形状映射：Caenorhabditis=+ (3), Pristionchus=× (4), Steinernema=八角星(8)
shape_map <- c("Caenorhabditis"=3, "Caenorahbditis"=3,
               "Pristionchus"=4, "Steinernema"=8)
tip_sel[, shp := shape_map[label]]

# 画点（无文字），尺寸为之前的一半 ~1.3
if (nrow(tip_sel)) {
  p <- p + geom_point(
    data = tip_sel,
    aes(x = x, y = y),
    shape  = tip_sel$shp,
    size   = 0.75,
    colour = "#db0d63d2",
    stroke = 0.35,
    inherit.aes = FALSE
  )
}

# 输出核查清单
fwrite(tip_sel[, .(Genus=label, shape_code=shp)],
       file.path(out_dir, "markers_specific_genera.tsv"), sep="\t")

# ================= 图例 =================
create_legend <- function(title, colors, labels) {
  df <- data.frame(category = factor(labels, levels = labels), value = 1:length(labels))
  p_leg <- ggplot(df, aes(x = category, y = value, fill = category)) +
    geom_col(show.legend = TRUE) +
    scale_fill_manual(values = setNames(colors, labels), name = title) +
    theme_void() +
    theme(legend.position = "right",
          legend.title = element_text(size = 9),
          legend.text  = element_text(size = 8),
          legend.key.size = unit(0.25, "cm"),
          legend.margin   = margin(2,2,2,2))
  return(get_legend(p_leg))
}
leg_subclass <- create_legend("Subclass",
                              c("#1F77B4","#2CA02C","#D62728"),
                              c("Chromadoria","Enoplia","Dorylaimia"))
leg_suborder <- create_legend("Suborder", pal_suborder, names(pal_suborder))
leg_nema     <- create_legend("Nemamide potential", c("#FFD400","#000000"), c("+","-"))
leg_assembly <- create_legend("Assembly Level",
                              c("#1f78b4","#33a02c","#ff7f00","#6a3d9a"),
                              c("Complete Genome","Chromosome","Scaffold","Contig"))

# 为三种形状单独做 legend（亮黄）
create_shape_legend <- function(title, color = YELLOW, size = 2) {
  ord <- c("Caenorhabditis","Pristionchus","Steinernema")
  df  <- data.frame(category = factor(ord, levels = ord), value = 1)
  gg  <- ggplot(df, aes(x = category, y = value, shape = category)) +
    geom_point(size = size, colour = color, show.legend = TRUE) +
    scale_shape_manual(values = c(
      Caenorhabditis = 3,   # +
      Pristionchus   = 4,   # ×
      Steinernema    = 8    # 八角星
    ), name = title) +
    theme_void() +
    theme(legend.position = "right",
          legend.title    = element_text(size = 9),
          legend.text     = element_text(size = 8),
          legend.key.size = unit(0.25, "cm"),
          legend.margin   = margin(2,2,2,2))
  get_legend(gg)
}
leg_markers <- create_shape_legend("Highlighted genera", color = "#db0d63d2", size = 2)

# 合并图例（把 markers 放最后）
combined_legend <- plot_grid(leg_subclass, leg_suborder, leg_nema, leg_assembly, leg_markers,
                             ncol=1, align="v", rel_heights=c(1,1,1,1.2,0.8))
final_plot <- plot_grid(p, combined_legend, ncol=2, rel_widths=c(3.2, 1))

# ================= 输出 =================
fwrite(data.table(Genus=phy$tip.label), file.path(out_dir,"genus_used_in_plot.tsv"), sep="\t")
picked <- merge(data.table(Genus=phy$tip.label), rep_tbl, by="Genus", all.x=TRUE, sort=FALSE)
fwrite(picked, file.path(out_dir,"picked_repkey_per_genus.tsv"), sep="\t")

save_fig(final_plot, "Fig_2_nemamide_distribution_semicircle_tree",
         width=28, height=18, units="cm")
msg("[OK] Saved. Tips=%d; Unique genus=%d", Ntip(phy), data.table(g=phy$tip.label)[, uniqueN(g)])
