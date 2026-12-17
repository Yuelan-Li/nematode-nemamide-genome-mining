# src/R/fig_bootstrap.R
# 作用：
# 1) 读取 fig_config.yml，统一目录/命名/导出格式
# 2) 提供 DIR_*() 路径助手、read_tsv_s()/write_tsv_s() 安全 IO
# 3) 提供 theme_paper() 与 save_fig()（自动追加时间戳后缀）
# 4) 支持 SEED 可为数字或字符串（名字会自动转成整数）

suppressPackageStartupMessages({
  library(yaml)
  library(fs)
  library(readr)
  library(ggplot2)
})

# ---------- 小工具 ----------
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

.dir_ensure <- function(p) {
  if (!fs::dir_exists(p)) fs::dir_create(p, recurse = TRUE)
  invisible(p)
}

ppath <- function(..., base = ".") fs::path(base, ...)

# ---------- 读取配置 ----------
CFG_PATH <- "fig_config.yml"
if (!file.exists(CFG_PATH)) stop("找不到配置文件：", CFG_PATH)
CFG <- yaml::read_yaml(CFG_PATH)

# 路径 getter
DIR_DATA        <- function(...) ppath(CFG$DATA_DIR,        ..., base=".")
DIR_RESULTS     <- function(...) ppath(CFG$RESULTS_DIR,     ..., base=".")
DIR_PAPER       <- function(...) ppath(CFG$PAPER_DIR,       ..., base=".")
DIR_PAPER_DATA  <- function(...) ppath(CFG$PAPER_DATA_DIR,  ..., base=".")
DIR_R_FIG       <- function(...) ppath(CFG$R_FIG_DIR,       ..., base=".")
DIR_FINAL_FIG   <- function(...) ppath(CFG$FINAL_FIG_DIR,   ..., base=".")

# 确保输出目录存在
.dir_ensure(DIR_R_FIG())

# ---------- 随机种子（数字或字符串） ----------
.to_int_seed <- function(x) {
  if (is.numeric(x)) return(as.integer(x[1]))
  if (is.character(x) && length(x) == 1) {
    # 优先用 digest::digest 生成稳定哈希；无该包则退化为简易哈希
    if (requireNamespace("digest", quietly = TRUE)) {
      h <- digest::digest(x, algo = "xxhash64", serialize = FALSE)
      # 取前 12 个十六进制转整数
      return(as.integer(strtoi(substr(h, 1, 12), base = 16L)))
    } else {
      # 简易哈希（不依赖额外包）
      vals <- utf8ToInt(x)
      s <- 0L
      for (i in seq_along(vals)) s <- bitwXor(s, as.integer(vals[i] * (i + 7919L)))
      return(abs(s))
    }
  }
  NA_integer_
}

if (!is.null(CFG$SEED)) {
  seed_val <- .to_int_seed(CFG$SEED)
  if (!is.na(seed_val)) set.seed(seed_val)
}

# ---------- IO 包装 ----------
.read_missing_action <- function(path) {
  if (isTRUE(CFG$STOP_ON_MISSING_INPUT)) {
    stop("文件不存在：", path)
  } else {
    warning("文件不存在：", path)
  }
}

read_tsv_s <- function(path, ...) {
  if (!fs::file_exists(path)) .read_missing_action(path)
  readr::read_tsv(path, show_col_types = FALSE, ...)
}

write_tsv_s <- function(df, path, ...) {
  .dir_ensure(fs::path_dir(path))
  readr::write_tsv(df, path, ...)
}

# 可选：列名校验（在生成 paper_data 时用）
require_cols <- function(df, cols) {
  if (isTRUE(CFG$CHECK_REQUIRED_COLUMNS)) {
    miss <- setdiff(cols, colnames(df))
    if (length(miss)) stop("缺少必要列：", paste(miss, collapse = ", "))
  }
  invisible(TRUE)
}

# ---------- 主题 ----------
theme_paper <- function() {
  base_size <- CFG$THEME_BASE_SIZE %||% 10
  fam <- CFG$FONT_FAMILY %||% ""
  ggplot2::theme_bw(base_size = base_size, base_family = fam) +
    ggplot2::theme(legend.position = "bottom")
}

# ---------- 命名与导出 ----------
.now_suffix <- function() format(Sys.time(), "%Y%m%d-%H%M") # 到分钟
.build_name <- function(name) {
  prefix <- CFG$FIGNAME_PREFIX %||% ""
  suffix <- CFG$FIGNAME_SUFFIX %||% ""
  suffix <- gsub("\\{TIMESTAMP\\}", .now_suffix(), suffix)
  paste0(prefix, name, suffix)
}

fig_path <- function(name, ext = c("svg","pdf","png")) {
  ext <- match.arg(ext)
  fs::path(DIR_R_FIG(), paste0(name, ".", ext))
}

# 说明：
# - width/height/units：如果你在脚本里不填，就完全交给 ggsave 默认（你可以自行指定）
# - exts：默认读取配置里的 EXPORT_EXTS
save_fig <- function(p, name,
                     exts = NULL,
                     dpi = NULL,
                     width = NULL, height = NULL, units = "cm") {
  .dir_ensure(DIR_R_FIG())
  name2 <- .build_name(name)
  exts <- exts %||% CFG$EXPORT_EXTS %||% c("svg","pdf")
  dpi  <- dpi  %||% CFG$DEFAULT_DPI %||% 300

  # 统一主题（不强推，可在外部先 + theme_paper()）
  # p <- p + theme_paper()

  for (e in exts) {
    out <- fig_path(name2, e)
    ggplot2::ggsave(
      filename = out, plot = p,
      width = width, height = height, units = units,
      dpi = dpi, limitsize = FALSE
    )
    message("Saved: ", out)
  }
  invisible(TRUE)
}

