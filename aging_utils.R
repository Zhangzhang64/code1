aging_bind <- function(dfs) {
  dfs <- Filter(Negate(is.null), dfs)
  for (cc in unique(unlist(lapply(dfs, names)))) {
    xs <- Filter(Negate(is.null), lapply(dfs, `[[`, cc))
    is_chr <- vapply(xs, is.character, logical(1)); is_na <- vapply(xs, function(x) all(is.na(x)), logical(1))
    if (any(is_chr[!is_na]) && !all(is_chr[!is_na])) {
      message("⚠️ 列 ", cc, " 在不同部分里类型不同（字符/数值），统一转为字符")
      dfs <- lapply(dfs, function(d) { if (!is.null(d[[cc]])) d[[cc]] <- as.character(haven::zap_labels(d[[cc]])); d })
      next
    }
    labs <- Filter(Negate(is.null), lapply(xs, attr, "labels"))
    if (length(unique(labs)) > 1) {
      all_l <- unlist(unname(labs)); all_l <- all_l[!is.na(all_l)]
      keep <- all_l[!duplicated(all_l)]; keep <- setNames(as.numeric(keep), names(keep))
      norm <- function(s) tolower(gsub("[^[:alnum:]]", "", s))
      diff <- unique(all_l[vapply(seq_along(all_l), function(i) norm(names(all_l)[i]) != norm(names(keep)[keep == all_l[i]]), logical(1))])
      if (length(diff)) message("⚠️ 列 ", cc, " 编码 ", paste(diff, collapse = ","), " 在各部分的标签文字不同，已保留第一部分的标签，请核对各波问卷是否同义")
      lbl <- attr(xs[[1]], "label"); keep <- sort(keep)
      dfs <- lapply(dfs, function(d) { if (!is.null(d[[cc]]) && is.numeric(d[[cc]]))
        d[[cc]] <- haven::labelled(as.numeric(d[[cc]]), labels = keep, label = lbl); d })
    }
  }
  dplyr::bind_rows(dfs)
}

aging_merge <- function(x, y, by, type = c("left", "inner", "full")) {
  type <- match.arg(type)
  for (k in by) if (class(x[[k]])[1] != class(y[[k]])[1]) {
    fix <- function(v) if (is.numeric(v)) .num_id(v) else as.character(v)
    x[[k]] <- fix(x[[k]]); y[[k]] <- fix(y[[k]])
  }
  if (anyDuplicated(y[by])) stop("❌ 右表在 ", paste(by, collapse = "+"), " 上不唯一（一对多）。先聚合成一键一行再合并。")
  hit <- sum(do.call(paste, unname(as.list(x[by]))) %in% do.call(paste, unname(as.list(y[by]))))
  f <- switch(type, left = dplyr::left_join, inner = dplyr::inner_join, full = dplyr::full_join)
  out <- f(x, y, by = by)
  cat(sprintf("🔗 %s 合并(键 %s)：左表 %d 行，右表 %d 行 → 结果 %d 行；左表有 %d 行匹配上\n",
              type, paste(by, collapse = "+"), nrow(x), nrow(y), nrow(out), hit))
  if (type == "left") stopifnot(nrow(out) == nrow(x))
  out
}

.aging_flow <- new.env()
.aging_flow$steps <- NULL

aging_filter <- function(df, cond, reason, id = "pid") {

  mc <- if (exists("mc_checkpoint", mode = "function")) get("mc_checkpoint", mode = "function") else NULL
  if (!is.null(mc) && is.null(.aging_flow$steps)) mc(df, "筛选前全部人员", id = id)
  out <- dplyr::filter(df, {{ cond }})
  step <- data.frame(step = reason, rows_before = nrow(df), rows_after = nrow(out),
                     ids_before = length(unique(df[[id]])), ids_after = length(unique(out[[id]])),
                     stringsAsFactors = FALSE)
  .aging_flow$steps <- rbind(.aging_flow$steps, step)
  cat(sprintf("✂️ %s：%d 行 → %d 行；%d 人 → %d 人（排除 %d 人）\n", reason, step$rows_before, step$rows_after,
              step$ids_before, step$ids_after, step$ids_before - step$ids_after))

  if (!is.null(mc)) mc(out, if (grepl("^(排除|剔除|去除|删除|纳入|保留|仅保留|只保留|限定)", reason)) reason else paste0("纳入：", reason), id = id)
  out
}
aging_flow <- function() .aging_flow$steps

aging_qc <- function(df, id = "pid", wave = "wave", spec = NULL) {
  keys <- intersect(c("study", id, wave), names(df))
  ndup <- sum(duplicated(df[keys]))
  cat(sprintf("🩺 质控：%d 行，%d 个 %s；主键(%s)重复 %d 行 %s\n", nrow(df), length(unique(df[[id]])), id,
              paste(keys, collapse = "+"), ndup, if (ndup) "❌ 必须修复" else "✅"))
  if (wave %in% names(df)) { cat("   各波行数：\n"); print(table(df[intersect(c("study", wave), names(df))])) }
  miss_codes <- c(7, 8, 9, 97, 98, 99, 997, 998, 999, 9997, 9998, 9999)
  vars <- setdiff(names(df), c(keys, "year"))
  qc <- do.call(rbind, lapply(vars, function(v) {
    x <- df[[v]]; num <- is.numeric(x); xn <- if (num) as.numeric(x) else NA
    flag <- character()
    src <- if (!is.null(spec) && "study" %in% names(df) && v %in% spec$sources$name)
      df$study %in% spec$sources$study[spec$sources$name == v] else TRUE
    pm <- round(mean(is.na(x[src])) * 100, 1)
    if (pm > 50) flag <- c(flag, "缺失>50%")
    if (length(unique(x[!is.na(x)])) <= 1) flag <- c(flag, "常数列")
    if (num && any(xn < 0, na.rm = TRUE)) flag <- c(flag, "含负值:确认是真实值(如负债)还是缺失码")
    if (num && sum(!is.na(xn)) > 0) { mx <- max(xn, na.rm = TRUE); md <- stats::median(xn, na.rm = TRUE)
      u <- sort(unique(xn[!is.na(xn)]))
      if (mx %in% miss_codes && mx > 3 * max(md, 1) && (length(u) < 2 || u[length(u) - 1] < mx - 1)) flag <- c(flag, paste0("最大值", mx, "疑似残留缺失码"))
      q99 <- stats::quantile(xn, 0.99, na.rm = TRUE, names = FALSE)
      if (length(unique(xn[!is.na(xn)])) > 20 && q99 > 0 && mx > 3 * q99)
        flag <- c(flag, sprintf("极端值:最大值%s远超第99百分位%s", format(mx, digits = 6), format(q99, digits = 4))) }

    if ("study" %in% names(df) && length(unique(df$study)) > 1) {
      by <- split(x, df$study)
      allna <- names(by)[vapply(by, function(z) all(is.na(z)), logical(1))]
      if (!is.null(spec) && v %in% spec$sources$name) allna <- intersect(allna, spec$sources$study[spec$sources$name == v])
      hi <- names(by)[vapply(by, function(z) mean(is.na(z)) > 0.5 && !all(is.na(z)), logical(1))]
      const <- names(by)[vapply(by, function(z) length(unique(z[!is.na(z)])) == 1, logical(1))]
      if (length(hi)) flag <- c(flag, paste0("在", paste(hi, collapse = "/"), "中缺失>50%"))
      if (length(const)) flag <- c(flag, paste0("在", paste(const, collapse = "/"), "中为常数"))
      if (length(allna)) flag <- c(flag, paste0("在", paste(allna, collapse = "/"), "中全部缺失(确认该库确实没有)"))

      if (num && all(xn[!is.na(xn)] %in% c(0, 1))) {
        pr <- vapply(by, function(z) mean(as.numeric(z), na.rm = TRUE), numeric(1)); pr <- pr[!is.na(pr)]
        odd <- names(pr)[vapply(names(pr), function(k) { o <- stats::median(pr[names(pr) != k])
          length(pr) > 2 && o > 0.02 && (pr[k] < o / 10 || pr[k] > min(1, o * 10)) }, logical(1))]
        if (length(odd)) flag <- c(flag, paste0("在", paste(odd, collapse = "/"), "中比例与其他库差10倍以上(查是否取错题):",
                                              paste(sprintf("%s=%.3f", names(pr), pr), collapse = " ")))
      }
    }
    data.frame(var = v, label = paste(attr(x, "label"), collapse = " "), type = class(x)[length(class(x))],
               n = sum(!is.na(x)), pct_missing = pm,
               min = if (num && any(!is.na(xn))) min(xn, na.rm = TRUE) else NA,
               median = if (num && any(!is.na(xn))) stats::median(xn, na.rm = TRUE) else NA,
               max = if (num && any(!is.na(xn))) max(xn, na.rm = TRUE) else NA,
               flag = paste(flag, collapse = "; "), stringsAsFactors = FALSE)
  }))
  bad <- qc[qc$flag != "", c("var", "pct_missing", "min", "max", "flag")]
  if (nrow(bad)) { cat("   ⚠️ 需要关注的变量：\n"); print(bad, row.names = FALSE) }
  attr(qc, "n_dup_keys") <- ndup
  invisible(qc)
}

aging_save <- function(df, out_dir, name = "analysis_data", spec = NULL, conflicts = NULL, long = NULL,
                       na_audit = NULL, source = NULL, extract_log = NULL, dta = FALSE) {
  if (is.null(spec)) stop("❌ aging_save() 必须传入 spec = aging_read_spec(...)：保存前要按规格自检。",
                          "自己写代码生成的列也要登记到 spec/variables.csv", call. = FALSE)
  aging_verify_output(if (is.null(long)) df else long, spec, conflicts, out_dir)
  dd <- file.path(out_dir, "data"); rd <- file.path(out_dir, "reports")
  dir.create(dd, recursive = TRUE, showWarnings = FALSE); dir.create(rd, recursive = TRUE, showWarnings = FALSE)

  rds <- file.path(dd, paste0(name, ".rds")); saveRDS(df, paste0(rds, ".tmp")); file.rename(paste0(rds, ".tmp"), rds)
  csv <- file.path(dd, paste0(name, ".csv")); con <- file(paste0(csv, ".tmp"), "w", encoding = "UTF-8")
  cat("\ufeff", file = con)
  utils::write.csv(haven::zap_labels(df), con, row.names = FALSE, na = ""); close(con)
  file.rename(paste0(csv, ".tmp"), csv)
  if (dta) haven::write_dta(df, file.path(dd, paste0(name, ".dta")))
  src <- if (!is.null(source)) tapply(paste0(source$study, " w", source$wave, ": ", source$var, " @ ", source$file),
                                      source$name, paste, collapse = " | ") else NULL
  cb <- data.frame(var = names(df), stringsAsFactors = FALSE)
  cb$label <- vapply(df, function(x) paste(attr(x, "label"), collapse = " "), character(1))
  cb$value_labels <- vapply(df, function(x) { l <- attr(x, "labels")
    if (is.null(l)) "" else paste(paste0(l, "=", names(l)), collapse = "; ") }, character(1))
  cb$pct_missing <- vapply(df, function(x) round(mean(is.na(x)) * 100, 1), numeric(1))
  cb$source <- if (is.null(src)) "" else ifelse(is.na(src[cb$var]), "", src[cb$var])
  utils::write.csv(cb, file.path(dd, "codebook.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  if (!is.null(aging_flow())) utils::write.csv(aging_flow(), file.path(rd, "flow.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  if (!is.null(na_audit)) utils::write.csv(na_audit, file.path(rd, "na_audit.csv"), row.names = FALSE, fileEncoding = "UTF-8")

  mp <- merge(spec$sources[c("name", "study", "wave", "file", "var", "value_map", "combine", "join")],
              spec$variables[c("name", "concept", "domain", "fill", "skip_if")], by = "name")
  utils::write.csv(mp[order(mp$name, mp$study, mp$wave), ], file.path(rd, "spec_mapping.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  if (length(extract_log)) writeLines(extract_log, file.path(rd, "extract_log.txt"))
  utils::write.csv(aging_qc(df, spec = spec), file.path(rd, "qc_variables.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  cat("💾 已保存到", normalizePath(out_dir), "\n"); print(list.files(out_dir, recursive = TRUE))
  invisible(out_dir)
}
