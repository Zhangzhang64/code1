AGING_HARM_ID <- c(CHARLS = "ID", ELSA = "idauniq", HRS = "hhidpn", KLoSA = "pid",
                   LASI = "prim_key", MHAS = "unhhidnp", SHARE = "mergeid")

.PID_COLS <- list(CHARLS = "ID", ELSA = "idauniq", HRS = c("hhidpn", "HHID", "PN"), KLoSA = "pid",
                  LASI = "prim_key", MHAS = c("unhhidnp", "unhhid", "cunicah", "np", "ps3", "ent2", "acthog"),
                  SHARE = "mergeid")

.HH_RE <- "^(householdID|hhid[0-9]*|idahhw[0-9]+|[a-z]subhh|cunicah|subhog_[0-9]+)$"

.NA_LABEL_RE <- paste0("refus|don'?t know|dont know|\\bDK\\b|\\bRF\\b|not applicable|inapplicable|",
                       "no answer|not answered|implausible|not codable|not asked|incomplete|拒绝|拒答|不知道|不适用|",
                       "^\\.[a-z]:")

.num_id <- function(x) { x <- as.numeric(x); out <- sprintf("%.0f", x); out[is.na(x)] <- NA; out }

.aging_harm_pid <- function(d, study) { id <- d[[AGING_HARM_ID[[study]]]]
  if (study %in% c("ELSA", "HRS", "KLoSA", "MHAS")) .num_id(id) else as.character(id) }

.aging_na_reason <- function(x) {
  out <- rep(NA_character_, length(x)); if (!is.double(x)) return(out)
  vl <- attr(x, "labels"); tg <- haven::na_tag(x); i <- !is.na(tg)
  if (any(i)) { nm <- if (length(vl)) names(vl)[match(tg[i], haven::na_tag(vl))] else NA_character_
    out[i] <- ifelse(is.na(nm), paste0(".", tg[i]), nm) }
  k <- grepl("^\\.[a-z]:", names(vl)) & !is.na(vl)
  if (any(k)) { j <- match(as.numeric(x), as.numeric(vl[k])); out[!is.na(j)] <- names(vl)[k][j[!is.na(j)]] }
  out
}
.col <- function(df, v) df[[names(df)[match(tolower(v), tolower(names(df)))]]]
.has <- function(df, v) tolower(v) %in% tolower(names(df))

.aging_mhas_xwalk <- function(manifest) {
  f <- manifest$harmonized$file[manifest$harmonized$study == "MHAS"]
  if (!length(f)) stop("❌ MHAS 2003 原始数据需要 harmonized MHAS 文件做 ID 对照，但未找到")
  x <- haven::read_dta(f, col_select = c("cunicah", "acthog", "ent2", "unhhidnp"))
  x <- x[!is.na(x$ent2), ]
  data.frame(k = paste(as.numeric(x$cunicah), as.numeric(x$acthog), as.numeric(x$ent2)),
             pid = .num_id(x$unhhidnp), stringsAsFactors = FALSE)
}

aging_add_pid <- function(df, study, manifest = NULL) {
  pid <- switch(study,
    CHARLS = {
      id <- as.character(.col(df, "ID")); i11 <- !is.na(id) & nchar(id) == 11
      id[i11] <- paste0(substr(id[i11], 1, 9), "0", substr(id[i11], 10, 11))
      id[!is.na(id) & nchar(id) != 12] <- NA
      id },
    ELSA  = .num_id(.col(df, "idauniq")),
    HRS   = if (.has(df, "hhidpn")) .num_id(.col(df, "hhidpn")) else
              .num_id(as.numeric(.col(df, "HHID")) * 1000 + as.numeric(.col(df, "PN"))),
    KLoSA = .num_id(.col(df, "pid")),
    LASI  = as.character(.col(df, "prim_key")),
    MHAS  = if (.has(df, "unhhidnp")) .num_id(.col(df, "unhhidnp")) else
            if (.has(df, "np") && .has(df, "cunicah")) .num_id(as.numeric(.col(df, "cunicah")) * 100 + as.numeric(.col(df, "np"))) else
            if (.has(df, "np") && .has(df, "unhhid")) .num_id(as.numeric(.col(df, "unhhid")) * 100 + as.numeric(.col(df, "np"))) else
            if (.has(df, "ps3")) .num_id(as.numeric(.col(df, "unhhid")) * 100 + as.numeric(.col(df, "ps3")) * 10) else
            if (.has(df, "ent2")) { xw <- .aging_mhas_xwalk(manifest)
              xw$pid[match(paste(as.numeric(.col(df, "cunicah")), as.numeric(.col(df, "acthog")),
                                 as.numeric(.col(df, "ent2"))), xw$k)] } else NULL,
    SHARE = as.character(.col(df, "mergeid")))
  if (is.null(pid)) stop("❌ ", study, " 数据里没有可构造个人 ID 的列：", paste(.PID_COLS[[study]], collapse = "/"))
  df$pid <- pid
  df
}

aging_na_codes <- function(df, vars = names(df), extra = list()) {
  audit <- list()
  for (v in intersect(vars, names(df))) {
    x <- df[[v]]; if (!is.numeric(x)) next
    lb <- attr(x, "labels")
    codes <- if (is.numeric(lb)) lb[grepl(.NA_LABEL_RE, names(lb), ignore.case = TRUE)] else numeric()
    if (length(extra[[v]])) codes <- c(codes, setNames(extra[[v]], rep("手动指定", length(extra[[v]]))))
    if (!length(codes)) next
    hit <- !is.na(x) & as.numeric(x) %in% codes
    if (any(hit)) {
      n <- table(factor(as.numeric(x)[hit], levels = unique(unname(codes))))
      audit[[v]] <- data.frame(var = v, code = as.numeric(names(n)), label = names(codes)[match(as.numeric(names(n)), codes)],
                               n_to_na = as.integer(n), stringsAsFactors = FALSE)
      x[hit] <- NA; df[[v]] <- x
    }
  }
  a <- do.call(rbind, audit); attr(df, "na_audit") <- if (!is.null(a)) a[a$n_to_na > 0, , drop = FALSE]
  df
}

.is_person <- function(d, s) switch(s,
  HRS  = .has(d, "hhidpn") || (.has(d, "HHID") && .has(d, "PN")),
  MHAS = .has(d, "unhhidnp") || .has(d, "np") || .has(d, "ps3") || .has(d, "ent2"),
  .has(d, .PID_COLS[[s]][1]))

.aging_read <- function(path, vars, study) {
  h <- .aging_header(path)$var
  real <- h[match(tolower(vars), tolower(h))]
  if (anyNA(real)) stop("❌ ", basename(path), " 中不存在变量：", paste(vars[is.na(real)], collapse = ", "))
  keys <- h[tolower(h) %in% tolower(.PID_COLS[[study]]) | grepl(.HH_RE, h, ignore.case = TRUE)]
  d <- haven::read_dta(path, col_select = dplyr::all_of(unique(c(keys, real))))
  list(data = d, vars = real, keys = setdiff(keys, real))
}

aging_extract_panel <- function(var_map, manifest, na_codes = TRUE, extra_na = list()) {
  stopifnot(all(c("study", "wave", "file", "var", "name") %in% names(var_map)))
  log <- list(); audit <- list(); waves_out <- list()
  key <- paste(var_map$study, var_map$wave)
  for (sw in split(var_map, factor(key, levels = unique(key[order(var_map$study, var_map$wave)])), drop = TRUE)) {
    s <- sw$study[1]; w <- sw$wave[1]; sdir <- manifest$raw$dir[manifest$raw$study == s]
    parts <- lapply(split(sw, sw$file), function(fm) {
      r <- .aging_read(file.path(sdir, fm$file[1]), fm$var, s)
      d <- r$data

      ex <- setNames(lapply(r$vars, function(v) unlist(c(extra_na[[fm$name[match(tolower(v), tolower(fm$var))]]],
                                                          extra_na[tolower(names(extra_na)) == tolower(v)]))), r$vars)
      if (na_codes) { d <- aging_na_codes(d, r$vars, ex); if (length(attr(d, "na_audit")))
        audit[[length(audit) + 1]] <<- cbind(study = s, wave = w, file = fm$file[1], attr(d, "na_audit")) }
      names(d)[match(r$vars, names(d))] <- fm$name[match(tolower(r$vars), tolower(fm$var))]
      person <- .is_person(d, s)
      if (person) {
        d <- aging_add_pid(d, s, manifest)
        if (anyNA(d$pid)) log[[length(log) + 1]] <<- sprintf("%s w%s: %s 有 %d 行无法构造个人 ID（户级行或对照不上），已丢弃",
                                                             s, w, fm$file[1], sum(is.na(d$pid)))
        d <- d[!is.na(d$pid), ]
        if (anyDuplicated(d$pid)) stop("❌ ", fm$file[1], " 同一个人有多行。",
          if (grepl("e_imp_w|gv_imputations", fm$file[1])) "这是多重插补堆叠文件（一人 5 行），普通分析不要用：换成 aging_find_vars() 给出的其他文件。"
          else "（如子女/父母/养老金明细表）请先按 references/merge_rules.md 第 3 节聚合成一人一行，再并入面板。")
      }
      list(file = fm$file[1], d = d, person = person, names = unique(fm$name),
           ncol = nrow(.aging_header(file.path(sdir, fm$file[1]))))
    })
    pp <- Filter(function(p) p$person, parts); hh <- Filter(function(p) !p$person, parts)
    if (!length(pp)) stop("❌ ", s, " 第 ", w, " 波只有户级文件，请至少加入一个个人级变量")

    for (nm in unique(unlist(lapply(pp, `[[`, "names")))) {
      has <- which(vapply(pp, function(p) nm %in% p$names, logical(1))); if (length(has) < 2) next
      main <- has[which.max(vapply(pp[has], `[[`, integer(1), "ncol"))]
      for (i in setdiff(has, main)) {
        dup <- pp[[i]]$d$pid %in% pp[[main]]$d$pid
        if (all(dup)) {
          pp[[i]]$d[[nm]] <- NULL; pp[[i]]$names <- setdiff(pp[[i]]$names, nm)
          log[[length(log) + 1]] <- sprintf("%s w%s: %s 在 %s 的人全部见于主文件 %s，已跳过（取主文件）", s, w, nm, pp[[i]]$file, pp[[main]]$file)
        } else {
          pp[[i]]$d[[nm]][dup] <- NA
          log[[length(log) + 1]] <- sprintf("%s w%s: %s 在 %s 有 %d 人不在主文件 %s，已并入（重叠的 %d 人取主文件）",
                                            s, w, nm, pp[[i]]$file, sum(!dup), pp[[main]]$file, sum(dup))
        }
      }
    }

    wd <- NULL
    for (p in pp) {
      d <- p$d[, unique(c("pid", p$names, intersect(names(p$d), grep(.HH_RE, names(p$d), value = TRUE, ignore.case = TRUE)))), drop = FALSE]
      if (is.null(wd)) { wd <- d; next }
      common <- setdiff(intersect(names(wd), names(d)), "pid")
      wd <- dplyr::full_join(wd, d, by = "pid", suffix = c("", ".y__"))
      for (cc in common) { wd[[cc]] <- dplyr::coalesce(wd[[cc]], wd[[paste0(cc, ".y__")]]); wd[[paste0(cc, ".y__")]] <- NULL }
    }

    for (p in hh) {
      k <- intersect(grep(.HH_RE, names(p$d), value = TRUE, ignore.case = TRUE), names(wd))
      if (!length(k)) stop("❌ 户级文件 ", p$file, " 与个人数据没有共同的户级键，请在 var_map 里加入同波个人文件")
      d <- p$d[, unique(c(k, p$names)), drop = FALSE]
      if (anyDuplicated(d[k])) stop("❌ 户级文件 ", p$file, " 在户级键 ", paste(k, collapse = "+"), " 上不唯一")
      n0 <- nrow(wd); wd <- dplyr::left_join(wd, d, by = k); stopifnot(nrow(wd) == n0)
    }
    wd <- wd[, !grepl(.HH_RE, names(wd), ignore.case = TRUE), drop = FALSE]
    wd <- dplyr::mutate(wd, study = s, wave = as.integer(w),
                        year = unname(AGING_WAVE_YEAR[[s]][as.character(w)]), .before = 1)
    waves_out[[paste(s, w)]] <- wd
    cat(sprintf("✅ %s 第%s波(%s): %d 人, %d 个变量\n", s, w, wd$year[1], nrow(wd), ncol(wd) - 4))
  }
  out <- aging_bind(waves_out)
  attr(out, "na_audit") <- do.call(rbind, audit); attr(out, "extract_log") <- unlist(log)
  attr(out, "source") <- var_map
  if (length(log)) cat(paste0("  ℹ️ ", unlist(log)), sep = "\n")
  out
}

aging_harmonized_long <- function(manifest, study, vars, ra_vars = NULL, waves = NULL) {
  f <- manifest$harmonized$file[manifest$harmonized$study == study]
  if (!length(f)) stop("❌ 未找到 ", study, " 的 harmonized 主文件（SHARE 目前本地只有 COVID/EOL/生命史子文件）")
  h <- .aging_header(f)$var; id <- AGING_HARM_ID[[study]]
  if (is.null(waves)) waves <- sort(as.integer(sub("^inw([0-9]+)$", "\\1", grep("^inw[0-9]+$", h, value = TRUE))))
  if (!length(waves)) waves <- sort(unique(as.integer(sub("^r([0-9]+).*$", "\\1", grep("^r[0-9]+", h, value = TRUE)))))
  pre <- ifelse(grepl(":", vars), sub(":.*", "", vars), "r"); base <- sub("^.*:", "", vars)
  out_nm <- ifelse(pre == "r", base, paste0(pre, "_", base))
  grid <- expand.grid(i = seq_along(vars), w = waves)
  grid$col <- paste0(pre[grid$i], grid$w, base[grid$i])
  cover <- tapply(grid$col %in% h, out_nm[grid$i], sum)
  pat <- setNames(paste0(pre, "{波次}", base), out_nm)
  if (any(cover == 0) || any(!ra_vars %in% h)) stop("❌ ", basename(f), " 中找不到：",
    paste(c(pat[names(cover)[cover == 0]], setdiff(ra_vars, h)), collapse = ", "),
    "\n   用 grep('关键词', names(haven::read_dta(文件, n_max = 0)), value = TRUE) 查真实列名",
    if (study == "HRS") "\n   H_HRS_d 只是 RAND HRS 纵向文件的补充包，性别/出生年/自评健康等核心变量在 RAND 纵向文件里。" else "")
  yr_col <- function(w) intersect(paste0("r", w, c("iwy", "iwindy", "iwendy")), h)[1]
  extra <- c(paste0("inw", waves), unlist(lapply(waves, yr_col)))
  d <- haven::read_dta(f, col_select = dplyr::any_of(unique(c(id, ra_vars, extra, grid$col))))
  d <- aging_na_codes(d, intersect(c(grid$col, ra_vars), names(d)))
  audit <- attr(d, "na_audit")
  pid <- .aging_harm_pid(d, study)
  long <- lapply(waves, function(w) {
    x <- data.frame(study = study, wave = w, year = unname(AGING_WAVE_YEAR[[study]][as.character(w)]),
                    pid = pid, stringsAsFactors = FALSE)
    x$inw <- if (paste0("inw", w) %in% names(d)) as.numeric(d[[paste0("inw", w)]]) else NA_real_
    x$iwy <- if (!is.na(yr_col(w))) as.numeric(d[[yr_col(w)]]) else NA_real_
    for (i in seq_along(vars)) { cn <- paste0(pre[i], w, base[i]); x[[out_nm[i]]] <- if (cn %in% names(d)) d[[cn]] else NA }
    x
  })
  out <- aging_bind(long)
  if (length(ra_vars)) { ra <- d[ra_vars]; ra$pid <- pid; out <- dplyr::left_join(out, ra, by = "pid") }
  if (length(audit)) { attr(out, "na_audit") <- cbind(study = study, audit)
    cat(sprintf("   缺失码转 NA：%d 个（明细见 attr(, \"na_audit\")）\n", sum(audit$n_to_na))) }
  cat(sprintf("✅ %s harmonized: %d 人 × %d 波 = %d 行\n", study, length(pid), length(waves), nrow(out)))
  cat("   各变量有数据的波次数:", paste(names(cover), cover, sep = "=", collapse = "  "), "\n")
  out
}
