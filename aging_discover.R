AGING_STUDIES <- c("CHARLS", "ELSA", "HRS", "KLoSA", "LASI", "MHAS", "SHARE")

AGING_WAVE_YEAR <- list(
  CHARLS = c("1" = 2011, "2" = 2013, "3" = 2015, "4" = 2018, "5" = 2020),
  ELSA   = c("0" = 1998, "1" = 2002, "2" = 2004, "3" = 2006, "4" = 2008, "5" = 2010,
             "6" = 2012, "7" = 2014, "8" = 2016, "9" = 2018, "10" = 2021),
  HRS    = setNames(seq(1992, 2022, 2), 1:16),
  KLoSA  = setNames(seq(2006, 2022, 2), 1:9),
  LASI   = c("1" = 2017),
  MHAS   = c("1" = 2001, "2" = 2003, "3" = 2012, "4" = 2015, "5" = 2018, "6" = 2021),
  SHARE  = c("1" = 2004, "2" = 2006, "3" = 2008, "4" = 2011, "5" = 2013, "6" = 2015,
             "7" = 2017, "8" = 2019, "9" = 2021)
)

.RAW_DIR_RE  <- "^([0-9]+_)?(CHARLS|ELSA|HRS|KLOSA|LASI|MHAS|SHARE)(_[A-Za-z]+)?$"
.RAW_EXCL_RE <- "har?moni|integrat|clean|output|index"

.HARM_FILE_RE <- "^g?h_?(CHARLS|ELSA|HRS|KLOSA|LASI|MHAS|SHARE)"
.HARM_EXCL_RE <- "covid|eol|end.?of.?life|_lh_|life|hcap|long|mex.?cog|pilot|extract|imput|_cn"
.INDEX_RE     <- "^(charls|elsa|hrs|klosa|lasi|mhas|share)_variable_index\\.csv$"

.std_study <- function(x) {
  AGING_STUDIES[match(toupper(sub(.RAW_DIR_RE, "\\2", x, ignore.case = TRUE)), toupper(AGING_STUDIES))]
}

.aging_bfs <- function(root, depth) {
  out <- character(); cur <- root
  for (i in seq_len(depth)) {
    nxt <- as.character(unlist(lapply(cur, list.dirs, recursive = FALSE, full.names = TRUE)))
    nxt <- nxt[!grepl("^\\.", basename(nxt))]
    if (!length(nxt)) break
    out <- c(out, nxt); cur <- nxt
  }
  out
}

.aging_find_root <- function(start) {
  d <- normalizePath(start); first_raw <- NULL
  for (i in 0:4) {
    dirs <- .aging_bfs(d, 4); b <- basename(dirs)
    has_raw <- any(grepl(.RAW_DIR_RE, b, ignore.case = TRUE) & !grepl(.RAW_EXCL_RE, b, ignore.case = TRUE))
    has_aux <- any(grepl("har?moni", b, ignore.case = TRUE)) ||
      length(unlist(lapply(c(d, dirs), list.files, pattern = .INDEX_RE, ignore.case = TRUE))) > 0
    if (has_raw && has_aux) return(d)
    if (has_raw && is.null(first_raw)) first_raw <- d
    if (dirname(d) == d) break
    d <- dirname(d)
  }
  if (!is.null(first_raw)) return(first_raw)
  stop("❌ 未找到 aging 数据目录。请设置环境变量 AGING_DATA_ROOT，或给 aging_discover(data_root=) 传入",
       "包含 1_CHARLS_China 这类库目录的上级目录。")
}

.aging_scan_waves <- function(study, sdir) {
  subs <- .aging_bfs(sdir, 2)
  b <- basename(subs); kind <- rep("supplement", length(subs))
  wave <- rep(NA_integer_, length(subs))
  if (study == "CHARLS") {
    yr <- suppressWarnings(as.integer(sub("^([0-9]{4})charls$", "\\1", b, ignore.case = TRUE)))
    wave <- match(yr, AGING_WAVE_YEAR$CHARLS)
    kind[!is.na(wave)] <- "core"; kind[yr %in% 2014] <- "life_history"
  } else if (study %in% c("ELSA", "KLoSA", "MHAS")) {
    wave <- suppressWarnings(as.integer(sub("^wave([0-9]+)$", "\\1", b, ignore.case = TRUE)))
    kind[!is.na(wave)] <- "core"
    if (study == "ELSA") kind[wave %in% 0] <- "hse_1998_2001"
  } else if (study == "HRS") {
    yr <- suppressWarnings(as.integer(sub("^([0-9]{4}) (HRS|RAND HRS Fat File)$", "\\1", b)))
    wave <- as.integer((yr - 1990) / 2)
    kind[grepl(" HRS$", b)] <- "core_raw"; kind[grepl("RAND HRS Fat File$", b)] <- "rand_fat"
    kind[grepl("tracker", b, ignore.case = TRUE)] <- "tracker"
  } else if (study == "SHARE") {
    wave <- suppressWarnings(as.integer(sub("^Wave ([0-9]+) .*Release.*$", "\\1", b)))
    kind[!is.na(wave)] <- ifelse(grepl("COVID", b[!is.na(wave)]), "covid", "core")
  }
  out <- data.frame(study = rep(study, length(subs)), wave = wave, kind = kind, dir = subs,
                    stringsAsFactors = FALSE)
  out <- out[out$kind != "supplement" | dirname(out$dir) == sdir, ]
  out <- out[vapply(out$dir, function(d) length(list.files(d, "\\.dta$", recursive = TRUE)) > 0, logical(1)), ]
  if (length(list.files(sdir, "\\.dta$", ignore.case = TRUE)) > 0)
    out <- rbind(out, data.frame(study = study, wave = 1L, kind = if (study == "LASI") "lasi_dad" else "core",
                                 dir = sdir, stringsAsFactors = FALSE))
  out$year <- unname(AGING_WAVE_YEAR[[study]][as.character(out$wave)])
  out$rel <- ifelse(out$dir == sdir, "", substring(out$dir, nchar(sdir) + 2))
  out[order(out$kind != "core", out$wave), ]
}

aging_discover <- function(data_root = NULL, verbose = TRUE) {
  if (is.null(data_root) || data_root == "") data_root <- Sys.getenv("AGING_DATA_ROOT")
  if (data_root == "") data_root <- .aging_find_root(getwd())
  root <- normalizePath(data_root, mustWork = TRUE)
  dirs <- .aging_bfs(root, 4); b <- basename(dirs)

  keep <- grepl(.RAW_DIR_RE, b, ignore.case = TRUE) & !grepl(.RAW_EXCL_RE, b, ignore.case = TRUE)
  raw <- data.frame(study = .std_study(b[keep]), dir = dirs[keep], stringsAsFactors = FALSE)
  raw$n_dta <- vapply(raw$dir, function(d) length(list.files(d, "\\.dta$", recursive = TRUE)), integer(1))
  raw <- raw[order(-raw$n_dta), ]; raw <- raw[!duplicated(raw$study) & raw$n_dta > 0, ]
  waves <- do.call(rbind, lapply(seq_len(nrow(raw)), function(i) .aging_scan_waves(raw$study[i], raw$dir[i])))

  hdirs <- dirs[grepl("har?moni", b, ignore.case = TRUE)]
  hf <- unique(unlist(lapply(hdirs, list.files, pattern = "\\.dta$", recursive = TRUE,
                             full.names = TRUE, ignore.case = TRUE)))
  hf <- hf[grepl(.HARM_FILE_RE, basename(hf), ignore.case = TRUE) & !grepl(.HARM_EXCL_RE, basename(hf), ignore.case = TRUE)]
  harm <- data.frame(study = AGING_STUDIES[match(toupper(sub(paste0(.HARM_FILE_RE, ".*"), "\\1", basename(hf),
                     ignore.case = TRUE)), toupper(AGING_STUDIES))], file = hf, size_mb = round(file.size(hf) / 1e6),
                     stringsAsFactors = FALSE)
  harm <- harm[order(-harm$size_mb), ]; harm <- harm[!duplicated(harm$study), ]

  idx <- unlist(lapply(c(root, dirs), list.files, pattern = .INDEX_RE, full.names = TRUE, ignore.case = TRUE))
  index <- data.frame(study = AGING_STUDIES[match(toupper(sub("_variable_index\\.csv$", "", basename(idx),
                      ignore.case = TRUE)), toupper(AGING_STUDIES))], file = idx, stringsAsFactors = FALSE)
  index <- index[!duplicated(index$study), ]

  m <- list(root = root, raw = raw, waves = waves, harmonized = harm, index = index)
  if (verbose) {
    cat("📁 数据根目录:", root, "\n")
    for (s in AGING_STUDIES) {
      w <- waves[waves$study == s & waves$kind %in% c("core", "core_raw", "rand_fat", "lasi_dad"), ]
      cat(sprintf("  %-7s raw:%-3s 波次=[%s]  harmonized:%s  索引:%s\n", s,
                  if (s %in% raw$study) "✅" else "❌", paste(sort(unique(w$wave)), collapse = ","),
                  if (s %in% harm$study) basename(harm$file[harm$study == s]) else "❌ 未找到",
                  if (s %in% index$study) "✅" else "❌(将现场扫描表头)"))
    }
  }
  m
}

.aging_file_wave <- function(study, rel_file, manifest) {
  w <- manifest$waves[manifest$waves$study == study, ]

  i <- vapply(rel_file, function(f) {
    ok <- which(w$rel == "" | startsWith(f, paste0(w$rel, "/")))
    if (!length(ok)) NA_integer_ else ok[which.max(nchar(w$rel[ok]))]
  }, integer(1))
  out <- data.frame(wave = w$wave[i], kind = ifelse(is.na(i), "supplement", w$kind[i]), stringsAsFactors = FALSE)
  if (study == "KLoSA") {
    fw <- suppressWarnings(as.integer(sub("^.*?(^|_|/)(w|lt|str)0?([0-9]+).*$", "\\3", basename(rel_file), ignore.case = TRUE)))
    out$wave[!is.na(fw)] <- fw[!is.na(fw)]
  }
  out$year <- unname(AGING_WAVE_YEAR[[study]][as.character(out$wave)])
  out
}

.aging_canonical <- function(study, f) {
  role <- rep("原版", length(f)); canon <- f
  cn <- grepl("_CN\\.dta$", f); role[cn] <- "中文标签副本"; canon[cn] <- sub("_CN\\.dta$", ".dta", f[cn])
  imp <- grepl("e_imp_w[0-9]+|gv_imputations", canon); role[imp & !cn] <- "插补堆叠x5"
  if (study == "KLoSA") {
    kr <- grepl("韩语版/", canon); role[kr & !cn] <- "韩语版"
    canon[kr] <- sub("\\.dta$", "_e.dta", sub("韩语版/", "", canon[kr]))
    canon[imp] <- sub("^(.*/)?e_imp_(w[0-9]+[^.]*)\\.dta$", "\\1\\2_e.dta", canon[imp])
  }
  data.frame(role = role, canon = canon, stringsAsFactors = FALSE)
}

.aging_header_cache <- new.env()
.aging_header <- function(path) {
  if (is.null(.aging_header_cache[[path]])) {
    d <- haven::read_dta(path, n_max = 0)
    .aging_header_cache[[path]] <- data.frame(var = names(d), label = vapply(d, function(x) {
      paste(attr(x, "label"), collapse = " ") }, character(1)), stringsAsFactors = FALSE)
  }
  .aging_header_cache[[path]]
}

.aging_load_index <- function(study, manifest) {
  f <- manifest$index$file[manifest$index$study == study]
  sdir <- manifest$raw$dir[manifest$raw$study == study]
  if (length(f)) {

    L <- readLines(f, encoding = "UTF-8", warn = FALSE)[-1]
    re <- '^"([^"]*)","([^"]*)","([^"]*)","([^"]*)","(.*)"$'
    ok <- grepl(re, L)
    if (!all(ok)) message("⚠️ ", basename(f), " 有 ", sum(!ok), " 行无法解析已跳过")
    L <- L[ok]
    return(data.frame(file = sub(re, "\\3", L), var = sub(re, "\\4", L),
                      label = gsub('""', '"', sub(re, "\\5", L)), stringsAsFactors = FALSE))
  }
  message("⚠️ ", study, " 没有变量索引 CSV，现场扫描全部 .dta 表头（只读列名，不读数据）")
  fs <- list.files(sdir, "\\.dta$", recursive = TRUE, ignore.case = TRUE)
  do.call(rbind, lapply(fs, function(r) cbind(file = r, .aging_header(file.path(sdir, r)))))
}

.aging_find_harm <- function(pattern, manifest, studies, where) {
  miss <- setdiff(studies, manifest$harmonized$study)
  if (length(miss)) cat("⚠️ 这些库没有 harmonized 主文件：", paste(miss, collapse = ", "), "\n")
  lapply(intersect(studies, manifest$harmonized$study), function(s) {
    f <- manifest$harmonized$file[manifest$harmonized$study == s]; H <- .aging_header(f)
    hit <- switch(where, var = grepl(pattern, H$var, ignore.case = TRUE), label = grepl(pattern, H$label, ignore.case = TRUE),
                  both = grepl(pattern, H$var, ignore.case = TRUE) | grepl(pattern, H$label, ignore.case = TRUE))
    x <- H[hit & H$var != AGING_HARM_ID[[s]], ]; if (!nrow(x)) return(NULL)
    inw <- grep("^inw[0-9]+$", H$var, value = TRUE)
    all_w <- sort(unique(as.integer(sub("^(inw|r)([0-9]+).*$", "\\2", if (length(inw)) inw else grep("^r[0-9]+[a-z]", H$var, value = TRUE)))))
    re <- "^(inw|[rsh])([0-9]+)([a-z_].*)?$"; w <- suppressWarnings(as.integer(ifelse(grepl(re, x$var), sub(re, "\\2", x$var), NA)))
    x <- do.call(rbind, lapply(seq_len(nrow(x)), function(i) data.frame(var = x$var[i], label = x$label[i],
           wave = if (is.na(w[i])) all_w else w[i], stringsAsFactors = FALSE)))
    d <- haven::read_dta(f, col_select = dplyr::all_of(unique(c(intersect(paste0("inw", all_w), H$var), x$var))))
    x$n_valid <- vapply(seq_len(nrow(x)), function(i) { v <- d[[x$var[i]]]; iw <- paste0("inw", x$wave[i])
      r <- if (iw %in% names(d)) as.numeric(d[[iw]]) %in% 1 else TRUE
      sum((!is.na(v) & is.na(.aging_na_reason(v)))[r]) }, integer(1))
    data.frame(study = s, wave = x$wave, year = unname(AGING_WAVE_YEAR[[s]][as.character(x$wave)]), kind = "harmonized",
               var = x$var, label = x$label, label_cn = "", file = "harmonized", ncol = nrow(H), n_valid = x$n_valid,
               note = ifelse(x$n_valid == 0, "⚠️本波没有有效值", ""), stringsAsFactors = FALSE)
  })
}

aging_find_vars <- function(pattern, manifest, studies = manifest$raw$study, where = c("both", "var", "label"),
                            layer = c("raw", "harmonized")) {
  where <- match.arg(where); layer <- match.arg(layer)
  res <- if (layer == "harmonized") .aging_find_harm(pattern, manifest, studies, where) else lapply(intersect(studies, manifest$raw$study), function(s) {
    ix <- .aging_load_index(s, manifest)
    hit <- switch(where, var = grepl(pattern, ix$var, ignore.case = TRUE),
                  label = grepl(pattern, ix$label, ignore.case = TRUE),
                  both = grepl(pattern, ix$var, ignore.case = TRUE) | grepl(pattern, ix$label, ignore.case = TRUE))
    ix <- ix[hit, ]; if (!nrow(ix)) return(NULL)
    cf <- .aging_canonical(s, ix$file); ix$role <- cf$role; ix$canon <- cf$canon
    sdir <- manifest$raw$dir[manifest$raw$study == s]

    ok <- mapply(function(cn, v) file.exists(file.path(sdir, cn)) && v %in% .aging_header(file.path(sdir, cn))$var,
                 ix$canon, ix$var)
    ix$canon[!ok] <- ix$file[!ok]
    lab_cn <- ix[ix$role == "中文标签副本", c("canon", "var", "label")]; names(lab_cn)[3] <- "label_cn"
    en <- ix[ix$role != "中文标签副本" | !ok, ]
    if (!nrow(en)) en <- ix
    en <- en[order(en$role != "原版"), ]; en <- en[!duplicated(paste(en$canon, en$var)), ]
    en <- merge(en, lab_cn[!duplicated(paste(lab_cn$canon, lab_cn$var)), ], by = c("canon", "var"), all.x = TRUE)
    fix <- en$role == "中文标签副本" & en$canon != en$file
    if (any(fix)) en$label[fix] <- mapply(function(cn, v) { h <- .aging_header(file.path(sdir, cn)); h$label[h$var == v][1] },
                                          en$canon[fix], en$var[fix], USE.NAMES = FALSE)
    fw <- .aging_file_wave(s, en$canon, manifest)
    data.frame(study = s, wave = fw$wave, year = fw$year, kind = fw$kind, var = en$var, label = en$label,
               label_cn = ifelse(is.na(en$label_cn), "", en$label_cn), file = en$canon,
               ncol = vapply(file.path(sdir, en$canon), function(p) nrow(.aging_header(p)), integer(1)),
               note = ifelse(en$role == "原版" | en$canon != en$file, "",
                             ifelse(en$role == "插补堆叠x5", "⚠️多重插补堆叠(一人5行)，普通分析不要用",
                                    paste0("⚠️仅见于", en$role))),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, res)
  if (is.null(out)) { cat("🔍 没有匹配:", pattern, "\n"); return(invisible(NULL)) }
  out <- out[order(out$study, out$var, out$wave), ]; rownames(out) <- NULL
  cat(sprintf("🔍 '%s' 命中 %d 条（%d 个变量）\n", pattern, nrow(out), length(unique(paste(out$study, out$var)))))
  out
}
