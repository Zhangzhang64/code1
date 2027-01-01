.SPEC_VAR_COLS <- c("name", "concept", "label_regex", "domain", "fill", "skip_if", "note")
.SPEC_SRC_COLS <- c("name", "study", "wave", "file", "var", "value_map", "combine", "note", "join", "codebook")
.SPEC_EXP_COLS <- c("name", "study", "check", "reason")
.SPEC_KEYS <- c("study", "wave", "year", "pid", "uid", "inw", "iwy")

AGING_HRS_LETTER <- setNames(c("K", "L", "M", "N", "O", "P", "Q", "R", "S"), 8:16)

.spec_expand <- function(s, manifest) {
  out <- list()
  for (i in seq_len(nrow(s))) for (w in .spec_nums(s$wave[i])) {
    r <- s[i, ]; r$wave <- as.integer(w); yr <- as.character(AGING_WAVE_YEAR[[r$study]][as.character(w)])
    ph <- function(x) { for (k in list(c("{w}", w), c("{ww}", sprintf("%02d", w)), c("{yyyy}", yr), c("{yy}", substr(yr, 3, 4)),
                                       c("{L}", AGING_HRS_LETTER[as.character(w)]))) x <- gsub(k[1], k[2], x, fixed = TRUE); x }
    r$file <- ph(r$file); r$var <- ph(r$var); r$codebook <- ph(r$codebook)
    if (grepl("*", r$file, fixed = TRUE) && !is.null(manifest)) {
      sdir <- manifest$raw$dir[manifest$raw$study == r$study]; g <- Sys.glob(file.path(sdir, r$file))
      if (length(g) == 1) r$file <- substring(g, nchar(sdir) + 2) else r$file <- paste0(r$file, "（通配匹配到 ", length(g), " 个文件）")
    }
    out[[length(out) + 1]] <- r
  }
  do.call(rbind, out)
}

aging_read_spec <- function(dir, manifest = NULL) {
  rd <- function(f, cols) {
    x <- utils::read.csv(file.path(dir, f), colClasses = "character", na.strings = character(),
                         strip.white = TRUE, fileEncoding = "UTF-8-BOM", check.names = FALSE)
    for (cc in setdiff(c("join", "codebook"), names(x))) x[[cc]] <- rep("", nrow(x))
    miss <- setdiff(cols, names(x))
    if (length(miss)) stop("❌ ", f, " 缺少列：", paste(miss, collapse = ", "))
    x[cols]
  }
  v <- rd("variables.csv", .SPEC_VAR_COLS); s <- rd("sources.csv", .SPEC_SRC_COLS)
  if (anyDuplicated(v$name)) stop("❌ variables.csv 里变量名重复：", paste(unique(v$name[duplicated(v$name)]), collapse = ", "))
  bad <- setdiff(s$name, v$name)
  if (length(bad)) stop("❌ sources.csv 里这些变量没有在 variables.csv 定义：", paste(unique(bad), collapse = ", "))
  bad <- setdiff(s$study, AGING_STUDIES)
  if (length(bad)) stop("❌ sources.csv 的 study 写错（应为 ", paste(AGING_STUDIES, collapse = "/"), "）：", paste(unique(bad), collapse = ", "))
  s <- .spec_expand(s, manifest); rownames(s) <- NULL
  if (anyDuplicated(s[c("name", "study", "wave", "file", "var")])) stop("❌ sources.csv 展开后有重复来源行，检查 wave 范围是否重叠")
  e <- if (file.exists(file.path(dir, "explain.csv"))) rd("explain.csv", .SPEC_EXP_COLS) else
    data.frame(name = character(), study = character(), check = character(), reason = character())
  cat(sprintf("📋 规格：%d 个变量，%d 行来源（展开后），%d 条产出说明\n", nrow(v), nrow(s), nrow(e)))
  list(variables = v, sources = s, explain = e, manifest = manifest)
}

.spec_nums <- function(s) unlist(lapply(trimws(strsplit(s, ",")[[1]]), function(t) {
  if (grepl("^-?[0-9.]+:-?[0-9.]+$", t)) { r <- as.numeric(strsplit(sub("^(-?[0-9.]+):", "\\1 ", t), " ")[[1]]); seq(r[1], r[2]) }
  else { n <- suppressWarnings(as.numeric(t)); if (is.na(n)) stop("❌ 无法识别的取值：'", t, "'"); n }
}))

.spec_map <- function(vm) {
  if (trimws(vm) == "keep") vm <- "else=keep"
  if (trimws(vm) == "") stop("❌ value_map 不能为空（连续变量写 keep；分类变量逐码写 码=值）")
  lapply(strsplit(vm, ";")[[1]], function(r) {
    p <- trimws(strsplit(r, "=")[[1]])
    if (length(p) != 2 || !grepl("^(-?[0-9.]+|NA|keep)$", p[2]))
      stop("❌ value_map 写法错误：'", r, "'（应为 码=值; 码=值，如 1,6=1; 4,5=0; 8,9=NA; else=keep）")

    if (p[1] == "else" && p[2] != "keep") stop("❌ value_map 里 else 只能写 else=keep；分类变量要把每个码逐一写出：'", r, "'")
    if (p[1] == "else") return(list(from = "else", to = p[2]))
    tk <- trimws(strsplit(p[1], ",")[[1]]); isr <- grepl(":", tk)
    rng <- matrix(suppressWarnings(as.numeric(unlist(strsplit(tk[isr], ":")))), ncol = 2, byrow = TRUE)
    if (anyNA(rng)) stop("❌ value_map 区间写法错误：'", r, "'（应为 a:b，如 -9:-1=NA、80:1e6=NA）")
    list(from = if (any(!isr)) .spec_nums(paste(tk[!isr], collapse = ",")) else numeric(), rng = rng, to = p[2])
  })
}

.spec_in <- function(x, r) { hit <- x %in% r$from
  for (k in seq_len(nrow(r$rng))) hit <- hit | (!is.na(x) & x >= r$rng[k, 1] & x <= r$rng[k, 2]); hit }

.spec_apply <- function(x, rules) {
  x <- as.numeric(haven::zap_labels(x)); out <- rep(NA_real_, length(x)); done <- is.na(x)
  for (r in rules) {
    hit <- !done & (if (identical(r$from, "else")) TRUE else .spec_in(x, r))
    out[hit] <- switch(r$to, keep = x[hit], `NA` = NA_real_, as.numeric(r$to)); done <- done | hit
  }
  attr(out, "uncovered") <- sort(unique(x[!done]))
  out
}

.spec_domain <- function(dom) {
  if (grepl("^\\[.*\\]$", dom)) {
    r <- as.numeric(strsplit(gsub("[][ ]", "", dom), ",")[[1]])
    if (length(r) != 2 || anyNA(r)) stop("❌ domain 区间写法错误：'", dom, "'（如 [0,120]）")
    function(x) x >= r[1] & x <= r[2]
  } else { vals <- .spec_nums(dom); function(x) x %in% vals }
}

.spec_path <- function(row, manifest) {
  if (row$file == "harmonized") return(manifest$harmonized$file[manifest$harmonized$study == row$study][1])
  file.path(manifest$raw$dir[manifest$raw$study == row$study], row$file)
}
.spec_vars <- function(v) trimws(strsplit(v, ";")[[1]])

.spec_cb_cache <- new.env()
.spec_read_cb <- function(p) {
  if (is.null(.spec_cb_cache[[p]])) .spec_cb_cache[[p]] <- iconv(readLines(p, warn = FALSE), "latin1", "UTF-8", sub = "?")
  .spec_cb_cache[[p]]
}
.spec_codebook <- function(sdir, pat, var) {
  for (p in Sys.glob(file.path(sdir, pat))) {
    L <- .spec_read_cb(p); i <- grep(paste0("^", var, "\\s"), L, ignore.case = TRUE)[1]
    if (is.na(i)) next
    j <- grep("^\\s*\\.{10,}", L); j <- j[j > i][1]; e <- grep("^={10,}", L); e <- e[e > i][1]
    if (is.na(j) || (!is.na(e) && e < j)) next
    blk <- L[(j + 1):(if (is.na(e)) length(L) else e - 1)]
    m <- regmatches(blk, regexec("^\\s*[0-9]*\\s+(-?[0-9]+)\\.\\s+(.+?)\\s*$", blk, perl = TRUE)); m <- Filter(length, m)
    if (length(m)) return(setNames(as.numeric(vapply(m, `[`, "", 2)), vapply(m, `[`, "", 3)))
  }
  NULL
}

.SPEC_STOP <- c("have", "been", "that", "this", "with", "from", "your", "does", "other", "than", "some", "know", "dont",
                "refused", "refusal", "refuse", "answer", "applicable", "missing", "respondent", "ascertained", "inapplicable")
.spec_tokens <- function(s) { w <- unique(tolower(unlist(strsplit(s, "[^A-Za-z]+")))); w[nchar(w) >= 4 & !w %in% .SPEC_STOP] }

.spec_why <- function(spec, nm, st, check) { E <- spec$explain; if (is.null(E) || !nrow(E)) return("")
  n <- E$reason[E$name == nm & E$study %in% c(st, "") & E$check == check]; paste(unique(n[n != ""]), collapse = " | ") }

.spec_res <- function(name, study, wave, var, check, status, detail)
  data.frame(name = name, study = study, wave = wave, var = var, check = check, status = status,
             detail = detail, stringsAsFactors = FALSE)

.spec_gate <- function(res, stage, out_dir) {
  if (!is.null(out_dir)) { dir.create(file.path(out_dir, "reports"), recursive = TRUE, showWarnings = FALSE)
    f <- file.path(out_dir, "reports", paste0("verify_", stage, ".csv"))
    utils::write.csv(res, f, row.names = FALSE, fileEncoding = "UTF-8") }
  bad <- res[res$status %in% c("FAIL", "NOTE"), ]
  n_ok <- sum(res$status %in% c("OK", "已说明"))
  if (!nrow(bad)) { cat(sprintf("✅ 自检[%s]通过：%d 项（其中已说明 %d 项）\n", stage, n_ok, sum(res$status == "已说明"))); return(invisible(res)) }
  cat(sprintf("❌ 自检[%s]未通过：FAIL %d 项、待说明 NOTE %d 项\n", stage, sum(bad$status == "FAIL"), sum(bad$status == "NOTE")))
  print(utils::head(bad[, c("status", "name", "study", "wave", "var", "check", "detail")], 40), row.names = FALSE)
  stop("❌ 自检未通过。FAIL → 改规格；NOTE → 先查清原因、能改规格就改规格（",
       if (stage == "spec") "码义不一致：对照 codebook/值标签改 value_map" else "高缺失：fill/skip_if/补波次，见 SKILL.md 第 5 步",
       "）；确实无法消除的在 spec/explain.csv 写一行 name,study,check,reason（check 照抄本表）。全表见 reports/verify_", stage, ".csv", call. = FALSE)
}

aging_spec_rows <- function(hits, name) data.frame(name = name, study = hits$study, wave = hits$wave, file = hits$file,
  var = hits$var, value_map = "", combine = "", note = "", join = "", codebook = "", stringsAsFactors = FALSE)

aging_check_spec <- function(spec, manifest, out_dir = NULL) {
  V <- spec$variables; S <- spec$sources; res <- list(); rev <- list(); pairs <- list()
  add <- function(...) res[[length(res) + 1]] <<- .spec_res(...)
  S$path <- vapply(seq_len(nrow(S)), function(i) .spec_path(S[i, ], manifest), character(1))
  for (p in unique(S$path)) {
    rows <- which(S$path %in% p)
    if (is.na(p) || !file.exists(p)) { for (i in rows) add(S$name[i], S$study[i], S$wave[i], S$var[i], "文件存在", "FAIL",
      paste0("找不到文件 ", S$file[i], "（用 aging_find_vars() 给出的 file）")); next }
    h <- .aging_header(p)
    need <- unique(unlist(lapply(S$var[rows], .spec_vars)))
    real <- h$var[match(tolower(need), tolower(h$var))]
    iw <- if (S$file[rows[1]] == "harmonized") intersect(paste0("inw", S$wave[rows]), h$var) else character()
    d <- haven::read_dta(p, col_select = dplyr::all_of(unique(c(real[!is.na(real)], iw))))
    for (i in rows) {
      v <- V[V$name == S$name[i], ]; rgx <- v$label_regex
      rules <- tryCatch(.spec_map(S$value_map[i]), error = function(e) conditionMessage(e))
      if (is.character(rules)) { add(S$name[i], S$study[i], S$wave[i], S$var[i], "value_map 写法", "FAIL", rules)
        rules <- list() }
      cmb <- S$combine[i]; nv <- length(.spec_vars(S$var[i]))
      if (nv > 1 && cmb == "") add(S$name[i], S$study[i], S$wave[i], S$var[i], "combine 写法", "FAIL", "一行写了多个变量，combine 必须写 any/sum/first 或表达式")
      else if (!cmb %in% c("", "any", "sum", "first") && inherits(try(parse(text = cmb), silent = TRUE), "try-error"))
        add(S$name[i], S$study[i], S$wave[i], S$var[i], "combine 写法", "FAIL", paste0("combine『", cmb, "』既不是 any/sum/first，也不是合法的 R 表达式（变量写 v1 v2 …）"))
      if (!S$join[i] %in% c("", "attach")) add(S$name[i], S$study[i], S$wave[i], S$var[i], "join 写法", "FAIL", "join 只能留空或写 attach")
      has_code <- any(vapply(rules, function(r) !identical(r$from, "else"), logical(1)))
      for (vv in .spec_vars(S$var[i])) {
        rv <- h$var[match(tolower(vv), tolower(h$var))]
        a <- function(check, status, detail) add(S$name[i], S$study[i], S$wave[i], vv, check, status, detail)
        if (is.na(rv)) { a("变量存在", "FAIL", paste0(basename(p), " 里没有 ", vv)); next }
        lab <- h$label[h$var == rv][1]; x <- d[[rv]]; vl <- attr(x, "labels")
        iwv <- paste0("inw", S$wave[i])
        if (S$file[i] == "harmonized" && iwv %in% names(d)) x <- x[as.numeric(d[[iwv]]) %in% 1]
        if (is.null(vl) && S$codebook[i] != "" && has_code) {
          vl <- .spec_codebook(manifest$raw$dir[manifest$raw$study == S$study[i]], S$codebook[i], rv)
          if (is.null(vl)) a("codebook 码表", "FAIL", paste0("在 ", S$codebook[i], " 里找不到 ", rv, " 的码表：检查路径（相对库目录，可用占位符和 *）"))
          else a("codebook 码表", "OK", paste(vl, names(vl), sep = "=", collapse = "; ")) }

        if (rgx == "") a("标签符合概念", "FAIL", "variables.csv 的 label_regex 为空：写出该概念在标签里必然出现的关键词（正则）")
        else if (!grepl(rgx, lab, ignore.case = TRUE)) a("标签符合概念", "FAIL",
          sprintf("实际标签『%s』不匹配 label_regex『%s』：取错了题，或正则要补这个库的说法", lab, rgx))
        else a("标签符合概念", "OK", lab)
        if (!is.numeric(x)) { a("取值覆盖", "FAIL", "源变量是字符型，本引擎只处理数值型；请在脚本第 3 段单独处理"); next }

        y <- .spec_apply(x, rules); unc <- attr(y, "uncovered")
        xn <- as.numeric(haven::zap_labels(x)); tb <- table(xn)
        desc <- function(k) paste0(k, if (!is.null(vl) && any(vl %in% k)) paste0("(", names(vl)[match(k, vl)], ")") else "",
                                   " ×", tb[as.character(k)])
        if (length(unc)) a("取值覆盖", "FAIL", paste0("这些实际取值没有写进 value_map：", paste(vapply(utils::head(unc, 15), desc, ""), collapse = "; ")))
        else a("取值覆盖", "OK", "")

        lab_codes <- if (is.numeric(vl)) intersect(as.numeric(vl), xn[!is.na(xn)]) else numeric()
        hid <- lab_codes[!vapply(lab_codes, function(k) any(vapply(rules, function(r) !identical(r$from, "else") && .spec_in(k, r), logical(1))), logical(1))]
        if (length(hid) && any(vapply(rules, function(r) identical(r$from, "else"), logical(1))))
          a("标签码显式处理", "FAIL", paste0("有值标签的码被 else=keep 原样保留，必须显式写出去处：", paste(vapply(hid, desc, ""), collapse = "; ")))

        if (is.null(vl) && has_code && S$codebook[i] == "" && S$file[i] != "harmonized") a("无值标签的码义依据", "FAIL",
          "源变量没有值标签：在 codebook 列写 codebook 文本文件的相对路径（可用 {yyyy} 等占位符和 *），自检从中读出每个码的含义")

        if (is.numeric(vl)) for (k in intersect(as.numeric(vl), xn[!is.na(xn)])) {
          r1 <- Filter(function(r) identical(r$from, "else") || .spec_in(k, r), rules)
          if (length(r1)) pairs[[length(pairs) + 1]] <- data.frame(i = i, g = paste(i, rv), study = S$study[i], wave = S$wave[i],
            lab = names(vl)[match(k, vl)], code = k, to = if (r1[[1]]$to == "keep") as.character(k) else r1[[1]]$to, stringsAsFactors = FALSE) }
        rev[[length(rev) + 1]] <- data.frame(name = S$name[i], concept = v$concept, study = S$study[i], wave = S$wave[i],
          file = S$file[i], var = rv, label = lab, value_map = S$value_map[i],
          observed = paste(vapply(utils::head(sort(unique(xn[!is.na(xn)])), 20), desc, ""), collapse = "; "),
          n_na = sum(is.na(xn)), na_reasons = { tb <- sort(table(.aging_na_reason(x)), decreasing = TRUE)
            paste(sprintf("%s×%d", names(tb), tb), collapse = "; ") }, stringsAsFactors = FALSE)
      }
    }
  }

  P <- do.call(rbind, pairs)
  for (nm in unique(S$name[if (is.null(P)) integer() else P$i])) {
    q <- P[S$name[P$i] == nm, ]; K <- list()
    for (gg in unique(q$g)) { qi <- q[q$g == gg, ]; ii <- qi$i[1]; tt <- lapply(qi$lab, .spec_tokens)
      for (t in unique(unlist(tt))) { has <- vapply(tt, function(z) t %in% z, logical(1)); to <- unique(qi$to[has])
        if (length(to) == 1) K[[length(K) + 1]] <- data.frame(t = t, to = to, i = ii, ex = sprintf("%s w%s %s(%s)→%s", qi$study[1], qi$wave[1],
          qi$code[has][1], qi$lab[has][1], to), stringsAsFactors = FALSE) } }
    K <- do.call(rbind, K); if (is.null(K)) next
    for (t in unique(K$t)) { kt <- K[K$t == t, ]; if (length(unique(kt$to)) < 2) next
      cnt <- table(kt$to); minor <- names(cnt)[cnt == min(cnt)]
      if (length(minor) == length(cnt)) minor <- names(cnt)
      ex <- paste(utils::head(unique(kt$ex[order(!kt$to %in% minor)]), 6), collapse = "; ")
      for (st in unique(S$study[kt$i[kt$to %in% minor]])) { y <- .spec_why(spec, nm, st, "码义不一致")
        add(nm, st, NA, "", "码义不一致", if (y != "") "已说明" else "NOTE",
            paste0("含『", t, "』的码在不同来源被映射成不同值：", ex, if (y != "") paste0(" → 说明：", y) else "")) } }
  }
  res <- do.call(rbind, res); rv <- do.call(rbind, rev)
  if (!is.null(out_dir) && !is.null(rv)) { dir.create(file.path(out_dir, "reports"), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(rv, file.path(out_dir, "reports", "spec_review.csv"), row.names = FALSE, fileEncoding = "UTF-8") }
  .spec_gate(res, "spec", out_dir)
}

.spec_combine <- function(vs, how) {
  if (how == "") { if (length(vs) > 1) stop("❌ 一行来源写了多个变量，必须在 combine 写 any/sum/first 或表达式"); return(vs[[1]]) }
  m <- do.call(cbind, vs)
  switch(how,
    any   = ifelse(rowSums(m == 1, na.rm = TRUE) > 0, 1, ifelse(rowSums(is.na(m)) == 0, 0, NA)),
    sum   = rowSums(m),
    first = do.call(dplyr::coalesce, vs),
    as.numeric(eval(parse(text = how), setNames(vs, paste0("v", seq_along(vs))))))
}

aging_build <- function(spec, manifest, out_dir = NULL) {
  aging_check_spec(spec, manifest, out_dir)
  V <- spec$variables; S <- spec$sources; log <- character()

  U <- unique(do.call(rbind, lapply(seq_len(nrow(S)), function(k) data.frame(study = S$study[k], wave = S$wave[k],
         file = S$file[k], var = .spec_vars(S$var[k]), join = S$join[k], stringsAsFactors = FALSE))))
  U <- U[!duplicated(U[c("study", "wave", "file", "var")]), ]
  U$col <- paste0(".v", seq_len(nrow(U))); ukey <- function(st, w, f, v) match(paste(st, w, f, tolower(v)), paste(U$study, U$wave, U$file, tolower(U$var)))
  parts <- list(); hatt <- list(); R <- U[U$file != "harmonized" & U$join != "attach", ]
  if (nrow(R)) { p <- aging_extract_panel(transform(R[, c("study", "wave", "file", "var")], name = R$col), manifest, na_codes = FALSE)
    log <- c(log, attr(p, "extract_log")); parts$raw <- p }
  for (s in unique(U$study[U$file == "harmonized"])) {
    H <- U[U$file == "harmonized" & U$study == s, ]; f <- manifest$harmonized$file[manifest$harmonized$study == s][1]
    h <- .aging_header(f)$var; real <- h[match(tolower(H$var), tolower(h))]
    d <- haven::read_dta(f, col_select = dplyr::all_of(unique(c(AGING_HARM_ID[[s]], intersect(paste0("inw", H$wave), h), real))))
    pid <- .aging_harm_pid(d, s)
    for (w in unique(H$wave)) {
      iw <- paste0("inw", w); kw <- which(H$wave == w)
      wc <- unique(real[kw][grepl(paste0("^[a-z]", w, "[a-z]"), real[kw])])
      keep <- if (iw %in% names(d)) as.numeric(d[[iw]]) %in% 1 else if (length(wc)) rowSums(!is.na(d[wc])) > 0 else if (all(H$join[kw] == "attach")) rep(TRUE, nrow(d)) else
        stop("❌ ", basename(f), " 没有 ", iw, " 列、第 ", w, " 波又只取了跨波不变的变量（", paste(real[kw], collapse = ", "), "），无法判断谁在本波受访：这些来源行写 join = attach")
      x <- data.frame(study = s, wave = w, year = unname(AGING_WAVE_YEAR[[s]][as.character(w)]), pid = pid[keep], stringsAsFactors = FALSE)
      for (k in kw) x[[H$col[k]]] <- d[[real[k]]][keep]
      att <- H$col[kw][H$join[kw] == "attach"]
      if (length(att)) hatt[[paste(s, w)]] <- x[c("study", "wave", "pid", att)]
      if (length(att) < length(kw)) parts[[paste(s, w)]] <- x[setdiff(names(x), att)]
      cat(sprintf("✅ %s 第%s波(harmonized, %s): %d 人\n", s, w, if (iw %in% names(d)) "inw==1" else "无 inw 列，按本波所取变量有值", nrow(x)))
    }
  }
  hp <- if (any(names(parts) != "raw")) aging_bind(parts[names(parts) != "raw"])
  base <- if (is.null(parts$raw)) hp else if (is.null(hp)) parts$raw else
    dplyr::full_join(parts$raw, hp, by = c("study", "wave", "year", "pid"))

  A <- U[U$join == "attach" & U$file != "harmonized", ]; n0 <- nrow(base)
  if (nrow(A)) { a <- aging_extract_panel(transform(A[, c("study", "wave", "file", "var")], name = A$col), manifest, na_codes = FALSE)
    log <- c(log, attr(a, "extract_log"))
    base <- dplyr::left_join(base, a[, setdiff(names(a), "year")], by = c("study", "wave", "pid")) }
  for (a in hatt) base <- dplyr::left_join(base, a, by = c("study", "wave", "pid"))
  stopifnot(nrow(base) == n0)
  out <- base[, c("study", "wave", "year", "pid")]; conf <- list(); part <- list()
  for (nm in V$name[V$name %in% S$name]) {
    val <- rep(NA_real_, nrow(base))
    for (k in which(S$name == nm)) {
      in_sw <- base$study == S$study[k] & base$wave == S$wave[k]
      rules <- .spec_map(S$value_map[k])
      vs <- lapply(.spec_vars(S$var[k]), function(v) .spec_apply(base[[U$col[ukey(S$study[k], S$wave[k], S$file[k], v)]]][in_sw], rules))
      r <- .spec_combine(vs, S$combine[k]); old <- val[in_sw]; both <- !is.na(old) & !is.na(r)
      if (any(both)) conf[[length(conf) + 1]] <- data.frame(name = nm, study = S$study[k], wave = S$wave[k],
        n_both = sum(both), n_diff = sum(old[both] != r[both]), check = "多来源不一致", detail = "", keys = "", stringsAsFactors = FALSE)
      if (length(vs) > 1 && S$combine[k] %in% c("any", "sum")) {
        pr <- is.na(r) & rowSums(!is.na(do.call(cbind, vs))) > 0
        if (sum(pr) >= 50) { vn <- .spec_vars(S$var[k])
          raw <- vapply(vn, function(v) as.character(haven::zap_labels(base[[U$col[ukey(S$study[k], S$wave[k], S$file[k], v)]]][in_sw][pr])), character(sum(pr)))
          pat <- apply(raw, 1, function(z) paste(paste0(vn, "=", z)[!is.na(z)], collapse = " & ")); tb <- sort(table(pat), decreasing = TRUE)
          sk <- rowSums(is.na(raw)) > 0
          txt <- c(sprintf("其中 %d 人有题原始数据为空，%d 人每题都有原始值（是 value_map 映射成 NA 的码让结果为 NA）", sum(sk), sum(!sk)),
                   sprintf("最常见的原始取值（没列出的题为空）：%s", paste(utils::head(sprintf("%s：%d 人", names(tb), tb), 3), collapse = "；")))
          keys <- character()
          if (sum(sk) >= 50) { top <- names(sort(table(pat[sk]), decreasing = TRUE))[1]; ans <- vn[!is.na(raw[sk, , drop = FALSE][match(top, pat[sk]), ])]
            if (S$file[k] != "harmonized" && S$codebook[k] != "") {
              sdir <- manifest$raw$dir[manifest$raw$study == S$study[k]]; base_cd <- .spec_codebook_cond(sdir, S$codebook[k], ans[1])
              extra <- unique(unlist(lapply(utils::head(setdiff(vn, ans), 5), function(v) setdiff(.spec_codebook_cond(sdir, S$codebook[k], v), base_cd))))
              if (length(extra)) txt <- c(txt, sprintf("codebook 里没答的题比 %s 多出的提问条件：%s", ans[1], substr(paste(extra, collapse = " "), 1, 300))) }
            txt <- c(txt, sprintf(paste0("→ 原始为空的是组内跳问时：把答了的题登记为 . 开头的辅助变量（value_map = keep），在 %s 的 skip_if 里按条件补值，",
                                         "多级条件用 | 连起来（如 '.gate == 0 | (.gate == 1 & .%s == 5) -> 0'）"), nm, tolower(ans[1])))
            keys <- tolower(ans) }
          if (sum(!sk) >= 50) txt <- c(txt, "→ 映射成 NA 的码：到 spec_review.csv / codebook 查这些码的含义，是真缺失还是该归入某一类；确属缺失就在 explain.csv 说明")
          part[[length(part) + 1]] <- list(name = nm, study = S$study[k], wave = S$wave[k], pid = base$pid[in_sw][pr],
                                           detail = paste(txt, collapse = "；"), keys = paste(keys, collapse = ";")) }
      }
      val[in_sw] <- dplyr::coalesce(old, r)
    }
    out[[nm]] <- val
  }
  bad <- setdiff(V$fill, c("", "down", "no")); if (length(bad)) stop("❌ fill 只能留空、写 down 或 no（明示不填补）：", paste(bad, collapse = ", "))
  for (nm in V$name[V$fill == "down"]) {
    n0 <- sum(is.na(out[[nm]]))
    out <- out %>% dplyr::arrange(study, pid, wave) %>% dplyr::group_by(study, pid) %>%
      tidyr::fill(dplyr::all_of(nm), .direction = "down") %>% dplyr::ungroup() %>% as.data.frame()
    log <- c(log, sprintf("向前填补 %s：补上 %d 个", nm, n0 - sum(is.na(out[[nm]]))))
  }
  for (k in which(V$skip_if != "")) {
    nm <- V$name[k]; p <- trimws(strsplit(V$skip_if[k], "->", fixed = TRUE)[[1]])
    if (length(p) != 2) stop("❌ skip_if 写法：'条件 -> 值'，如 'smoke_ever == 0 -> 0'；现在是：", V$skip_if[k])
    cnd <- eval(parse(text = p[1]), out) %in% TRUE
    src <- paste(out$study, out$wave) %in% paste(S$study, S$wave)[S$name == nm]
    hit <- is.na(out[[nm]]) & cnd & src
    out[[nm]][hit] <- as.numeric(p[2]); log <- c(log, sprintf("跳问补值 %s（%s）：补上 %d 个", nm, V$skip_if[k], sum(hit)))
    if (is.na(as.numeric(p[2]))) next
    for (g in split(which(src), paste(out$study, out$wave)[src])) {
      a <- g[!cnd[g]]; ms <- sum(is.na(out[[nm]][a]))
      if (length(a) >= 50 && ms > 0.5 * length(a) && any(hit[g])) conf[[length(conf) + 1]] <- data.frame(name = nm, study = out$study[g[1]],
        wave = out$wave[g[1]], n_both = length(a), n_diff = ms, check = "跳问补值后偏倚", keys = "", stringsAsFactors = FALSE,
        detail = sprintf("本波均值 %.3f（含 skip_if 补的 %d 个 %s）；只看该问且有值的人均值 %.3f → 要么补上该问的人（fill/第二来源），要么别用这一波的均值",
                         mean(out[[nm]][g], na.rm = TRUE), sum(hit[g]), p[2], mean(out[[nm]][a], na.rm = TRUE)))
    }
  }
  for (p in part) {
    i <- out$study == p$study & out$wave == p$wave; left <- sum(is.na(out[[p$name]][i & out$pid %in% p$pid]))
    if (left >= 50 && left >= 0.02 * sum(i)) conf[[length(conf) + 1]] <- data.frame(name = p$name, study = p$study, wave = p$wave,
      n_both = sum(i), n_diff = left, check = "部分作答", detail = p$detail, keys = p$keys, stringsAsFactors = FALSE)
  }
  keep <- V$name[!startsWith(V$name, ".")]
  out <- out[order(out$study, out$wave, out$pid), c("study", "wave", "year", "pid", intersect(keep, names(out)))]
  rownames(out) <- NULL
  for (nm in intersect(V$name, names(out))) attr(out[[nm]], "label") <- V$concept[V$name == nm]
  if (length(log)) cat(paste0("  ℹ️ ", log), sep = "\n")
  attr(out, "build_log") <- log; attr(out, "conflicts") <- do.call(rbind, conf)
  attr(out, "source") <- S[, c("name", "study", "wave", "file", "var")]
  out
}

.spec_cols_cache <- new.env()
.spec_cols <- function(p, cols) {
  have <- .spec_cols_cache[[p]]; need <- setdiff(cols, names(have))
  if (length(need)) { add <- haven::read_dta(p, col_select = dplyr::all_of(need))
    have <- if (is.null(have)) add else dplyr::bind_cols(have, add); .spec_cols_cache[[p]] <- have }
  have[cols]
}

.spec_hints <- function(spec, df, nm, st, w, no_skip = FALSE) {
  V <- spec$variables; out <- character(); keys <- character(); skip <- character()
  if (V$fill[V$name == nm] == "") {
    d <- df[df$study == st, ]; cd <- strsplit(V$skip_if[V$name == nm], "->", fixed = TRUE)[[1]][1]
    if (!is.na(cd) && nzchar(trimws(cd)) && all(all.vars(parse(text = cd)) %in% names(d)))
      d <- d[!(eval(parse(text = cd), d) %in% TRUE), ]
    ok <- !is.na(d[[nm]]); first <- tapply(d$wave[ok], d$pid[ok], min)
    iw <- d$wave == w; pr <- iw & !is.na(first[d$pid]) & first[d$pid] < w; miss <- iw & !ok; n <- sum(miss & pr)
    p1 <- mean(!ok[pr]); p0 <- mean(!ok[iw & !pr])
    if (sum(pr) >= 50 && p1 >= 0.8 && p0 <= 0.2) { skip <- c(skip, "fill")
      out <- c(out, sprintf("数据证明本题只问新受访者：往期有值的 %d 人里 %.0f%% 本波没值，往期没值的人只有 %.0f%% 缺失 → 设 fill = down（不填补，本波就只剩新受访者的值）", sum(pr), 100 * p1, 100 * p0)) }
    else if (n >= max(20, 0.1 * sum(miss))) { keys <- c(keys, "fill")
      out <- c(out, sprintf("缺失的 %d 人里 %d 人在往期波次有值 → 若该题只问新受访者/只问有变化者，设 fill = down", sum(miss), n)) }
  }
  S <- spec$sources[spec$sources$name == nm & spec$sources$study == st & spec$sources$wave == w, ]
  if (is.null(spec$manifest)) return(list(text = out, keys = keys, skip = skip))
  for (k in seq_len(nrow(S))) {
    p <- .spec_path(S[k, ], spec$manifest); if (is.na(p) || !file.exists(p)) next
    h <- .aging_header(p); used <- tolower(.spec_vars(S$var[k])); xv <- h$var[match(used[1], tolower(h$var))]
    harm <- S$file[k] == "harmonized"
    cand <- h$var[grepl(V$label_regex[V$name == nm], h$label, ignore.case = TRUE) & !tolower(h$var) %in% used]
    if (harm) { pre <- sub("[0-9].*$", "", tolower(xv)); b <- sub("^[a-z]+[0-9]+", "", tolower(xv)); cb <- sub("^[a-z]+[0-9]+", "", tolower(cand))
      cand <- cand[grepl(paste0("^", pre, w, "[a-z]"), tolower(cand)) & (startsWith(cb, b) | startsWith(b, cb))] }
    if (length(cand) > 40) cand <- character()
    pos <- match(xv, h$var); prev <- if (harm || pos < 2) character() else setdiff(h$var[max(1, pos - 30):(pos - 1)], cand)
    d <- .spec_cols(p, unique(c(xv, cand, prev, if (harm) AGING_HARM_ID[[st]])))
    if (harm) d <- d[.aging_harm_pid(d, st) %in% df$pid[df$study == st & df$wave == w], ]
    M <- is.na(d[[xv]])

    vals <- function(z) { z <- suppressWarnings(as.numeric(haven::zap_labels(z))); tb <- table(z); as.numeric(names(tb)[tb >= 0.01 * sum(tb)]) }
    vx <- vals(d[[xv]]); cand <- cand[vapply(cand, function(cv) { vc <- vals(d[[cv]])
      length(vx) && length(vc) && length(intersect(vx, vc)) / length(union(vx, vc)) >= 0.5 }, logical(1))]
    if (length(cand)) { cov <- vapply(cand, function(cv) mean(!is.na(d[[cv]][M])), numeric(1))
      for (cv in utils::head(cand[order(-cov)][sort(-cov) <= -0.5], 3)) { keys <- c(keys, cv)
        out <- c(out, paste0(sprintf("同文件 %s『%s』标签相近、取值相同，能补上 %s 缺失者的 %.0f%% → 若是同一题的预填/汇总版，作为第二来源（var 写 a;b，combine = first）；若是相关的上一级题（如「曾经」之于「现在」），登记为 . 开头的辅助变量，用于 skip_if（如 '.x == 0 -> 0'）",
                              cv, h$label[h$var == cv], xv, 100 * cov[cv]),
                      if (harm) "（harmonized 里同概念的另一版本——如后缀 a 的 shlta——常是另一套量表：看 spec_review.csv 两者的码义，不同就不能合并，在 explain.csv 说明）" else "")) } }
    if (!harm && S$codebook[k] != "") {
      vs <- utils::head(h$var[tolower(h$var) %in% used], 5)
      cds <- vapply(vs, function(v) paste(.spec_codebook_cond(spec$manifest$raw$dir[spec$manifest$raw$study == st], S$codebook[k], v), collapse = " "), "")
      for (cd in unique(cds[nzchar(cds)])) out <- c(out, sprintf("codebook 里 %s 的提问条件：%s", paste(vs[cds == cd], collapse = "/"), substr(cd, 1, 300))) }
    if (sum(M) >= 50 && !no_skip) for (yv in prev) {
      y <- suppressWarnings(as.numeric(haven::zap_labels(d[[yv]]))); tb <- table(y[M]); if (!length(tb)) next
      v <- as.numeric(names(tb)[which.max(tb)])
      if (!(mean(y[M] %in% v) >= 0.9 && mean(!y[!M] %in% v) >= 0.9)) next
      g <- y %in% v; others <- setdiff(names(d), c(xv, yv))
      if (length(others) && mean(rowSums(!is.na(d[g, others, drop = FALSE])) == 0) >= 0.9) {
        keys <- c(keys, "attach")
        out <- c(out, sprintf("%s = %s 的人几乎所有题都缺失 → 多半是没受访的人被带进来了（跨波名册/含未受访成员的文件要写 join = attach），不是跳问", yv, v)); next }
      { skip <- c(skip, tolower(yv))
        out <- c(out, sprintf(paste0("紧挨在前的 %s『%s』= %s 的人都没被问 %s → 这是跳问，照这样改规格：variables.csv 加辅助变量 .%s_gate",
                                     "（点号开头 = 不输出、不占用户要的变量数；label_regex 能匹配上面的标签，domain 按取值写）；sources.csv 同库同波加一行 var = %s、value_map = keep",
                                     "（多波用 {L}/{w} 占位符）；%s 的 skip_if 写 '.%s_gate == %s -> 0'（结构性取值不是 0 就改成对应值；codebook 提问条件有多级时照条件写全）"),
                              yv, h$label[h$var == yv], v, xv, nm, yv, nm, nm, v)) } }
  }
  list(text = unique(out), keys = unique(keys), skip = unique(skip))
}

.spec_codebook_cond <- function(sdir, pat, var) {
  for (p in Sys.glob(file.path(sdir, pat))) {
    L <- .spec_read_cb(p); i <- grep(paste0("^", var, "\\s"), L, ignore.case = TRUE)[1]; if (is.na(i)) next
    b <- grep("^={10,}", L); b <- b[b < i]; b <- if (length(b)) max(b) else max(1, i - 15)
    return(trimws(grep("\\bIF\\b|ASK", L[b:(i - 1)], value = TRUE)))
  }
  character()
}

.spec_skip_vars <- function(spec, nm, st) {
  cond <- strsplit(spec$variables$skip_if[spec$variables$name == nm], "->", fixed = TRUE)[[1]][1]
  if (is.na(cond) || !nzchar(trimws(cond))) return(character())
  S <- spec$sources; refs <- intersect(all.vars(parse(text = cond)), spec$variables$name)
  tolower(unlist(lapply(S$var[S$name %in% refs & S$study == st], .spec_vars)))
}

aging_verify_output <- function(df, spec, conflicts = NULL, out_dir = NULL, max_missing = 0.2) {
  V <- spec$variables; S <- spec$sources; res <- list()
  add <- function(...) res[[length(res) + 1]] <<- .spec_res(...)
  note <- function(nm, st, w, check, detail, hint = NULL) { y <- .spec_why(spec, nm, st, check)
    if (length(hint$text)) detail <- paste0(detail, "｜数据线索：", paste(hint$text, collapse = "；"))
    unanswered <- hint$keys[!vapply(hint$keys, function(k) grepl(if (k == "fill") "fill|向前填补" else k, y, ignore.case = TRUE), logical(1))]
    unskipped <- hint$skip[!vapply(hint$skip, function(v) if (v == "fill") V$fill[V$name == nm] != "" else v %in% .spec_skip_vars(spec, nm, st), logical(1))]
    if (length(unskipped)) add(nm, st, w, "", check, "FAIL", paste0(detail, " → 数据证明的结构性缺失，写说明不能代替，只能改规格：",
      if ("fill" %in% unskipped) "设 fill = down（往期值确实不能沿用时写 fill = no 明示）；",
      if (any(unskipped != "fill")) paste0("把 ", paste(setdiff(unskipped, "fill"), collapse = ", "), " 登记为 . 开头的辅助变量并在本变量的 skip_if 里用它",
        "（跳问补值是照问卷逻辑还原，不是插补）；被跳过的人取值确实未知（如随机分卷）时写 '条件 -> NA' 明示")))
    else if (y != "" && length(unanswered)) add(nm, st, w, "", check, "FAIL", paste0(detail, " → 说明没有回应这些线索：", paste(unanswered, collapse = ", "),
      "（先按线索修规格；确认不适用，就在 explain.csv 的 reason 里写出该变量名/fill 及不适用的理由）"))
    else add(nm, st, w, "", check, if (y != "") "已说明" else "NOTE", if (y != "") paste0(detail, " → 说明：", y) else detail) }

  harm_why <- function(nm, st, w, i, x) {
    k <- which(S$name == nm & S$study == st & S$wave == w & S$file == "harmonized")[1]
    if (is.na(k) || is.null(spec$manifest)) return(integer())
    p <- .spec_path(S[k, ], spec$manifest); if (is.na(p) || !file.exists(p)) return(integer())
    h <- .aging_header(p); v <- h$var[match(tolower(.spec_vars(S$var[k])[1]), tolower(h$var))]
    d <- .spec_cols(p, unique(c(AGING_HARM_ID[[st]], v)))
    sort(table(.aging_na_reason(d[[v]])[match(df$pid[i & is.na(x)], .aging_harm_pid(d, st))]), decreasing = TRUE)
  }
  empty_sw <- character()

  for (sw in split(S[!startsWith(S$name, "."), c("study", "wave", "name")], paste(S$study, S$wave)[!startsWith(S$name, ".")])) {
    x <- S[S$study == sw$study[1] & !startsWith(S$name, "."), ]
    pers <- c(V$name[V$fill == "down"], x$name[duplicated(paste(x$name, x$file, tolower(x$var)))])
    i <- df$study == sw$study[1] & df$wave == sw$wave[1]; vs <- setdiff(intersect(unique(sw$name), names(df)), pers); if (!any(i) || !length(vs)) next
    na <- is.na(df[i, vs, drop = FALSE]); e <- rowSums(!na) == 0; expect <- prod(colMeans(na))
    if (mean(e) > 0.1 && mean(e) > 3 * expect) { empty_sw <- c(empty_sw, paste(sw$study[1], sw$wave[1]))
      add("", sw$study[1], sw$wave[1], "", "整行全空", "FAIL", sprintf("%d / %d 行（%.0f%%，按各变量缺失率只应有 %.1f%%）在本波所有变量上都缺失：多半带进了没受访的人（跨波名册、含未受访成员的文件要写 join = attach）",
                                                                  sum(e), length(e), 100 * mean(e), 100 * expect)) }
  }
  keys <- intersect(c("study", "pid", "wave"), names(df)); nd <- sum(duplicated(df[keys]))
  add("", "", NA, "", "主键唯一", if (nd) "FAIL" else "OK", sprintf("%s 重复 %d 行", paste(keys, collapse = "+"), nd))
  extra <- setdiff(names(df), c(.SPEC_KEYS, V$name))
  if (length(extra)) add(paste(extra, collapse = ","), "", NA, "", "每列都有规格", "FAIL",
    "这些列不在 variables.csv：派生/聚合出的列也要登记 concept、domain（没有来源行）")
  for (nm in V$name[!startsWith(V$name, ".")]) {
    if (!nm %in% names(df)) { add(nm, "", NA, "", "变量存在", "FAIL", "variables.csv 里有、数据里没有"); next }
    x <- as.numeric(haven::zap_labels(df[[nm]])); ok <- .spec_domain(V$domain[V$name == nm])(x)
    bad <- !is.na(x) & !ok
    if (any(bad)) { tb <- sort(table(x[bad]), decreasing = TRUE)
      add(nm, "", NA, "", "值域", "FAIL", sprintf("%d 个值超出 domain '%s'：%s", sum(bad), V$domain[V$name == nm],
          paste(utils::head(paste0(names(tb), "×", tb), 10), collapse = " "))) }
    else add(nm, "", NA, "", "值域", "OK", V$domain[V$name == nm])
    sw <- unique(if (any(S$name == nm)) S[S$name == nm, c("study", "wave")] else df[c("study", "wave")])
    for (j in seq_len(nrow(sw))) {
      i <- df$study == sw$study[j] & df$wave == sw$wave[j]; if (!any(i)) next
      pm <- mean(is.na(x[i]))
      why <- if (pm > 0 && pm < 1) harm_why(nm, sw$study[j], sw$wave[j], i, x) else integer()
      wtxt <- if (length(why)) paste0("｜harmonized 缺失原因（源文件扩展缺失码）：", paste(sprintf("%s %d 人", names(why), why), collapse = "；")) else ""
      n_st <- sum(why[!grepl("^\\.[dmr](:|$)", names(why))])
      if (pm == 1) add(nm, sw$study[j], sw$wave[j], "", "有来源却全缺失", "FAIL", sprintf("%d 行全部缺失：查 value_map/文件/合并", sum(i)))
      else if (pm > max_missing) note(nm, sw$study[j], sw$wave[j], "缺失率", sprintf("缺失 %.1f%%（%d/%d）：跳问、只问新受访者、分卷？%s", pm * 100, sum(is.na(x[i])), sum(i), wtxt),
                                      .spec_hints(spec, df, nm, sw$study[j], sw$wave[j], no_skip = paste(sw$study[j], sw$wave[j]) %in% empty_sw))
      else if (n_st >= max(50, 0.05 * sum(i))) note(nm, sw$study[j], sw$wave[j], "结构性缺失",
        sprintf("缺失 %.1f%%（%d/%d），其中 %d 人是 harmonized 按设计留空（不是没答）%s → 看标签：能从别的变量补上（同文件其他版本、往期值）就改规格；确属不适用就在 explain.csv 写原因，汇报里告诉用户这部分人为什么没有值",
                pm * 100, sum(is.na(x[i])), sum(i), n_st, wtxt), .spec_hints(spec, df, nm, sw$study[j], sw$wave[j]))
    }
    by <- split(x, df$study); by <- by[vapply(by, function(z) any(!is.na(z)), logical(1))]
    if (grepl("^\\[", V$domain[V$name == nm])) for (st in names(by)) {
      q <- stats::quantile(by[[st]], c(0.25, 0.75, 0.99), na.rm = TRUE); iqr <- q[2] - q[1]
      if (!(iqr > 0) || q[3] > q[2] + 5 * iqr) next
      lim <- q[1:2] + c(-10, 10) * iqr; q <- q[1:2]; out <- by[[st]][!is.na(by[[st]]) & (by[[st]] < lim[1] | by[[st]] > lim[2])]
      if (length(out)) note(nm, st, NA, "极端值", sprintf("%d 个值远离本库主体（四分位 %.4g–%.4g，界限 %.4g–%.4g），如 %s：单位/录入错误或残留缺失码？在 value_map 用区间设为 NA（如 '%.4g:1e9=NA; else=keep'），不要放宽 domain",
        length(out), q[1], q[2], lim[1], lim[2], paste(utils::head(signif(sort(out, decreasing = TRUE), 6), 5), collapse = ", "), lim[2]))
    }
    for (st in names(by)) if (length(unique(by[[st]][!is.na(by[[st]])])) == 1)
      note(nm, st, NA, "库内为常数", paste0("全部等于 ", by[[st]][!is.na(by[[st]])][1], "：编码方向或取错题？"))
    if (all(x[!is.na(x)] %in% c(0, 1)) && length(by) > 2) {
      pr <- vapply(by, mean, numeric(1), na.rm = TRUE)
      for (st in names(pr)) { o <- stats::median(pr[names(pr) != st])
        if (o > 0.02 && (pr[st] < o / 10 || pr[st] > min(1, o * 10)))
          note(nm, st, NA, "跨库比例差10倍", sprintf("%s=%.3f，其他库中位数 %.3f：是否取错题/编码反了？", st, pr[st], o)) }
    }
  }
  for (k in seq_len(NROW(conflicts))) if (conflicts$n_diff[k] > 0) {
    if (conflicts$check[k] == "部分作答")
      note(conflicts$name[k], conflicts$study[k], conflicts$wave[k], "部分作答",
           sprintf("%d 人（本波 %d 行）组内有的题有值、有的题缺失，combine 结果为 NA：若是组内跳问，比例会被算高", conflicts$n_diff[k], conflicts$n_both[k]),
           list(text = conflicts$detail[k], skip = strsplit(conflicts$keys[k], ";")[[1]]))
    else if (conflicts$check[k] == "跳问补值后偏倚")
      note(conflicts$name[k], conflicts$study[k], conflicts$wave[k], "跳问补值后偏倚",
           sprintf("skip_if 条件不成立（该被问到）的 %d 人里 %d 人缺失", conflicts$n_both[k], conflicts$n_diff[k]), list(text = conflicts$detail[k]))
    else note(conflicts$name[k], conflicts$study[k], conflicts$wave[k], "多来源不一致",
              sprintf("两个来源都有值的 %d 人中 %d 人不一致（已取 sources.csv 中靠前的来源）", conflicts$n_both[k], conflicts$n_diff[k]))
  }
  .spec_gate(do.call(rbind, res), "output", out_dir)
}

aging_check_delivery <- function(out_dir = ".") {
  f <- function(...) file.path(out_dir, ...); res <- list()
  chk <- function(item, ok, detail) res[[length(res) + 1]] <<- data.frame(检查 = item, 结果 = if (isTRUE(ok)) "✅" else "❌",
                                                                         说明 = detail, stringsAsFactors = FALSE)
  n_src <- if (file.exists(f("spec", "sources.csv"))) nrow(utils::read.csv(f("spec", "sources.csv"))) else 0
  chk("规格 sources.csv 非空", n_src > 0, sprintf("%d 行来源", n_src))
  bad_in <- function(p) { if (!file.exists(p)) return(NA); r <- utils::read.csv(p); sum(r$status %in% c("FAIL", "NOTE")) }
  for (st in c("spec", "output")) { b <- bad_in(f("reports", paste0("verify_", st, ".csv")))
    chk(paste0("自检报告 verify_", st, ".csv 存在且全部通过"), !is.na(b) && b == 0,
        if (is.na(b)) "不存在：没有经过 aging_build()/aging_save() 的自检" else sprintf("未通过 %d 项", b)) }
  dat <- list.files(f("data"), "\\.(csv|rds)$", full.names = TRUE); dat <- dat[!grepl("codebook", dat)]
  vo <- f("reports", "verify_output.csv")
  chk("分析表由 aging_save() 在自检之后写出", length(dat) > 0 && file.exists(vo) && all(file.mtime(dat) >= file.mtime(vo) - 1),
      if (!length(dat)) "data/ 下没有分析表" else paste(basename(dat), collapse = ", "))
  lib <- setdiff(list.files(f("R"), "\\.R$"), "aging_md5.R"); md <- if (exists("AGING_LIB_MD5")) AGING_LIB_MD5 else character()
  changed <- lib[is.na(md[lib]) | unname(tools::md5sum(f("R", lib))) != md[lib]]
  chk("函数库 R/ 与 skill 发布版一致（没被改过）", length(md) > 0 && !length(changed),
      if (!length(md)) "R/aging_md5.R 不存在：第 1 步没把 scripts/ 下的文件全部复制过来" else if (length(changed))
        paste0(paste(changed, collapse = ", "), " 被改过：换回 skill 的原版；函数库缺功能就在汇报里说明，不要改库") else "")
  code <- if (file.exists(f("01_pipeline.R"))) readLines(f("01_pipeline.R"), warn = FALSE) else character()
  live <- code[!grepl("^\\s*#", code)]
  chk("01_pipeline.R 调用 aging_build() 和 aging_save()", any(grepl("aging_build\\(", live)) && any(grepl("aging_save\\(", live)),
      "变量必须经规格生成、经 aging_save 保存")
  w <- grep("write\\.csv|saveRDS|write_dta|write_csv|fwrite|writeLines", live, value = TRUE)
  chk("没有绕开 aging_save() 直接写文件", !length(w), if (length(w)) paste(trimws(utils::head(w, 3)), collapse = " | ") else "")
  chk("没有写死的绝对路径、没有未填的【】", !any(grepl("/(Users|home)/|[A-Za-z]:/|【", live)), "")
  lg <- if (file.exists(f("run_log.txt"))) utils::tail(readLines(f("run_log.txt"), warn = FALSE), 1) else ""
  chk("run_log.txt 最后一行是 🎯 PIPELINE_DONE", grepl("PIPELINE_DONE", lg), lg)
  res <- do.call(rbind, res); print(res, row.names = FALSE)
  if (all(res$结果 == "✅")) cat("✅ 交付检查通过\n") else
    stop("❌ 交付不合格：按 SKILL.md 的规格流程重做不合格的项（不能只改这份检查报告）", call. = FALSE)
  invisible(res)
}
