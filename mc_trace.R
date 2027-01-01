.mc_json_str <- function(x) {
  x <- enc2utf8(as.character(x))
  x <- gsub("\\\\", "\\\\\\\\", x)
  x <- gsub("\"", "\\\\\"", x)
  x <- gsub("\n", "\\\\n", x)
  x <- gsub("\r", "\\\\r", x)
  x <- gsub("\t", "\\\\t", x)
  x <- gsub("[[:cntrl:]]", " ", x)
  paste0("\"", x, "\"")
}

.mc_keys <- function(v) {
  v <- v[!is.na(v)]
  if (is.factor(v)) v <- as.character(v)
  if (is.character(v)) v <- v[nzchar(trimws(v))]
  keys <- if (inherits(v, "integer64")) as.character(v)
    else if (is.logical(v)) ifelse(v, "TRUE", "FALSE")
    else if (is.numeric(v)) { v[v == 0] <- 0; ifelse(v == round(v), sprintf("%.0f", v), sprintf("%.17g", v)) }
    else as.character(v)
  enc2utf8(as.character(keys))
}

.mc_id_hash <- function(v) {
  keys <- sort(unique(.mc_keys(v)), method = "radix")
  if (!length(keys)) return(list(n = 0L, hash = NULL))
  tmp <- tempfile()
  con <- file(tmp, open = "wb")
  writeLines(keys, con, sep = "\n", useBytes = TRUE)
  close(con)
  hash <- unname(tools::md5sum(tmp))
  unlink(tmp)
  list(n = length(keys), hash = hash)
}

.mc_src <- new.env()
.mc_entry_line <- function(top) {
  if (is.null(.mc_src$exprs)) {
    f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    .mc_src$exprs <- if (length(f) == 1 && file.exists(f)) tryCatch(parse(f, keep.source = TRUE), error = function(e) expression()) else expression()
  }
  ex <- .mc_src$exprs
  has <- function(e) {
    if (identical(e, top)) return(TRUE)
    if (!is.call(e)) return(FALSE)
    p <- as.list(e)
    for (k in seq_along(p)) if (is.call(p[[k]]) && has(p[[k]])) return(TRUE)
    FALSE
  }
  refs <- attr(ex, "srcref")
  for (i in seq_along(ex)) if (!is.null(refs) && has(ex[[i]])) return(refs[[i]][1])
  NA
}

.mc_write_ids <- function(v, hash, path) {
  folder <- file.path(dirname(path), "ids")
  dir.create(folder, showWarnings = FALSE)
  target <- file.path(folder, paste0(hash, ".txt.gz"))
  if (file.exists(target)) return(invisible(NULL))
  con <- gzfile(target, "wb")
  writeLines(sort(unique(.mc_keys(v)), method = "radix"), con, useBytes = TRUE)
  close(con)
}

.mc_append <- function(path, text, append = TRUE) {
  con <- file(path, if (append) "ab" else "wb")
  on.exit(close(con))
  writeBin(charToRaw(enc2utf8(text)), con)
}

mc_checkpoint <- function(df, label, id = NULL, keep = NULL, side = FALSE) {
  path <- Sys.getenv("MC_TRACE_CHECKPOINTS")
  if (!nzchar(path)) return(invisible(df))
  view <- if (is.null(keep)) df else df[which(keep %in% TRUE), , drop = FALSE]
  parts <- c(paste0("\"label\":", .mc_json_str(label)),
             paste0("\"rows\":", nrow(view)),
             paste0("\"columns\":", ncol(view)))
  if (isTRUE(side)) parts <- c(parts, "\"side\":true")
  if (!is.null(id)) {
    if (!id %in% names(view)) stop("mc_checkpoint：数据里没有 id 列 ", id, call. = FALSE)
    h <- .mc_id_hash(view[[id]])
    if (!is.null(h$hash)) .mc_write_ids(view[[id]], h$hash, path)
    parts <- c(parts, paste0("\"id\":", .mc_json_str(id)), paste0("\"n_id\":", h$n),
               paste0("\"id_hash\":", if (is.null(h$hash)) "null" else .mc_json_str(h$hash)))
  }
  miss <- head(vapply(view, function(x) sum(is.na(x)), numeric(1)), 500)
  parts <- c(parts, paste0("\"missing\":{", if (length(miss)) paste0(.mc_json_str(names(miss)), ":", miss, collapse = ",") else "", "}"))

  if (nrow(view) <= 2e6) {
    lv <- character(0)
    for (col in setdiff(head(names(view), 500), id)) {
      keys <- .mc_keys(view[[col]])
      if (!length(keys) || length(unique(keys)) > 10) next
      tab <- table(keys)
      lv <- c(lv, paste0(.mc_json_str(col), ":{", paste0(.mc_json_str(names(tab)), ":", as.integer(tab), collapse = ","), "}"))
    }
    parts <- c(parts, paste0("\"levels\":{", paste(lv, collapse = ","), "}"))

    rg <- character(0)
    for (col in setdiff(head(names(view), 500), id)) {
      x <- view[[col]]
      if (!is.numeric(x) || inherits(x, "integer64")) next
      x <- as.numeric(x[is.finite(x)])
      if (length(unique(x)) <= 10) next
      q <- c(min(x), quantile(x, c(0.05, 0.95), names = FALSE), max(x))
      rg <- c(rg, paste0(.mc_json_str(col), ":[", paste(sprintf("%.10g", q), collapse = ","), "]"))
    }
    parts <- c(parts, paste0("\"ranges\":{", paste(rg, collapse = ","), "}"))
  }

  top <- sys.calls()[[1]]
  parts <- c(parts, paste0("\"call\":", .mc_json_str(paste(deparse(sys.call()), collapse = " "))),
             paste0("\"caller\":", .mc_json_str(paste(deparse(top[[1]]), collapse = " "))),
             paste0("\"top\":", .mc_json_str(paste(deparse(top), collapse = " "))))
  el <- tryCatch(.mc_entry_line(top), error = function(e) NA)
  if (!is.na(el)) parts <- c(parts, paste0("\"entry_line\":", el))
  .mc_append(path, paste0("{", paste(parts, collapse = ","), "}\n"))

  envp <- Sys.getenv("MC_TRACE_ENV")
  if (nzchar(envp)) {
    ns <- sort(loadedNamespaces())
    v <- vapply(ns, function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) ""), character(1))
    .mc_append(envp, paste0("{", paste0(.mc_json_str(ns), ":", .mc_json_str(v), collapse = ","), "}"), append = FALSE)
  }
  invisible(df)
}
