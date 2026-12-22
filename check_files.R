# check_files(): scans the edited files of one season for patterns that
# can give two effort periods the same key in the Laake tables:
#   1. a V line listed just before a P line with the same time, and
#   1b. any line whose time is earlier than the line before it
#      (both handled by get.shift() since 2026-12-21, but worth correcting)
#   2. the same survey date in two files, written differently
#      (e.g., "2/16/2024" in one file and "02/16/2024" in another); the loop in
#      extract_data_v3.R treats them as two different days, both as primary.
# Needs get.data() from Granite_Canyon_Counts_fcns.R.
check_files <- function(YEAR, in.dir = "Data/") {
  FILES <- if (YEAR %in% c(2008, 2023))
    list.files(paste0(in.dir, YEAR, "/"), pattern = "EditedGW") else
      list.files(paste0(in.dir, YEAR, "/"))
  out <- list()
  for (ff in seq_along(FILES)) {
    d <- suppressMessages(get.data(in.dir, YEAR, FILES = FILES, ff = ff))
    p <- which(d$V2 == "P")
    v.before.p <- p[p > 1 & d$V2[pmax(p - 1, 1)] == "V" & d$V4[pmax(p - 1, 1)] == d$V4[p]]
    back <- which(diff(d$begin) < 0) + 1   # line earlier in time than the line before it
    out[[ff]] <- data.frame(file = FILES[ff],
                            date.text = unique(d$V3),
                            date = as.Date(unique(d$V3), format = "%m/%d/%Y"),
                            V.before.P = if (length(v.before.p))
                              paste(d$V1[v.before.p - 1], d$V4[v.before.p], collapse = "; ") else "",
                            time.goes.back = if (length(back))
                              paste0(d$V1[back - 1], " ", d$V2[back - 1], " ", d$V4[back - 1], " > ",
                                     d$V1[back], " ", d$V2[back], " ", d$V4[back], collapse = "; ") else "")
  }
  out <- do.call(rbind, out)
  same.date <- out$date %in% out$date[duplicated(out$date)]
  same.date.diff.text <- same.date & ave(out$date.text, out$date,
                                         FUN = function(x) length(unique(x))) > 1
  cat("Season", YEAR, ":", length(FILES), "files\n")
  if (any(out$V.before.P != "")) {
    cat("\nV line just before a P line at the same time (line number and time of the V line):\n")
    print(out[out$V.before.P != "", c("file", "date.text", "V.before.P")], row.names = FALSE)
  }
  if (any(out$time.goes.back != "")) {
    cat("\nLines earlier in time than the line before them (previous line > this line):\n")
    print(out[out$time.goes.back != "", c("file", "date.text", "time.goes.back")], row.names = FALSE)
  }
  if (any(same.date.diff.text)) {
    cat("\nSame date written differently in different files (read as separate days):\n")
    print(out[same.date.diff.text, c("file", "date.text")], row.names = FALSE)
  }
  if (any(same.date & !same.date.diff.text)) {
    cat("\nSame date in more than one file (read as two stations):\n")
    print(out[same.date & !same.date.diff.text, c("file", "date.text")], row.names = FALSE)
  }
  if (!any(out$V.before.P != "") && !any(out$time.goes.back != "") && !any(same.date))
    cat("No problems found.\n")
  invisible(out)
}