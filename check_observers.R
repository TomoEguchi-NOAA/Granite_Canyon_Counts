# check_observers(): looks for observer-identification errors in the extracted
# data (Final_Data in out_<year>_min<dur>_Tomo_<version>.rds), using an observer
# list such as Data/ObserverList2025.csv. For each set of initials it gives the
# number of watches per season and flags:
#   not.in.list - initials in the data but not in the list (data2WinBUGS_input()
#                 would add them as a new observer)
#   rare        - fewer than `rare` watches in all seasons combined
#   swap.of     - initials with the same letters in a different order
#                 (e.g., DXB and DBX), a common typing error
#   one.off     - initials that differ in one letter from an observer with
#                 many more watches (shown only for rare initials)
# The likeliest typos are rare initials with a swap.of or one.off partner.
check_observers <- function(data.dir, years, min.dur, version = "v3",
                            obs.list.file = "Data/ObserverList2025.csv", rare = 5) {
  obs.list <- read.csv(obs.list.file)
  fd <- do.call(rbind, lapply(years, function(y) {
    d <- readRDS(paste0(data.dir, "/out_", y, "_min", min.dur, "_Tomo_", version, ".rds"))$Final_Data
    data.frame(season = paste0(y - 1, "/", y), obs = d$obs, station = d$station)
  }))
  tab <- as.data.frame.matrix(table(fd$obs, fd$season))
  out <- data.frame(obs = rownames(tab), total = rowSums(tab), tab, check.names = FALSE,
                    row.names = NULL)
  out$ID <- obs.list$ID[match(out$obs, obs.list$obs)]
  out$not.in.list <- is.na(out$ID)
  out$rare <- out$total < rare

  sorted <- function(x) sapply(strsplit(x, ""), function(s) paste(sort(s), collapse = ""))
  all.ini <- unique(c(obs.list$obs[obs.list$obs != "No obs"], out$obs))
  out$swap.of <- sapply(out$obs, function(o) {
    p <- all.ini[sorted(all.ini) == sorted(o) & all.ini != o]
    paste(p, collapse = "/")
  })
  n.of <- function(o) ifelse(o %in% out$obs, out$total[match(o, out$obs)], 0)
  out$one.off <- sapply(seq_len(nrow(out)), function(i) {
    o <- out$obs[i]
    if (!out$rare[i] || nchar(o) != 3) return("")
    p <- all.ini[nchar(all.ini) == 3 & all.ini != o &
                   sapply(all.ini, function(a) sum(strsplit(a, "")[[1]] != strsplit(o, "")[[1]]) == 1)]
    p <- p[n.of(p) >= 5 * max(out$total[i], 1)]
    paste(p, collapse = "/")
  })
  out <- out[order(-out$not.in.list, -(out$rare & (out$swap.of != "" | out$one.off != "")),
                   out$total), c("obs", "ID", "total", unique(fd$season),
                                 "not.in.list", "rare", "swap.of", "one.off")]

  flag <- out$not.in.list | (out$rare & (out$swap.of != "" | out$one.off != "")) | out$swap.of != ""
  cat(nrow(out), "sets of initials in", length(years), "seasons;",
      sum(out$not.in.list), "not in", basename(obs.list.file), ";",
      sum(out$rare), "with fewer than", rare, "watches\n")
  if (any(flag)) {
    cat("\nWorth checking:\n")
    print(out[flag, ], row.names = FALSE)
  } else cat("Nothing to check.\n")
  unused <- setdiff(obs.list$obs[obs.list$ID > 36], out$obs)
  if (length(unused))
    cat("\nIn the list (ID > 36) but not in these seasons:", paste(unused, collapse = ", "),
        "\n(fine if they observed only in seasons not included here)\n")
  invisible(out)
}
