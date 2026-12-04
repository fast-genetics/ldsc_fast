# The two charts of the README, as hand-written SVG in a light and a dark version (docs/img/):
# cpu-time-*.svg (CPU seconds, user plus system, one thread each) and wall-time-*.svg (seconds on
# the clock, one run at a time; ldsc_fast --l2 on four threads).
# Usage: Rscript plot_bench.R runs.tsv <output directory>      (runs.tsv is written by collect.py)
a <- commandArgs(trailingOnly = TRUE)
d <- read.delim(a[1], stringsAsFactors = FALSE); out <- a[2]
theme <- list(light = list(bg = "#ffffff", text = "#1f2328", sub = "#59636e", stock = "#898781", exact = "#7fb2ee", fast = "#2a78d6"),
              dark  = list(bg = "#0d1117", text = "#f0f6fc", sub = "#9198a1", stock = "#898781", exact = "#1f4f8f", fast = "#3987e5"))
tm <- function(s) if (s >= 3600) sprintf("%.1f h", s / 3600) else if (s >= 120) sprintf("%.0f min", s / 60) else sprintf("%.0f s", s)
# The bar of the original is the installation people have (pip: numpy and scipy on OpenBLAS); the
# reference installation, whose output is the answer key, is in docs/BENCHMARKS.md.
PIP <- "ldsc, pip (OpenBLAS)"; EXACT <- "ldsc_fast --exact"; FAST <- "ldsc_fast"; FAST4 <- "ldsc_fast, 4 threads"
tot <- function(sel, col) { x <- d[sel, ]; tapply(x[[col]], x$program, sum) }
munge <- d$stage == "reg" & grepl("^munge", d$run); h2 <- d$stage == "reg" & grepl("^h2", d$run); rg <- d$stage == "reg" & grepl("^rg", d$run)
NAMES <- c("LD scores of 22 chromosomes (11.3 million SNPs)", "Munging of four GWAS", "Heritability, 16 runs", "Genetic correlation, 5 calls of four traits")
# a chart: rows of bars; a bar is (label, seconds, colour, bold); the first bar of a row is the original
l2 <- d$stage == "l2_wall" & d$program != FAST4      # one run at a time, one thread
cpu <- lapply(seq_along(NAMES), function(i) { v <- tot(list(l2, munge, h2, rg)[[i]], "cpu_s")
  list(name = NAMES[i], bars = list(list("ldsc (pip install)", v[[PIP]], "stock", FALSE), list("ldsc_fast --exact", v[[EXACT]], "exact", FALSE), list("ldsc_fast", v[[FAST]], "fast", TRUE))) })
w <- tot(d$stage == "l2_wall", "wall_s")
wall <- c(list(list(name = NAMES[1], bars = list(list("ldsc (pip install), one thread (it has no option for more)", w[[PIP]], "stock", FALSE), list("ldsc_fast, one thread", w[[FAST]], "exact", FALSE), list("ldsc_fast, four threads", w[[FAST4]], "fast", TRUE)))),
          lapply(2:4, function(i) { v <- tot(list(NULL, munge, h2, rg)[[i]], "wall_s")
            list(name = paste0(NAMES[i], " (one thread)"), bars = list(list("ldsc (pip install)", v[[PIP]], "stock", FALSE), list("ldsc_fast", v[[FAST]], "fast", TRUE))) }))
charts <- list(list(file = "cpu-time", title = "CPU time", sub = "processor seconds used, every program on one thread", word = "times less", rows = cpu),
               list(file = "wall-time", title = "Wall time", sub = "time on the clock, 4-core machine; ldsc_fast computes LD scores on four threads", word = "times faster", rows = wall))
W <- 760; x1 <- 470; HEAD <- 44
for (ch in charts) for (mode in names(theme)) { t <- theme[[mode]]
  H <- HEAD + sum(sapply(ch$rows, function(r) 32 + 24 * length(r$bars)))
  s <- c(sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" role="img" font-family="-apple-system,BlinkMacSystemFont,\'Segoe UI\',\'Noto Sans\',Helvetica,Arial,sans-serif">', W, H, W, H),
         sprintf('<rect width="%d" height="%d" fill="%s"/>', W, H, t$bg),
         sprintf('<text x="0" y="20" font-size="18" font-weight="700" fill="%s">%s</text><text x="%d" y="20" font-size="12" fill="%s" text-anchor="end">%s</text>', t$text, ch$title, W, t$sub, ch$sub))
  y <- HEAD
  for (r in ch$rows) { ref <- r$bars[[1]][[2]]
    s <- c(s, sprintf('<text x="0" y="%d" font-size="14" font-weight="600" fill="%s">%s</text>', y + 12, t$text, r$name))
    for (k in seq_along(r$bars)) { b <- r$bars[[k]]; bw <- max(3, x1 * b[[2]] / ref); yy <- y + 20 + (k - 1) * 24
      label <- if (k == 1) sprintf(if (nchar(b[[1]]) > 30) "%s: %s" else "%s %s", b[[1]], tm(b[[2]])) else sprintf("%s %s (%.1f %s)", b[[1]], tm(b[[2]]), ref / b[[2]], ch$word)
      # the label of the long bar of the original goes inside it when it would not fit beside it
      inside <- k == 1 && nchar(label) > 34
      s <- c(s, sprintf('<rect x="0" y="%d" width="%.1f" height="18" rx="3" fill="%s"/><text x="%.1f" y="%d" font-size="12" fill="%s"%s>%s</text>', yy, bw, t[[b[[3]]]],
                        if (inside) 8 else bw + 8, yy + 13, if (inside) "#ffffff" else t$text, if (b[[4]]) ' font-weight="600"' else "", label)) }
    y <- y + 32 + 24 * length(r$bars) }
  writeLines(paste(c(s, "</svg>"), collapse = ""), file.path(out, sprintf("%s-%s.svg", ch$file, mode)))
}
