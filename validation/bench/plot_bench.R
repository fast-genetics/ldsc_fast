# The chart of the README, as hand-written SVG in a light and a dark version (docs/img/).
# Usage: Rscript plot_bench.R runs.tsv <output directory>
# runs.tsv is written by collect.py; times are CPU seconds (user plus system), one thread each.
a <- commandArgs(trailingOnly = TRUE)
d <- read.delim(a[1], stringsAsFactors = FALSE); out <- a[2]
theme <- list(light = list(bg = "#ffffff", text = "#1f2328", sub = "#59636e", stock = "#898781", exact = "#7fb2ee", fast = "#2a78d6"),
              dark  = list(bg = "#0d1117", text = "#f0f6fc", sub = "#9198a1", stock = "#898781", exact = "#1f4f8f", fast = "#3987e5"))
tm <- function(s) if (s >= 3600) sprintf("%.1f h", s / 3600) else if (s >= 120) sprintf("%.0f min", s / 60) else sprintf("%.0f s", s)
# The bar of the original is the installation people have (pip: numpy and scipy on OpenBLAS); the
# reference installation, whose output is the answer key, is in docs/BENCHMARKS.md.
grp <- function(name, sel) { x <- d[sel, ]; v <- tapply(x$cpu_s, x$program, sum); list(name = name, stock = v[["ldsc, pip (OpenBLAS)"]], exact = v[["ldsc_fast --exact"]], fast = v[["ldsc_fast"]]) }
rows <- list(grp("LD scores of 22 chromosomes (11.3 million SNPs)", d$stage == "l2"),
             grp("Munging of four GWAS", d$stage == "reg" & grepl("^munge", d$run)),
             grp("Heritability, 16 runs", d$stage == "reg" & grepl("^h2", d$run)),
             grp("Genetic correlation, 5 calls of four traits", d$stage == "reg" & grepl("^rg", d$run)))
W <- 760; RH <- 104; H <- RH * length(rows); x1 <- 520
for (mode in names(theme)) { t <- theme[[mode]]
  s <- c(sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" role="img" font-family="-apple-system,BlinkMacSystemFont,\'Segoe UI\',\'Noto Sans\',Helvetica,Arial,sans-serif">', W, H, W, H),
         sprintf('<rect width="%d" height="%d" fill="%s"/>', W, H, t$bg))
  for (i in seq_along(rows)) { r <- rows[[i]]; y <- 6 + (i - 1) * RH
    bar <- function(k, v, col, label, bold) { w <- max(3, x1 * v / r$stock); yy <- y + 20 + k * 24
      sprintf('<rect x="0" y="%d" width="%.1f" height="18" rx="3" fill="%s"/><text x="%.1f" y="%d" font-size="12" fill="%s"%s>%s</text>', yy, w, col, w + 8, yy + 13, t$text, if (bold) ' font-weight="600"' else "", label) }
    s <- c(s, sprintf('<text x="0" y="%d" font-size="14" font-weight="600" fill="%s">%s</text>', y + 12, t$text, r$name),
           bar(0, r$stock, t$stock, sprintf("ldsc (pip install) %s", tm(r$stock)), FALSE),
           bar(1, r$exact, t$exact, sprintf("ldsc_fast --exact %s (%.1f times less)", tm(r$exact), r$stock / r$exact), FALSE),
           bar(2, r$fast, t$fast, sprintf("ldsc_fast %s (%.1f times less)", tm(r$fast), r$stock / r$fast), TRUE)) }
  writeLines(paste(c(s, "</svg>"), collapse = ""), file.path(out, sprintf("speedup-%s.svg", mode)))
}
