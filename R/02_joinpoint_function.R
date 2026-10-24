# Joinpoint analysis reproducing the original (crude-rate) workflow:
# log-linear segmented regression, number of joinpoints (0-5) chosen by BIC
# (segmented::selgmented); joinpoints truncated to integer years for segment labels;
# AAPC = segment-length-weighted mean of APCs, SE combined across segments (help.R).
suppressPackageStartupMessages(library(segmented))
joinpoint <- function(year, y, kmax = 5) {
  df <- data.frame(year = year, ly = log(y)); o <- lm(ly ~ year, data = df)
  s <- suppressWarnings(selgmented(o, seg.Z = ~year, Kmax = kmax, type = 'bic',
                                   msg = FALSE, return.fit = TRUE))
  pct <- function(z) 100 * (exp(z) - 1)
  if (inherits(s, 'segmented')) {
    sl <- slope(s)$year; est <- sl[, 1]; lo <- est - 1.96 * sl[, 2]; up <- est + 1.96 * sl[, 2]
    brk <- c(min(year), sort(as.integer(s$psi[, 2])), max(year)); fit <- fitted(s)
  } else {
    est <- coef(o)[2]; se <- sqrt(vcov(o)[2, 2]); lo <- est - 1.96 * se; up <- est + 1.96 * se
    brk <- range(year); fit <- fitted(o)
  }
  seg <- data.frame(start = brk[-length(brk)], end = brk[-1], APC = pct(est),
                    APC_low = pct(lo), APC_up = pct(up))
  seg$APC_SE <- (seg$APC_up - seg$APC) / 1.96
  seg$p <- 2 * (1 - pnorm(abs(seg$APC / seg$APC_SE)))
  len <- diff(brk); tot <- sum(len)
  a <- sum(seg$APC * len) / tot; ase <- sqrt(sum(len^2 * seg$APC_SE^2)) / tot
  list(segments = seg, aapc = c(AAPC = a, AAPC_low = a - 1.96 * ase, AAPC_up = a + 1.96 * ase,
                                p = 2 * (1 - pnorm(abs(a / ase)))),
       fitted = exp(fit), breaks = brk)
}
