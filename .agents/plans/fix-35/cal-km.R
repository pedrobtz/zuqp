source("work/proto.R")
A <- rbind(c(1, 0, 0), c(4, 1, 0), c(8, 4, 1))
km <- function(mode, s, b3, box3 = FALSE) {
  H <- switch(mode, diag(c(0, 1, 0)), diag(c(1, 0, 0)), NULL)
  p <- list(H = H, f = -c(4, 2, 1) * s, A = A, bl = rep(-Inf, 3), bu = c(5, 25, b3),
       lower = c(0, 0, 0), upper = c(1, Inf, if (box3) b3 else Inf))
  p$binary <- 1L; p
}
oracle <- function(mode, s, b3) min(-s * b3, (mode == 2) * 0.5 - s * (b3 - 4))
cfgs <- list(c(1, 125), c(1e-2, 125), c(1e-4, 125), c(1e-6, 125), c(1e-7, 125), c(1, 1e5), c(1, 1e6), c(1, 1e7))
for (reg in c(FALSE, TRUE)) for (box3 in c(FALSE, TRUE)) for (mode in 1:3) for (cfg in cfgs) {
  p0 <- km(mode, cfg[1], cfg[2], box3)
  p <- if (reg) exact_reg(p0) else p0
  r <- solve_binary(p); o <- oracle(mode, cfg[1], cfg[2])
  r$value <- objective(p0, r$x)
  k <- recheck(p0, r)   # the re-solve is on the caller's problem (same leaf)
  if (isTRUE(k$skipped)) { cat(sprintf("reg=%d box3=%d H%d s=%g b3=%g daqp:%s code=%d SKIPPED\n", reg, box3, mode, cfg[1], cfg[2], r$status, r$code)); next }
  rep_x <- if (k$pass) k$c$x else r$x
  rv <- objective(p0, rep_x)
  err <- (rv - o) / abs(o)
  succ <- r$success && !k$flag1
  succ2 <- r$success && !k$flag2
  cat(sprintf("reg=%d box3=%d H%d s=%-6g b3=%-6g daqp:%-15s code=%d err=%.2e | re:%s gap=%9.2e -> one:%s two:%s | reported err=%.2e succ1=%s succ2=%s %s\n",
    reg, box3, mode, cfg[1], cfg[2], r$status, r$code, (r$value - o)/abs(o), k$c$status, k$gap,
    if (k$flag1) "FLAG" else "pass", if (k$flag2) "FLAG" else "pass", err, succ, succ2,
    if (succ && err > 1e-8) "<-- WRONG-OK1" else ""))
}
