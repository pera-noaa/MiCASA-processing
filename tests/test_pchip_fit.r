#!/usr/bin/env Rscript
## Unit tests for lib/pchip_fit.r :: pchip.fit.cell (base R only, CI-runnable).
##
## pchip.fit.cell is the PCHIP-on-cumulative fitter core (Fritsch-Butland
## monotone cubic Hermite) that write_pchip.r runs per grid cell. These
## checks pin its contract on synthetic monthly series, so a regression in
## the fitter is caught by CI rather than by a post-production verify_v2 run.
##
## Run:  Rscript tests/test_pchip_fit.r
## Exits non-zero on any failure.

.args <- commandArgs(FALSE)
.fa   <- grep("^--file=", .args, value = TRUE)
.dir  <- if (length(.fa)) dirname(sub("^--file=", "", .fa[1])) else "."
.repo <- normalizePath(file.path(.dir, ".."))
source(file.path(.repo, "lib", "pchip_fit.r"))

.fail <- 0L
check <- function(name, ok) {
  cat(sprintf("  %s  %s\n", if (isTRUE(ok)) "PASS" else "FAIL", name))
  if (!isTRUE(ok)) .fail <<- .fail + 1L
}

## piece k: f(s) = a*s^2 + b*s + c on s in [0, h_k]
peval <- function(fit, k, s) fit$a[k] * s^2 + fit$b[k] * s + fit$c[k]
## analytic integral of piece k over s in [0, h]
pint  <- function(fit, k, h) fit$a[k]*h^3/3 + fit$b[k]*h^2/2 + fit$c[k]*h

## ---- output shape ---------------------------------------------------------
fit <- pchip.fit.cell(0:5, c(1, 4, 2, 8, 3))
check("returns a list with a, b, c", all(c("a", "b", "c") %in% names(fit)))
check("coefficient vectors have length n (= length(ybar))",
      length(fit$a) == 5L && length(fit$b) == 5L && length(fit$c) == 5L)

## ---- all-zero input -> all-zero coefficients ------------------------------
z <- pchip.fit.cell(0:3, c(0, 0, 0))
check("all-zero input -> zero coefficients",
      all(z$a == 0) && all(z$b == 0) && all(z$c == 0))

## ---- constant input -> constant fit ---------------------------------------
cf <- pchip.fit.cell(0:4, rep(5, 4))
check("constant input -> quadratic term a == 0", max(abs(cf$a)) < 1e-9)
check("constant input -> linear term b == 0",    max(abs(cf$b)) < 1e-9)
check("constant input -> constant term c == value", max(abs(cf$c - 5)) < 1e-9)

## ---- integral / monthly-mean preservation (the core invariant) ------------
## The piecewise fit must integrate back to ybar[k] * h on every piece.
ybar <- c(1, 4, 2, 8, 3)
fit  <- pchip.fit.cell(0:5, ybar)
errs <- sapply(seq_along(ybar), function(k) abs(pint(fit, k, 1) - ybar[k]))
check("uniform knots: each piece integrates to ybar[k]", max(errs) < 1e-9)

## non-uniform knot spacing
x2    <- c(0, 1, 3, 4, 7)
yb2   <- c(2, 5, 1, 6)
fit2  <- pchip.fit.cell(x2, yb2)
h2    <- diff(x2)
errs2 <- sapply(seq_along(yb2), function(k) abs(pint(fit2, k, h2[k]) - yb2[k]*h2[k]))
check("non-uniform knots: each piece integrates to ybar[k]*h", max(errs2) < 1e-9)

## ---- C1 continuity at interior knots --------------------------------------
## right-limit of piece k-1 at s = h must equal c[k] (left-limit of piece k).
jumps <- sapply(2:length(ybar),
                function(k) abs(peval(fit, k - 1, 1) - fit$c[k]))
check("C1 continuous at interior knots", max(jumps) < 1e-9)

## ---- sign-definiteness: every piece keeps the sign of its ybar -------------
## Worst wrong-sign value over all pieces (analytic min), relative to max|ybar|.
wrong.sign <- function(x, ybar) {
  fit <- pchip.fit.cell(x, ybar); h <- diff(x)
  max(sapply(seq_along(ybar), function(k) {
    sg <- if (ybar[k] >= 0) 1 else -1
    a <- sg * fit$a[k]; b <- sg * fit$b[k]; c <- sg * fit$c[k]
    s <- c(0, h[k], if (a > 0) min(max(-b / (2 * a), 0), h[k]))
    max(0, -min(a * s^2 + b * s + c))
  })) / max(abs(ybar))
}
## Sharp seasonality -- the case where the old PIQS-quadratic overshot zero.
check("non-negative input -> fit >= 0 everywhere",
      wrong.sign(0:5, c(0.1, 5, 0.2, 8, 0.1)) < 1e-12)
## monoH.FC regressions: its single-pass slope fix lowers a slope shared with a
## piece already checked. Zero year after a small one (ODIAC 17.5E 21.5S, 2000-2024):
yr.days <- c(0, cumsum(365 + (2000:2024 %% 4 == 0)))
odiac   <- c(0, 0, 0.000318342614089687, 0.000331540507015657, 5.27759626006155e-05,
             0, 0, 0, 0, 0, 0.000325872471527362, 0.000340896123487579, 0.000356916378600818,
             0.0003721646772385, 0.000405329136315044, 0.000398638972945588,
             0.000416505642876518, 0.000422433552360928, 0.000427072073894311,
             0.000466427665159157, 0.000436982124200335, 0.000554903761375287,
             0.000558551678542456, 0.000568824202102953, 0.000579439633833804)
check("zero year beside a small year -> fit >= 0", wrong.sign(yr.days, odiac) < 1e-12)
## ... and with no zeros: the next piece's rescale zeroes the shared slope.
check("strictly positive, rescaled neighbour -> fit >= 0",
      wrong.sign(0:6, c(0.0130867992100804, 0.410244654077186, 4.99956035651103,
                        0.946443813700876, 8.30427382725846e-06, 0.0056940527647782)) < 1e-12)
set.seed(42)
sweep <- replicate(3000, {
  h <- exp(runif(8, -2, 2)); y <- rexp(8)^4; y[runif(8) < 0.2] <- 0
  if (runif(1) < 0.3) y <- y * sample(c(-1, 1), 8, TRUE)    # mixed sign
  wrong.sign(c(0, cumsum(h)), y)
})
check("random sweep (zeros, mixed sign, uneven knots) -> each piece keeps its sign",
      max(sweep) < 1e-12)

## ---- all-negative input (the GPP case) ------------------------------------
## GPP = -2*NPP is <= 0.
negbar   <- c(-0.1, -5, -0.2, -8, -0.1)
neg      <- pchip.fit.cell(0:5, negbar)
fmax_neg <- max(sapply(1:5, function(k)
  max(peval(neg, k, seq(0, 1, length.out = 50)))))
check("non-positive input -> fit <= 0 everywhere", fmax_neg < 1e-9)
errs_neg <- sapply(seq_along(negbar), function(k) abs(pint(neg, k, 1) - negbar[k]))
check("non-positive input: integral preserved",
      max(errs_neg) < 1e-9)

if (.fail > 0L) {
  cat(sprintf("\n%d FAILED\n", .fail))
  quit(status = 1L)
}
cat("\nall pchip_fit tests passed\n")
