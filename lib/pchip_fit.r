## lib/pchip_fit.r -- PCHIP-on-cumulative fitter core.
##
## pchip.fit.cell() is the per-grid-cell smoother that write_pchip.r runs
## over all 360x180 cells. Given a monthly-mean flux series it builds the
## monotone cubic Hermite interpolant of the cumulative integral and returns
## its derivative, a piecewise quadratic, as per-piece (a, b, c).
##
## Slopes are Fritsch-Butland: a weighted harmonic mean of the two
## neighbouring means, 0 where either is 0 or they differ in sign. Each slope
## is then at most 3x either neighbour, so every piece keeps the sign of its
## mean everywhere, by construction. R's splinefun(method = "monoH.FC") does
## not: its single-pass Fritsch-Carlson fix can lower a slope shared with a
## piece it has already accepted.
##
## Fritsch & Butland 1984, "A Method for Constructing Local Monotone
## Piecewise Cubic Interpolants", SIAM J. Sci. Stat. Comput. 5(2) 300-304,
## doi:10.1137/0905021. Pure base R; tested by tests/test_pchip_fit.r.

## Knot slopes (length n+1) of the cumulative of ybar over knots x.
pchip.slopes <- function(x, ybar) {
  n <- length(ybar); h <- diff(x)
  m <- c(ybar[1], numeric(n - 1), ybar[n])
  if (n > 1) {
    d1 <- ybar[-n]; d2 <- ybar[-1]
    w1 <- 2 * h[-1] + h[-n]; w2 <- h[-1] + 2 * h[-n]
    ok <- d1 * d2 > 0
    m[2:n][ok] <- ((w1 + w2) / (w1 / d1 + w2 / d2))[ok]
  }
  m
}

## Piece k: f(t) = a*(t - x[k])^2 + b*(t - x[k]) + c, integrating to ybar[k].
pchip.fit.cell <- function(x, ybar) {
  n <- length(ybar); h <- diff(x); m <- pchip.slopes(x, ybar)
  mk <- m[1:n]; mk1 <- m[2:(n + 1)]
  list(a = (-6 * ybar + 3 * mk + 3 * mk1) / h^2,
       b = ( 6 * ybar - 4 * mk - 2 * mk1) / h,
       c = mk)
}
