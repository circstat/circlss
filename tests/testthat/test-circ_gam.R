# Tests for circ_gam(). circ_gam supplies
# defaults (cyclic-knot bracket, trailing ~ 1 fill, method = "REML") and forwards
# everything else to mgcv::gam() unchanged. These exercise that wiring at the
# input level (fit = FALSE, no model fit), plus the named response-scale output
# and the radian utilities.

test_that("cyclic-knot default brackets the radian period", {
  set.seed(1); n <- 200
  phi <- runif(n, -pi, pi)
  d <- data.frame(y = 2 * atan(sin(phi)), phi = phi)
  f <- list(y ~ s(phi, bs = "cc", k = 10), ~ s(phi, bs = "cc", k = 10))
  # covariate takes negative values -> [-pi, pi]
  expect_equal(circlss:::.circ_cc_knots(f, d, NULL), list(phi = c(-pi, pi)))
  # strictly non-negative covariate -> [0, 2*pi]
  d2 <- data.frame(y = d$y, phi = runif(n, 0.2, 2 * pi - 0.2))
  expect_equal(circlss:::.circ_cc_knots(f, d2, NULL), list(phi = c(0, 2 * pi)))
  # user-supplied knots win
  expect_equal(circlss:::.circ_cc_knots(f, d, list(phi = c(-3, 3)))$phi,
               c(-3, 3))
})

test_that("trailing ~ 1 fill builds the same model as an explicit intercept LP", {
  set.seed(1); n <- 150; x <- runif(n)
  d <- data.frame(y = 2 * atan(-0.3 + 1.1 * x) + rnorm(n) / 3, x = x)
  a <- circ_gam(y ~ s(x), data = d, family = vmlss(), fit = FALSE)            # filled
  b <- circ_gam(list(y ~ s(x), ~ 1), data = d, family = vmlss(), fit = FALSE) # explicit
  expect_equal(ncol(a$X), ncol(b$X))
  expect_equal(unname(a$X), unname(b$X))
})

test_that("predict(type = 'response') columns are named by the family", {
  set.seed(1); n <- 150; x <- runif(n)
  d <- data.frame(y = 2 * atan(-0.3 + 1.1 * x) + rnorm(n) / 3, x = x)
  b <- circ_gam(list(y ~ s(x), ~ s(x)), data = d, family = vmlss())
  pr <- predict(b, newdata = data.frame(x = c(0, .5, 1)), type = "response")
  expect_identical(colnames(pr), c("mu", "kappa"))
  prl <- predict(b, newdata = data.frame(x = 0.5), type = "link")  # passed through
  expect_true(is.null(colnames(prl)) || all(colnames(prl) == ""))
})

test_that("input checks: off-period covariate and over-long formula error", {
  set.seed(1); n <- 100; phi <- runif(n, -pi, pi)
  d <- data.frame(y = 2 * atan(sin(phi)) + rnorm(n) / 3, phi = phi + 10)
  expect_error(circ_gam(list(y ~ s(phi, bs = "cc"), ~ 1), data = d,
                        family = vmlss()), "radian")
  d2 <- data.frame(y = rnorm(50), x = runif(50))
  expect_error(circ_gam(list(y ~ x, ~ x, ~ 1), data = d2, family = vmlss()),
               "2 parameters")
})

test_that("radian utils convert and wrap correctly", {
  expect_equal(rad(c(0, 90, 180, 270)), c(0, pi / 2, pi, 3 * pi / 2))
  expect_equal(rad(c(0, 6, 12, 18), 24), c(0, pi / 2, pi, 3 * pi / 2))
  expect_equal(deg(pi), 180)
  expect_equal(wrap(3 * pi), pi)
  expect_equal(wrap(-0.5, "2pi"), 2 * pi - 0.5)
})

test_that("weights are forwarded to mgcv by name, not dropped", {
  set.seed(1); n <- 80; x <- runif(n)
  mu <- 2 * atan(1.2 * sin(2 * pi * x))
  y <- atan2(sin(mu + rnorm(n, sd = 0.5)), cos(mu + rnorm(n, sd = 0.5)))
  d <- data.frame(y = y, x = x)
  set.seed(11); w <- sample(1:3, n, replace = TRUE)
  # mgcv evaluates `weights` by NSE, so circ_gam takes it as an explicit formal
  # and forwards it by name; fit = FALSE resolves it into the model frame without
  # the (nondeterministic) fit.
  G  <- circ_gam(y ~ s(x, k = 6), data = d, family = vmlss(), weights = w,
                 fit = FALSE)
  G0 <- circ_gam(y ~ s(x, k = 6), data = d, family = vmlss(), fit = FALSE)
  expect_equal(as.numeric(G$w), as.numeric(w))   # reached mgcv, not dropped
  expect_true(all(G0$w == 1))                    # default unit weights
})

# ---- center = TRUE machinery (fit-free) -------------------------------------
# The reference chooser, wall-column gate and response rotate-back. .circ_center_ref
# rotates the (weighted) CIRCULAR MEAN to 0, unconditionally, so every tan-half
# fit runs at eta ~ 0. The hot wall-collapse recovery / round-trip / circ_mix
# behaviour are validated separately by model-fitting scripts, kept out of this
# fast suite.

test_that(".circ_center_ref is the circular mean whatever the direction", {
  set.seed(1)
  # the rotation is unconditional; data already at the origin land on ref ~ 0
  # because the mean is a fixed point, not because a gate skipped them
  for (th in list(wrap(rnorm(200, 0, 0.4)),               # already at the origin
                  wrap(seq(-2.0, 2.0, length.out = 200)), # a wide symmetric fan
                  wrap(rnorm(200, 1.0, 0.3)),             # well clear of the wall
                  wrap(rnorm(200, 2.6, 0.3)))) {          # near the wall
    mu <- atan2(sum(sin(th)), sum(cos(th)))
    expect_equal(circlss:::.circ_center_ref(th), mu)
    # and rotating by ref lands the mean on the origin
    rot <- th - circlss:::.circ_center_ref(th)
    expect_lt(abs(atan2(sum(sin(rot)), sum(cos(rot)))), 1e-8)
  }
})

test_that(".circ_center_ref is 0 when the mean is undefined", {
  # a resultant of length 0 leaves the mean undefined; ref falls back to 0
  # rather than to an arbitrary angle
  th <- c(0, pi / 2, pi, 3 * pi / 2)                      # exactly balanced
  expect_equal(circlss:::.circ_center_ref(th), 0)
  expect_equal(circlss:::.circ_center_ref(th, weights = rep(0, 4)), 0)
  expect_equal(circlss:::.circ_center_ref(numeric(0)), 0)
})

test_that(".circ_center_ref moves the wall off data that straddle pi", {
  set.seed(2)
  th  <- wrap(rnorm(200, pi, 0.4))             # mass sitting on the wall
  ref <- circlss:::.circ_center_ref(th)
  expect_gt(abs(ref), 0.5)
  # rotating by ref pulls the circular mean back to ~0 (off the wall)
  expect_lt(abs(atan2(mean(sin(th - ref)), mean(cos(th - ref)))), 0.3)
})

test_that(".circ_center_ref weighted branch centers a component's own mode", {
  set.seed(3)
  th <- wrap(c(rnorm(100, pi, 0.3), rnorm(100, 0, 0.3)))
  # each circ_mix component gets its own frame: weight the near-pi mode -> ~pi
  ref <- circlss:::.circ_center_ref(th, weights = c(rep(1, 100), rep(0, 100)))
  expect_lt(abs(wrap(ref - pi)), 0.3)
  # weight only the near-0 mode -> ~0
  expect_lt(abs(circlss:::.circ_center_ref(th, weights = c(rep(0, 100), rep(1, 100)))), 0.3)
})

test_that(".circ_wall_loc flags tan-half circular locations only", {
  expect_equal(circlss:::.circ_wall_loc(vmlss()), 1L)
  expect_equal(circlss:::.circ_wall_loc(wclss()), 1L)
  expect_true(is.na(circlss:::.circ_wall_loc(pnlss())))     # derived atan2, no wall
  expect_true(is.na(circlss:::.circ_wall_loc(gausslss())))  # linear response, no wall
})

test_that(".circ_rotate_response shifts only the circular column, wrapped", {
  p   <- cbind(mu = c(-3.0, 0, 3.0), kappa = c(2, 5, 9))
  out <- circlss:::.circ_rotate_response(p, vmlss(), 0.5)
  expect_equal(out[, "mu"], wrap(c(-3.0, 0, 3.0) + 0.5))
  expect_identical(out[, "kappa"], p[, "kappa"])            # scale untouched
  expect_identical(circlss:::.circ_rotate_response(p, vmlss(), 0), p)   # ref 0 = no-op
  expect_identical(circlss:::.circ_rotate_response(p, pnlss(), 0.5), p) # no wall = no-op
})

## ---- the centred location's eta origin -------------------------------------
test_that("tanhalf.link(origin) moves only the eta origin", {
  base <- tanhalf.link(); lk <- tanhalf.link(1)
  mu <- seq(-3, 3, length.out = 61)
  expect_equal(lk$linkfun(0), 1)
  expect_equal(lk$linkfun(mu), base$linkfun(mu) + 1)
  expect_equal(lk$linkinv(lk$linkfun(mu)), mu)
  expect_equal(lk$mu.eta(lk$linkfun(mu)), base$mu.eta(base$linkfun(mu)))
  for (d in c("d2link", "d3link", "d4link"))
    expect_identical(lk[[d]](mu), base[[d]](mu))
  expect_equal(base$origin, 0)
})

test_that("an intercept-only fit reaches the MLE from every log kappa start", {
  ## gam.fit5 caps each Newton step at a tenth of the coefficient norm and calls a
  ## fit converged at maxit. With the centred location intercept at eta = 0, a fit
  ## whose log kappa had to change sign shrank toward 0 and was returned there as
  ## converged (start +0.3: 2e-10 against an optimum of -0.999). At eta origin 1
  ## every start reaches the vM MLE, kappa the root of A1(kappa) = Rbar.
  set.seed(7)
  y <- (1 + rnorm(40) * 1.4) %% (2 * pi)
  d <- data.frame(rad = y)
  rbar <- sqrt(mean(cos(y))^2 + mean(sin(y))^2)
  A1 <- function(k) besselI(k, 1, expon.scaled = TRUE) /
    besselI(k, 0, expon.scaled = TRUE)
  kappa <- uniroot(function(k) A1(k) - rbar, c(1e-8, 1e3), tol = 1e-14)$root
  for (s in c(-1, -0.3, 0, 0.3, 1)) {
    f <- suppressWarnings(circ_gam(rad ~ 1, data = d, family = vmlss(),
                                   start = c(circlss:::.CENTER_ETA_ORIGIN, s)))
    expect_equal(unname(coef(f)[2]), log(kappa), tolerance = 1e-5)
    expect_equal(unname(coef(f)[1]), 1, tolerance = 1e-6)
  }
})

test_that("center moves only the location's eta origin", {
  ## Against the same rotation fitted at the classical origin (a hand-rotated
  ## response, center = FALSE) the centred fit's location intercept is 1 higher
  ## and nothing else moves: the unpenalised intercept absorbs the shift exactly.
  set.seed(6)
  n <- 300
  x <- runif(n)
  th <- (1 + 0.6 * sin(2 * pi * x) + rnorm(n) / 3) %% (2 * pi)
  g <- circ_gam(list(th ~ s(x), ~ s(x)), data = data.frame(th, x))
  expect_equal(g$family$linfo[[1]]$origin, 1)
  expect_equal(vmlss()$linfo[[1]]$origin, 0)
  d0 <- data.frame(th = wrap(th - g$circ_center), x)
  g0 <- circ_gam(list(th ~ s(x), ~ s(x)), data = d0, center = FALSE)
  expect_equal(g0$family$linfo[[1]]$origin, 0)
  shift <- c(1, rep(0, length(coef(g)) - 1))
  expect_equal(unname(coef(g)), unname(coef(g0)) + shift, tolerance = 1e-5)
  nd <- data.frame(x = seq(0, 1, length.out = 50))
  expect_equal(unname(predict(g, nd, type = "response")[, 1]),
               unname(wrap(predict(g0, nd, type = "response")[, 1] + g$circ_center)),
               tolerance = 1e-5)
  ## a centred fit's own family fitted with center = FALSE is classical again
  u <- circ_gam(list(th ~ s(x), ~ s(x)), data = data.frame(th, x),
                family = g$family, center = FALSE)
  expect_equal(u$family$linfo[[1]]$origin, 0)
})
