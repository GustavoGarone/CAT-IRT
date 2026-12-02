test_that("prob_3pl e info_3pl batem com o mirt", {
  it <- itens_teste()
  mod <- modelo_mirt(it)
  th <- seq(-3, 4, by = 0.5)
  P <- prob_3pl(th, it$a, it$b, it$c)
  I <- info_3pl(th, it$a, it$b, it$c)
  for (j in seq_len(nrow(it))) {
    ex <- mirt::extract.item(mod, j)
    expect_equal(P[, j], mirt::probtrace(ex, th)[, 2], tolerance = 1e-10)
    expect_equal(I[, j], mirt::iteminfo(ex, th), tolerance = 1e-8)
  }
})

test_that("EAP e PSD na grade batem com mirt::fscores na mesma quadratura", {
  it <- itens_teste()
  ctx <- criar_ctx(it)
  mod <- modelo_mirt(it)
  padroes <- list(c(1, NA, NA, NA, NA, NA), c(0, 1, NA, NA, NA, NA),
                  c(1, 0, 1, NA, NA, NA), c(1, 1, 0, 1, 0, 0), rep(0, 6), rep(1, 6))
  for (pat in padroes) {
    j <- which(!is.na(pat))
    w <- post_direta(ctx, j, pat[j])
    fs <- mirt::fscores(mod, method = "EAP", response.pattern = matrix(pat, 1),
                        quadpts = length(ctx$theta), theta_lim = range(ctx$theta))
    expect_equal(eap(w, ctx$theta), unname(fs[1, "F1"]), tolerance = 1e-4)
    expect_equal(psd(w, ctx$theta), unname(fs[1, "SE_F1"]), tolerance = 1e-4)
  }
})

test_that("posteriori de 1 item na grade bate com integração numérica", {
  it <- itens_teste()[1, ]
  ctx <- criar_ctx(it)
  for (x in 0:1) {
    f <- function(t) dnorm(t) * (if (x == 1) prob_3pl(t, it$a, it$b, it$c) else 1 - prob_3pl(t, it$a, it$b, it$c))
    z <- integrate(f, -Inf, Inf)$value
    m <- integrate(function(t) t * f(t), -Inf, Inf)$value / z
    v <- integrate(function(t) (t - m)^2 * f(t), -Inf, Inf)$value / z
    h <- integrate(function(t) { d <- f(t) / z; ifelse(d > 0, -d * log2(d), 0) }, -Inf, Inf)$value
    w <- post_direta(ctx, 1, x)
    expect_equal(eap(w, ctx$theta), m, tolerance = 1e-5)
    expect_equal(psd(w, ctx$theta)^2, v, tolerance = 1e-4)  # discretização da grade
    # Entropia discreta = entropia diferencial - log2(passo), em bits
    expect_equal(entropia(w), h - log2(ctx$passo), tolerance = 1e-4)
  }
})

test_that("eap_matriz coincide com a atualização item a item", {
  it <- itens_teste()
  ctx <- criar_ctx(it)
  set.seed(1)
  R <- matrix(rbinom(5 * 6, 1, 0.5), 5, 6)
  em <- eap_matriz(R, ctx)
  for (i in 1:5) {
    w <- post_direta(ctx, 1:6, R[i, ])
    expect_equal(unname(em[i, "eap"]), eap(w, ctx$theta))
    expect_equal(unname(em[i, "psd"]), psd(w, ctx$theta))
  }
})

test_that("mle_grade encontra o MLE e devolve NA sem padrão misto", {
  it <- itens_teste()
  ctx <- criar_ctx(it)
  j <- 1:4; x <- c(1, 0, 1, 0)
  ll <- loglik_theta(ctx$theta, it, j, x)
  m <- mle_grade(ll, ctx, j, x)
  ref <- optimize(function(t) loglik_theta(t, it, j, x), c(-4, 4), maximum = TRUE, tol = 1e-8)$maximum
  expect_equal(m, ref, tolerance = 1e-3)
  expect_true(is.na(mle_grade(ll, ctx, 1:2, c(0, 0))))
  expect_true(is.na(mle_grade(ll, ctx, 1:2, c(1, 1))))
})
