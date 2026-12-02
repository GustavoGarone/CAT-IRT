# Estado após aplicar os itens j com respostas x
estado_apos <- function(ctx, j = integer(0), x = integer(0)) {
  e <- iniciar_estado(ctx)
  for (i in seq_along(j)) e <- atualizar_estado(e, j[i], x[i], ctx)
  e
}

# Valores esperados por enumeração: para cada candidato, as duas respostas possíveis,
# com a posteriori recalculada do zero
por_enumeracao <- function(ctx, j, x, disp) {
  w <- post_direta(ctx, j, x)
  t(sapply(disp, function(cand) {
    p1 <- sum(w * ctx$P[, cand])
    s <- sapply(0:1, function(xc) {
      wc <- post_direta(ctx, c(j, cand), c(x, xc))
      c(var = psd(wc, ctx$theta)^2, H = entropia(wc))
    })
    c(mepv = unname((1 - p1) * s["var", 1] + p1 * s["var", 2]),
      ent = unname((1 - p1) * s["H", 1] + p1 * s["H", 2]))
  }))
}

test_that("MEPV e entropia esperada batem com a enumeração (0 a 3 itens aplicados)", {
  ctx <- criar_ctx(itens_teste())
  casos <- list(list(j = integer(0), x = integer(0)), list(j = 1L, x = 1L),
                list(j = c(1L, 3L), x = c(1L, 0L)), list(j = c(2L, 4L, 5L), x = c(0L, 0L, 1L)))
  for (cs in casos) {
    disp <- setdiff(1:6, cs$j)
    e <- estado_apos(ctx, cs$j, cs$x)
    ref <- por_enumeracao(ctx, cs$j, cs$x, disp)
    expect_equal(valor_mepv(e, disp, ctx), unname(ref[, "mepv"]), tolerance = 1e-10)
    expect_equal(valor_entropia(e, disp, ctx), unname(ref[, "ent"]), tolerance = 1e-10)
  }
})

test_that("MEPV e entropia esperada de 1 item batem com integração numérica", {
  it <- itens_teste()
  ctx <- criar_ctx(it)
  e <- estado_apos(ctx)
  for (cand in 1:3) {
    P <- function(t) drop(prob_3pl(t, it$a[cand], it$b[cand], it$c[cand]))
    ev <- eh <- 0
    for (x in 0:1) {
      f <- function(t) dnorm(t) * (if (x == 1) P(t) else 1 - P(t))
      px <- integrate(f, -Inf, Inf)$value
      m <- integrate(function(t) t * f(t), -Inf, Inf)$value / px
      v <- integrate(function(t) (t - m)^2 * f(t), -Inf, Inf)$value / px
      h <- integrate(function(t) { d <- f(t) / px; ifelse(d > 0, -d * log2(d), 0) }, -Inf, Inf)$value
      ev <- ev + px * v
      eh <- eh + px * h
    }
    expect_equal(valor_mepv(e, cand, ctx), ev, tolerance = 1e-4)
    expect_equal(valor_entropia(e, cand, ctx), eh - log2(ctx$passo), tolerance = 1e-4)
  }
})

test_that("MFI escolhe o item de maior a quando theta_hat = b", {
  it <- data.frame(item_id = 1:3, a = c(1, 2.5, 1.8), b = 0, c = 0.2)
  ctx <- criar_ctx(it)
  e <- estado_apos(ctx)  # EAP = 0 = b
  expect_equal(e$eap, 0, tolerance = 1e-10)
  expect_equal(crit_mfi_eap(e, 1:3, ctx), 2L)
  expect_equal(crit_mfi_mle(e, 1:3, ctx), 2L)
})

test_that("MFI, KL e LWI preferem o item com b perto de theta_hat", {
  it <- data.frame(item_id = 1:2, a = 1.5, b = c(3, 0), c = 0.2)
  ctx <- criar_ctx(it)
  e <- estado_apos(ctx)
  expect_equal(crit_mfi_eap(e, 1:2, ctx), 2L)
  expect_equal(crit_kl(e, 1:2, ctx), 2L)
  expect_equal(crit_mepv(e, 1:2, ctx), 2L)
  expect_equal(crit_entropia(e, 1:2, ctx), 2L)
})

test_that("KL bate com a integral numérica no intervalo theta_hat +- delta", {
  it <- itens_teste()
  ctx <- criar_ctx(it)
  e <- estado_apos(ctx, 1L, 1L)
  r <- 3
  q <- abs(ctx$theta - e$eap) <= r
  for (cand in 2:4) {
    P <- function(t) drop(prob_3pl(t, it$a[cand], it$b[cand], it$c[cand]))
    p0 <- P(e$eap)
    kl <- function(t) p0 * log2(p0 / P(t)) + (1 - p0) * log2((1 - p0) / (1 - P(t)))
    lim <- range(ctx$theta[q])
    ref <- integrate(kl, lim[1], lim[2])$value
    expect_equal(valor_kl(e, cand, ctx), ref, tolerance = 1e-3)
  }
})

test_that("LWI em k = 0 é a área sob a informação", {
  it <- itens_teste()
  ctx <- criar_ctx(it)
  e <- estado_apos(ctx)
  expect_equal(valor_lwi(e, 1:6, ctx), colSums(ctx$I) * ctx$passo)
})

test_that("MFI-MLE usa o EAP até haver padrão misto e depois o MLE", {
  it <- itens_teste()
  ctx <- criar_ctx(it)
  e <- estado_apos(ctx, c(1L, 2L), c(0L, 0L))
  expect_equal(valor_mfi_mle(e, 3:6, ctx), valor_mfi_eap(e, 3:6, ctx))
  e <- estado_apos(ctx, c(1L, 2L), c(1L, 0L))
  mle <- mle_grade(e$loglik, ctx, e$itens, e$x)
  expect_false(is.na(mle))
  expect_equal(valor_mfi_mle(e, 3:6, ctx), info_em(mle, 3:6, ctx))
})

test_that("nenhum critério repete item", {
  it <- itens_teste()
  ctx <- criar_ctx(it)
  set.seed(3)
  for (nm in names(CRITERIOS)) for (r in 1:5) {
    tr <- rodar_cat(rbinom(6, 1, 0.5), CRITERIOS[[nm]], ctx)
    expect_setequal(tr[, "item"], 1:6)
  }
})
