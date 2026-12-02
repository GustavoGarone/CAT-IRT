# Testes com o banco real de 43 itens e respostas geradas pelo 3PL
arq_itens <- file.path(raiz, "data", "mat_2023.parquet")

banco_real <- function() {
  skip_if_not(file.exists(arq_itens), "data/mat_2023.parquet ausente")
  carregar_itens(arq_itens)$itens
}

gerar_respostas <- function(theta, itens, D = 1) {
  P <- prob_3pl(theta, itens$a, itens$b, itens$c, D)
  matrix(rbinom(length(P), 1, P), nrow(P))
}

test_that("CAT completo: 43 itens distintos e EAP final igual ao do teste completo", {
  it <- banco_real()
  ctx <- criar_ctx(it)
  set.seed(10)
  R <- gerar_respostas(c(-1, 0.5, 2, 3), it)
  ref <- eap_matriz(R, ctx)
  res <- rodar_todos(R, CRITERIOS, ctx, seed = 1, nucleos = 1)
  for (nm in names(CRITERIOS)) for (i in seq_len(nrow(R))) {
    tr <- res[res$criterio == nm & res$id == i, ]
    expect_setequal(tr$item, 1:43)
    expect_equal(tr$x, R[i, tr$item])
    expect_equal(tr$eap[43], unname(ref[i, "eap"]), tolerance = 1e-10)
    expect_equal(tr$psd[43], unname(ref[i, "psd"]), tolerance = 1e-10)
  }
})

test_that("rodar_todos é reprodutível e não depende do número de núcleos", {
  it <- banco_real()
  ctx <- criar_ctx(it)
  set.seed(11)
  R <- gerar_respostas(rnorm(6), it)
  crits <- CRITERIOS[c("aleatorio", "entropia")]
  a <- rodar_todos(R, crits, ctx, seed = 5, nucleos = 1, max_itens = 10)
  b <- rodar_todos(R, crits, ctx, seed = 5, nucleos = 2, max_itens = 10)
  expect_identical(a, b)
})

# O MEPV do mirtCAT pondera as respostas por P(x | theta_hat) no EAP (plug-in), enquanto o
# nosso usa a preditiva posterior; para comparar, usa-se aqui a variante plug-in.
crit_mepv_plugin <- function(estado, disp, ctx) {
  it <- ctx$itens[disp, ]
  p1 <- drop(prob_3pl(estado$eap, it$a, it$b, it$c, ctx$D))
  A <- candidatas(estado, disp, ctx)
  v <- function(Ax) { p <- colSums(Ax); drop(ctx$theta^2 %*% Ax) / p - (drop(ctx$theta %*% Ax) / p)^2 }
  disp[which.min(p1 * v(A$A1) + (1 - p1) * v(A$A0))]
}

test_that("sequências de itens concordam com o mirtCAT (MI, MLWI, MEPV plug-in)", {
  skip_if_not_installed("mirtCAT")
  it <- banco_real()
  ctx <- criar_ctx(it)
  mod <- modelo_mirt(it)
  set.seed(12)
  R <- gerar_respostas(rnorm(20, 0.5, 1), it)
  colnames(R) <- sprintf("I%02d", 1:43)
  crits <- c(CRITERIOS, mepv_plugin = crit_mepv_plugin)
  pares <- c(MI = "mfi_eap", MLWI = "lwi", MEPV = "mepv_plugin")
  k <- 10
  for (cm in names(pares)) {
    cat_m <- mirtCAT::mirtCAT(mo = mod, local_pattern = R, method = "EAP", criteria = cm,
                              start_item = cm,
                              design = list(min_items = k, max_items = k, quadpts = length(ctx$theta),
                                            theta_range = range(ctx$theta)))
    seq_m <- t(sapply(cat_m, function(p) p$items_answered[1:k]))
    seq_n <- t(sapply(seq_len(nrow(R)), function(i)
      rodar_cat(R[i, ], crits[[pares[cm]]], ctx, max_itens = k)[, "item"]))
    conc <- mean(seq_m == seq_n)
    message(sprintf("%s: concordância nos %d primeiros itens = %.3f", cm, k, conc))
    expect_gt(conc, 0.95)
  }
})

test_that("bancos das outras áreas: 45 itens alinhados e respostas sem NA", {
  for (area in c("CN", "CH", "LC")) {
    arq <- file.path(raiz, AREAS[[area]]$itens)
    skip_if_not(file.exists(arq), paste(arq, "ausente"))
    b <- carregar_itens(arq, area = area)
    expect_equal(nrow(b$itens), 45)
    expect_equal(nrow(b$mapa), 45 * 4)
    d <- carregar_respostas(b$mapa, sel_aleatorio(500, seed = 1),
                            arquivo = file.path(raiz, AREAS[[area]]$respostas), area = area)
    expect_equal(dim(d$R), c(500, 45))
    expect_true(all(d$R %in% 0:1))
  }
})
