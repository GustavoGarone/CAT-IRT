# Carrega o código do projeto (testthat roda com o diretório em tests/testthat)
raiz <- normalizePath(file.path(testthat::test_path(), "..", ".."))
for (f in c("tri.R", "dados.R", "criterios.R", "cat.R")) source(file.path(raiz, "R", f))

# Banco pequeno sintético, para testes rápidos e independentes dos dados
itens_teste <- function() data.frame(
  item_id = 1:6,
  a = c(1.5, 2.0, 1.0, 2.5, 1.2, 0.8),
  b = c(0.0, 1.0, -1.0, 2.0, 0.5, -0.5),
  c = c(0.20, 0.10, 0.15, 0.25, 0.05, 0.20)
)

# Modelo do mirt com os parâmetros fixos (a1 = D a, d = -D a b, g = c)
modelo_mirt <- function(itens, D = 1) {
  J <- nrow(itens)
  dat <- matrix(rep(0:1, J), 2, J, dimnames = list(NULL, sprintf("I%02d", seq_len(J))))
  sv <- mirt::mirt(dat, 1, itemtype = "3PL", pars = "values", verbose = FALSE)
  for (j in seq_len(J)) {
    nm <- colnames(dat)[j]
    sv$value[sv$item == nm & sv$name == "a1"] <- D * itens$a[j]
    sv$value[sv$item == nm & sv$name == "d"]  <- -D * itens$a[j] * itens$b[j]
    sv$value[sv$item == nm & sv$name == "g"]  <- itens$c[j]
  }
  sv$est <- FALSE
  mirt::mirt(dat, 1, itemtype = "3PL", pars = sv, TOL = NaN, verbose = FALSE)
}

# Posteriori calculada do zero para um padrão (itens j, respostas x), sem passar pelo CAT
post_direta <- function(ctx, j, x) {
  normalizar_log(ctx$logprior + loglik_theta(ctx$theta, ctx$itens, j, x, ctx$D))
}
