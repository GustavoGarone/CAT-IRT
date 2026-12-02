# Funções de TRI (3PL) em grade de quadratura.
# Convenção: matrizes Q x J (pontos da grade nas linhas, itens nas colunas).

grade_theta <- function(min = -5, max = 5, passo = 0.05) seq(min, max, by = passo)

# P(X = 1 | theta) no 3PL; theta de tamanho Q e a, b, c de tamanho J -> matriz Q x J
prob_3pl <- function(theta, a, b, c, D = 1) {
  Q <- length(theta)
  z <- outer(theta, b, "-") * rep(D * a, each = Q)
  rep(c, each = Q) + rep(1 - c, each = Q) / (1 + exp(-z))
}

# Informação de Fisher do 3PL: D^2 a^2 (1 - P)/P ((P - c)/(1 - c))^2
info_3pl <- function(theta, a, b, c, D = 1) {
  Q <- length(theta)
  P <- prob_3pl(theta, a, b, c, D)
  cc <- rep(c, each = Q)
  rep((D * a)^2, each = Q) * (1 - P) / P * ((P - cc) / (1 - cc))^2
}

# Contexto fixo da simulação: grade, priori e matrizes pré-computadas
criar_ctx <- function(itens, D = 1, theta = grade_theta()) {
  P <- prob_3pl(theta, itens$a, itens$b, itens$c, D)
  logprior <- dnorm(theta, log = TRUE)
  list(
    itens = itens, D = D, theta = theta, passo = theta[2] - theta[1],
    logprior = logprior - log(sum(exp(logprior))),
    P = P, logP = log(P), log1mP = log1p(-P),
    I = info_3pl(theta, itens$a, itens$b, itens$c, D)
  )
}

normalizar_log <- function(lp) {
  w <- exp(lp - max(lp))
  w / sum(w)
}

# Medidas de informação em bits (log na base 2), como na disciplina
# x log2 x, com 0 em x = 0 (pmax evita log(0) sem o custo de ifelse; mantém as dimensões)
xlogx <- function(x) x * log2(pmax(x, .Machine$double.xmin))

eap <- function(w, theta) sum(w * theta)
psd <- function(w, theta) sqrt(max(sum(w * theta^2) - sum(w * theta)^2, 0))

# Entropia discreta da posteriori na grade fixa, em bits. Difere da entropia diferencial
# por log2(passo), uma constante que não muda o argmin entre itens.
entropia <- function(w) -sum(xlogx(w))

# Log-verossimilhança de um padrão (itens j, respostas x) avaliada em theta
loglik_theta <- function(theta, itens, j, x, D = 1) {
  P <- prob_3pl(theta, itens$a[j], itens$b[j], itens$c[j], D)
  drop(log(P) %*% x + log1p(-P) %*% (1 - x))
}

# MLE: máximo da log-verossimilhança na grade, refinado por optimize na vizinhança.
# Só existe com padrão misto (ao menos um acerto e um erro); senão devolve NA.
mle_grade <- function(loglik, ctx, j, x, limites = c(-4, 4)) {
  if (all(x == 1) || all(x == 0)) return(NA_real_)
  q <- which.max(loglik)
  int <- pmin(pmax(ctx$theta[q] + c(-1, 1) * ctx$passo, limites[1]), limites[2])
  if (int[1] >= int[2]) return(int[1])
  f <- function(t) loglik_theta(t, ctx$itens, j, x, ctx$D)
  optimize(f, int, maximum = TRUE)$maximum
}

# Posteriori, EAP e PSD do teste completo para uma matriz de respostas N x J (vetorizado)
eap_matriz <- function(R, ctx, blocos = 20000) {
  N <- nrow(R)
  out <- matrix(NA_real_, N, 3, dimnames = list(NULL, c("eap", "psd", "H")))
  for (ini in seq(1, N, by = blocos)) {
    idx <- ini:min(N, ini + blocos - 1)
    Rb <- R[idx, , drop = FALSE]
    lp <- Rb %*% t(ctx$logP) + (1 - Rb) %*% t(ctx$log1mP)
    lp <- sweep(lp, 2, ctx$logprior, "+")
    W <- exp(lp - apply(lp, 1, max))
    W <- W / rowSums(W)
    m1 <- drop(W %*% ctx$theta)
    m2 <- drop(W %*% ctx$theta^2)
    out[idx, "eap"] <- m1
    out[idx, "psd"] <- sqrt(pmax(m2 - m1^2, 0))
    out[idx, "H"] <- -rowSums(xlogx(W))
  }
  out
}
