# Critérios de seleção do próximo item.
# Cada critério tem uma função valor_*(estado, disp, ctx), com um valor por item em `disp`,
# e um crit_*(estado, disp, ctx) que devolve o item_id escolhido. `disp` está em ordem
# crescente, então empates ficam com o menor item_id (which.max/which.min pegam o primeiro).
# `estado` vem de iniciar_estado()/atualizar_estado() em R/cat.R.

maximiza <- function(valor) function(estado, disp, ctx) disp[which.max(valor(estado, disp, ctx))]
minimiza <- function(valor) function(estado, disp, ctx) disp[which.min(valor(estado, disp, ctx))]

crit_aleatorio <- function(estado, disp, ctx) disp[sample.int(length(disp), 1)]

# Informação de Fisher nos itens disponíveis, avaliada em theta_hat
info_em <- function(theta_hat, disp, ctx) {
  it <- ctx$itens[disp, ]
  drop(info_3pl(theta_hat, it$a, it$b, it$c, ctx$D))
}

valor_mfi_eap <- function(estado, disp, ctx) info_em(estado$eap, disp, ctx)

# theta_hat = MLE; enquanto o padrão não é misto o MLE diverge e usa-se o EAP
theta_mle_ou_eap <- function(estado, ctx) {
  mle <- if (estado$k == 0) NA_real_ else
    mle_grade(estado$loglik, ctx, estado$itens, estado$x)
  if (is.na(mle)) estado$eap else mle
}
valor_mfi_mle <- function(estado, disp, ctx) info_em(theta_mle_ou_eap(estado, ctx), disp, ctx)

# Informação ponderada pela verossimilhança (Veerkamp & Berger, 1997)
valor_lwi <- function(estado, disp, ctx) {
  L <- exp(estado$loglik - max(estado$loglik))
  drop(L %*% ctx$I[, disp, drop = FALSE]) * ctx$passo
}

# KL global (Chang & Ying, 1996): integral de KL_j(theta_hat || theta) em
# theta_hat +- delta / sqrt(k), com theta_hat = EAP
valor_kl <- function(estado, disp, ctx, delta = 3) {
  r <- delta / sqrt(max(estado$k, 1))
  q <- which(abs(ctx$theta - estado$eap) <= r)
  it <- ctx$itens[disp, ]
  p0 <- drop(prob_3pl(estado$eap, it$a, it$b, it$c, ctx$D))
  Pq <- ctx$P[q, disp, drop = FALSE]
  # KL = p0 log(p0 / P) + (1 - p0) log((1 - p0) / (1 - P))
  kl <- sweep(-log(Pq), 2, p0, "*") + sweep(-log1p(-Pq), 2, 1 - p0, "*") +
    rep(p0 * log(p0) + (1 - p0) * log1p(-p0), each = length(q))
  # Regra do trapézio: o intervalo é truncado, então as bordas pesam metade
  pesos <- rep(ctx$passo, length(q))
  pesos[c(1, length(q))] <- ctx$passo / 2
  drop(pesos %*% kl)
}

# Posterioris não normalizadas após cada resposta possível ao item candidato (Q x J):
# Ax = P(x) pi(. | x), com colSums(Ax) = P(x) (preditiva)
candidatas <- function(estado, disp, ctx) {
  Pd <- ctx$P[, disp, drop = FALSE]
  list(A1 = estado$w * Pd, A0 = estado$w * (1 - Pd))
}

# Variância posterior esperada: sum_x P(x) Var(theta | x)
valor_mepv <- function(estado, disp, ctx) {
  A <- candidatas(estado, disp, ctx)
  ev <- function(Ax) {
    p <- colSums(Ax)
    drop(ctx$theta^2 %*% Ax) - drop(ctx$theta %*% Ax)^2 / p
  }
  ev(A$A1) + ev(A$A0)
}

# Entropia posterior esperada: sum_x P(x) H(pi(theta | x)),
# usando P(x) H_x = -sum Ax log Ax + P(x) log P(x)
valor_entropia <- function(estado, disp, ctx) {
  A <- candidatas(estado, disp, ctx)
  eh <- function(Ax) -colSums(xlogx(Ax)) + xlogx(colSums(Ax))
  eh(A$A1) + eh(A$A0)
}

crit_mfi_eap  <- maximiza(valor_mfi_eap)
crit_mfi_mle  <- maximiza(valor_mfi_mle)
crit_lwi      <- maximiza(valor_lwi)
crit_kl       <- maximiza(valor_kl)
crit_mepv     <- minimiza(valor_mepv)
crit_entropia <- minimiza(valor_entropia)

CRITERIOS <- list(
  aleatorio = crit_aleatorio,
  mfi_eap   = crit_mfi_eap,
  mfi_mle   = crit_mfi_mle,
  lwi       = crit_lwi,
  kl        = crit_kl,
  mepv      = crit_mepv,
  entropia  = crit_entropia
)
