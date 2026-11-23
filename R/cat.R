# Laço do CAT item a item. A resposta de cada examinado a todos os 43 itens já é conhecida
# (real, no post-hoc, ou gerada pelo 3PL): o CAT apenas revela a coluna do item escolhido.

iniciar_estado <- function(ctx) {
  w <- normalizar_log(ctx$logprior)
  list(k = 0L, itens = integer(0), x = integer(0),
       loglik = numeric(length(ctx$theta)), w = w,
       eap = eap(w, ctx$theta), psd = psd(w, ctx$theta))
}

atualizar_estado <- function(estado, j, x, ctx) {
  estado$k <- estado$k + 1L
  estado$itens <- c(estado$itens, j)
  estado$x <- c(estado$x, x)
  estado$loglik <- estado$loglik + if (x == 1) ctx$logP[, j] else ctx$log1mP[, j]
  estado$w <- normalizar_log(ctx$logprior + estado$loglik)
  estado$eap <- eap(estado$w, ctx$theta)
  estado$psd <- psd(estado$w, ctx$theta)
  estado
}

# Trajetória de um examinado: uma linha por item aplicado
rodar_cat <- function(resp, criterio, ctx, max_itens = length(resp)) {
  estado <- iniciar_estado(ctx)
  disp <- seq_along(resp)
  traj <- matrix(NA_real_, max_itens, 6,
                 dimnames = list(NULL, c("k", "item", "x", "eap", "psd", "H")))
  for (k in seq_len(max_itens)) {
    j <- criterio(estado, disp, ctx)
    estado <- atualizar_estado(estado, j, resp[j], ctx)
    disp <- disp[disp != j]
    traj[k, ] <- c(k, j, resp[j], estado$eap, estado$psd, entropia(estado$w))
  }
  traj
}

# Todos os critérios para todos os examinados (linhas de R). A semente de cada examinado é
# seed + i, então o resultado não depende do número de núcleos.
rodar_todos <- function(R, criterios, ctx, seed, nucleos = parallel::detectCores(),
                        max_itens = ncol(R)) {
  um <- function(i) {
    do.call(rbind, lapply(names(criterios), function(nm) {
      set.seed(seed + i)
      tr <- rodar_cat(R[i, ], criterios[[nm]], ctx, max_itens)
      data.frame(criterio = nm, id = i, tr)
    }))
  }
  res <- parallel::mclapply(seq_len(nrow(R)), um, mc.cores = nucleos)
  erros <- vapply(res, inherits, logical(1), "try-error")
  if (any(erros)) stop("Falha em ", sum(erros), " examinados: ", res[[which(erros)[1]]])
  out <- do.call(rbind, res)
  out$k <- as.integer(out$k); out$item <- as.integer(out$item); out$x <- as.integer(out$x)
  out
}
