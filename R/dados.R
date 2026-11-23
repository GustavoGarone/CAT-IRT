# Leitura e alinhamento dos dados do ENEM 2023 - Matemática.
# O item é identificado pela tripla (a, b, c): CO_ITEM foi removido em parametros_mat.R.

CADERNOS <- 1211:1214

carregar_itens <- function(arquivo = "data/mat_2023.parquet") {
  par <- arrow::read_parquet(arquivo)
  par <- par[par$IN_ITEM_ABAN == 0 & par$CO_PROVA %in% CADERNOS, ]
  chave <- sprintf("%.5f|%.5f|%.5f", par$NU_PARAM_A, par$NU_PARAM_B, par$NU_PARAM_C)

  itens <- unique(data.frame(chave = chave, a = par$NU_PARAM_A, b = par$NU_PARAM_B,
                             c = par$NU_PARAM_C))
  itens <- itens[order(itens$b, itens$a), ]
  itens$item_id <- seq_len(nrow(itens))
  rownames(itens) <- NULL

  mapa <- data.frame(CO_PROVA = par$CO_PROVA, CO_POSICAO = par$CO_POSICAO,
                     item_id = itens$item_id[match(chave, itens$chave)],
                     gabarito = par$TX_GABARITO)

  # Verificações do alinhamento: 43 itens, cada um uma vez em cada caderno, mesmo gabarito
  stopifnot(
    nrow(itens) == 43,
    all(table(mapa$item_id) == length(CADERNOS)),
    all(tapply(mapa$CO_PROVA, mapa$item_id, function(p) setequal(p, CADERNOS))),
    all(tapply(mapa$gabarito, mapa$item_id, function(g) length(unique(g)) == 1)),
    !anyNA(itens[, c("a", "b", "c")])
  )
  itens$gabarito <- mapa$gabarito[match(itens$item_id, mapa$item_id)]
  list(itens = itens[, c("item_id", "a", "b", "c", "gabarito")], mapa = mapa)
}

# Matriz de respostas N x 43 (colunas em ordem de item_id) para uma amostra dos examinados.
# `selecionar(meta)` recebe NU_NOTA_MT e CO_PROVA_MT de todos e devolve os índices das linhas.
carregar_respostas <- function(mapa, selecionar, arquivo = "data/enem_mt_2023.parquet") {
  tab <- arrow::read_parquet(arquivo, as_data_frame = FALSE)
  tab <- tab$Filter(arrow::is_in(tab$CO_PROVA_MT, arrow::Array$create(CADERNOS)))
  meta <- as.data.frame(tab$SelectColumns(match(c("NU_NOTA_MT", "CO_PROVA_MT"), names(tab)) - 1L))
  idx <- selecionar(meta)
  df <- as.data.frame(tab$Take(idx - 1L))
  rm(tab)

  qcols <- sprintf("Q%02d", 1:45)
  Rpos <- as.matrix(df[, qcols])
  R <- matrix(NA_integer_, nrow(df), 43, dimnames = list(NULL, sprintf("I%02d", 1:43)))
  for (p in CADERNOS) {
    linhas <- which(df$CO_PROVA_MT == p)
    m <- mapa[mapa$CO_PROVA == p, ]
    R[linhas, m$item_id] <- Rpos[linhas, m$CO_POSICAO - 135L]
  }
  stopifnot(!anyNA(R))
  list(R = R, nota = df$NU_NOTA_MT, prova = df$CO_PROVA_MT, linha = idx)
}

# Seletor: amostra aleatória simples de n examinados, com semente fixa
sel_aleatorio <- function(n, seed) function(meta) {
  set.seed(seed)
  sort(sample.int(nrow(meta), n))
}

# Seletor: n examinados do quartil superior de NU_NOTA_MT
sel_quartil_superior <- function(n, seed) function(meta) {
  set.seed(seed)
  cand <- which(meta$NU_NOTA_MT >= quantile(meta$NU_NOTA_MT, 0.75))
  sort(cand[sample.int(length(cand), n)])
}
