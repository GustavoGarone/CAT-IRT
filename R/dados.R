# Leitura e alinhamento dos dados do ENEM 2023, por área. Em MT o item é identificado pela
# tripla (a, b, c), porque parametros_mat.R removeu CO_ITEM. Nas outras áreas
# (scripts/preparar_areas.R), por CO_ITEM. Em LC, só a prova de inglês.

AREAS <- list(
  MT = list(nome = "Matemática", cadernos = 1211:1214, pos0 = 136L,
            itens = "data/mat_2023.parquet", respostas = "data/enem_mt_2023.parquet"),
  CN = list(nome = "Ciências da Natureza", cadernos = 1221:1224, pos0 = 91L,
            itens = "data/itens_cn_2023.parquet", respostas = "data/enem_cn_2023.parquet"),
  CH = list(nome = "Ciências Humanas", cadernos = 1191:1194, pos0 = 46L,
            itens = "data/itens_ch_2023.parquet", respostas = "data/enem_ch_2023.parquet"),
  LC = list(nome = "Linguagens (inglês)", cadernos = 1201:1204, pos0 = 1L,
            itens = "data/itens_lc_2023.parquet", respostas = "data/enem_lc_2023.parquet")
)

# Área a partir dos argumentos de linha de comando (MT se nenhum for uma área). Qualquer
# argumento que não seja uma área nem um dos `extras` aceitos interrompe o script.
area_dos_args <- function(args = commandArgs(trailingOnly = TRUE), extras = character()) {
  ruins <- args[!toupper(args) %in% names(AREAS) & !args %in% extras]
  if (length(ruins)) stop("argumento desconhecido: ", paste(ruins, collapse = ", "),
                          " (use ", paste(c(names(AREAS), extras), collapse = "|"), ")")
  a <- intersect(toupper(args), names(AREAS))
  if (length(a) > 1) stop("mais de uma área: ", paste(a, collapse = ", "))
  if (length(a)) a else "MT"
}

carregar_itens <- function(arquivo = NULL, area = "MT") {
  cfg <- AREAS[[area]]
  par <- arrow::read_parquet(if (is.null(arquivo)) cfg$itens else arquivo)
  cad <- cfg$cadernos
  par <- par[par$IN_ITEM_ABAN == 0 & par$CO_PROVA %in% cad, ]
  chave <- if ("CO_ITEM" %in% names(par)) as.character(par$CO_ITEM) else
    sprintf("%.5f|%.5f|%.5f", par$NU_PARAM_A, par$NU_PARAM_B, par$NU_PARAM_C)

  itens <- unique(data.frame(chave = chave, a = par$NU_PARAM_A, b = par$NU_PARAM_B,
                             c = par$NU_PARAM_C))
  itens <- itens[order(itens$b, itens$a), ]
  itens$item_id <- seq_len(nrow(itens))
  rownames(itens) <- NULL

  mapa <- data.frame(CO_PROVA = par$CO_PROVA, CO_POSICAO = par$CO_POSICAO,
                     item_id = itens$item_id[match(chave, itens$chave)],
                     gabarito = par$TX_GABARITO)

  # Verificações do alinhamento: chave única, cada item uma vez em cada caderno, mesmo gabarito
  stopifnot(
    !anyDuplicated(itens$chave),
    all((par$CO_POSICAO - cfg$pos0 + 1L) %in% 1:45),   # posição -> coluna Qnn
    all(table(mapa$item_id) == length(cad)),
    all(tapply(mapa$CO_PROVA, mapa$item_id, function(p) setequal(p, cad))),
    all(tapply(mapa$gabarito, mapa$item_id, function(g) length(unique(g)) == 1)),
    !anyNA(itens[, c("a", "b", "c")])
  )
  itens$gabarito <- mapa$gabarito[match(itens$item_id, mapa$item_id)]
  list(itens = itens[, c("item_id", "a", "b", "c", "gabarito")], mapa = mapa, area = area)
}

# Matriz de respostas N x J (colunas em ordem de item_id) para uma amostra dos examinados.
# `selecionar(meta)` recebe `nota` e `prova` de todos e devolve os índices das linhas.
carregar_respostas <- function(mapa, selecionar, arquivo = NULL, area = "MT") {
  cfg <- AREAS[[area]]
  col_nota <- paste0("NU_NOTA_", area); col_prova <- paste0("CO_PROVA_", area)
  tab <- arrow::read_parquet(if (is.null(arquivo)) cfg$respostas else arquivo, as_data_frame = FALSE)
  tab <- tab$Filter(arrow::is_in(tab[[col_prova]], arrow::Array$create(cfg$cadernos)))
  meta <- as.data.frame(tab$SelectColumns(match(c(col_nota, col_prova), names(tab)) - 1L))
  names(meta) <- c("nota", "prova")
  idx <- selecionar(meta)
  df <- as.data.frame(tab$Take(idx - 1L))
  rm(tab)

  J <- max(mapa$item_id)
  Rpos <- as.matrix(df[, sprintf("Q%02d", 1:45)])
  R <- matrix(NA_integer_, nrow(df), J, dimnames = list(NULL, sprintf("I%02d", 1:J)))
  for (p in cfg$cadernos) {
    linhas <- which(df[[col_prova]] == p)
    m <- mapa[mapa$CO_PROVA == p, ]
    R[linhas, m$item_id] <- Rpos[linhas, m$CO_POSICAO - cfg$pos0 + 1L]
  }
  stopifnot(!anyNA(R))
  list(R = R, nota = df[[col_nota]], prova = df[[col_prova]], linha = idx)
}

# Seletor: amostra aleatória simples de n examinados, com semente fixa
sel_aleatorio <- function(n, seed) function(meta) {
  set.seed(seed)
  sort(sample.int(nrow(meta), n))
}

# Seletor: n examinados do quartil superior da nota
sel_quartil_superior <- function(n, seed) function(meta) {
  set.seed(seed)
  cand <- which(meta$nota >= quantile(meta$nota, 0.75))
  sort(cand[sample.int(length(cand), n)])
}

# Arquivos de resultados: MT mantém os nomes originais, as outras áreas levam a sigla
arq_resultado <- function(tipo, amostra, area = "MT") {
  sprintf("results/%s_%s.parquet", tipo, if (area == "MT") amostra else paste0(area, "_", amostra))
}
