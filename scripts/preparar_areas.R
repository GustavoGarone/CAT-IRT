# Gera os parquets de CN, CH e LC a partir dos microdados do INEP (uso único; MT vem de
# tratamento.R e parametros_mat.R). Rode da raiz do repo:
#   Rscript scripts/preparar_areas.R [pasta DADOS dos microdados]
# Saídas, por área (cn, ch, lc):
#   data/itens_{area}_2023.parquet  itens dos 4 cadernos regulares, com CO_ITEM
#   data/enem_{area}_2023.parquet   NU_NOTA_xx, CO_PROVA_xx e Q01..Q45 binárias (1 = acerto)
# Em LC entram só os participantes que escolheram inglês (TP_LINGUA == 0). O gabarito de LC tem
# 50 posições (5 de inglês, 5 de espanhol e 40 comuns) e a resposta tem 45 (as 5 da língua
# escolhida e as 40 comuns), então o gabarito usado é o das posições 1–5 e 11–50.
library(data.table)
source("R/dados.R")   # AREAS: cadernos, posição inicial e arquivos de saída de cada área

args <- commandArgs(trailingOnly = TRUE)
DADOS <- path.expand(if (length(args)) args[1] else "~/R/microdados_enem_2023/microdados_enem_2023/DADOS")

itens_todos <- fread(file.path(DADOS, "ITENS_PROVA_2023.csv"), encoding = "Latin-1")

for (area in c("CN", "CH", "LC")) {
  t0 <- Sys.time()
  cols <- paste0(c("NU_NOTA_", "CO_PROVA_", "TX_RESPOSTAS_", "TX_GABARITO_"), area)
  if (area == "LC") cols <- c(cols, "TP_LINGUA")
  m <- fread(file.path(DADOS, "MICRODADOS_ENEM_2023.csv"), select = cols, na.strings = "",
             encoding = "Latin-1", showProgress = FALSE)
  setnames(m, cols[1:4], c("nota", "prova", "resp", "gab"))
  m <- na.omit(m)

  # Os 4 cadernos regulares (cores da aplicação principal) são os 4 com mais participantes
  cfg <- AREAS[[area]]
  cadernos <- cfg$cadernos
  stopifnot(setequal(m[, .N, by = prova][order(-N)][1:4, prova], cadernos))
  m <- m[prova %in% cadernos]

  it <- itens_todos[SG_AREA == area & CO_PROVA %in% cadernos]
  if (area == "LC") {
    m <- m[TP_LINGUA == 0][, TP_LINGUA := NULL]
    m[, gab := paste0(substr(gab, 1, 5), substr(gab, 11, 50))]
    it <- it[is.na(TP_LINGUA) | TP_LINGUA == 0]
  }
  stopifnot(all(nchar(m$resp) == 45), all(nchar(m$gab) == 45),
            it[, .N, by = CO_PROVA]$N == 45,
            it[, uniqueN(CO_PROVA), by = CO_ITEM]$V1 == 4)   # mesmos itens nos 4 cadernos

  # Binarização como em tratamento.R: branco (.) e dupla marcação (*) contam como erro
  Q <- vapply(1:45, function(k) as.integer(substr(m$resp, k, k) == substr(m$gab, k, k)),
              integer(nrow(m)))
  colnames(Q) <- sprintf("Q%02d", 1:45)
  out <- data.table(m$nota, m$prova, Q)
  setnames(out, 1:2, paste0(c("NU_NOTA_", "CO_PROVA_"), area))

  it <- it[, .(CO_PROVA, CO_POSICAO, CO_ITEM, TX_GABARITO, IN_ITEM_ABAN, IN_ITEM_ADAPTADO,
               NU_PARAM_A, NU_PARAM_B, NU_PARAM_C)][order(CO_PROVA, CO_POSICAO)]
  # R/dados.R lê Qk como a posição pos0 + k - 1, então as 45 posições de cada caderno têm de
  # ser contíguas (em LC, 1–5 são as de inglês e 6–45 as comuns)
  stopifnot(it[, .N == 45 && all(CO_POSICAO == cfg$pos0 + 0:44), by = CO_PROVA]$V1)

  # O gabarito do item deve coincidir com o do vetor de cada caderno (confere o alinhamento)
  for (p in cadernos) {
    g <- m[prova == p, gab[1]]
    stopifnot(identical(paste(it[CO_PROVA == p, TX_GABARITO], collapse = ""), g))
  }

  arrow::write_parquet(out, cfg$respostas)
  arrow::write_parquet(it, cfg$itens)
  cat(sprintf("%s: cadernos %s | %d participantes | %d itens válidos | %.1f min\n", area,
              paste(cadernos, collapse = ","), nrow(out), it[CO_PROVA == cadernos[1], sum(IN_ITEM_ABAN == 0)],
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  rm(m, Q, out); gc()
}
