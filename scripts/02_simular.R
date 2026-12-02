# Roda o CAT com todos os critérios nas 4 amostras e grava as trajetórias em results/.
#   A1: post-hoc, 10 mil examinados aleatórios          (respostas reais)
#   A2: post-hoc, 5 mil do quartil superior da nota      (respostas reais)
#   S1: 10 mil theta verdadeiros sorteados dos EAPs completos de A1 (respostas do 3PL)
#   S2: theta verdadeiro em {-2, -1,5, ..., 4}, 500 por ponto      (respostas do 3PL)
# Uso: Rscript scripts/02_simular.R [MT|CN|CH|LC] [piloto]   (MT se a área for omitida)
source("R/tri.R"); source("R/dados.R"); source("R/criterios.R"); source("R/cat.R")

piloto <- "piloto" %in% commandArgs(trailingOnly = TRUE)
area <- area_dos_args(extras = "piloto")
nucleos <- parallel::detectCores()
dir.create("results", showWarnings = FALSE)

banco <- carregar_itens(area = area)
ctx <- criar_ctx(banco$itens, D = 1)   # D = 1 e priori N(0,1): ver scripts/01_validar_escala.R

gerar_3pl <- function(theta, seed) {
  set.seed(seed)
  P <- prob_3pl(theta, ctx$itens$a, ctx$itens$b, ctx$itens$c, ctx$D)
  matrix(rbinom(length(P), 1, P), nrow(P))
}

simular <- function(nome, R, info, seed) {
  t0 <- Sys.time()
  traj <- rodar_todos(R, CRITERIOS, ctx, seed = seed, nucleos = nucleos)
  ref <- eap_matriz(R, ctx)
  info <- data.frame(id = seq_len(nrow(R)), info, theta_completo = ref[, "eap"],
                     psd_completo = ref[, "psd"])
  arrow::write_parquet(traj, arq_resultado("trajetorias", nome, area))
  arrow::write_parquet(info, arq_resultado("examinados", nome, area))
  cat(sprintf("%s %s: %d examinados x %d critérios em %.1f min\n", area, nome, nrow(R),
              length(CRITERIOS), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

if (piloto) {
  d <- carregar_respostas(banco$mapa, sel_aleatorio(200, seed = 2023), area = area)
  cat("Área:", AREAS[[area]]$nome, "\n")
  for (nm in names(CRITERIOS)) {
    t <- system.time(rodar_todos(d$R, CRITERIOS[nm], ctx, seed = 1, nucleos = 1))["elapsed"]
    cat(sprintf("%-10s %.1f ms por examinado (1 núcleo)\n", nm, 1000 * t / 200))
  }
  quit(save = "no")
}

# A1 e A2: respostas reais
a1 <- carregar_respostas(banco$mapa, sel_aleatorio(10000, seed = 2023), area = area)
simular("A1", a1$R, data.frame(nota = a1$nota, prova = a1$prova, linha = a1$linha), seed = 1e6)

a2 <- carregar_respostas(banco$mapa, sel_quartil_superior(5000, seed = 2024), area = area)
simular("A2", a2$R, data.frame(nota = a2$nota, prova = a2$prova, linha = a2$linha), seed = 2e6)

# S1: theta verdadeiro da distribuição empírica dos EAPs completos de A1
set.seed(2025)
theta_s1 <- sample(eap_matriz(a1$R, ctx)[, "eap"], 10000, replace = TRUE)
simular("S1", gerar_3pl(theta_s1, seed = 2025), data.frame(theta_verdadeiro = theta_s1), seed = 3e6)

# S2: theta verdadeiro numa grade, para viés e RMSE condicionais
theta_s2 <- rep(seq(-2, 4, by = 0.5), each = 500)
simular("S2", gerar_3pl(theta_s2, seed = 2026), data.frame(theta_verdadeiro = theta_s2), seed = 4e6)
