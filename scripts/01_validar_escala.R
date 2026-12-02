# Reproduz NU_NOTA_MT com o EAP do teste completo e escolhe a constante D e a priori.
#
# Resultado (5 mil examinados, semente 1): com D = 1 e priori N(0,1),
#   NU_NOTA_MT = 500 + 129,6 * EAP   (cor = 0,999998; resíduo ~0,25 ponto)
# com intercepto ~0. Com D = 1,7 ou priori com outro desvio a relação deixa de ser linear
# (resíduo de 6 a 22 pontos). Examinados sem nenhum acerto recebem nota 0 do INEP.
source("R/tri.R"); source("R/dados.R")

area <- area_dos_args()   # Rscript scripts/01_validar_escala.R [MT|CN|CH|LC]
banco <- carregar_itens(area = area)
dados <- carregar_respostas(banco$mapa, sel_aleatorio(5000, seed = 1), area = area)
ok <- dados$nota > 0
cat(sprintf("Examinados com nota 0 (excluídos): %d, todos com %s acertos\n",
            sum(!ok), paste(unique(rowSums(dados$R)[!ok]), collapse = ",")))
nota <- dados$nota[ok]

for (D in c(1, 1.7)) for (s in c(0.8, 1, 1.25)) {
  ctx <- criar_ctx(banco$itens, D = D)
  ctx$logprior <- dnorm(ctx$theta, sd = s, log = TRUE)
  e <- eap_matriz(dados$R[ok, ], ctx)[, "eap"]
  f <- lm(nota ~ e)
  cat(sprintf("D = %.1f | priori sd = %.2f | cor = %.7f | nota = %6.2f + %6.2f * EAP | resíduo = %6.3f\n",
              D, s, cor(e, nota), coef(f)[1], coef(f)[2], sigma(f)))
}
