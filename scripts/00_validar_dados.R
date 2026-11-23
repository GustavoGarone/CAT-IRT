# Monta o banco de 43 itens pela tripla (a, b, c) e confere o mapeamento posição -> item:
# a proporção de acerto de um mesmo item deve ser parecida nos 4 cadernos.
source("R/dados.R")

banco <- carregar_itens()   # para com erro se o alinhamento falhar
cat("Itens válidos:", nrow(banco$itens), "\n")
print(summary(banco$itens[, c("a", "b", "c")]))

dados <- carregar_respostas(banco$mapa, sel_aleatorio(40000, seed = 2))
p <- sapply(sort(unique(dados$prova)), function(pr) colMeans(dados$R[dados$prova == pr, ]))
colnames(p) <- sort(unique(dados$prova))
amplitude <- apply(p, 1, function(v) diff(range(v)))
cat(sprintf("\nAmplitude da proporção de acerto entre cadernos: máx = %.3f, média = %.3f\n",
            max(amplitude), mean(amplitude)))
print(round(cbind(banco$itens[, c("a", "b", "c")], p), 3))

# Um mapeamento errado misturaria itens de dificuldades muito diferentes; o certo dá
# correlação alta entre cadernos. A amplitude restante é efeito de posição (cansaço/tempo):
# o mesmo item tem acerto menor quando aparece mais para o fim do caderno.
r <- cor(p)
cat(sprintf("\nMenor correlação entre cadernos: %.4f\n", min(r)))
stopifnot(min(r) > 0.97)

pos <- banco$mapa[order(banco$mapa$item_id, banco$mapa$CO_PROVA), ]
pos$p <- as.vector(t(p))
pos$dp <- pos$p - ave(pos$p, pos$item_id)
pos$dpos <- pos$CO_POSICAO - ave(pos$CO_POSICAO, pos$item_id)
ef <- coef(lm(dp ~ dpos, data = pos))[2]
cat(sprintf("Efeito de posição: %+.4f na proporção de acerto por posição adiante (%+.3f em 45)\n", ef, 44 * ef))
