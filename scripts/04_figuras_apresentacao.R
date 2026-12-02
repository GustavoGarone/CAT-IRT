# Figuras e números da apresentação (apresentacao/). Foco: regra de parada PSD <= 0,3.
source("R/tri.R"); source("R/dados.R"); source("R/criterios.R"); source("R/cat.R")
source("R/metricas.R"); source("R/estilo.R")

banco <- carregar_itens()
ctx <- criar_ctx(banco$itens)
J <- nrow(banco$itens)

L <- lapply(names(AMOSTRAS), function(a) { x <- ler_resultado(a); x$d[, amostra := a]; x })
names(L) <- names(AMOSTRAS)

# ---------------------------------------------------------------------------------------
# 1. Validação: EAP do teste completo x nota oficial do INEP (A1)
info1 <- L$A1$info[nota > 0]
fit <- lm(nota ~ theta_completo, data = info1)
salvar("validacao_nota.png",
  ggplot(info1, aes(theta_completo, nota)) +
    geom_point(alpha = 0.12, size = 0.9, colour = AZUL) +
    geom_abline(intercept = coef(fit)[1], slope = coef(fit)[2], colour = TINTA, linewidth = 0.5) +
    annotate("text", x = -1.3, y = 860, hjust = 0, vjust = 1, size = 6, lineheight = 1.15,
             family = FONTE, colour = TINTA,
             label = sprintf("nota = %s + %s θ\nr = %s", fmt(coef(fit)[1], 1), fmt(coef(fit)[2], 1),
                             fmt(floor(1e6 * cor(info1$theta_completo, info1$nota)) / 1e6, 6))) +
    sx() + tema + labs(x = sprintf("θ estimado (EAP, %d itens)", J), y = "Nota oficial do INEP"),
  w = 6.8, h = 5.4)

# ---------------------------------------------------------------------------------------
# 2. A prova é difícil: informação do teste x distribuição de θ (painéis empilhados, eixo x comum)
th <- ctx$theta[ctx$theta >= -3 & ctx$theta <= 4.5]
inf_teste <- data.table(theta = th, y = rowSums(ctx$I)[match(th, ctx$theta)],
                        painel = "Informação de Fisher do teste")
dens <- density(L$A1$info$theta_completo, from = -3, to = 4.5, n = 300)
dens <- data.table(theta = dens$x, y = dens$y, painel = "Distribuição de θ dos participantes")
dd <- rbind(inf_teste, dens)[, painel := factor(painel, unique(painel))]
salvar("informacao_teste.png",
  ggplot(dd, aes(theta, y)) +
    geom_area(data = function(d) d[painel == levels(painel)[2]], fill = AZUL, alpha = 0.15) +
    geom_line(colour = AZUL, linewidth = 1) +
    geom_rug(data = data.table(theta = banco$itens$b, y = 0,
                               painel = factor(levels(dd$painel)[1], levels(dd$painel))),
             sides = "b", colour = TINTA2, length = unit(0.07, "npc")) +
    geom_vline(xintercept = 0, colour = TINTA2, linewidth = 0.4) +
    facet_wrap(~painel, ncol = 1, scales = "free_y") +
    sx() + sy() + tema + theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank()) +
    labs(x = "θ", y = NULL),
  w = 7.2, h = 5.6)

# ---------------------------------------------------------------------------------------
# 3. As duas posterioris possíveis após o 1º item, para o item de maior informação de Fisher
# e para o de maior informação mútua (estado inicial, priori N(0, 1))
e0 <- iniciar_estado(ctx)
i_f <- crit_mfi_eap(e0, seq_len(J), ctx); i_e <- crit_entropia(e0, seq_len(J), ctx)
duas <- rbindlist(lapply(c(i_f, i_e), function(j) {
  P <- ctx$P[, j]
  p1 <- sum(e0$w * P)
  w1 <- e0$w * P / p1; w0 <- e0$w * (1 - P) / (1 - p1)
  im <- entropia(e0$w) - (p1 * entropia(w1) + (1 - p1) * entropia(w0))
  it <- banco$itens[j, ]
  quem <- if (j == i_f) "Maior informação de Fisher em θ = 0" else "Maior informação mútua"
  titulo <- sprintf("%s\na = %s e b = %s  |  I = %s bit", quem, fmt(it$a), fmt(it$b), fmt(im, 3))
  rbind(data.table(theta = ctx$theta, dens = e0$w / ctx$passo, curva = "priori", painel = titulo),
        data.table(theta = ctx$theta, dens = w1 / ctx$passo, curva = sprintf("acerto (%s%%)", round(100 * p1)), painel = titulo),
        data.table(theta = ctx$theta, dens = w0 / ctx$passo, curva = sprintf("erro (%s%%)", round(100 * (1 - p1))), painel = titulo))
}))
duas[, painel := factor(painel, unique(painel))]
duas <- duas[theta >= -3.5 & theta <= 3.5]
picos <- duas[curva != "priori", .SD[which.max(dens)], by = .(painel, curva)]
salvar("duas_posterioris.png",
  ggplot(duas, aes(theta, dens)) +
    geom_area(data = function(d) d[curva == "priori"], fill = CINZA, alpha = 0.35) +
    geom_line(data = function(d) d[curva != "priori"], aes(group = curva, colour = startsWith(curva, "acerto")),
              linewidth = 1.2) +
    geom_text(data = picos, aes(label = curva, colour = startsWith(curva, "acerto"),
                                hjust = ifelse(startsWith(curva, "acerto"), 0, 1),
                                x = theta + ifelse(startsWith(curva, "acerto"), 0.35, -0.35)),
              vjust = 0, size = 5.6, family = FONTE) +
    scale_colour_manual(values = c(`TRUE` = AZUL, `FALSE` = TINTA2), guide = "none") +
    facet_wrap(~painel) + sx() + sy(expand = expansion(mult = c(0, 0.18))) +
    tema + theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank()) +
    labs(x = "θ", y = "Densidade"),
  w = 12, h = 5)

# ---------------------------------------------------------------------------------------
# 4. Evolução da posteriori de um examinado do quartil superior (A2), seleção pela entropia
d2 <- L$A2$d[criterio == "entropia"]
alvo_id <- d2[k == 15 & psd < 0.3 & abs(eap - 1.6) < 0.15, id][1]
tr <- d2[id == alvo_id][order(k)]
KS <- c(0, 1, 2, 4, 8, 15)
post <- rbindlist(lapply(KS, function(kk) {
  w <- if (kk == 0) normalizar_log(ctx$logprior) else
    normalizar_log(ctx$logprior + loglik_theta(ctx$theta, ctx$itens, tr$item[1:kk], tr$x[1:kk]))
  data.table(k = kk, theta = ctx$theta, dens = w / ctx$passo)
}))
post <- post[theta >= -3 & theta <= 4]
seq_cores <- setNames(colorRampPalette(c("#a9c8ef", "#0d3f80"))(length(KS)), KS)
salvar("posteriori_evolucao.png",
  ggplot(post, aes(theta, dens, group = k, colour = factor(k))) +
    geom_line(linewidth = 1.1) +
    scale_colour_manual(values = seq_cores, labels = paste0(KS, ifelse(KS == 1, " item", " itens")),
                        guide = guide_legend(nrow = 1, override.aes = list(linewidth = 2.5))) +
    sx() + sy(expand = expansion(mult = c(0, 0.12))) +
    tema + theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank()) +
    labs(x = "θ", y = "Densidade a posteriori"),
  w = 10.5, h = 4.6)

# ---------------------------------------------------------------------------------------
# 5. Proporção que já atingiu PSD <= 0,3 x k (mesma figura do scripts/05 para as outras áreas)
res <- rbindlist(lapply(c("A1", "A2"), function(a)
  prop_atingiu(L[[a]]$d, ALVO, J)[, amostra := AMOSTRAS[a]]))
res[, `:=`(nome = factor(NOMES[criterio], NOMES), amostra = factor(amostra, AMOSTRAS[c("A1", "A2")]))]
teto <- res[criterio == "entropia" & k == J]
cat(sprintf("Atingem PSD <= %s com a entropia: %s\n", ALVO,
            paste(teto$amostra, sprintf("%.1f%%", 100 * teto$prop), collapse = ", ")))
salvar("psd_por_k.png",
  ggplot(res, aes(k, prop, group = nome)) +
    geom_line(data = function(d) d[!criterio %in% DESTAQUE], colour = CINZA, linewidth = 0.6) +
    geom_line(data = function(d) d[criterio %in% DESTAQUE], aes(colour = nome), linewidth = 1.1) +
    geom_text(data = teto, aes(label = paste0(fmt(100 * prop, 0), "%"), vjust = ifelse(prop > 0.9, 1.6, -0.6), group = NULL),
              hjust = 1, family = FONTE, colour = TINTA2, size = 5) +
    scale_colour_manual(values = CORES, breaks = unname(NOMES[DESTAQUE])) +
    scale_y_continuous(labels = function(v) paste0(100 * v, "%"), limits = c(0, 1),
                       breaks = c(0, 0.25, 0.5, 0.75, 1)) +
    sx(breaks = c(0, 10, 20, 30, 40)) + facet_wrap(~amostra) + tema +
    labs(x = "Itens aplicados", y = "Já atingiram PSD ≤ 0,3",
         caption = "Rótulo: total que atinge o alvo com a entropia. Cinza: MEPV, KL global, LWI e aleatório.") +
    theme(plot.caption = element_text(colour = TINTA2, hjust = 0, size = rel(0.75))),
  w = 11.5, h = 5)

# ---------------------------------------------------------------------------------------
# 6. Diferença pareada da PSD em relação à entropia (acima de 0: PSD maior que a da entropia)
dif <- rbindlist(lapply(c("A1", "A2"), function(a)
  diferenca_pareada(L[[a]]$d)[criterio %in% c("mfi_eap", "mfi_mle", "mepv") & k <= 25][
    , amostra := AMOSTRAS[a]]))
dif[, `:=`(nome = factor(NOMES[criterio], NOMES), amostra = factor(amostra, AMOSTRAS[c("A1", "A2")]))]
CORES_DIF <- c(CORES[c("Fisher (EAP)", "Fisher (MLE)")], MEPV = TINTA2)
salvar("dif_pareada.png",
  ggplot(dif, aes(k, dif, colour = nome, fill = nome)) +
    geom_hline(yintercept = 0, colour = TINTA, linewidth = 0.5) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
    geom_line(linewidth = 1.1) +
    scale_colour_manual(values = CORES_DIF, aesthetics = c("colour", "fill")) +
    sy() + facet_wrap(~amostra, scales = "free_y") + tema +
    labs(x = "Itens aplicados", y = "PSD do critério − PSD da entropia",
         caption = "Faixas: IC de 95% da média pareada. Acima de zero, a entropia tem PSD menor.") +
    theme(plot.caption = element_text(colour = TINTA2, hjust = 0, size = rel(0.75))),
  w = 11.5, h = 5)

# ---------------------------------------------------------------------------------------
# 7. Itens até PSD <= 0,3 (examinados que atingem o alvo com todos os critérios)
KA <- lapply(L, function(x) k_alvo_pareado(x$d, ALVO))

medias <- rbindlist(lapply(names(KA), function(a)
  economia_alvo(KA[[a]], names(NOMES))[, amostra := AMOSTRAS[a]]))
setcolorder(medias, "amostra")
medias[, `:=`(nome = factor(NOMES[criterio], rev(NOMES)), amostra = factor(amostra, AMOSTRAS))]
fwrite(medias, "results/apresentacao_itens_alvo.csv")

salvar("itens_ate_alvo.png",
  ggplot(medias[criterio != "aleatorio"], aes(media, nome, colour = nome)) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 1, orientation = "y") +
    geom_point(size = 4.2) +
    geom_text(data = function(d) d[criterio %in% DESTAQUE], aes(label = fmt(media, 1)),
              vjust = -1, size = 5, family = FONTE, colour = TINTA) +
    scale_colour_manual(values = CORES, guide = "none") +
    scale_y_discrete(expand = expansion(add = c(0.6, 1))) +
    sx() + facet_wrap(~amostra, nrow = 1) + tema +
    labs(x = "Itens até PSD ≤ 0,3 (média e IC de 95%)", y = NULL),
  w = 13, h = 5.2)

# ---------------------------------------------------------------------------------------
# 8. Comparação examinado a examinado contra os dois Fisher
eco <- melt(medias[criterio %in% c("mfi_eap", "mfi_mle"), .(amostra, nome, menos, igual, mais)],
            id.vars = c("amostra", "nome"), variable.name = "res", value.name = "p")
eco[, res := factor(res, c("mais", "igual", "menos"),
                    c("Menos itens com Fisher", "Empate", "Menos itens com entropia"))]
eco[, nome := factor(paste("vs.", nome), c("vs. Fisher (MLE)", "vs. Fisher (EAP)"))]
salvar("economia_pareada.png",
  ggplot(eco, aes(p, nome, fill = res)) +
    geom_col(width = 0.62, colour = FUNDO, linewidth = 1) +
    geom_text(aes(label = ifelse(p > 0.06, sprintf("%.0f%%", 100 * p), "")),
              position = position_stack(vjust = 0.5), colour = "white", size = 5,
              fontface = "bold", family = FONTE) +
    scale_fill_manual(values = c("Menos itens com Fisher" = LARANJA, "Empate" = CINZA,
                                 "Menos itens com entropia" = AZUL),
                      breaks = c("Menos itens com entropia", "Empate", "Menos itens com Fisher")) +
    scale_x_continuous(labels = function(x) paste0(100 * x, "%"), breaks = c(0, 0.5, 1),
                       expand = expansion(mult = c(0, 0.03))) +
    facet_wrap(~amostra, ncol = 2) + tema +
    theme(panel.grid.major.y = element_blank(), panel.spacing.x = unit(2.5, "lines")) +
    labs(x = "Participantes que atingem PSD ≤ 0,3", y = NULL),
  w = 11.5, h = 5)

# ---------------------------------------------------------------------------------------
# 9. Economia por faixa de θ de referência (entropia x Fisher EAP), amostras A2 e S2
faixa <- rbindlist(lapply(c("A2", "S2"), function(a) {
  ref <- L[[a]]$d[criterio == "entropia" & k == 1, .(id, ref)]
  w <- KA[[a]][ref, on = "id", nomatch = 0]
  w[, faixa := cut(ref, c(-Inf, 1, 1.5, 2, 2.5, Inf),
                   c("< 1", "1 a 1,5", "1,5 a 2", "2 a 2,5", "≥ 2,5"), right = FALSE)]
  w[, {e <- mfi_eap - entropia; ic <- ic95(e)
       .(economia = mean(e), lo = ic[1], hi = ic[2], n = .N)},
    by = faixa][, amostra := AMOSTRAS[a]]
}))
faixa <- faixa[n >= 50][order(amostra, faixa)]
faixa[, amostra := factor(amostra, AMOSTRAS[c("A2", "S2")])]
fwrite(faixa, "results/apresentacao_economia_faixa.csv")
salvar("economia_faixa.png",
  ggplot(faixa, aes(faixa, economia)) +
    geom_hline(yintercept = 0, colour = TINTA, linewidth = 0.5) +
    geom_col(fill = AZUL, width = 0.6) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, colour = TINTA, linewidth = 0.6) +
    geom_text(aes(y = pmax(hi, 0), label = fmt(economia, 1)), vjust = -0.6, size = 5.2,
              family = FONTE, colour = TINTA) +
    sy(expand = expansion(mult = c(0.05, 0.15))) +
    facet_wrap(~amostra) + tema + theme(panel.grid.major.x = element_blank()) +
    labs(x = "Faixa de θ de referência", y = "Itens economizados\nem relação ao Fisher (EAP)"),
  w = 11.5, h = 4.8)

# ---------------------------------------------------------------------------------------
# 10. Precisão no ponto de parada (mesmos examinados): RMSE e PSD finais
prec <- rbindlist(lapply(names(KA), function(a) {
  w <- KA[[a]]; d <- L[[a]]$d[id %in% w$id]
  setorder(d, criterio, id, k)
  p <- d[, .SD[psd <= ALVO][1], by = .(criterio, id)]
  p[, .(itens = mean(k), psd = mean(psd), rmse = sqrt(mean((eap - ref)^2))), by = criterio][
    , amostra := a]
}))
fwrite(prec, "results/apresentacao_precisao_parada.csv")

options(width = 160)
cat("Examinado ilustrativo (A2):", alvo_id, " theta completo:",
    round(L$A2$d[criterio == "entropia" & id == alvo_id & k == J, eap], 2), "\n")
cat("1º item: Fisher =", i_f, " entropia =", i_e, "\n")
print(unique(duas$painel))
print(medias[criterio %in% c("mfi_eap", "mfi_mle", "mepv", "kl"),
             .(amostra, criterio, media = round(media, 2), economia = round(economia, 2),
               eco_lo = round(eco_lo, 2), eco_hi = round(eco_hi, 2), menos = round(menos, 3),
               mais = round(mais, 3), n)])
print(medias[criterio == "entropia", .(amostra, media = round(media, 2), n)])
print(faixa)
print(prec[criterio %in% c("entropia", "mfi_eap", "mfi_mle")][order(amostra, criterio)])
