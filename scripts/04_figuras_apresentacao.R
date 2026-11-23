# Figuras e números da apresentação (apresentacao/). Foco: regra de parada PSD <= 0,3.
# Estilo alinhado a apresentacao/estilo.css: fundo creme, tinta escura, entropia em azul.
source("R/tri.R"); source("R/dados.R"); source("R/criterios.R"); source("R/cat.R")
source("R/metricas.R")
library(ggplot2)

SAIDA <- "apresentacao/figuras"
dir.create(SAIDA, recursive = TRUE, showWarnings = FALSE)
ALVO <- 0.3

FUNDO <- "#fbfaf7"; TINTA <- "#1c1b19"; TINTA2 <- "#5f5d57"; GRADE <- "#e7e4dc"
AZUL <- "#2a78d6"; VERDE <- "#1baf7a"; AMARELO <- "#eda100"; CINZA <- "#b9b6ad"

NOMES <- c(entropia = "Entropia esperada", mfi_eap = "Fisher (EAP)", mfi_mle = "Fisher (MLE)",
           mepv = "MEPV", kl = "KL global", lwi = "LWI", aleatorio = "Aleatório")
CORES <- c("Entropia esperada" = AZUL, "Fisher (EAP)" = VERDE, "Fisher (MLE)" = AMARELO,
           "MEPV" = CINZA, "KL global" = CINZA, "LWI" = CINZA, "Aleatório" = CINZA)
AMOSTRAS <- c(A1 = "A1 · post-hoc", A2 = "A2 · quartil superior",
              S1 = "S1 · 3PL θ empírico", S2 = "S2 · 3PL θ em grade")

tema <- theme_minimal(base_size = 20) +
  theme(plot.background = element_rect(fill = FUNDO, colour = NA),
        panel.background = element_rect(fill = FUNDO, colour = NA),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = GRADE, linewidth = 0.4),
        text = element_text(colour = TINTA), axis.text = element_text(colour = TINTA2),
        strip.text = element_text(face = "bold", hjust = 0, colour = TINTA),
        legend.position = "top", legend.title = element_blank(),
        legend.justification = "left", plot.margin = margin(10, 16, 10, 10))
# Números com vírgula decimal nos eixos e rótulos
virg <- function(x) ifelse(is.na(x), NA, format(x, decimal.mark = ",", trim = TRUE, drop0trailing = TRUE))
fmt <- function(x, d = 2) formatC(x, format = "f", digits = d, decimal.mark = ",")
sx <- function(...) scale_x_continuous(labels = virg, ...)
sy <- function(...) scale_y_continuous(labels = virg, ...)
salvar <- function(nome, g, w = 11, h = 5.6) {
  ggsave(file.path(SAIDA, nome), g, width = w, height = h, dpi = 200, bg = FUNDO)
}

banco <- carregar_itens()
ctx <- criar_ctx(banco$itens)

ler <- function(a) {
  traj <- arrow::read_parquet(sprintf("results/trajetorias_%s.parquet", a))
  info <- arrow::read_parquet(sprintf("results/examinados_%s.parquet", a))
  ref <- if (startsWith(a, "S")) "theta_verdadeiro" else "theta_completo"
  list(d = com_referencia(traj, info, ref)[, amostra := a], info = as.data.table(info))
}
L <- lapply(names(AMOSTRAS), ler); names(L) <- names(AMOSTRAS)

# ---------------------------------------------------------------------------------------
# 1. Validação: nosso EAP do teste completo x nota oficial do INEP (A1)
info1 <- L$A1$info[nota > 0]
fit <- lm(nota ~ theta_completo, data = info1)
salvar("validacao_nota.png",
  ggplot(info1, aes(theta_completo, nota)) +
    geom_point(alpha = 0.12, size = 0.9, colour = AZUL) +
    geom_abline(intercept = coef(fit)[1], slope = coef(fit)[2], colour = TINTA, linewidth = 0.5,
                linetype = "dashed") +
    annotate("text", x = -1.3, y = 860, hjust = 0, vjust = 1, size = 5.2, lineheight = 1.1,
             colour = TINTA, label = sprintf("nota = %s + %s · θ\nr = %s · DP do resíduo = %s ponto",
                                             fmt(coef(fit)[1], 1), fmt(coef(fit)[2], 1),
                                             fmt(cor(info1$theta_completo, info1$nota), 7),
                                             fmt(sigma(fit), 2))) +
    sx() + tema + labs(x = "θ (EAP do teste completo, nossa implementação)", y = "NU_NOTA_MT (INEP)"),
  w = 6.8, h = 5.2)

# ---------------------------------------------------------------------------------------
# 2. A prova é difícil: informação do teste x distribuição de θ (painéis empilhados)
th <- ctx$theta[ctx$theta >= -3 & ctx$theta <= 4.5]
inf_teste <- data.table(theta = th, y = rowSums(info_3pl(th, banco$itens$a, banco$itens$b,
                                                          banco$itens$c)),
                        painel = "Informação de Fisher do teste (43 itens)")
dens <- density(L$A1$info$theta_completo, from = -3, to = 4.5, n = 300)
dens <- data.table(theta = dens$x, y = dens$y, painel = "Distribuição de θ dos examinados (A1)")
dd <- rbind(inf_teste, dens)[, painel := factor(painel, unique(painel))]
salvar("informacao_teste.png",
  ggplot(dd, aes(theta, y)) +
    geom_area(data = function(d) d[painel == levels(painel)[2]], fill = AZUL, alpha = 0.18) +
    geom_line(colour = AZUL, linewidth = 1) +
    geom_rug(data = data.table(theta = banco$itens$b, y = 0,
                               painel = factor(levels(dd$painel)[1], levels(dd$painel))),
             sides = "b", colour = TINTA2, length = unit(0.06, "npc")) +
    facet_wrap(~painel, ncol = 1, scales = "free_y") +
    sx() + sy() + tema + labs(x = "θ", y = NULL),
  w = 7.2, h = 5.6)

# ---------------------------------------------------------------------------------------
# 3. Evolução da posteriori de um examinado (A2) sob a entropia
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
seq_cores <- colorRampPalette(c("#bcd4f2", "#0d3f80"))(length(KS))
salvar("posteriori_evolucao.png",
  ggplot(post, aes(theta, dens, group = k, colour = factor(k))) +
    geom_line(linewidth = 1.1) +
    scale_colour_manual(values = seq_cores, labels = paste0("k = ", KS),
                        guide = guide_legend(nrow = 1, override.aes = list(linewidth = 2.5))) +
    sx() + sy(expand = expansion(mult = c(0, 0.05))) +
    tema + labs(x = "θ", y = "Densidade a posteriori"),
  w = 10.5, h = 4.7)

# ---------------------------------------------------------------------------------------
# 4. Fisher x entropia na escolha do 1º item (estado inicial, priori N(0,1)): os critérios
# andam juntos no geral, mas escolhem itens diferentes
e <- iniciar_estado(ctx)
disp <- 1:43
cmp <- data.table(item = disp, b = banco$itens$b, a = banco$itens$a,
                  fisher = valor_mfi_eap(e, disp, ctx),
                  ganho = entropia(e$w) - valor_entropia(e, disp, ctx))
i_f <- cmp[which.max(fisher), item]; i_e <- cmp[which.max(ganho), item]
cmp[, escolha := fifelse(item == i_f, "Fisher", fifelse(item == i_e, "Entropia", "Demais"))]
cmp[, rotulo := sprintf("%s\n(a = %s, b = %s)", fifelse(escolha == "Fisher", "Escolha do Fisher",
                                                         "Escolha da entropia"), fmt(a), fmt(b))]
salvar("criterios_estado.png",
  ggplot(cmp, aes(fisher, ganho)) +
    geom_point(data = function(d) d[escolha == "Demais"], colour = CINZA, size = 3) +
    geom_point(data = function(d) d[escolha != "Demais"], aes(colour = escolha), size = 5.5) +
    geom_text(data = function(d) d[escolha != "Demais"],
              aes(label = rotulo, colour = escolha, hjust = ifelse(escolha == "Entropia", -0.1, 1.08)),
              vjust = 0.5, size = 4.8, lineheight = 0.95, show.legend = FALSE) +
    scale_colour_manual(values = c(Fisher = VERDE, Entropia = AZUL), guide = "none") +
    sx(expand = expansion(mult = c(0.04, 0.04))) + sy() +
    tema + labs(x = "Informação de Fisher em θ̂ = 0 (média da priori)",
                y = "Redução esperada da entropia"),
  w = 7.6, h = 5.4)

# ---------------------------------------------------------------------------------------
# 5. PSD x k com a linha do alvo (post-hoc), três critérios em destaque e os demais em cinza
res <- rbindlist(lapply(c("A1", "A2"), function(a)
  L[[a]]$d[, .(psd = mean(psd)), by = .(criterio, k)][, amostra := AMOSTRAS[a]]))
res[, `:=`(nome = factor(NOMES[criterio], NOMES), amostra = factor(amostra, AMOSTRAS[c("A1", "A2")]))]
destaque <- c("entropia", "mfi_eap", "mfi_mle")
salvar("psd_por_k.png",
  ggplot(res[k <= 30], aes(k, psd, group = nome)) +
    geom_hline(yintercept = ALVO, linetype = "dashed", colour = TINTA2, linewidth = 0.5) +
    geom_line(data = function(d) d[!criterio %in% destaque], colour = CINZA, linewidth = 0.6) +
    geom_text(data = function(d) d[criterio == "aleatorio" & k == 30], aes(label = "Aleatório"),
              colour = TINTA2, vjust = -0.6, hjust = 1, size = 4.4) +
    geom_line(data = function(d) d[criterio %in% destaque], aes(colour = nome), linewidth = 1.1) +
    annotate("text", x = 0, y = ALVO, label = "alvo PSD = 0,3", vjust = 1.5, hjust = 0,
             colour = TINTA2, size = 4.4) +
    scale_colour_manual(values = CORES, breaks = unname(NOMES[destaque])) +
    sy() +
    facet_wrap(~amostra) + tema +
    labs(x = "Itens aplicados", y = "PSD média"),
  w = 11.5, h = 5)

# ---------------------------------------------------------------------------------------
# 6. Itens até PSD <= 0,3 (examinados que atingem o alvo com todos os critérios)
k_alvo <- function(d) {
  ka <- d[, .(k_alvo = if (any(psd <= ALVO)) min(k[psd <= ALVO]) else NA_integer_),
          by = .(criterio, id)]
  w <- dcast(ka, id ~ criterio, value.var = "k_alvo")
  w[complete.cases(w)]
}
KA <- lapply(L, function(x) k_alvo(x$d))

medias <- rbindlist(lapply(names(KA), function(a) {
  w <- KA[[a]]
  rbindlist(lapply(names(NOMES), function(cr) {
    v <- w[[cr]]; dif <- v - w$entropia
    data.table(amostra = AMOSTRAS[a], criterio = cr, media = mean(v),
               lo = mean(v) - 1.96 * sd(v) / sqrt(length(v)), hi = mean(v) + 1.96 * sd(v) / sqrt(length(v)),
               economia = mean(dif), eco_lo = mean(dif) - 1.96 * sd(dif) / sqrt(length(dif)),
               eco_hi = mean(dif) + 1.96 * sd(dif) / sqrt(length(dif)),
               menos = mean(dif > 0), igual = mean(dif == 0), mais = mean(dif < 0), n = length(v))
  }))
}))
medias[, `:=`(nome = factor(NOMES[criterio], rev(NOMES)), amostra = factor(amostra, AMOSTRAS))]
fwrite(medias, "results/apresentacao_itens_alvo.csv")

salvar("itens_ate_alvo.png",
  ggplot(medias[criterio != "aleatorio"], aes(media, nome, colour = nome)) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 1, orientation = "y") +
    geom_point(size = 4) +
    geom_text(aes(label = fmt(media, 1)), vjust = -0.9, size = 4.2, show.legend = FALSE) +
    scale_colour_manual(values = CORES, guide = "none") +
    sx() + facet_wrap(~amostra, nrow = 1) + tema +
    labs(x = "Itens até PSD ≤ 0,3 (média e IC 95%)", y = NULL),
  w = 13, h = 5.2)

# ---------------------------------------------------------------------------------------
# 7. Economia pareada contra o Fisher (EAP): quem usa menos itens, examinado a examinado
eco <- melt(medias[criterio %in% c("mfi_eap", "mfi_mle"),
                   .(amostra, nome, menos, igual, mais)],
            id.vars = c("amostra", "nome"), variable.name = "res", value.name = "p")
eco[, res := factor(res, c("mais", "igual", "menos"),
                    c("Fisher usa menos itens", "Empate", "Entropia usa menos itens"))]
eco[, nome := factor(paste("vs.", nome), c("vs. Fisher (MLE)", "vs. Fisher (EAP)"))]
salvar("economia_pareada.png",
  ggplot(eco, aes(p, nome, fill = res)) +
    geom_col(width = 0.62, colour = FUNDO, linewidth = 0.8) +
    geom_text(aes(label = ifelse(p > 0.045, sprintf("%.0f%%", 100 * p), "")),
              position = position_stack(vjust = 0.5), colour = "white", size = 4.6, fontface = "bold") +
    scale_fill_manual(values = c("Fisher usa menos itens" = VERDE, "Empate" = CINZA,
                                 "Entropia usa menos itens" = AZUL),
                      breaks = c("Entropia usa menos itens", "Empate", "Fisher usa menos itens")) +
    scale_x_continuous(labels = function(x) paste0(100 * x, "%"), breaks = c(0, 0.25, 0.5, 0.75, 1),
                       expand = expansion(mult = c(0, 0.03))) +
    facet_wrap(~amostra, ncol = 2) + tema +
    theme(panel.grid.major.y = element_blank(), panel.spacing.x = unit(2.5, "lines")) +
    labs(x = "Examinados (que atingem PSD ≤ 0,3)", y = NULL),
  w = 11.5, h = 5)

# ---------------------------------------------------------------------------------------
# 8. Economia por faixa de θ de referência (entropia x Fisher EAP), amostras A2 e S2
faixa <- rbindlist(lapply(c("A2", "S2"), function(a) {
  ref <- L[[a]]$d[criterio == "entropia" & k == 1, .(id, ref)]
  w <- KA[[a]][ref, on = "id", nomatch = 0]
  w[, faixa := cut(ref, c(-Inf, 1, 1.5, 2, 2.5, Inf),
                   c("< 1", "1 – 1,5", "1,5 – 2", "2 – 2,5", "≥ 2,5"), right = FALSE)]
  w[, .(economia = mean(mfi_eap - entropia),
        lo = mean(mfi_eap - entropia) - 1.96 * sd(mfi_eap - entropia) / sqrt(.N),
        hi = mean(mfi_eap - entropia) + 1.96 * sd(mfi_eap - entropia) / sqrt(.N), n = .N),
    by = faixa][, amostra := AMOSTRAS[a]]
}))
faixa <- faixa[n >= 50][order(amostra, faixa)]
faixa[, amostra := factor(amostra, AMOSTRAS[c("A2", "S2")])]
fwrite(faixa, "results/apresentacao_economia_faixa.csv")
salvar("economia_faixa.png",
  ggplot(faixa, aes(faixa, economia)) +
    geom_hline(yintercept = 0, colour = TINTA2, linewidth = 0.4) +
    geom_col(fill = AZUL, width = 0.6, alpha = 0.9) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, colour = TINTA) +
    geom_text(aes(y = pmax(hi, 0), label = fmt(economia, 1)), vjust = -0.6, size = 4.6) +
    sy(expand = expansion(mult = c(0.05, 0.15))) +
    facet_wrap(~amostra) + tema +
    labs(x = "Faixa de θ de referência", y = "Itens economizados\n(Fisher EAP − entropia)"),
  w = 11.5, h = 4.8)

# ---------------------------------------------------------------------------------------
# 9. Precisão no ponto de parada (mesmos examinados): RMSE e PSD finais
prec <- rbindlist(lapply(names(KA), function(a) {
  w <- KA[[a]]; d <- L[[a]]$d[id %in% w$id]
  p <- d[, .SD[psd <= ALVO][1], by = .(criterio, id)]
  p[, .(itens = mean(k), psd = mean(psd), rmse = sqrt(mean((eap - ref)^2))), by = criterio][
    , amostra := a]
}))
fwrite(prec, "results/apresentacao_precisao_parada.csv")

options(width = 160)
cat("Examinado ilustrativo (A2):", alvo_id, " theta completo:",
    round(L$A2$d[criterio == "entropia" & id == alvo_id & k == 43, eap], 2), "\n")
print(medias[criterio %in% c("mfi_eap", "mfi_mle", "mepv", "kl"),
             .(amostra, criterio, media = round(media, 2), economia = round(economia, 2),
               eco_lo = round(eco_lo, 2), eco_hi = round(eco_hi, 2), menos = round(menos, 3),
               mais = round(mais, 3), n)])
print(medias[criterio == "entropia", .(amostra, media = round(media, 2), n)])
print(faixa)
print(prec[criterio %in% c("entropia", "mfi_eap", "mfi_mle")][order(amostra, criterio)])
