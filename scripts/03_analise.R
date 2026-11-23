# Figuras e tabelas a partir de results/*.parquet (gerados por scripts/02_simular.R)
source("R/metricas.R")
library(ggplot2)
dir.create("figures", showWarnings = FALSE)

AMOSTRAS <- c(A1 = "A1: post-hoc, aleatória", A2 = "A2: post-hoc, quartil superior",
              S1 = "S1: 3PL, θ empírico", S2 = "S2: 3PL, θ em grade")
NOMES <- c(entropia = "Entropia esperada", mepv = "MEPV", mfi_eap = "Fisher (EAP)",
           mfi_mle = "Fisher (MLE)", lwi = "LWI", kl = "KL global", aleatorio = "Aleatório")
# Paleta categórica de referência, em ordem fixa; o controle aleatório fica em cinza
CORES <- setNames(c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#8c8b85"),
                  NOMES)

ler <- function(a) {
  traj <- arrow::read_parquet(sprintf("results/trajetorias_%s.parquet", a))
  info <- arrow::read_parquet(sprintf("results/examinados_%s.parquet", a))
  ref <- if (startsWith(a, "S")) "theta_verdadeiro" else "theta_completo"
  com_referencia(traj, info, ref)[, amostra := AMOSTRAS[a]]
}
dados <- lapply(names(AMOSTRAS), ler)
names(dados) <- names(AMOSTRAS)

rotular <- function(d) d[, `:=`(criterio = factor(NOMES[criterio], NOMES),
                                amostra = factor(amostra, AMOSTRAS))][]

resumo <- rotular(rbindlist(lapply(dados, function(d) resumo_por_k(d)[, amostra := d$amostra[1]])))
difs <- rotular(rbindlist(lapply(dados, function(d) diferenca_pareada(d)[, amostra := d$amostra[1]])))
faixas <- rotular(rbindlist(lapply(dados[c("A1", "S1")], function(d) por_faixa(d)[, amostra := d$amostra[1]])))

tema <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.3),
        legend.position = "bottom", legend.title = element_blank(),
        strip.text = element_text(face = "bold", hjust = 0))
escala <- list(scale_colour_manual(values = CORES), scale_fill_manual(values = CORES))
salvar <- function(nome, g, w = 9, h = 6.5) ggsave(file.path("figures", nome), g, width = w, height = h, dpi = 150, bg = "white")

# 1. Resultado principal: PSD média x número de itens
salvar("psd_por_k.png",
  ggplot(resumo, aes(k, psd, colour = criterio, fill = criterio)) +
    geom_ribbon(aes(ymin = psd_lo, ymax = psd_hi), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 0.7) +
    geom_line(data = function(d) d[criterio == NOMES[["entropia"]]], linewidth = 0.9) +  # entropia por cima
    facet_wrap(~amostra) + escala + tema +
    labs(x = "Itens aplicados", y = "Erro padrão posterior médio (PSD)",
         title = "PSD média por número de itens aplicados"))

# 1b. Variância posterior média x número de itens. A linha tracejada é o teste completo
# (43 itens), onde todos os critérios coincidem.
completo <- resumo[k == max(k), .(var = mean(var)), by = amostra]
salvar("variancia_por_k.png",
  ggplot(resumo, aes(k, var, colour = criterio, fill = criterio)) +
    geom_hline(data = completo, aes(yintercept = var), linetype = "dashed",
               linewidth = 0.4, colour = "#52514e") +
    geom_ribbon(aes(ymin = var_lo, ymax = var_hi), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 0.7) +
    geom_line(data = function(d) d[criterio == NOMES[["entropia"]]], linewidth = 0.9) +
    facet_wrap(~amostra) + escala + tema +
    labs(x = "Itens aplicados", y = "Variância posterior média",
         title = "Variância posterior média por número de itens aplicados",
         subtitle = "Faixa: IC 95% por bootstrap. Tracejado: teste completo (43 itens)."))

# 1c. Um painel por método, com os demais métodos em cinza ao fundo; uma figura por amostra
for (a in names(AMOSTRAS)) {
  r <- resumo[amostra == AMOSTRAS[a]]
  fundo <- r[, .(k, var, outro = criterio)]
  salvar(sprintf("variancia_por_metodo_%s.png", a),
    ggplot(r, aes(k, var)) +
      geom_line(data = fundo, aes(k, var, group = outro), inherit.aes = FALSE,
                colour = "#c3c2b7", linewidth = 0.4) +
      geom_hline(yintercept = completo[amostra == AMOSTRAS[a], var], linetype = "dashed",
                 linewidth = 0.4, colour = "#52514e") +
      geom_ribbon(aes(ymin = var_lo, ymax = var_hi, fill = criterio), alpha = 0.2) +
      geom_line(aes(colour = criterio), linewidth = 0.9) +
      facet_wrap(~criterio, ncol = 4) + escala + tema +
      theme(legend.position = "none") +
      labs(x = "Itens aplicados", y = "Variância posterior média",
           title = sprintf("Variância posterior média por número de itens: %s", AMOSTRAS[[a]]),
           subtitle = "Cinza: os outros métodos. Tracejado: teste completo (43 itens)."),
    w = 11, h = 6)
}

# 1d. Só entropia contra os dois Fisher clássicos (mesmas cores das outras figuras)
tres <- NOMES[c("entropia", "mfi_eap", "mfi_mle")]
salvar("variancia_entropia_vs_fisher.png",
  ggplot(resumo[criterio %in% tres], aes(k, var, colour = criterio, fill = criterio)) +
    geom_hline(data = completo, aes(yintercept = var), linetype = "dashed",
               linewidth = 0.4, colour = "#52514e") +
    geom_ribbon(aes(ymin = var_lo, ymax = var_hi), alpha = 0.2, colour = NA) +
    geom_line(linewidth = 0.8) +
    facet_wrap(~amostra) + escala + tema +
    labs(x = "Itens aplicados", y = "Variância posterior média",
         title = "Entropia esperada vs. informação de Fisher (θ̂ = EAP e θ̂ = MLE)",
         subtitle = "Faixa: IC 95% por bootstrap. Tracejado: teste completo (43 itens)."))

# 1e. Diferença pareada da variância: Fisher (EAP e MLE) menos entropia, nos mesmos examinados
difs_var <- rotular(rbindlist(lapply(dados, function(d)
  diferenca_pareada(d, var = TRUE)[, amostra := d$amostra[1]])))
# Em cima, a diferença em cada k; embaixo, o acumulado até k, cada linha com a própria escala
PAINEIS <- c("Diferença no item k", "Acumulado até o item k")
dv <- difs_var[criterio %in% tres & k <= 25]
dv_longo <- rbind(
  dv[, .(amostra, criterio, k, painel = PAINEIS[1], y = dif, lo, hi)],
  dv[, .(amostra, criterio, k, painel = PAINEIS[2], y = dif_acum, lo = lo_acum, hi = hi_acum)]
)[, painel := factor(painel, PAINEIS)]
salvar("dif_variancia_fisher_entropia.png",
  ggplot(dv_longo, aes(k, y, colour = criterio, fill = criterio)) +
    geom_hline(yintercept = 0, linewidth = 0.4, colour = "#52514e") +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) +
    geom_line(linewidth = 0.8) + geom_point(size = 1.1) +
    facet_grid(painel ~ amostra, scales = "free_y", switch = "y") + escala + tema +
    theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, hjust = 0.5)) +
    labs(x = "Itens aplicados", y = NULL,
         title = "Diferença pareada da variância posterior: Fisher menos entropia",
         subtitle = "Acima de 0: a entropia tem variância menor. Faixa: IC 95%. Mesmos examinados nos dois critérios."),
  w = 13, h = 7)

# 1f. Regras de parada: queda pequena da PSD entre passos (|delta PSD| < eps) e PSD-alvo.
# Fronteira de eficiência: itens médios x precisão final, um ponto por valor da regra.
EPS <- c(0.002, 0.005, 0.01, 0.02, 0.03)
ALVOS <- c(0.3, 0.4, 0.5)
paradas <- rotular(rbindlist(lapply(names(dados), function(a) rbind(
  rbindlist(lapply(EPS, function(e)
    resumo_parada(parada(dados[[a]], "delta", e))[, `:=`(regra = "|Δ PSD| < ε", valor = e)])),
  rbindlist(lapply(ALVOS, function(e)
    resumo_parada(parada(dados[[a]], "alvo", e))[, `:=`(regra = "PSD ≤ alvo", valor = e)]))
)[, amostra := AMOSTRAS[a]])))
fwrite(paradas, "results/tabela_regras_parada.csv")

front <- melt(paradas[criterio %in% tres & regra == "|Δ PSD| < ε"],
              measure.vars = c("rmse", "psd_final"), variable.name = "metrica", value.name = "y")
front[, metrica := factor(metrica, c("rmse", "psd_final"),
                          c("RMSE em relação à referência", "PSD média na parada"))]
salvar("parada_delta_psd.png",
  ggplot(front, aes(itens_media, y, colour = criterio)) +
    geom_path(linewidth = 0.7) + geom_point(size = 1.8) +
    geom_text(data = function(d) d[criterio == NOMES[["entropia"]]],
              aes(label = paste0("ε=", valor)), size = 2.6, vjust = -0.9, colour = "#52514e") +
    facet_grid(metrica ~ amostra, scales = "free", switch = "y") + escala + tema +
    theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, hjust = 0.5)) +
    labs(x = "Itens aplicados em média até a parada", y = NULL,
         title = "Regra de parada por queda pequena da PSD: |PSD(k−1) − PSD(k)| < ε, mínimo de 5 itens",
         subtitle = "Cada ponto é um ε; mais à esquerda e mais abaixo é melhor (menos itens e mais precisão)."),
  w = 13, h = 7)

# 2. Diferença pareada para a entropia (mesmos examinados), primeiros 25 itens
salvar("dif_entropia.png",
  ggplot(difs[k <= 25], aes(k, dif, colour = criterio, fill = criterio)) +
    geom_hline(yintercept = 0, linewidth = 0.4, colour = "#52514e") +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 0.7) +
    facet_wrap(~amostra, scales = "free_y") + escala + tema +
    labs(x = "Itens aplicados", y = "PSD do critério − PSD da entropia",
         title = "Diferença pareada para a entropia esperada (acima de 0: entropia melhor)"))

# 3. RMSE em relação à referência (θ completo no post-hoc, θ verdadeiro no 3PL)
salvar("rmse_por_k.png",
  ggplot(resumo, aes(k, rmse, colour = criterio)) +
    geom_line(linewidth = 0.7) +
    facet_wrap(~amostra) + escala + tema +
    labs(x = "Itens aplicados", y = "RMSE", title = "RMSE em relação ao θ de referência"))

# 4. PSD por faixa de θ de referência
salvar("psd_por_faixa.png",
  ggplot(faixas[k <= 25], aes(k, psd, colour = criterio)) +
    geom_line(linewidth = 0.6) +
    geom_line(data = function(d) d[criterio == NOMES[["entropia"]]], linewidth = 0.8) +
    facet_grid(amostra ~ faixa) + escala + tema +
    labs(x = "Itens aplicados", y = "PSD média", title = "PSD por faixa de θ de referência"),
  w = 11)

# Tabelas
K <- c(5, 10, 15, 20, 25)
tab <- resumo[k %in% K, .(amostra, criterio, k, psd = round(psd, 4), var = round(var, 4),
                          rmse = round(rmse, 4), vies = round(vies, 4),
                          pearson = round(pearson, 4), spearman = round(spearman, 4))]
fwrite(tab, "results/tabela_por_k.csv")
fwrite(difs[k %in% K, .(amostra, criterio, k, dif = round(dif, 5), lo = round(lo, 5),
                         hi = round(hi, 5), prop_pior = round(prop_pior, 3))],
       "results/tabela_dif_entropia.csv")

alvo <- rotular(rbindlist(lapply(dados, function(d)
  rbind(itens_ate_alvo(d, 0.3), itens_ate_alvo(d, 0.4))[, amostra := d$amostra[1]])))
fwrite(alvo, "results/tabela_itens_ate_alvo.csv")

expo <- rotular(rbindlist(lapply(dados[c("A1", "S1")], function(d)
  rbindlist(lapply(c(10, 20, 25), function(L) exposicao(d, L)$resumo))[, amostra := d$amostra[1]])))
fwrite(expo, "results/tabela_exposicao.csv")

options(width = 160)
cat("\n== PSD, RMSE e correlações em k = 10 e 20 ==\n")
print(tab[k %in% c(10, 20)][order(amostra, k, psd)])
cat("\n== Diferença pareada para a entropia (PSD) em k = 5, 10, 20 ==\n")
print(difs[k %in% c(5, 10, 20), .(amostra, criterio, k, dif = signif(dif, 3), lo = signif(lo, 3),
                                 hi = signif(hi, 3), prop_pior)][order(amostra, k, dif)])
cat("\n== Itens até PSD-alvo ==\n"); print(alvo[order(amostra, alvo, media)])
cat("\n== Exposição ==\n"); print(expo[order(amostra, L, chi2)])
