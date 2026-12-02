# Figuras e números da seção "Outros cadernos" da apresentação: as quatro áreas do ENEM 2023
# (MT, CN, CH e LC-inglês) com a mesma simulação (scripts/02_simular.R <área>) e a mesma
# regra de parada PSD <= 0,3 do scripts/04_figuras_apresentacao.R.
source("R/tri.R"); source("R/dados.R"); source("R/metricas.R"); source("R/estilo.R")

NOME_AREA <- vapply(AREAS, `[[`, "", "nome")
CONTRA <- c("mfi_eap", "mfi_mle", "mepv", "kl", "lwi", "aleatorio")

bancos <- list(); infos <- list(); psd_k <- list(); eco <- list()
for (area in names(NOME_AREA)) {
  banco <- carregar_itens(area = area)
  it <- banco$itens
  ctx <- criar_ctx(it)
  J <- nrow(it)
  inf_teste <- rowSums(ctx$I)

  prova <- arrow::read_parquet(AREAS[[area]]$respostas, col_select = paste0("CO_PROVA_", area))[[1]]
  n_part <- sum(prova %in% AREAS[[area]]$cadernos)

  for (a in names(AMOSTRAS)) {
    x <- ler_resultado(a, area)
    if (a == "A1") {
      i1 <- x$info[nota > 0]
      fit <- lm(nota ~ theta_completo, data = i1)
      bancos[[area]] <- data.table(
        area = area, itens = J, participantes = n_part, b_mediano = median(it$b),
        theta_info_max = ctx$theta[which.max(inf_teste)],
        theta_mediano = median(x$info$theta_completo),
        alfa = coef(fit)[[1]], beta = coef(fit)[[2]],
        r = cor(i1$theta_completo, i1$nota),
        prop_alvo_completo = mean(x$info$psd_completo <= ALVO),
        psd_completo_media = mean(x$info$psd_completo))
      th <- ctx$theta[ctx$theta >= -3 & ctx$theta <= 4.5]
      dens <- density(x$info$theta_completo, from = -3, to = 4.5, n = 300)
      infos[[area]] <- rbind(
        data.table(area = area, theta = th, y = inf_teste[match(th, ctx$theta)],
                   painel = "Informação"),
        data.table(area = area, theta = dens$x, y = dens$y, painel = "Participantes"))
      # Proporção acumulada de quem já atingiu PSD <= ALVO até o k-ésimo item. A distância
      # horizontal entre as curvas é a economia. O valor no último item, com a entropia, é o
      # "atinge o alvo" citado em toda a apresentação.
      psd_k[[area]] <- prop_atingiu(x$d, ALVO, J)[, area := area]
      bancos[[area]][, prop_alvo := psd_k[[area]][criterio == "entropia" & k == J, prop]]
    }
    w <- k_alvo_pareado(x$d, ALVO)
    eco[[paste(area, a)]] <- economia_alvo(w, CONTRA)[, `:=`(area = area, amostra = a)]
    rm(x); gc()
  }
}
bancos <- rbindlist(bancos); infos <- rbindlist(infos)
psd_k <- rbindlist(psd_k); eco <- rbindlist(eco)
setcolorder(eco, c("area", "amostra"))
fwrite(bancos, "results/apresentacao_areas_bancos.csv")
fwrite(eco, "results/apresentacao_areas_economia.csv")

fator_area <- function(d) d[, area := factor(NOME_AREA[area], NOME_AREA)][]

# ---------------------------------------------------------------------------------------
# 1. Informação do teste e distribuição de θ, uma coluna por área
fator_area(infos)[, painel := factor(painel, unique(painel))]
salvar("areas_informacao.png",
  ggplot(infos, aes(theta, y)) +
    geom_area(data = function(d) d[painel == levels(painel)[2]], fill = AZUL, alpha = 0.15) +
    geom_line(colour = AZUL, linewidth = 1) +
    geom_vline(xintercept = 0, colour = TINTA2, linewidth = 0.4) +
    facet_grid(painel ~ area, scales = "free_y", switch = "y") +
    sx(breaks = c(-2, 0, 2, 4)) + tema +
    theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank(),
          strip.placement = "outside", strip.text.y.left = element_text(angle = 90, hjust = 0.5, size = rel(0.8)),
          panel.spacing.x = unit(1.2, "lines")) +
    labs(x = "θ", y = NULL),
  w = 13, h = 5.6)

# ---------------------------------------------------------------------------------------
# 2. Proporção que já atingiu PSD <= 0,3 x k na amostra aleatória (A1), uma coluna por área
fator_area(psd_k)[, nome := factor(NOMES[criterio], NOMES)]
teto <- psd_k[criterio == "entropia", .SD[k == max(k)], by = area]
salvar("areas_psd_por_k.png",
  ggplot(psd_k, aes(k, prop, group = nome)) +
    geom_line(data = function(d) d[!criterio %in% DESTAQUE], colour = CINZA, linewidth = 0.6) +
    geom_line(data = function(d) d[criterio %in% DESTAQUE], aes(colour = nome), linewidth = 1.1) +
    geom_text(data = teto, aes(x = k, y = prop, label = paste0(fmt(100 * prop, 0), "%"), vjust = ifelse(prop > 0.9, 1.6, -0.6), group = NULL),
              hjust = 1, family = FONTE, colour = TINTA2, size = 5) +
    scale_colour_manual(values = CORES, breaks = unname(NOMES[DESTAQUE])) +
    scale_y_continuous(labels = function(v) paste0(100 * v, "%"), limits = c(0, 1),
                       breaks = c(0, 0.25, 0.5, 0.75, 1)) +
    sx(breaks = c(0, 15, 30, 45)) + facet_wrap(~area, nrow = 1) + tema +
    theme(panel.spacing.x = unit(1.2, "lines")) +
    labs(x = "Itens aplicados", y = "Já atingiram PSD ≤ 0,3",
         caption = "Amostra aleatória (A1). Rótulo: total que atinge o alvo com a entropia. Cinza: MEPV, KL global, LWI e aleatório.") +
    theme(plot.caption = element_text(colour = TINTA2, hjust = 0, size = rel(0.75))),
  w = 13, h = 5)

# ---------------------------------------------------------------------------------------
# 3. Itens economizados pela entropia até PSD <= 0,3, contra cada Fisher (linhas), por área
# (colunas) e cenário. Só quem atinge o alvo em todos os critérios entra na comparação.
ef <- fator_area(copy(eco[criterio %in% c("mfi_eap", "mfi_mle")]))
rotulo_vs <- function(cr) paste0("Entropia vs\n", NOMES[cr])
ef[, `:=`(nome = factor(rotulo_vs(criterio), rotulo_vs(c("mfi_eap", "mfi_mle"))),
          amostra = factor(amostra, rev(names(AMOSTRAS))))]
CORES_VS <- setNames(CORES[NOMES[c("mfi_eap", "mfi_mle")]], levels(ef$nome))
salvar("areas_itens_ate_alvo.png",
  ggplot(ef, aes(economia, amostra, colour = nome)) +
    geom_vline(xintercept = 0, colour = TINTA, linewidth = 0.5) +
    geom_errorbar(aes(xmin = eco_lo, xmax = eco_hi), width = 0, linewidth = 1, orientation = "y") +
    geom_point(size = 3.6) +
    scale_colour_manual(values = CORES_VS, guide = "none") +
    sx(breaks = c(0, 1, 2), limits = c(-0.3, 2)) +
    facet_grid(nome ~ area, switch = "y") + tema +
    theme(panel.grid.major.y = element_blank(), panel.spacing.x = unit(1.4, "lines"),
          panel.spacing.y = unit(1, "lines"), strip.placement = "outside",
          strip.text.y.left = element_text(angle = 0, hjust = 1, vjust = 0.5, size = rel(0.8)),
          strip.text.x = element_text(face = "bold", hjust = 0, colour = TINTA, size = rel(0.85)),
          plot.caption = element_text(colour = TINTA2, hjust = 0, size = rel(0.75))) +
    labs(x = "Itens economizados pela entropia até PSD ≤ 0,3 (média pareada e IC de 95%)", y = NULL,
         caption = "À direita do zero, a entropia usa menos itens. Só os participantes que atingem PSD ≤ 0,3 com todos os critérios."),
  w = 14, h = 6)

options(width = 180)
print(bancos[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 4) else v)])
print(eco[criterio %in% CONTRA, .(area, amostra, criterio, media = round(media, 2),
                                  economia = round(economia, 2), eco_lo = round(eco_lo, 2),
                                  eco_hi = round(eco_hi, 2), menos = round(menos, 3),
                                  mais = round(mais, 3), n)])
