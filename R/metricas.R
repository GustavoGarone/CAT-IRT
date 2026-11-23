# Métricas das trajetórias do CAT. `traj` vem de rodar_todos() (critério, id, k, item, x,
# eap, psd, H) e `info` de examinados_*.parquet (id, theta de referência, ...).
library(data.table)

# Junta a referência (theta do teste completo ou theta verdadeiro) às trajetórias
com_referencia <- function(traj, info, ref) {
  traj <- as.data.table(traj)
  traj[as.data.table(info)[, .(id, ref = get(ref))], on = "id"]
}

# Médias por critério e k, com IC 95% por bootstrap entre examinados para a PSD média e
# para a variância posterior média (os mesmos reamostras servem às duas)
resumo_por_k <- function(d, B = 500, seed = 1) {
  r <- d[, .(psd = mean(psd), var = mean(psd^2), H = mean(H),
             vies = mean(eap - ref), rmse = sqrt(mean((eap - ref)^2)),
             pearson = cor(eap, ref), spearman = cor(eap, ref, method = "spearman"),
             n = .N), by = .(criterio, k)]
  ic <- d[, {
    M <- as.matrix(dcast(.SD, id ~ k, value.var = "psd")[, -1])   # examinados x k
    set.seed(seed)
    idx <- replicate(B, sample.int(nrow(M), replace = TRUE), simplify = FALSE)
    bp <- sapply(idx, function(i) colMeans(M[i, , drop = FALSE]))
    bv <- sapply(idx, function(i) colMeans(M[i, , drop = FALSE]^2))
    .(k = as.integer(colnames(M)),
      psd_lo = apply(bp, 1, quantile, 0.025), psd_hi = apply(bp, 1, quantile, 0.975),
      var_lo = apply(bv, 1, quantile, 0.025), var_hi = apply(bv, 1, quantile, 0.975))
  }, by = criterio]
  r[ic, on = .(criterio, k)]
}

# Diferença pareada da PSD (ou da variância posterior, com var = TRUE) de cada critério em
# relação ao `base`, nos mesmos examinados. Positivo = o critério é pior que o base.
diferenca_pareada <- function(d, base = "entropia", var = FALSE) {
  d <- d[, .(criterio, id, k, v = if (var) psd^2 else psd)]
  b <- d[criterio == base, .(id, k, v_base = v)]
  m <- d[criterio != base][b, on = .(id, k)]
  # Acumulado por examinado: soma das diferenças dos itens 1..k
  setorder(m, criterio, id, k)
  m[, acum := cumsum(v - v_base), by = .(criterio, id)]
  m[, .(dif = mean(v - v_base), ep = sd(v - v_base) / sqrt(.N),
        dif_acum = mean(acum), ep_acum = sd(acum) / sqrt(.N),
        prop_pior = mean(v > v_base + 1e-12)), by = .(criterio, k)][
    , `:=`(lo = dif - 1.96 * ep, hi = dif + 1.96 * ep,
           lo_acum = dif_acum - 1.96 * ep_acum, hi_acum = dif_acum + 1.96 * ep_acum)][]
}

# Primeiro k em que PSD <= alvo (NA se nunca atinge)
itens_ate_alvo <- function(d, alvo) {
  por_id <- d[, .(k_alvo = if (any(psd <= alvo)) min(k[psd <= alvo]) else NA_integer_),
              by = .(criterio, id)]
  por_id[, .(alvo = alvo, prop_atinge = mean(!is.na(k_alvo)),
             media = mean(k_alvo, na.rm = TRUE), mediana = as.numeric(median(k_alvo, na.rm = TRUE))),
         by = criterio]
}

# Taxa de exposição de cada item num teste de comprimento L, e o chi^2 de exposição
# (Chang & Ying, 1999): sum_j (r_j - L/J)^2 / (L/J)
exposicao <- function(d, L, J = 43) {
  n <- uniqueN(d$id)
  ex <- d[k <= L, .(taxa = .N / n), by = .(criterio, item)]
  ex <- CJ(criterio = unique(d$criterio), item = seq_len(J))[ex, taxa := i.taxa, on = .(criterio, item)]
  ex[is.na(taxa), taxa := 0]
  resumo <- ex[, .(L = L, chi2 = sum((taxa - L / J)^2 / (L / J)), max_taxa = max(taxa),
                   nunca_usados = sum(taxa == 0)), by = criterio]
  list(itens = ex, resumo = resumo)
}

FAIXAS <- c(-Inf, 0, 1, 2, Inf)
ROTULOS_FAIXA <- c("θ < 0", "0 ≤ θ < 1", "1 ≤ θ < 2", "θ ≥ 2")

por_faixa <- function(d) {
  d <- copy(d)[, faixa := cut(ref, FAIXAS, ROTULOS_FAIXA, right = FALSE)]
  d[, .(psd = mean(psd), rmse = sqrt(mean((eap - ref)^2)), vies = mean(eap - ref), n = .N),
    by = .(criterio, faixa, k)]
}

# Regras de parada avaliadas a posteriori sobre as trajetórias completas (43 itens).
#   "delta": para no primeiro k >= k_min com |PSD(k-1) - PSD(k)| < valor
#   "alvo":  para no primeiro k >= k_min com PSD(k) <= valor
# Se a regra nunca dispara, o teste vai até o fim (k máximo). `psd0` é a PSD da priori.
parada <- function(d, regra, valor, k_min = 5, psd0 = 1) {
  setorder(d, criterio, id, k)
  d[, {
    disp <- if (regra == "delta") abs(shift(psd, fill = psd0) - psd) < valor else psd <= valor
    i <- which(disp & k >= k_min)
    i <- if (length(i)) i[1] else .N
    .(k_parada = k[i], psd = psd[i], eap = eap[i], ref = ref[1], no_maximo = i == .N)
  }, by = .(criterio, id)]
}

resumo_parada <- function(p) {
  p[, .(itens_media = mean(k_parada), itens_mediana = as.numeric(median(k_parada)),
        psd_final = mean(psd), rmse = sqrt(mean((eap - ref)^2)), vies = mean(eap - ref),
        prop_no_maximo = mean(no_maximo)), by = criterio]
}
