# Estilo das figuras da apresentação, comum a scripts/04 e scripts/05. Alinhado a
# apresentacao/estilo.css: fundo branco, tinta ardósia, Fira Sans, entropia em azul,
# Fisher (EAP) em laranja, Fisher (MLE) em verde-água e os demais em cinza.
library(ggplot2)

SAIDA <- "apresentacao/figuras"
dir.create(SAIDA, recursive = TRUE, showWarnings = FALSE)
ALVO <- 0.3

# Fira Sans (a mesma fonte dos slides), registrada a partir do pacote fira do Nix
FIRA <- Sys.getenv("FIRA_DIR")
stopifnot("FIRA_DIR não definido: rode dentro de `nix develop`" = nzchar(FIRA))
if (!"Fira Sans" %in% systemfonts::system_fonts()$family) systemfonts::register_font("Fira Sans",
  plain = file.path(FIRA, "FiraSans-Regular.ttf"), bold = file.path(FIRA, "FiraSans-SemiBold.ttf"),
  italic = file.path(FIRA, "FiraSans-Italic.ttf"), bolditalic = file.path(FIRA, "FiraSans-SemiBoldItalic.ttf"))
FONTE <- "Fira Sans"

FUNDO <- "#ffffff"; TINTA <- "#1a2230"; TINTA2 <- "#545b66"; GRADE <- "#e6e9ed"
AZUL <- "#2a78d6"; LARANJA <- "#eb6834"; VERDE <- "#1baf7a"; CINZA <- "#b4b9c1"

# NOMES vem de R/metricas.R. DESTAQUE: critérios coloridos nas figuras (os demais em cinza)
DESTAQUE <- c("entropia", "mfi_eap", "mfi_mle")
CORES <- c("Entropia esperada" = AZUL, "Fisher (EAP)" = LARANJA, "Fisher (MLE)" = VERDE,
           "MEPV" = CINZA, "KL global" = CINZA, "LWI" = CINZA, "Aleatório" = CINZA)
AMOSTRAS <- c(A1 = "A1: aleatória", A2 = "A2: quartil superior",
              S1 = "S1: 3PL, θ empírico", S2 = "S2: 3PL, θ em grade")

tema <- theme_minimal(base_size = 20, base_family = FONTE) +
  theme(plot.background = element_rect(fill = FUNDO, colour = NA),
        panel.background = element_rect(fill = FUNDO, colour = NA),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = GRADE, linewidth = 0.4),
        text = element_text(colour = TINTA), axis.text = element_text(colour = TINTA2),
        axis.title = element_text(colour = TINTA2, size = rel(0.9)),
        strip.text = element_text(face = "bold", hjust = 0, colour = TINTA, size = rel(0.95)),
        legend.position = "top", legend.title = element_blank(),
        legend.justification = "left", legend.text = element_text(colour = TINTA),
        panel.spacing = unit(1.6, "lines"), plot.margin = margin(10, 18, 10, 10))
# Números com vírgula decimal e sinal de menos tipográfico (−)
menos <- function(s) sub("^-", "−", s)
virg <- function(x) ifelse(is.na(x), NA, menos(format(x, decimal.mark = ",", trim = TRUE, drop0trailing = TRUE)))
fmt <- function(x, d = 2) menos(formatC(x, format = "f", digits = d, decimal.mark = ","))
sx <- function(...) scale_x_continuous(labels = virg, ...)
sy <- function(...) scale_y_continuous(labels = virg, ...)
salvar <- function(nome, g, w = 11, h = 5.6) {
  ggsave(file.path(SAIDA, nome), g, width = w, height = h, dpi = 200, bg = FUNDO,
         device = ragg::agg_png)
}