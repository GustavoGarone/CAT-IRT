# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Objetivo do projeto

Reproduzir o estudo de `docs/artigo_cat.pdf` (Tabak et al., 2023, *Teste Adaptativo
Multiestágio para o ENEM*, RBIE 31) com os dados do **ENEM 2023 – Matemática**, trocando o
critério baseado na **informação de Fisher** por um critério baseado na **entropia da
posteriori de θ**, e comparar o desempenho dos dois.

**Pergunta principal:** usar a entropia faz a variância (posteriori) de θ cair mais rápido,
em função do número de itens aplicados, do que usar a informação de Fisher?

Consequência prática: o resultado central é uma curva *variância posterior (ou erro padrão
EAP) × número de itens aplicados*, para cada critério, sobre os mesmos examinados e o mesmo
banco de itens. Métricas secundárias, como no artigo: RMSE, correlações de Pearson/Spearman
entre o θ do teste adaptativo e o θ do teste completo, e média do erro padrão.

## O que o artigo faz (resumo para implementar)

- TRI 3PL: `P(X=1|θ) = c + (1−c) / (1 + exp(−a(θ−b)))`. Estimação de θ por **EAP** com priori
  N(0,1), escala (0,1). No artigo, mirt/mirtCAT em R.
- O artigo **não** é um CAT item a item, é um **TAM (multiestágio)** com 3 estágios e
  1/2/3 módulos (10, 10 e 5 itens, 25 no total). Os módulos são montados por **máxima
  informação de Fisher** nos percentis 25/33/50/67/75 dos θ que maximizam a informação de
  cada item. O limite de itens em comum é 5 no estágio 2 e 2 no estágio 3. O roteamento usa
  cortes de θ escolhidos por busca exaustiva (passo 0,1) que minimiza o EQM contra o EAP do
  teste completo.
- A simulação é *post-hoc*: os examinados "respondem" ao teste adaptativo com suas respostas
  reais da prova linear. A amostra de calibração tem 50 mil examinados, a de
  roteamento/comparação 10 mil, e há outra de 5 mil com o quartil superior de θ.
- No ENEM 2023 **não é preciso calibrar**: o INEP publica `NU_PARAM_A/B/C` em
  `ITENS_PROVA_2023.csv`, e eles já estão em `data/mat_2023.parquet`.
- **Decisão do usuário:** o TAM em blocos do artigo é só a referência geral e **não será
  implementado**. O projeto é um **CAT clássico item a item**, comparando critérios de
  seleção do próximo item: máxima informação de Fisher, um critério baseado na
  verossimilhança e a **entropia a posteriori esperada**, que é o critério de interesse e usa
  toda a posteriori em vez da informação local em θ̂.

## Dados e pipeline

Os microdados brutos (`MICRODADOS_ENEM_2023.csv`, `ITENS_PROVA_2023.csv`) **não estão no
repo**. Eles vêm do zip do INEP indicado no README, e os scripts fazem
`setwd("~/R/microdados_enem_2023/DADOS")`. Os scripts R só geram os parquets:

- `tratamento.R` → `enem_mt_2023.parquet`: `NU_NOTA_MT`, `CO_PROVA_MT` e `Q01..Q45`
  binárias (1 = acerto), obtidas comparando caractere a caractere `TX_RESPOSTAS_MT` com
  `TX_GABARITO_MT`. Respostas em branco ou anuladas (`.`/`*`) viram 0.
- `parametros_mat.R` → `mat_2023.parquet`: um item por linha, com `CO_PROVA`, `CO_POSICAO`
  (136–180), `TX_GABARITO`, `IN_ITEM_ABAN`, `IN_ITEM_ADAPTADO` e `NU_PARAM_A/B/C`, ordenado por
  `(CO_PROVA, CO_POSICAO)`.
- `EDA/tratamento_EDA.R` → `EDA/dados_eda.parquet`, com covariáveis (faixa etária, sexo,
  cor/raça, escola, UF). Não há chave para ligar esse arquivo ao `enem_mt_2023.parquet`, que
  não guarda `NU_INSCRICAO`.

Os parquets usados na análise ficam em `data/`. Os scripts gravam no diretório de trabalho,
então mova o arquivo para `data/` depois de regenerar.

### Armadilhas conhecidas nos dados

- **`data/enem_mt_2023.parquet` está desatualizado** em relação a `tratamento.R`: ainda
  contém as provas 1215–1219 e 1291–1294, porque o filtro para 1211–1214 foi adicionado
  depois. Filtre por `CO_PROVA_MT %in% 1211:1214` ao ler o arquivo, ou regenere-o.
- **`Qnn` é a posição no caderno de cada cor, não o item.** `Q01` corresponde a
  `CO_POSICAO == 136` da prova `CO_PROVA_MT` daquele examinado, e o mesmo item aparece em
  posições diferentes nas 4 cores. Para juntar respostas e parâmetros, faça a junção por
  `(CO_PROVA, CO_POSICAO = 135 + k)`. Para tratar os 4 cadernos como **um só banco de itens**
  é preciso um identificador comum, mas `parametros_mat.R` remove `CO_ITEM`. Mantenha
  `CO_ITEM` nesse script ao regenerar. O comentário no fim do script registra essa pendência.
- **2 itens abandonados por prova** (`IN_ITEM_ABAN == 1`, parâmetros `NA`). O banco efetivo
  tem 43 itens, e esses itens devem ser excluídos da seleção e da estimação.
- **Escala:** com os parâmetros publicados, D = 1 e priori N(0,1), o EAP do teste completo
  reproduz `NU_NOTA_MT = 500 + 129,6·θ` (correlação de 0,999998 e resíduo de cerca de 0,25
  ponto, conforme `scripts/01_validar_escala.R`). A relação **não** é `500 + 100·θ`. Quem não
  acerta nenhum item recebe nota 0. Os parâmetros `b` estão na escala de θ, com a maioria
  entre 0 e 3, o que indica uma prova difícil, como o artigo também observou para 2019.
- **Itens alinhados pela tripla (a,b,c):** são 43 triplas distintas, cada uma presente nos 4
  cadernos com o mesmo gabarito (`R/dados.R::carregar_itens`). Isso dispensa o `CO_ITEM`.

## Ambiente

NixOS, sem R nem Python instalados globalmente. O `flake.nix` define o devShell com R
(data.table, arrow, dplyr, pacman, mirt, mirtCAT, ggplot2), radian, duckdb e poppler-utils.
Não instale pacotes imperativamente: `pacman::p_load` tentaria instalar do CRAN, por isso
qualquer pacote novo deve ser adicionado à lista `rPkgs` do `flake.nix`.

```fish
nix develop                       # shell interativo
nix develop -c Rscript script.R   # rodar um script
nix develop -c duckdb -c "DESCRIBE 'data/mat_2023.parquet'"   # inspecionar parquets
```

O Nix só enxerga num flake os arquivos rastreados pelo git, então `flake.nix` e `flake.lock`
precisam estar ao menos em stage (`git add`). Antes disso, use `nix develop path:.`.

## Simulação do CAT

O código fica em `R/` (`tri.R`, `dados.R`, `criterios.R`, `cat.R`, `metricas.R`), e os scripts
em `scripts/` rodam em ordem, de `00` a `04`. Os resultados vão para `results/` (fora do git)
e as figuras para `figures/`. A apresentação (Quarto revealjs) fica em `apresentacao/`: o
`04_figuras_apresentacao.R` gera `apresentacao/figuras/`, e os números do `.qmd` foram
digitados à mão a partir das tabelas `results/apresentacao_*.csv`. O `MEPV` usa a preditiva posterior. O do mirtCAT usa
P(x | θ̂) (plug-in), e por isso o teste de concordância com o mirtCAT usa a variante plug-in.

```fish
nix develop path:. -c Rscript -e 'testthat::test_dir("tests/testthat")'
nix develop path:. -c Rscript scripts/02_simular.R piloto   # tempo por critério
```

Não há build nem lint configurados.
