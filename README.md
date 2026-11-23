<img src="./assets/banner.jpg" alt="Banner" width="100%" height="300"
     style="display: block; object-fit: cover;">

# Testes Adaptativos Computadorizados na TRI
Uma comparação entre métodos utilizados em **Testes Adaptativos
Computadorizados** (CAT, na sigla em inglês) no contexto da Teoria de Resposta
ao Item (TRI): **informação de Fisher versus entropia a posteriori esperada**.

A proposta é utilizar todas as informações contidas na distribuição a posteriori
do parâmetro estimado (parâmetro de proficiência) para selecionar o próximo item
a ser apresentado ao participante, em vez de depender apenas da informação local
captada pelo método baseado na informação de Fisher.

Espera-se que o método proposto seja capaz de **reduzir o número de perguntas
necessárias** para se obter uma estimativa razoáveç para o traço latente do
candidato.

# Fonte

Os dados foram obtidos por meio deste
[link](https://download.inep.gov.br/microdados/microdados_enem_2023.zip).

# Metodologia

Para este projeto, **consideramos apenas o caderno de matemática as provas Azul,
Amarela, Rosa e Cinza** (cujos respectivos códigos são: 1211, 1212, 1213, 1214).
Removemos da análise os candidatos com valores desconhecidos para alguma das
seguintes colunas (as colunas de interesse para o projeto):

- *NU_NOTA_MT*
- *TX_RESPOSTAS_MT*
- *TX_GABARITO_MT*
- *CO_PROVA_MT*

Nossa base de dados foi, então, de aproximadamente 4 milhões de observações para
2.7 milhões (uma redução em torno de 32.5%).


O órgão estima um traço latente $\theta$ para cada área, isto é, um para
Ciências da natureza, um para matemática, e assim por diante. Nesta análise,
tomaremos apenas as questões do caderno de matemática. Com relação aos
parâmetros de cada questão para o modelo TRI-3PL, o INEP os calibra previamente
utilizando algoritmos de **máxima verossimilhança marginal**. Então, ao aplicar
a prova, o único parâmetro a ser estimado é o traço latente de habilidade do
aluno.

Para estimar o traço latente, o órgão adota uma abordagem bayesiana para evitar
problemas de estimação decorrentes de casos em que um aluno acertasse todas as
questões (ou errasse todas as questões). Assume-se que a dsitribuição a priori
do parâmetro de habilidade (traço latente) de cada candidato é uma normal
padrão. Então, na medida em que se verifica os acertos do candidato com
respostas às questões e seus respectivos parâmetros, atualiza-se a distribuição
destes parâmetros. Ao final da avaliação de todas as questões, a estimativa
pontual é obitda via **EAP - Expected A Posteriori**. Então, soma-se
multiplica-se por 100 e soma-se 500 à esta estimativa (para reescalar para uma
normal com média 500 e desvio padrão 100, que escala utilizada no ENEM).

# Simulação do CAT item a item

Comparamos critérios de seleção do próximo item num CAT item a item com o banco de 43 itens
válidos de Matemática do ENEM 2023 (parâmetros 3PL oficiais, EAP com priori N(0,1)):
entropia a posteriori esperada, variância posterior esperada (MEPV), informação de Fisher
em θ̂ = EAP e em θ̂ = MLE, LWI, KL global e seleção aleatória. Há quatro amostras:

- **A1:** post-hoc com 10 mil examinados aleatórios;
- **A2:** post-hoc com 5 mil examinados do quartil superior da nota;
- **S1:** 10 mil examinados com respostas geradas pelo 3PL;
- **S2:** θ verdadeiro em grade, de −2 a 4, com 500 examinados por ponto.

```fish
nix develop path:. -c Rscript -e 'testthat::test_dir("tests/testthat")'
nix develop path:. -c Rscript scripts/00_validar_dados.R    # alinhamento dos itens
nix develop path:. -c Rscript scripts/01_validar_escala.R   # reproduz NU_NOTA_MT
nix develop path:. -c Rscript scripts/02_simular.R          # cerca de 11 min em 8 threads
nix develop path:. -c Rscript scripts/03_analise.R          # figures/ e results/tabela_*.csv
```

O EAP do teste completo reproduz a nota do INEP: `NU_NOTA_MT = 500 + 129,6·θ`, com
correlação de 0,999998.

**Resultados principais** (`figures/psd_por_k.png` e `figures/dif_entropia.png`):

- Entropia, MEPV, Fisher (EAP) e KL ficam muito próximos. Depois de uns 10 itens, a
  diferença de PSD média entre eles fica abaixo de 0,015.
- **Na população (A1, S1)**, a entropia não é melhor que os clássicos até uns 10 itens: o
  MEPV é ligeiramente melhor (−0,004 de PSD em k = 5) e o Fisher (EAP) empata. A entropia
  supera KL, Fisher (MLE) e LWI, e a partir de uns 15 itens tem a menor PSD por margens
  mínimas.
- **Para θ alto (A2, S2)**, a entropia é o melhor critério de k ≈ 3 a k ≈ 20. Em k = 5 a
  vantagem é de 0,017 de PSD sobre o Fisher (EAP), e em média ela chega a PSD ≤ 0,3 cerca de
  1 item antes (15,2 contra 16,1 itens na A2). Nos 1–2 primeiros itens ela é pior, porque
  escolhe um primeiro item diferente.
- **A prova é difícil:** para θ < 0 a PSD para em cerca de 0,63 com qualquer critério, e só
  28% da amostra A1 chega a PSD ≤ 0,3, mesmo com os 43 itens.
- Os desenhos post-hoc e simulado concordam, então as conclusões não são artefato do
  desajuste do 3PL.
- Sem controle de exposição, todos os critérios adaptativos concentram o uso: o primeiro
  item é o mesmo para todos, e de 14 a 18 itens nunca aparecem entre os 10 primeiros.
