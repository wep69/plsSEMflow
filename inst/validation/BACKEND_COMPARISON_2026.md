# Comparação orientada entre motores

## Procedimento

Usar modelo, dados completos e estimador solicitado idênticos. A orientação
relativa de cada construto é estimada pelo sinal do cosseno entre vetores de
cargas correspondentes por chaves de construto e indicador. Se o valor absoluto
for inferior a `min_alignment` (padrão 0,8), se algum vetor for degenerado ou
alguma carga for indefinida, o alinhamento é inconclusivo. O limiar é heurístico.
Para cada caminho, multiplicar o coeficiente do motor comparado pelos sinais
relativos dos construtos de origem e destino. O valor original permanece em
`engine_estimate`; a diferença bruta em `raw_abs_diff`. A coluna `abs_diff`
passa a ser a diferença alinhada, e `within_tolerance` avalia essa diferença.
Na validação, `other` representa o coeficiente alinhado. Resultados anteriores
que dependem dessas colunas devem verificar a nova semântica. A orientação
não equivale a invariância, nem garante a mesma escala ou o mesmo estimando.
Não há pareamento de escores por linhas nem verificação do tamanho amostral
 efetivamente utilizado pelos motores externos. Modelos PLSc não são validados
contra o motor nativo PLS. Tolerâncias não certificam equivalência.

## IPMA e MICOM

IPMA via cSEM: usar indicadores em escalas teoricamente comparáveis, com
orientação substantiva e especificação adequada. `pls_ipma_table()` extrai
pontos usando chaves explícitas nos campos do objeto `cSEMIPMA`. A documentação
pública e o código público consultados mostram importância como efeito total
não padronizado (ou ponderado no nível de indicador) e desempenho como média.
A descrição de uma versão da ajuda inverte os termos; a extração segue os
campos nomeados e o código do gráfico. O código público detalhado consultado
é de 2025; validar a estrutura na versão local antes de uso. Não calcular
normalização empírica, IC, nem cIPMA/NCA automaticamente.

MICOM: `pls_micom()` exige objeto cSEM multigrupo, alerta sobre avaliação
configuracional qualitativa, unidades independentes intercambiáveis e
multiplicidade. Permutação de linhas não substitui permutação restrita de
parcelas. Não interpretar não rejeição como prova de invariância. A saída
continua sendo o objeto do motor, sem síntese de decisões nem tabelas
harmonizadas. As flags `ipma_api` e `micom_api` em `pls_capabilities()`
verificam exports somente, não testam o método.

## Referências verificadas em 16/12/2026

- cSEM, documentação de doIPMA: https://floschuberth.github.io/cSEM/reference/doIPMA.html
- Código público de doIPMA (snapshot 2025): https://rdrr.io/cran/cSEM/src/R/postestimate_doIPMA.R
- Código público do gráfico de IPMA: https://rdrr.io/cran/cSEM/src/R/plot.cSEMIPMA.R
- cSEM, documentação de testMICOM: https://search.r-project.org/CRAN/refmans/cSEM/html/testMICOM.html
- Henseler, J., Ringle, C. M., Sarstedt, M. (2016). Testing measurement invariance of composites using partial least squares. International Marketing Review, 33(3), 405–431. https://doi.org/10.1108/IMR-09-2014-0304

Amostras pequenas: orientação instável e diferenças descritivas devem ser
interpretadas junto com bootstrap e jackknife; nenhum limiar resolve baixa
potência ou falta de unidades independentes. Testes locais pendentes.
