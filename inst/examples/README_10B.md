# Saúde do solo e comparação multigrupo / Soil health and multigroup comparison

## Modelo científico / Scientific model

Dados integralmente simulados, adimensionais, sem interpretação de unidades físicas. Cada linha representa uma parcela independente por construção. A e B são rótulos hipotéticos de manejo, não tratamentos de campo observados. O modelo representa recursos orgânicos (composto Mode B de matéria orgânica, carbono particulado e carbono lábil), biomassa microbiana, atividade enzimática, agregação e qualidade funcional do solo (blocos reflexivos por hipótese didática). A direção positiva de penetrabilidade representa melhor condição funcional. A validade dessa medição em solos reais não é presumida. As propriedades usadas como indicadores não são necessariamente intercambiáveis em condições reais.

Scientific structure: RESOURCES → BIOMASS → ENZYME → AGGREGATION → QUALITY, with RESOURCES → AGGREGATION and BIOMASS → QUALITY. The resources index is a Mode B composite; other blocks are reflective only by simulation design. All proxies are dimensionless and not real soil measurements. Management labels A/B define independent simulated groups, not field treatment effects.

| Cenário / Scenario | Coeficiente gerador biomassa → enzima (A/B) | Carga geradora beta-glicosidase (A/B) |
|---|---|---|
| common_measurement | 0.40 / 0.70 | 1 / 1 |
| changed_measurement | 0.40 / 0.70 | 1 / 0.35 |

These are unstandardized generator coefficients, not PLS score targets. Equal generating loadings do not certify empirical invariance. The second scenario keeps the structural mechanism fixed and alters one measurement loading to illustrate measurement sensitivity. Neither scenario alone estimates power or type-I error. The groups' distinct standardized scales may also contribute to differences.

## Execução / Execution

```r
library(plsSEMflow)
e <- new.env()
sys.source(system.file("examples", "agronomy_10B.R", package="plsSEMflow"), envir=e)
pilot <- e$agronomy_10b_run(30, R=199, graphics=FALSE)
for (scenario in c("common_measurement", "changed_measurement")) {
  for (n in c(30L,120L)) {
    z <- e$agronomy_10b_run(n, R=4999, scenario=scenario, lang="pt",
      output=file.path("simulated_soil_health",paste(scenario,n,"pt",sep="_")))
    print(z$export_status)
  }
}
# English presentation of same seeded case
a_en <- e$agronomy_10b_run(120, R=4999, lang="en",
  output="simulated_soil_health/common_measurement_120_en")
```

N=30/120 **por grupo**, total 60/240 parcelas. Planejamento prospectivo por grupo; os tamanhos são cenários didáticos, não recomendações de potência. `R=199` é piloto de código. Examine convergência, proporção de réplicas válidas, instabilidade e influência; nenhuma exclusão automática. O Jackknife é diagnóstico e não constitui teste de significância. Previsão separada em cada grupo com partições por parcela e Q² de escores. Não é PLSpredict por indicador. As estimativas pontuais e os intervalos em cada grupo usam o bootstrap de `pls_mga_uncertainty()`; diagnósticos de HTMT/HTMT2 são pontuais neste roteiro. Os intervalos de contraste são marginais e exploratórios, sem teste calibrado nem ajuste de multiplicidade.

## Invariância e interpretação / Invariance and interpretation

Antes de comparar caminhos, conferir especificação, codificação, tratamento de dados, orientação dos indicadores e algoritmo iguais (avaliação configuracional), além da plausibilidade de comparabilidade da medição. A igualdade da especificação não basta. A orientação comum dos escores não comprova invariância. O MICOM de Henseler, Ringle e Sarstedt (2016) avalia invariância configuracional, composicional e igualdade das médias/variâncias dos compostos. A invariância parcial pode apoiar comparação de coeficientes padronizados, sob as demais condições; invariância completa é relevante para considerar agrupamento dos dados. Baixa potência em amostras pequenas não comprova equivalência. Para fatores comuns, considerar procedimentos próprios de invariância fatorial. MICOM não é executado neste roteiro: a rota cSEM exige ajuste multigrupo, permutabilidade e revisão dos resultados. Ver documentação `?pls_micom` e `?cSEM::testMICOM`. Não converter automaticamente o resultado do bootstrap exploratório em inferência confirmatória.

Inspect `groups$A$measurement` and `groups$B$measurement` before structural results, followed by `invariance`, `mga$comparison` and the two groups' prediction and influence diagnostics. The contrast is aligned A minus B, with group-specific standardized paths. Intervals that exclude zero are not labelled significant. No p-values are produced. No pooling is performed. Compare the two scenarios as a teaching sensitivity analysis, not as evidence that MICOM detects noninvariance.

## Saídas / Outputs

CSV, notas, objetos RDS e sessão; efeitos e contrastes pontuais e com reamostragem; Word, Excel, HTML e LaTeX de tabelas selecionadas; PDF e HTML autocontido de diagramas, efeitos, cargas, pesos e contrastes, com e sem bootstrap; HTMT, HTMT2 e predição em versões pontuais por grupo. Todos os arquivos de resultados recebem rótulos de simulação ou notas associadas. Dependências opcionais e Pandoc para HTML interativo conforme 10A. Consulte `export_status.csv`. Não há saídas numéricas certificadas nesta fase: é necessária a execução em R local.

## Referência / Reference

Henseler, J., Ringle, C. M., & Sarstedt, M. (2016). Testing measurement invariance of composites using partial least squares. *International Marketing Review*, 33(3), 405–431. https://doi.org/10.1108/IMR-09-2014-0304
