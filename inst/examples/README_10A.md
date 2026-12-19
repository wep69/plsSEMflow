# Exemplos agronômicos simulados / Simulated agronomic examples

## Objetivo / Objective

Dois roteiros independentes de ensino, baseados em mecanismos hipotéticos. Não são dados de campo, não estimam efeitos de tratamentos e não estabelecem causalidade. Cada linha é uma parcela independente por construção. Os indicadores são proxies adimensionais; nomes como NDVI, Fv/Fm, potencial hídrico e produtividade não significam valores em unidades físicas nem limites fisiológicos reais. O desenho evita pseudorrepetição no exemplo; experimentos reais com blocos, medidas repetidas ou dependência exigem justificativa própria.

Two independent teaching workflows based on hypothetical mechanisms. These are not field observations, treatment-effect estimates or causal evidence. Each row represents an independent simulated plot. Indicators are dimensionless proxies, not physical measurements. Real experiments require a separate assessment of randomization, clustering and dependence.

## Modelos / Models

| Caso / Case | Hipótese científica ilustrativa / Illustrative hypothesis | Medição / Measurement |
|---|---|---|
| Soil | FERTILITY → NUTRITION → VIGOR → PERFORMANCE; FERTILITY → PERFORMANCE | Fertilidade: composto Mode B (MO, CTC, P disponível); demais: reflexivos. / Fertility: Mode B composite; remaining blocks reflective. |
| Physiology | WATER_STATUS → GAS_EXCHANGE → PHOTOCHEMISTRY → PERFORMANCE; WATER_STATUS → PERFORMANCE | Blocos reflexivos por hipótese da simulação; a medição real deve ser justificada. / Reflective by simulation design, not universal. |

Coeficientes geradores são não padronizados, não equivalem aos coeficientes PLS sobre escores. Os indicadores de produtividade são manifestações hipotéticas do desempenho, não um modelo de identidade física. A orientação positiva de potencial hídrico significa melhor estado hídrico (não uma unidade de pressão). Não ajustar o modelo em função dos resultados simulados.

## Como executar / How to run

```r
library(plsSEMflow)
e <- new.env()
sys.source(system.file("examples", "agronomy_10A.R", package="plsSEMflow"), envir=e)
# Pilot: code only, not inference for publication
pilot <- e$agronomy_10a_run("soil", n=30, R=199, graphics=FALSE)
# Four separate examples; output directories must be empty
for (case in c("soil", "physiology")) for (n in c(30L,120L)) {
  z <- e$agronomy_10a_run(case, n=n, R=4999, lang="pt",
         output=file.path("simulated_examples",paste(case,n,"pt",sep="_")))
  print(z$export_status)
}
# English equivalent, same simulation seed and resampling seeds
z_en <- e$agronomy_10a_run("physiology", n=120, R=4999, lang="en",
          output="simulated_examples/physiology_120_en")
```

Os cenários de 30 e 120 parcelas são simulados separadamente com a mesma semente inicial, não são uma comparação pareada nem uma simulação de potência. O cálculo prospectivo de N utiliza efeitos relevantes fixados antes do ajuste (0,20; 0,30; 0,50), apenas como demonstração. Para N pequeno, revisar posto, convergência, réplicas válidas, amplitude dos intervalos, Jackknife e desempenho preditivo. O roteiro interrompe erros centrais e registra erros de exportações opcionais. O Jackknife é diagnóstico, não exclusão. `R=199` é piloto; 4.999 é cenário de análise, não garantia de estabilidade ou cobertura.

The two sample sizes are separate simulated scenarios, not a paired comparison or power simulation. Review uncertainty, convergence, valid draws, jackknife sensitivity and prediction for small N. No automatic indicator or plot deletion. Check `export_status.csv`; optional export failure is not a pass. HTML requires Plotly, htmlwidgets, htmltools and Pandoc; Word/HTML tables require flextable, Excel openxlsx, LaTeX knitr, static figures ggplot2.

## Leitura dos resultados / Reading results

1. `design` e `preprocessing`: unidade e dados retidos.
2. `measurement`: cargas, pesos, confiabilidade apenas quando aplicável, HTMT/HTMT2 e colinearidade. Use diagnósticos antes de interpretar caminhos.
3. `point` e `structural`: efeitos diretos, indiretos e totais, com intervalos marginais condicionados a réplicas válidas.
4. `boot` e `tables$bootstrap_diagnostics`: uma única reamostragem por caso para estatísticas estendidas; inspecionar a proporção válida, inclusive HTMT2 indefinido. Não confundir com as tabelas HTMT pontuais.
5. `prediction`: validação cruzada com parcelas separadas; Q² de escores, não PLSpredict por indicador. `jackknife`: influência, não teste de hipótese.
6. `tables`: CSV e notas; efeitos em Word, Excel, HTML e LaTeX quando disponíveis. Figuras PDF e HTML interativo com e sem bootstrap para diagrama, efeitos, cargas e pesos. HTMT, HTMT2 e predição têm versões pontuais. Cada figura exportada identifica a simulação. Consulte o arquivo de status para confirmar a criação.

Interpret estimated signs and magnitudes conditionally, examine uncertainty rather than dichotomizing intervals, and avoid translating simulated associations into crop recommendations. No observed results are provided because the R workflows have not been executed in the development environment.
