# Mediação, moderação e não linearidade / Mediation, moderation and nonlinearity

**DADOS SIMULADOS / SIMULATED DATA.** Nenhum resultado constitui evidência agronômica. Os indicadores são proxies adimensionais de quatro construtos hipotéticos: oferta nutricional comum (três ensaios simulados), disponibilidade hídrica, estado nutricional da planta e desempenho produtivo. A hipótese reflexiva é apenas parte do gerador didático; indicadores agronômicos reais não devem ser classificados automaticamente como reflexivos. Cada linha é uma parcela independente. N=30 ou 120 são cenários didáticos, não garantias de potência.

## Modelo científico / Scientific model

No gerador, X representa oferta nutricional, Z disponibilidade hídrica, M nutrição vegetal e Y desempenho. As equações não padronizadas do gerador são:

\[
 M=0.60X+0.25Z+\varepsilon_M,
\qquad
 Y=0.20X+0.55M+0.25Z+\gamma MZ+qM^2+\varepsilon_Y.
\]

- `moderation`: gamma=0.35 e q=0. O produto indireto condicional gerador é a(b+gamma z); índice a gamma.
- `quadratic`: gamma=0 e q=-0.25. A derivada parcial geradora em M é 0.55-0.50M. Não se calcula produto indireto linear condicional para este caso.

A mesma semente mantém X, Z, M e os erros de medição correspondentes nos dois cenários. Os valores geradores não são alvos de recuperação dos caminhos PLS padronizados. O modelo PLS nativo tem apenas efeitos principais; sua decomposição é uma referência linear, potencialmente mal especificada. A regressão condicional mantém os escores de medição fixos e retém os efeitos principais. Na moderação, Y é regredido em M, Z, MZ e X; na curvatura, em M, M², X e Z. A validação cruzada e o Jackknife do roteiro referem-se ao ajuste linear de referência, não à interação ou à curvatura.

The moderation example also fits M on X and Z, then Y on X, M, Z and MZ on the **same fixed scores**. The teaching-only `agronomy_10c_product()` evaluates a(b+gamma z) at the original moderator quartiles and a gamma. The two regressions use the same sampled independent plots in each draw; do not multiply marginal interval endpoints. The index is a change in the indirect path product per unit of moderator score, not an omnibus interaction test. The score-based product is descriptive and exploratory, not a causal mediation estimand, latent interaction PLS or PLSc estimator. Measurement uncertainty is not propagated. Inspect the joint support of the predictor and moderator in `conditional$slopes`; central quartiles do not guarantee adequate local support. No Johnson-Neyman region, adjusted or simultaneous intervals are provided. The guards (at least 20 valid replicates and 90% valid fraction) are computational, not a coverage guarantee.

## Execução / Execution

```r
library(plsSEMflow)
e <- new.env()
sys.source(system.file("examples", "agronomy_10C.R", package="plsSEMflow"), envir=e)
pilot <- e$agronomy_10c_run("moderation", n=30, R=199, graphics=FALSE)
for (scenario in c("moderation", "quadratic")) for (n in c(30L,120L)) {
  res <- e$agronomy_10c_run(scenario,n=n,R=4999,lang="pt",
    output=file.path("simulated_conditional",paste(scenario,n,"pt",sep="_")))
  print(res$export_status)
}
res_en <- e$agronomy_10c_run("moderation",n=120,R=4999,lang="en",
  output="simulated_conditional/moderation_120_en")
```

Examine a auditoria de unidades e o planejamento prospectivo, a medição antes dos efeitos, o modelo de referência, as inclinações simples ou derivadas, os produtos condicionais quando aplicáveis e as proporções válidas. `R=199` é piloto; examine estabilidade com mais réplicas e influência no modelo de referência. N pequeno pode limitar identificação e inferência. Não há exclusão automática de parcelas. A capacidade preditiva reportada é a de escores do modelo linear, não PLSpredict de indicadores ou evidência de melhoria preditiva da interação. A curva representa média condicional, não intervalo de predição.

## Saídas / Outputs

CSV, notas bilíngues selecionáveis, coeficientes geradores, RDS, sessão, tabelas pontuais e bootstrap de efeitos, cargas, pesos e análises condicionais. Word, Excel, HTML e LaTeX para tabelas selecionadas; PDF e HTML autocontido para diagramas, efeitos, cargas, pesos, curvas, inclinações e produtos indiretos condicionais, com e sem intervalos; mapas de calor e predição pontuais do modelo de referência. Consulte `export_status.csv` para falhas ou dependências indisponíveis. HTML interativo usa Pandoc. Os rótulos de simulação são obrigatórios. Nenhuma saída de R foi executada nesta subfase; validar localmente.

## Referência / Reference

Preacher, K. J., Rucker, D. D., & Hayes, A. F. (2007). Addressing moderated mediation hypotheses: Theory, methods, and prescriptions. *Multivariate Behavioral Research*, 42(1), 185–227. https://doi.org/10.1080/00273170701341316
