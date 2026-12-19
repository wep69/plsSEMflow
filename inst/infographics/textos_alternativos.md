# Textos alternativos dos infográficos

## Fluxo científico do PLS-SEM

Do delineamento à interpretação, com decisões explícitas.

- **Questão científica:** Defina mecanismo, construtos, hipóteses e unidade experimental.
- **Modelo de medição:** Separe fatores comuns, compostos e formativos. Defina indicadores.
- **Modelo estrutural:** Especifique caminhos, direção teórica e estimador compatível.
- **Diagnóstico:** Avalie medição antes da estrutura. Investigue colinearidade e convergência.
- **Incerteza e predição:** Reamostre unidades independentes. Valide em dados não usados no ajuste.
- **Comunicação:** Reporte estimativas, intervalos, limites do desenho, motor e versões.

Fonte: RELEASE_SCOPE_2026 e vinhetas v01, v02, v21. Fluxo conceitual, sem resultados empíricos.

## Modelo de medição

Critérios dependem da natureza do construto.

- **Fator comum:** Indicadores refletem um fator. Examine cargas, confiabilidade e AVE quando aplicáveis.
- **Composto ou formativo:** Indicadores compõem ou formam o construto. Examine pesos, conteúdo e VIF.
- **Validade discriminante:** HTMT, HTMT2 e Fornell-Larcker são complementares. HTMT2 atual exige correlações positivas.
- **Cargas e pesos:** Não exclua um indicador apenas por limiar. Preserve o significado agronômico.
- **Incerteza:** Examine intervalos e réplicas válidas. N pequeno pode gerar estatísticas indefinidas.
- **Escolha de motor:** Mode A não é PLSc. Métodos consistentes e ordinais requerem motor compatível.

Fonte: v03, v15 e RELEASE_SCOPE_2026. Limiares não são regras universais.

## Amostras pequenas

Planejamento, sensibilidade e limites da inferência.

- **Conte unidades independentes:** N não é automaticamente o número de linhas. Identifique parcela, bloco e grupo.
- **Planeje efeitos relevantes:** pls_sample_size oferece aproximação; especifique efeito mínimo antes da análise.
- **Simule o cenário:** pls_mc_small_sample: potência, viés, cobertura, falhas e erro Monte Carlo.
- **Investigue influência:** pls_jackknife: retire uma unidade por vez como diagnóstico, sem excluir dados.
- **Considere regularização:** pls_ridge_structural penaliza a estrutura; não é PLSc regularizado completo.
- **Comunique fragilidade:** Mais réplicas bootstrap não criam parcelas. Resultados instáveis exigem cautela.

Fonte: SMALL_SAMPLE_2026, v18 e RELEASE_SCOPE_2026. Não há N mínimo universal.

## Bootstrap e incerteza

Reajuste o modelo em cada réplica e preserve o delineamento.

- **Unidade de reamostragem:** Caso independente ou conglomerado; respeite a dependência experimental.
- **Reajuste:** Ajuste o modelo em cada réplica, registrando falhas e alinhando sinais.
- **Derive efeitos:** Calcule caminhos indiretos e totais dentro da mesma réplica.
- **Intervalos:** Percentil, básico ou BCa. BCa por conglomerados é experimental.
- **Estabilidade:** pls_boot_stability: compare limites em pontos de controle e réplicas válidas.
- **Reporte:** Método, nível, R, semente, unidade, validade e limitações de cobertura.

Fonte: v05, BOOTSTRAP_STABILITY_2026 e RELEASE_SCOPE_2026. Precisão Monte Carlo não é precisão amostral.

## Delineamento e predição

Evite pseudorrepetição e vazamento de informação.

- **Parcela e bloco:** Use identificadores únicos; parcelas de blocos diferentes não são a mesma unidade.
- **Medidas repetidas:** Observações da mesma parcela não são novas réplicas independentes.
- **Agregação explícita:** Média por parcela altera o estimando; use somente com justificativa.
- **Partições agrupadas:** Mantenha cada unidade em treino ou teste. Não divida a mesma parcela.
- **Padronização:** Calcule média e desvio padrão apenas no treino. Registre dados omitidos.
- **Métricas e limites:** RMSE, MAE e Q² de escores; não confundir com PLSpredict completo.

Fonte: EXPERIMENTAL_DESIGN_2026, PREPROCESSING_2026 e v08. Agrupamento não substitui modelo multinível.

## Efeitos estruturais e condicionais

Interprete estimativas e incerteza antes de atribuir mecanismos.

- **Efeito direto:** Coeficiente do caminho X para Y, condicionado ao modelo especificado.
- **Efeito indireto:** Produto dos caminhos de cada rota; some rotas paralelas e seriais.
- **Efeito total:** Soma do direto e dos indiretos. Derive os intervalos na mesma réplica.
- **Mediação:** Classificação por sinal e intervalos; ausência de detecção não prova ausência.
- **Moderação:** Inclinação condicional: β₁ + β₃Z. A implementação usa escores fixos.
- **Não linearidade:** Curvas quadráticas ou cúbicas sobre escores. Evite extrapolar além do suporte.

Fonte: v06, v07 e CONDITIONAL_SCORE_2026. Não implica identificação causal ou interação latente.

## Motores e comparabilidade

Selecione o estimador pelo objetivo científico.

- **Motor nativo:** PLS-PM contínuo, linear e recursivo. Não oferece PLSc nativo.
- **cSEM:** Adaptador especializado; IPMA pontual, intervalos de caminhos e roteamento MICOM.
- **seminr e plssem:** Motores opcionais. Verifique versões, suporte a PLSc e modelos avançados.
- **plspm:** Adaptador de PLS-PM clássico. Compare modelos, orientações e amostras equivalentes.
- **Bayesiano:** blavaan é acompanhante CB-SEM; não é PLS-SEM bayesiano nativo.
- **Validação cruzada:** Compare estimandos, escalas, sinais e tolerâncias. Compatibilidade ainda não certificada.

Fonte: BACKEND_COMPARISON_2026, BACKEND_DIAGNOSTICS_2026 e RELEASE_SCOPE_2026.

## Validação no PC local

Critérios para liberar a versão candidata 0.1.0.9030.

- **Integridade:** Verifique manifesto SHA-256 e mantenha cópia da fonte original.
- **Construção e instalação:** Regere documentação roxygen2; construa e instale o pacote isoladamente.
- **Testes e check:** Execute testthat e R CMD check --as-cran. Revise erros, warnings, notes e skips.
- **Validação científica:** Compare motores e simule cenários com N pequeno. Registre falhas e cobertura.
- **Documentação e exportação:** Compile vinhetas e pkgdown. Inspecione tabelas, imagens, HTML e slides.
- **Liberação:** Revise métodos pendentes, autoria e escopo. Só então decidir submissão ao CRAN.

Fonte: VALIDADOR_WINDOWS e RELEASE_SCOPE_2026. Nenhum check em R foi executado neste ambiente.