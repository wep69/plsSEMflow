# Textos alternativos — infográficos com imagem

Série ilustrada de dez infográficos verticais (1024 × 1536 px) sobre as
principais funções e usos do plsSEMflow. Coeficientes, cargas e demais
números nas ilustrações são esquemáticos e não representam resultados de
uma análise real.

## 01_visao_geral — Visão geral

Título "plsSEMflow — PLS-SEM para agronomia", subtítulo "Do delineamento
à decisão, num fluxo só". À esquerda, parcela experimental com fileiras de
plantas, drone e sensor de solo; à direita, diagrama de caminhos com os
construtos SOLO, NUTRIÇÃO, VIGOR e PRODUÇÃO e indicadores como pH, matéria
orgânica, argila, N-P-K, altura, NDVI e massa de grãos. Quatro caixas:
1 · Especificar o modelo; 2 · Estimar e avaliar; 3 · Bootstrap e efeitos;
4 · Predizer e relatar. Rodapé: "Pacote R · 94 funções ·
github.com/wep69/plsSEMflow".

## 02_modelo_medicao — Modelo de medição

Título "Modelo de medição", subtítulo "Os indicadores medem bem cada
construto?". Construtos SOLO, VIGOR e PRODUÇÃO ligados aos indicadores
matéria orgânica, pH, CTC, NDVI, altura de planta, clorofila,
produtividade, peso de grãos e número de espigas por metro quadrado, ao
lado de uma planta medida com régua e sensores. Quatro caixas: Cargas
≥ 0,708; AVE ≥ 0,50; HTMT < 0,85; Confiabilidade composta. Rodapé:
"plsSEMflow · pls_assess()".

## 03_bootstrap_efeitos — Bootstrap e efeitos

Título "Bootstrap e efeitos", subtítulo "Incerteza honesta para cada
caminho". Cadeia SOLO → NUTRIÇÃO → VIGOR → PRODUÇÃO sobre lavoura ao
entardecer, com coeficientes, intervalos de confiança de 95% e seta
tracejada de efeito indireto; gráfico de distribuições bootstrap com
5.000 reamostras. Quatro caixas: IC percentil e BCa; Efeito indireto;
Mediação; Moderação. Rodapé: "plsSEMflow · pls_bootstrap() ·
pls_mediation()".

## 04_camada_diagnostica — Camada diagnóstica 0.2.0

Título "Camada diagnóstica 0.2.0", subtítulo "Robustez antes da
conclusão". Lupa sobre diagrama de caminhos Manejo, Solo e Clima →
Produtividade, gráfico de condição necessária com linha de teto
(ceiling) e prancheta de checklist. Quatro caixas: NCA e cIPMA; CTA e
ajuste global; Dados faltantes; Seleção de modelos. Rodapé:
"plsSEMflow · pls_nca() · pls_cta() · pls_missing()".

## 05_predicao — Predição fora da amostra

Título "Predição fora da amostra", subtítulo "O modelo acerta em
parcelas novas?". Campo dividido em parcelas de treino e de teste sob um
drone, gráfico de barras do erro de predição (RMSE) do PLS contra o
modelo linear e curva de Q² predict. Quatro caixas: PLSpredict; Q²
predict > 0; CVPAT; Validação cruzada. Rodapé: "plsSEMflow ·
pls_predict() · pls_cvpat()".

## 06_multigrupo_invariancia — Multigrupo e invariância

Título "Multigrupo e invariância", subtítulo "Irrigado e sequeiro
respondem igual?". Campo dividido entre lavoura irrigada com pivô central
e lavoura de sequeiro sob sol, cada metade com seu diagrama de caminhos e
uma balança comparando os coeficientes dos dois grupos. Quatro caixas:
MICOM; MGA por permutação; Diferença de caminhos; Invariância de medida.
Rodapé: "plsSEMflow · pls_mga() · pls_micom()".

## 07_amostras_pequenas — Amostras pequenas

Título "Amostras pequenas", subtítulo "Quantos blocos bastam para
concluir?". Parcelas em quatro blocos, curva de poder estatístico
crescendo com o número de blocos e mudas crescendo de 2 a 10+ blocos.
Quatro caixas: Poder estatístico; Tamanho mínimo; Simulação de Monte
Carlo; Desenho antes dos dados. No pacote, o planejamento corresponde a
pls_sample_size() e pls_mc_small_sample().

## 08_ipma_manejo — IPMA e decisão de manejo

Título "IPMA e decisão de manejo", subtítulo "Onde investir primeiro?".
Mapa importância–desempenho com quadrantes Prioridade alta, Manter, Baixa
prioridade e Possível excesso, pontos SOLO, NUTRIÇÃO, VIGOR e CLIMA, ao
lado de agricultor com prancheta observando a lavoura. Quatro caixas:
Importância (efeito total); Desempenho 0–100; Prioridade de manejo;
cIPMA: must-have. Rodapé: "plsSEMflow · pls_ipma() · pls_cipma()".

## 09_motores_interoperabilidade — Motores e interoperabilidade

Título "Motores e interoperabilidade", subtítulo "Um fluxo, vários
motores validados". Engrenagens sobre ponte ligando as margens de um rio
em paisagem agrícola, com placas cSEM, seminr, lavaan e motor nativo e
cadeia X → M → Y com efeito indireto. Quatro caixas: Motor nativo em R
base; Adaptadores opcionais; Validação cruzada; Sem copiar código GPL.
No pacote, os adaptadores correspondem às funções pls_backend_*().

## 10_relato_publicacao — Relato para publicação

Título "Relato para publicação", subtítulo "Da análise à tabela do
artigo". Mesa de trabalho com artigo científico impresso, tabela de
resultados, diagrama de caminhos sob lupa, selos de revisão, dados
conferidos e formato do periódico, janela para a lavoura. Quatro caixas:
Tabelas prontas; Figuras com texto alternativo; Checklist de relato;
Reprodutível: semente e versões. Rodapé: "plsSEMflow ·
pls_publication_table() · pls_audit()".
