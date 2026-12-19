# API conventions and Convenções de API

Development checkpoint 11A, version 0.1.0.9028. Source-only review.

| Option | Scope and compatibility |
|---|---|
| `lang` | `en` or `pt` in modern interpretation/publication interfaces. Existing defaults retained; legacy output and backend messages may remain English. |
| `digits` | Display precision; raw numeric data must not be rounded. |
| `decimal_mark` | `NULL` follows language, `.` or `,` overrides. Table, path diagram, publication plot, interactive plot and progressive presentation. Excel numeric display uses application locale; interactive ticks may depend on the browser. |
| `palette` | `accessible` or `mono` in modern graphics. |
| `boot` | Same-fit provenance required for supplied uncertainty. Legacy `TRUE` computes bootstrap; `FALSE` suppresses attached bootstrap in `pls_table`/`pls_plot`; `NULL` uses it if present. The explicit legacy plot type `bootstrap` still computes a bootstrap when none is supplied. Modern functions use an explicit matching object, as documented. |
| `R`, `seed`, `level`, `interval` | Resampling controls where estimation is performed; supplied bootstrap metadata takes precedence in legacy labels. |
| `file` | Optional export; formats vary by function. New export APIs respect explicit overwrite settings. |
| `alt_text` | Separate UTF-8 sidecar in `pls_save_plot`; interactive/presentation functions also expose text alternatives. |
| `interpretation` | Optional where supported by the publication interfaces; no fabricated inference. |

A API anterior foi preservada quanto a nomes, ordem de argumentos e valores
padrão textuais. Objetos bootstrap antigos sem referência devem ser regenerados.
Gráficos legados não suportam motores externos; use tabelas padronizadas ou
saídas específicas do motor. Os gráficos novos e relatórios mantêm as restrições
de cada procedimento. O requisito mínimo do núcleo continua sendo R 4.1.0;
dependências opcionais podem exigir versões superiores. Nenhuma alteração de
estimador ou novo método inferencial nesta subfase.

The original and 10C source signatures were compared without executing R.
See `tools/api_contract.py` and its CSVs; these are lexical checks, not proof
of runtime compatibility. S3 help aliases are unique; actual roxygen2 output
and pkgdown site remain to be rebuilt. The 21 vignettes retain their primary
English content with bilingual additions; a fully translated parallel corpus
is not yet delivered. Family-wide package consistency is a convention-based
review, not a verified comparison against all sibling source trees.
