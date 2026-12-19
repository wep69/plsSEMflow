# Bootstrap stability and experimental design

## Scope

`pls_boot_stability()` examines already stored native bootstrap draws. For each
parameter and attempted-draw checkpoint B it retains m finite draws, applies the
original minimum-valid guards, and recomputes the percentile and basic limits.
BCa is available only with the original delete-unit draws. The largest requested
checkpoint is a numerical reference, not ground truth. Prefixes are dependent.
No new fit or resampling occurs, and no method is automatically selected.

For percentile endpoints the probability-scale Monte Carlo standard error is
`sqrt(p*(1-p)/m)`, not an endpoint-scale standard error. The marginal Monte Carlo
rank band for the ideal conditional p-quantile uses sorted draws and binomial
ranks L = qbinom((1-mc_level)/2,m,p), U = qbinom((1+mc_level)/2,m,p)+1.
Ranks outside 1..m yield NA, not a fabricated finite bound. For basic intervals
reflect the opposite quantile bands about the original estimate. These bands
are conditional on finite draws, independent simulation draws and the observed
sample; with continuous distributions they have at least nominal marginal rank
coverage (ties can make them conservative). They are not simultaneous or sampling
confidence intervals. BCa adjusts probabilities using the draws themselves;
fixed-probability rank bands are therefore not supplied for BCa. Repeat complete
runs with independent seeds to investigate Monte Carlo variation for all methods.

## Recommended workflow

Start with 999 attempted draws for exploratory work; compare 4999 and 9999 for
final analyses when computationally feasible. These are suggested checkpoints,
not minimums ensuring coverage. Use more if tail resolution, valid fractions or
predeclared endpoint tolerances warrant it. For 95% percentile intervals with
all draws valid, expected observations in each tail are approximately 25, 125
and 250, respectively. Compare marginal endpoint drift and rank-band width in
scientifically relevant units. Never choose the interval method or stop solely
because a limit crosses zero. Report all planned runs, failure rates and actual
number of independent sampling units. More draws cannot correct finite-sample
bias, measurement misspecification or nonindependence. Simulate coverage for the
actual scientific model using the small-sample protocol.

```r
# fit is a converged native model; cluster column must identify the independent unit
b <- pls_bootstrap(fit, R=9999, seed=108, unit="cluster", cluster="parcela",
                   extended=TRUE, interval="bca")
s <- pls_boot_stability(b, checkpoints=c(999,4999,9999), component="path",
                        tolerance=.02, lang="pt")
s$table
s$comparison
s$cautions
# A separately seeded run, not a prefix, permits between-run comparison.
b2 <- pls_bootstrap(fit, R=9999, seed=307, unit="cluster", cluster="parcela",
                    extended=TRUE, interval="bca")
s2 <- pls_boot_stability(b2, checkpoints=9999, component="path")
merge(subset(s$table,R==9999),s2$table,by=c("parameter","method"))
```

The tolerance .02 is illustrative, not a default decision threshold. BCa for
clusters remains experimental, particularly with unequal sizes or few clusters.

## Agricultural designs and resampling units

| Design | Candidate approach | Limitation/status |
|---|---|---|
| Independent randomized plots, one row each | case bootstrap of plots | available; check whether fixed allocation requires stratification |
| Multiple leaves/plants within plot | resample entire independent plot | available if plots exchangeable; no row-level pseudo-replication |
| Randomized complete blocks sampled from population | resample whole independent blocks, retaining treatments | available if blocks exchangeable and estimand appropriate; few blocks may be inadequate |
| Fixed blocks or fixed treatment allocation | design-preserving stratified resampling or randomization inference | not implemented; do not naively resample across fixed strata |
| Split plot or multistage sampling | design-specific hierarchical resampling at randomized levels | not implemented; a single cluster label need not reproduce the design |
| Repeated measurements | resample entire independent subject/plot trajectories | available for exchangeable trajectories; does not model serial dependence within scores |
| Spatially/temporally dependent clusters | justified spatial/temporal block resampling or explicit dependence model | not implemented |
| Very few clusters | report instability, delete-unit sensitivity, prospective simulation; consider design-based inference or an appropriate hierarchical model | no generic wild cluster bootstrap for PLS-SEM is claimed |

For fixed effects of treatments, bootstrap rows/blocks may change allocation.
Permutation tests require exchangeability under the null and a scheme consistent
with actual randomization. Wild cluster bootstrap and studentization are not
transferable automatically from linear regression to full latent-variable PLS;
no such procedure is presented as validated. The operational alert at fewer
than 20 independent units is not a minimum sample-size rule.

## References verified 2026-12-16

- Andrews, D. W. K., & Buchinsky, M. (2000). A Three-Step Method for Choosing the Number of Bootstrap Repetitions. *Econometrica*, 68(1), 23-51. https://ideas.repec.org/a/ecm/emetrp/v68y2000i1p23-52.html
- Andrews, D. W. K., & Buchinsky, M. (2002). On the Number of Bootstrap Repetitions for BCa Confidence Intervals. *Econometric Theory*, 18(4), 962-984. https://doi.org/10.1017/S0266466602184088
- Hesterberg, T. C. (2015). What Teachers Should Know About the Bootstrap: Resampling in the Undergraduate Statistics Curriculum. *The American Statistician*. https://doi.org/10.1080/00031305.2015.1089789

The rank-band diagnostic is a direct binomial/order-statistic construction, not
an implementation of the Andrews and Buchinsky three-step method. No new
coverage or comparative performance claims have been established.
