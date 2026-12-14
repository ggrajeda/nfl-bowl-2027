# Penalized GEE for High-Dimensional Sensor-Tracked Movement Data

## Background

Longitudinal studies increasingly collect many candidate covariates relative to the number of independent units. Standard generalized estimating equations (GEE) [[6]](#ref-6) give consistent marginal estimates under a misspecified working correlation, but they do not automatically perform variable selection. In fact, standard GEE can become unstable when the number of covariates $p$ is large relative to the number of clusters $n$. Penalized regression methods such as the LASSO [[9]](#ref-9) do perform selection, but they treat repeated measurements as independent, which distorts inference and degrades selection.

Penalized GEE (PGEE) [[11]](#ref-11) combines these two approaches by adding a nonconvex penalty such as SCAD [[1]](#ref-1) to the estimating equations. Wang, Zhou and Qu show that PGEE selects the correct model with probability tending to one and is asymptotically normal on the selected covariates, with $p$ allowed to grow with $n$, even when the working correlation is misspecified. Smooth-threshold estimating equations [[10]](#ref-10) offer a related approach that achieves automatic selection without a penalty term. PGEE is implemented in the `PGEE` R package [[5]](#ref-5).

In this project, I will review PGEE and study its behavior in a setting that is common in applied work but less often examined: most candidate covariates are measured once per subject (constant within cluster), and cluster size may be informative, meaning subjects with better outcomes contribute more observations [[4]](#ref-4), [[12]](#ref-12). In that setting, the working correlation determines how subjects are weighted, so independence and exchangeable working structures can target different quantities.

## Method

For subject $i$ ($i=1,\dots,n$) with repeated outcomes $Y_{ij}$ ($j=1,\dots,m_i$), I will consider the following marginal model:

$$
g(\mathbb{E}[Y_{ij}\mid X_i, Z_{ij}]) = X_i^\top\beta + Z_{ij}^\top\gamma,
$$

where $X_i$ is a high-dimensional vector of subject-level candidate covariates subject to penalization, and $Z_{ij}$ contains a small set of baseline and observation-level covariates left unpenalized. PGEE estimates $(\beta,\gamma)$ by solving the SCAD-penalized estimating equations with the iterative algorithm of [[11]](#ref-11), choosing the tuning parameter by cross-validation grouped by subject. I will compare PGEE with:

1. unpenalized GEE using `geepack` [[3]](#ref-3),
2. a LASSO that ignores clustering using `glmnet` [[2]](#ref-2), and
3. smooth-threshold estimating equations [[10]](#ref-10).

A simulation study will evaluate these methods for continuous and binary outcomes generated from mixed models with correlated subject-level covariates. I will vary the number of subjects ($n = 50, 100, 200$), the number of candidate covariates ($p = 20, 50, 100$), the within-subject correlation, and the distribution of cluster sizes, including a scenario in which $m_i$ depends on the subject's random effect. Performance will be measured by true and false positive selection rates, estimation error for $\beta$, and selection stability across random subsamples of subjects [[8]](#ref-8), each under correctly specified and misspecified working correlations.

## Application and Evaluation

For an application to a real-world dataset, I will use player-tracking data from the NFL Big Data Bowl 2027 [[7]](#ref-7). Before joining the league, prospective football players attend the NFL Scouting Combine, where they undergo a week of standardized athletic tests (e.g., sprints and agility drills). The NFL has collected data on players' movements based on sensors that track their position ten times per second (10 Hz), both from the Combine drills (2023–2025) and from regular-season games for the same players.

My analysis will focus on players known as *edge rushers*: defensive linemen whose main job is to reach the quarterback quickly. Each player appears in many "passing plays," so plays act as repeated measurements within a player. The repeated outcome is a measure of how explosively the player starts on each passing play ("burst"), such as the distance he covers in the first second after the play begins, computed from game tracking.

The penalized candidate covariates will be movement features computed from Combine tracking, describing:

- How quickly the player builds speed in the 40-yard (37 m) sprint, summarized by the shape of his acceleration curve.
- How sharply he stops and restarts in the short shuttle, an agility drill in which he sprints 5 yards, reverses, sprints 10 yards, reverses again and sprints 5 yards.
- How quickly he moves on his first step in position-specific drills.

The following will be left unpenalized: standard Combine results (official drill times and body weight), draft position, and the context of each play. This structure has many plays per player and covariates that are constant within player, matching the simulation setting.

The analysis will address three questions:

1. Do the Combine tracking features predict in-game burst better than the standard Combine times and draft position that teams already use? This will be assessed by cross-validation holding out all plays from a given player together.
2. Which features are selected consistently when the analysis is repeated on resamples of players?
3. How sensitive are the results to the working correlation, and to the fact that better players are kept on the field for more plays (informative cluster size)?

As a secondary step, I will relate in-game burst to whether the player pressures the quarterback on a play (hurries, hits or tackles him before he can throw), using a binary GEE.

Although this dataset comes from the NFL, the statistical approach is directly relevant to public health: A single standardized movement assessment (e.g., a gait or balance test at a clinic visit) can yield many candidate features, measured once per person. Wearable sensors can then record repeated real-world outcomes for that person over the following months. Cluster size is often informative in this setting, too, as people in worse health may wear devices less or drop out sooner.

## Code

Run everything from the repository root.

| File | What it does |
|---|---|
| `analysis/data.R` | Raw competition files → `output/analysis_sets.rds` (pass rush and receivers) |
| `analysis/functions.R` | All functions: PGEE following Wang, Zhou and Qu (2012), CV, and the per-data-set analysis |
| `analysis/run.R` | `Rscript analysis/run.R receivers` (or `pass_rush`): GEE, PGEE, LASSO → `output/<set>_results.csv` |
| `analysis/figures.R` | All figures → `figures/` |
| `analysis/sim_wang.R` | Reproduction of the paper's Example 1 (cluster: `slurm/sim_wang.sbatch`) |
| `analysis/sim_talent.R` | Informative cluster size simulation (cluster: `slurm/sim_talent.sbatch`) |

`archive/` holds earlier exploratory scripts (including `pgee_fast.R`); they are not part of the analysis and may not run as they are.

## Data

The data are not included in this repository. Download them from the [NFL Big Data Bowl 2027 competition page](https://www.kaggle.com/competitions/nfl-big-data-bowl-2027) and place the CSV files in `nfl-big-data-bowl-2027/` at the repository root.

Using the Kaggle CLI:

```
#!/bin/bash
kaggle competitions download -c nfl-big-data-bowl-2027
```

## References

1. <a id="ref-1"></a>J. Fan and R. Li. Variable selection via nonconcave penalized likelihood and its oracle properties. *Journal of the American Statistical Association*, 96(456):1348–1360, 2001.
2. <a id="ref-2"></a>J. Friedman, T. Hastie, and R. Tibshirani. Regularization paths for generalized linear models via coordinate descent. *Journal of Statistical Software*, 33(1):1–22, 2010.
3. <a id="ref-3"></a>U. Halekoh, S. Højsgaard, and J. Yan. The R package geepack for generalized estimating equations. *Journal of Statistical Software*, 15(2):1–11, 2006.
4. <a id="ref-4"></a>E. B. Hoffman, P. K. Sen, and C. R. Weinberg. Within-cluster resampling. *Biometrika*, 88(4):1121–1134, 2001.
5. <a id="ref-5"></a>G. Inan and L. Wang. PGEE: An R package for analysis of longitudinal data with high-dimensional covariates. *The R Journal*, 9(1):393–402, 2017.
6. <a id="ref-6"></a>K.-Y. Liang and S. L. Zeger. Longitudinal data analysis using generalized linear models. *Biometrika*, 73(1):13–22, 1986.
7. <a id="ref-7"></a>M. Lopez, A. Blake, T. Bliss, A. Howard, and P. Mooney. NFL Big Data Bowl 2027. Kaggle, 2026. <https://www.kaggle.com/competitions/nfl-big-data-bowl-2027>.
8. <a id="ref-8"></a>N. Meinshausen and P. Bühlmann. Stability selection. *Journal of the Royal Statistical Society: Series B*, 72(4):417–473, 2010.
9. <a id="ref-9"></a>R. Tibshirani. Regression shrinkage and selection via the lasso. *Journal of the Royal Statistical Society: Series B*, 58(1):267–288, 1996.
10. <a id="ref-10"></a>M. Ueki. A note on automatic variable selection using smooth-threshold estimating equations. *Biometrika*, 96(4):1005–1011, 2009.
11. <a id="ref-11"></a>L. Wang, J. Zhou, and A. Qu. Penalized generalized estimating equations for high-dimensional longitudinal data analysis. *Biometrics*, 68(2):353–360, 2012.
12. <a id="ref-12"></a>J. M. Williamson, S. Datta, and G. A. Satten. Marginal analyses of clustered data when cluster size is informative. *Biometrics*, 59(1):36–42, 2003.
