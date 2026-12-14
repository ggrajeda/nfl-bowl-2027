# Exploratory notes

Results from exploratory runs that are not (yet) part of the main analysis. Numbers come from the `explore_*.R` scripts in this directory; outcomes and covariates are in SD units unless stated.

## Receiver top speed and the forty-yard dash (2026-12-07)

Script: `explore_followup.R` (reduced feature set), screen in `explore_screen.R` with `NO_TIMES=1`.

- Cohort: 63 receivers with forty-yard tracking, position drills and at least 50 routes; 3,776 routes after capping at 60 per player for PGEE speed.
- Outcome: peak speed on the route, from game tracking.
- Unpenalized: route type (go / deep / short), slot, down and distance, man coverage, weight, height, log draft pick. The official forty and ten-yard split are **not** in the baseline.
- Penalized: 23 Combine tracking features (11 forty-yard, 6 go-route drill, 6 gauntlet).

| Method | Features kept | Leading features |
|---|---|---|
| PGEE, exchangeable | 4 of 23 | flying-20 time (−0.039, z = −3.3), peak forty speed (+0.006, z = 3.7), peak forty acceleration, go-drill peak speed |
| PGEE, independence | 5 of 23 | flying-20 time (−0.058, z = −3.5), peak forty acceleration (−0.029), go-drill peak speed (+0.018) |
| Unpenalized GEE, exchangeable | 4 of 23 with \|z\| > 1.96 | largest coefficient 0.85, unstable because the forty-yard features are collinear |

Reading: PGEE isolates the top-end segment of the dash (20 to 40 yards), not the start, as what carries over to in-game route speed.

Caveats:

- With the official forty and ten-yard split in the baseline, no tracking feature survives false-discovery correction, so this is the tracking data rediscovering the stopwatch.
- Cross-validation chose the largest penalty on the grid (0.60); the grid needs extending.
- PGEE z-values are computed after selection and are optimistic.
- Missing drill features were median-imputed.
- A PGEE fit with all 83 receiver features failed numerically (`svd` error), so there is no full-feature result.

## Player-level screen: Combine tracking features vs standard numbers (2026-12-07)

Script: `explore_screen.R`; table in `output/explore_screen.csv`.

- 18 outcome-by-position combinations (defensive line, receivers, defensive backs, offensive line), 40 to 63 players each.
- Baseline of weight, height, official forty, ten-yard split and draft pick explains about half of between-player variance in defensive-line burst (cross-validated R² about 0.40), almost all through weight.
- Adding a LASSO over the tracking features never improves player-grouped cross-validated prediction (gain zero or negative in all 18).
- Defensive-back cushion varies between players (context-adjusted share 0.14) but no Combine measure predicts it.
