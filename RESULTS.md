# Initial Results: Penalized GEE on Play-Level NFL Tracking Data

These are exploratory results, not final. Code is in `analysis/`; per-setting coefficient tables are in `output/explore_pgee_full_set{1..4}.csv`.

## What we are trying to measure

Each NFL player in the data appears in hundreds of plays, and sensors record his position ten times per second on every play. We treat **players as clusters and plays as repeated measurements**, and ask: out of several dozen candidate covariates describing a play, which ones are associated with how the play goes for that player?

Penalized GEE (PGEE; Wang, Zhou and Qu 2012) is the tool: a marginal model fit by estimating equations with a SCAD penalty, so it selects covariates while allowing for correlation among a player's plays. We compare it with unpenalized GEE (no selection) and the LASSO (selection, ignores clustering).

We look at four outcomes, each for one group of players. All are on passing plays, where the quarterback tries to throw the ball before defenders reach him.

| Setting | Players | Outcome | Type |
|---|---|---|---|
| 1. Pass-rush pressure | Defensive linemen, who try to reach the quarterback | Whether the player pressured the quarterback on the play (10.5% of plays) | Binary |
| 2. Get-off time | Defensive linemen | Seconds the player takes to get moving once the play starts (lower is faster) | Continuous |
| 3. Receiver separation | Wide receivers, who run a pattern (a "route") to get open for a catch | Distance in yards to the nearest defender when the ball is thrown | Continuous |
| 4. Pressure allowed | Offensive linemen, who block the defensive linemen | Model-based probability (supplied with the data) that the blocker gives up a pressure | Continuous |

## Design decisions

**Cohort.** Players with at least 50 eligible plays across the 2023–2025 seasons; plays cancelled by a penalty are dropped. This gives 70–85 players and 25,000–48,000 plays per setting.

**Model.** Logit link for the binary outcome, identity otherwise. Independence and exchangeable working correlations are both fit. All covariates are standardized, and continuous outcomes are in SD units, so coefficients are per SD.

**Estimator.** The `PGEE` R package was too slow for clusters this large, so fits use our own solver (`analysis/pgee_fast.R`) running the same iterative algorithm. One deliberate change: the penalty is multiplied by the number of plays, not the number of players, because otherwise covariates that vary within player are barely penalized when clusters are large.

**Tuning.** The penalty level is chosen by 5-fold cross-validation with whole players held out, using the one-standard-error rule (the largest penalty within one SE of the best).

**Stability.** Each fit is repeated on 50 random half-samples of players; a covariate is called stable if it is selected in at least 80% of them.

**Covariates.** One position indicator per setting is left unpenalized. Everything else is a penalized candidate:

| Group | Covariates | Settings |
|---|---|---|
| Player (constant within cluster) | Body weight, height, log of draft position (how early teams chose him) | All |
| Early movement, from tracking | Speed at the start of the play; distance covered in 0–0.5 s, 0.5–1.0 s and 1.0–1.5 s; time to move one yard; peak acceleration in the first second | 1, 3, 4 (setting 3 omits time to move one yard) |
| Down and distance | Which of the offense's four attempts (downs) this is; yards needed to earn a new set of downs, plus an indicator for 8 or more | All |
| Field and clock | Yards from the end zone, plus an indicator for 20 or fewer; quarter; final two minutes of a half; minutes left in the quarter | All |
| Game state | Home team; score difference; pre-play win probability; expected points for the offense | All |
| Workload and experience | Player's play count in the game so far; week of season; years in the league | All |
| Offensive formation | How the offense lines up: four formation indicators and three receiver-layout indicators | All |
| Defensive coverage scheme | Man-to-man vs zone, and four specific scheme indicators | 1, 2, 3 |
| Setting-specific | Get-off time (1); route type in eight categories, defender's starting distance from the receiver, receiver already moving at the start, time until the throw, peak speed before the throw (3); time the quarterback holds the ball, number of rushers the blocker faces (4) | as noted |

Total penalized candidates: 41, 34, 51 and 37 for settings 1–4.

## Results

Counts below are for the exchangeable working correlation; independence differs by at most three covariates.

| Setting | Players / plays | Candidates | GEE with \|z\| > 1.96 | PGEE keeps | Stable | LASSO keeps |
|---|---|---|---|---|---|---|
| 1. Pass-rush pressure | 76 / 25,645 | 41 | 14 | 1 | 1 | 1 |
| 2. Get-off time | 76 / 25,700 | 34 | 20 | 11 | 8 | 12 |
| 3. Receiver separation | 85 / 31,801 | 51 | 28 | 16 | 15 | 28 |
| 4. Pressure allowed | 70 / 47,570 | 37 | 16 | 8 | 7 | 11 |

**1. Pass-rush pressure: one covariate out of 41.** PGEE keeps only the distance the rusher covers between 1.0 and 1.5 s after the play starts (0.54 log-odds per SD; selected in 90% of half-samples). Unpenalized GEE flags 14 covariates, including the two earlier half-second distances with large opposite signs, a symptom of collinearity. The LASSO picks the same covariate but shrinks it to 0.19; SCAD is designed to avoid that bias.

**2. Get-off time: situation matters, and the working correlation matters for player-level covariates.** Linemen start faster against the two formations that signal a pass (−0.36 and −0.28 SD), on third down (−0.06), and late in halves and games. Heavier players are slower (+0.16 SD per SD of weight). Weight is the only player-level covariate kept, and its stability depends on the working correlation: selected in 100% of half-samples under independence but 50% under exchangeable.

**3. Receiver separation: selection matches football knowledge.** The stable set is the route type, the defender's starting distance (+0.22), man-to-man coverage (−0.22), two coverage schemes, proximity to the end zone, and whether the receiver was already moving. PGEE keeps 16 covariates where the LASSO keeps 28. This setting is a sanity check more than a finding.

**4. Pressure allowed: the same time window appears on the other side.** The stable set is how long the quarterback holds the ball (+0.38), the two pass-signalling formations, the number of rushers faced, third down, expected points, and the blocker's distance covered between 1.0 and 1.5 s (+0.11). A blocker moving a lot in that window is usually being pushed backward.

Taken together, settings 1 and 4 suggest that the 1.0–1.5 s window after the play starts carries the early-movement signal for pressure on the quarterback, from both the rusher's and the blocker's side.

## Caveats

- **Sparsity depends on the tuning rule.** At the cross-validation minimum PGEE keeps 24–30 covariates per setting; the cross-validation curve is flat, so the one-standard-error rule drives the sparse answers.
- **The solver is only partly validated.** With no penalty it reproduces `geepack` exactly. With a penalty it agreed with the `PGEE` package to about 0.02–0.03 on a subsample where neither had fully converged.
- **Within-player correlation is small** (estimated exchangeable correlation 0.001–0.03), so the working correlation changes little except for player-level covariates.
- **These are associations.** Some covariates, such as how long the quarterback holds the ball, are partly consequences of the outcome.
- **No simulation yet.** Selection accuracy on this design (few clusters, very large and unequal cluster sizes) has not been checked against known truth.

