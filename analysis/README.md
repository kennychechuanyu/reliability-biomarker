# Analysis code

Run scripts from inside `analysis/`; they use relative paths (`../results`, `../figures`, `../data`). Simulations set a seed (except the Monte Carlo simulation behind Fig 3b,c in `reliability_paradox.R`) and write cached results to `../results/`; a re-run skips any simulation whose cache already exists and rebuilds the figure from it.

## Figures

| Figure | File | Script | Cached inputs |
|---|---|---|---|
| 1 | `fig1_framework.pdf` | TikZ (`fig1_framework_src.tex`, compiled with pdflatex) | n/a (schematic, no data) |
| 2 | `fig2_nonInvertibility.pdf` | `non_invertibility.R` | self-contained (seeded) |
| 3 | `fig3_reliability_paradox.pdf` | `assemble_paradox_figures.R` | `panel_paradox_traj.rds`, `panel_paradox_icc.rds` (`reliability_paradox.R`); `variance_decomposition_improved_results.rds` (`decomposition.R`) |
| 4 | `fig4_variance_decomposition.pdf` | `assemble_paradox_figures.R` | `variance_decomposition_improved_results.rds`, `nuisance_decomposition_results.rds` (`decomposition.R`) |
| 5 | `fig5_misspecification_crossonly.pdf` | `misspecification.R` | `cross_model_recovery_results.RData` |
| 6 | `fig6_carryover_gradient.pdf` | `carryover_generalization.R` | `carryover_results.rds` |
| 7 | `fig7_design.pdf` | `design_recovery.R` | `alpha_identifiability_results.RData` |
| 8 | `fig8_empirical_anchor.pdf` | `empirical.R` | `igt_compression_results.rds` + acquisition data (`empirical.R`) |
| S1 | `suppfig1_drift_robustness.pdf` | `supplementary_analyses.R` | `drift_robustness_results.RData` |
| S2 | `suppfig2_hbayes_vs_mle.pdf` | `supplementary_analyses.R` | `hbayes_vs_mle_results.rds` |

## Additional simulations in the SI Appendix

The two SI tables report selected comparisons from the complete numerical outputs below. The other results and diagnostic plots can be inspected in the corresponding outputs.

| Analysis | Numerical output in `results/` | Script in `analysis/` |
| --- | --- | --- |
| Observation noise (Table S1) and estimation diagnostics | `noise_sensitivity_summary.csv`, `noise_sensitivity_diagnostics.rds`, `noise_sensitivity_starts.rds` | `noise_sensitivity.R`, `noise_sensitivity_diagnostics.R` |
| Response scale, volatility, and trial sequences (Table S2) | `r2_remedies_summary.csv`, `r2_remedies_p1p4.rds`, `r2_remedies_followup_*.rds` | `r2_remedies.R`, `r2_remedies_followup.R` |
| Simulated model comparison | `model_comparison_summary.csv`, `model_comparison_*.rds` | `model_comparison.R` |

Table S1 uses `sigma=5` for both populations and `sigma=0` for the `primary` population. Table S2 uses unbounded responses in `R4` for the volatility summaries and `R0` for the independent-sequence baselines. The `R5` variants `different` and `same` give the new and repeated shared sequences, respectively. In both CSVs, `primary` has fixed response traits and `secondary` has varying response traits.

## The scripts

(Figure 1, the framework schematic, is the TikZ file `figures/fig1_framework_src.tex`, not produced by these scripts.)

- `non_invertibility.R` - Fig 2, four participants whose summaries nearly coincide while their learning rates differ (self-contained, seeded).
- `reliability_paradox.R` - the test-retest simulation in which only learning rates differ; writes the Fig 3a-c panel caches.
- `decomposition.R` - slope and eight-summary variance decompositions; writes the Fig 3d / Fig 4 caches. (Slowest script: the ICC simulations take roughly an hour.)
- `assemble_paradox_figures.R` - assembles Fig 3 and Fig 4 from the caches above.
- `misspecification.R` - cross-model (Rescorla-Wagner vs Pearce-Hall) recovery; writes Fig 5.
- `carryover_generalization.R` - carry-over and generalization reliability gradient (Fig 6).
- `design_recovery.R` - design factorial recovery map (Fig 7).
- `empirical.R` - Fig 8: prepares the fear-conditioning and IGT data, relates summary distance to trajectory similarity (with a bootstrap CI and a permutation test) and draws the two scatter plots.
- `supplementary_analyses.R` - drift robustness (Supp 1) and empirical-Bayes vs MLE (Supp 2).
- `noise_sensitivity.R` - observation-noise sensitivity (Table S1): a reproduction check at the paper's noise level against the Fig 3 and Fig 4 caches, the sweep over six noise levels, a starting-value check, the figure and the table values (`noise_sensitivity_summary.csv`). Stages: `Rscript noise_sensitivity.R [repro|full|starts|figure|all]`; `all` skips stages whose cache exists. The sweep takes about an hour on 9 cores.
- `noise_sensitivity_diagnostics.R` - optimizer and out-of-range diagnostics for the full noise sweep (refits the sweep's data; about 45 minutes; skipped when `noise_sensitivity_diagnostics.rds` exists).
- `r2_remedies.R` - response scale, volatility measures and shared trial sequences (Table S2 and additional results): a reproduction check against the noise sweep at sigma = 5, then responses clipped to 0-100 (model fitted with a Gaussian and a censored likelihood), the summaries on associative strength and on the expected response without noise, a logit transformation, volatility measures, and sequences shared by all participants; an ordering check on the four Fig 2 participants; the figure and the table rows (`r2_remedies_table_rows.tex`). Stages: `Rscript r2_remedies.R [repro|full|p1p4|figure|all]`; `all` skips stages whose cache exists. About 70 minutes on 9 cores.
- `r2_remedies_followup.R` - further computations for the SI sections on the response scale, volatility and shared trial sequences: the 45 possible CS+ reinforcement histories without noise, the slope's correlation with the learning rate for several ranges of learning rates, signed correlations for the measures that need no fit, and refits of 20 replications with standard errors. Run after `r2_remedies.R`; about 7 minutes; `all` skips stages whose cache exists.
- `model_comparison.R` - the simulated model comparison of the SI Appendix: each misspecification of Problem 4 is treated as unknown, and two candidate models are fitted to the same responses with the learning rate and both response traits estimated. Rescorla-Wagner against Pearce-Hall on the Fig 5 data (after a reproduction check against the Fig 5 cache) and in the 49 designs of Fig 7; the naive model against the carry-over-aware and the generalization-aware model in the Fig 6 protocol; the eight models that cross the rule with the two processes (stage `family`), each generating responses in the Fig 6 protocol and all fitted to every second session, which gives the model BIC selects for a session and for a group, the comparison of the two rules when a process is present that no candidate includes, and the learning rate under the naive, the selected and the generating model; and a rule between the two (stage `hybrid`), fitted with both rules and with a model that contains both, with groups whose members follow different rules. For each fitted model: BIC and AIC, the residual SD, a check of one response pattern, and the recovery and reliability of the learning rate, also for the model BIC selects; the five summaries under both rules; a starting-value check; the figure and the table of all values (`model_comparison_summary.csv`). Stages: `Rscript model_comparison.R [test|fig5|rule|omitted|starts|family|hybrid|figure|all]`; `all` skips stages whose cache exists. About 230 minutes on 9 cores. Reads `cross_model_recovery_results.RData` and `alpha_identifiability_summary.csv`, so run it after `misspecification.R` and `design_recovery.R`.

## Run order

1. Run the cache-producing scripts: `reliability_paradox.R`, `decomposition.R` (and the cache-guarded sims inside `misspecification.R`, `carryover_generalization.R`, `design_recovery.R`, `supplementary_analyses.R`, `empirical.R`, `noise_sensitivity.R`, `noise_sensitivity_diagnostics.R`, `r2_remedies.R`, `r2_remedies_followup.R`, `model_comparison.R`).
2. Run the figure scripts: `non_invertibility.R`, `assemble_paradox_figures.R`, `misspecification.R`, `carryover_generalization.R`, `design_recovery.R`, `empirical.R`, `supplementary_analyses.R`. The additional diagnostic plots can be produced with `noise_sensitivity.R figure`, `r2_remedies.R figure`, and `model_comparison.R figure`.
