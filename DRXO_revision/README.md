# Revision analyses (release v1.1.0)

These files were added after the held-out evaluation. **The frozen DRXO code is unchanged** (`drxo/drxo.py`, SHA-256 bb924c68…aa36bb1). Nothing here changes the algorithm. The scripts only re-analyse the existing results or re-run the frozen configuration with extra logging.

| Script | What it does | Output (in `results/`) |
|---|---|---|
| `heldout_tests.py` | Held-out CEC 2014 statistics. Rank-sum for independent codes, signed-rank for the same-engine baselines (paired by seed), Holm per comparison and over all 540 tests, Vargha–Delaney A with 95 % bootstrap CIs | `heldout_tests.json`, `S_heldout_per_function.csv` |
| `design_tests.py` | Ablation, factorial decomposition and sensitivity on the design suites, rank-sum vs signed-rank (runs matched by seed) | `design_tests.json` |
| `run_f29.py` + `drx_so_log.py` | All 75 held-out runs on CEC 2014 F29 (D = 10, 30, 50) with per-pass logging. Logging only: every run ends on its held-out value | `f29_traces_D10_D30.zip`, `f29_traces_D50.zip` (75 runs, one JSON per run), `f29_summary.json` |
| `run_cons.py` + `drx_cons.py` | Which grains are overwritten under age-based consumption and under the cyclic pointer (CEC 2017, D = 30, 2 runs per function) | `cons.json` |
| `design_runs_factorial.py` + `variants_with_factorial.py` | 2³ factorial of εc0 {3, 9} × μmax {0.55, 0.75} × c_h {0.3, 1.0} (CEC 2017, D = 30, 10 runs, design seeds) | `fac_cec17_d30.json` |
| `fac_analysis.py` | Corners vs default (signed-rank) and rank-transformed three-way ANOVA per function | `fac_results.json` |
| `fig_f29.py`, `fig_convergence_iqr.py` | Figure 2 (F29 traces) and Figure 3 (convergence with interquartile bands) | — |

Paths inside the scripts point to the original working folders. Adjust them to your checkout. The official L-SHADE CEC 2014 results and the CEC 2014 input data come from https://github.com/P-N-Suganthan/CEC2014.
