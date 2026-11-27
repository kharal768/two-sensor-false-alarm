# Exact False-Alarm Certification for Two Sensors with Switching Faults

This repository reproduces the exact-probability analyses of the paper’s constructed two-sensor monitoring campaign. It evaluates campaign false-alarm risk and detection probability, certifies risk over a switching-probability interval, and traces false alarms to the modeled fault paths.

## Installation and reproduction

Use Python 3.10 or later. The release was verified with CPython 3.12.14. The scripts use only the Python standard library, so no packages need to be installed.

Extract the archive or clone the repository and run this command from its root.

```sh
python reproduce.py
```

The model, acquisition schedules, and scenario grids are defined in the source. The command generates exact result data from these inputs without downloads, empirical data, trained models, or random seeds. It runs the tests and writes the results to `results/`. Allow a few minutes for the exact calculations. Choose a different directory with `python reproduce.py --output path/to/results`.

To render Figure 1, run `pdflatex figure_1.tex` from the generated results directory. This optional step requires a LaTeX installation with `geometry`, `lmodern`, and `xcolor`.

## Repository layout

| Path | Contents |
| --- | --- |
| `reproduce.py` | Runs tests and calculations in dependency order |
| `src/` | Campaign model, exact analyses, and LaTeX figure generator |
| `tests/` | Standard-library tests for certification and pair comparators |
| `requirements.txt` | Python interpreter and dependency information |
| `results/` | Created by the reproduction command |

## Results by script

Table numbers refer to the main paper. The prefix S identifies supplementary tables.

| Script | Use in the paper | Generated file or function |
| --- | --- | --- |
| `reproduce.py` | Entire paper and supplement | Runs the calculations and tests below |
| `src/monitor_model.py` | Sections 2–3 and Appendix A.1 | Fixed-rate exact alarm-probability recursion |
| `src/bernstein_certificate.py` | Section 4 and Supplement S2 | Switch-count coefficients, subdivision and interval certification |
| `src/certify_abc.py` | Table 1, Section 4 and Supplement S2 | `abc_certificate.json` |
| `src/check_abc_certificate.py` | Appendix A.1 and Supplement S4 | `abc_certificate_checks.json` |
| `src/certify_ab.py` | Table 1, Section 4 and Supplement S7 | `ab_certificate.json` |
| `src/threshold_and_onset.py` | Threshold-12 witness in Table 1 and onset sensitivity in Tables S5–S6 | `threshold_and_onset.json` |
| `src/pair_comparators.py` | Pair rule thresholds, risk, power, cost and delay in Appendix A.2 and Tables S7–S8 | `pair_comparators.json`, `pair_comparators.csv` |
| `src/terminal_grid.py` | Table 1 and Tables 5–6 inputs, exact switch-count contributions, and emission and schedule checks in Supplement S8 | `terminal_grid.json` |
| `src/switch_path_risk.py` | Conditional and joint risk of one-switch paths in Tables 3 and S3 | `switch_paths.json` |
| `src/calibrate_pair_controllers.py` | Hidden-chain calibration in Appendix A.2 and Supplement S6 | `pair_calibration.json` |
| `src/pooled_counts.py` | Deterministic pooling in Appendix A.4 and derivative diagnostics in Tables 2 and S1 | `pooled_counts.json` |
| `src/matched_comparison.py` | Certified brackets in Tables 1 and S2, path risks in Tables 3 and S3, operating points and rankings in Tables 5–6, and grid for Figure 1 | `matched_comparison.json` |
| `src/endpoint_diagnostics.py` | Randomized-pooling derivatives and endpoint risks in Tables S1 and S12 | `endpoint_diagnostics.json` |
| `src/plot_campaign_risk.py` | Figure 1 and its standalone LaTeX wrapper | `risk_curve.tex`, `figure_1.tex` |
| `src/compare_stopping.py` | Terminal and slot-38 AB in Appendix A.3 and Table S10 | `stopping_comparison.json` |
| `src/decision_ablation.py` | Decision-condition ablation in Tables 4 and S9 | `decision_ablation.json` |
| `src/emission_sensitivity.py` | Local parameter sensitivity in Table S13 | `emission_sensitivity.json` |
| `src/parameter_sensitivity.py` | Wider parameter sensitivity in Table S14 | `parameter_sensitivity.json` |
| `src/result_paths.py` | Output directory shared by the analyses | Directory resolution |
| `tests/test_bernstein_certificate.py` | Small-model certification tests | Test results |
| `tests/test_pair_comparators.py` | Tests of pair-indicator path enumeration and calibration in Supplement S6 | Test results |

## Reading the generated data

- Sensor states `0`, `1`, and `2` denote intact, faulty A, and faulty B. A null onset means the process remains unchanged.
- Exact fractions are stored as strings. Multiply unit-scale probabilities by 100 for tables reported in percent.
- In `matched_comparison.json`, `grid[].matched_pooled` gives randomized-pooling risk or power at the matched calibration. `ab_wins_by_onset_and_initial_state` gives the Table 6 counts in state order `0, 1, 2`.
- The `brackets` entries distinguish attained lower bounds from certified upper bounds and list the interval cover. The `curves` entries give the exact Figure 1 values.
- In `terminal_grid.json`, divide each entry in `witness_switch_mass` by the sum to obtain the share attributable to that switch count. In the timing records, sum `joint` values for grouped paths.
- For slot-38 AB, compute the no-alarm probability as one minus post-onset power minus prealarm probability.

## License and citation

The code is available under the [MIT License](LICENSE). Cite *Exact False-Alarm Certification for Two Sensors with Switching Faults* and the corresponding software record when available.

