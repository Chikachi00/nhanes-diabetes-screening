# Reproducing the Frontiers analysis

## Public results

Start in a fresh clone. Use a Python 3.12 environment outside the repository. These checks require no participant records or network access after installing the packages.

~~~sh
python -m pip install -r requirements-frontiers.txt
python tools/check_release.py
python tools/check_stability.py
python analysis/stability/figure.py reproduced_frontiers
~~~

The release check verifies the public checksum manifest and the earlier aggregate analyses. The stability check compares 393 point estimates and percentile intervals with the archived estimates and 1,000 paired bootstrap draws per rule. The stability renderer supplies supplementary Figures S5–S8. Its copies of Figures 3 and 5 are historical. Use the main figure script below for the current layouts. See [the analysis notes](analysis/stability/README.md) for definitions. The US source tables are in [figures/source_data](figures/source_data).

| Question | Public files |
|---|---|
| Which rules and periods were compared? | [Pooled metrics](analysis/stability/estimates.csv), [by cycle](analysis/stability/by_cycle.csv) |
| How did training select models? | [Fit details](analysis/stability/fit_details.csv), [replicate choices](analysis/stability/choices.csv) |
| How uncertain are the estimates? | [Intervals](analysis/stability/intervals.csv), [aggregate replicates](analysis/stability/replicates.csv) |

S28 uses six outer folds, with model choice inside the training cycles. S29 reverses the periods. Both checks are exploratory. The intervals in S6 are pointwise. The blue intervals in S7b account for 96 comparisons.

## Current main figures and additional analyses

[US guideline comparison (S30)](analysis/s30_guideline_access/S30_results.csv), [Korean external validation (S31)](analysis/s31_knhanes/results.csv), and [repeated PSU K-fold cross-validation (S33)](analysis/s33_kfold/kfold_summary.csv) contain aggregate statistics. S31 applies the US equation and fixed thresholds to 2014–2018 KNHANES. The matched rule uses a newly estimated cut-off in each replicate. Uncertainty uses the supplied 79 strata and 960 PSUs. S33 runs 20 repeats of 10-fold and 5-fold PSU cross-validation in NHANES (`analysis/s33_kfold/kfold_cv.py`).

From the public repository root, with Arial or Liberation Sans available, run the following to generate six TIFF, PNG and vector PDF figures. Font and library versions can affect rendering.

~~~sh
python -m pip install numpy pandas pillow matplotlib==3.10.8
python -c "from pathlib import Path; Path('main_plots').mkdir(exist_ok=True)"
python analysis/main_figures/make_figures.py . analysis/s31_knhanes/results.csv main_plots
~~~

## Private analysis steps

Use an authorised working directory outside Git. Run the S30 script from an empty output directory, passing the merged private archive root as its argument. It writes S30_results.csv in the current directory.

For S31, register with [KDCA](https://knhanes.kdca.go.kr) and obtain the annual basic files HN14_ALL to HN18_ALL. Put the extracted SAS files in a separate local folder. Copy the validation script into a private workspace and run the following there, substituting the local path. Do not upload individual records or the source archives.

~~~sh
python -m pip install numpy pandas pyreadstat
python knhanes_validation.py --data PATH_TO_LOCAL_FILES --years 14 15 16 17 18 --out local_results --B 1000 --seed 20261226
~~~

## Full replay with companion inputs

Extract Supplementary Materials 4, 5 and 6 together in a **separate working directory**, preserving the paths. Material 4 contains the main workflow, Material 5 the supplementary analyses, and Material 6 participant-level inputs and saved model objects. Use START_HERE_SUBMISSION.md from **Material 4** for the historical main-analysis commands. The file of that name on GitHub covers the earlier PeerJ package.

To rerun the stability analyses, install the Python dependencies above, then run these commands from the extracted working directory. The first command replaces the stability outputs in that copy.

~~~sh
python analysis/stability/analysis.py 1000
python analysis/stability/check.py
python analysis/stability/figure.py reproduced_frontiers
~~~

Keep the companion files outside the public clone. The repository checksum manifest covers the public files only. The companion archive has its own manifest.
