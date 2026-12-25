# Reproducing the Frontiers analysis

## Public results

Start in a fresh clone. Use a Python 3.12 environment outside the repository. These checks require no participant records or network access after installing the packages.

~~~sh
python -m pip install -r requirements-frontiers.txt
python tools/check_release.py
python tools/check_stability.py
python analysis/stability/figure.py reproduced_frontiers
~~~

The release check verifies the public checksum manifest and the earlier aggregate analyses. The stability check compares 393 point estimates and percentile intervals with the archived estimates and 1,000 paired bootstrap draws per rule. The renderer writes PDFs for Figures 3, 5 and S5–S8, and PNGs for Figures 3 and 5. See [the analysis notes](analysis/stability/README.md) for definitions. Figures 1, 2 and 4 are unchanged. Their source tables are in [figures/source_data](figures/source_data).

| Question | Public files |
|---|---|
| Which rules and periods were compared? | [Pooled metrics](analysis/stability/estimates.csv), [by cycle](analysis/stability/by_cycle.csv) |
| How did training select models? | [Fit details](analysis/stability/fit_details.csv), [replicate choices](analysis/stability/choices.csv) |
| How uncertain are the estimates? | [Intervals](analysis/stability/intervals.csv), [aggregate replicates](analysis/stability/replicates.csv) |

S28 uses six outer folds, with model choice inside the training cycles. S29 reverses the periods. Both checks are exploratory. The intervals in S6 are pointwise. The blue intervals in S7b account for 96 comparisons.

## Full replay with companion inputs

Extract Online Resources 4, 5 and 6 together in a **separate working directory**, preserving the paths. Resource 4 contains the main workflow, Resource 5 the supplementary analyses, and Resource 6 participant-level inputs and saved model objects. Use START_HERE_SUBMISSION.md from **Resource 4** for the historical main-analysis commands. The file of that name on GitHub covers the earlier PeerJ package.

To rerun the stability analyses, install the Python dependencies above, then run these commands from the extracted working directory. The first command replaces the stability outputs in that copy.

~~~sh
python analysis/stability/analysis.py 1000
python analysis/stability/check.py
python analysis/stability/figure.py reproduced_frontiers
~~~

Keep the companion files outside the public clone. The repository checksum manifest covers the public files only. The companion archive has its own manifest.
