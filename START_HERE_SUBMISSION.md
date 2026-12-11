# Reproducing the PeerJ submission

Extract Supplemental Data S1, S2 and S3 into one directory and keep their relative paths. Run the commands below from that directory.

- Data S1 contains main analysis code, frozen parameters, aggregate outputs, archived replicate metrics and figure sources.
- Data S2 contains the supplementary analysis modules and archived results.
- Data S3 supplies the NHANES companion inputs, six public blood pressure files and saved model objects.

Use R and Python 3. The main point fit and interval replay use base R. The secondary analyses use the packages listed in `R_packages.txt`.

```sh
python -m pip install -r requirements.txt
python -m pip install -r figure_updates/figure5_scienceplots_20261118/code/requirements.txt
python -m pip install pypdf
python tools/check_release.py
Rscript reproducibility/reproduce_main.R reproduced_main
```

The default R command refits the development point model, checks the frozen cut-offs and evaluation predictions, and replays intervals from the two sets of 1,000 archived replicates. Add `--refit-all` to rerun the full-pipeline bootstrap fits. The archived initial cohort preparation source uses historical paths that need adaptation for a fresh raw-data rebuild.

For the archived S19 analysis, create an empty directory named `reproduced_cohorts`, then run:

```sh
Rscript archive/export_frozen_cohorts.R reproducibility/main_inputs/prepared.rds reproduced_cohorts
python analysis/discrimination_v7/auc_v7.py --root . --evaluation reproduced_cohorts/evaluation_2013_2018.csv
```

Use a disposable copy if rerunning scripts that overwrite neighboring outputs. For blood pressure and budget analyses, see `analysis/hypertension_budget/README.md` and `analysis/ranking_budget_stability/README.md`. Public CDC files needed by these analyses can be downloaded with `python reproducibility/download_nhanes.py raw`. Supplemental Figures S6 and S7 use the plotting entry point described in the ranking README. The broader archive is indexed in `README.md`.

Render the five separately uploaded, letter-labelled main figures as US Letter vector PDFs:

```sh
python tools/render_peerj_figures.py reproduced_peerj_figures
python figure_updates/figure5_scienceplots_20261118/code/verify_figure5.py .
```

The figure renderer uses the archived figure inputs and existing plot generators.
