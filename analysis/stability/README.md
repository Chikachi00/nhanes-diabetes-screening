# Cross-cycle analyses for S28 and S29

For the public checks and rendering commands, see the [Frontiers guide](../../START_HERE_FRONTIERS.md). The following steps require the companion inputs.

Extract all three numbered ZIP files to the same root. Run from that root with Python 3.12.14, NumPy 2.3.5, pandas 3.0.1 and ReportLab 4.4.9. Use a working copy because the commands replace the outputs in analysis/stability.

~~~
python analysis/stability/analysis.py 1000
python analysis/stability/check.py
python analysis/stability/figure.py reproduced_frontiers
~~~

The analysis reads full_base.csv, development_oof.csv, evaluation_predictions.csv and replicate_multipliers.csv under reproducibility. Archive membership identifies the original complete cases. The checks also read bootstrap_full_metrics.csv. Rerunning the 1,000 draws uses six worker processes. No new random seed is used. The renderer writes the figures to reproduced_frontiers.

estimates and by_cycle contain pooled and cycle-specific metrics. fit_details contains coefficients, training thresholds and candidate losses. choices and replicates record the inner choices and estimates across resamples. intervals gives absolute estimates or rule minus reference. All rates are percentages and all differences in rates are percentage points. The access gap is higher minus lower crude sensitivity. In the code, fixed refers to refitting the same linear specification, selected to training-only choice among three specifications. Neither the nested nor the reverse check is independent external validation.

The main point classifications matched for all 11,848 evaluation participants. The Python refit used Newton updates with an equivalent variance-weighted penalty. In forward replicate 759, one negative participant lay within 0.00000004 probability units of the R0 threshold. The referral rate differed from the original R archive by 0.00807 percentage points for R0, R1 and R4. Sensitivity and detected and missed counts per 1,000 agreed within 0.000001 across all 1,000 draws. A separate standardised IRLS implementation checks point estimates and independently recalculates interval endpoints from the archived replicate series.
