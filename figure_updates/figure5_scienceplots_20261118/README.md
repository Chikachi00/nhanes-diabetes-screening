# Figure 5 reproducibility supplement

This module renders the current four-panel Figure 5 from frozen aggregate CSV exports. It does not refit a model or alter any statistical results.

Install `code/requirements.txt`, then run `python code/make_figure5.py` from this directory. Production and labelled review variants are exported as RGB PNG, LZW TIFF, PDF and SVG. To independently replay the archived interval calculations after extracting Data Sheet 2, run `python code/verify_figure5.py PATH_TO_EXTRACTED_DATA_SHEET_2_ROOT`.

SciencePlots 2.2.2, science + no-latex; source: https://github.com/garrettj403/SciencePlots . The repository MIT licence applies to this source-code supplement. Statistical comparisons and the 96-contrast family are unchanged.
