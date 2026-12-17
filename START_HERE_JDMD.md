# Reproducing the JDMD manuscript

For the version of *Age and health-care access in non-laboratory diabetes screening: an NHANES audit and exploratory comparison of referral strategies* prepared for the *Journal of Diabetes & Metabolic Disorders*, use the three Online Resources supplied with the manuscript.

| File | Contents |
| --- | --- |
| Online Resource 4 (ESM_4.zip) | Main analysis code, frozen parameters, aggregate outputs, resampling records, and figure sources |
| Online Resource 5 (ESM_5.zip) | Supplementary analyses, archived results, and independent computational checks |
| Online Resource 6 (ESM_6.zip) | NHANES-derived analysis inputs, saved model objects, and public blood pressure files |

Extract all three archives into the same clean directory, preserving their relative paths. Open `START_HERE_SUBMISSION.md` from ESM_4 and run its commands from that directory. It includes package setup, archive checks, a point refit with interval replay, and the main figure export via `tools/render_main_figures.py`. These commands use the manuscript archives as supplied.

The [public repository](README.md) contains core code and aggregate results. Participant-level analysis inputs and saved model objects are in ESM_6. Original public-use survey data are available from [CDC NHANES](https://wwwn.cdc.gov/nchs/nhanes/) under the [NCHS data use agreement](https://www.cdc.gov/nchs/policy/data-user-agreement.html). The repository's MIT licence applies to the analysis source code.

For the [earlier PeerJ version](START_HERE_SUBMISSION.md), the archived guide uses the label Supplemental Data S1–S3.
