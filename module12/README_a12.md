# BIOT 6900 · Module 12

Sean Cox

This assignment adapts the graded clinical-trial analysis to colon cancer using the public `survival::colon` cohort. The default endpoint is death (overall survival); recurrence can be selected instead. The cohort has three randomized arms: observation, levamisole, and levamisole plus 5-FU. Since the repository does not include a matched per-patient molecular signature, the notebook uses a clearly labeled clinical-covariate stand-in score based on age, lymph-node count, differentiation, and tumor extent. It is not a molecular signature from Parts I-II.

## Data and run notes

- The cohort CSV is downloaded from [Rdatasets](https://vincentarelbundock.github.io/Rdatasets/csv/survival/colon.csv). A network connection is needed on a fresh run.
- Part E queries ClinicalTrials.gov for colon-cancer trials and caches the results in `ctgov_cache_colon_cancer.csv`.
- The death endpoint and analyses through Part E were previously tested. Saved data-dependent outputs were cleared to avoid showing stale breast-cancer results.
