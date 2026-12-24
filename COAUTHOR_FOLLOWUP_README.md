# Focused coauthor follow-up (December 2026)

All fits use the frozen canonical through-2019 inputs; original model files and outputs are untouched. The alternate age calibration is equal total calibration weight per island as well as per individual; the primary calibration remains equal-individual. A new data-prep copy isolates parallel audit files. Calendar matrices are realigned if the alternate calibration changes the model time origin, and density-window eligibility is recomputed for that variant.

Models: NO_MNA (no birth-MNA association); FEED_DETECTION (site-year feeding in detection and mortality); FEED_RATE (high feeding changes the log Gompertz slope, in addition to age-10 hazard); FEED_SEX (feeding-by-sex interaction on age-10 log hazard, slopes unchanged by feeding); TAXON (figginsi vs inornata on age-10 hazard and rate); AGE_SITE (alternative age calibration).
Optional FEED_RATE_DETECTION estimates both feeding effects; TAXON_SEX adds sex-by-taxon coefficient interactions. Decide on these after inspecting exposure and age support and initial fits, not by significance.
All are observational associations. In FEED_RATE the exact hazard during calendar year y is
h(a,y)=a10*exp(betaFeed*F_y + betaMatthew*M_y + sitePeriodSlope*period_y + b*exp(betaFeedRate*F_y)*(a-10)).
Thus exp(betaFeedRate) is the conditional Gompertz rate ratio; the provisioning hazard ratio is age-dependent. This does not identify cumulative lifetime exposure or physiological ageing. The rate ratio is shared across sexes; FEED_SEX is a separate test of relative feeding hazard by sex.

## Commands
From ~/Iguanas after git pull:
`bash run_coauthor_followups.sh audit` tests the distribution and reconstructs coverage before any fit.
`bash run_coauthor_followups.sh` runs six models (three long chains per model sequentially); smoke tests first; stops on any failure; retains existing production chain files. Specify one or multiple variant names to choose order. No canonical outputs changed.
`Rscript 64_Coauthor_Synthesis.R` synthesises all available combined new fits and the original primary.
`bash run_coauthor_ppc.sh` runs known-age and expanded resolved-sex PPCs for primary, detection and rate fits; choose variants explicitly if desired. The expanded set includes inferred-age histories conditional on birth windows but excludes latent sex. Site and feeding-state counts are not detection probabilities.
The launcher's three chains run on a single node; no duplicate launch from other nodes. Use the status logs and check Rhat, ESS, and credible intervals, not merely successful completion. PPCs remain conditional on observed study entry and monitoring design. Population histories are descriptive only, neither abundance nor recruitment estimates.

The source was inspected and shell syntax checked in the editing environment; R/NIMBLE runtime testing and production fits must be done on the analysis server.
