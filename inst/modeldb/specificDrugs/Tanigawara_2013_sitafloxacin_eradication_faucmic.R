Tanigawara_2013_sitafloxacin_eradication_faucmic <- function() {
  description <- paste(
    "Static landmark logistic exposure-response model for bacteriological",
    "eradication with oral sitafloxacin 50 or 100 mg twice daily in Japanese",
    "patients with community-acquired respiratory tract infection (Tanigawara",
    "2013, 91 strains from 74 patients). The probability of eradication is",
    "expit(logit_ref + cov_faucmic_eradication x fAUC0-24/MIC / 10), where",
    "fAUC0-24/MIC = fu x AUC_SITAFLOXACIN / MIC with fu = 0.388. There is no",
    "PK layer: the total steady-state AUC0-24 is a covariate column that can",
    "be generated from Tanigawara_2013_sitafloxacin as daily dose / individual",
    "CL/F. The slope is from the printed odds ratio; the intercept is not",
    "printed and was digitised from the fitted curve of Figure 3."
  )
  reference <- paste(
    "Tanigawara Y, Kaku M, Totsuka K, Tsuge H, Saito A. Population",
    "pharmacokinetics and pharmacodynamics of sitafloxacin in patients with",
    "community-acquired respiratory tract infections. J Infect Chemother.",
    "2013;19(5):858-866. doi:10.1007/s10156-013-0580-2"
  )
  vignette <- "Tanigawara_2013_sitafloxacin"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_SITAFLOXACIN covariate column)",
    concentration = "AUC_SITAFLOXACIN in mg*h/L and MIC in mg/L; prob_eradication is a probability (0-1)"
  )
  covariateData <- list(
    AUC_SITAFLOXACIN = list(
      description = "Steady-state total serum sitafloxacin AUC over 24 h (AUC0-24, twice the dosing-interval AUC under twice-daily dosing)",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tanigawara 2013 Methods, 'PK exposure values': the individual",
        "steady-state AUC0-24 after twice-daily dosing was estimated by the",
        "Bayesian method from the population PK model, then multiplied by the",
        "unbound fraction 0.388 to give fAUC0-24. TOTAL concentration; the",
        "model applies fu. Results: 9.38 +/- 4.24 mg*h/L at 50 mg and 17.16",
        "+/- 6.52 mg*h/L at 100 mg twice daily (mean +/- SD)."
      ),
      source_name = "AUC0-24h"
    ),
    MIC = list(
      description = "Sitafloxacin MIC against the isolated pathogen (one record per strain)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Broth microdilution (Methods, 'Bacteriological examination'). The",
        "analysis is per strain: 91 strains from 74 patients, each strain",
        "paired with its patient's exposure. Table 3 MIC range <= 0.025 to",
        "0.78 mg/L; most isolates <= 0.025 mg/L. Values reported as '<=",
        "0.025' must be supplied as a number (the paper does not say how it",
        "coded them)."
      ),
      source_name = "MIC"
    )
  )
  population <- list(
    species = "human",
    n_subjects = 74L,
    n_studies = 1L,
    n_observations = "91 binary outcome records, one per strain (82 eradicated)",
    age_range = "not reported for the PK-PD subset (20-91 years in the 212-subject PK analysis)",
    weight_range = "not reported for the PK-PD subset (33.5-95.0 kg in the PK analysis)",
    race_ethnicity = c(Japanese = 100),
    disease_state = paste(
      "Mild to moderate community-acquired respiratory tract infection",
      "(pneumonia, acute exacerbation of chronic bronchitis, acute",
      "bronchitis) with a pathogen isolated: S. pneumoniae 22, H. influenzae",
      "23, M. catarrhalis 12, S. aureus 11, M. pneumoniae 7, H.",
      "parainfluenzae 5, K. pneumoniae 4, P. aeruginosa 4 and single isolates",
      "of C. koseri, E. aerogenes and A. calcoaceticus (Table 3)."
    ),
    dose_range = "50 mg (61 patients, 76 strains) or 100 mg (13 patients, 15 strains) orally twice daily for 7 days",
    regions = "Japan",
    notes = paste(
      "Tanigawara 2013 phase III PK-PD study DU6859a-44 (Table 1, Table 5).",
      "Outcome coded eradicated versus persisted/appeared (Figure 3). Table 4:",
      "2 of 8 strains eradicated at fAUC0-24/MIC < 30 and 80 of 83 at >= 30."
    )
  )
  ini({
    # Figure 3 '[Model]': fAUC0-24/MIC: bacteriological efficacy rate =
    # 1 / (1 + exp(-beta0 - beta1 x (fAUC0-24/MIC / 10))). The figure table
    # gives the odds ratio per 10 units, 1.48 (95% CI 1.19-1.83), Wald
    # chi-square 12.9, P = 0.0003, so beta1 = log(1.48).
    logit_ref <- -1.05; label("Logit of eradication at fAUC0-24/MIC = 0 (unitless)") # not printed in the paper; digitised by the maintainers from the Figure 3 fitted curve with beta1 fixed at log(1.48) (-1.04 to -1.06 by fitting scale); a free fit of the same points gives beta1 = 0.384 against the printed 0.392
    cov_aucmic_unbound_eradication <- log(1.48); label("Log-odds of eradication per 10-unit increase in fAUC0-24/MIC (unitless)") # Figure 3 table: odds ratio 1.48 (95% CI 1.19, 1.83)
    # Methods: AUC0-24 'corrected ... with unbound fraction of serum protein
    # binding (0.388)'.
    fu <- fixed(0.388); label("Unbound fraction of sitafloxacin in serum (fraction)") # Methods 'PK exposure values': unbound fraction 0.388
    # The source likelihood is Bernoulli; the placeholder additive residual
    # only satisfies rxode2's requirement for an observation declaration.
    addSd_prob_eradication <- fixed(0.001); label("Placeholder additive residual SD on the eradication probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })
  model({
    # PK/PD index: unbound AUC0-24 (mg*h/L) over MIC (mg/L), in hours.
    aucmic_unbound <- fu * AUC_SITAFLOXACIN / MIC
    logit_eradication <- logit_ref + cov_aucmic_unbound_eradication * aucmic_unbound / 10
    prob_eradication <- expit(logit_eradication)
    # Deterministic probability; sample outcomes downstream with
    # rbinom(n, 1, prob_eradication).
    prob_eradication ~ add(addSd_prob_eradication)
  })
}
