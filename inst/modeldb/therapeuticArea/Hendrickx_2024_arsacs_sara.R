Hendrickx_2024_arsacs_sara <- function() {
  description <- "Natural-history disease-progression model of the Scale for the Assessment and Rating of Ataxia (SARA) total score versus time since onset of symptoms in autosomal-recessive spastic ataxia of Charlevoix-Saguenay (ARSACS), from the ARCA registry (Hendrickx 2024). Four-parameter logistic function of time since onset with log-normal random effects on the score at onset, the progression rate and the half-progression time; men have a lower score at onset and a higher maximum score, and an age at onset of 15 years or more shortens the half-progression time. Additive residual error."
  reference <- paste(
    "Hendrickx N, Mentre F, Traschutz A, Gagnon C, Schule R, ARCA Study Group,",
    "EVIDENCE-RND consortium, Synofzik M, Comets E. Prediction of Individual",
    "Disease Progression Including Parameter Uncertainty in Rare",
    "Neurodegenerative Diseases: The Example of Autosomal-Recessive Spastic",
    "Ataxia Charlevoix Saguenay (ARSACS). AAPS J. 2024;26(3):57.",
    "doi:10.1208/s12248-024-00925-7.",
    "Correction: AAPS J. 2024;26(4):62, doi:10.1208/s12248-024-00932-8;",
    "values are from the corrected version of record.",
    "Model code: Zenodo doi:10.5281/zenodo.10958731.",
    sep = " "
  )
  vignette <- "Hendrickx_2024_arsacs_sara"
  units <- list(
    time = "year (time since onset of symptoms)",
    dosing = "n/a (no dosing)",
    concentration = "SARA points"
  )

  covariateData <- list(
    SEXF = list(
      description = "Biological sex (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female), the source reference level",
      notes = paste(
        "The source codes SEX = 0 for women (reference class) and SEX = 1 for",
        "men (Zenodo code column SEX; Results 'women (class of reference in",
        "the modelling)'). Encoded as cov_male_<param> * (1 - SEXF) so the",
        "Table II typical values and coefficients are used verbatim; no value",
        "transformation of SEXF is needed."
      ),
      source_name = "SEX"
    ),
    AGE_ONSET_GE15 = list(
      description = "Age at onset of symptoms of 15 years or more (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (age at onset < 15 years, early onset)",
      notes = paste(
        "Time-fixed. Derived from the patient- or caregiver-reported age at",
        "onset of symptoms (AOO, years) as AGE_ONSET_GE15 = as.integer(AOO >=",
        "15), matching the Zenodo code AOO_15_ = between(ONSET, 15, 100). The",
        "paper reports no difference between the 0-7 and 8-14 year AOO",
        "categories and merged them into the reference class. Missing AOO was",
        "imputed to the data-set median of 2 years (early onset)."
      ),
      source_name = "AOO_15_"
    )
  )

  covariatesDataExcluded <- list(
    BMI = list(
      description = "Body mass index at inclusion",
      units = "kg/m^2",
      type = "continuous",
      notes = "Pre-selected on S0 and k in the EBE screen but not retained by the pooled-LRT stepwise selection over the 10 multiply imputed data sets (Results, Model Selection)."
    ),
    INAS = list(
      description = "Inventory of Non-Ataxia Signs count at inclusion (0-16)",
      units = "(count)",
      type = "continuous",
      notes = "Pre-selected on k but not retained: the pooled LRT statistic D = 3.95 fell below the imputation-penalised threshold of 4.45 (Discussion). Not a registered canonical column; recorded for provenance only."
    ),
    SACS_LOF = list(
      description = "SACS genotype predicted to cause complete loss of the sacsin protein (1 = loss of function, 0 = missense)",
      units = "(binary)",
      type = "binary",
      notes = "Tested but not selected (Discussion: 82% of complete cases carry a loss-of-function mutation). Not a registered canonical column; recorded for provenance only."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 173L,
    n_studies = 1L,
    n_observations = 349L,
    age_range = "Time since onset 0 to about 65 years; median time since onset at inclusion 35 years (Q1-Q3 24-48)",
    age_onset = "Median 2 years (range 0-40); 82% 0-4 years, 10% 5-14 years, 8% 15 years or more (Table I, n = 151 with AOO recorded)",
    weight_range = NA_character_,
    bmi = "Median 24.4 kg/m^2 (range 13.6-57.1; n = 137)",
    sex_female_pct = 52,
    race_ethnicity = NA_character_,
    disease_state = "Autosomal-recessive spastic ataxia of Charlevoix-Saguenay (ARSACS, biallelic SACS variants); 82% with a loss-of-function genotype among those genotyped.",
    dose_range = "Not applicable -- natural-history disease-progression model with no drug dosing.",
    regions = "Multicentre, more than 30 centres in 15 countries (Autosomal Recessive Cerebellar Ataxia (ARCA) registry)",
    notes = "Patients enrolled in the prospective real-world ARCA registry between 2013 and 2022 (extraction January 2022). SARA scores ranged 3-40 points (median 20.5); 81 patients had one visit, 44 had two and 48 had more than two, with follow-up of 0-6 years. Covariates at inclusion from Table I."
  )

  ini({
    # Table II, final model ('With covariates' column). The individual parameter
    # is psi_i = mu_psi * exp(Cov * beta_Cov,psi + eta_psi,i) (Table II footnote,
    # Eq. 2), with women and early onset as reference classes.
    lrbase <- log(8.1)
    label("SARA score at onset of symptoms, S0, in women, SARA points (unitless)") # Table II mu_S0 = 8.1 (RSE 9%)
    lrmax_sara <- log(34.3)
    label("Maximum SARA score, Smax, in women, SARA points (unitless)") # Table II mu_Smax = 34.3 (RSE 2%)
    lkprog <- log(0.12)
    label("Disease progression rate constant, k (1/year)") # Table II mu_k = 0.12 1/yr (RSE 12%)
    lt50max <- log(38.1)
    label("Time since onset at which the score is midway between S0 and Smax, T50, for onset before 15 years (year)") # Table II mu_T50 = 38.1 yr (RSE 3%)

    cov_male_rbase <- -0.28
    label("Log-scale effect of male sex on S0 (unitless)") # Table II beta_men,S0 = -0.28 (RSE 50%)
    cov_male_rmax_sara <- 0.08
    label("Log-scale effect of male sex on Smax (unitless)") # Table II beta_men,Smax = 0.08 (RSE 38%)
    cov_age_onset_ge15_t50max <- -0.43
    label("Log-scale effect of age at onset of 15 years or more on T50 (unitless)") # Table II beta_AOO>15,T50 = -0.43 (RSE 20%)

    # Table II reports the random-effect standard deviations omega; the
    # variances below are omega^2. Diagonal Omega, no random effect on Smax.
    etalrbase ~ 0.0361 # Table II omega_S0 = 0.19 (RSE 42%); 0.19^2
    etalkprog ~ 0.3364 # Table II omega_k = 0.58 (RSE 22%); 0.58^2
    etalt50max ~ 0.0256 # Table II omega_T50 = 0.16 (RSE 11%); 0.16^2

    addSd <- 1.86
    label("Additive residual error on the SARA total score, SARA points (unitless)") # Table II sigma = 1.86 (RSE 6%)
  })

  model({
    # Model time is the time since onset of symptoms (TSO) in years, computed in
    # the source as current age minus age at onset; there is no dosing.
    tso <- t

    rbase <- exp(lrbase + cov_male_rbase * (1 - SEXF) + etalrbase)
    rmax_sara <- exp(lrmax_sara + cov_male_rmax_sara * (1 - SEXF))
    kprog <- exp(lkprog + etalkprog)
    t50max <- exp(lt50max + cov_age_onset_ge15_t50max * AGE_ONSET_GE15 + etalt50max)

    # Four-parameter logistic function, Eq. 3: f(0) = S0, f(T50) = (S0 + Smax)/2,
    # f -> Smax as TSO -> infinity. Same function as growth.log_param in the
    # Zenodo code (k is named alpha there).
    sara <- rmax_sara +
      (rbase - rmax_sara) / (1 + (exp(kprog * tso) - 1) / (exp(kprog * t50max) - 1))

    sara ~ add(addSd)
  })
}
