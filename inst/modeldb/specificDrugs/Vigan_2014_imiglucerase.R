Vigan_2014_imiglucerase <- function() {
  description <- "Joint pathophysiological model of four blood biomarkers (serum ferritin, plasma chitotriosidase activity, hemoglobin and platelet count) in Gaucher disease patients from the French Gaucher Disease Registry on enzyme replacement therapy (alglucerase, then imiglucerase). Each biomarker moves exponentially from its pre-treatment baseline C0 towards an on-therapy steady state C0 * r at one normalization rate constant k shared by all four biomarkers (half-life 0.5 years), with log-normal IIV on every baseline, ratio and on k, proportional residual error per biomarker, and age < 15 years at ERT initiation, sex and prior splenectomy as multiplicative covariates on the baselines and ratios. No dose or drug-concentration term: dose was tested and not retained."
  reference <- "Vigan M, Stirnemann J, Caillaud C, Froissart R, Boutten A, Fantin B, Belmatoug N, Mentre F. Modeling changes in biomarkers in Gaucher disease patients receiving enzyme replacement therapy using a pathophysiological model. Orphanet J Rare Dis. 2014;9:95. doi:10.1186/1750-1172-9-95"
  vignette <- "Vigan_2014_imiglucerase"
  units <- list(
    time = "year",
    dosing = "(no dose events; time is the time since initiation of enzyme replacement therapy)",
    concentration = "ferritin ug/L; chitotriosidase activity nmol/h/mL; hemoglobin g/dL; platelet count 1/mm^3"
  )

  # Ferritin and chitotriosidase are this paper's own biomarker states (as in
  # Brossard_2025_emapalumab for ferritin); hb and PLT are registered outputs.
  paper_specific_compartments <- c("ferritin", "chitotriosidase")

  covariateData <- list(
    AGE = list(
      description = "Age at initiation of enzyme replacement therapy",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Used only through the binary threshold age_lt15 <- (AGE < 15) of Vigan 2014 Table 4 ('<15 indicates patients under 15 years of age'). Supply the age at ERT initiation and hold it constant within a subject: the paper's covariate is time-fixed at the start of therapy, so a time-varying age column would switch a child's baselines when the child turns 15.",
      source_name = "age at initiation of ERT (< 15 years)"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female)",
      notes = "Vigan 2014 Table 4 estimates the effect of male sex ('man indicates the covariate sex') relative to women. To keep the female-reference typical values of Table 4 (C0H = 11.6 g/dL, rF = 0.3), the effects are applied in model() as exp(cov_sex_* * (1 - SEXF)), so SEXF = 1 gives factor 1 and SEXF = 0 the printed male multipliers.",
      source_name = "sex (man)"
    ),
    PRIOR_SPLEN = list(
      description = "Splenectomy before initiation of enzyme replacement therapy, 1 = splenectomized, 0 = spleen intact",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (spleen intact)",
      notes = "Vigan 2014 Table 1 'Splenectomy at initiation of ERT' (61 of 233 patients, 26.2%). Time-fixed per subject.",
      source_name = "splen"
    )
  )

  covariatesDataExcluded <- list(
    GENOTYPE_N370S_HOMO = list(
      description = "GBA genotype N370S/N370S versus other genotypes",
      units = "(binary)",
      type = "binary",
      notes = "Tested in the single-biomarker models (Methods; Table 1: 26 of 194 genotyped patients N370S/N370S) and not retained: 'Genotype and dose had no significant impact on the parameters'."
    ),
    DOSE_IMIGLUCERASE_IU_KG_MONTH = list(
      description = "ERT dose at initiation and average dose in the third year, in three classes (< 90, 90-120, > 120 IU/kg/month)",
      units = "IU/kg/month",
      type = "categorical",
      notes = "Tested in the single-biomarker models and not retained ('Genotype and dose had no significant impact on the parameters'), so the packaged model has no dose term."
    )
  )

  compartmentData <- list(
    ferritin = list(analyte = "ferritin", units = "ug/L", specimen = "serum", verified = TRUE),
    chitotriosidase = list(analyte = "chitotriosidase", units = "nmol/h/mL", specimen = "plasma", verified = FALSE),
    hb = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    PLT = list(analyte = "platelets", units = "1/mm^3", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 197L,
    n_studies = 1L,
    age_range = "1.0-76.0 years at ERT initiation (233 registry patients)",
    age_median = "34.3 years at ERT initiation",
    sex_female_pct = 50.6,
    disease_state = "Gaucher disease (226 type 1, 7 type 3) on enzyme replacement therapy",
    dose_range = "alglucerase (1991-1996) then imiglucerase; median initial dose 120 IU/kg/month (range 28-240)",
    regions = "France (French Gaucher Disease Registry)",
    notes = "Vigan 2014 Table 1 and Results 'Patient characteristics': 233 registry patients with a visit in 2009-2010; 197 contributed to the joint four-biomarker model (Table 3 title). 41 (17.6%) were under 15 years at ERT initiation and 61 (26.2%) had a splenectomy before ERT. Biomarker data: 129 / 142 / 191 / 191 patients and 586 / 596 / 1287 / 1336 observations for ferritin / chitotriosidase / hemoglobin / platelets. Median follow-up on ERT 9 (0-19) years."
  )

  paper_specific_parameters <- c(
    "lratio_ss_ferritin",
    "lratio_ss_chitotriosidase",
    "lratio_ss_hb",
    "lratio_ss_plt",
    "lk_norm"
  )

  ini({
    # Baselines at ERT initiation, reference subject: woman, >= 15 years at ERT
    # initiation, spleen intact (Table 4, final joint model with covariates)
    lrbase_ferritin <- log(603); label("Baseline serum ferritin at ERT initiation C0F (ug/L)") # Table 4 'C0F (ug/L)' = 603 (RSE 9%)
    lrbase_chitotriosidase <- log(8140); label("Baseline plasma chitotriosidase activity at ERT initiation C0C (nmol/h/mL)") # Table 4 'C0C (nmol/h.mL)' = 8140 (RSE 12%)
    lrbase_hb <- log(11.6); label("Baseline hemoglobin at ERT initiation C0H (g/dL)") # Table 4 'C0H (g/dL)' = 11.6 (RSE 1%)
    lrbase_plt <- log(68400); label("Baseline platelet count at ERT initiation C0P (1/mm^3)") # Table 4 'C0P (/mm3)' = 68400 (RSE 4%)

    # Steady-state-to-baseline ratios under ERT ('r amplitude of variation')
    lratio_ss_ferritin <- log(0.3); label("Steady-state-to-baseline ratio of ferritin under ERT rF (unitless)") # Table 4 'rF' = 0.3 (RSE 13%)
    lratio_ss_chitotriosidase <- log(0.1); label("Steady-state-to-baseline ratio of chitotriosidase under ERT rC (unitless)") # Table 4 'rC' = 0.1 (RSE 14%)
    lratio_ss_hb <- log(1.2); label("Steady-state-to-baseline ratio of hemoglobin under ERT rH (unitless)") # Table 4 'rH' = 1.2 (RSE 1%)
    lratio_ss_plt <- log(2.2); label("Steady-state-to-baseline ratio of platelet count under ERT rP (unitless)") # Table 4 'rP' = 2.2 (RSE 4%)

    # Normalization rate constant, shared by all four biomarkers
    lk_norm <- log(1.4); label("Rate constant of biomarker normalization during ERT k (1/year)") # Table 4 'k (years-1)' = 1.4 (RSE 11%)

    # Covariate effects: Table 4 prints exp(beta); the log of the printed
    # multiplier is stored, applied as exp(cov * indicator)
    cov_prior_splen_rbase_ferritin <- log(1.9); label("Log multiplier of prior splenectomy on C0F (unitless)") # Table 4 C0F 'exp(beta_splen)' = 1.9 (RSE 24%, p = 1e-6)
    cov_age_lt15_rbase_ferritin <- log(0.3); label("Log multiplier of age < 15 years at ERT initiation on C0F (unitless)") # Table 4 C0F 'exp(beta_<15)' = 0.3 (RSE 14%, p < 1e-10)
    cov_sex_rbase_hb <- log(1.1); label("Log multiplier of male sex on C0H; applied as (1 - SEXF) (unitless)") # Table 4 C0H 'exp(beta_man)' = 1.1 (RSE 40%, p = 0.01)
    cov_age_lt15_rbase_hb <- log(0.9); label("Log multiplier of age < 15 years at ERT initiation on C0H (unitless)") # Table 4 C0H 'exp(beta_<15)' = 0.9 (RSE 19%, p = 1e-8)
    cov_prior_splen_rbase_plt <- log(2.7); label("Log multiplier of prior splenectomy on C0P (unitless)") # Table 4 C0P 'exp(beta_splen)' = 2.7 (RSE 8%, p < 1e-10)
    cov_age_lt15_rbase_plt <- log(1.4); label("Log multiplier of age < 15 years at ERT initiation on C0P (unitless)") # Table 4 C0P 'exp(beta_<15)' = 1.4 (RSE 24%, p = 1e-6)
    cov_prior_splen_ratio_ss_ferritin <- log(0.5); label("Log multiplier of prior splenectomy on rF (unitless)") # Table 4 rF 'exp(beta_splen)' = 0.5 (RSE 29%, p = 0.0005)
    cov_sex_ratio_ss_ferritin <- log(1.7); label("Log multiplier of male sex on rF; applied as (1 - SEXF) (unitless)") # Table 4 rF 'exp(beta_man)' = 1.7 (RSE 32%, p = 0.002)
    cov_prior_splen_ratio_ss_hb <- log(0.9); label("Log multiplier of prior splenectomy on rH (unitless)") # Table 4 rH 'exp(beta_splen)' = 0.9 (RSE 25%, p = 1e-5)
    cov_prior_splen_ratio_ss_plt <- log(0.7); label("Log multiplier of prior splenectomy on rP (unitless)") # Table 4 rP 'exp(beta_splen)' = 0.7 (RSE 19%, p = 1e-8)

    # IIV: Table 4 prints the Monolix omega (SD of the log-normal random
    # effect) times 100; variance = (omega / 100)^2. No correlations retained.
    etalrbase_ferritin ~ 0.3969 # Table 4 'omega_C0F' = 63 -> 0.63^2
    etalrbase_chitotriosidase ~ 1.4884 # Table 4 'omega_C0C' = 122 -> 1.22^2
    etalrbase_hb ~ 0.0144 # Table 4 'omega_C0H' = 12 -> 0.12^2
    etalrbase_plt ~ 0.16 # Table 4 'omega_C0P' = 40 -> 0.40^2
    etalratio_ss_ferritin ~ 0.49 # Table 4 'omega_rF' = 70 -> 0.70^2
    etalratio_ss_chitotriosidase ~ 1.2769 # Table 4 'omega_rC' = 113 -> 1.13^2
    etalratio_ss_hb ~ 0.0081 # Table 4 'omega_rH' = 9 -> 0.09^2
    etalratio_ss_plt ~ 0.0961 # Table 4 'omega_rP' = 31 -> 0.31^2
    etalk_norm ~ 0.9409 # Table 4 'omega_k' = 97 -> 0.97^2

    # Proportional residual error, printed as sigma x 100
    propSd_ferritin <- 0.29; label("Proportional residual error on ferritin (fraction)") # Table 4 'sigma_F' = 29
    propSd_chitotriosidase <- 0.61; label("Proportional residual error on chitotriosidase (fraction)") # Table 4 'sigma_C' = 61
    propSd_hb <- 0.07; label("Proportional residual error on hemoglobin (fraction)") # Table 4 'sigma_H' = 7
    propSd_PLT <- 0.20; label("Proportional residual error on platelet count (fraction)") # Table 4 'sigma_P' = 20
  })

  model({
    # Covariate indicators (Table 4: reference = woman, >= 15 years, spleen intact)
    age_lt15 <- (AGE < 15)
    sex_male <- 1 - SEXF

    # Individual baselines at ERT initiation
    rbase_ferritin <- exp(lrbase_ferritin + etalrbase_ferritin + cov_prior_splen_rbase_ferritin * PRIOR_SPLEN + cov_age_lt15_rbase_ferritin * age_lt15)
    rbase_chitotriosidase <- exp(lrbase_chitotriosidase + etalrbase_chitotriosidase)
    rbase_hb <- exp(lrbase_hb + etalrbase_hb + cov_sex_rbase_hb * sex_male + cov_age_lt15_rbase_hb * age_lt15)
    rbase_plt <- exp(lrbase_plt + etalrbase_plt + cov_prior_splen_rbase_plt * PRIOR_SPLEN + cov_age_lt15_rbase_plt * age_lt15)

    # Individual steady-state-to-baseline ratios under ERT
    ratio_ss_ferritin <- exp(lratio_ss_ferritin + etalratio_ss_ferritin + cov_prior_splen_ratio_ss_ferritin * PRIOR_SPLEN + cov_sex_ratio_ss_ferritin * sex_male)
    ratio_ss_chitotriosidase <- exp(lratio_ss_chitotriosidase + etalratio_ss_chitotriosidase)
    ratio_ss_hb <- exp(lratio_ss_hb + etalratio_ss_hb + cov_prior_splen_ratio_ss_hb * PRIOR_SPLEN)
    ratio_ss_plt <- exp(lratio_ss_plt + etalratio_ss_plt + cov_prior_splen_ratio_ss_plt * PRIOR_SPLEN)

    # One normalization rate per subject, shared by the four biomarkers
    k_norm <- exp(lk_norm + etalk_norm)

    # Additional file 1: dC/dt = R(t) - lambda * C with substrate production
    # R(t) = R_T + (R_0 - R_T) exp(-k t); for lambda >> k the biomarker tracks
    # its production, C(t) = C0 * (r + (1 - r) * exp(-k * t)), which is the
    # solution of the first-order ODEs below from C(0) = C0. Time 0 is ERT
    # initiation; before it each biomarker stays at C0.
    ferritin(0) <- rbase_ferritin
    chitotriosidase(0) <- rbase_chitotriosidase
    hb(0) <- rbase_hb
    PLT(0) <- rbase_plt
    d/dt(ferritin) <- k_norm * (rbase_ferritin * ratio_ss_ferritin - ferritin)
    d/dt(chitotriosidase) <- k_norm * (rbase_chitotriosidase * ratio_ss_chitotriosidase - chitotriosidase)
    d/dt(hb) <- k_norm * (rbase_hb * ratio_ss_hb - hb)
    d/dt(PLT) <- k_norm * (rbase_plt * ratio_ss_plt - PLT)

    ferritin ~ prop(propSd_ferritin)
    chitotriosidase ~ prop(propSd_chitotriosidase)
    hb ~ prop(propSd_hb)
    PLT ~ prop(propSd_PLT)
  })
}
