Stoddard_2023_mrna1273_nab <- function() {
  description <- "Two-stage (production then memory phase) population kinetic model of the SARS-CoV-2 pseudovirus neutralizing-antibody (nAb) ID50 titer after the second 100-ug dose of the mRNA-1273 (Moderna) COVID-19 vaccine in healthy adults (Stoddard 2023). Zero-order antibody production for an individual duration Tin after the second dose, first-order antibody elimination throughout, and the titer at the second dose as the initial condition. Coupled to the Khoury 2021 logistic-normal neutralization-protection model to give the vaccine efficacy against symptomatic (mild) and severe COVID-19, with a fold loss of neutralizing potency for immune-evading variants."
  reference <- paste(
    "Stoddard M, Yuan L, Sarkar S, Mangalaganesh S, Nolan RP, Bottino D,",
    "Hather G, Hochberg NS, White LF, Chakravarty A. Heterogeneity in",
    "Vaccinal Immunity to SARS-CoV-2 Can Be Addressed by a Personalized",
    "Booster Strategy. Vaccines (Basel). 2023;11(4):806.",
    "doi:10.3390/vaccines11040806.",
    "Protection model: Khoury DS, Cromer D, Reynaldi A, et al. Neutralizing",
    "antibody levels are highly predictive of immune protection from",
    "symptomatic SARS-CoV-2 infection. Nat Med. 2021;27(7):1205-1211.",
    "doi:10.1038/s41591-021-01377-8.",
    "Convalescent normalising titer: Anderson EJ, Rouphael NG, Widge AT, et",
    "al. Safety and Immunogenicity of SARS-CoV-2 mRNA-1273 Vaccine in Older",
    "Adults. N Engl J Med. 2020;383(25):2427-2438. doi:10.1056/NEJMoa2028436.",
    sep = " "
  )
  vignette <- "Stoddard_2023_mrna1273"
  units <- list(
    time = "day",
    dosing = "none (no dosing records; the second vaccine dose is time zero)",
    concentration = "ID50 titer (pseudovirus neutralization, reciprocal dilution)"
  )

  # The antibody state carries a titer, not a drug amount; no canonical
  # compartment name exists for a vaccine-induced antibody titer.
  paper_specific_compartments <- c("antibody")
  paper_specific_parameters <- c(
    "conv_titer",
    "fold_evasion",
    "ltprod",
    "sd_log10_titer"
  )

  compartmentData <- list(
    antibody = list(
      analyte = "SARS-CoV-2 pseudovirus neutralizing antibody (wild-type D614 spike pseudovirus)",
      units = "(reciprocal dilution)",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    SARS_NEUTRALIZING_TITER_BL = list(
      description = "Pseudovirus neutralizing-antibody ID50 titer at the model's time zero (the day of the second vaccine dose)",
      units = "(reciprocal dilution)",
      type = "continuous",
      reference_category = NULL,
      notes = "Initial condition of the antibody state, antibody(0) <- SARS_NEUTRALIZING_TITER_BL. Stoddard 2023 Section 2.1: 'The model's initial concentration is set as the concentration on day 0', day 0 being the administration date of the second dose. Screened as a covariate on the kinetic parameters and not retained (Section 3.1; Figure S1A). Must be strictly positive because the protection outputs take log10 of the titer.",
      source_name = "initial condition (nAb titer at day 0)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age group (18-55, 56-70, > 70 years)",
      units = "years",
      type = "categorical",
      reference_category = NULL,
      notes = "Screened as a covariate on the nAb kinetic parameters and not retained: 'there is no significant correlation between model parameters and age group' (Stoddard 2023 Section 3.1; Figure S1B)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 34L,
    n_studies = 1L,
    age_range = "Adults in three age groups: 18-55, 56-70 and > 70 years (Figure S1B; Table S1)",
    disease_state = "Healthy, SARS-CoV-2-naive, immunocompetent adults (immunocompromised status was an exclusion criterion)",
    dose_range = "mRNA-1273 100 ug intramuscular, two doses 28 days apart; the model starts at the second dose",
    regions = "United States",
    notes = "Phase 1 mRNA-1273 trial (first vaccinations March-May 2020), nAb titers measured through day 90 after the second dose (Widge 2021, Stoddard 2023 ref. 4). Stoddard 2023 Section 2.1 and Discussion. The paper reports no further demographics."
  )

  ini({
    # Kinetic model, Stoddard 2023 Table 1 (Monolix, all parameters log-normal).
    lkpro <- log(44.98)
    label("Zero-order antibody production rate kp during the production phase; ID50 titer per day (1/day)") # Table 1 'kp, pop' = 44.98 IC50/days
    lkel <- log(0.011)
    label("First-order antibody elimination rate constant kel (1/day)") # Table 1 'kel, pop' = 0.011 1/days
    ltprod <- log(8.88)
    label("Duration of the antibody production phase Tin after the second dose (day)") # Table 1 'Tin, pop' = 8.88 days

    # Khoury 2021 neutralization-protection model applied by Stoddard 2023
    # Section 2.5. The titer is normalised to the mean convalescent titer of
    # the same assay, log10-transformed, and the efficacy is the logistic
    # function of that level averaged over a normal distribution of levels
    # (Khoury 2021 Methods equations 2 and 3).
    conv_titer <- fixed(106)
    label("Mean (geometric) convalescent-plasma pseudovirus ID50 titer used for normalisation; ID50 titer (unitless)") # Anderson 2020 Supplementary Table S4, row 'PsVNA 614D ID50', column 'Convalescent Sera' GMT 106 (n = 41), cited by Stoddard 2023 Section 2.5 (ref. 40)
    logit_slope <- fixed(2.94)
    label("Steepness k of the logistic protection curve; per log10 unit of normalised titer (unitless)") # Khoury 2021 Supplementary Table S5, row 'Different n50', Slope (k) = 2.94
    tc50_mild <- fixed(log10(0.20))
    label("log10 normalised titer giving 50% protection from symptomatic (mild) COVID-19; log10 of the fraction of the convalescent titer (log10 fraction)") # Khoury 2021 Supplementary Table S5, row 'Different n50', '50% Protection from Mild (10^n50)' = 0.20
    tc50_severe <- fixed(log10(0.030))
    label("log10 normalised titer giving 50% protection from severe COVID-19; log10 of the fraction of the convalescent titer (log10 fraction)") # Khoury 2021 Supplementary Table S5, row 'Different n50', '50% Protection from Severe (10^n50)' = 0.030
    sd_log10_titer <- fixed(0.44)
    label("Standard deviation of log10 neutralization titers integrated over in the protection model; log10 titer units (unitless)") # Khoury 2021 Supplementary Table S4, row 'Pooled*', SD = 0.44
    fold_evasion <- fixed(1)
    label("Fold reduction in neutralizing potency against the circulating variant relative to wild type (unitless)") # Stoddard 2023 Section 2.6: 1 = wild type; delta 3.2, omicron BA.1 43 (Garcia-Beltran 2022)

    # IIV: Table 1 reports the SD of the random effects (log scale), so the
    # variance is omega^2; covariance = corr * omega_kp * omega_Tin.
    etalkpro + etaltprod ~ c(0.3721, -0.24156, 0.4356) # Table 1 omega_k 0.61 (0.61^2 = 0.3721), omega_Tin 0.66 (0.66^2 = 0.4356), 'corr k,Tin' -0.6 (-0.6 * 0.61 * 0.66 = -0.24156)
    etalkel ~ 0.2209 # Table 1 omega_kel 0.47 (0.47^2 = 0.2209)

    propSd <- 0.17
    label("Proportional residual error (fraction)") # Table 1 'b' = 0.17, coefficient of proportional error
  })

  model({
    kpro <- exp(lkpro + etalkpro)
    kel <- exp(lkel + etalkel)
    tprod <- exp(ltprod + etaltprod)

    # Section 2.1, zero-order production model: dA/dt = kp - kel*A for t < T,
    # dA/dt = -kel*A for t >= T, with A(0) the titer on the day of the second
    # dose.
    antibody(0) <- SARS_NEUTRALIZING_TITER_BL
    d/dt(antibody) <- kpro * (t < tprod) - kel * antibody

    # Derived quantities reported in Section 3.2 / Figure 2
    thalf <- log(2) / kel

    # Neutralization level: log10 titer as a fold of the convalescent titer,
    # reduced by the variant's fold loss of potency (Section 2.6).
    nlev <- log10(antibody / (conv_titer * fold_evasion))

    # Efficacy = integral over n ~ Normal(nlev, sd_log10_titer) of
    # 1 / (1 + exp(-k (n - n50))) (Khoury 2021 equation 3), evaluated with
    # 10-point Gauss-Hermite quadrature; weights are w_i / sqrt(pi). The
    # quadrature error is below 1e-5 over the whole titer range.
    gh_s <- sqrt(2) * sd_log10_titer
    ve_mild <- 0.344642334932 * (expit(logit_slope * (nlev - gh_s * 0.342901327224 - tc50_mild)) + expit(logit_slope * (nlev + gh_s * 0.342901327224 - tc50_mild))) +
      0.135483702980 * (expit(logit_slope * (nlev - gh_s * 1.036610829790 - tc50_mild)) + expit(logit_slope * (nlev + gh_s * 1.036610829790 - tc50_mild))) +
      0.019111580501 * (expit(logit_slope * (nlev - gh_s * 1.756683649300 - tc50_mild)) + expit(logit_slope * (nlev + gh_s * 1.756683649300 - tc50_mild))) +
      0.000758070934 * (expit(logit_slope * (nlev - gh_s * 2.532731674233 - tc50_mild)) + expit(logit_slope * (nlev + gh_s * 2.532731674233 - tc50_mild))) +
      0.000004310653 * (expit(logit_slope * (nlev - gh_s * 3.436159118838 - tc50_mild)) + expit(logit_slope * (nlev + gh_s * 3.436159118838 - tc50_mild)))
    ve_severe <- 0.344642334932 * (expit(logit_slope * (nlev - gh_s * 0.342901327224 - tc50_severe)) + expit(logit_slope * (nlev + gh_s * 0.342901327224 - tc50_severe))) +
      0.135483702980 * (expit(logit_slope * (nlev - gh_s * 1.036610829790 - tc50_severe)) + expit(logit_slope * (nlev + gh_s * 1.036610829790 - tc50_severe))) +
      0.019111580501 * (expit(logit_slope * (nlev - gh_s * 1.756683649300 - tc50_severe)) + expit(logit_slope * (nlev + gh_s * 1.756683649300 - tc50_severe))) +
      0.000758070934 * (expit(logit_slope * (nlev - gh_s * 2.532731674233 - tc50_severe)) + expit(logit_slope * (nlev + gh_s * 2.532731674233 - tc50_severe))) +
      0.000004310653 * (expit(logit_slope * (nlev - gh_s * 3.436159118838 - tc50_severe)) + expit(logit_slope * (nlev + gh_s * 3.436159118838 - tc50_severe)))

    # Observed pseudovirus nAb ID50 titer. Named Cc as in the other vaccine
    # antibody-response models of the library, although it is a titer rather
    # than a concentration of administered drug.
    Cc <- antibody
    Cc ~ prop(propSd)
  })
}
