Gengiah_2012_efavirenz <- function() {
  description <- "One-compartment population pharmacokinetic model with first-order absorption for oral efavirenz at steady state in South African adults co-infected with HIV and tuberculosis (Gengiah 2012, START trial PK sub-study). Apparent oral clearance CL/F is allometrically scaled to 70 kg (exponent fixed 0.75), carries a two-class latent mixture in which 23.6% of patients are slow metabolizers with 36.4% of the fast metabolizers' CL/F, and is multiplied by 0.705 while the patient is on rifampicin-containing tuberculosis treatment (an unexpected 29.5% reduction). V/F is fixed at 267 L/70 kg (linear in weight) and the absorption half-life is fixed at 1 h because only trough samples were taken. Random effects are between-subject variability on CL/F and between-occasion variability on relative bioavailability over six monthly sampling occasions; residual error is combined proportional and additive."
  reference <- paste(
    "Gengiah TN, Holford NHG, Botha JH, Gray AL, Naidoo K, Abdool Karim SS.",
    "The influence of tuberculosis treatment on efavirenz clearance in",
    "patients co-infected with HIV and tuberculosis.",
    "Eur J Clin Pharmacol. 2012;68(5):689-695.",
    "doi:10.1007/s00228-011-1166-5."
  )
  vignette <- "Gengiah_2012_efavirenz"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  compartmentData <- list(
    depot = list(analyte = "efavirenz", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "efavirenz", units = "mg", specimen = "plasma", verified = TRUE)
  )
  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling to a 70 kg standard on CL/F (exponent 0.75) and V/F (exponent 1), both fixed (Methods: 'CL/F = CL/FPOP x (weight/70)^0.75, V/F = V/FPOP x (weight/70)'). Cohort mean weight 56.3 kg (SD 7.8) in the integrated arm and 58.3 kg (SD 9.9) in the sequential arm (Table 1). Weight also set the dose: during tuberculosis treatment patients < 50 kg took efavirenz 600 mg and those >= 50 kg took 800 mg daily.",
      source_name = "weight"
    ),
    CONMED_RIF = list(
      description = "On rifampicin-containing first-line tuberculosis treatment at the time of the efavirenz sample (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (efavirenz without tuberculosis treatment)",
      notes = "Time-varying. 1 during the integrated-arm occasions 1-3 (end of months 1, 2 and 3 of efavirenz given with tuberculosis treatment); 0 for occasions 4-6 (the first three months after tuberculosis treatment ended, sampled at least 28 days after the last tuberculosis dose). The regimen was daily-on-weekdays rifampicin + isoniazid + pyrazinamide + ethambutol for 2 months, then rifampicin + isoniazid for at least 4 months, so the indicator stands for the whole rifampicin-containing regimen, not rifampicin alone; Gengiah 2012 calls it 'tuberculosis treatment' throughout and does not separate the drugs. The effect is a fold of 0.705 on CL/F, i.e. a 29.5% REDUCTION, opposite to the induction expected from rifampicin (Table 3; Discussion).",
      source_name = "tuberculosis treatment"
    ),
    MIX_SLOW_ELIM_EFV = list(
      description = "Per-subject latent mixture-model class indicator: 1 = slow efavirenz metabolizer, 0 = fast metabolizer (reference). Not a measured covariate -- the class is the NONMEM mixture-model sub-population, and genotype was not collected.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fast metabolizers, the majority class)",
      notes = "Estimated population probability of MIX_SLOW_ELIM_EFV = 1 is 0.236 (Table 3 'Fraction with slow clearance of EFV', bootstrap average 0.236, 95% percentile interval 0.105-0.413; original NONMEM estimate 0.227). For typical-value simulation set MIX_SLOW_ELIM_EFV = 0; for population simulation draw MIX_SLOW_ELIM_EFV ~ Bernoulli(0.236) per subject. A model with a third sub-population did not improve the fit (Results). The Discussion attributes the slow class to CYP2B6 slow-metabolizer genotypes (516G>T, 983T>C), which were not measured.",
      source_name = "mixture sub-population (slow vs fast metabolizers)"
    ),
    OCC = list(
      description = "Sampling occasion (1-6), carrying between-occasion variability on relative bioavailability",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Gengiah 2012 Methods: occasions 1, 2 and 3 are the efavirenz troughs at the end of months 1, 2 and 3 of efavirenz given with tuberculosis treatment (integrated arm only); occasions 4, 5 and 6 are the troughs in each of the first three months after tuberculosis treatment ended (both arms). Every record from the start of one monthly sampling interval to the next should carry that occasion's value; records with OCC outside 1-6 get no between-occasion deviation.",
      source_name = "OCC"
    )
  )
  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex (1 = female) (screened, not retained)",
      units = "(binary)",
      type = "binary",
      notes = "Results: 'sex, age, serum transaminase levels, monthly EFV adherence, baseline CD4 cell count, and baseline viral load did not have a statistically significant effect on EFV concentration.' No point estimate published. 43.1% of the cohort were women."
    ),
    AGE = list(
      description = "Age (screened, not retained)",
      units = "year",
      type = "continuous",
      notes = "Not significant (Results). Median 32 years, range 19-55."
    ),
    ALT = list(
      description = "Serum transaminases (screened, not retained)",
      units = "U/L",
      type = "continuous",
      notes = "'Serum transaminase levels' were screened and not significant (Results); the paper does not say whether ALT, AST or both were tested."
    ),
    ADHERENCE = list(
      description = "Monthly efavirenz adherence by pill count (screened, not retained)",
      units = "%",
      type = "continuous",
      notes = "Not significant (Results). Mean monthly adherence 93.4% during and 87.1% after tuberculosis treatment in the integrated arm, 95.0% in the sequential arm."
    ),
    CD4_ABS = list(
      description = "Baseline CD4 count (screened, not retained)",
      units = "cells/uL",
      type = "continuous",
      notes = "Not significant (Results). Mean 281 (SD 178) and 276.2 (SD 128) cells/uL in the two arms (Table 1)."
    ),
    VL = list(
      description = "Baseline HIV viral load (screened, not retained)",
      units = "copies/mL",
      type = "continuous",
      notes = "Not significant (Results). Median 49,200 copies/mL (integrated arm) and about 41,900 copies/mL (sequential arm; printed '419,00') (Table 1)."
    )
  )
  population <- list(
    species = "human",
    n_subjects = 58,
    n_studies = 1,
    n_observations = 209,
    age_range = "19-55 years",
    age_median = "32 years",
    weight_range = "not reported; mean 56.3 kg (SD 7.8) integrated arm, 58.3 kg (SD 9.9) sequential arm",
    sex_female_pct = 43.1,
    race_ethnicity = "Black African (the Discussion describes the cohort as black African patients; race is not tabulated)",
    disease_state = "Antiretroviral-naive adults co-infected with HIV and pulmonary tuberculosis, enrolled after 10-28 days of standard first-line tuberculosis treatment and randomized to start efavirenz-based ART during (integrated arm, n = 29) or after (sequential arm, n = 29) tuberculosis treatment.",
    dose_range = "Efavirenz once daily with enteric-coated didanosine and lamivudine 300 mg: 600 mg (< 50 kg) or 800 mg (>= 50 kg) during tuberculosis treatment (25 patients received 800 mg), and 600 mg for all after tuberculosis treatment.",
    regions = "Durban, South Africa",
    notes = "Pharmacokinetic sub-study of the START trial (NCT00091936), July 2006 - January 2008. 209 steady-state efavirenz plasma concentrations, 83 during tuberculosis treatment, drawn a median 20.3 h post-dose (IQR 14.8-25.2 h) at the end of months 1-3 during and months 1-3 after tuberculosis treatment. LC-MS/MS assay, LLOQ 0.2 mg/L; the five sub-LLOQ results were used at their measured value. NONMEM VI 2.0, FOCE with interaction; evaluation by 1,000-sample non-parametric bootstrap and VPC."
  )
  ini({
    # Final-model estimates are the BOOTSTRAP AVERAGES of Table 3. The paper
    # states 'The bootstrap estimates are preferred because they will be less
    # influenced by outliers' (Results) and quotes the bootstrap values in the
    # Abstract and Results (12.9 L/h/70 kg, 23.6%, 36.4%, 43.5%, 11.9%, 0.47
    # mg/L). Each comment also gives the original NONMEM estimate.
    #
    # Reference subject: 70 kg, fast metabolizer, not on tuberculosis treatment.
    lcl <- log(12.9)
    label("Apparent oral clearance CL/F, 70 kg fast metabolizer off tuberculosis treatment (L/h)") # Table 3 'CL/F for EFV (L/h/70 kg)' bootstrap average 12.9 (95% PI 11.1-15.2); original 12.8 (RSE 7.50%)
    lvc <- fixed(log(267))
    label("Apparent volume of distribution V/F at 70 kg (L)") # Methods: 'the V/F was fixed at 267 L/70 kg, as derived from Csajka et al.'
    # Methods: 'the absorption half-life was fixed to 1 h', so ka = ln(2) / 1 h.
    lka <- fixed(log(log(2) / 1))
    label("First-order absorption rate constant ka (1/h)") # Methods: absorption half-life fixed to 1 h

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL/F (unitless)") # Methods: 'CL/F = CL/FPOP x (weight/70)^0.75'
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V/F (unitless)") # Methods: 'V/F = V/FPOP x (weight/70)'

    cov_mix_slow_elim_efv_cl <- 0.364
    label("Fold of CL/F in slow metabolizers relative to fast metabolizers (unitless)") # Table 3 'Ratio of CL/F in slow metabolizers to CL/F in fast metabolizers' bootstrap average 0.364 (95% PI 0.291-0.464); original 0.365 (RSE 11.3%)
    cov_conmed_rif_cl <- 0.705
    label("Fold of CL/F while on tuberculosis treatment (unitless)") # Table 3 'Ratio of CL/F when taking TB treatment to CL/F without TB treatment' bootstrap average 0.705 (95% PI 0.574-0.836); original 0.705 (RSE 9.20%)

    # Variability is reported as apparent CVs (Results: '43.5%' and '19.5%'
    # for the bootstrap 0.435 and 0.197) with no conversion formula. They are
    # read as the SD of eta (the NONMEM apparent CV), so omega^2 = CV^2;
    # reading them as lognormal CVs would give log(1 + CV^2) = 0.0381 and
    # 0.173 instead.
    etalcl ~ 0.038809 # Table 3 'Between-subject variability (CL/F)' bootstrap average 0.197 (95% PI 0.091-0.278); original 0.215 (RSE 36.5%); 0.197^2 = 0.038809

    # Between-occasion variability on relative bioavailability F over the six
    # sampling occasions; one shared variance (occasions 2-6 fixed to it).
    etaiov_fdepot_1 ~ 0.189225 # Table 3 'Between-occasion variability in F' bootstrap average 0.435 (95% PI 0.280-0.562); original 0.453 (RSE 26.6%); 0.435^2 = 0.189225
    etaiov_fdepot_2 ~ fixed(0.189225) # same variance as occasion 1
    etaiov_fdepot_3 ~ fixed(0.189225) # same variance as occasion 1
    etaiov_fdepot_4 ~ fixed(0.189225) # same variance as occasion 1
    etaiov_fdepot_5 ~ fixed(0.189225) # same variance as occasion 1
    etaiov_fdepot_6 ~ fixed(0.189225) # same variance as occasion 1

    propSd <- 0.119
    label("Proportional residual error (fraction)") # Table 3 'Proportional residual error' bootstrap average 0.119 (95% PI 0.028-0.188); original 0.120 (RSE 31.8%)
    addSd <- 0.466
    label("Additive residual error (mg/L)") # Table 3 'Additive residual error (mg/L)' bootstrap average 0.466 (95% PI 0.221-0.755); original 0.462 (RSE 26.8%)
  })
  model({
    # Occasion indicators (Methods: OCC 1-3 during, 4-6 after tuberculosis
    # treatment).
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 +
      oc3 * etaiov_fdepot_3 + oc4 * etaiov_fdepot_4 +
      oc5 * etaiov_fdepot_5 + oc6 * etaiov_fdepot_6

    # CL/F: allometric size x mixture class x tuberculosis treatment. Both
    # folds collapse to 1 when their indicator is 0. Checks against the
    # Results: fast on TB 12.9 * 0.705 = 9.1, slow off TB 12.9 * 0.364 = 4.7,
    # slow on TB 12.9 * 0.364 * 0.705 = 3.3 L/h/70 kg.
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl *
      cov_mix_slow_elim_efv_cl^MIX_SLOW_ELIM_EFV *
      cov_conmed_rif_cl^CONMED_RIF
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    ka <- exp(lka)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Relative bioavailability: reference 1 with log-normal between-occasion
    # variability.
    f(depot) <- exp(iov_fdepot)

    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
