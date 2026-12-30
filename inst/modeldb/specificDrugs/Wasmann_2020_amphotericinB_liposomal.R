Wasmann_2020_amphotericinB_liposomal <- function() {
  description <- "Two-compartment IV-infusion population PK model for liposomal amphotericin B (AmBisome) in 16 morbidly obese adults (BMI > 40 kg/m^2, weight 104-177 kg). Total body weight scales central volume linearly (reference 130 kg) with no body-size effect on clearance (Wasmann 2020)."
  reference <- "Wasmann RE, Smit C, van Dongen EPH, Wiezer RMJ, Adler-Moore J, de Beer YM, Burger DM, Knibbe CAJ, Bruggemann RJM. Fixed Dosing of Liposomal Amphotericin B in Morbidly Obese Individuals. Clin Infect Dis. 2020;70(10):2213-2215. doi:10.1093/cid/ciz885"
  vignette <- "Wasmann_2020_amphotericinB_liposomal"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Methods ('Study Population and Procedures'): Total AmB plasma concentrations
  # were measured by UPLC with photodiode array detection (0.50-50 mg/L).
  # Doses are administered in mg as IV infusions into the central compartment.
  compartmentData <- list(
    central = list(
      analyte = "amphotericin B (total, liposomal)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "amphotericin B (total, liposomal)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline total body weight (source column TBW; cohort median 137 kg in main text, 138 kg in Table S1; mean +/- SD 137 +/- 20.6 kg; range 104-177 kg). Scales central volume linearly as Vc = 7.3 * (WT / 130) L (Table S2, Figure S2B). No relationship was found between WT and CL, Q, or Vp.",
      source_name = "TBW"
    )
  )

  covariatesDataExcluded <- list(
    FFM = list(
      description = "Fat-free mass (lean body weight by Janmahasatian 2005)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened against empirical Bayes estimates in scatter plots; not retained (Methods, Results). Computed using Janmahasatian et al. 2005 (Ref. 6) and labeled LBW in Table S1 (median 63.5 kg, mean +/- SD 66.8 +/- 12.7 kg, range 49.1-92.6 kg).",
      source_name = "LBW"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened against empirical Bayes estimates; not retained (Methods, Results). Cohort median 45.9 kg/m^2 in main text (45.2 kg/m^2 median, 45.9 +/- 4.34 kg/m^2 mean +/- SD in Table S1; range 40.2-52.1 kg/m^2).",
      source_name = "BMI"
    ),
    IBW = list(
      description = "Ideal body weight (Pai and Paloucek 2000)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened against empirical Bayes estimates; not retained (Methods, Results). Computed per Pai and Paloucek 2000 (Ref. 7); Table S1 median 64.2 kg, mean +/- SD 64.1 +/- 9.72 kg, range 45.0-79.8 kg.",
      source_name = "IBW"
    ),
    BSA = list(
      description = "Body surface area (Du Bois and Du Bois 1916)",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened against empirical Bayes estimates; not retained (Methods, Results). Computed per Du Bois and Du Bois 1916 (Ref. 8); Table S1 median 2.4 m^2, mean +/- SD 2.4 +/- 0.24 m^2, range 2.0-2.9 m^2.",
      source_name = "BSA"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened against empirical Bayes estimates; not retained (Methods, Results). Table S1 median 35 years, mean +/- SD 40 +/- 13.4 years, range 21-63 years.",
      source_name = "age"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened against empirical Bayes estimates; not retained (Methods, Results). Cohort was 75% female (12 female, 4 male; Table S1).",
      source_name = "sex"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 16L,
    n_studies = 1L,
    age_range = "21-63 years",
    age_median = "35 years (mean +/- SD 40 +/- 13.4 years)",
    weight_range = "104-177 kg",
    weight_median = "138 kg in Table S1 (137 kg reported in Results text; mean +/- SD 137 +/- 20.6 kg)",
    bmi_range = "40.2-52.1 kg/m^2 (median 45.2 kg/m^2, mean +/- SD 45.9 +/- 4.34 kg/m^2; Table S1)",
    height_range = "152-186 cm (median 173 cm, mean +/- SD 172 +/- 9.46 cm; Table S1 prints unit as 'm' in error)",
    sex_female_pct = 75,
    race_ethnicity = "Not reported",
    disease_state = "Morbidly obese (BMI > 40 kg/m^2) but otherwise healthy adults studied the day before bariatric surgery",
    dose_range = "Single IV infusion of liposomal amphotericin B (AmBisome): 1 mg/kg over 0.75 h (n = 8) or 2 mg/kg over 1.5 h (n = 8)",
    regions = "The Netherlands (St. Antonius Hospital, Nieuwegein / Radboudumc, Nijmegen; ClinicalTrials.gov NCT02320604)",
    notes = "Baseline demographics in Supplementary Table S1 (n = 16). Intensive blood sampling at 15 min post-infusion and at 2, 4, 6, 8, 10, 12, 24, 36, and 48 h. Total AmB assayed in plasma by UPLC-PDA (LLOQ 0.50 mg/L, ULOQ 50 mg/L, accuracy 97.6-112%). NONMEM v7.3.0 with FOCE-I and PsN v4.7; parameter precision via covariance step and SIR. A subgroup of 4 subjects (all in the 2 mg/kg arm) had lower CL and Vc with no explanatory covariate identified."
  )

  ini({
    # Structural parameters -- Wasmann 2020 Results and Supplementary Table S2 (Final model)
    lcl <- log(0.84)
    label("Clearance (L/h)") # Table S2 'CL (L/h)' final model = 0.84 (RSE 9.3%, SIR 95% CI 0.72-0.97)
    lq <- log(0.61)
    label("Intercompartmental clearance (L/h)") # Table S2 'Q (L/h)' final model = 0.61 (RSE 23%, SIR 95% CI 0.44-0.88)
    lvc <- log(7.3)
    label("Central volume of distribution at 130 kg (L)") # Table S2 'Vc;130kg x TBW/130' final model = 7.3 (RSE 4.0%, SIR 95% CI 6.8-7.8)
    lvp <- log(12)
    label("Peripheral volume of distribution (L)") # Table S2 'Vp (L)' final model = 12 (RSE 8.4%, SIR 95% CI 10.0-13.8)

    # Covariate scaling -- linear TBW relationship on central volume (Table S2, Figure S2B)
    cov_wt_vc <- fixed(1)
    label("Linear scaling exponent of total body weight on central volume (unitless)") # Table S2 'Vc;130kg x TBW/130'; Results 'linear relationship between TBW and Vc'

    # Inter-individual variability -- Table S2 footnote c: CV = sqrt(exp(omega^2) - 1),
    # so omega^2 = log(CV^2 + 1). No off-diagonal omega covariances reported.
    etalcl ~ 0.132895 # Table S2 'CL' IIV 37.7% (RSE 16%, CI 29.0-50.9%) -> log(0.377^2 + 1) = 0.132895
    etalq ~ 0.842646 # Table S2 'Q' IIV 115% (RSE 13%, CI 81.5-167%) -> log(1.15^2 + 1) = 0.842646
    etalvc ~ 0.018865 # Table S2 'Vc' IIV 13.8% (RSE 17%, CI 9.17-19.2%) -> log(0.138^2 + 1) = 0.018865
    etalvp ~ 0.047686 # Table S2 'Vp' IIV 22.1% (RSE 15%, CI 14.5-31.5%) -> log(0.221^2 + 1) = 0.047686

    # Residual error -- Table S2 'sigma_prop'
    propSd <- 0.096
    label("Proportional residual error (fraction)") # Table S2 'sigma_prop (%)' final model = 9.6% (RSE 5.7%, SIR 95% CI 8.7-10.8%)
  })

  model({
    # Individual PK parameters (Table S2 final model)
    cl <- exp(lcl + etalcl)
    q <- exp(lq + etalq)
    vc <- exp(lvc + etalvc) * (WT / 130)^cov_wt_vc
    vp <- exp(lvp + etalvp)

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment IV infusion model (doses infused into central via event table)
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Concentration in plasma (mg / L = mg/L) and proportional residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
