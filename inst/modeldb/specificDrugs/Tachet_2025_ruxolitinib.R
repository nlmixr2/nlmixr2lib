Tachet_2025_ruxolitinib <- function() {
  description <- "One-compartment population PK model for oral ruxolitinib in adults with myelofibrosis, graft-versus-host disease, polycythaemia vera, and other off-label indications treated in routine care (Tachet 2025, PAGE 33 Abstr 11691), with first-order absorption (ka fixed), linear elimination, between-subject variability on apparent clearance only, proportional residual error, linear body weight scaling on V/F (reference 70 kg, exponent fixed to 1), and a -41.9% fractional effect of potent CYP3A4 inhibitors on CL/F."
  reference <- "Tachet J, Thoueille P, Grandoni F, Nagy-Hulliger M, Halter J, Passweg J, Tran-Thang NN, Bardinet C, Decosterd LA, Girardin FR, Guidi M. Optimizing ruxolitinib therapy using a population approach: insights from a real-world prospective observational study. PAGE 33 (2025) Abstr 11691 [www.page-meeting.org/?abstract=11691]."
  vignette <- "Tachet_2025_ruxolitinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(analyte = "ruxolitinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ruxolitinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters V/F as (WT / 70)^1 with the exponent fixed to 1 (Poster equation under Table 1: Vi = TVV * (BWi / 70); Abstract Methods: allometric power 1 on V). Body weight was also tested a priori on CL/F with power 0.75 (Abstract Methods) but is omitted from CLi in the poster's final model equation.",
      source_name = "BW"
    ),
    CONMED_CYP3A4_INH_STRONG = list(
      description = "Concomitant potent/strong CYP3A4 inhibitor (e.g., posaconazole; 1 = present, 0 = none or weak/moderate inhibitor)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no strong CYP3A4 inhibitor; includes weak or moderate inhibitors and no inhibitors)",
      notes = "Multiplicative fractional effect on CL/F: CLi = TVCL * (1 + cov_conmed_cyp3a4_inh_strong_cl * CONMED_CYP3A4_INH_STRONG) * exp(etalcl), with theta = -0.419 (42% reduction; Poster Table 1 and equation). The poster describes the reference group as 'patients on weak or without inhibitors' and the abstract describes it as 'patients on moderate and no inhibitors'.",
      source_name = "Potent CYP3A4 inhibitor"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened as a demographic covariate (Abstract Methods and Poster Methods) and not retained in the final model."
    ),
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      notes = "Screened as a demographic covariate (Abstract Methods and Poster Methods) and not retained in the final model."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened as a demographic covariate (Abstract Methods and Poster Methods) and not retained in the final model."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "not stated",
      type = "continuous",
      notes = "Screened as a clinical covariate (Abstract Methods) and not retained in the final model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 50L,
    n_studies = 1L,
    n_observations = 160L,
    age_range = "adults >= 18 years (distribution not reported in abstract or poster)",
    weight_range = "not reported in abstract or poster (model reference 70 kg)",
    sex_female_pct = NA_real_,
    disease_state = "Graft-versus-host disease (GvHD, n = 28, 56%), myelofibrosis (MF, n = 13, 26%), polycythaemia vera (PV, n = 4, 8%), and other off-label indications (n = 5, 10%)",
    dose_range = "Oral ruxolitinib in routine care (doses not enumerated; model-based simulations performed for 10 mg twice daily at steady state)",
    regions = "Switzerland (University Hospitals of Lausanne and Basel, Hospital of Morges, Clinique La Source)",
    co_medication = "Concomitant strong/potent CYP3A4 inhibitors (e.g., posaconazole) vs. weak/moderate or no inhibitors (counts not reported in abstract or poster)",
    notes = "Prospective observational real-world study in 50 adult patients contributing 160 ruxolitinib plasma concentrations, including 11 patients in a detailed PK sub-study (88 serial samples over 8 h; 8 samples per patient). Haematological disease was also screened as a covariate and not retained. Earlier 50-patient interim analysis preceding the 77-patient full publication packaged as Tachet_2026_ruxolitinib."
  )

  ini({
    lka <- fixed(log(3.8)); label("First-order absorption rate constant ka (1/h)") # Poster Table 1, 'ka [h-1]' = 3.8 FIX; Poster Methods: 'fixed at 3.8 h-1 based on the initial model results'
    lvc <- log(71); label("Apparent volume of distribution V/F at 70 kg (L)") # Poster Table 1, 'TVV [L]' = 71 (RSE 6.1%, bootstrap median 71 [63-78])
    lcl <- log(16); label("Apparent clearance CL/F without a potent CYP3A4 inhibitor (L/h)") # Poster Table 1, 'TVCL [L/h]' = 16 (RSE 5.9%, bootstrap median 16 [14-17])

    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on V/F (unitless)") # Poster equation under Table 1: 'Vi = TVV * (BWi / 70)'; Abstract Methods: power 1 on V
    cov_conmed_cyp3a4_inh_strong_cl <- -0.419; label("Fractional effect of a potent CYP3A4 inhibitor on CL/F (unitless)") # Poster Table 1, 'theta Potent CYP3A4 inhibitor' = -0.419 (RSE 24%, bootstrap median -0.418 [-0.660 to -0.174])

    etalcl ~ 0.12825 # Poster Table 1, 'omega CL [CV, %]' = 37 (RSE 16%, bootstrap median 35 [20-47]); omega^2 = log(1 + 0.37^2) = 0.12825

    propSd <- 0.34; label("Proportional residual error (fraction)") # Poster Table 1, 'sigma prop [CV, %]' = 34 (RSE 8.3%, bootstrap median 34 [29-41])
  })

  model({
    ka <- exp(lka)
    # Poster equation under Table 1: Vi = TVV * (BWi / 70); no omega_V reported in Table 1
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    # Poster equation under Table 1: CLi = TVCL * (1 + theta_Potent_CYP3A4_inhibitors) * exp(eta_i)
    cl <- exp(lcl + etalcl) * (1 + cov_conmed_cyp3a4_inh_strong_cl * CONMED_CYP3A4_INH_STRONG)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # central in mg, vc in L -> mg/L; x 1000 -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
