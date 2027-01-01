RodriguezFernandez_2022_adalimumab <- function() {
  description <- "One-compartment population PK model with first-order absorption and first-order elimination for subcutaneous adalimumab (anti-TNF-alpha IgG1) in adults with hidradenitis suppurativa treated in routine clinical practice. Re-estimation on real-world trough data of the Nader 2017 hidradenitis suppurativa model: apparent CL/F fixed to the reference model, with power effects of body weight, baseline C-reactive protein and baseline serum albumin on CL/F and of body weight on V/F. PAGE 30 (2022) abstract 10068 and its poster."
  reference <- "Rodriguez-Fernandez K, Gras-Colomer E, Climente-Marti M, Mangas-Sanjuan V, Merino-Sanjuan M. External validation of a population pharmacokinetic model of adalimumab in patients with hidradenitis suppurativa. PAGE 30 (2022) Abstr 10068 [www.page-meeting.org/?abstract=10068]."
  vignette <- "RodriguezFernandez_2022_adalimumab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "adalimumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "adalimumab", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects on CL/F and V/F, normalised to the cohort median 75.5 kg (poster Table 2 median; poster Table 3 footnote formulas).",
      source_name = "WGT"
    ),
    CRP = list(
      description = "Baseline C-reactive protein (standard assay as reported; baseline value, time-fixed per subject)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F normalised to the cohort median 4.82 mg/L (poster Table 2; poster Table 3 footnote). The abstract calls it baseline CRP; the assay is not stated (no high-sensitivity assay is named).",
      source_name = "CRP"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F. The source reports albumin in g/dL and normalises to the cohort median 4.3 g/dL (poster Tables 2 and 3); model() converts the canonical g/L column to g/dL (x 0.1) before normalising, so the reference is 43 g/L.",
      source_name = "ALB"
    )
  )

  covariatesDataExcluded <- list(
    ADA_POS = list(
      description = "Anti-adalimumab antibody status: 1 = positive, 0 = negative",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ADA-negative)",
      notes = "The reference model (Nader 2017) carries an anti-adalimumab antibody (AAA) effect on CL/F, listed as 6.76 in the poster Table 3 'Reference model' column only. The final re-estimated model leaves that row empty and the poster CL/F formula has no AAA term, so the effect is not part of this model.",
      source_name = "AAA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 39L,
    n_studies = 1L,
    n_observations = 65L,
    age_range = "28-66 years",
    age_median = "46.65 years",
    weight_range = "41-140 kg",
    weight_median = "75.5 kg",
    sex_female_pct = 56.5,
    albumin_range = "1.2-5 g/dL (median 4.3 g/dL)",
    crp_range = "0.16-47 mg/L (median 4.82 mg/L)",
    disease_state = "Hidradenitis suppurativa treated with subcutaneous adalimumab at steady state, routine therapeutic drug monitoring",
    dose_range = "Adalimumab 40 mg SC every 7, 10 or 14 days, or 80 mg SC every 10, 12, 14 or 21 days (poster Table 1)",
    regions = "Spain (Dr. Peset University Hospital and Manises Hospital, Valencia)",
    notes = "Prospective, observational post-authorisation follow-up study, November 2017 to April 2021 (poster Methods; the abstract calls it retrospective). 65 plasma concentrations from 39 patients, 1-4 per patient (poster Table 1). Demographics from poster Table 2 (17 male, 22 female). NONMEM 7.4, FOCE-I, log-transformed data."
  )

  ini({
    lka <- log(0.01); label("First-order SC absorption rate constant (1/day)") # Poster Table 3, 'ka' Final model = 0.01 d-1
    lcl <- fixed(log(0.667)); label("Apparent clearance CL/F (L/day)") # Poster Table 3, 'CL/F' Final model = '0.667 FIX' (fixed to the Nader 2017 reference value)
    lvc <- log(1.75); label("Apparent volume of distribution V/F (L)") # Poster Table 3, 'V/F' Final model = 1.75 L

    cov_wt_cl <- 1.74; label("Power exponent of body weight on CL/F (unitless)") # Poster Table 3, 'WGT on CL/F' Final model = 1.74
    cov_crp_cl <- 0.146; label("Power exponent of baseline CRP on CL/F (unitless)") # Poster Table 3, 'CRP on CL/F' Final model = 0.146
    cov_alb_cl <- -1.58; label("Power exponent of baseline serum albumin on CL/F (unitless)") # Poster Table 3, 'ALB on CL/F' Final model = -1.58
    cov_wt_vc <- 0.476; label("Power exponent of body weight on V/F (unitless)") # Poster Table 3, 'WGT on V/F' Final model = 0.476

    # Exponential IIV; the poster reports %CV, converted with omega^2 = log(CV^2 + 1).
    etalcl ~ 0.016504 # Poster Table 3, IIV 'CL/F' 12.9 %CV -> log(0.129^2 + 1)
    etalvc ~ 0.014774 # Poster Table 3, IIV 'V/F' 12.2 %CV -> log(0.122^2 + 1)

    expSd <- 0.619; label("Additive residual error on the log scale; SD (unitless)") # Poster Table 3, RUV 'Additive log scale' Final model = 0.619 log(mg/L); abstract Methods
  })
  model({
    # Albumin is carried in canonical g/L; the source fitted it in g/dL.
    alb_gdl <- ALB * 0.1

    # Poster Table 3 footnotes:
    #   CL = thetaCL * (WGT/75.5)^thetaWGT * (CRP/4.82)^thetaCRP * (ALB/4.3)^thetaALB * exp(eta1)
    #   V  = thetaV  * (WGT/75.5)^thetaWGT * exp(eta2)
    # with separate body-weight exponents on CL/F and V/F (Table 3 rows).
    cl <- exp(lcl + etalcl) *
      (WT / 75.5)^cov_wt_cl *
      (CRP / 4.82)^cov_crp_cl *
      (alb_gdl / 4.3)^cov_alb_cl
    vc <- exp(lvc + etalvc) * (WT / 75.5)^cov_wt_vc
    ka <- exp(lka)

    kel <- cl / vc

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central

    # Dose in mg, volume in L -> mg/L.
    Cc <- central / vc

    # Log-transformed data with additive error on the log scale (abstract Methods).
    Cc ~ lnorm(expSd)
  })
}
