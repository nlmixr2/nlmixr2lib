FDA_2016_secukinumab <- function() {
  description <- paste(
    "Two-compartment population PK model for secukinumab (COSENTYX,",
    "anti-IL-17A IgG1) in adults with ankylosing spondylitis, fitted by the",
    "sponsor (Novartis) in Monolix 4.3.2 to pooled studies A2209, F2305 and",
    "F2310 (484 patients, 2138 concentrations) and reported in the FDA",
    "Clinical Pharmacology Review of BLA 125504 Supplement-02 (approved",
    "2016-01-15). First-order SC absorption (ka fixed at 0.18/day from the",
    "psoriasis model) with 79% bioavailability, IV infusion into the central",
    "compartment, linear elimination. Baseline body weight (reference 77 kg)",
    "scales CL (exponent 0.83) and Vc (exponent 1.24). Correlated log-normal",
    "IIV on CL, Vc and Vp, and a Monolix combined (a + b*f) residual error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. Clinical Pharmacology Review (Lei He, Ph.D.; secondary",
    "reviewer Ping Ji, Ph.D.; dated 2015-12-15) for COSENTYX (secukinumab),",
    "BLA 125504 Supplement-02 (ankylosing spondylitis), approved 2016-01-15.",
    "Pharmacometrics Review Section 4.1.1 'Population Pharmacokinetics of",
    "Secukinumab (AIN457) in Ankylosing Spondylitis', Table 4-5 (review",
    "pp. 29-35 of 49; PDF pp. 269-275 of the Drugs@FDA package).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/nda/2019/125504Orig1s002.pdf"
  )
  vignette <- "FDA_2016_secukinumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot", "central")

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline value (sponsor WT0), not time-varying. Power effects on CL",
        "and Vc normalised to 77 kg, the 'typical' AS patient of the review's",
        "Figure 6 legend (review p. 15 of 49). Table 4-5 prints weight",
        "exponents only for CL and Vc, so Vp and Q carry no weight effect",
        "(the Final Model bullet list also names Vp; see the vignette)."
      ),
      source_name = "WT0"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "secukinumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "secukinumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "secukinumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 484L,
    n_studies = 3L,
    n_observations = "2138 serum secukinumab concentrations (review Table 4-3)",
    age_range = "study means 40-44 years (F2305 Table 12, F2310 Table 16; range 18-77)",
    weight_range = "study means 75-82 kg (F2305 Table 12, F2310 Table 16; range 40-142 kg)",
    sex_female_pct = 31,
    race_ethnicity = "Predominantly White; about 17% Asian in F2305 and 4% in F2310",
    disease_state = "Active ankylosing spondylitis",
    dose_range = paste(
      "A2209: 0.1, 1 or 10 mg/kg IV at weeks 0 and 3; F2305: 10 mg/kg IV at",
      "weeks 0, 2 and 4 then 75 or 150 mg SC q4w from week 8; F2310: 75 or",
      "150 mg SC weekly for 4 weeks then q4w from week 4 (review Table 4-2)"
    ),
    regions = "Multinational",
    notes = paste(
      "Pooled phase 2 proof-of-concept study A2209 (dense sampling after IV",
      "doses) and phase 3 studies F2305 (week-52 interim lock) and F2310",
      "(week-16 interim lock), which contribute pre-dose troughs only. The",
      "demographics of the population-PK analysis set are not printed; the",
      "summaries above come from the phase 3 study demographics tables of the",
      "clinical review. Female share is the pooled F2305 + F2310 figure."
    )
  )

  ini({
    # Review Table 4-5 'Parameters of final PK model' (PDF p. 273; source
    # Monolix pop_parameters.txt). Typical values refer to a 77 kg patient.
    lcl <- log(0.16); label("Clearance for a 77 kg patient (L/day)") # Table 4-5 'CL [L/day]' 0.16 (RSE 2%)
    lvc <- log(3.09); label("Central volume for a 77 kg patient (L)") # Table 4-5 'Vc [L]' 3.09 (RSE 3%)
    lq <- log(0.41); label("Intercompartmental clearance (L/day)") # Table 4-5 'Q1 [L/day]' 0.41 (RSE 9%)
    lvp <- log(2.38); label("Peripheral volume (L)") # Table 4-5 'Vp1 [L]' 2.38 (RSE 4%)
    lka <- fixed(log(0.18)); label("SC absorption rate constant (1/day)") # Table 4-5 'ka [1/day]' 0.18 (fixed); fixed from the psoriasis population PK model (review p. 31)
    lfdepot <- log(0.79); label("SC bioavailability (fraction)") # Table 4-5 'Fabs1 (bioavailability)' 79% (RSE 2%); logit-transformed in the fit, no IIV

    cov_wt_cl <- 0.83; label("Power exponent of body weight on CL (unitless)") # Table 4-5 'WT0 on CL' 0.83 (RSE 9%)
    cov_wt_vc <- 1.24; label("Power exponent of body weight on Vc (unitless)") # Table 4-5 'WT0 on Vc' 1.24 (RSE 11%)

    # Table 4-5 IIV is printed as Monolix std (SD of the log-scale random
    # effect): CL 0.32, Vc 0.3, Vp1 0.3; correlations CL-Vc 0.62, CL-Vp1 0.28,
    # Vc-Vp1 0.3. Variances = std^2; covariances = corr * std_i * std_j.
    etalcl + etalvc + etalvp ~ c(
      0.1024,
      0.05952, 0.09,
      0.02688, 0.027, 0.09
    ) # Table 4-5: var CL 0.32^2; cov CL-Vc 0.62*0.32*0.3; var Vc 0.3^2; cov CL-Vp 0.28*0.32*0.3; cov Vc-Vp 0.3*0.3*0.3; var Vp 0.3^2

    addSd <- 0.49; label("Additive residual error (ug/mL)") # Table 4-5 'Additive Error (std)' 0.49 (RSE 7%)
    propSd <- 0.16; label("Proportional residual error (fraction)") # Table 4-5 'Proportional error (std)' 0.16 (RSE 3%)
  })

  model({
    cl <- exp(lcl + etalcl) * (WT / 77)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 77)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    ka <- exp(lka)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot)

    # Dose in mg and volume in L give mg/L = ug/mL.
    Cc <- central / vc
    # Monolix 4.x 'combined' error model: SD = a + b * f (combined1).
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
