Okour_2023_ambrisentan <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption,",
    "absorption lag time, and first-order elimination for oral ambrisentan",
    "in paediatric subjects aged 8 to <18 years with pulmonary arterial",
    "hypertension (Study AMB112529; PAGE 31, 2023, Abstr 10285). Apparent",
    "clearance and volume parameters scale allometrically with body weight",
    "referenced to 70 kg using theoretical exponents (0.75 on CL/F and Q/F;",
    "1 on Vc/F and Vp/F). Inter-individual variability and residual error",
    "were not reported in the conference abstract and are encoded as fixed(0)."
  )

  reference <- paste(
    "Okour M, Beerahee M, Farrell C, Lukas MA, Thapar MM.",
    "Population pharmacokinetic and exposure-response analysis for",
    "ambrisentan for the treatment of pulmonary arterial hypertension in",
    "paediatric subjects aged 8 to less than 18 years.",
    "PAGE 31 (2023) Abstr 10285 [www.page-meeting.org/?abstract=10285]."
  )

  vignette <- "Okour_2023_ambrisentan"

  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot       = list(analyte = "ambrisentan", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "ambrisentan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ambrisentan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Theoretical allometric scaling referenced to 70 kg: exponent 0.75 on",
        "CL/F and Q/F, and exponent 1 on Vc/F and Vp/F (Results). Observed",
        "weight range in Study AMB112529 was 20-77 kg, yielding CL/F of",
        "0.457-1.26 L/h and Vc/F of 3.51-13.5 L."
      ),
      source_name        = "body weight"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 39L,
    n_observations = 211L,
    n_studies      = 1L,
    age_range      = "8 to <18 years",
    weight_range   = "20-77 kg",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract",
    disease_state  = "Pulmonary arterial hypertension (PAH)",
    dose_range     = paste(
      "Low and high weight-adjusted oral ambrisentan dose groups",
      "(20 low-dose subjects, 111 observations; 19 high-dose subjects,",
      "100 observations; exact mg doses not printed in abstract)"
    ),
    notes          = paste(
      "24-week randomised, open-label Study AMB112529 (GlaxoSmithKline).",
      "Analysed in NONMEM v7.4.1 with PDx-Pop v5.2. Data and Results sections",
      "of PAGE 31 (2023) Abstr 10285. Sex balance, race/ethnicity, and",
      "age/weight medians were not reported in the conference abstract."
    )
  )

  ini({
    # Structural PK parameters for a 70 kg reference subject (PAGE 31 Abstr 10285, Results)
    lcl   <- log(1.17);  label("Apparent clearance CL/F at 70 kg (L/h)")                    # Results: CL/F = 1.17 (95% CI 1.04, 1.33) L/hr at 70 kg
    lvc   <- log(12.3);  label("Apparent central volume Vc/F at 70 kg (L)")                 # Results: Vc/F = 12.3 (95% CI 8.94, 16.8) L at 70 kg
    lvp   <- log(81.3);  label("Apparent peripheral volume Vp/F at 70 kg (L)")              # Results: Vp/F = 81.3 (95% CI 50.2, 132) L at 70 kg
    lq    <- log(0.457); label("Apparent inter-compartmental clearance Q/F at 70 kg (L/h)") # Results: Q/F = 0.457 (95% CI 0.302, 0.691) L/hr at 70 kg
    lka   <- log(2.46);  label("First-order absorption rate constant Ka (1/h)")             # Results: Ka = 2.46 (95% CI 1.49, 4.07) hr^-1
    ltlag <- log(0.525); label("Absorption lag time ALAG (h)")                              # Results: ALAG = 0.525 (95% CI 0.393, 0.700) hr

    # Allometric scaling exponents held at theoretical values (PAGE 31 Abstr 10285, Results).
    # Exponents 0.75 (clearances) and 1 (volumes) are confirmed for CL/F and Vc/F
    # by the reported 20-77 kg ranges (CL/F 0.457-1.26 L/h; Vc/F 3.51-13.5 L)
    # and extended to Q/F and Vp/F per standard theoretical allometry.
    cov_wt_cl_q  <- fixed(0.75); label("Allometric exponent of body weight (/70 kg) on CL/F and Q/F; theoretical value (unitless)") # Results: weight effect on CL/F held at theoretical allometric value (0.75); applied to Q/F as well
    cov_wt_vc_vp <- fixed(1);    label("Allometric exponent of body weight (/70 kg) on Vc/F and Vp/F; theoretical value (unitless)") # Results: weight effect on V/F held at theoretical allometric value (1; linear in weight); applied to Vp/F as well

    # Inter-individual variability was not reported in the PAGE 31 abstract.
    # Encoded as fixed(0) rather than class-typical placeholders; see vignette
    # Assumptions and deviations.
    etalcl   ~ fixed(0) # Results: IIV on CL/F not reported in abstract
    etalvc   ~ fixed(0) # Results: IIV on Vc/F not reported in abstract
    etalvp   ~ fixed(0) # Results: IIV on Vp/F not reported in abstract
    etalq    ~ fixed(0) # Results: IIV on Q/F not reported in abstract
    etalka   ~ fixed(0) # Results: IIV on Ka not reported in abstract
    etaltlag ~ fixed(0) # Results: IIV on ALAG not reported in abstract

    # Residual unexplained variability was not reported in the PAGE 31 abstract.
    # Encoded as fixed(0) rather than a placeholder; see vignette Assumptions and deviations.
    propSd <- fixed(0); label("Proportional residual SD; not reported in abstract (fraction)") # Results: residual error not reported in abstract
  })

  model({
    # 1. Theoretical allometric weight scaling (reference weight 70 kg)
    wt_cl <- (WT / 70)^cov_wt_cl_q
    wt_v  <- (WT / 70)^cov_wt_vc_vp

    # 2. Individual PK parameters
    cl   <- exp(lcl + etalcl) * wt_cl
    vc   <- exp(lvc + etalvc) * wt_v
    vp   <- exp(lvp + etalvp) * wt_v
    q    <- exp(lq + etalq) * wt_cl
    ka   <- exp(lka + etalka)
    tlag <- exp(ltlag + etaltlag)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment ODE system with first-order oral absorption
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                               k12 * central - k21 * peripheral1

    # 5. Absorption lag time
    alag(depot) <- tlag

    # 6. Observation and residual error (dose in mg, volume in L -> Cc in mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
