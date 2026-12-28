FDA_2015_aprepitant <- function() {
  description <- "Two-compartment population PK model with first-order absorption, formulation-specific absorption lag time, and nonlinear dose-dependent clearance for oral and intravenous aprepitant (Emend) in pediatric patients aged 0.5-19 years with CINV or PONV (Merck sponsor's final model run019, adopted by the FDA reviewer; FDA Pediatric Clinical Pharmacology Review for NDA 207865 ORIG-1 and NDA 21549 S-025, Appendix 2 Table 4). Systemic clearance scales allometrically with body weight (power 0.75, reference 70 kg), includes a fixed CYP3A4 maturation function adapted from Johnson et al. (2006) normalized to 23.5 years, and decreases with administered dose ((DOSE/80)^-0.394). Distribution volumes scale linearly with weight (70 kg reference), oral capsules carry an estimated 0.946 h lag time while oral suspension has zero lag, and residual error is additive on the log10 concentration scale (encoded as natural-log SD via lnorm)."
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Emend (aprepitant) NDA 207865 ORIG-1 (powder for oral suspension) and",
    "NDA 21549 S-025 (oral capsules efficacy supplement), Merck:",
    "Pediatric Clinical Pharmacology Review (OCP reviewer Elizabeth Shang,",
    "Team Leader Sue-Chih Lee) with Appendix 2 Pharmacometrics Review",
    "(Jian Wang, Team Leader Nitin Mehrotra), Section 3.1.3 Model, Table 4",
    "'Typical Population PK Parameters of Aprepitant in Pediatric Population -",
    "Final Population Pharmacokinetic Model' (Sponsor's final model run019,",
    "review pp. 35-36, adopted as final model on p. 43; Reference ID 3794566,",
    "signed 2015-07-20; approval / decision date 2015-12-17).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/207865%20aprepitant%20clinpharm-467340.pdf ;",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021549Orig1s025%20aprepitant%20clinpharm%20prea.pdf",
    sep = " "
  )
  vignette <- "FDA_2015_aprepitant"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(
      analyte  = "aprepitant",
      units    = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte  = "aprepitant",
      units    = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte  = "aprepitant",
      units    = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Allometric scaling normalized to 70 kg: power 0.75 (fixed) on CL and Q, power 1 (fixed) on Vc and Vp (Appendix 2 Section 3.1.3 pp. 35-36, Table 4 p. 36).",
      source_name        = "Weight"
    ),
    AGE = list(
      description        = "Postnatal age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Drives the fixed CYP3A4 ontogeny function on CL adapted from Johnson et al. (2006): F_age = 0.639 * AGE / (2.4 + AGE) + 0.42 (Appendix 2 Section 3.1.3 p. 35, Table 4 p. 36), which equals 1.0 at AGE = 23.59 years (review p. 36 reports 23.5 years). Validated across 0.5-19 years; the FDA reviewer cautions against extrapolating outside the studied age range (p. 43).",
      source_name        = "Age"
    ),
    DOSE = list(
      description        = "Administered aprepitant dose per occasion",
      units              = "mg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Dose-dependent nonlinear effect on systemic clearance normalized to 80 mg: (DOSE / 80)^cov_dose_cl with cov_dose_cl = -0.394 (Appendix 2 Section 3.1.3 p. 36, Table 4 p. 36). Supply the active occasion's dose in mg (e.g., 125 on Day 1 and 80 on Days 2-3 for adolescents; 3*WT on Day 1 and 2*WT on Days 2-3 for children <12 years) carried forward across each dosing interval with locf.",
      source_name        = "Dose"
    ),
    FORM_CAPSULE = list(
      description        = "Oral capsule formulation indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (oral suspension; zero absorption lag time)",
      notes              = "1 = oral capsule (lag time Tlag = 0.946 h on depot), 0 = oral suspension (Susp_Tlag = 0 h fixed on depot) or IV dosing directly into central (Appendix 2 Table 4 p. 36). Relative bioavailability F1 (0.990) and absorption rate Ka (0.447 1/h) are shared across oral capsules and oral suspension; IV doses enter central directly with bioavailability 1.",
      source_name        = "Formulation"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units       = "(binary)",
      type        = "binary",
      notes       = "Screened in the pediatric PopPK analysis (49.0% female, 72/147; Table 3 p. 35) and not retained: no clinically relevant effect on aprepitant PK parameters (Appendix 2 p. 40; Section 2.3.1 p. 11)."
    ),
    BMI = list(
      description = "Body mass index",
      units       = "kg/m^2",
      type        = "continuous",
      notes       = "Screened in the pediatric PopPK analysis and not retained: no clinically relevant association with aprepitant PK parameters (Appendix 2 p. 40; Section 2.3.1 p. 11)."
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 147L,
    n_studies      = 3L,
    n_observations = 1326L,
    age_range      = "0.5-19 years",
    age_median     = "7.9 years (mean 8.1 years, CV 69.0%)",
    weight_range   = "7-104 kg",
    weight_median  = "25 kg (mean 31.4 kg, CV 67.6%)",
    sex_female_pct = 49.0,
    race_ethnicity = c(White = 76.2, Black = 5.4, Asian = 1.4, NativeAmerican = 1.4, MultiEthnic = 15.6),
    disease_state  = "Pediatric patients with CINV (70.1%, n=103) or PONV (29.9%, n=44)",
    dose_range     = "Adolescents (12-17 yrs): 125/80/80 mg oral capsule QD (P097), 115 mg IV Day 1 + 80 mg oral suspension Days 2-3 (P134), or 40 mg capsule single dose (P148); Children (0.5-12 yrs): oral suspension single dose (47 or 74 mg/m^2, 1.3 mg/kg) or 3/2/2 mg/kg QD (P134, P148)",
    notes          = "Pooled from 3 pediatric clinical studies: P097 (CINV, N=18), P134 (CINV, N=85), and P148 (PONV, N=45). Section 3.1.2 text (p. 34) notes 148 completed subjects, whereas Tables 2 and 3 (p. 35) tabulate N=147 analyzed subjects (0.5-2 yrs n=30, 2-6 yrs n=35, 6-12 yrs n=32, 12-19 yrs n=50) contributing 1326 measurable plasma concentrations; formulation breakdown: 68.0% oral suspension, 19.7% IV solution, 12.2% oral capsules. Race was not retained as a covariate (76.2% White; p. 40)."
  )

  ini({
    # Structural PK parameters -- Appendix 2 Table 4 (p. 36), Sponsor's final model (run019)
    lcl     <- log(6.32)  ; label("Typical systemic clearance for a 70 kg, 23.5-year-old at 80 mg dose (L/h)") # Appendix 2 Table 4 p. 36: CL = 6.32 L/hr (SE 0.523, RSE 8.3%)
    lvc     <- log(42.9)  ; label("Central volume of distribution at 70 kg (L)")                               # Appendix 2 Table 4 p. 36: V2 = 42.9 L (SE 6.90, RSE 16.1%)
    lq      <- log(44.4)  ; label("Inter-compartmental clearance at 70 kg (L/h)")                              # Appendix 2 Table 4 p. 36: Q = 44.4 L/hr (SE 8.25, RSE 18.6%)
    lvp     <- log(56.5)  ; label("Peripheral volume of distribution at 70 kg (L)")                            # Appendix 2 Table 4 p. 36: V3 = 56.5 L (SE 6.66, RSE 11.8%)
    lka     <- log(0.447) ; label("First-order oral absorption rate constant (1/h)")                           # Appendix 2 Table 4 p. 36: Ka = 0.447 1/hr (SE 0.0688, RSE 15.4%)
    ltlag   <- log(0.946) ; label("Oral capsule absorption lag time (h)")                                      # Appendix 2 Table 4 p. 36: Caps_Tlag = 0.946 hr (SE 0.022, RSE 2.3%); Susp_Tlag = 0 fixed
    lfdepot <- log(0.990) ; label("Relative oral bioavailability (fraction)")                                  # Appendix 2 Table 4 p. 36: F1 = 0.990 (SE 0.100, RSE 10.1%)

    # Fixed allometric body-weight exponents -- Appendix 2 Section 3.1.3 pp. 35-36, Table 4 p. 36
    cov_wt_cl_q  <- fixed(0.75) ; label("Allometric body-weight exponent on CL and Q (unitless)")                # Appendix 2 Table 4 p. 36: (Weight/70)^0.75
    cov_wt_vc_vp <- fixed(1)    ; label("Allometric body-weight exponent on Vc and Vp (unitless)")               # Appendix 2 Table 4 p. 36: (Weight/70)^1

    # Estimated dose effect on clearance -- Appendix 2 Table 4 (p. 36)
    cov_dose_cl <- -0.394 ; label("Power exponent for administered dose effect on CL normalized to 80 mg (unitless)") # Appendix 2 Table 4 p. 36: Dose_CL = -0.394 (SE 0.0763, RSE 19.4%)

    # Inter-individual variability (diagonal OMEGA variances omega^2) -- Appendix 2 Table 4 (p. 36)
    # Table 4 footnote: 'iiv CV% were calculated as 100% x (w^2)^0.5'; printed estimates are omega^2 directly.
    # Table 4 fixes iivTlag = 0 (no eta on Tlag); omitted here rather than written as ~ fixed(0) so OMEGA stays positive definite.
    etalcl     ~ 0.324  # Appendix 2 Table 4 p. 36: iivCL = 0.324 (56.9% CV, SE 0.0738, RSE 22.8%, shrink 17.0%)
    etalvc     ~ 0.480  # Appendix 2 Table 4 p. 36: iivV2 = 0.480 (69.3% CV, SE 0.168, RSE 34.9%, shrink 35.6%)
    etalq      ~ 0.652  # Appendix 2 Table 4 p. 36: iivQ = 0.652 (80.7% CV, SE 0.345, RSE 52.9%, shrink 51.3%)
    etalvp     ~ 0.272  # Appendix 2 Table 4 p. 36: iivV3 = 0.272 (52.1% CV, SE 0.0806, RSE 29.6%, shrink 33.3%)
    etalka     ~ 0.907  # Appendix 2 Table 4 p. 36: iivKa = 0.907 (95.2% CV, SE 0.229, RSE 25.3%, shrink 28.6%)
    etalfdepot ~ 0.275  # Appendix 2 Table 4 p. 36: iivF1 = 0.275 (52.5% CV, SE 0.0893, RSE 32.4%, shrink 28.7%)

    # Residual error -- Appendix 2 Table 4 (p. 36): log10(Cobs) = log10(Cpred) + Log10ResErr, Log10ResErr SD = 0.168
    # Converted from log10 scale to natural-log SD for lnorm(): 0.168 * log(10) = 0.3868343
    expSd <- 0.168 * log(10) ; label("Log-scale residual error SD converted from log10 SD 0.168 (unitless)") # Appendix 2 Table 4 p. 36: Log10ResErr = 0.168 (SE 0.00816, RSE 4.90%, shrink 16.2%)
  })

  model({
    # 1. Derived covariate terms
    # Fixed CYP3A4 maturation function adapted from Johnson et al. (2006)
    # (Appendix 2 Section 3.1.3 p. 35, Table 4 p. 36); equals 1.0 at AGE = 23.59 years
    f_age_cl <- 0.639 * AGE / (2.4 + AGE) + 0.42

    # 2. Individual PK parameters
    ka     <- exp(lka + etalka)
    cl     <- exp(lcl + etalcl) * f_age_cl * (WT / 70)^cov_wt_cl_q * (DOSE / 80)^cov_dose_cl
    vc     <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp
    q      <- exp(lq  + etalq)  * (WT / 70)^cov_wt_cl_q
    vp     <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vc_vp
    fdepot <- exp(lfdepot + etalfdepot)
    tlag   <- FORM_CAPSULE * exp(ltlag)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system (amounts in mg, time in h)
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Oral bioavailability and formulation-specific lag time (doses to depot)
    f(depot)    <- fdepot
    alag(depot) <- tlag

    # 6. Observation and residual error
    # Central amount (mg) / Vc (L) = mg/L = ug/mL; multiply by 1000 for ng/mL
    Cc <- central / vc * 1000
    Cc ~ lnorm(expSd)
  })
}
