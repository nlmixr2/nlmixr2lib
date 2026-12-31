Choi_2020_amlodipine <- function() {
  description <- paste(
    "Two-compartment population PK model for oral amlodipine in 30 adult",
    "participants from a single-dose human pharmacology study (Choi 2020).",
    "Absorption is parallel mixed-input: fraction F1 (0.762) enters depot",
    "after lag time ALAG1 (0.51 h) with first-order rate ka (0.563 /h),",
    "and fraction 1 - F1 enters central directly as a zero-order infusion",
    "over duration D2 (2.36 h) after lag time ALAG2 (3.85 h), followed by",
    "two-compartment disposition and first-order elimination. Log-normal",
    "IIV on CL/F, Vc/F, Vp/F, ka, ALAG1, and F1 (with simulated F1 capped",
    "at 1 so 1 - F1 remains non-negative); proportional residual error",
    "only; no covariates. Each oral dose is supplied as two parallel event",
    "records: one to depot and one to central with rate = -2.",
    sep = " "
  )
  reference <- paste(
    "Choi S, Jeon S, Yim DS, Han S. Contribution of Trough Concentration",
    "Data in the Evaluation of Multiple-Dose Pharmacokinetics for Drugs",
    "with Delayed Distributional Equilibrium and Long Half-Life.",
    "Drug Des Devel Ther. 2020;14:811-821.",
    "doi:10.2147/DDDT.S236701.",
    sep = " "
  )
  vignette <- "Choi_2020_amlodipine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "amlodipine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "amlodipine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "amlodipine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    disease_state = paste(
      "Adult participants in a human pharmacology study (NCT02205151;",
      "baseline demographics and health status not tabulated in Choi 2020)"
    ),
    dose_range = paste(
      "Single oral 5 mg amlodipine tablet with 150 mL water at 09:00 after",
      "overnight fasting (co-administered with fimasartan; no PK interaction",
      "per Yi et al. 2011)"
    ),
    regions = "Republic of Korea (Seoul St. Mary's Hospital, Seoul)",
    co_medication = "Fimasartan (co-administered; no PK interaction with amlodipine)",
    notes = paste(
      "IRB approval KC14MDSF0427; ClinicalTrials.gov NCT02205151.",
      "Plasma samples collected pre-dose and at 1, 2, 3, 4, 6, 8, 12, 24,",
      "48, 72, 96, and 144 h post-dose (13 timepoints per subject; assayed",
      "by HPLC-MS/MS with validated range 0.2 to 32.0 ng/mL, LLOQ 0.2",
      "ng/mL). Baseline age, weight, sex, and race/ethnicity were not",
      "tabulated in Choi 2020 (Methods 'Actual Data'). Model was fitted in",
      "NONMEM 7.4 (FOCE-I) with 1,000-replicate bootstrap and used as the",
      "true model for 7-day multiple-dose SSE in PsN 4.9.0."
    )
  )

  ini({
    # ====================================================================
    # Final population PK parameter estimates -- Choi 2020 Table 2
    # 'Parameter Estimates of Final PK Model' (Results 'Amlodipine PK Model').
    # All structural parameters are estimated point values with %RSE and
    # 1,000-replicate bootstrap 95% CIs; none are fixed.
    # ====================================================================
    lcl <- log(36.4); label("Apparent oral clearance CL/F (L/h)") # Choi 2020 Table 2: CL/F = 36.4 L/h (RSE 3.30%, bootstrap median 36.5, 95% CI 34.3-38.5)
    lvc <- log(1150); label("Apparent central volume Vc/F (L)") # Choi 2020 Table 2: Vc/F = 1,150 L (RSE 5.89%, bootstrap median 1139, 95% CI 998-1270)
    lq <- log(118); label("Apparent intercompartmental clearance Q/F (L/h)") # Choi 2020 Table 2: Q/F = 118 L/h (RSE 13.0%, bootstrap median 119, 95% CI 91.8-154)
    lvp <- log(910); label("Apparent peripheral volume Vp/F (L)") # Choi 2020 Table 2: Vp/F = 910 L (RSE 7.33%, bootstrap median 922, 95% CI 791-1049)
    lka <- log(0.563); label("First-order absorption rate constant ka (1/h)") # Choi 2020 Table 2: ka = 0.563 /h (RSE 10.6%, bootstrap median 0.562, 95% CI 0.459-0.691)
    lf_first_order <- log(0.762); label("Fraction of dose absorbed via first-order pathway F1 (fraction)") # Choi 2020 Table 2: F1 = 0.762 (RSE 4.00%, bootstrap median 0.755, 95% CI 0.717-0.802)
    ld2 <- log(2.36); label("Duration of zero-order absorption D2 (h)") # Choi 2020 Table 2: D2 = 2.36 h (RSE 4.58%, bootstrap median 2.35, 95% CI 0.0328-2.73)
    ltlag <- log(0.51); label("Lag time of first-order absorption ALAG1 (h)") # Choi 2020 Table 2: ALAG1 = 0.51 h (RSE 4.22%, bootstrap median 0.515, 95% CI 0.461-0.576)
    ltlag2 <- log(3.85); label("Lag time of zero-order absorption ALAG2 (h)") # Choi 2020 Table 2: ALAG2 = 3.85 h (RSE 4.81%, bootstrap median 3.85, 95% CI 3.63-4.00)

    # ====================================================================
    # Between-subject variability -- Choi 2020 Table 2.
    # Methods 'Population PK Modeling' specifies P_i = P_TV * exp(eta_i)
    # with eta_i ~ N(0, omega_i^2); Table 2 reports omega^2 directly on
    # the variance scale (diagonal OMEGA; no off-diagonal covariances).
    # Note: Methods/Table 2 give F1 a log-normal random effect with
    # omega_F1^2 = 0.0178 (SD 0.1334). Because log-normal F1 has no upper
    # bound, P(F1 > 1) = 2.08%; the model body caps F1 at 1 via
    # min(ffo, 1) so the zero-order fraction 1 - F1 stays non-negative
    # while total bioavailable dose fraction remains 1.
    # ====================================================================
    etalcl ~ 0.0781 # Choi 2020 Table 2: omega_CL/F^2 = 0.0781 (RSE 17.6%, bootstrap median 0.0771, 95% CI 0.0528-0.104)
    etalvc ~ 0.0714 # Choi 2020 Table 2: omega_Vc/F^2 = 0.0714 (RSE 19.4%, bootstrap median 0.0713, 95% CI 0.0469-0.103)
    etalvp ~ 0.0481 # Choi 2020 Table 2: omega_Vp/F^2 = 0.0481 (RSE 27.5%, bootstrap median 0.0474, 95% CI 0.0216-0.0750)
    etalka ~ 0.308 # Choi 2020 Table 2: omega_ka^2 = 0.308 (RSE 18.1%, bootstrap median 0.299, 95% CI 0.202-0.418)
    etaltlag ~ 0.0555 # Choi 2020 Table 2: omega_ALAG1^2 = 0.0555 (RSE 34.7%, bootstrap median 0.0512, 95% CI 0.0224-0.0985)
    etalf_first_order ~ 0.0178 # Choi 2020 Table 2: omega_F1^2 = 0.0178 (RSE 36.6%, bootstrap median 0.0150, 95% CI 0.00480-0.0253)

    # ====================================================================
    # Residual error -- Choi 2020 Table 2 (proportional only, SD scale).
    # ====================================================================
    propSd <- 0.118; label("Proportional residual error sigma_prop (fraction)") # Choi 2020 Table 2: sigma_prop = 0.118 (RSE 7.69%, bootstrap median 0.118, 95% CI 0.104-0.136)
  })

  model({
    # Individual PK parameters (Choi 2020 Methods: P_i = P_TV * exp(eta_i))
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    ka <- exp(lka + etalka)
    f_first_order <- exp(lf_first_order + etalf_first_order)
    ffo_capped <- min(f_first_order, 1)
    d2 <- exp(ld2)
    tlag <- exp(ltlag + etaltlag)
    tlag2 <- exp(ltlag2)

    # Micro-constants for 2-compartment disposition
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 2-compartment ODE system with parallel first-order and zero-order
    # absorption (Choi 2020 Figure 2, Results 'Amlodipine PK Model').
    # Each oral dose must be entered as two parallel event records at the
    # same dosing time:
    #   (1) cmt = 'depot'   for the first-order arm (fraction F1, lag ALAG1, rate ka)
    #   (2) cmt = 'central' with rate = -2 for the zero-order arm
    #       (fraction 1 - F1, lag ALAG2, duration D2).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- ffo_capped
    alag(depot) <- tlag
    f(central) <- 1 - ffo_capped
    alag(central) <- tlag2
    dur(central) <- d2

    # Plasma amlodipine concentration in ng/mL:
    # dose in mg and vc in L give central/vc in mg/L (= ug/mL); * 1000 -> ng/mL.
    Cc <- (central / vc) * 1000
    Cc ~ prop(propSd)
  })
}
