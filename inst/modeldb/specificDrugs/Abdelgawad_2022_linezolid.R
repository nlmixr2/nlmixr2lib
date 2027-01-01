Abdelgawad_2022_linezolid <- function() {
  description <- paste(
    "One-compartment population PK model for oral linezolid in plasma and",
    "lumbar cerebrospinal fluid (CSF) in HIV-positive adults with",
    "tuberculous meningitis receiving high-dose rifampicin (35 mg/kg/day)",
    "co-treatment (LASER-TBM study, PAGE 30 2022 Abstr 10052). Absorption is a",
    "Savic transit chain (mean transit time 0.234 h, estimated chain length",
    "4.27) feeding a first-order depot (ka 1.21 1/h); elimination from the",
    "central compartment is saturable Michaelis-Menten with maximal clearance",
    "6.82 L/h and Michaelis-Menten constant 33.3 mg/L, so Vmax = CLmax * km =",
    "227.1 mg/h. CLmax and central volume (41.5 L) are allometrically scaled",
    "on fat-free mass with a 45 kg reference (Table 1 median) and theory-based",
    "0.75 / 1 exponents. CSF is a hypothetical Sheiner-style effect",
    "compartment holding a concentration, equilibrating with plasma at",
    "0.192 1/h (equilibration half-life 3.61 h) toward a pseudo-partition",
    "coefficient PPC; PPC rises linearly with CSF total protein (fractional",
    "slope 1.38 per g/L) and plateaus at PPCmax = 0.377 once CSF protein",
    "reaches the estimated 0.979 g/L breakpoint. Random effects are",
    "between-subject variability on CLmax (10.2%), between-visit variability",
    "on CLmax across the day-3 and day-28 visits (21.5%), and between-occasion",
    "variability on ka (94.9%) and mean transit time (133%); all reported",
    "percentages are taken as omega standard deviations on the log scale.",
    "Residual error is combined proportional plus additive for plasma (19.6%,",
    "0.396 mg/L) and CSF (85.8%, 0.02 mg/L fixed). Interim PAGE 2022 fit",
    "preceding Abdelgawad_2024_linezolid."
  )
  reference <- paste(
    "Abdelgawad N, Wasserman S, Abdelwahab MT, Davis A, Stek C, Wiesner L,",
    "Wilkinson RJ, Denti P. Population Pharmacokinetic Modeling of Linezolid",
    "in Plasma and Cerebrospinal Fluid in Adults with Tuberculous Meningitis",
    "(LASER-TBM Study). PAGE 30 (2022) Abstr 10052",
    "[www.page-meeting.org/?abstract=10052].",
    sep = " "
  )
  vignette <- "Abdelgawad_2022_linezolid"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Issue #482. The `csf` state is an exception to the usual "states hold an
  # amount" rule: as shown in Poster Figure 1 and in the companion published
  # model Abdelgawad_2024_linezolid, the hypothetical Sheiner effect
  # compartment integrates a concentration directly
  # (d(csf)/dt = ke0 * (kp_csf * Cc - csf)), so its units are mg/L and not mg.
  paper_specific_parameters <- c("csf_total_protein_breakpoint")

  compartmentData <- list(
    depot = list(
      analyte = "linezolid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "linezolid",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    csf = list(
      analyte = "linezolid",
      units = "mg/L",
      specimen = "CSF",
      verified = TRUE
    )
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size descriptor for both maximal clearance CLmax",
        "(theory-based exponent 0.75 assumed) and central volume V",
        "(theory-based exponent 1 assumed), referenced to 45 kg -- the cohort",
        "median fat-free mass in poster Table 1 ('Fat-free mass, FFM 45",
        "(30 - 59) kg'). The poster states that clearance and volume were",
        "allometrically scaled by FFM without printing the exponents or",
        "reference value (Table 2 superscript b on CLmax and V was misprinted",
        "as the LLOQ footnote). Heights and FFM were available for 12/30 (40%)",
        "of participants; missing heights were imputed from weight and sex",
        "using a multiple regression model from a similar study (poster",
        "Methods). Users should supply FFM directly in kg."
      ),
      source_name = "FFM"
    ),
    CSF_TPRO = list(
      description = "Total protein concentration in lumbar cerebrospinal fluid",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the pseudo-partition coefficient PPC through a broken-stick",
        "relationship: PPC = PPCmax * max(0, 1 + slope * (min(CSF_TPRO,",
        "breakpoint) - breakpoint)), rising linearly with CSF total protein",
        "up to the estimated 0.979 g/L breakpoint and plateauing at PPCmax =",
        "0.377 thereafter (poster Table 2 and Figure 2). Poster Table 1",
        "reports CSF protein in g/L (median 1.46, range 0.310-55.0; available",
        "for 17/30 participants), Table 2 reports the breakpoint in mg/mL and",
        "slope in (mg/mL)^-1 (numerically identical to g/L and (g/L)^-1, since",
        "1 mg/mL = 1 g/L), and Figure 2's x-axis label misprints mg/L. Below",
        "0.254 g/L (below the observed dataset minimum) the linear segment",
        "would become negative, so the factor is floored at 0."
      ),
      source_name = "CSF protein"
    ),
    OCC = list(
      description = "Sampling-occasion index used for the between-occasion and between-visit random effects",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Poster Methods show two PK sampling visits (day 3 intensive and day",
        "28 sparse) and Table 2 reports between-visit variability on CLmax",
        "plus between-occasion variability on ka and MTT, without printing the",
        "total number of occasions. Aligned with the sibling model",
        "Abdelgawad_2024_linezolid for the same 30-subject LASER-TBM dataset",
        "(five occasions: occasions 1, 2, 5 map to the day-3 visit and",
        "occasions 3, 4 map to the day-28 visit) so identical event tables",
        "work on both models. For single-occasion simulation, set OCC = 1."
      ),
      source_name = "OCC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "27-56 years (median 40)",
    age_median = "40 years",
    weight_range = "30-96 kg (median 59 in poster Table 1; 60 in abstract text)",
    weight_median = "59 kg",
    height_range = "1.48-1.80 m (median 1.61; available for 12/30 participants)",
    ffm_range = "30-59 kg (median 45; available for 12/30 participants)",
    sex_female_pct = 40,
    race_ethnicity = "Not reported; enrolled from 4 public hospitals in South Africa",
    disease_state = paste(
      "HIV-associated tuberculous meningitis (TBM). All 30 participants were",
      "HIV-positive adults. Median CSF protein 1.46 g/L (range 0.310-55.0;",
      "available for 17/30 participants, poster Table 1)."
    ),
    dose_range = paste(
      "Oral linezolid 1200 mg once daily for the first 28 days, reduced to",
      "600 mg once daily for the next 28 days, co-administered with high-dose",
      "rifampicin (35 mg/kg/day) plus isoniazid, pyrazinamide, and ethambutol,",
      "with or without high-dose aspirin."
    ),
    regions = "South Africa (4 public hospitals)",
    notes = paste(
      "Phase 2b LASER-TBM trial PK analysis (PAGE 30, 2022, Abstr 10052).",
      "Thirty participants received linezolid, contributing 247 plasma",
      "concentrations (abstract text states 237) and 28 lumbar CSF",
      "concentrations. Intensive plasma sampling was done on day 3 (predose",
      "and 0.5, 1, 2, 3, 6, 8-10, and 24 h) and sparse plasma sampling on day",
      "28 (predose, 2, and 4 h), with one lumbar CSF sample per visit",
      "randomised to 1-3, 3-6, 6-10, or 24 h post-dose (LC-MS/MS LLOQ",
      "0.1 mg/L for both matrices). Baseline demographics are poster Table 1."
    )
  )

  ini({
    # --- Structural parameters from PAGE 2022 poster Table 2 (empirical 95%
    # CIs from SIR). The poster parameterises saturable elimination on maximal
    # clearance CLmax = 6.82 L/h and Michaelis-Menten constant km = 33.3 mg/L,
    # and Figure 1 writes the plasma elimination rate constant as
    # (Vmax / (km + Cp)) / V with Vmax = CLmax * km = 227.106 mg/h. Because km
    # carries no random effect, an eta on Vmax is mathematically identical to
    # an eta on CLmax.
    lvmax <- log(6.82 * 33.3)
    label("Michaelis-Menten maximum elimination rate at FFM = 45 kg, Vmax = CLmax * km (mg/h)")  # Poster Table 2 CLmax 6.82 (5.94-7.82) L/h and km 33.3 (20.5-48.7) mg/L
    lkm <- log(33.3)
    label("Michaelis-Menten constant, linezolid concentration at half of CLmax (mg/L)")          # Poster Table 2 km 33.3 (20.5-48.7) mg/L
    lvc <- log(41.5)
    label("Central volume of distribution at FFM = 45 kg (L)")                                   # Poster Table 2 V 41.5 (39.1-44.0) L
    lka <- log(1.21)
    label("First-order absorption rate constant from depot to central (1/h)")                    # Poster Table 2 ka 1.21 (0.894-1.70) 1/h
    lmtt <- log(0.234)
    label("Mean transit time through the absorption transit chain (h)")                          # Poster Table 2 MTT 0.234 (0.132-0.339) h
    lntr <- log(4.27)
    label("Number of absorption transit compartments in the Savic chain (unitless)")             # Poster Table 2 NN 4.27 (2.02-6.92)
    lfdepot <- fixed(log(1))
    label("Oral bioavailability (fraction)")                                                     # Poster Table 2 F 1 Fixed

    # --- CSF effect-compartment parameters (Poster Table 2).
    lke0 <- log(0.192)
    label("Plasma-to-CSF equilibration rate constant (1/h)")                                     # Poster Table 2 k_P-CSF 0.192 (0.0980-0.284) 1/h; footnote c t1/2 3.61 (2.44-7.07) h
    lkp_csf <- log(0.377)
    label("Maximal pseudo-partition coefficient of CSF relative to plasma (fraction)")           # Poster Table 2 PPC 0.377 (0.284-0.507)

    # --- Covariate effects.
    # Unlike the later Abdelgawad_2024_linezolid paper (where intercept = 0 was
    # fixed so slope = 1 / breakpoint), the PAGE 2022 poster estimated BOTH the
    # CSF protein breakpoint (0.979 mg/mL) and the fractional slope (1.38 per
    # mg/mL) freely with separate 95% CIs in Table 2. Poster Figure 2 confirms
    # PPC = PPCmax * (1 + slope * (CSF_TPRO - breakpoint)) below the breakpoint,
    # crossing zero near CSF_TPRO = 0.254 g/L and reaching 0.377 at 0.979 g/L.
    csf_total_protein_breakpoint <- 0.979
    label("CSF total protein breakpoint at which PPC reaches its plateau (g/L)")                 # Poster Table 2 CSF protein max PPC 0.979 (0.718-1.36) mg/mL (1 mg/mL = 1 g/L)
    cov_csf_tpro_kp_csf <- 1.38
    label("Fractional slope of CSF total protein effect on PPC below breakpoint (1/(g/L))")      # Poster Table 2 CSF protein effect on PPC slope 1.38 (0.799-2.08) (mg/mL)^-1
    cov_ffm_vmax <- fixed(0.75)
    label("Allometric exponent of fat-free mass on Vmax, theory-based assumed (unitless)")       # Poster Results: FFM allometry on CL and V; exponents not printed, theory-based 0.75 assumed
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on central volume, theory-based assumed (unitless)") # Poster Results: FFM allometry on CL and V; exponents not printed, theory-based 1 assumed

    # --- Random effects (Poster Table 2). Consistent with UCT Pharmacometrics
    # reporting and the companion Abdelgawad_2024_linezolid control stream, the
    # tabulated percentages are omega standard deviations on the log scale
    # (100 * sqrt(omega^2)), so variances are (percentage / 100)^2.
    etalvmax ~ 0.010404
    label("Between-subject variability in CLmax (log-scale variance)")                           # Poster Table 2 BSV in CLmax 10.2% (6.32-13.0); 0.102^2

    # Between-visit variability on CLmax across day-3 and day-28 PK visits.
    etabvv_vmax_1 ~ 0.046225
    label("Between-visit variability in CLmax at the day-3 visit (log-scale variance)")          # Poster Table 2 BVV in CLmax 21.5% (16.7-26.8); 0.215^2
    etabvv_vmax_2 ~ fix(0.046225)                                                                # Day-28 visit BVV variance pinned equal to day-3 visit

    # Between-occasion variability on ka and MTT across five occasions
    # (occasion structure aligned with sibling Abdelgawad_2024_linezolid).
    etaiov_ka_1 ~ 0.900601
    label("Between-occasion variability in ka, occasion 1 (log-scale variance)")                 # Poster Table 2 BOV in ka 94.9% (71.3-119); 0.949^2
    etaiov_ka_2 ~ fix(0.900601)                                                                  # Occasion 2 BOV ka variance pinned equal to occasion 1
    etaiov_ka_3 ~ fix(0.900601)                                                                  # Occasion 3 BOV ka variance pinned equal to occasion 1
    etaiov_ka_4 ~ fix(0.900601)                                                                  # Occasion 4 BOV ka variance pinned equal to occasion 1
    etaiov_ka_5 ~ fix(0.900601)                                                                  # Occasion 5 BOV ka variance pinned equal to occasion 1
    etaiov_mtt_1 ~ 1.7689
    label("Between-occasion variability in mean transit time, occasion 1 (log-scale variance)")  # Poster Table 2 BOV in MTT 133% (96.0-169); 1.33^2
    etaiov_mtt_2 ~ fix(1.7689)                                                                   # Occasion 2 BOV MTT variance pinned equal to occasion 1
    etaiov_mtt_3 ~ fix(1.7689)                                                                   # Occasion 3 BOV MTT variance pinned equal to occasion 1
    etaiov_mtt_4 ~ fix(1.7689)                                                                   # Occasion 4 BOV MTT variance pinned equal to occasion 1
    etaiov_mtt_5 ~ fix(1.7689)                                                                   # Occasion 5 BOV MTT variance pinned equal to occasion 1

    # --- Residual error (Poster Table 2), one combined proportional-plus-
    # additive model per matrix. CSF additive error was held at 20% of the
    # 0.1 mg/L LLOQ (footnote d).
    propSd <- 0.196
    label("Proportional residual error for plasma linezolid (fraction)")                         # Poster Table 2 Proportional error 19.6% (17.7-22.7)
    addSd <- 0.396
    label("Additive residual error for plasma linezolid (mg/L)")                                 # Poster Table 2 Additive error 0.396 (0.195-0.574) mg/L
    propSd_Ccsf <- 0.858
    label("Proportional residual error for CSF linezolid (fraction)")                            # Poster Table 2 Proportional error CSF 85.8% (68.8-97.1)
    addSd_Ccsf <- fixed(0.02)
    label("Additive residual error for CSF linezolid, 20% of LLOQ (mg/L)")                       # Poster Table 2 Additive error 0.02 Fixed mg/L; footnote d 20% of LLOQ
  })

  model({
    # 1. Occasion indicators (aligned with Abdelgawad_2024_linezolid).
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)

    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2 + oc3 * etaiov_ka_3 +
      oc4 * etaiov_ka_4 + oc5 * etaiov_ka_5
    iov_mtt <- oc1 * etaiov_mtt_1 + oc2 * etaiov_mtt_2 + oc3 * etaiov_mtt_3 +
      oc4 * etaiov_mtt_4 + oc5 * etaiov_mtt_5

    # Between-visit variability on CLmax: occasions 1, 2, 5 belong to the day-3
    # visit and occasions 3, 4 belong to the day-28 visit.
    bvv_vmax <- (oc1 + oc2 + oc5) * etabvv_vmax_1 + (oc3 + oc4) * etabvv_vmax_2

    # 2. Individual parameters. CLmax and V are allometrically scaled on
    # fat-free mass referenced to the Table 1 cohort median (45 kg); because
    # Vmax = CLmax * km and km is not scaled, Vmax inherits the CLmax exponent.
    vmax <- exp(lvmax + etalvmax + bvv_vmax) * (FFM / 45)^cov_ffm_vmax
    km <- exp(lkm)
    vc <- exp(lvc) * (FFM / 45)^cov_ffm_vc
    ka <- exp(lka + iov_ka)
    mtt <- exp(lmtt + iov_mtt)
    ntr <- exp(lntr)
    ke0 <- exp(lke0)
    fdepot <- exp(lfdepot)

    # 3. Pseudo-partition coefficient. Broken-stick function of CSF total
    # protein with freely estimated breakpoint (0.979 g/L) and fractional slope
    # (1.38 per g/L): PPC = PPCmax * (1 + slope * (CSF_TPRO - breakpoint)) for
    # CSF_TPRO <= breakpoint, plateauing at PPCmax above the breakpoint.
    # Floored at 0 to prevent negative PPC below the extrapolated x-intercept
    # (0.979 - 1 / 1.38 = 0.254 g/L, below the observed dataset minimum).
    csf_tpro_eff <- max(
      0,
      1 + cov_csf_tpro_kp_csf * (min(CSF_TPRO, csf_total_protein_breakpoint) -
        csf_total_protein_breakpoint)
    )
    kp_csf <- exp(lkp_csf) * csf_tpro_eff

    # 4. ODE system (Poster Figure 1).
    Cc <- central / vc

    # Savic transit-compartment absorption feeding the first-order gut depot;
    # f(depot) <- 0 prevents the dose from also entering depot as a bolus.
    d/dt(depot) <- transit(ntr, mtt, fdepot) - ka * depot
    d/dt(central) <- ka * depot - vmax * Cc / (km + Cc)
    # The CSF effect compartment integrates a concentration directly (mg/L).
    d/dt(csf) <- ke0 * (kp_csf * Cc - csf)

    f(depot) <- 0

    # 5. Observations and residual error.
    Ccsf <- csf
    Cc ~ add(addSd) + prop(propSd)
    Ccsf ~ add(addSd_Ccsf) + prop(propSd_Ccsf)
  })
}
