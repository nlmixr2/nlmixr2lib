Lignet_2022_bortezomib_platelet_budding <- function() {
  description <- "Semi-mechanistic PK/PD model of bortezomib-induced thrombocytopenia via reversible inhibition of new platelet budding from megakaryocytes (last transit step) in adults with relapsed multiple myeloma (Lignet 2022). Adult three-compartment IV bortezomib PK parameters are scaled from the pediatric population PK model of Hanley 2017 using linear BSA allometry (b = 1, pediatric reference 1.30 m^2 to adult reference 1.62 m^2) and held constant to drive a five-compartment Friberg thrombocytopenia chain (proliferating progenitors, three maturation transit compartments, and circulating platelets) in which bortezomib linearly inhibits transfer from the third transit compartment into circulation."
  reference <- paste(
    "Lignet F, Becker AD, Gimmi C, Rohdich F, El Bawab S.",
    "Using thrombocytopenia modeling to investigate the mechanisms underlying platelet depletion induced by pan-proteasome inhibitors.",
    "CPT Pharmacometrics Syst Pharmacol. 2022;11(5):594-603.",
    "doi:10.1002/psp4.12743.",
    "Adult bortezomib PK scaled from Hanley MJ, Mould DR, Taylor TJ, et al.",
    "J Clin Pharmacol. 2017;57(9):1183-1193. doi:10.1002/jcph.906;",
    "see modellib('Hanley_2017_bortezomib').",
    "Companion myelosuppression mechanism in the same paper:",
    "modellib('Lignet_2022_bortezomib_myelosuppression').",
    sep = " "
  )
  vignette <- "Lignet_2022_bortezomib_thrombocytopenia"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL",
    platelets = "10^9/L"
  )

  compartmentData <- list(
    central = list(
      analyte = "bortezomib",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "bortezomib",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "bortezomib",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    prol = list(
      analyte = "proliferating platelet progenitor cells",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "maturing platelet precursors (transit 1)",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "maturing platelet precursors (transit 2)",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "maturing platelet precursors (transit 3)",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    circ = list(
      analyte = "circulating platelets",
      units = "10^9/L",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed. Lignet 2022 Table 1 tabulates the adult bortezomib PK",
        "parameters per square meter of BSA (L/h/m^2 for clearances and L/m^2",
        "for volumes), obtained by scaling Hanley 2017 pediatric parameters",
        "(BSA_pediatric = 1.30 m^2) to adults (BSA_adult = 1.62 m^2 per FDA",
        "2005 guidance) with allometric exponent b = 1. Multiplying each",
        "Table 1 value by individual BSA yields total clearances (L/h) and",
        "volumes (L) so doses are supplied in standard mg (e.g., 1.3 mg/m^2",
        "* 1.62 m^2 = 2.106 mg for the reference adult)."
      ),
      source_name = "BSA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 2L,
    age_median = "59-62 years",
    sex_female_pct = 44,
    race_ethnicity = "White/European American 69%-81% (Lonial 2005; Reece 2011)",
    disease_state = "Relapsed multiple myeloma (MM)",
    dose_range = "1.3 mg/m^2 IV bolus twice weekly (Days 1, 4, 8, and 11) in 21-day cycles for up to 8 cycles",
    bsa_reference = "1.62 m^2 adult reference (FDA 2005 guidance), scaled from 1.30 m^2 pediatric reference (Hanley 2017)",
    baseline_platelets = "Mean 167.2 x 10^9/L (Lonial 2005)",
    notes = paste(
      "Digitized literature aggregate profiles (no individual patient data):",
      "mean platelet counts over 8 cycles from patients with relapsed/refractory",
      "MM in Lonial et al. (2005) Blood 106(12):3777-3784, and mean bortezomib",
      "plasma concentration profiles on Days 1 and 11 of Cycles 1 and 3 from",
      "n = 12 patients in Reece et al. (2011) Cancer Chemother Pharmacol",
      "67(1):57-67. Sex reported as 55%-57% male (43%-45% female). Adult PK",
      "parameters were scaled from Hanley et al. (2017) pediatric popPK",
      "(n = 104, age 2-16 years; Supplement 1 Table S1). PD modeling was",
      "performed in Phoenix WinNonLin version 6.4 (Certara). Note that the",
      "estimated MTT (846 h) is 6-fold above the published myelosuppression",
      "range (37-134 h), though the fit achieved lower AIC/BIC than the",
      "myelosuppression model (Table S2: AIC 2013 vs 2037)."
    )
  )

  ini({
    # --------------------------------------------------------------------
    # Adult bortezomib PK layer -- Lignet 2022 Table 1 (scaled from Hanley
    # 2017 pediatric popPK in Supplement 1 Table S1 via
    # P_adult_per_m2 = (P_ped / 1.30) * (1.62 / 1.30) and held constant
    # while fitting platelet counts). Units per m^2 of BSA.
    # --------------------------------------------------------------------
    lcl  <- fixed(log(9.2));   label("Adult bortezomib clearance per BSA; scaled from Hanley 2017 (L/h/m^2)")                        # Lignet 2022 Table 1: CL = 9.2 L/h/m^2
    lvc  <- fixed(log(9.6));   label("Adult bortezomib central volume per BSA; scaled from Hanley 2017 (L/m^2)")                    # Lignet 2022 Table 1: V1 = 9.6 L/m^2
    lq   <- fixed(log(24.7));  label("Adult bortezomib first intercompartmental clearance per BSA; scaled from Hanley 2017 (L/h/m^2)")  # Lignet 2022 Table 1: Q2 = 24.7 L/h/m^2
    lvp  <- fixed(log(31.2));  label("Adult bortezomib first peripheral volume per BSA; scaled from Hanley 2017 (L/m^2)")           # Lignet 2022 Table 1: V2 = 31.2 L/m^2
    lq2  <- fixed(log(25.5));  label("Adult bortezomib second intercompartmental clearance per BSA; scaled from Hanley 2017 (L/h/m^2)") # Lignet 2022 Table 1: Q3 = 25.5 L/h/m^2
    lvp2 <- fixed(log(934.6)); label("Adult bortezomib second peripheral volume per BSA; scaled from Hanley 2017 (L/m^2)")          # Lignet 2022 Table 1: V3 = 934.6 L/m^2

    # --------------------------------------------------------------------
    # Thrombocytopenia PD layer (inhibition of platelet budding mechanism)
    # -- Lignet 2022 Table 2, 'Inhibition of platelet budding' /
    # 'Bortezomib' column. Table 2 prints gamma = 0.16 (0) with 0% CV and
    # no FIX flag, and Supplement 2 Table S2 gives -2LL = 2003, AIC = 2013
    # (5 estimated parameters = 4 structural + 1 residual error, identical
    # parameter count to the myelosuppression fit), consistent with a
    # boundary estimate; encoded as estimated.
    # --------------------------------------------------------------------
    lpow_feedback <- log(0.16); label("Feedback exponent gamma on (Circ0 / Circ) (unitless)")        # Lignet 2022 Table 2: gamma = 0.16 (0% CV; Table S2 AIC counts 5 parameters)
    lmtt   <- log(846);  label("Mean transit time MTT = 4 / Ktr (h)")                         # Lignet 2022 Table 2: MTT = 846 h (13.3% CV)
    lrbase <- log(135);  label("Initial baseline circulating platelet count Circ0 (10^9/L)")  # Lignet 2022 Table 2: Circ0 = 135 x 10^9/L (3.6% CV)
    lslope <- log(0.5);  label("Linear bortezomib effect slope on platelet budding (mL/ng)")  # Lignet 2022 Table 2: Slope = 0.5 (6.6% CV); units mL/ng confirmed against Fig 3

    # --------------------------------------------------------------------
    # Residual error -- NOT reported in Lignet 2022 or Supplements 1-2.
    # Supplement 2 Table S2 reports -2LL = 2003, AIC = 2013 (5 parameters =
    # 4 structural + 1 residual error), and Figure S2.2 shows IWRES, but
    # neither the error structure nor magnitude was published. Held at zero
    # for deterministic simulation; see vignette Assumptions and deviations.
    # --------------------------------------------------------------------
    addSd_PLT <- fixed(0); label("Additive residual SD on platelet count; unreported in source (10^9/L)") # Not published in Lignet 2022 or Supplements 1-2
  })

  model({
    # 1. Individual PK parameters scaled by BSA (m^2)
    cl  <- exp(lcl)  * BSA
    vc  <- exp(lvc)  * BSA
    q   <- exp(lq)   * BSA
    vp  <- exp(lvp)  * BSA
    q2  <- exp(lq2)  * BSA
    vp2 <- exp(lvp2) * BSA

    # 2. Micro-constants and three-compartment IV PK (Hanley 2017 / Lignet 2022 Table 1)
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central)     <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1
    d/dt(peripheral2) <-  k13 * central - k31 * peripheral2

    # central is in mg and vc in L -> central/vc is mg/L; * 1000 gives ng/mL (Fig 2a)
    Cc <- 1000 * central / vc

    # 3. PD parameters (Lignet 2022 Table 2; Kprol = Kcirc = Ktr = 4 / MTT)
    pow_feedback <- exp(lpow_feedback)
    mtt   <- exp(lmtt)
    rbase <- exp(lrbase)
    slope <- exp(lslope)
    ktr   <- 4 / mtt

    # Linear drug effect on platelet budding from the final transit
    # compartment (Lignet 2022 Eqs. 7-8; literal unclamped 1 - slope * Cc
    # reproduces Fig 3 top-right panel)
    edrug <- slope * Cc

    # 4. Five-compartment Friberg thrombocytopenia chain (Lignet 2022 Eqs. 1-5, 7-8)
    d/dt(prol)     <- ktr * prol * (rbase / circ)^pow_feedback - ktr * prol
    d/dt(transit1) <- ktr * prol - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3 * (1 - edrug)
    d/dt(circ)     <- ktr * transit3 * (1 - edrug) - ktr * circ

    prol(0)     <- rbase
    transit1(0) <- rbase
    transit2(0) <- rbase
    transit3(0) <- rbase
    circ(0)     <- rbase

    # 5. Circulating platelet observation (10^9/L)
    PLT <- circ
    PLT ~ add(addSd_PLT)
  })
}
