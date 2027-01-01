Sterle_2024_olaparib_hb <- function() {
  description <- "Population PK/PD model of olaparib-induced anaemia in adults (mostly women with BRCA1/2-mutated ovarian cancer) followed in routine care (Sterle 2024). PK: the one-compartment popPK model of Sterle_2024_olaparib (tablet and capsule absorption, age effect on CL/F), fixed because the PK/PD fit was sequential. PD: Friberg-type haemoglobin model -- a proliferating stem-cell pool, three maturation transit compartments and circulating haemoglobin, with kprol = ktr = khb = 4 / MTT, MTT fixed at 120 h, a (HB0 / HB)^gamma feedback on proliferation and a linear olaparib effect (1 - slope * Cc) inhibiting proliferation. Log-normal IIV on HB0 and the slope; additive residual error on log-transformed haemoglobin."
  reference <- paste(
    "Sterle M, Puszkiel A, Burlot C, Pereira E, Bellesoeur A, De Percin S, Beinse G, Fumet JD,",
    "Favier L, Niogret J, Blanchet B, Royer B, Bengrine-Lefevre L, Schmitt A. (2024).",
    "Improving olaparib exposure to optimize adverse effects management.",
    "Therapeutic Advances in Medical Oncology 16:17588359241248328.",
    "doi:10.1177/17588359241248328.",
    sep = " "
  )
  vignette <- "Sterle_2024_olaparib"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L", hb = "g/dL")
  # Unit notes. The drug-effect slope is in L/mg (Table 3), so it multiplies
  # the olaparib concentration in mg/L (= ug/mL; the paper reports ng/mL).
  # Haemoglobin and every compartment of the maturation chain are in g/dL.
  # Red-cell transfusions were coded as a 2 g/dL bolus into hb (Supplemental
  # Material 3: 'amount = 2 in the datafile').

  dosing <- c("depot", "depot2", "hb")

  compartmentData <- list(
    depot = list(analyte = "olaparib", units = "mg", specimen = "administration site", verified = TRUE),
    depot2 = list(analyte = "olaparib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "olaparib", units = "mg", specimen = "plasma", verified = TRUE),
    prol = list(
      analyte = "erythroid stem cells (haemoglobin equivalents)",
      units = "g/dL",
      specimen = "tissue",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "maturing red cells (haemoglobin equivalents)",
      units = "g/dL",
      specimen = "tissue",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "maturing red cells (haemoglobin equivalents)",
      units = "g/dL",
      specimen = "tissue",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "maturing red cells (haemoglobin equivalents)",
      units = "g/dL",
      specimen = "tissue",
      verified = TRUE
    ),
    hb = list(analyte = "haemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list(
    AGE = list(
      description = "Age at olaparib initiation",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only through the fixed PK layer: power effect on CL/F centred on the popPK-cohort median 64.5 years (Table 2, Supplemental Material 5).",
      source_name = "Age"
    )
  )

  covariatesDataExcluded <- list(
    TUMTP_OVARIAN = list(
      description = "Ovarian cancer (versus breast and pancreatic cancer)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = breast or pancreatic cancer",
      notes = "Results 'Haemoglobin model': the only significant covariate on HB0 (OFV drop 20.61; HB0 IIV fell by 0.76%) but not retained as clinically significant. No estimate is reported.",
      source_name = "type of cancer"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 38L,
    n_studies = 1L,
    age_range = "28-89 years (median 64.5)",
    weight_range = "43-84 kg (median 57.6)",
    sex_female_pct = 97.3,
    disease_state = "Patients treated with olaparib in routine care for BRCA1/2-mutated (92.1%) or HRD-positive/BRCA-wild-type (7.9%) cancers: ovarian (79%), breast (10.5%), pancreatic (2.6%), other (7.9%); 24.4% co-treated with bevacizumab. Baseline haemoglobin median 11.3 (7.9-13.6) g/dL.",
    dose_range = "Oral olaparib at the dose prescribed in routine care (labelled regimens 300 mg twice daily for tablets and 400 mg twice daily for capsules).",
    regions = "France (Georges-Francois Leclerc Centre, Dijon, and hospitals in the Paris area)",
    observations = "Haemoglobin over the first 3 months of treatment (at least three observations per patient); red-cell transfusions recorded as 2 g/dL inputs.",
    notes = "Retrospective therapeutic-drug-monitoring cohort (Table 1, Supplemental Material 6). Sequential PK/PD: individual popPK parameters entered the PK/PD fit as regressors (Methods). Estimated with SAEM in Monolix 2023R1."
  )

  ini({
    # ---- PK layer: Sterle_2024_olaparib, Table 2 'Final model'; fixed (sequential fit) ----
    lka <- fixed(log(1.17)); label("First-order absorption rate constant, tablet formulation (1/h)") # Table 2: Ka tablet pop = 1.17 /h
    lka_depot2 <- fixed(log(0.598)); label("First-order absorption rate constant, capsule formulation (1/h)") # Table 2: Ka capsule pop = 0.598 /h
    lcl <- fixed(log(5.95)); label("Apparent clearance CL/F at age 64.5 years (L/h)") # Table 2: Cl/Fpop = 5.95 L/h
    lvc <- fixed(log(49.8)); label("Apparent volume of distribution V/F (L)") # Table 2: V/Fpop = 49.8 L
    cov_age_cl <- fixed(-0.957); label("Exponent of the (AGE / 64.5 years) power effect on CL/F (unitless)") # Table 2: 'beta Cl-logt(Age)' = -0.957

    # ---- PD: Table 3 'Final model' ----
    lrbase <- log(11.62); label("Baseline haemoglobin HB0 (g/dL)") # Table 3: HB0pop = 11.62 g/dL (RSE 1.35%)
    lmtt <- fixed(log(120)); label("Mean transit time through the maturation chain MTT (h)") # Table 3: MTTpop = 120 h (Fixed); Results: fixed to the 5-day red-cell maturation time
    lkinhib <- log(0.00056); label("Slope of the linear olaparib inhibition of stem-cell proliferation (L/mg)") # Table 3: SLOPEHBpop = 0.00056 L/mg (RSE 30.3%)
    lpow_feedback <- log(0.027); label("Feedback exponent gamma on (HB0 / HB) (unitless)") # Table 3: gamma pop = 0.027 (RSE 43.2%)

    # PK IIV carried from Table 2 and fixed; PD IIV from Table 3. Both tables
    # give CV% = sqrt(exp(omega^2) - 1), so omega^2 = log(1 + CV^2).
    etalcl ~ fixed(log(1 + 0.404^2)) # Table 2: IIV CL = 40.4% CV
    etalvc ~ fixed(log(1 + 0.25^2)) # Table 2: IIV V = 25% CV
    etalrbase ~ log(1 + 0.0554^2) # Table 3: IIV HB0 = 5.54% CV (RSE 22.6%)
    etalkinhib ~ log(1 + 1.2426^2) # Table 3: IIV SLOPE_HB = 124.26% CV (RSE 23.1%)

    # Supplemental Material 3: additive error on log-transformed haemoglobin.
    expSd_hb <- 0.097; label("Additive residual error on log haemoglobin, SD on the log scale (unitless)") # Table 3: B = 0.097 (RSE 5.28%)
  })

  model({
    # ---- PK (Sterle_2024_olaparib) ----
    ka <- exp(lka)
    ka_depot2 <- exp(lka_depot2)
    cl <- exp(lcl + etalcl) * (AGE / 64.5)^cov_age_cl
    vc <- exp(lvc + etalvc)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(depot2) <- -ka_depot2 * depot2
    d/dt(central) <- ka * depot + ka_depot2 * depot2 - kel * central
    Cc <- central / vc

    # ---- PD individual parameters ----
    rbase <- exp(lrbase + etalrbase)
    mtt <- exp(lmtt)
    kinhib <- exp(lkinhib + etalkinhib)
    pow_feedback <- exp(lpow_feedback)
    # Supplemental Material 3: ktr = (3 + 1) / MTT and kprol = ktr = khb.
    ktr <- 4 / mtt

    # ---- Friberg haemoglobin chain (Figure 1, Supplemental Material 3) ----
    edrug <- kinhib * Cc
    feedback <- (rbase / hb)^pow_feedback
    d/dt(prol) <- ktr * prol * (1 - edrug) * feedback - ktr * prol
    d/dt(transit1) <- ktr * prol - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(hb) <- ktr * transit3 - ktr * hb

    # Supplemental Material 3: at t = 0 every compartment equals HB0.
    prol(0) <- rbase
    transit1(0) <- rbase
    transit2(0) <- rbase
    transit3(0) <- rbase
    hb(0) <- rbase

    hb ~ lnorm(expSd_hb)
  })
}
