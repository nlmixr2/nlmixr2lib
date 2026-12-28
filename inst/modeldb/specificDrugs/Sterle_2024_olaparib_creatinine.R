Sterle_2024_olaparib_creatinine <- function() {
  description <- "Population PK/PD model of olaparib-induced increase in serum creatinine in adults (mostly women with BRCA1/2-mutated ovarian cancer) followed in routine care (Sterle 2024). PK: the one-compartment popPK model of Sterle_2024_olaparib (tablet and capsule absorption, age effect on CL/F), fixed because the PK/PD fit was sequential. PD: indirect-response (turnover) model of serum creatinine with zero-order input kin = kout * CREAT0 and first-order elimination kout inhibited linearly by olaparib (1 - slope * Cc), reflecting OCT2 / MATE inhibition of tubular creatinine secretion. Log-normal IIV on CREAT0, kout and the slope; additive residual error on log-transformed creatinine."
  reference <- paste(
    "Sterle M, Puszkiel A, Burlot C, Pereira E, Bellesoeur A, De Percin S, Beinse G, Fumet JD,",
    "Favier L, Niogret J, Blanchet B, Royer B, Bengrine-Lefevre L, Schmitt A. (2024).",
    "Improving olaparib exposure to optimize adverse effects management.",
    "Therapeutic Advances in Medical Oncology 16:17588359241248328.",
    "doi:10.1177/17588359241248328.",
    sep = " "
  )
  vignette <- "Sterle_2024_olaparib"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L", creatinine = "umol/L")
  # Unit notes. The drug-effect slope is in L/mg (Table 4), so it multiplies
  # the olaparib concentration in mg/L (= ug/mL; the paper reports ng/mL).
  # The creatinine state is a serum concentration in umol/L with no volume.

  dosing <- c("depot", "depot2")

  compartmentData <- list(
    depot = list(analyte = "olaparib", units = "mg", specimen = "administration site", verified = TRUE),
    depot2 = list(analyte = "olaparib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "olaparib", units = "mg", specimen = "plasma", verified = TRUE),
    central_creatinine = list(analyte = "creatinine", units = "umol/L", specimen = "serum", verified = TRUE)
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

  population <- list(
    species = "human",
    n_subjects = 37L,
    n_studies = 1L,
    age_range = "28-89 years (median 64.8)",
    weight_range = "43-84 kg (median 57.6)",
    sex_female_pct = 97.3,
    disease_state = "Patients treated with olaparib in routine care for BRCA1/2-mutated (91.9%) or HRD-positive/BRCA-wild-type (8.1%) cancers: ovarian (83.7%), breast (10.9%), pancreatic (2.7%), other (2.7%); 24.4% co-treated with bevacizumab. Baseline serum creatinine median 71 (38-125.7) umol/L.",
    dose_range = "Oral olaparib at the dose prescribed in routine care (labelled regimens 300 mg twice daily for tablets and 400 mg twice daily for capsules).",
    regions = "France (Georges-Francois Leclerc Centre, Dijon, and hospitals in the Paris area)",
    observations = "Serum creatinine over the first 6 months of treatment (at least three observations per patient).",
    notes = "Retrospective therapeutic-drug-monitoring cohort (Table 1, Supplemental Material 6). Sequential PK/PD: individual popPK parameters entered the PK/PD fit as regressors (Methods). No covariate was retained on the creatinine parameters. Estimated with SAEM in Monolix 2023R1."
  )

  ini({
    # ---- PK layer: Sterle_2024_olaparib, Table 2 'Final model'; fixed (sequential fit) ----
    lka <- fixed(log(1.17)); label("First-order absorption rate constant, tablet formulation (1/h)") # Table 2: Ka tablet pop = 1.17 /h
    lka_depot2 <- fixed(log(0.598)); label("First-order absorption rate constant, capsule formulation (1/h)") # Table 2: Ka capsule pop = 0.598 /h
    lcl <- fixed(log(5.95)); label("Apparent clearance CL/F at age 64.5 years (L/h)") # Table 2: Cl/Fpop = 5.95 L/h
    lvc <- fixed(log(49.8)); label("Apparent volume of distribution V/F (L)") # Table 2: V/Fpop = 49.8 L
    cov_age_cl <- fixed(-0.957); label("Exponent of the (AGE / 64.5 years) power effect on CL/F (unitless)") # Table 2: 'beta Cl-logt(Age)' = -0.957

    # ---- PD: Table 4 'Final model' ----
    lrbase <- log(71.91); label("Baseline serum creatinine CREAT0 (umol/L)") # Table 4: CREAT0 pop = 71.91 umol/L (RSE 4.10%)
    lkout <- log(0.0011); label("First-order elimination rate constant of creatinine kout (1/h)") # Table 4: KOUT pop = 0.0011 /h (RSE 55.9%)
    lkinhib <- log(0.041); label("Slope of the linear olaparib inhibition of creatinine elimination (L/mg)") # Table 4: SLOPECREATpop = 0.041 L/mg (RSE 19.6%)

    # PK IIV carried from Table 2 (CV%, omega^2 = log(1 + CV^2)) and fixed.
    etalcl ~ fixed(log(1 + 0.404^2)) # Table 2: IIV CL = 40.4% CV
    etalvc ~ fixed(log(1 + 0.25^2)) # Table 2: IIV V = 25% CV
    # Table 4 prints the PD IIV as 0.23, 1.1 and 0.48 with no '(CV %)' unit,
    # unlike Tables 2 and 3; they are read as the Monolix omega (SD of eta),
    # so the variance is the square.
    etalrbase ~ 0.23^2 # Table 4: IIV CREAT_0 = 0.23 (RSE 37.6%)
    etalkout ~ 1.1^2 # Table 4: IIV KOUT = 1.1 (RSE 12.3%)
    etalkinhib ~ 0.48^2 # Table 4: IIV SLOPE_CREAT = 0.48 (RSE 29.2%)

    # Methods: PD data log-transformed, i.e. additive error on log creatinine.
    expSd_creatinine <- 0.1; label("Additive residual error on log serum creatinine, SD on the log scale (unitless)") # Table 4: B = 0.1 (RSE 4.93%)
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

    # ---- Creatinine turnover (Figure 1, Supplemental Material 3) ----
    rbase <- exp(lrbase + etalrbase)
    kout <- exp(lkout + etalkout)
    kinhib <- exp(lkinhib + etalkinhib)
    # Supplemental Material 3: kout = kin / CREAT0, so kin = kout * CREAT0.
    kin <- kout * rbase
    edrug <- kinhib * Cc
    d/dt(central_creatinine) <- kin - kout * (1 - edrug) * central_creatinine
    central_creatinine(0) <- rbase

    Cc_creatinine <- central_creatinine
    Cc_creatinine ~ lnorm(expSd_creatinine)
  })
}
