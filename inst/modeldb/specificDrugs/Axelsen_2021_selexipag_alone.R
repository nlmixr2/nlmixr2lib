Axelsen_2021_selexipag_alone <- function() {
  description <- "Two-compartment empirical population PK model for ACT-333679 (active metabolite of selexipag) following oral selexipag alone (Treatment A, 200 ug twice daily) in healthy male subjects (Axelsen 2021, Supplementary Table S2). First-order absorption with lag time into a two-compartment disposition model with first-order elimination (NONMEM ADVAN4 TRANS4); apparent oral clearances and volumes relate oral selexipag dose (ug) directly to plasma ACT-333679 concentration (ng/mL). No demographic covariates were included. Companion model Axelsen_2021_selexipag_clopidogrel describes ACT-333679 PK during coadministration with clopidogrel 75 mg once daily."
  reference <- "Axelsen LN, Poggesi I, Rasschaert F, Perez Ruixo JJ, Bruderer S. Clopidogrel, a CYP2C8 inhibitor, causes a clinically relevant increase in the systemic exposure to the active metabolite of selexipag in healthy subjects. Br J Clin Pharmacol. 2021;87(1):119-128. doi:10.1111/bcp.14365"
  vignette <- "Axelsen_2021_selexipag"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    depot       = list(analyte = "selexipag",  units = "ug", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "ACT-333679", units = "ug", specimen = "plasma",              verified = TRUE),
    peripheral1 = list(analyte = "ACT-333679", units = "ug", specimen = "plasma",              verified = TRUE)
  )

  population <- list(
    species        = "human",
    n_subjects     = 21L,
    n_studies      = 1L,
    age_range      = "18-45 years (eligibility); mean 28.7 years (SD 6.8 years, N = 22 enrolled)",
    bmi_range      = "18-28 kg/m^2 (eligibility); mean 24.5 kg/m^2 (SD 1.9 kg/m^2, N = 22 enrolled)",
    sex_female_pct = 0,
    race_ethnicity = c(Caucasian = 95.5, Asian = 4.5),
    disease_state  = "healthy male volunteers",
    dose_range     = "selexipag 200 ug twice daily orally for 3 days (Treatment A)",
    regions        = "Belgium (Janssen Clinical Pharmacology Unit, Merksem; NCT03496506)",
    cyp2c8_genotype = "CYP2C8 *1/*1 (n = 13), *1/*3 (n = 6), *1/*4 (n = 2) among the 21 PK-evaluable subjects",
    notes          = "22 healthy male subjects were enrolled; 1 discontinued on Day 2 before any 12-h PK profile (leaving n = 21 in Treatment A NCA/PK evaluation, while Methods notes modelling data from 22 subjects including trough records). Baseline demographics reported in Results ('Subjects', p. 122). No demographic covariates were included in the NONMEM model."
  )

  ini({
    # Structural PK parameters for ACT-333679 after oral selexipag alone (Treatment A)
    # NONMEM ADVAN4 TRANS4, FOCE with interaction; Supplementary Table S2.
    lcl   <- log(11.2);  label("Apparent oral clearance CL/F of ACT-333679 (L/h)")                       # Supplementary Table S2: 'CL/F (L/h)' = 11.2 (RSE 8.46%)
    lvc   <- log(20.2);  label("Apparent central volume V2/F of ACT-333679 (L)")                         # Supplementary Table S2: 'V2/F (L)' = 20.2 (RSE 20.6%)
    lq    <- log(18.3);  label("Apparent intercompartmental clearance Q/F of ACT-333679 (L/h)")          # Supplementary Table S2: 'Q/F (L/h)' = 18.3 (RSE 27.5%)
    lvp   <- log(31.7);  label("Apparent peripheral volume V3/F of ACT-333679 (L)")                      # Supplementary Table S2: 'V3/F (L)' = 31.7 (RSE 14.5%)
    lka   <- log(1.24);  label("First-order absorption rate constant ka (1/h)")                          # Supplementary Table S2: 'ka (1/h)' = 1.24 (RSE 16.6%)
    ltlag <- log(1.85);  label("Absorption lag time (h)")                                                # Supplementary Table S2: 'Lag (h)' = 1.85 (RSE 2.24%)

    # Inter-individual variability (exponential model; variances omega^2 on log scale)
    # Supplement Methods states eta_i ~ N(0, omega^2); Table S2 footnote omits the
    # squared superscript ('expressed as omega'), but Table 3 5th-95th percentiles
    # and Figure S2 VPC confirm Table S2 lists NONMEM $OMEGA variances (omega^2).
    etalcl   ~ 0.152    # Supplementary Table S2: 'IIV CL/F (L/h)' = 0.152 (RSE 30.3%, shrinkage 0.00994%)
    etalvc   ~ 0.408    # Supplementary Table S2: 'IIV V2/F (L)' = 0.408 (RSE 37.7%, shrinkage 27.1%)
    etalq    ~ 0.260    # Supplementary Table S2: 'IIVQ/F (L/h)' = 0.260 (RSE 42.3%, shrinkage 28.2%)
    etalvp   ~ 0.0790   # Supplementary Table S2: 'IIVV3/F (L)' = 0.0790 (RSE 69.7%, shrinkage 32.5%)
    etalka   ~ 0.540    # Supplementary Table S2: 'IIV ka (1/h)' = 0.540 (RSE 19.1%, shrinkage 16.9%)
    etaltlag ~ 0.00139  # Supplementary Table S2: 'IIV Lag (h)' = 0.00139 (RSE 67.3%, shrinkage 31.5%)

    # Residual unexplained variability (additive error Y = C + eps, eps ~ N(0, sigma^2))
    # Table S2 lists RUV = 0.0516 (RSE 25.2%, shrinkage 13.1%) as NONMEM $SIGMA
    # variance sigma^2 (confirmed by Figure S1 OBS vs IPRED and CWRES spread);
    # add() takes SD = sqrt(0.0516) = 0.2272 ng/mL.
    addSd <- sqrt(0.0516); label("Additive residual error SD (ng/mL)")                                   # Supplementary Table S2: 'RUV' = 0.0516 (variance sigma^2; RSE 25.2%, shrinkage 13.1%)
  })

  model({
    # Individual PK parameters (exponential IIV; Supplement Methods)
    cl   <- exp(lcl + etalcl)
    vc   <- exp(lvc + etalvc)
    q    <- exp(lq + etalq)
    vp   <- exp(lvp + etalvp)
    ka   <- exp(lka + etalka)
    tlag <- exp(ltlag + etaltlag)

    # Micro-rate constants (NONMEM ADVAN4 TRANS4)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment ODE system with first-order absorption and lag time
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    alag(depot) <- tlag

    # Observation (dose in ug / volume in L = ug/L = ng/mL) and additive residual error
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
