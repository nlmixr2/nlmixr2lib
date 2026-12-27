Axelsen_2021_selexipag_clopidogrel <- function() {
  description <- "Two-compartment empirical population PK model for ACT-333679 (active metabolite of selexipag) following oral selexipag coadministered with clopidogrel 75 mg once daily (Treatment B2, selexipag 200 ug twice daily + clopidogrel 75 mg once daily) in healthy male subjects (Axelsen 2021, Supplementary Table S3). First-order absorption with lag time into a two-compartment disposition model with first-order elimination (NONMEM ADVAN4 TRANS4); apparent oral clearances and volumes relate oral selexipag dose (ug) directly to plasma ACT-333679 concentration (ng/mL). No demographic covariates were included. Companion model Axelsen_2021_selexipag_alone describes ACT-333679 PK after selexipag alone."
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
    n_subjects     = 20L,
    n_studies      = 1L,
    age_range      = "18-45 years (eligibility); mean 28.7 years (SD 6.8 years, N = 22 enrolled)",
    bmi_range      = "18-28 kg/m^2 (eligibility); mean 24.5 kg/m^2 (SD 1.9 kg/m^2, N = 22 enrolled)",
    sex_female_pct = 0,
    race_ethnicity = c(Caucasian = 95.5, Asian = 4.5),
    disease_state  = "healthy male volunteers",
    dose_range     = "selexipag 200 ug twice daily + clopidogrel 75 mg once daily on Days 5-10 (following clopidogrel 300 mg loading dose on Day 4; Treatment B2)",
    co_medication  = "clopidogrel 75 mg once daily (administered 1 h before morning selexipag dose)",
    regions        = "Belgium (Janssen Clinical Pharmacology Unit, Merksem; NCT03496506)",
    cyp2c8_genotype = "CYP2C8 *1/*1 (n = 12), *1/*3 (n = 6), *1/*4 (n = 2) among the 20 subjects completing Treatment B2",
    notes          = "22 healthy male subjects were enrolled; 2 discontinued due to haematoma (Day 2 and Day 4), leaving n = 20 completing Treatment B2 (Day 10 12-h PK profile). Baseline demographics reported in Results ('Subjects', p. 122). No demographic covariates were included in the NONMEM model."
  )

  ini({
    # Structural PK parameters for ACT-333679 after oral selexipag + clopidogrel 75 mg o.d. (Treatment B2)
    # NONMEM ADVAN4 TRANS4, FOCE with interaction; Supplementary Table S3.
    lcl   <- log(4.55);  label("Apparent oral clearance CL/F of ACT-333679 (L/h)")                       # Supplementary Table S3: 'CL/F (L/h)' = 4.55 (RSE 8.97%)
    lvc   <- log(10.2);  label("Apparent central volume V2/F of ACT-333679 (L)")                         # Supplementary Table S3: 'V2/F (L)' = 10.2 (RSE 61.3%)
    lq    <- log(12.4);  label("Apparent intercompartmental clearance Q/F of ACT-333679 (L/h)")          # Supplementary Table S3: 'Q/F (L/h)' = 12.4 (RSE 25.4%)
    lvp   <- log(20.1);  label("Apparent peripheral volume V3/F of ACT-333679 (L)")                      # Supplementary Table S3: 'V3/F (L)' = 20.1 (RSE 12.4%)
    lka   <- log(0.613); label("First-order absorption rate constant ka (1/h)")                          # Supplementary Table S3: 'ka (1/h)' = 0.613 (RSE 46.0%)
    ltlag <- log(1.68);  label("Absorption lag time (h)")                                                # Supplementary Table S3: 'Lag (h)' = 1.68 (RSE 15.6%)

    # Inter-individual variability (exponential model; variances omega^2 on log scale)
    # Supplement Methods states eta_i ~ N(0, omega^2); Table S3 footnote omits the
    # squared superscript ('expressed as omega'), but Table 3 5th-95th percentiles
    # and Figure S4 VPC confirm Table S3 lists NONMEM $OMEGA variances (omega^2).
    # IIV on V2/F and Q/F were fixed to 0 in the published model ('0 FIX').
    etalcl   ~ 0.0695     # Supplementary Table S3: 'IIV CL/F (L/h)' = 0.0695 (RSE 60.4%, shrinkage 0.839%)
    etalvc   ~ fixed(0)   # Supplementary Table S3: 'IIV V2/F (L)' = 0 FIX (shrinkage NA)
    etalq    ~ fixed(0)   # Supplementary Table S3: 'IIVQ/F (L/h)' = 0 FIX (shrinkage NA)
    etalvp   ~ 0.223      # Supplementary Table S3: 'IIVV3/F (L)' = 0.223 (RSE 87.0%, shrinkage 26.0%)
    etalka   ~ 0.529      # Supplementary Table S3: 'IIV ka (1/h)' = 0.529 (RSE 138%, shrinkage 7.54%)
    etaltlag ~ 0.0227     # Supplementary Table S3: 'IIV Lag (h)' = 0.0227 (RSE 195%, shrinkage 42.4%)

    # Residual unexplained variability (additive error Y = C + eps, eps ~ N(0, sigma^2))
    # Table S3 lists RUV = 0.479 (RSE 11.5%) as NONMEM $SIGMA variance sigma^2
    # (confirmed by Figure S3 OBS vs IPRED and CWRES spread);
    # add() takes SD = sqrt(0.479) = 0.6921 ng/mL.
    addSd <- sqrt(0.479); label("Additive residual error SD (ng/mL)")                                    # Supplementary Table S3: 'RUV' = 0.479 (variance sigma^2; RSE 11.5%)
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
