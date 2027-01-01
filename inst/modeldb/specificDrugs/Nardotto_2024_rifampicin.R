Nardotto_2024_rifampicin <- function() {
  description <- paste(
    "Joint parent-metabolite population PK model for oral rifampicin (RIF) and",
    "its active metabolite 25-O-desacetyl-rifampicin (desRIF) in adult",
    "tuberculosis patients with and without HIV co-infection receiving daily",
    "four-drug fixed-dose combination tablets (Nardotto 2024). One-compartment",
    "disposition with first-order elimination for both analytes, a",
    "three-transit-compartment oral absorption chain (Nn = 3, Ka = Ktr = 4/MTT)",
    "parameterised in molar units (mmol dose, nmol/mL concentration), fixed",
    "allometric body-weight scaling referenced to 55.7 kg (exponents 0.75 on",
    "clearances and 1 on volumes), negatively correlated IIV on CL/F and Fm",
    "(r = -0.714), IIV on MTT, F and Vm/(F*Fm), and combined proportional plus",
    "additive residual error with individual random effects on the proportional",
    "error magnitudes of both analytes."
  )
  reference <- paste(
    "Nardotto GHB, Svenson EM, Bollela VR, Rocha A, Slavov SN, Ximenez JPB,",
    "Della Pasqua O, Lanchote VL. (2024). Effect of Interindividual Variability",
    "in Metabolic Clearance and Relative Bioavailability on Rifampicin Exposure",
    "in Tuberculosis Patients with and without HIV Co-Infection: Does Formulation",
    "Quality Matter? Pharmaceutics 16(8):970.",
    "doi:10.3390/pharmaceutics16080970."
  )
  vignette <- "Nardotto_2024_rifampicin"
  units <- list(
    time = "h",
    dosing = "mmol",
    concentration = "nmol/mL"
  )

  compartmentData <- list(
    depot = list(
      analyte = "rifampicin",
      units = "mmol",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "rifampicin",
      units = "mmol",
      specimen = "administration site",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "rifampicin",
      units = "mmol",
      specimen = "administration site",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "rifampicin",
      units = "mmol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "rifampicin",
      units = "mmol",
      specimen = "plasma",
      verified = TRUE
    ),
    central_desacetylrif = list(
      analyte = "25-O-desacetyl-rifampicin",
      units = "mmol",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used for a priori allometric scaling of apparent clearances (exponent",
        "0.75) and volumes (exponent 1) for both rifampicin and",
        "25-O-desacetyl-rifampicin, referenced to the cohort median weight of",
        "55.7 kg (Table 1 and Supplementary NONMEM control stream). Observed",
        "ranges: 43-85.5 kg in TB-HIV- (n = 15) and 38.5-65 kg in TB-HIV+",
        "(n = 18)."
      ),
      source_name = "WEIGHT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in stepwise covariate modelling (Methods 2.2); not retained in the final model (Results)."
    ),
    CRP = list(
      description = "C-reactive protein",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in stepwise covariate modelling (Methods 2.2); not retained in the final model (Results)."
    ),
    HIV_POS = list(
      description = "HIV co-infection indicator (1 = HIV-positive, 0 = HIV-negative)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV-negative)",
      notes = "Screened in stepwise covariate modelling (Methods 2.2); not retained in the final model (Results)."
    ),
    CONMED_ANTIVIRAL = list(
      description = "Concomitant antiretroviral therapy indicator (lamivudine + tenofovir/zidovudine + raltegravir/efavirenz)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no antiretroviral therapy)",
      notes = "Screened in stepwise covariate modelling (Methods 2.2); not retained in the final model (Results)."
    ),
    FFM = list(
      description = "Fat-free mass calculated from sex, height, and weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Computed in the Supplementary NONMEM control stream $PK block (Janmahasatian formula) from SEX, HEIGHT, and WEIGHT, but total body weight (WT) was used in the final allometric equations."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 33L,
    n_studies = 1L,
    age_range = "18-60 years",
    weight_range = "38.5-85.5 kg (TB-HIV+: 38.5-65 kg; TB-HIV-: 43-85.5 kg)",
    weight_median = "55.7 kg",
    sex_female_pct = 15.2,
    disease_state = "Pulmonary tuberculosis with HIV co-infection (TB-HIV+, n = 18; viral load < 50 copies/mL) or without HIV (TB-HIV-, n = 15), evaluated after starting the second month of standard-of-care therapy (steady state, post-autoinduction)",
    dose_range = "Weight-banded daily oral four-drug FDC tablets (Lupin Ltd., 150 mg RIF / 75 mg INH / 400 mg PZA / 250 mg EMB per tablet) administered fasting under directly observed therapy: 2 tablets (300 mg = 0.3645 mmol RIF, 20-35 kg), 3 tablets (450 mg = 0.5468 mmol RIF, 36-50 kg), or 4 tablets (600 mg = 0.7291 mmol RIF, > 50 kg)",
    regions = "Southeast Brazil (Hospital das Clinicas, Ribeirao Preto)",
    co_medication = "All patients received isoniazid, pyrazinamide, and ethambutol as part of the FDC; TB-HIV+ patients also received lamivudine, tenofovir (or zidovudine), and raltegravir (or efavirenz).",
    notes = paste(
      "Demographics from Methods 2.1 (TB-HIV- 4F/11M; TB-HIV+ 1F/17M; non-obese;",
      "SLCO1B1 polymorphisms rs4149056, rs11045819, rs4149032 also genotyped and",
      "not retained). Intensive 24 h plasma sampling (18 time points: 0, 0.25,",
      "0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 9, 12, 15, 18, 21, 24 h) assayed by",
      "UPLC-MS/MS (LLOQ 1.22 ng/mL RIF, 1.95 ng/mL desRIF). Fitted in molar units",
      "(MW RIF = 822.94 g/mol, desRIF = 780.90 g/mol) in NONMEM 7.5.0 (ADVAN6,",
      "FOCE-I)."
    )
  )

  ini({
    # Structural PK parameters for a 55.7 kg reference individual.
    # Full-precision final estimates from the Supplementary NONMEM control
    # stream ($THETA) match Table 1 (where V/F is rounded to 108.0 L).
    lcl <- log(35.2446)
    label("Apparent rifampicin clearance CL/F at 55.7 kg (L/h)") # Supplementary NONMEM control stream $THETA(1) = 35.2446 (Table 1 'CL/F (L/h)' = 35.2, RSE 10.1%)
    lvc <- log(107.724)
    label("Apparent rifampicin volume of distribution V/F at 55.7 kg (L)") # Supplementary NONMEM control stream $THETA(2) = 107.724 (Table 1 'V/F (L)' = 108.0, RSE 9.4%)
    lmtt <- log(1.13401)
    label("Mean transit time for rifampicin oral absorption MTT (h)") # Supplementary NONMEM control stream $THETA(5) = 1.13401 (Table 1 'MTT (h)' = 1.13, RSE 9.0%)
    lfdepot <- fixed(log(1))
    label("Typical oral bioavailability F (fraction)") # Supplementary NONMEM control stream 'F1=1*EXP(ETA(4))' (Table 1 'F = 1 * e^eta')
    lfm <- fixed(log(1))
    label("Typical fraction of rifampicin clearance forming 25-O-desacetyl-rifampicin Fm (fraction)") # Supplementary NONMEM control stream $THETA(3) = 1 FIX (Table 1 'Fm = 1 * e^eta')
    lcl_desacetylrif <- log(368.409)
    label("Apparent 25-O-desacetyl-rifampicin clearance CLm/(F*Fm) at 55.7 kg (L/h)") # Supplementary NONMEM control stream $THETA(4) = 368.409 (Table 1 'CLm/(F*Fm) (L/h)' = 368, RSE 9.8%)
    lvc_desacetylrif <- log(226.079)
    label("Apparent 25-O-desacetyl-rifampicin volume Vm/(F*Fm) at 55.7 kg (L)") # Supplementary NONMEM control stream $THETA(6) = 226.079 (Table 1 'Vm/(F*Fm) (L)' = 226, RSE 15.2%)

    # Fixed allometric exponents (Methods 2.2, Table 1, NONMEM control stream).
    cov_wt_cl <- fixed(0.75)
    label("Allometric body weight exponent on clearances (unitless)") # Methods 2.2, Table 1, and Supplementary NONMEM control stream '(WEIGHT/55.7)**0.75'
    cov_wt_vc <- fixed(1)
    label("Allometric body weight exponent on volumes (unitless)") # Methods 2.2, Table 1, and Supplementary NONMEM control stream '(WEIGHT/55.7)'

    # Inter-individual variability from Supplementary NONMEM control stream $OMEGA.
    # Table 1 reports CV% = sqrt(exp(omega^2) - 1) * 100 and omits the negative
    # sign on the CL/F-Fm correlation (r = -0.7144 from $OMEGA BLOCK(2)).
    # V/F and CLm/(F*Fm) IIVs were fixed to 0 in $OMEGA and are omitted.
    etalcl + etalfm ~ c(
      0.0701452,
      -0.0707649, 0.139866
    ) # Supplementary NONMEM $OMEGA BLOCK(2): var(CL) = 0.0701452 (Table 1 CV 26.9%, RSE 10.6%), cov(CL, Fm) = -0.0707649 (r = -0.714; Table 1 prints 71.5%, RSE 2.2%), var(Fm) = 0.139866 (Table 1 CV 38.8%, RSE 15.8%)
    etalmtt ~ 0.248705 # Supplementary NONMEM $OMEGA(3) = 0.248705 (Table 1 'MTT' CV 53.2%, RSE 7.8%)
    etalfdepot ~ 0.199309 # Supplementary NONMEM $OMEGA(4) = 0.199309 (Table 1 'F' CV 46.9%, RSE 10.7%)
    etalvc_desacetylrif ~ 0.337316 # Supplementary NONMEM $OMEGA(7) = 0.337316 (Table 1 'Vm/(F*Fm)' CV 63.3%, RSE 22.0%)

    # Individual random effects on proportional residual error magnitudes.
    etapropSd ~ 0.0408906 # Supplementary NONMEM $OMEGA(9) = 0.0408906 ('RUV-rif'; Table 1 'eta1' CV 20.4%, RSE 37.7%)
    etapropSd_desacetylrif ~ 0.116391 # Supplementary NONMEM $OMEGA(8) = 0.116391 ('RUV-desrif'; Table 1 'eta2' CV 35.1%, RSE 28.5%)

    # Residual variability: NONMEM $SIGMA variances converted to SDs.
    # Note: Table 1 converts proportional $SIGMA variances via sqrt(exp(eps^2) - 1) * 100
    # (45.6% for RIF, 35.5% for desRIF), whereas NONMEM uses Y = IPRED + IPRED*EPS*exp(ETA) + EPS_add.
    propSd <- 0.434671
    label("Proportional residual error SD for rifampicin (fraction)") # sqrt($SIGMA(1) = 0.188939) from Supplementary NONMEM control stream; Table 1 prints 45.6% (RSE 8.5%)
    addSd <- 0.00430088
    label("Additive residual error SD for rifampicin (nmol/mL)") # sqrt($SIGMA(3) = 1.84976e-5) from Supplementary NONMEM control stream (Table 1 'RIF additive (nmol/mL)^2' = 1.85e-5, RSE 38.6%)
    propSd_desacetylrif <- 0.344941
    label("Proportional residual error SD for 25-O-desacetyl-rifampicin (fraction)") # sqrt($SIGMA(2) = 0.118984) from Supplementary NONMEM control stream; Table 1 prints 35.5% (RSE 10.1%)
    addSd_desacetylrif <- 0.00179094
    label("Additive residual error SD for 25-O-desacetyl-rifampicin (nmol/mL)") # sqrt($SIGMA(4) = 3.20746e-6) from Supplementary NONMEM control stream (Table 1 'desRIF additive (nmol/mL)^2' = 3.21e-6, RSE 15.7%)
  })

  model({
    # 1. Allometric scaling referenced to 55.7 kg median body weight
    wt_cl <- (WT / 55.7)^cov_wt_cl
    wt_vc <- (WT / 55.7)^cov_wt_vc

    # 2. Individual PK parameters
    fdepot <- exp(lfdepot + etalfdepot)
    cl <- exp(lcl + etalcl) * wt_cl
    vc <- exp(lvc) * wt_vc
    fm <- exp(lfm + etalfm)
    cl_desacetylrif <- exp(lcl_desacetylrif) * wt_cl
    vc_desacetylrif <- exp(lvc_desacetylrif + etalvc_desacetylrif) * wt_vc
    mtt <- exp(lmtt + etalmtt)

    # 3. Micro-constants and Savic transit rate (Nn = 3 fixed -> 4 steps:
    # depot -> transit1 -> transit2 -> transit3 -> central; Ka = Ktr = (Nn + 1)/MTT)
    ktr <- 4 / mtt
    ka <- ktr
    kel <- cl / vc
    kel_desacetylrif <- cl_desacetylrif / vc_desacetylrif

    # 4. ODE system (amounts in mmol; (1 - fm) + fm = 1 identically for parent outflow)
    d/dt(depot) <- -ka * depot
    d/dt(transit1) <- ka * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(central) <- ktr * transit3 - kel * central
    d/dt(central_desacetylrif) <- fm * kel * central - kel_desacetylrif * central_desacetylrif

    # 5. Bioavailability on oral depot compartment (F1 in NONMEM)
    f(depot) <- fdepot

    # 6. Observations and residual error
    # S2 = V/1000, S3 = VM/1000 in NONMEM: 1 mmol / 1 L = 1000 nmol/mL
    Cc <- central / vc * 1000
    Cc_desacetylrif <- central_desacetylrif / vc_desacetylrif * 1000

    propSd_i <- propSd * exp(etapropSd)
    propSd_desacetylrif_i <- propSd_desacetylrif * exp(etapropSd_desacetylrif)

    Cc ~ prop(propSd_i) + add(addSd) + combined2()
    Cc_desacetylrif ~ prop(propSd_desacetylrif_i) + add(addSd_desacetylrif) + combined2()
  })
}
