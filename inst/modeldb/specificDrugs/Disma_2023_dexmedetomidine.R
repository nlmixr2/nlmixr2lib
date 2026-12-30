Disma_2023_dexmedetomidine <- function() {
  description <- "Three-compartment population PK model of intravenous dexmedetomidine from neonates to adults (Disma 2023), re-estimated on published pooled paediatric and adult data (Potts, Cortinez, Rolle, Talke) plus infants under 2 years from the Italian arm of the TREX trial. All clearances and volumes scale allometrically with total body weight (exponent 3/4 for CL, Q2, Q3; 1 for V1, V2, V3) standardised to 70 kg, and CL carries a sigmoid postmenstrual-age maturation function (TM50 48.9 weeks, Hill 1.29). Diagonal log-normal IIV on all six structural parameters; combined proportional and additive residual error with a log-normal random effect on the residual SD."
  reference <- "Disma N, Goffredo BM, Cairoli S, Cirillo G, Morse J, Anderson BJ; TREX Italian Investigators. Justification of empiric methodology to determine dexmedetomidine dose for the TREX study. Paediatr Anaesth. 2023;33(3):236-242. doi:10.1111/pan.14605"
  vignette <- "Disma_2023_dexmedetomidine"
  paper_specific_etas <- c("etaRUV")

  units <- list(time = "min", dosing = "ug", concentration = "ug/L")

  compartmentData <- list(
    central = list(analyte = "dexmedetomidine", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(
      analyte = "dexmedetomidine",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "dexmedetomidine",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Size descriptor for every clearance (exponent 3/4) and volume (exponent 1), standardised to 70 kg (Eq. 1, Table 1 note). The Appendix S1 control stream writes size as normal fat mass NFM = FFM + Ffat * (WT - FFM) with Ffat fixed to 1 for both clearance and volume ($THETA 1. FIX POP_FFATCL / POP_FFATV), which reduces to total body weight, so fat-free mass drops out of the model.",
      source_name = "WTKG"
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Declared in WEEKS (not the register default of months) because the maturation half-time TM50 = 48.9 weeks is on that scale (Eq. 2: 'PMA is the postmenstrual age in weeks'). Gestational age at birth plus postnatal weeks; for adults approximately 40 + 52.18 * age in years. Control stream column PMAW.",
      source_name = "PMAW"
    )
  )

  population <- list(
    species = "human",
    n_observations = 2267L,
    age_range = "Neonates to adults; Figure 2 shows individual clearance estimates from about 40 to 1000 weeks postmenstrual age. TREX Italian arm: infants under 2 years.",
    age_median = "TREX Italian arm: 12 months (IQR 5.2-15.5)",
    weight_median = "TREX Italian arm: 9.9 kg (IQR 7.3-10.8)",
    disease_state = "Pooled published dexmedetomidine time-concentration data from children (Potts; including children sedated in intensive care after cardiac surgery) and adults (Cortinez, Rolle, Talke), plus infants from the TREX trial (Italian arm, NCT03089905) given dexmedetomidine with remifentanil and low-dose sevoflurane for anaesthesia of 2 h or longer.",
    dose_range = "TREX: dexmedetomidine 1 ug/kg over 10 min, then 1 ug/kg/h for the duration of anaesthesia (2-6 h). Pooled studies: published loading / infusion regimens of the cited sources.",
    regions = "Italy (TREX, eight centres) plus the regions of the pooled published studies, which Disma 2023 does not restate.",
    notes = "Disma 2023 Results: 2267 concentrations in the pooled analysis, of which 120 (text) / 162 (abstract) came from 32 TREX infants (22 male, 10 female; term-born, gestational age median 39 weeks, IQR 38-40). The total number of subjects in the pooled analysis is not printed; data sources are described in the earlier pooled analysis (Morse, Cortinez and Anderson, J Clin Med 2020) cited as reference 12. NONMEM 7.5, FOCE-I, ADVAN13 TOL = 9."
  )

  ini({
    # Structural parameters for a 70 kg, fully mature individual (Table 1).
    lcl <- log(0.67); label("Clearance CL for a 70 kg mature individual (L/min)") # Table 1 'CL (L/min/70 kg)' = 0.67 (95% CI 0.61-0.75)
    lvc <- log(19); label("Central volume V1 for a 70 kg individual (L)") # Table 1 'V1 (L/70 kg)' = 19 (95% CI 15.2-24.1)
    lq <- log(1.37); label("Intercompartmental clearance Q2, central-shallow peripheral, for a 70 kg individual (L/min)") # Table 1 'Q2 (L/min/70 kg)' = 1.37 (95% CI 0.91-1.70)
    lvp <- log(24.1); label("Shallow peripheral volume V2 for a 70 kg individual (L)") # Table 1 'V2 (L/70 kg)' = 24.1 (95% CI 19.9-31.3)
    lq2 <- log(0.518); label("Intercompartmental clearance Q3, central-deep peripheral, for a 70 kg individual (L/min)") # Table 1 'Q3 (L/min/70 kg)' = 0.518 (95% CI 0.33-0.71)
    lvp2 <- log(50); label("Deep peripheral volume V3 for a 70 kg individual (L)") # Table 1 'V3 (L/70 kg)' = 50 (95% CI 42.8-66.8)

    # Theory-based allometric exponents (Eq. 1; Table 1 note).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of total body weight on CL, Q2 and Q3 (unitless)") # Eq. 1 / Table 1 note: exponent 3/4 for clearances; Appendix S1 FSZCL = (NFMCL/70)**(3/4)
    cov_wt_vc <- fixed(1); label("Allometric exponent of total body weight on V1, V2 and V3 (unitless)") # Eq. 1 / Table 1 note: exponent 1 for volumes; Appendix S1 FSZV = NFMV/70

    # Sigmoid postmenstrual-age maturation of CL (Eq. 2-3).
    ltmat50 <- log(48.9); label("Postmenstrual age at 50% CL maturation, TM50 (week)") # Table 1 'TM50' = 48.9 (95% CI 40.3-66.8)
    hill_mat <- 1.29; label("Hill coefficient of the CL maturation function (unitless)") # Table 1 'Hill' = 1.29 (95% CI 0.76-2.2)

    # IIV: Table 1 PPV% = sqrt(variance) * 100, so omega^2 = (PPV/100)^2.
    # Only the diagonal is printed; the Appendix S1 $OMEGA BLOCK(6) holds
    # initial estimates, so no covariances are encoded.
    etalcl ~ 0.142129 # Table 1 CL PPV 37.7% -> 0.377^2
    etalvc ~ 1.1025 # Table 1 V1 PPV 105% -> 1.05^2
    etalq ~ 0.294849 # Table 1 Q2 PPV 54.3% -> 0.543^2
    etalvp ~ 0.123904 # Table 1 V2 PPV 35.2% -> 0.352^2
    etalq2 ~ 0.891136 # Table 1 Q3 PPV 94.4% -> 0.944^2
    etalvp2 ~ 0.401956 # Table 1 V3 PPV 63.4% -> 0.634^2

    # Log-normal random effect on the residual SD (Eq. 5; Appendix S1 PPV_RUVCP).
    etaRUV ~ 0.2809 # Table 1 'Additive residual Error' row 'etaRUV 53' (%) -> 0.53^2

    # Combined residual error (Eq. 5-6).
    propSd <- 0.207; label("Proportional residual SD (fraction)") # Table 1 'Proportional Residual Error (%)' = 20.7
    addSd <- 0.006; label("Additive residual SD (ug/L)") # Table 1 'Additive residual Error' = 0.006 (printed 'ug/ml'; ug/L per the concentration scale, see vignette)
  })

  model({
    # Allometric size (Eq. 1). Appendix S1 NFM with Ffat = 1 FIX equals WT.
    fsize_cl <- (WT / 70)^cov_wt_cl
    fsize_v <- (WT / 70)^cov_wt_vc

    # Sigmoid PMA maturation of CL (Eq. 2); PAGE in weeks.
    tmat50 <- exp(ltmat50)
    fmat <- PAGE^hill_mat / (tmat50^hill_mat + PAGE^hill_mat)

    # Individual parameters (Eq. 3-4); Q2 and Q3 scale like CL but carry no
    # maturation (Appendix S1 $PK).
    cl <- exp(lcl + etalcl) * fsize_cl * fmat
    vc <- exp(lvc + etalvc) * fsize_v
    q <- exp(lq + etalq) * fsize_cl
    vp <- exp(lvp + etalvp) * fsize_v
    q2 <- exp(lq2 + etalq2) * fsize_cl
    vp2 <- exp(lvp2 + etalvp2) * fsize_v

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    Cc <- central / vc

    # Eq. 5: SD = sqrt((Cc * propSd)^2 + addSd^2) * exp(etaRUV), i.e.
    # combined2 with both components scaled by exp(etaRUV).
    err_scale <- exp(etaRUV)
    addSd_i <- addSd * err_scale
    propSd_i <- propSd * err_scale
    Cc ~ add(addSd_i) + prop(propSd_i)
  })
}
