Morse_2020_dexmedetomidine <- function() {
  description <- "Universal three-compartment population PK model of intravenous dexmedetomidine from neonates to obese adults (Morse 2020), fitted to pooled published paediatric and adult data (Hannivoort, Potts, Cortinez, Rolle, Talke). Clearances (CL, Q2, Q3) scale allometrically (exponent 3/4) with fat-free mass (normal fat mass with Ffat fixed to 0) standardised to 56.1 kg, volumes (V1, V2, V3) scale linearly with normal fat mass (Ffat = 0.293) standardised to a 70 kg, 1.76 m male, and CL carries a postmenstrual-age maturation function (TM50 52.4 weeks, Hill fixed to 1). Diagonal log-normal IIV on the six structural parameters; combined proportional and additive residual error with a log-normal random effect on the residual SD."
  reference <- "Morse JD, Cortinez LI, Anderson BJ. A Universal Pharmacokinetic Model for Dexmedetomidine in Children and Adults. J Clin Med. 2020;9(11):3480. doi:10.3390/jcm9113480"
  vignette <- "Morse_2020_dexmedetomidine"
  paper_specific_etas <- c("etaRUV")

  units <- list(time = "min", dosing = "ug", concentration = "ug/L")

  compartmentData <- list(
    central = list(analyte = "dexmedetomidine", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "dexmedetomidine", units = "ug", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "dexmedetomidine", units = "ug", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight (TBW / TBM in the source)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only through fat mass FAT = WT - FFM (Eq. 13) in the normal fat mass for the volumes, NFM_V = FFM + FfatV * FAT (Eq. 14). Standard individual 70 kg.",
      source_name = "TBW"
    ),
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      no_reference = "Fat-free mass enters as the sum FFM + ffat * fat of a normal-fat-mass size descriptor; the model has no reference value of it.",
      reference_category = NULL,
      notes = "Size descriptor for every clearance (NFM with FFATCL = 0 FIX, so NFM_CL = FFM) and the fat-free part of the volume NFM. Standard value 56.1 kg, the FFM of a 70 kg, 1.76 m male (Section 2.3.2). In the source data FFM was measured by DXA in the Cortinez and Rolle adults, predicted with the Al-Sallami paediatric equations (Eqs. 9-10) for the pooled Potts children and with the Janmahasatian adult equations (Eqs. 11-12) for the Talke adults. Supply measured FFM where available, otherwise one of those predictions.",
      source_name = "FFM"
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Declared in WEEKS (not the register default of months) because the maturation half-time TM50 = 52.4 weeks is on that scale (Eq. 16: 'PMA is postmenstrual age in weeks'). Gestational age at birth plus postnatal weeks; for term-born subjects approximately 40 + 52.18 * age in years.",
      source_name = "PMA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 202L,
    n_studies = 5L,
    n_observations = 2145L,
    age_range = "40.6 postmenstrual weeks to 70.8 years",
    weight_range = "3.1-152 kg",
    disease_state = "Pooled dexmedetomidine time-concentration data: healthy adult volunteers (Hannivoort; Talke), children sedated after cardiac surgery and children given dexmedetomidine for surgery, bronchoscopy or MRI (Potts pooled analysis of three studies), and normal-weight and obese adults undergoing laparoscopic surgery (Cortinez; Rolle).",
    dose_range = "Source regimens: 0.5 ug/kg over 10 min then 0.25-0.5 ug/kg/h (Cortinez, Rolle); 1-6 ug/kg over 5-10 min (Potts pooled studies, Table S1); short 15-min infusions (Talke); Hannivoort concentrations simulated for 2 ug/kg over 10 min followed by 1 ug/kg/h for 2 h.",
    regions = "Not stated in Morse 2020; see the cited source studies.",
    notes = "Morse 2020 Section 2.1 and Results: 202 individuals with 2145 concentrations from five sources. The Hannivoort contribution is not measured data: 18 individuals representative of that study's demographics were drawn from a local database and their concentrations simulated from the published Hannivoort model. Covariate distributions in Figure 2 (violin plots of age, FFM, weight, height). NONMEM 7.4, FOCE-I, ADVAN13 TOL = 9; Table 1 values are medians of 1000 bootstrap replicates."
  )

  ini({
    # Structural parameters for the standard individual (70 kg, 1.76 m male,
    # FFM 56.1 kg), fully mature (Table 1).
    lcl <- log(0.897); label("Clearance CL for the standard mature individual (L/min)") # Table 1 'CL (L/min/70 kg)' = 0.897 (95% CI 0.81, 1.02)
    lvc <- log(25.2); label("Central volume V1 for the standard individual (L)") # Table 1 'V1 (L/70 kg)' = 25.2 (95% CI 20.9, 31.3)
    lq <- log(1.68); label("Intercompartmental clearance Q2, central-rapid peripheral, for the standard individual (L/min)") # Table 1 'Q2 (L/min/70kg)' = 1.68 (95% CI 1.22, 1.97)
    lvp <- log(34.4); label("Rapidly equilibrating peripheral volume V2 for the standard individual (L)") # Table 1 'V2 (L/70kg)' = 34.4 (95% CI 24.3, 44.2)
    lq2 <- log(0.62); label("Intercompartmental clearance Q3, central-slow peripheral, for the standard individual (L/min)") # Table 1 'Q3 (L/min/70 kg)' = 0.62 (95% CI 0.45, 0.83)
    lvp2 <- log(65.4); label("Slowly equilibrating peripheral volume V3 for the standard individual (L)") # Table 1 'V3 (L/70 kg)' = 65.4 (95% CI 53.4, 74.5)

    # Normal-fat-mass factors (Eqs. 13-14).
    ffat_cl <- fixed(0); label("Fat-mass fraction Ffat in the normal fat mass for clearances; 0 = fat-free mass (unitless)") # Table 1 'FFATCL' = 0 FIX
    ffat_v <- 0.293; label("Fat-mass fraction Ffat in the normal fat mass for volumes (unitless)") # Table 1 'FFATV' = 0.293 (95% CI 0.13, 0.55)

    # Theory-based allometric exponents (Eq. 4; Table 1 note).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of normal fat mass on CL, Q2 and Q3 (unitless)") # Eq. 4 / Table 1 note: exponent 3/4 for CL
    cov_wt_vc <- fixed(1); label("Allometric exponent of normal fat mass on V1, V2 and V3 (unitless)") # Eq. 4 / Table 1 note: exponent 1 for V

    # Postmenstrual-age maturation of CL (Eq. 16).
    ltmat50 <- log(52.4); label("Postmenstrual age at 50% CL maturation, TM50 (week)") # Table 1 'TM50' = 52.4 (95% CI 43.5, 68.8)
    hill_mat <- fixed(1); label("Hill coefficient of the CL maturation function (unitless)") # Table 1 'Hill' = 1 FIX (Results: estimated 1.15 before fixing, dOBJ 2.1)

    # IIV: Table 1 note 'PPV% = sqrt(variance)', so omega^2 = (PPV/100)^2.
    # Only the diagonal is printed.
    etalcl ~ 0.128164 # Table 1 CL PPV 35.8% -> 0.358^2
    etalvc ~ 1.079521 # Table 1 V1 PPV 103.9% -> 1.039^2
    etalq ~ 0.399424 # Table 1 Q2 PPV 63.2% -> 0.632^2
    etalvp ~ 0.174724 # Table 1 V2 PPV 41.8% -> 0.418^2
    etalq2 ~ 0.804609 # Table 1 Q3 PPV 89.7% -> 0.897^2
    etalvp2 ~ 0.379456 # Table 1 V3 PPV 61.6% -> 0.616^2

    # Log-normal random effect on the residual SD (Eq. 7).
    etaRUV ~ 0.1024 # Table 1 additive-error row 'etaRUV 0.32' (PPV as a fraction) -> 0.32^2

    # Combined residual error (Eqs. 7-8).
    propSd <- 0.19; label("Proportional residual SD (fraction)") # Table 1 'Proportional Residual Error (%)' = 0.19 (95% CI 0.18, 0.20)
    addSd <- 0.004; label("Additive residual SD (ug/L)") # Table 1 'Additive Residual Error' = 0.004 (printed 'ug/mL'; ug/L per the concentration scale, see vignette)
  })

  model({
    # Normal fat mass (Eqs. 13-14) and its standard value: FFM 56.1 kg for a
    # 70 kg, 1.76 m male (Section 2.3.2).
    fat <- WT - FFM
    nfm_cl <- FFM + ffat_cl * fat
    nfm_v <- FFM + ffat_v * fat
    nfm_std_cl <- 56.1 + ffat_cl * (70 - 56.1)
    nfm_std_v <- 56.1 + ffat_v * (70 - 56.1)
    fsize_cl <- (nfm_cl / nfm_std_cl)^cov_wt_cl
    fsize_v <- (nfm_v / nfm_std_v)^cov_wt_vc

    # Postmenstrual-age maturation of CL (Eq. 16); PAGE in weeks.
    tmat50 <- exp(ltmat50)
    fmat <- PAGE^hill_mat / (tmat50^hill_mat + PAGE^hill_mat)

    # Individual parameters (Eqs. 5-6, 15). Q2 and Q3 scale like CL without
    # maturation (Results: maturation function for clearance).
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

    # Eq. 7: SD = sqrt((Cc * propSd)^2 + addSd^2) * exp(etaRUV), i.e.
    # combined2 with both components scaled by exp(etaRUV).
    ruv_scale <- exp(etaRUV)
    addSd_i <- addSd * ruv_scale
    propSd_i <- propSd * ruv_scale
    Cc ~ add(addSd_i) + prop(propSd_i)
  })
}
