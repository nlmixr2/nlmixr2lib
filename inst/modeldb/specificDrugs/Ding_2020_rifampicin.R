Ding_2020_rifampicin <- function() {
  description <- "One-compartment population PK model for oral rifampicin in plasma and cerebrospinal fluid (CSF) in Vietnamese adults with tuberculous meningitis given 10 or 15 mg/kg daily (Ding 2020). Absorption through a dose compartment and five transit compartments sharing one rate constant ktr = 6/MTT; autoinduction via an enzyme-turnover pool (Emax, EC50 and kENZ fixed to Svensson 2018) that multiplies the pre-induced clearance; saturable dose-dependent relative bioavailability above 450 mg (Fmax and ED50 fixed); a CSF compartment of fixed 0.15 L volume (scaled by fat-free mass) exchanges with central through Q, the central-to-CSF flux scaled by a partition coefficient PC that rises linearly with CSF protein. Fixed allometric fat-free-mass scaling on CL/F (0.75), V/F and VCSF (1). IIV on F, MTT, CL/F, V/F and Q/F; additive-on-log-scale residual error for plasma and CSF."
  reference <- paste(
    "Ding J, Thuy Thuong Thuong N, Pham TV, Heemskerk D, Pouplin T,",
    "Tran CTH, Nguyen MTH, Nguyen PH, Phan LP, Nguyen CVV, Thwaites G,",
    "Tarning J. (2020).",
    "Pharmacokinetics and pharmacodynamics of intensive antituberculosis",
    "treatment of tuberculous meningitis.",
    "Clin Pharmacol Ther 107(4):1023-1033. doi:10.1002/cpt.1783.",
    "Parameter values from Table 1; structure and $OMEGA / $SIGMA variances",
    "from the NONMEM control stream in Supplementary 'NONMEM Code'.",
    sep = " "
  )
  vignette <- "Ding_2020_antituberculosis_tbm"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Janmahasatian fat-free mass computed in the control stream as LBW = 9270*WT/(6680 + 216*BMI) for males and 9270*WT/(8780 + 244*BMI) for females, BMI = WT/HT^2 (HT in m). Allometric scaling (FFM/70)^0.75 on CL/F and (FFM/70)^1 on V/F and VCSF ($PK TVCL, TVV2, TVV3); Q/F is not scaled in the control stream. Reference 70 kg (Table 1 footnote). Cohort body weight median 50.0 kg (standard arm, range 28-73) and 48.5 kg (intensified arm, range 31-77), Table S1.",
      source_name = "LBW"
    ),
    DOSE = list(
      description = "Administered rifampicin dose on the dosing record",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "Dose-dependent relative bioavailability F = 1 + Fmax*(DOSE - 450)/(ED50 + (DOSE - 450)) (Eq. 1; $PK CDOSE). Reference 450 mg. As printed the function turns negative below 450 mg and is singular at DOSE = 383 mg, so the increase is clamped to zero below 450 mg (F = 1), following the Svensson 2018 function from which Fmax and ED50 are fixed; see the vignette. Must be set on every record (it is read on the dose record).",
      source_name = "DOSE"
    ),
    CSF_TPRO = list(
      description = "CSF total protein concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect on the partition coefficient, PC = PCTV*(1 + 0.141*(CSF_TPRO - 1.6)) (Table 1 footnote; $PK CCSFP). Reference 1.6 g/L. Cohort median 1.5 g/L (standard, range 0-8.7) and 1.7 g/L (intensified, 0.4-8.7), Table S1.",
      source_name = "CSFP"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit5 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rifampicin", units = "mg", specimen = "plasma", verified = TRUE),
    csf = list(analyte = "rifampicin", units = "mg", specimen = "CSF", verified = TRUE),
    enz_pool = list(
      analyte = "metabolising enzyme (relative amount, pre-induced = 1)",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 233L,
    n_studies = 1L,
    age_range = "18-86 years (median 34.5 standard arm, 33.0 intensified arm)",
    weight_range = "28-77 kg (median 50.0 standard arm, 48.5 intensified arm)",
    sex_female_pct = 31.3,
    race_ethnicity = "Vietnamese",
    disease_state = "Adults with a clinical diagnosis of tuberculous meningitis; 42.9% HIV-coinfected (efavirenz-based ART); MRC grade 1/2/3 33.9%/45.5%/20.6%; baseline Glasgow coma scale median 14 (3-15). All received adjunctive dexamethasone for 6-8 weeks.",
    dose_range = "Rifampicin 10 mg/kg/day orally (standard arm, n = 118) or 15 mg/kg/day for the first 8 weeks (intensified arm, n = 115), with isoniazid, pyrazinamide and ethambutol",
    regions = "Vietnam (Hospital for Tropical Diseases, Ho Chi Minh City); PK/PD substudy of trial ISRCTN61649292",
    notes = "Demographics from Table S1. 1,249 plasma and 708 CSF rifampicin concentrations; intensive plasma sampling at day 14 (0-12 h) in 60 patients and paired plasma/CSF sampling at months 1, 2, 3 (HIV-positive only) and 9. Plasma samples below the 8 ug/L LLOQ (3.4%) were omitted (M1) and CSF samples below the 32 ug/L LLOQ (7.8%) handled by M6 (Supplementary Results)."
  )

  ini({
    # Table 1 'NONMEM estimates'; identical to the control stream $THETA.
    lcl <- log(10.1)
    label("Apparent pre-induced oral clearance CL/F at FFM 70 kg (L/h)") # Table 1 CL/F = 10.1 L/h (RSE 5.0%); $THETA (0, 10.1) ; 1. Clearance
    lvc <- log(76.0)
    label("Apparent central volume of distribution V/F at FFM 70 kg (L)") # Table 1 V/F = 76.0 L (RSE 4.9%); $THETA (0, 76) ; 2. Central volume
    lmtt <- log(0.99)
    label("Mean transit absorption time MTT (h)") # Table 1 MTT = 0.99 h (RSE 7.2%); $THETA (0, 0.99) ; 3. Mean transit time
    ntr <- fixed(5)
    label("Number of absorption transit compartments (unitless)") # Table 1 'No. transit comp.' = 5 fix; $PK NN = 5
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability at the 450 mg reference dose (fraction)") # Table 1 F = 100% fix; $THETA (1) FIX ; 4. Relative bioavailability

    # Autoinduction (enzyme turnover) and dose-dependent bioavailability,
    # fixed to previously reported values (Methods 'PK modeling', ref 4).
    emax <- fixed(1.16)
    label("Maximum fractional increase in the enzyme formation rate Emax (unitless)") # Table 1 Emax = 1.16 fix; $THETA (1.16) FIX ; 5.
    lec50 <- fixed(log(0.0699))
    label("Plasma rifampicin concentration giving half of Emax (mg/L)") # Table 1 EC50 = 0.0699 mg/L fix; $THETA (0.0699) FIX ; 6.
    lkenz <- fixed(log(0.00603))
    label("First-order enzyme degradation rate constant kENZ (1/h)") # Table 1 k enz = 0.00603 1/h fix; $THETA (0.00603) FIX ; 7.
    fdepot_dosemax <- fixed(0.504)
    label("Maximal increase in relative bioavailability above the 450 mg reference dose Fmax (fraction)") # Table 1 Fmax = 0.504 fix; Eq. 1; $THETA (0.504) FIX ; 11.
    fdepot_dose50 <- fixed(67)
    label("Dose increment above 450 mg giving half of Fmax ED50 (mg)") # Table 1 ED50 = 67 mg fix; Eq. 1; $THETA (67) FIX ; 12.

    # CSF distribution
    lq <- log(0.00387)
    label("Apparent intercompartmental clearance between central and CSF Q/F (L/h)") # Table 1 Q/F = 0.00387 L/h (RSE 14.5%); $THETA (0, 0.00387) ; 8.
    lv_csf <- fixed(log(0.15))
    label("CSF volume VCSF at FFM 70 kg (L)") # Table 1 V csf = 0.15 L fix; $THETA (0.15) FIX ; 10.; $PK TVV3 = THETA(10)*(LBW/70)
    lkp_csf <- log(0.0712)
    label("Partition coefficient PC on the central-to-CSF flux at CSF protein 1.6 g/L (unitless)") # Table 1 PC = 0.0712 (RSE 4.3%); $THETA (0, 0.0712) ; 9.
    cov_csf_tpro_kp_csf <- 0.141
    label("Linear fractional change in PC per g/L of CSF protein above 1.6 g/L (1/(g/L))") # Table 1 'CSF protein on PC (%)' = 14.1 (RSE 20.6%); $THETA (0, 0.141) ; 13.

    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on CL/F (unitless)") # Eq. 2; $PK TVCL = THETA(1)*((LBW/70)**0.75)
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on V/F and VCSF (unitless)") # Eq. 3; $PK TVV2 = THETA(2)*(LBW/70), TVV3 = THETA(10)*(LBW/70)

    # IIV: control stream $OMEGA variances. Table 1 prints 100*sqrt(omega^2),
    # e.g. sqrt(0.115) = 33.9% for CL/F, sqrt(0.924) = 96.1% for Q/F.
    etalfdepot ~ 0.11 # Table 1 IIV F = 33.2%; $OMEGA 0.11 ; 4. Relative bioavailability
    etalmtt ~ 0.474 # Table 1 IIV MTT = 68.8%; $OMEGA 0.474 ; 3. Mean transit time
    etalcl ~ 0.115 # Table 1 IIV CL/F = 33.9%; $OMEGA 0.115 ; 1. Clearance
    etalvc ~ 0.0462 # Table 1 IIV V/F = 21.5%; $OMEGA 0.0462 ; 2. Central volume
    etalq ~ 0.924 # Table 1 IIV Q/F = 96.1%; $OMEGA 0.924 ; 8. Inter-compartment clearance

    # Residual error: additive on log-transformed concentrations, Y = IPRED +
    # EPS. Table 1 'RUV' = the $SIGMA variance; SD = sqrt(variance).
    expSd <- sqrt(0.253)
    label("Residual error SD on the log scale, plasma (unitless)") # Table 1 RUV for plasma = 0.253 (RSE 3.3%); $SIGMA (0.253)
    expSd_Ccsf <- sqrt(0.490)
    label("Residual error SD on the log scale, CSF (unitless)") # Table 1 RUV for CSF = 0.490 (RSE 5.4%); $SIGMA (0.49)
  })

  model({
    # 1. Covariate terms
    # Eq. 1 dose-dependent bioavailability, clamped at F = 1 below 450 mg
    dose_excess <- 0
    if (DOSE > 450) {
      dose_excess <- DOSE - 450
    }
    f_dose <- 1 + fdepot_dosemax * dose_excess / (fdepot_dose50 + dose_excess)
    # Table 1 footnote: PC = PCTV*(1 + theta*(proteinCSF - 1.6))
    kp_csf_prot <- 1 + cov_csf_tpro_kp_csf * (CSF_TPRO - 1.6)

    # 2. Individual parameters
    cl <- exp(lcl + etalcl) * (FFM / 70)^cov_ffm_cl
    vc <- exp(lvc + etalvc) * (FFM / 70)^cov_ffm_vc
    v_csf <- exp(lv_csf) * (FFM / 70)^cov_ffm_vc
    q <- exp(lq + etalq)
    kp_csf <- exp(lkp_csf) * kp_csf_prot
    mtt <- exp(lmtt + etalmtt)
    ktr <- (ntr + 1) / mtt
    ec50 <- exp(lec50)
    kenz <- exp(lkenz)

    # 3. ODE system ($DES). Elimination is CL times the relative enzyme
    # amount, which starts at 1 and is produced at kENZ*(1 + EFF).
    Cc <- central / vc
    Ccsf <- csf / v_csf
    eff <- emax * Cc / (ec50 + Cc)
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(transit5) <- ktr * transit4 - ktr * transit5
    d/dt(central) <- ktr * transit5 - cl / vc * enz_pool * central -
      q * kp_csf / vc * central + q / v_csf * csf
    d/dt(csf) <- q * kp_csf / vc * central - q / v_csf * csf
    d/dt(enz_pool) <- kenz * (1 + eff) - kenz * enz_pool
    enz_pool(0) <- 1

    # 4. Bioavailability ($PK F1 = THETA(4)*CDOSE*EXP(ETA(4)))
    f(depot) <- exp(lfdepot + etalfdepot) * f_dose

    # 5. Observations: additive error on log-transformed concentrations
    Cc ~ lnorm(expSd)
    Ccsf ~ lnorm(expSd_Ccsf)
  })
}
