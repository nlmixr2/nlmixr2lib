Ding_2020_isoniazid <- function() {
  description <- "One-compartment population PK model for oral isoniazid in plasma and cerebrospinal fluid (CSF) in Vietnamese adults with tuberculous meningitis (Ding 2020). Absorption through a dose compartment and five transit compartments sharing one rate constant ktr = 6/MTT; first-order elimination with a two-class mixture on CL/F (slow eliminators 18.1 L/h, probability 0.399; fast eliminators 40.7 L/h), supplied as the MIX_FAST_ELIM indicator; a CSF compartment of fixed 0.15 L volume (scaled by fat-free mass) exchanges with central through Q/F with the partition coefficient fixed to 1. Fixed allometric fat-free-mass scaling on CL/F (0.75), V/F and VCSF (1). IIV on F, MTT, CL/F and Q/F; additive-on-log-scale residual error for plasma and CSF."
  reference <- paste(
    "Ding J, Thuy Thuong Thuong N, Pham TV, Heemskerk D, Pouplin T,",
    "Tran CTH, Nguyen MTH, Nguyen PH, Phan LP, Nguyen CVV, Thwaites G,",
    "Tarning J. (2020).",
    "Pharmacokinetics and pharmacodynamics of intensive antituberculosis",
    "treatment of tuberculous meningitis.",
    "Clin Pharmacol Ther 107(4):1023-1033. doi:10.1002/cpt.1783.",
    "Parameter values from Table 2; structure and $OMEGA / $SIGMA variances",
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
      notes = "Janmahasatian fat-free mass computed in the control stream as LBW = 9270*WT/(6680 + 216*BMI) for males and 9270*WT/(8780 + 244*BMI) for females, BMI = WT/HT^2 (HT in m). Allometric scaling (FFM/70)^0.75 on CL/F and (FFM/70)^1 on V/F and VCSF ($PK TVCL, TVV2, TVV3); Q/F is not scaled in the control stream. Reference 70 kg (Table 2 footnote).",
      source_name = "LBW"
    ),
    MIX_FAST_ELIM = list(
      description = "Mixture-model elimination class: 1 = fast eliminator, 0 = slow eliminator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (slow eliminator)",
      notes = "Latent class of the NONMEM $MIX block (NSPOP = 2): MIXNUM = 1 has CL/F THETA(1) = 40.7 L/h (fast), MIXNUM = 2 has THETA(2) = 18.1 L/h (slow), P(2) = THETA(9) = 0.399 (Table 2 'Probability of slow metabolizer'). MIX_FAST_ELIM = as.integer(MIXNUM == 1). In simulation draw MIX_FAST_ELIM ~ Bernoulli(1 - 0.399) per subject. The authors interpret the classes as NAT2 fast and slow acetylator phenotypes, but no genotype was measured; 141 of 233 patients (60.5%) were classified fast (Table S5).",
      source_name = "MIXNUM"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    transit5 = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "isoniazid", units = "mg", specimen = "plasma", verified = TRUE),
    csf = list(analyte = "isoniazid", units = "mg", specimen = "CSF", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 233L,
    n_studies = 1L,
    age_range = "18-86 years (median 34.5 standard arm, 33.0 intensified arm)",
    weight_range = "28-77 kg (median 50.0 standard arm, 48.5 intensified arm)",
    sex_female_pct = 31.3,
    race_ethnicity = "Vietnamese",
    disease_state = "Adults with a clinical diagnosis of tuberculous meningitis; 42.9% HIV-coinfected; baseline Glasgow coma scale median 14 (3-15). All received adjunctive dexamethasone for 6-8 weeks.",
    dose_range = "Isoniazid 5 mg/kg/day orally (maximum 300 mg/day) for 9 months, with rifampicin, pyrazinamide and ethambutol",
    regions = "Vietnam (Hospital for Tropical Diseases, Ho Chi Minh City); PK/PD substudy of trial ISRCTN61649292",
    notes = "Demographics from Table S1. 1,249 plasma and 708 CSF isoniazid concentrations; samples below the LLOQ (9.4% plasma at 12 ug/L, 8.6% CSF at 36 ug/L) were omitted (M1). The individual day-14 CSF Cmax and AUC0-24 from this model drive the survival models Ding_2020_isoniazid_survival_cmax and Ding_2020_isoniazid_survival_auc."
  )

  ini({
    # Table 2 'NONMEM estimates'; identical to the control stream $THETA.
    lcl <- log(18.1)
    label("Apparent oral clearance CL/F in slow eliminators at FFM 70 kg (L/h)") # Table 2 CLslow/F = 18.1 L/h (RSE 5.9%); $THETA (0, 18.1) ; 2. Clearance for subpopulation 2
    cov_mix_fast_elim_cl <- log(40.7 / 18.1)
    label("Log ratio of fast- to slow-eliminator CL/F (unitless)") # Table 2 CLfast/F = 40.7 L/h (RSE 2.4%) over CLslow/F 18.1; $THETA (0, 40.7) ; 1. Clearance for subpopulation 1
    lvc <- log(96.7)
    label("Apparent central volume of distribution V/F at FFM 70 kg (L)") # Table 2 V/F = 96.7 L (RSE 5.7%); $THETA (0, 96.7) ; 3.
    lmtt <- log(0.357)
    label("Mean transit absorption time MTT (h)") # Table 2 MTT = 0.357 h (RSE 15.6%); $THETA (0, 0.357) ; 4.
    ntr <- fixed(5)
    label("Number of absorption transit compartments (unitless)") # Table 2 'No. transit comp.' = 5 fix; $PK NN = 5
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability (fraction)") # Table 2 F = 100% fix; $THETA (1) FIX ; 5.

    # CSF distribution
    lq <- log(0.0344)
    label("Apparent intercompartmental clearance between central and CSF Q/F (L/h)") # Table 2 Q/F = 0.0344 L/h (RSE 9.7%); $THETA (0, 0.0344) ; 6.
    lv_csf <- fixed(log(0.15))
    label("CSF volume VCSF at FFM 70 kg (L)") # Table 2 V csf = 0.15 L fix; $THETA (0.15) FIX ; 8.; $PK TVV3 = THETA(8)*(LBW/70)
    lkp_csf <- fixed(log(1))
    label("Partition coefficient PC on the central-to-CSF flux (unitless)") # Table 2 PC = 1 fix; Results 'estimated to 0.955 ... fixed to 1'; $THETA (1) FIX ; 7.

    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on CL/F (unitless)") # Eq. 2; $PK TVCL = THETA(1 or 2)*(LBW/70)**0.75
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on V/F and VCSF (unitless)") # Eq. 3; $PK TVV2 = THETA(3)*(LBW/70), TVV3 = THETA(8)*(LBW/70)

    # IIV: control stream $OMEGA variances. Table 2 prints 100*sqrt(omega^2),
    # e.g. sqrt(0.0215) = 14.7% for CL/F, sqrt(1.05) = 102.5% for MTT. The
    # CL/F eta is shared by both mixture classes.
    etalfdepot ~ 0.212 # Table 2 IIV F = 46.0%; $OMEGA 0.212 ; 4. Relative bioavailability
    etalmtt ~ 1.05 # Table 2 IIV MTT = 102.5%; $OMEGA 1.05 ; 3. Mean transit time
    etalcl ~ 0.0215 # Table 2 IIV CLslow/F and CLfast/F = 14.7%; $OMEGA 0.0215 ; 1. Clearance
    etalq ~ 0.516 # Table 2 IIV Q/F = 71.8%; $OMEGA 0.516 ; 5. Inter-compartment clearance

    # Residual error: additive on log-transformed concentrations, Y = IPRED +
    # EPS. Table 2 'RUV' = the $SIGMA variance; SD = sqrt(variance).
    expSd <- sqrt(0.299)
    label("Residual error SD on the log scale, plasma (unitless)") # Table 2 RUV for plasma = 0.299 (RSE 4.7%); $SIGMA (0.299)
    expSd_Ccsf <- sqrt(0.274)
    label("Residual error SD on the log scale, CSF (unitless)") # Table 2 RUV for CSF = 0.274 (RSE 16.6%); $SIGMA (0.274)
  })

  model({
    # 1. Individual parameters; the mixture class selects the typical CL/F
    cl <- exp(lcl + cov_mix_fast_elim_cl * MIX_FAST_ELIM + etalcl) * (FFM / 70)^cov_ffm_cl
    vc <- exp(lvc) * (FFM / 70)^cov_ffm_vc
    v_csf <- exp(lv_csf) * (FFM / 70)^cov_ffm_vc
    q <- exp(lq + etalq)
    kp_csf <- exp(lkp_csf)
    mtt <- exp(lmtt + etalmtt)
    ktr <- (ntr + 1) / mtt

    # 2. ODE system ($DES); K23 = Q*PC/V2, K32 = Q/V3
    Cc <- central / vc
    Ccsf <- csf / v_csf
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(transit5) <- ktr * transit4 - ktr * transit5
    d/dt(central) <- ktr * transit5 - cl / vc * central -
      q * kp_csf / vc * central + q / v_csf * csf
    d/dt(csf) <- q * kp_csf / vc * central - q / v_csf * csf

    # 3. Bioavailability ($PK F1 = THETA(5)*EXP(ETA(4)))
    f(depot) <- exp(lfdepot + etalfdepot)

    # 4. Observations: additive error on log-transformed concentrations
    Cc ~ lnorm(expSd)
    Ccsf ~ lnorm(expSd_Ccsf)
  })
}
