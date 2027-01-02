Ekstrand_2019_dexamethasone_horse <- function() {
  description <- paste(
    "Veterinary (horse). Population PK/PD model of intra-articular",
    "dexamethasone in Standardbred horses with lipopolysaccharide (LPS)",
    "induced radiocarpal synovitis (Ekstrand 2019). Three-compartment PK:",
    "a synovial-fluid compartment (dose site; volume fixed at 0.2 mL/kg)",
    "that exchanges bidirectionally with central plasma by first-order rate",
    "constants and loses drug directly from the joint, plus a two-compartment",
    "plasma/tissue disposition with linear clearance. The objective lameness",
    "response (change from baseline in the forelimb impact lameness metric",
    "HDmin, mm) follows an indirect-response model whose input is a",
    "bi-exponential LPS challenge function of time since the LPS injection,",
    "inhibited by the synovial-fluid dexamethasone concentration (Imax model).",
    "Volumes and clearances are per kg body weight and scale linearly with WT.",
    "Model time zero is the intra-articular LPS injection; dexamethasone was",
    "given 2 h later. Between-horse variances and residual-error magnitudes",
    "were not reported and are fixed to zero."
  )
  reference <- paste(
    "Ekstrand C, Bondesson U, Giving E, Hedeland M, Ingvast-Larsson C,",
    "Jacobsen S, Lofgren M, Moen L, Rhodin M, Saetra T, Ranheim B.",
    "Disposition and effect of intra-articularly administered dexamethasone",
    "on lipopolysaccharide induced equine synovitis. Acta Vet Scand.",
    "2019;61:28. doi:10.1186/s13028-019-0464-2"
  )
  vignette <- "Ekstrand_2019_dexamethasone_horse"
  dosing <- c("synovial", "central")
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  # The objective lameness response R (Eqs. 18 and 20), modelled as the change
  # from baseline in HDmin (mm); one paper's clinical endpoint.
  paper_specific_compartments <- c("lameness_cfb")

  compartmentData <- list(
    synovial = list(
      analyte = "dexamethasone",
      units = "mg",
      specimen = "synovial fluid",
      verified = TRUE
    ),
    central = list(
      analyte = "dexamethasone",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "dexamethasone",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    lameness_cfb = list(
      analyte = "forelimb impact lameness, change from baseline in HDmin",
      units = "mm",
      specimen = "not applicable",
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
        "The paper reports every volume in mL/kg and every clearance in",
        "mL/kg/h (Table 2); WT converts them to the individual horse, so",
        "volumes and clearances scale linearly with weight and the rate",
        "constants do not. Individual weights were not reported; the",
        "study horses weighed 429-550 kg."
      ),
      source_name = "BW"
    )
  )

  population <- list(
    species = "horse",
    n_subjects = 12L,
    n_studies = 2L,
    age_range = "3-9 years (IA study); 6-20 years (IV study)",
    weight_range = "429-550 kg (IA study); 430-584 kg (IV study)",
    sex_female_pct = 58.3,
    breeds = "Standardbred",
    disease_state = paste(
      "Healthy horses with experimental LPS-induced synovitis of the",
      "radiocarpal joint (2 ng E. coli O55:B5 LPS intra-articularly)"
    ),
    dose_range = paste(
      "Single intra-articular dexamethasone (as dexamethasone 21-phosphate",
      "disodium) 0.01, 0.03, 0.1, 0.3, 1 or 3 mg, one dose per horse, 2 h after",
      "the LPS challenge; historical IV data: bolus plus 3-h infusion",
      "0.1 + 0.07, 1 + 0.7 and 10 + 7 ug/kg"
    ),
    regions = "Norway (IA study); Sweden (IV study)",
    notes = paste(
      "Six horses (3 mares, 3 geldings) in a randomised, placebo-controlled,",
      "blinded two-period crossover (LPS + dexamethasone vs LPS + saline in",
      "the contralateral joint; Table 1). Synovial-fluid and plasma",
      "dexamethasone were fitted jointly with the plasma data of six further",
      "horses (4 mares, 2 geldings) given IV dexamethasone (Ekstrand 2016).",
      "Sequential PK then PD estimation in Phoenix NLME 8.0."
    )
  )

  paper_specific_parameters <- c(
    "la_lipopolysaccharide1",
    "la_lipopolysaccharide2",
    "lk_lipopolysaccharide1",
    "lk_lipopolysaccharide2",
    "lpow_lipopolysaccharide1",
    "lpow_lipopolysaccharide2"
  )

  ini({
    # Structure: Ekstrand 2019 Figure 1 and Eqs. 1-8 (PK) and 17-20 (PD).
    # Values: typical-value ('tv') rows of Table 2 (PK) and Table 3 (PD).
    # Table 2 volumes are mL/kg and clearances mL/kg/h; they are written
    # here in L/kg and L/h/kg.

    # ---- Synovial-fluid compartment (Eqs. 1-3) ----
    lv_synovial <- fixed(log(0.0002)); label("Synovial-fluid volume per kg body weight Vsyn (L/kg)") # Table 2 tv Vsyn = 0.2 mL/kg; Eq. 3 and Methods: typical value fixed for identifiability
    lk_synovial_central <- log(0.6); label("Synovial-fluid-to-plasma rate constant kap (1/h)") # Table 2 tv kap = 0.6 1/h
    lk_central_synovial <- log(0.15); label("Plasma-to-synovial-fluid rate constant kpa (1/h)") # Table 2 tv kpa = 0.15 1/h
    lkel_synovial <- log(0.010); label("Direct elimination rate constant from the joint kel (1/h)") # Table 2 tv kel = 0.010 1/h

    # ---- Plasma disposition (Eqs. 4, 6-8) ----
    lvc <- log(0.338); label("Central volume per kg body weight Vc (L/kg)") # Table 2 tv Vc = 338 mL/kg
    lvp <- log(1.123); label("Peripheral volume per kg body weight Vt (L/kg)") # Table 2 tv Vt = 1123 mL/kg
    lcl <- log(0.246); label("Plasma clearance per kg body weight Cl (L/h/kg)") # Table 2 tv Cl = 246 mL/kg/h; Results: 'typical value for total plasma clearance ... 246 mL/kg/h'
    lq <- log(0.495); label("Intercompartmental clearance per kg body weight Cld (L/h/kg)") # Table 2 tv Cld = 495 mL/kg/h

    # ---- Lameness response (Eqs. 17-20) ----
    lic50 <- log(4.0); label("Synovial-fluid dexamethasone concentration at half-maximal inhibition IC50 (ng/mL)") # Table 3 tv IC50 = 4.0 ng/mL
    limax <- log(0.84); label("Maximal inhibition of the lameness input Imax (fraction)") # Table 3 tv Imax = 0.84
    lkout <- log(0.44); label("Fractional turnover rate of the lameness response kout (1/h)") # Table 3 tv kout = 0.44 1/h
    la_lipopolysaccharide1 <- log(3.5); label("Amplitude of the first LPS-challenge term ALPS1 (mm/h)") # Table 3 tv ALPS1 = 3.5 R/h
    la_lipopolysaccharide2 <- log(48.4); label("Amplitude of the second LPS-challenge term ALPS2 (mm/h)") # Table 3 tv ALPS2 = 48.4 R/h
    lk_lipopolysaccharide1 <- log(0.04); label("Rate constant of the first LPS-challenge term kLPS1 (1/h)") # Table 3 tv kLPS1 = 0.04 1/h
    lk_lipopolysaccharide2 <- log(0.65); label("Rate constant of the second LPS-challenge term kLPS2 (1/h)") # Table 3 tv kLPS2 = 0.65 1/h
    lpow_lipopolysaccharide1 <- log(3.9); label("Amplifying exponent of the first LPS-challenge term gamma1 (unitless)") # Table 3 tv gamma1 = 3.9
    lpow_lipopolysaccharide2 <- log(0.8); label("Amplifying exponent of the second LPS-challenge term gamma2 (unitless)") # Table 3 tv gamma2 = 0.8

    # ---- Between-horse variability (Eq. 9, exponential on every parameter) ----
    # Table 2 and Table 3 print the individual post hoc estimates of horses
    # A-F but no variances; the omegas are set to zero.
    etalv_synovial ~ fixed(0) # Eq. 3 Vhorse = 0.2 * exp(eta_horse); omega not reported
    etalk_synovial_central ~ fixed(0) # Eq. 9; omega not reported
    etalk_central_synovial ~ fixed(0) # Eq. 9; omega not reported
    etalkel_synovial ~ fixed(0) # Eq. 9; omega not reported
    etalvc ~ fixed(0) # Eq. 9; omega not reported
    etalvp ~ fixed(0) # Eq. 9; omega not reported
    etalcl ~ fixed(0) # Eq. 9; omega not reported
    etalq ~ fixed(0) # Eq. 9; omega not reported
    etalic50 ~ fixed(0) # Eq. 9; omega not reported
    etalimax ~ fixed(0) # Eq. 9; omega not reported
    etalkout ~ fixed(0) # Eq. 9; omega not reported
    etala_lipopolysaccharide1 ~ fixed(0) # Eq. 9; omega not reported
    etala_lipopolysaccharide2 ~ fixed(0) # Eq. 9; omega not reported
    etalk_lipopolysaccharide1 ~ fixed(0) # Eq. 9; omega not reported
    etalk_lipopolysaccharide2 ~ fixed(0) # Eq. 9; omega not reported
    etalpow_lipopolysaccharide1 ~ fixed(0) # Eq. 9; omega not reported
    etalpow_lipopolysaccharide2 ~ fixed(0) # Eq. 9; omega not reported

    # ---- Residual error (Methods: multiplicative error for both analytes and lameness) ----
    propSd <- fixed(0); label("Proportional residual error, plasma dexamethasone; magnitude not reported (fraction)") # Methods 'Dexamethasone concentration-time analyses': proportional error model, SD not reported
    propSd_Csynovial <- fixed(0); label("Proportional residual error, synovial-fluid dexamethasone; magnitude not reported (fraction)") # Methods: proportional error model, SD not reported
    propSd_lameness_cfb <- fixed(0); label("Proportional residual error, lameness response; magnitude not reported (fraction)") # Methods: proportional error model for lameness data, SD not reported
  })

  model({
    # 1. Individual parameters (Eq. 9); volumes and clearances per kg x WT
    v_synovial <- exp(lv_synovial + etalv_synovial) * WT
    k_synovial_central <- exp(lk_synovial_central + etalk_synovial_central)
    k_central_synovial <- exp(lk_central_synovial + etalk_central_synovial)
    kel_synovial <- exp(lkel_synovial + etalkel_synovial)
    vc <- exp(lvc + etalvc) * WT
    vp <- exp(lvp + etalvp) * WT
    cl <- exp(lcl + etalcl) * WT
    q <- exp(lq + etalq) * WT

    ic50 <- exp(lic50 + etalic50)
    imax <- exp(limax + etalimax)
    kout <- exp(lkout + etalkout)
    a_lipopolysaccharide1 <- exp(la_lipopolysaccharide1 + etala_lipopolysaccharide1)
    a_lipopolysaccharide2 <- exp(la_lipopolysaccharide2 + etala_lipopolysaccharide2)
    k_lipopolysaccharide1 <- exp(lk_lipopolysaccharide1 + etalk_lipopolysaccharide1)
    k_lipopolysaccharide2 <- exp(lk_lipopolysaccharide2 + etalk_lipopolysaccharide2)
    pow_lipopolysaccharide1 <- exp(lpow_lipopolysaccharide1 + etalpow_lipopolysaccharide1)
    pow_lipopolysaccharide2 <- exp(lpow_lipopolysaccharide2 + etalpow_lipopolysaccharide2)

    # 2. Concentrations (Eqs. 2, 7, 8); amounts in mg, volumes in L, so
    #    amount / volume is mg/L and x 1000 gives ng/mL
    Cc <- central / vc * 1000
    Csynovial <- synovial / v_synovial * 1000

    # 3. PK (Eqs. 1, 4 and 6). Eq. 6 prints 'Amt_t = Cld * (Cp - Ct)'; it is
    #    the rate of change of the peripheral amount, the mass balance of
    #    the Cld term of Eq. 4.
    d/dt(synovial) <- k_central_synovial * central - k_synovial_central * synovial - kel_synovial * synovial
    d/dt(central) <- -cl * central / vc - q * (central / vc - peripheral1 / vp) -
      (k_central_synovial * central - k_synovial_central * synovial)
    d/dt(peripheral1) <- q * (central / vc - peripheral1 / vp)

    # 4. LPS challenge function (Eq. 17); t is the time since the
    #    intra-articular LPS injection (h)
    s_lipopolysaccharide <- (a_lipopolysaccharide1 * k_lipopolysaccharide1 * t * exp(-k_lipopolysaccharide1 * t))^pow_lipopolysaccharide1 +
      (a_lipopolysaccharide2 * k_lipopolysaccharide2 * t * exp(-k_lipopolysaccharide2 * t))^pow_lipopolysaccharide2

    # 5. Inhibition by synovial-fluid dexamethasone (Eq. 19) and the
    #    indirect lameness response (Eq. 20), R(0) = 0 (change from baseline)
    inh <- 1 - imax * Csynovial / (ic50 + Csynovial)
    d/dt(lameness_cfb) <- s_lipopolysaccharide * inh - kout * lameness_cfb

    # 6. Observations and residual error
    Cc ~ prop(propSd)
    Csynovial ~ prop(propSd_Csynovial)
    lameness_cfb ~ prop(propSd_lameness_cfb)
  })
}
