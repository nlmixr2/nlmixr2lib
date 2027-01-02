Delavenne_2020_simoctocogAlfa <- function() {
  description <- paste(
    "Sequential population PK-PD-repeated time-to-event (RTTE) model for",
    "human cell line-derived recombinant factor VIII (simoctocog alfa,",
    "Nuwiq) linking plasma FVIII activity (FVIII:C) to endogenous thrombin",
    "potential (ETP) and spontaneous bleeding risk in 66 adults with severe",
    "hemophilia A from the phase IIIb NuPreviq/GENA-21 study (Delavenne",
    "2020). Two-compartment IV PK model fixed from Delavenne 2019 (ChS",
    "assay; CL 2.00 dL/h, V1 27.0 dL, V2 4.51 dL, Q 0.802 dL/h at 70 kg",
    "and 30 years, with allometric body-weight scaling on CL, V1, and V2",
    "and an exponential age effect on CL). Direct Emax PD model (Hill",
    "coefficient fixed to 1) linking FVIII:C to ETP (baseline ETP0 343",
    "(nmol/L)*min, Emax 863 (nmol/L)*min, EC50 60.8 IU/dL). Exponential",
    "RTTE bleeding hazard driven by ETP(t), h(t) = (1/Te) * exp(beta *",
    "ETP(t)) with Te = 6390 h (1/Te = 1.565e-4 /h) and beta = -0.00313",
    "((nmol/L)*min)^-1 (Figure 1; correcting the negative-hazard linear",
    "typo in Appendix 1). Exposes FVIII:C (Cc), thrombinPotential (ETP),",
    "hazard, cumulative hazard (cumhaz), and bleeding-free survival (sur).",
    sep = " "
  )
  reference <- paste(
    "Delavenne X, Ollier E, Lienhart A, Dargaud Y. A new paradigm for",
    "personalized prophylaxis for patients with severe haemophilia A.",
    "Haemophilia. 2020;26(2):228-235. doi:10.1111/hae.13935.",
    "PMID:32100950. PMCID:PMC7154752. Final PD and TTE parameter estimates",
    "in Table 2, hazard equation in Figure 1, and simulated ABR outcomes in",
    "Table 3 and Figure 5. Embedded two-compartment PK model fixed from",
    "Delavenne X, Dargaud Y, Ollier E, Negrier C. Dose tailoring of human",
    "cell line-derived recombinant factor VIII simoctocog alfa: Using a",
    "limited sampling strategy in patients with severe haemophilia A.",
    "Br J Clin Pharmacol. 2019;85(4):771-781. doi:10.1111/bcp.13858.",
    "PMID:30633808. PMCID:PMC6422655 (Table 2 ChS model and Section 3.2",
    "covariate equations).",
    sep = " "
  )
  vignette <- "Delavenne_2020_simoctocogAlfa"
  units <- list(
    time = "h",
    dosing = "IU",
    concentration = "IU/dL (observation Cc is plasma FVIII activity, numerically equivalent to %; PD output thrombinPotential is endogenous thrombin potential in (nmol/L)*min; TTE outputs are hazard in 1/h, cumhaz, and bleeding-free survival probability sur)"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Acts on the embedded PK layer only via power scaling centred at 70 kg: (WT / 70)^0.75 on CL, (WT / 70)^1 on V1, and (WT / 70)^0.546 on V2 (Delavenne 2019 Section 3.2 and Table 2; Delavenne 2020 Table 2 misprints the V2 exponent as 0.564). Cohort median 78.9 kg (mean 80.5 kg, range 50-140 kg; Delavenne 2020 Table 1 and Results).",
      source_name = "BW"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Acts on the embedded PK layer only via an exponential effect on CL centred at 30 years: exp(-0.00805 * (AGE - 30)) (Delavenne 2019 Section 3.2 and Table 2 ChS model; Delavenne 2020 Table 2). Cohort median 33 years (mean 33.6 years, range 18-67 years; Delavenne 2020 Table 1 and Results).",
      source_name = "Age"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "simoctocog alfa (FVIII activity)",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "simoctocog alfa (FVIII activity)",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    cumhaz = list(
      analyte = "Cumulative hazard of a spontaneous bleed",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 66L,
    n_studies = 1L,
    age_range = "18-67 years",
    age_median = "33 years (mean 33.6 years)",
    weight_range = "50-140 kg",
    weight_median = "78.9 kg (mean 80.5 kg)",
    height_range = "155-196 cm (median 177 cm)",
    sex_female_pct = NULL,
    race_ethnicity = NULL,
    disease_state = "Adults with severe hemophilia A (NuPreviq/GENA-21 phase IIIb study, NCT01863758).",
    dose_range = "Single 60 +/- 5 IU/kg IV dose for 72-h PK/PD evaluation; 30-40 IU/kg every other day or three times weekly during 1-3 month standard prophylaxis; PK-guided individualized IV prophylaxis targeting FVIII trough >= 1 IU/dL and peak <= 200 IU/dL for 6 months.",
    regions = "Multicentre (NuPreviq/GENA-21).",
    biomarkers = "832 FVIII:C measurements (10-14 per patient), 361 thrombin generation assay (TGA) ETP measurements (1-10 per patient), and 91 spontaneous bleeds in 20/66 patients (0-33 per patient; observed annualized spontaneous bleeding rate 5.2, 95% CI 3.9-6.6).",
    notes = "Baseline demographics from Delavenne 2020 Table 1 and Results. Embedded two-compartment PK parameters were taken from Delavenne 2019 (N = 115 severe hemophilia A patients across GENA-01, GENA-03, and GENA-21; median age 31 years [range 2-67], median weight 70 kg [range 13-140]; ChS assay model). Sequential PK-PD-RTTE analysis fitted with SAEM in Monolix 2018R1."
  )

  ini({
    # ------------------------------------------------------------------
    # PK layer -- taken from Delavenne 2019 Table 2 (ChS model; Ref 12),
    # reproduced as 'F' rows in Delavenne 2020 Table 2.
    # Delavenne 2019 Table 2 reports mL/h and mL (converted here to dL/h
    # and dL so Dose [IU] / Vc [dL] gives FVIII:C in IU/dL = %);
    # Delavenne 2020 Table 2 misprints the units as L/h and L.
    # ------------------------------------------------------------------
    lcl <- fixed(log(2.00)); label("Clearance at 70 kg and 30 years, taken from Delavenne 2019 (dL/h)")       # Delavenne 2020 Table 2 'Cl' = 200 F (misprinted L/h); Delavenne 2019 Table 2 ChS = 200 mL/h (RSE 4%) = 2.00 dL/h
    lvc <- fixed(log(27.0)); label("Central volume at 70 kg, taken from Delavenne 2019 (dL)")                  # Delavenne 2020 Table 2 'V1' = 2700 F (misprinted L); Delavenne 2019 Table 2 ChS = 2700 mL (RSE 2%) = 27.0 dL
    lvp <- fixed(log(4.51)); label("Peripheral volume at 70 kg, taken from Delavenne 2019 (dL)")               # Delavenne 2020 Table 2 'V2' = 451 F (misprinted L); Delavenne 2019 Table 2 ChS = 451 mL (RSE 9%) = 4.51 dL
    lq  <- fixed(log(0.802)); label("Inter-compartmental clearance, taken from Delavenne 2019 (dL/h)")         # Delavenne 2020 Table 2 'Q' = 80.2 F (misprinted L/h); Delavenne 2019 Table 2 ChS = 80.2 mL/h (RSE 15%) = 0.802 dL/h

    cov_wt_cl  <- fixed(0.75); label("Allometric exponent of (WT / 70) on CL, taken from Delavenne 2019 (unitless)")    # Delavenne 2020 Table 2 'beta_BW,Cl' = 0.75 F; Delavenne 2019 Table 2 = 0.75 FIX
    cov_age_cl <- fixed(-0.00805); label("Exponential coefficient of (AGE - 30) on CL, taken from Delavenne 2019 (1/year)") # Delavenne 2020 Table 2 'beta_Age,Cl' = -0.00805 F; Delavenne 2019 Table 2 ChS = -0.00805 (RSE 26%)
    cov_wt_vc  <- fixed(1); label("Allometric exponent of (WT / 70) on V1, taken from Delavenne 2019 (unitless)")       # Delavenne 2020 Table 2 'beta_BW,V1' = 1 F; Delavenne 2019 Table 2 = 1 FIX
    cov_wt_vp  <- fixed(0.546); label("Allometric exponent of (WT / 70) on V2, taken from Delavenne 2019 (unitless)")   # Delavenne 2019 Table 2 ChS 'bWTVp' = 0.546 (RSE 22%); Delavenne 2020 Table 2 misprints transposed digits '0.564 F'

    # ------------------------------------------------------------------
    # PD layer -- ETP direct Emax model (Delavenne 2020 Table 2 & Results)
    # ------------------------------------------------------------------
    le0   <- log(343); label("Baseline endogenous thrombin potential, ETP0 ((nmol/L)*min)")                    # Delavenne 2020 Table 2 'ETP0, (nmol/L)*min' = 343
    lemax <- log(863); label("Maximum FVIII-induced ETP increase, Emax ((nmol/L)*min)")                        # Delavenne 2020 Table 2 'Emax, (nmol/L)*min' = 863
    lec50 <- log(60.8); label("FVIII activity producing half-maximal ETP increase, EC50 (IU/dL)")              # Delavenne 2020 Table 2 'EC50 FVIII:C, %' = 60.8
    hill  <- fixed(1); label("Hill coefficient of the ETP Emax model, N (unitless)")                           # Delavenne 2020 Table 2 'N' = 1; Results: 'For n = 1, the model is simply known as an Emax model'

    # ------------------------------------------------------------------
    # RTTE layer -- spontaneous bleeding exponential hazard
    # (Delavenne 2020 Table 2 & Figure 1). Monolix parameterizes the
    # constant baseline hazard via Te = 6390 h (S(Te) = exp(-1) ~= 0.37,
    # described in Results as 'approximately 0.4'), so lambda_0 = 1 / Te.
    # ------------------------------------------------------------------
    lhaz_rate  <- log(1 / 6390); label("Baseline spontaneous bleeding hazard rate, 1/Te (1/h)")                 # Delavenne 2020 Table 2 'Te, h' = 6390 -> lambda_0 = 1/6390 = 1.5649e-4 /h
    cov_etp_haz <- -0.00313; label("Log-linear effect of ETP on spontaneous bleeding hazard (1/((nmol/L)*min))") # Delavenne 2020 Table 2 'Cov_PK/PD_TTE' = -0.00313; Figure 1: h(B) = lambda_0 * exp(beta * ETP)

    # ------------------------------------------------------------------
    # Inter-individual variability -- Monolix reports omega (SD on the
    # log scale) multiplied by 100 in Table 2, so variance = (val/100)^2.
    # Verified against Table 3 simulated mean ABRs (omega_Te = 1.82
    # reproduces Table 3 to within 0-4%, whereas CV = 182% under-predicts
    # ABR by 2.5-fold). PK IIV block and CL-V1 correlation (r = 0.351)
    # taken from Delavenne 2019 Table 2 ChS.
    # ------------------------------------------------------------------
    etalcl + etalvc ~ fixed(c(
      0.114244,
      0.026100, 0.0484
    ))                         # Delavenne 2020 Table 2 'Cl' IIV 33.8 F (0.338^2), 'V1' IIV 22 F (0.22^2); Delavenne 2019 Table 2 ChS 'Corr_Cl_Vc' = 35.1% (0.351 * 0.338 * 0.22 = 0.026100)
    etalvp      ~ fixed(0.077284) # Delavenne 2020 Table 2 'V2' IIV 27.8 F (0.278^2 = 0.077284)
    etale0      ~ 0.303601     # Delavenne 2020 Table 2 'ETP0' IIV 55.1 (0.551^2 = 0.303601)
    etalemax    ~ 0.043681     # Delavenne 2020 Table 2 'Emax' IIV 20.9 (0.209^2 = 0.043681)
    etalec50    ~ 0.231361     # Delavenne 2020 Table 2 'EC50' IIV 48.1 (0.481^2 = 0.231361)
    etalhaz_rate ~ 3.3124       # Delavenne 2020 Table 2 'Te' IIV 182 (1.82^2 = 3.3124; symmetric normal eta on log(1/Te) = -log(Te))

    # ------------------------------------------------------------------
    # Residual error -- PK error taken from Delavenne 2019 Table 2 ChS
    # (additive 0.0181 IU/mL converted x100 to 1.81 IU/dL to match Cc in
    # IU/dL; proportional 0.0867 = 8.67%). PD proportional error 0.30 =
    # 30% (Delavenne 2020 Table 2 and Results).
    # ------------------------------------------------------------------
    addSd  <- fixed(1.81); label("Additive residual error for FVIII activity, taken from Delavenne 2019 (IU/dL)")         # Delavenne 2020 Table 2 'Error model PK additive' = 0.0181 F (IU/mL in Monolix mL-volume parameterization, x100 = 1.81 IU/dL)
    propSd <- fixed(0.0867); label("Proportional residual error for FVIII activity, taken from Delavenne 2019 (fraction)") # Delavenne 2020 Table 2 'Error model PK proportional' = 0.0867 F (fraction = 8.67%)
    propSd_thrombinPotential <- 0.3; label("Proportional residual error for ETP (fraction)")                               # Delavenne 2020 Table 2 'Error model PD proportional' = 0.3 (fraction = 30%; Results text: '0.3')
  })

  model({
    # 1. Embedded two-compartment PK (Delavenne 2019 Section 3.2 & Table 2 ChS)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * exp(cov_age_cl * (AGE - 30))
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vp
    q  <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)

    # 2. Direct Emax PD model for endogenous thrombin potential (ETP)
    # Delavenne 2020 Results equation (n = 1): ETP = ETP0 + Emax * C / (EC50 + C)
    e0   <- exp(le0 + etale0)
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50 + etalec50)

    cfviii <- max(Cc, 0)
    thrombinPotential <- e0 + emax * cfviii^hill / (ec50^hill + cfviii^hill)
    thrombinPotential ~ prop(propSd_thrombinPotential)

    # 3. Repeated time-to-event (RTTE) spontaneous bleeding hazard
    # Delavenne 2020 Figure 1: h(t) = (1/Te) * exp(beta * ETP(t))
    # (correcting Appendix 1 linear typo 1 + beta*ETP which goes negative for ETP > 319.5)
    haz_rate <- exp(lhaz_rate + etalhaz_rate)
    hazard  <- haz_rate * exp(cov_etp_haz * thrombinPotential)

    d/dt(cumhaz) <- hazard
    cumhaz(0)    <- 0
    sur          <- exp(-cumhaz)
  })
}
