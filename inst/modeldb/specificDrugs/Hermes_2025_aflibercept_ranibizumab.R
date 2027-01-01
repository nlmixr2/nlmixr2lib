Hermes_2025_aflibercept_ranibizumab <- function() {
  description <- "Population PK/PD model of retinal central subfield thickness (CST, um, home optical coherence tomography) in eyes with neovascular or intermediate age-related macular degeneration under intravitreal aflibercept or ranibizumab (Hermes 2025). The PK state is the drug amount in the vitreous (mg; no volume) with first-order elimination at a fixed, drug-specific half-life (aflibercept 9 days, ranibizumab 6.5 days) and an estimated initial amount carried over from prior chronic therapy. CST follows an indirect-response model in which the vitreous amount stimulates kout through a sigmoid Emax with drug-specific EC50 (shared IIV). The model is reparameterised so that kout = kin / (CSTMIN + CSTDEL) and Emax = CSTDEL / CSTMIN: untreated CST rises to CSTMIN + CSTDEL and maximal treatment cannot lower it below CSTMIN. The drug is selected by the TRT_AFLIBERCEPT / TRT_RANIBIZUMAB indicators (both 0 = untreated eye). Additive residual error in um."
  reference <- "Hermes J, Steiert B. Optimizing Early Ophthalmology Clinical Trials: Home OCT and Modeling Can Reduce Sample Size by 20% to 40%. Transl Vis Sci Technol. 2025;14(9):2. doi:10.1167/tvst.14.9.2. PMCID: PMC12410251."
  vignette <- "Hermes_2025_aflibercept_ranibizumab"
  units <- list(
    time = "day",
    dosing = "mg (intravitreal injection into the vitreous compartment)",
    concentration = "vitreous drug amount in mg (the model has no vitreous volume; EC50 is an amount in mg)",
    response = "central subfield thickness, um (output cst)"
  )
  dosing <- "vitreous"

  compartmentData <- list(
    vitreous = list(
      analyte = "aflibercept or ranibizumab (the drug of the eye)",
      units = "mg",
      specimen = "vitreous",
      verified = TRUE
    ),
    cst = list(
      analyte = "central subfield thickness (OCT)",
      units = "um",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    TRT_AFLIBERCEPT = list(
      description = "Eye-level indicator: 1 = the eye is treated with intravitreal aflibercept, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = "Selects the fixed aflibercept vitreous half-life (9 days) and the aflibercept EC50. At most one of TRT_AFLIBERCEPT / TRT_RANIBIZUMAB may be 1. Both 0 = untreated eye: the vitreous starts empty and no drug effect acts (see the model() comments).",
      source_name = "administered drug (Hermes 2025 Eqs. 4, 14 and 15)"
    ),
    TRT_RANIBIZUMAB = list(
      description = "Eye-level indicator: 1 = the eye is treated with intravitreal ranibizumab, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = "Selects the fixed ranibizumab vitreous half-life (6.5 days) and the ranibizumab EC50. At most one of TRT_AFLIBERCEPT / TRT_RANIBIZUMAB may be 1.",
      source_name = "administered drug (Hermes 2025 Eqs. 4, 14 and 15)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_eyes = 20L,
    n_eyes_treated = 17L,
    n_observations = 1628L,
    age_range = "57-81 years (mean 73.4, SD 6.5) in the 15 participants of the source study",
    weight_range = "not reported",
    sex_female_pct = 53,
    race_ethnicity = "not reported",
    disease_state = "Neovascular age-related macular degeneration (nAMD; 83% of the 29 scanned eyes) or intermediate AMD (17%); nAMD eyes had a mean of 33 (SD 28.7) prior anti-VEGF injections at enrolment. Best-corrected visual acuity 20/20-20/200 (mean and median 20/40).",
    dose_range = "Intravitreal aflibercept or ranibizumab given as part of routine care during the observational study; doses are not printed in Hermes 2025. The clinical-trial simulations use aflibercept 2 mg.",
    regions = "not reported in Hermes 2025 (data from the Liu 2022 home-OCT study, Ophthalmol Retina 2022;6(7):575-585)",
    notes = "Model calibrated on near-daily home OCT scans (Notal Vision device; 5.7 +/- 0.9 scans per week). Of 29 scanned eyes, 5 early or mild-disease eyes, the single bevacizumab- and single brolucizumab-treated participants, and 1 eye converting from intermediate to neovascular AMD were excluded, leaving 20 eyes (17 under active treatment, 3 untreated) and 1628 CST measurements. Fitted in NONMEM 7.4.3 (FOCEI)."
  )

  paper_specific_compartments <- c("cst")

  paper_specific_parameters <- c("lrspan_cst", "la0_vitreous")

  ini({
    # Hermes 2025 Table 'Best-Fit Parameters and Standard Errors'. Every
    # parameter except sigma was estimated on the natural-log scale (Methods:
    # 'All model parameters were estimated on natural log-scale'), so the
    # tabulated log values are used directly.
    lrspan_cst <- 3.6; label("Treatable CST span CSTDEL = CSTMAX - CSTMIN (um)") # Table 'CST DEL' 3.6 +/- 0.3 ln(um); exp = 36.6 um
    lkin <- 4.0; label("Zero-order CST production rate KIN (um/day)") # Table 'K IN' 4.0 +/- 0.5 ln(um/day); exp = 54.6 um/day
    lec50_aflibercept <- -1.7; label("Aflibercept vitreous amount producing half-maximal effect EC50 (mg)") # Table 'EC 50,aflibercept' -1.7 +/- 0.7 ln(mg); exp = 0.18 mg
    lec50_ranibizumab <- -3.8; label("Ranibizumab vitreous amount producing half-maximal effect EC50 (mg)") # Table 'EC 50,ranibizumab' -3.8 +/- 0.8 ln(mg); exp = 0.022 mg
    lrmin_cst <- 5.42; label("Minimum attainable CST under maximal drug effect CSTMIN (um)") # Table 'CST MIN' 5.42 +/- 0.04 ln(um); exp = 225 um
    lrbase <- 5.54; label("CST at time zero CST0 (um)") # Table 'CST 0' 5.54 +/- 0.05 ln(um); exp = 255 um
    la0_vitreous <- -1.2; label("Vitreous drug amount at time zero PK0 (mg)") # Table 'PK 0' -1.2 +/- 0.4 ln(mg); exp = 0.30 mg
    lhill <- 0.78; label("Hill coefficient H of the sigmoid Emax (unitless)") # Table 'H' 0.78 +/- 0.17 ln(unit); exp = 2.2

    # Fixed drug-specific vitreous half-lives (Methods, Eq. 4; taken by the
    # authors from Caruso 2020, Mol Pharm 17(2):695-709)
    lthalf_aflibercept <- fixed(log(9)); label("Vitreous half-life of aflibercept (day)") # Methods Eq. 4: 'T1/2 = 9 days for aflibercept'
    lthalf_ranibizumab <- fixed(log(6.5)); label("Vitreous half-life of ranibizumab (day)") # Methods Eq. 4: 'T1/2 = 6.5 days for ranibizumab'

    # IIV variances on the log scale. Omega numbering is the paper's; the
    # parameter each belongs to is read from the profile-likelihood panel
    # labels in Figure 2B (OMEGA_CSTDEL, OMEGA_EC50, OMEGA_CSTMIN, OMEGA_CST0,
    # OMEGA_PK0), whose minima match the tabulated values. KIN and H carry no
    # IIV (Results: 'the random effects on both H and KIN were removed').
    etalrspan_cst ~ 1.02 # Table 'Omega1' 1.02 +/- 0.36 (OMEGA_CSTDEL, Figure 2B)
    etalec50 ~ 2.8 # Table 'Omega3' 2.8 +/- 1.4 (OMEGA_EC50, Figure 2B); one eta shared by both drug EC50s (Eqs. 14-15)
    etalrmin_cst ~ 0.033 # Table 'Omega4' 0.033 +/- 0.015 (OMEGA_CSTMIN, Figure 2B)
    etalrbase ~ 0.038 # Table 'Omega5' 0.038 +/- 0.017 (OMEGA_CST0, Figure 2B)
    etala0_vitreous ~ 4.5 # Table 'Omega6' 4.5 +/- 2.5 (OMEGA_PK0, Figure 2B)

    addSd <- 5.5; label("Additive residual SD of CST (um)") # Table 'sigma' 5.5 +/- 0.6 um (Eq. 17; estimated on the linear scale)
  })
  model({
    # Drug selection; trt = 0 for an untreated eye
    trt <- TRT_AFLIBERCEPT + TRT_RANIBIZUMAB
    # Eq. 4: KEL = ln(2) / T1/2 of the administered drug
    kel <- log(2) * (TRT_AFLIBERCEPT / exp(lthalf_aflibercept) +
      TRT_RANIBIZUMAB / exp(lthalf_ranibizumab))
    # Eqs. 14-15: drug-specific typical EC50 with a shared eta. An untreated
    # eye takes the aflibercept value only to keep the Emax term defined; its
    # vitreous amount is zero, so the drug effect is ~0 (1e-8^H / EC50^H).
    ec50 <- exp(
      TRT_AFLIBERCEPT * lec50_aflibercept +
        TRT_RANIBIZUMAB * lec50_ranibizumab +
        (1 - trt) * lec50_aflibercept +
        etalec50
    )

    # Eqs. 9-12 and 16
    rspan_cst <- exp(lrspan_cst + etalrspan_cst)
    kin <- exp(lkin)
    rmin_cst <- exp(lrmin_cst + etalrmin_cst)
    hill <- exp(lhill)
    rbase <- exp(lrbase + etalrbase)
    # Eq. 5. The initial amount represents drug left from prior injections in
    # a chronically treated eye; an untreated eye (trt = 0) starts with none.
    a0_vitreous <- exp(la0_vitreous + etala0_vitreous) * trt

    # Eqs. 7-8: derived kout and Emax; CSTMAX = CSTMIN + CSTDEL (Eq. 13)
    kout <- kin / (rmin_cst + rspan_cst)
    emax <- rspan_cst / rmin_cst

    # Eq. 3: vitreous drug amount (mg); intravitreal doses enter here
    vitreous(0) <- a0_vitreous
    d/dt(vitreous) <- -kel * vitreous

    # Eq. 6: indirect response with drug-stimulated kout; epsilon = 1e-8 mg
    # is the authors' numerical-stability offset
    pkeps <- vitreous + 1e-8
    cst(0) <- rbase
    d/dt(cst) <- kin - kout * (1 + emax * pkeps^hill / (ec50^hill + pkeps^hill)) * cst

    # Eq. 17: additive residual error
    cst ~ add(addSd)
  })
}
