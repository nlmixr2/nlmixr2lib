FDA_2017_cinacalcet <- function() {
  description <- "Two-compartment population PK model with lagged first-order absorption for oral cinacalcet, linked to a semi-mechanistic calcium-sensing-receptor (CaSR) allosteric PK/PD model of intact parathyroid hormone (pseudo-steady-state) and corrected serum calcium (turnover with PTH feedback), in adults and paediatrics with secondary hyperparathyroidism on dialysis and healthy adults. Final Model with the Combined Dataset of the sponsor's population PK/PD analysis (Amgen Report 122055), as reported in the FDA pediatric clinical pharmacology review of NDA 021688. No covariate was retained on any PK or PD parameter"
  reference <- paste(
    "US Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Pediatric Clinical Pharmacology Review (BPCA), NDA 021688",
    "(cinacalcet hydrochloride, Sensipar; applicant Amgen), submission",
    "SUPPL-23 in Drugs@FDA, which the review itself names NDA 21688",
    "supplement 109, Sequence No. 0109; decision date 2017-05-23;",
    "Reference ID 4091627.",
    "Population PK/PD analysis (sponsor Report 122055) in section 1.1.5,",
    "Figure 13 and Table 14 (PK) and Figure 14 and Table 15 (PK/PD),",
    "reviewer pages 46-48.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/162_209962%20cinacalcet%20clinpharm%20bpca.pdf.",
    "The equations and the two fixed physiological constants of the CaSR",
    "submodel are not printed in the review; they are taken from the sponsor's",
    "later publication of the same model:",
    "Chen P, Narayanan A, Wu B, Sohn W, Melhem M. Bridging adults and",
    "paediatrics with secondary hyperparathyroidism receiving haemodialysis:",
    "a pharmacokinetic-pharmacodynamic analysis of cinacalcet.",
    "Br J Clin Pharmacol. 2019;85(6):1312-1325. doi:10.1111/bcp.13900"
  )
  vignette <- "FDA_2017_cinacalcet"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL",
    pth = "pmol/L (intact PTH; 1 pmol/L = 9.43 pg/mL)",
    ca = "mmol/L (corrected serum calcium; 1 mmol/L = 4.0 mg/dL)"
  )

  covariateData <- list(
    DIS_HEALTHY = list(
      description = "Healthy-participant indicator (1 = healthy adult volunteer, study 970241; 0 = patient with CKD and secondary hyperparathyroidism on dialysis)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Selects the healthy-volunteer (HV) or patient set of PD parameters (PTH0, Ca0, Ratio, Kout,ca, power on PTH, power on RO) and the matching iPTH / cCa residual errors from Table 15. PK parameters are shared. The review states that no statistically significant covariate was identified on either PK or PD, so this indicator is a stratum selector in the fitted model rather than a covariate effect.",
      source_name = "Patient / HV (Table 15 subscripts)"
    ),
    STUDY_PHASE3 = list(
      description = "Phase 3 study indicator (1 = phase 3 study 20000172; 0 = the other seven studies)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Selects the PK residual-error magnitude only (Table 14: 'sigma_Ph3' vs 'sigma_other studies'). Set to 0 for simulation outside the phase 3 sampling design.",
      source_name = "Ph3 / other studies (Table 14)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "cinacalcet", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cinacalcet", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "cinacalcet", units = "mg", specimen = "plasma", verified = TRUE),
    ca = list(analyte = "corrected calcium", units = "mmol/L", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 648L,
    n_studies = 8L,
    age_range = "28 days to 18 years (paediatric studies); adults (range not reported)",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported",
    disease_state = "Secondary hyperparathyroidism (SHPT) with chronic kidney disease / end-stage renal disease on dialysis (adults and paediatrics); 79 healthy adult volunteers (study 970241)",
    dose_range = "Oral cinacalcet 1-300 mg: single doses, once-daily multiple doses and titrated once-daily regimens",
    regions = "Multinational (Amgen clinical studies)",
    notes = "Review Table 13: paediatric studies 20070208 (n = 43, 6-18 y), 20110100 (n = 17, 28 days-6 y, interim analysis of an ongoing study), 20030227 (n = 12, 6-17 y), 20090005 (n = 12, 28 days-6 y); adult SHPT studies 20000172 (phase 3, n = 403), 20000187 (n = 22), 980126 (n = 60); healthy-volunteer study 970241 (n = 79). The subject counts of Table 13 sum to 648; the review text reports that the analysis dataset held 3363 cinacalcet concentrations from 248 subjects and 8169 iPTH and 7074 cCa measurements from 444 subjects. Doses of 1-200 mg were given orally in the pooled studies (Table 13 lists dose levels up to 300 mg in study 20000187)."
  )

  paper_specific_parameters <- c(
    "f_calcium_ionized",
    "lratio_cooperativity_ki_patient",
    "lpow_pth_patient",
    "pow_ro_patient",
    "lratio_cooperativity_ki_hv",
    "lpow_pth_hv",
    "pow_ro_hv"
  )

  ini({
    # Pharmacokinetics -- review Table 14, 'Final Model with Combined Dataset'.
    # No covariate is applied: 'There were no statistically significant
    # covariates were identified as predictors of PK variability using the
    # final model' (reviewer page 14).
    lka <- log(0.88); label("First-order absorption rate constant Ka (1/h)") # Table 14 'Ka (1/hr)' = 0.88
    lcl <- log(258.89); label("Apparent clearance CL/F (L/h)") # Table 14 'CL/F (L/hr)' = 258.89
    lvc <- log(3309.71); label("Apparent central volume V2/F (L)") # Table 14 'V2/F (L)' = 3309.71
    lvp <- log(16689.30); label("Apparent peripheral volume V3/F (L)") # Table 14 'V3/F (L)' = 16689.30
    lq <- log(277.476); label("Apparent intercompartmental clearance Q/F (L/h)") # Table 14 'Q/F (L/hr)' = 277.476
    ltlag <- log(0.373); label("Absorption lag time Tlag (h)") # Table 14 'Tlag (hr)' = 0.373

    # Semi-mechanistic CaSR model constants. The review prints the schematic
    # (Figure 14) and the parameter definitions but not the equations or these
    # two fixed constants; both are from Chen 2019 Table 2, Equation 1, which
    # reports the same model.
    kd_ca <- fixed(1.2); label("Equilibrium dissociation constant of ionized Ca at the CaS receptor KD (mmol/L)") # Chen 2019 Table 2 Eq. 1 'KD ... was assumed to be 1.2 mM'
    f_calcium_ionized <- fixed(0.45); label("Fraction of corrected Ca that is ionized (unitless)") # Chen 2019 Table 2 Eq. 1 'Ionized Ca was calculated empirically as 0.45 of cCa'

    # PD parameters, patient stratum -- review Table 15, 'Final PKPD Model with Combined Dataset'
    lrbase_pth_patient <- log(54.43); label("Baseline iPTH, patients PTH0 (pmol/L)") # Table 15 'PTH0_Patient (pM)' = 54.43
    lrbase_ca_patient <- log(2.45); label("Baseline corrected Ca, patients Ca0 (mmol/L)") # Table 15 'Ca0_Patient (mM)' = 2.45
    lratio_cooperativity_ki_patient <- log(0.075); label("Allosteric ratio alpha/Ki, patients; multiplies Cc in ng/mL (mL/ng)") # Table 15 'Ratio_Patient (1/mM)' = 0.075; see vignette for the concentration unit
    lkout_ca_patient <- log(0.03); label("First-order Ca elimination rate Kout,ca, patients (1/h)") # Table 15 'Kout,ca_Patient (1/hr)' = 0.03
    lpow_pth_patient <- log(0.07); label("Power on PTH change for Ca production (gamma), patients (unitless)") # Table 15 'Power on PTH_Patient' = 0.07
    pow_ro_patient <- -3.18; label("Power on receptor-occupancy change for PTH (lambda), patients (unitless)") # Table 15 'Power on RO_Patient' = -3.18

    # PD parameters, healthy-volunteer stratum -- review Table 15
    lrbase_pth_hv <- log(2.38); label("Baseline iPTH, healthy volunteers PTH0 (pmol/L)") # Table 15 'PTH0_HV (pM)' = 2.38
    lrbase_ca_hv <- log(2.30); label("Baseline corrected Ca, healthy volunteers Ca0 (mmol/L)") # Table 15 'Ca0_HV (mM)' = 2.30
    lratio_cooperativity_ki_hv <- log(0.02); label("Allosteric ratio alpha/Ki, healthy volunteers (mL/ng)") # Table 15 'Ratio_HV (1/mM)' = 0.02
    lkout_ca_hv <- log(0.01); label("First-order Ca elimination rate Kout,ca, healthy volunteers (1/h)") # Table 15 'Kout,ca_HV (1/hr)' = 0.01
    lpow_pth_hv <- log(1.56); label("Power on PTH change for Ca production (gamma), healthy volunteers (unitless)") # Table 15 'Power on PTH_HV' = 1.56
    pow_ro_hv <- -9.44; label("Power on receptor-occupancy change for PTH (lambda), healthy volunteers (unitless)") # Table 15 'Power on RO_HV' = -9.44

    # IIV -- variances omega^2 = log(1 + CV^2) from the %CV of Tables 14 and 15
    # (both footnotes: intersubject variability 'expressed in CV%')
    etalka ~ 0.832735 # Table 14 'omega_Ka' = 114% CV
    etalcl + etalvc ~ c(0.436705, 0.407553, 0.514260) # Table 14 'omega_CL/F' = 74% CV, 'omega_V2/F' = 82% CV, 'corr_CL/F and V2/F' = 0.86
    etalvp ~ 0.494696 # Table 14 'omega_V3/F' = 80% CV
    etalq ~ 0.334255 # Table 14 'omega_Q/F' = 63% CV
    etaltlag ~ 0.103369 # Table 14 'omega_Tlag' = 33% CV
    etalrbase_pth ~ 0.343306 # Table 15 'omega_PTH0' = 64.00% CV
    etalrbase_ca ~ 0.00428107 # Table 15 'omega_Ca0' = 6.55% CV
    etalratio ~ 0.473301 # Table 15 'omega_Ratio' = 77.80% CV
    etalpow_pth ~ 0.852442 # Table 15 'omega_Power on PTH' = 115.99% CV
    etapow_ro ~ 0.429067 # Table 15 'omega_Power on RO' = 73.2% CV (exponential IIV on a negative typical value)

    # Residual error -- additive on the log scale (lnorm); SD = sqrt(log(1 + CV^2))
    # from the printed percentages. The review footnotes call these 'residual error
    # expressed as additive on the natural logarithm-transformed' values and print
    # them in a '(%)' column; they are read here as %CV, as the IIV rows are.
    # Chen 2019 Tables 3 and 4 report, for a later fit of the same model, values
    # close to the squares of these six (50, 72, 43, 7, 23 and 3.73% CV); see the
    # vignette for why the two sources cannot both be on the scale their footnotes
    # state.
    expSd_nonph3 <- 0.631487; label("Log-scale residual SD for cinacalcet, non-phase-3 studies (unitless)") # Table 14 'sigma_other studies (additive on logDV) (%)' = 70
    expSd_ph3 <- 0.730696; label("Log-scale residual SD for cinacalcet, phase 3 study 20000172 (unitless)") # Table 14 'sigma_Ph3 (additive on logDV) (%)' = 84
    expSd_pth_patient <- 0.593646; label("Log-scale residual SD for iPTH, patients (unitless)") # Table 15 'sigma_iPTH_Patient (additive on logDV) (%)' = 65
    expSd_ca_patient <- 0.255760; label("Log-scale residual SD for corrected Ca, patients (unitless)") # Table 15 'sigma_cCa_Patient (additive on logDV) (%)' = 26
    expSd_pth_hv <- 0.455345; label("Log-scale residual SD for iPTH, healthy volunteers (unitless)") # Table 15 'sigma_iPTH_HV (additive on logDV) (%)' = 48
    expSd_ca_hv <- 0.188318; label("Log-scale residual SD for corrected Ca, healthy volunteers (unitless)") # Table 15 'sigma_cCa_HV (additive on logDV) (%)' = 19
  })

  model({
    # Pharmacokinetics (review Figure 13): two compartments, lagged first-order
    # absorption, first-order elimination, no covariate.
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq + etalq)
    tlag <- exp(ltlag + etaltlag)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # PD parameters: patient or healthy-volunteer stratum (review Table 15)
    hv <- DIS_HEALTHY
    rbase_pth <- exp(
      lrbase_pth_patient * (1 - hv) + lrbase_pth_hv * hv + etalrbase_pth
    )
    rbase_ca <- exp(
      lrbase_ca_patient * (1 - hv) + lrbase_ca_hv * hv + etalrbase_ca
    )
    ratio <- exp(lratio_cooperativity_ki_patient * (1 - hv) + lratio_cooperativity_ki_hv * hv + etalratio)
    kout_ca <- exp(lkout_ca_patient * (1 - hv) + lkout_ca_hv * hv)
    pow_pth <- exp(
      lpow_pth_patient * (1 - hv) + lpow_pth_hv * hv + etalpow_pth
    )
    pow_ro <- (pow_ro_patient * (1 - hv) + pow_ro_hv * hv) *
      exp(etapow_ro)

    # Chen 2019 Table 2 Eq. 6: Kin,ca = Ca0 * Kout,ca
    kin_ca <- rbase_ca * kout_ca

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    # Plasma cinacalcet: mg / L * 1000 = ng/mL
    Cc <- 1000 * central / vc

    # Chen 2019 Table 2 Eq. 1: baseline CaSR occupancy by ionized Ca without drug
    ca_rel0 <- f_calcium_ionized * rbase_ca / kd_ca
    rho0 <- ca_rel0 / (ca_rel0 + 1)
    # Chen 2019 Table 2 Eq. 5: occupancy with cinacalcet, Ratio = alpha / Ki
    ca_rel <- f_calcium_ionized * ca / kd_ca * (1 + ratio * Cc)
    rho <- ca_rel / (ca_rel + 1)
    # Chen 2019 Table 2 Eq. 2: pseudo-steady-state iPTH (the review's Figure 14
    # shows the same inhibition of iPTH by receptor occupancy)
    pth <- rbase_pth * (rho / rho0)^pow_ro

    # Chen 2019 Table 2 Eq. 3: corrected-Ca turnover, production driven by the
    # change in iPTH (review Figure 14: Kin_cCa stimulated by iPTH, Kout_cCa)
    ca(0) <- rbase_ca
    d/dt(ca) <- kin_ca * (pth / rbase_pth)^pow_pth - kout_ca * ca

    expSd <- expSd_nonph3 * (1 - STUDY_PHASE3) + expSd_ph3 * STUDY_PHASE3
    expSd_pth <- expSd_pth_patient * (1 - hv) + expSd_pth_hv * hv
    expSd_ca <- expSd_ca_patient * (1 - hv) + expSd_ca_hv * hv

    Cc ~ lnorm(expSd)
    pth ~ lnorm(expSd_pth)
    ca ~ lnorm(expSd_ca)
  })
}
