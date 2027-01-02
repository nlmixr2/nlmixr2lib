Pasquiers_2025_rituximab <- function() {
  description <- "Integrated population PK/PD model of rituximab in adults with ANCA-associated vasculitis: a two-compartment linear IV PK model driving two PD endpoints, serum gammaglobulins by an indirect-response synthesis-inhibition model and serum MPO-/PR3-ANCA by a two-compartment (Bensalem 2020 / RAVE) production-and-circulation model with negative feedback"
  reference <- "Pasquiers B, Blanchet B, Puechal X, Decleves X, Cohen P, Goulvestre C, Casadevall M, Benhabiles I, Vidal M, Ternant D, Terrier B, Puszkiel A. Comparison of rituximab induction and maintenance regimens in anti-neutrophil cytoplasmic antibodies (ANCA)-associated vasculitis: PK/PD modelling of ANCA and gammaglobulin levels in real-world patients. EBioMedicine. 2025;121:105989. doi:10.1016/j.ebiom.2025.105989"
  vignette <- "Pasquiers_2025_rituximab"

  # PK (CL, Q in L/day; V1, V2 in L) gives plasma rituximab in mg/L. The PD
  # IC50 values are reported in mg/L, so rituximab Cc drives both PD effects on
  # the same mg/L scale. Gammaglobulins are g/L (serum protein electrophoresis
  # total gamma-globulin), ANCA titres are U/mL (ELISA).
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "rituximab",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "rituximab",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    # Indirect-response serum gammaglobulin pool (SPEP total gamma-globulin
    # fraction, IgG+IgA+IgM), carried as a concentration in g/L. Distinct from
    # the IgG-specific canonical `igg`.
    gammaglobulin = list(
      analyte = "serum gammaglobulins (total gamma-globulin fraction)",
      units = "g/L",
      specimen = "serum",
      verified = TRUE
    ),
    # Deep (latent) ANCA production pool of the Bensalem two-compartment model;
    # not a measured matrix.
    anca_production = list(
      analyte = "antineutrophil cytoplasmic antibodies (production pool)",
      units = "U/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    # Circulating (observed) serum ANCA titre, the measured PD endpoint.
    anca_blood = list(
      analyte = "antineutrophil cytoplasmic antibodies (MPO- or PR3-ANCA)",
      units = "U/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    AGE = list(
      description = "Age at time of first rituximab administration",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL, (AGE/52)^-0.33; 52 years is the population weighted mean (Supplement S5). Median 59 [IQR 40-72] (Table 1).",
      source_name = "age"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 (male)",
      notes = "Exponential effect on CL, exp(-0.23 * SEXF); the source codes SEX = 1 for female (Figure S7, Supplement S5), matching the canonical SEXF orientation with no transformation. 66/121 (55%) female (Table 1).",
      source_name = "SEX"
    ),
    WT = list(
      description = "Body weight at time of first rituximab administration",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on V1 (central volume), (WT/68)^0.71; 68 kg is the population weighted mean (Supplement S5). Median 69 [IQR 58-75] (Table 1).",
      source_name = "BW"
    ),
    CRP = list(
      description = "C-reactive protein at time of first rituximab administration (baseline, standard assay)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline, standard assay. Power effect on baseline ANCA, (CRP/11)^0.21; 11 mg/L is the population weighted mean (Supplement S5). Median 1.8 [IQR 0.5-4.8] (Table 1).",
      source_name = "CRP"
    ),
    PR3_ANCA_POS = list(
      description = "PR3-ANCA serotype indicator (1 = PR3-ANCA, 0 = MPO-ANCA reference)",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 (MPO-ANCA)",
      notes = "Within this ANCA-associated-vasculitis cohort, 0 means MPO-ANCA rather than ANCA-negative. Only the ANCA IC50 differed by serotype: exp(-0.96 * PR3_ANCA_POS) on IC50,ANCA, giving 264 mg/L for MPO-ANCA and 264*exp(-0.96) = 101 mg/L for PR3-ANCA (Results; Table 2; Supplement S5, 'EC50i = EC50pop * e^(-0.96 if ANCA=PR3)'). MPO/PR3-ANCA were modelled jointly; separate structural fits were unstable.",
      source_name = "ANCA (PR3 vs MPO)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 121L,
    n_studies = 1L,
    age_range = "median 59 years [IQR 40-72]",
    weight_range = "median 69 kg [IQR 58-75]",
    sex_female_pct = 55,
    race_ethnicity = "Not collected (in accordance with French regulations).",
    disease_state = "Adults with ANCA-associated vasculitis (AAV): GPA 78%, microscopic polyangiitis 16%, EGPA 1%, cryoglobulinaemic vasculitis 5% (PK model only). ANCA status among 115 AAV patients: PR3 58%, MPO 31%, negative 11% (Table 1).",
    dose_range = "Induction: 375 mg/m2 IV weekly x4, or 1000 mg IV on days 0 and 14. Maintenance: 500 mg IV every 6 months, 4-6 months after induction.",
    regions = "Single centre: Cochin University Hospital, Paris, France; retrospective real-world cohort, January 2019 to January 2023.",
    notes = paste(
      "296 plasma rituximab concentrations (99 induction, 197 maintenance; 19% BLOQ), 559 gammaglobulin",
      "levels (249 induction, 310 maintenance) and 439 ANCA levels (215 induction, 224 maintenance; 122",
      "MPO-ANCA, 317 PR3-ANCA). Three patients were excluded from ANCA modelling as IWRES outliers.",
      "Analysed by nonlinear mixed effects (SAEM) in Monolix 2023R1; ANCA was fitted sequentially on the",
      "individual rituximab + gammaglobulin profiles. Parameters are from Table 2 (mean estimates) and the",
      "final covariate-model equations of Supplement S5."
    )
  )

  paper_specific_compartments <- c("anca_production", "anca_blood")

  ini({
    # --- Rituximab PK: two-compartment, linear elimination from central ---
    # Reference covariate values (52 years, 68 kg) are the population weighted
    # means from the covariate equations of Supplement S5.
    lcl <- log(0.15)
    label("Rituximab elimination clearance (L/day)")                                   # Table 2: CL = 0.15 L/day (RSE 3.4%)
    cov_age_cl <- -0.33
    label("Power exponent of (AGE/52) on CL (unitless)")                               # Table 2: 'Effect of age on CL' = -0.33 (RSE 23.7%); Supplement S5 CLi = CLpop*(agei/52)^-0.33
    cov_sexf_cl <- -0.23
    label("Effect of female sex on CL, exp(cov_sexf_cl * SEXF) (unitless)")              # Table 2: 'Effect of sex on CL' = -0.23 (RSE 25.7%); Supplement S5 e^(-0.23 if SEX=1)
    lvc <- log(2.61)
    label("Central volume of distribution V1 (L)")                                     # Table 2: V1 = 2.61 L (RSE 2.4%)
    cov_wt_vc <- 0.71
    label("Power exponent of (WT/68) on V1 (unitless)")                                # Table 2: 'Effect of BW on V1' = 0.71 (RSE 15.2%); Supplement S5 V1i = V1pop*(BWi/68)^0.71
    lvp <- log(3.01)
    label("Peripheral volume of distribution V2 (L)")                                  # Table 2: V2 = 3.01 L (RSE 3.1%)
    lq <- log(0.52)
    label("Intercompartmental clearance Q (L/day)")                                    # Table 2: Q = 0.52 L/day (RSE 1.9%)

    # --- Gammaglobulin indirect-response model (zero-order synthesis inhibited) ---
    lrbase_gammaglobulin <- log(9.35)
    label("Baseline serum gammaglobulin concentration BASEGG (g/L)")                   # Table 2: BASEGG = 9.35 g/L (RSE 3.0%)
    lkout_gammaglobulin <- log(0.0034)
    label("First-order gammaglobulin degradation rate constant koutGG (1/day)")        # Table 2: koutGG = 0.0034 1/day (RSE 7.0%)
    lic50_gammaglobulin <- log(41.8)
    label("Rituximab IC50 for gammaglobulin synthesis inhibition (mg/L)")              # Table 2: IC50GG = 41.8 mg/L (RSE 7.5%); Supplement S2 Imax fixed to 1

    # --- ANCA two-compartment (Bensalem) production-and-circulation model ---
    lrbase_anca <- log(75.6)
    label("Baseline ANCA titre BASEANCA (U/mL)")                                       # Table 2: BASEANCA = 75.6 U/mL (RSE 12.0%)
    cov_crp_rbase_anca <- 0.21
    label("Power exponent of (CRP/11) on baseline ANCA (unitless)")                    # Table 2: 'Effect of CRP on BASEANCA' = 0.21 (RSE 28.3%); Supplement S5 BASEANCAi = BASEANCApop*(CRPi/11)^0.21
    lmtt_anca <- log(31.9)
    label("Mean transit time of ANCA MTTANCA (day)")                                   # Table 2: MTTANCA = 31.9 days (RSE 13.7%); ktr = kprod = krem = 1/MTT (Supplement S2)
    lpow_feedback_anca <- log(0.03)
    label("Power of the negative feedback of circulating ANCA on production (unitless)") # Table 2: GammaANCA = 0.03 (RSE 25.2%)
    lic50_anca <- log(264)
    label("Rituximab IC50 for ANCA production inhibition, MPO-ANCA reference (mg/L)")  # Table 2: IC50ANCA = 264 mg/L (RSE 29.4%), MPO-ANCA reference; Supplement S2 Imax fixed to 1
    cov_pr3_anca_pos_ic50_anca <- -0.96
    label("Effect of PR3-ANCA serotype on IC50,ANCA, exp(e * PR3_ANCA_POS) (unitless)") # Table 2: 'Effect of PR3-ANCA on IC50,ANCA' = -0.96 (RSE 25.1%); gives 264*exp(-0.96) = 101 mg/L for PR3-ANCA

    # --- Interindividual variability (Monolix omega = SD of eta; variance = omega^2) ---
    # IIV on V2 and Q could not be reliably estimated and was fixed to 0, so no
    # eta is carried on vp or q (Results; Table 2).
    etalcl ~ 0.1444                                                                    # Table 2: omega_CL = 0.38 (RSE 10.6%); variance = 0.38^2 = 0.1444
    etalvc ~ 0.0225                                                                    # Table 2: omega_V1 = 0.15 (RSE 15.5%); variance = 0.15^2 = 0.0225
    etalrbase_gammaglobulin ~ 0.0841                                                   # Table 2: omega_BASE,GG = 0.29 (RSE 7.4%); variance = 0.29^2 = 0.0841
    etalrbase_anca ~ 1.1236                                                            # Table 2: omega_BASE,ANCA = 1.06 (RSE 8.7%); variance = 1.06^2 = 1.1236
    etalmtt_anca ~ 0.4356                                                              # Table 2: omega_MTT,ANCA = 0.66 (RSE 11.7%); variance = 0.66^2 = 0.4356
    etalic50_anca ~ 0.64                                                               # Table 2: omega_IC50,ANCA = 0.80 (RSE 13.3%); variance = 0.80^2 = 0.64

    # --- Residual error (proportional, per output) ---
    propSd <- 0.21
    label("Proportional residual error for rituximab (fraction)")                      # Table 2: rituximab sigma_prop = 0.21 (RSE 3.4%)
    propSd_gammaglobulin <- 0.17
    label("Proportional residual error for gammaglobulins (fraction)")                 # Table 2: gammaglobulins sigma_prop = 0.17 (RSE 3.5%)
    propSd_anca_blood <- 0.40
    label("Proportional residual error for ANCA (fraction)")                           # Table 2: ANCA sigma_prop = 0.40 (RSE 3.7%)
  })

  model({
    # --- Individual PK parameters (reference 52 years, 68 kg) ---
    cl <- exp(lcl + etalcl) * (AGE / 52)^cov_age_cl * exp(cov_sexf_cl * SEXF)
    vc <- exp(lvc + etalvc) * (WT / 68)^cov_wt_vc
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # --- Rituximab two-compartment IV PK ---
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Plasma rituximab concentration (mg/L), the driver of both PD effects.
    Cc <- central / vc

    # --- Gammaglobulin indirect response (Imax fixed to 1, so Edrug = Cc/(IC50+Cc)) ---
    rbase_gammaglobulin <- exp(lrbase_gammaglobulin + etalrbase_gammaglobulin)
    kout_gammaglobulin <- exp(lkout_gammaglobulin)
    ic50_gammaglobulin <- exp(lic50_gammaglobulin)
    kin_gammaglobulin <- rbase_gammaglobulin * kout_gammaglobulin
    edrug_gammaglobulin <- Cc / (ic50_gammaglobulin + Cc)

    gammaglobulin(0) <- rbase_gammaglobulin
    d/dt(gammaglobulin) <-
      kin_gammaglobulin * (1 - edrug_gammaglobulin) - kout_gammaglobulin * gammaglobulin

    # --- ANCA production-and-circulation with negative feedback (Imax fixed to 1) ---
    # kprod = ktr = krem = 1/MTT (Supplement S2). The feedback uses the
    # individual baseline as ANCA_blood_0.
    base_anca <- exp(lrbase_anca + etalrbase_anca) * (CRP / 11)^cov_crp_rbase_anca
    ktr_anca <- 1 / exp(lmtt_anca + etalmtt_anca)
    pow_feedback_anca <- exp(lpow_feedback_anca)
    ic50_anca <- exp(lic50_anca + cov_pr3_anca_pos_ic50_anca * PR3_ANCA_POS + etalic50_anca)
    edrug_anca <- Cc / (ic50_anca + Cc)

    anca_production(0) <- base_anca
    anca_blood(0) <- base_anca
    d/dt(anca_production) <-
      ktr_anca * anca_production * (1 - edrug_anca) * (base_anca / anca_blood)^pow_feedback_anca -
      ktr_anca * anca_production
    d/dt(anca_blood) <- ktr_anca * anca_production - ktr_anca * anca_blood

    # --- Observations ---
    Cc ~ prop(propSd)
    gammaglobulin ~ prop(propSd_gammaglobulin)
    anca_blood ~ prop(propSd_anca_blood)
  })
}
