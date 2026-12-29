Kengo_2024_ritonavir <- function() {
  description <- paste(
    "Two-compartment population PK model for oral ritonavir given as the",
    "booster of ritonavir-boosted atazanavir (ATV/r 300/100 mg) to Ugandan",
    "adults living with HIV, with and without co-administered rifampicin",
    "(interim DERIVE trial analysis, Kengo 2024 PAGE 32 Abstr 11045).",
    "Absorption is a Savic analytical transit chain (mean transit time",
    "0.483 h, 12.3 estimated transit compartments) feeding a first-order",
    "depot (ka 1.02 1/h); disposition is two-compartment with first-order",
    "elimination. Clearance and both volumes are allometrically scaled on",
    "fat-free mass using standard 0.75 / 1 exponents referenced to 42 kg FFM",
    "(corresponding to a typical 67 kg DERIVE participant). Rifampicin raises",
    "ritonavir clearance 2.12-fold irrespective of ATV/r dosing frequency and",
    "reduces bioavailability by 68.8% on once-daily ATV/r; doubling ATV/r to",
    "twice daily partially mitigates this reduction to -33.3%. Rifampicin had",
    "no retained effect on ritonavir ka. Intracellular ritonavir in",
    "peripheral blood mononuclear cells (PBMCs) is an effect compartment",
    "holding a concentration, equilibrating with plasma at a half-life of",
    "1.50 h toward a pseudo-partition coefficient of 1.09. Random effects are",
    "between-subject variability on clearance (16.4%) and eight-occasion",
    "between-occasion variability on ka (82.3%), mean transit time (43.6%)",
    "and bioavailability (55.5%); reported percentages are omega standard",
    "deviations on the log scale. Residual error is combined proportional plus",
    "additive for plasma (25.6%, 0.001 mg/L) and PBMC (51.2%, 0.0015 mg/L).",
    "This PAGE 2024 interim DERIVE fit precedes and differs in PBMC parameter",
    "and PBMC error estimates from the published final DERIVE model in",
    "Kengo_2025_ritonavir."
  )
  reference <- paste(
    "Kengo A, Resendiz-Galvan JE, Najjemba L, Mugerwa H, de Nicolo A,",
    "D'Avolio A, Atoyebi S, Wiesner L, Svensson EM, Waitt C, Denti P.",
    "Population pharmacokinetic analysis of the drug interaction between",
    "ritonavir-boosted atazanavir and rifampicin.",
    "PAGE 32 (2024) Abstr 11045 [www.page-meeting.org/?abstract=11045].",
    sep = " "
  )
  vignette <- "Kengo_2024_atazanavir_ritonavir_rifampicin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Issue #482. The `effect` state holds an intracellular PBMC concentration in
  # mg/L rather than an amount in mg, matching the Sheiner effect-compartment
  # ODE d/dt(effect) = ke0 * (kp_pbmc * Cc - effect) shared with the group's
  # published DERIVE models (Kengo_2025_ritonavir).
  compartmentData <- list(
    depot = list(
      analyte = "ritonavir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ritonavir",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "ritonavir",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    effect = list(
      analyte = "ritonavir",
      units = "mg/L",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass, assumed computed from sex, total body weight, and height by the Janmahasatian (2005) formula",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size descriptor for clearance and inter-compartmental",
        "clearance (assumed exponent 0.75) and for both volumes (assumed",
        "exponent 1), referenced to 42 kg fat-free mass. Kengo 2024 poster",
        "Table 2 states 'All the parameters refer to a typical 67 kg person",
        "in the study' and footnote a states 'Disposition parameters were",
        "allometrically scaled by fat-free mass', without printing the numeric",
        "reference FFM, the allometric exponents, or the FFM equation.",
        "Theory-based exponents (0.75 on CL and Q, 1 on Vc and Vp) and the",
        "42 kg reference FFM are adopted to align with the same group's",
        "published DERIVE models (Kengo_2025_ritonavir, where a 67 kg typical",
        "participant corresponds to TVFFM = 42 kg); see vignette Assumptions",
        "and deviations. Users should supply a measured or",
        "Janmahasatian-derived FFM column directly."
      ),
      source_name = "FFM"
    ),
    CONMED_RIF = list(
      description = "Concomitant rifampicin co-administration indicator (1 = on rifampicin, 0 = ATV/r alone)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no rifampicin; DERIVE visit 1, ATV/r 300/100 mg once daily alone)",
      notes = paste(
        "Chronic-induction semantics: rifampicin 600 mg once daily (plus",
        "dolutegravir 50 mg twice daily) was added after visit 1 (day 7) and",
        "visit 2 sampling occurred 14 days later (day 21), so induction is at",
        "equilibrium at every rifampicin-arm observation. Unlike the companion",
        "atazanavir model, ritonavir clearance carries a single rifampicin",
        "fold-increase (2.12-fold) applying to both once- and twice-daily",
        "ATV/r arms (poster Table 2 leaves the BD ATV/r CL row blank and",
        "poster Discussion states the effect of rifampicin on ritonavir",
        "clearance was the same regardless of dosing frequency). Doubling the",
        "rifampicin dose to 1200 mg once daily before visit 4 had no",
        "significant effect on ritonavir PK."
      ),
      source_name = "RIF"
    ),
    REGI_BID = list(
      description = "ATV/r dosing-regimen indicator (1 = atazanavir/ritonavir 300/100 mg twice daily, 0 = 300/100 mg once daily)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ATV/r 300/100 mg once daily)",
      notes = paste(
        "Modifies bioavailability only, and only in the presence of",
        "rifampicin: DERIVE never sampled twice-daily ATV/r without",
        "rifampicin, so setting REGI_BID = 1 with CONMED_RIF = 0 is",
        "extrapolation beyond the studied design and selects the unmodified",
        "reference bioavailability. With rifampicin, doubling the dosing",
        "frequency partially restores ritonavir bioavailability from -68.8%",
        "(31.2% of reference) to -33.3% (66.7% of reference; poster Table 2)."
      ),
      source_name = "VISIT"
    ),
    OCC = list(
      description = "Integer dosing-occasion index used for the between-occasion random effects",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Eight occasions spanning the four DERIVE PK visits at two dosing",
        "occasions per visit, matching Kengo_2025_ritonavir. For simulation,",
        "set OCC to the occasion index of each dosing interval; a",
        "single-occasion simulation may use OCC = 1 throughout. Unlike the",
        "companion atazanavir model, ritonavir carries neither between-visit",
        "variability on clearance nor an unobserved-dose BOV scaling factor",
        "(both rows are blank in poster Table 2)."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    DOSE_RIF_MG = list(
      description = "Rifampicin daily dose",
      units = "mg",
      type = "continuous",
      notes = paste(
        "Rifampicin was escalated from 600 mg once daily (visits 2-3) to",
        "1200 mg once daily (visit 4), but the PAGE 2024 abstract Results",
        "state 'doubling the rifampicin dose didn't significantly affect RTV",
        "or ATV pharmacokinetics', so no rifampicin-dose term enters."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 26L,
    n_studies = 1L,
    age_range = "23-61 years (abstract); 26-61 years (poster Table 1); median 44",
    age_median = "44 years",
    weight_range = "50-75 kg (median 67)",
    weight_median = "67 kg",
    bmi_range = "19.9-31.6 kg/m2 (median 26.1)",
    sex_female_pct = 88,
    disease_state = paste(
      "Ugandan adults living with HIV (without tuberculosis) on",
      "ritonavir-boosted-atazanavir-based second-line antiretroviral therapy",
      "for at least 6 months. All participants were also on lamivudine (3TC);",
      "17 (65%) were on tenofovir disoproxil fumarate (TDF), 8 (31%) on",
      "zidovudine (AZT), and 1 (4%) on abacavir (ABC)."
    ),
    dose_range = paste(
      "Ritonavir 100 mg once daily as the booster of ATV/r 300/100 mg at",
      "visit 1 (days 1-7); rifampicin 600 mg once daily and dolutegravir",
      "50 mg twice daily added for 14 days before visit 2 (days 8-21); ATV/r",
      "doubled to 300/100 mg twice daily (ritonavir 100 mg twice daily) for",
      "7 days before visit 3 (days 22-28); rifampicin doubled to 1200 mg once",
      "daily for 7 days before visit 4 (days 29-35); washout on ATV/r 300/100",
      "mg once daily (days 36-42)."
    ),
    regions = "Uganda (Joint Clinical Research Centre, Kampala)",
    notes = paste(
      "DERIVE trial (NCT04121195, EDCTP / VirTUAL consortium), open-label",
      "single-arm dose-escalation study. 848 plasma samples and 104 trough",
      "intracellular PBMC samples per drug (LC-MS/MS). Intensive plasma",
      "sampling at predose and 0.5, 1, 2, 4, 6, 8, and 12 h at PK1-PK4, plus",
      "24 h at PK1 (poster Figure 1). PBMC troughs at 24 h (visit 1) and",
      "12 h (visits 2-4; poster Figure 2). Baseline characteristics are",
      "poster Table 1 and abstract Results."
    )
  )

  ini({
    # --- Structural parameters from Kengo 2024 PAGE 32 Abstr 11045 poster
    # Table 2, Ritonavir column, with 95% CIs from sampling importance
    # resampling. Quoted for a typical 67 kg participant (42 kg FFM) on
    # ATV/r 300/100 mg once daily without rifampicin (DERIVE visit 1).
    lcl <- log(9.67)
    label("Apparent oral clearance CL/F at FFM = 42 kg, ATV/r once daily without rifampicin (L/h)")  # Poster Table 2 CL 9.67 (8.51-11.6); abstract rounds to 9.7 (8.5-11)
    lvc <- log(55.4)
    label("Apparent central volume of distribution Vc/F at FFM = 42 kg (L)")                         # Poster Table 2 central volume 55.4 (46.3-69.1)
    lq <- log(1.56)
    label("Apparent inter-compartmental clearance Q/F at FFM = 42 kg (L/h)")                         # Poster Table 2 inter-compartmental clearance 1.56 (1.17-2.15)
    lvp <- log(70.1)
    label("Apparent peripheral volume of distribution Vp/F at FFM = 42 kg (L)")                      # Poster Table 2 peripheral volume 70.1 (39.7-125)
    lka <- log(1.02)
    label("First-order absorption rate constant from depot to central (1/h)")                        # Poster Table 2 ka 1.02 (0.864-1.27); row header prints '/L', a unit typo for 1/h
    lmtt <- log(0.483)
    label("Mean transit time through the absorption transit chain (h)")                              # Poster Table 2 MTT 0.483 (0.428-0.545)
    lntr <- log(12.3)
    label("Number of absorption transit compartments in the Savic chain (unitless)")                 # Poster Table 2 NN 12.3 (6.64-17.7)
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability at the reference regimen (fraction)")                       # Poster Table 2 bioavailability '1 Fixed'

    # --- PBMC effect-compartment parameters (Poster Table 2). Poster Table 2
    # gives equilibration half-life 1.50 h (1.38-1.63), so ke0 = log(2) / 1.50
    # = 0.46210 1/h; the abstract prose prints 1.7 h (flagged in vignette
    # Errata; Table 2 governs).
    lke0 <- log(log(2) / 1.50)
    label("Plasma-to-PBMC equilibration rate constant (1/h)")                                        # Poster Table 2 PBMC equilibration half-life 1.50 h (1.38-1.63); abstract text prints 1.7 h
    lkp_pbmc <- log(1.09)
    label("Plasma-to-PBMC pseudo-partition coefficient (fraction)")                                  # Poster Table 2 PBMC max pseudo-partition coefficient 1.09 (0.855-1.30); abstract prints 109%

    # --- Regimen covariate effects (Poster Table 2). Ritonavir carries one
    # clearance fold-change covering both ATV/r frequencies and two
    # bioavailability levels; Table 2 leaves BD CL and ka rows blank.
    cov_rif_cl <- 2.12
    label("Fold-change in CL on rifampicin, both once- and twice-daily ATV/r (unitless)")            # Poster Table 2 fold-increase in CL due to RIF (OD ATV/r) 2.12 (1.95-2.31); same regardless of frequency
    cov_rif_qd_fdepot <- -0.688
    label("Change in bioavailability when rifampicin is added to once-daily ATV/r (fraction)")       # Poster Table 2 change in F due to RIF (OD ATV/r) -68.8% (-75.2 to -58.5)
    cov_rif_bid_fdepot <- -0.333
    label("Change in bioavailability when rifampicin is given with twice-daily ATV/r (fraction)")    # Poster Table 2 change in F due to RIF (BD ATV/r) -33.3% (-46.6 to -10.9)

    # --- Allometric exponents (theory-based, assumed; poster Table 2 footnote
    # a states allometric scaling by FFM without printing the exponents).
    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on CL and Q, assumed (unitless)")                    # Poster Table 2 footnote a: allometrically scaled by FFM; theory-based 0.75 assumed
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on Vc and Vp, assumed (unitless)")                   # Poster Table 2 footnote a: allometrically scaled by FFM; theory-based 1 assumed

    # --- Random effects (Poster Table 2). Footnote d defines tabulated %CV as
    # sqrt(omega^2) * 100 (log-scale omega SD), so variances are (%CV / 100)^2.
    # Table 2 leaves BVV in CL and BOV scaling factor blank for ritonavir.
    etalcl ~ 0.026896
    label("Between-subject variability in clearance (log-scale variance)")                           # Poster Table 2 BSV in clearance 16.4% (12.3-21.8); 0.164^2

    # Between-occasion variability on ka, MTT, and F over eight dosing
    # occasions, each a single shared variance (occasions 2-8 fix()-pinned).
    etaiov_ka_1 ~ 0.677329
    label("Between-occasion variability in ka, occasion 1 (log-scale variance)")                     # Poster Table 2 BOV in ka 82.3% (67.3-99.1); 0.823^2
    etaiov_ka_2 ~ fix(0.677329)                                                                      # occasion 2 equal to occasion 1 per shared BOV variance
    etaiov_ka_3 ~ fix(0.677329)                                                                      # occasion 3 equal to occasion 1 per shared BOV variance
    etaiov_ka_4 ~ fix(0.677329)                                                                      # occasion 4 equal to occasion 1 per shared BOV variance
    etaiov_ka_5 ~ fix(0.677329)                                                                      # occasion 5 equal to occasion 1 per shared BOV variance
    etaiov_ka_6 ~ fix(0.677329)                                                                      # occasion 6 equal to occasion 1 per shared BOV variance
    etaiov_ka_7 ~ fix(0.677329)                                                                      # occasion 7 equal to occasion 1 per shared BOV variance
    etaiov_ka_8 ~ fix(0.677329)                                                                      # occasion 8 equal to occasion 1 per shared BOV variance
    etaiov_mtt_1 ~ 0.190096
    label("Between-occasion variability in mean transit time, occasion 1 (log-scale variance)")      # Poster Table 2 BOV in MTT 43.6% (37.7-51.6); 0.436^2
    etaiov_mtt_2 ~ fix(0.190096)                                                                     # occasion 2 equal to occasion 1 per shared BOV variance
    etaiov_mtt_3 ~ fix(0.190096)                                                                     # occasion 3 equal to occasion 1 per shared BOV variance
    etaiov_mtt_4 ~ fix(0.190096)                                                                     # occasion 4 equal to occasion 1 per shared BOV variance
    etaiov_mtt_5 ~ fix(0.190096)                                                                     # occasion 5 equal to occasion 1 per shared BOV variance
    etaiov_mtt_6 ~ fix(0.190096)                                                                     # occasion 6 equal to occasion 1 per shared BOV variance
    etaiov_mtt_7 ~ fix(0.190096)                                                                     # occasion 7 equal to occasion 1 per shared BOV variance
    etaiov_mtt_8 ~ fix(0.190096)                                                                     # occasion 8 equal to occasion 1 per shared BOV variance
    etaiov_fdepot_1 ~ 0.308025
    label("Between-occasion variability in bioavailability, occasion 1 (log-scale variance)")        # Poster Table 2 BOV in F 55.5% (48.1-63.8); 0.555^2
    etaiov_fdepot_2 ~ fix(0.308025)                                                                  # occasion 2 equal to occasion 1 per shared BOV variance
    etaiov_fdepot_3 ~ fix(0.308025)                                                                  # occasion 3 equal to occasion 1 per shared BOV variance
    etaiov_fdepot_4 ~ fix(0.308025)                                                                  # occasion 4 equal to occasion 1 per shared BOV variance
    etaiov_fdepot_5 ~ fix(0.308025)                                                                  # occasion 5 equal to occasion 1 per shared BOV variance
    etaiov_fdepot_6 ~ fix(0.308025)                                                                  # occasion 6 equal to occasion 1 per shared BOV variance
    etaiov_fdepot_7 ~ fix(0.308025)                                                                  # occasion 7 equal to occasion 1 per shared BOV variance
    etaiov_fdepot_8 ~ fix(0.308025)                                                                  # occasion 8 equal to occasion 1 per shared BOV variance

    # --- Residual error (Poster Table 2). Footnote c: lower bound of additive
    # error fixed to 20% of lower limit of quantification.
    propSd <- 0.256
    label("Proportional residual error for plasma ritonavir (fraction)")                             # Poster Table 2 proportional error (plasma) 25.6% (24.1-27.8)
    addSd <- fixed(0.001)
    label("Additive residual error for plasma ritonavir (mg/L)")                                     # Poster Table 2 additive error (plasma) '0.001 Fixed'; 20% of LLOQ
    propSd_Cpbmc <- 0.512
    label("Proportional residual error for intracellular PBMC ritonavir (fraction)")                 # Poster Table 2 proportional error PBMC 51.2% (41.1-61.1)
    addSd_Cpbmc <- fixed(0.0015)
    label("Additive residual error for intracellular PBMC ritonavir (mg/L)")                         # Poster Table 2 additive error PBMC '0.0015 Fixed'; 20% of LLOQ
  })

  model({
    # 1. Occasion indicators over eight dosing occasions.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)
    oc7 <- (OCC == 7)
    oc8 <- (OCC == 8)

    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2 + oc3 * etaiov_ka_3 +
      oc4 * etaiov_ka_4 + oc5 * etaiov_ka_5 + oc6 * etaiov_ka_6 +
      oc7 * etaiov_ka_7 + oc8 * etaiov_ka_8
    iov_mtt <- oc1 * etaiov_mtt_1 + oc2 * etaiov_mtt_2 + oc3 * etaiov_mtt_3 +
      oc4 * etaiov_mtt_4 + oc5 * etaiov_mtt_5 + oc6 * etaiov_mtt_6 +
      oc7 * etaiov_mtt_7 + oc8 * etaiov_mtt_8
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 +
      oc3 * etaiov_fdepot_3 + oc4 * etaiov_fdepot_4 +
      oc5 * etaiov_fdepot_5 + oc6 * etaiov_fdepot_6 +
      oc7 * etaiov_fdepot_7 + oc8 * etaiov_fdepot_8

    # 2. Regimen covariate factors.
    rif_qd <- CONMED_RIF * (1 - REGI_BID)
    rif_bid <- CONMED_RIF * REGI_BID

    cl_rif <- 1 + (cov_rif_cl - 1) * CONMED_RIF
    fdepot_rif <- 1 + cov_rif_qd_fdepot * rif_qd + cov_rif_bid_fdepot * rif_bid

    # 3. Individual parameters (allometrically scaled on FFM, 42 kg reference).
    cl <- exp(lcl + etalcl) * (FFM / 42)^cov_ffm_cl * cl_rif
    vc <- exp(lvc) * (FFM / 42)^cov_ffm_vc
    q <- exp(lq) * (FFM / 42)^cov_ffm_cl
    vp <- exp(lvp) * (FFM / 42)^cov_ffm_vc
    ka <- exp(lka + iov_ka)
    mtt <- exp(lmtt + iov_mtt)
    ntr <- exp(lntr)
    fdepot <- exp(lfdepot + iov_fdepot) * fdepot_rif
    ke0 <- exp(lke0)
    kp_pbmc <- exp(lkp_pbmc)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system: Savic analytical transit-compartment absorption feeding
    # a two-compartment plasma model plus a PBMC effect compartment.
    Cc <- central / vc

    d/dt(depot) <- transit(ntr, mtt, fdepot) - ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(effect) <- ke0 * (kp_pbmc * Cc - effect)

    f(depot) <- 0

    # 5. Observations and residual error.
    Cpbmc <- effect
    Cc ~ add(addSd) + prop(propSd)
    Cpbmc ~ add(addSd_Cpbmc) + prop(propSd_Cpbmc)
  })
}
