Kengo_2024_atazanavir <- function() {
  description <- paste(
    "Two-compartment population PK model for oral atazanavir given as",
    "ritonavir-boosted atazanavir (ATV/r 300/100 mg) to Ugandan adults living",
    "with HIV, with and without co-administered rifampicin (interim DERIVE",
    "trial analysis, Kengo 2024 PAGE 32 Abstr 11045). Absorption is a Savic",
    "analytical transit chain (mean transit time 0.501 h, 10 transit",
    "compartments) feeding a first-order depot (ka 6 1/h); disposition is",
    "two-compartment with first-order elimination. Clearance and both volumes",
    "are allometrically scaled on fat-free mass using standard 0.75 / 1",
    "exponents referenced to 42 kg FFM (corresponding to a typical 67 kg",
    "DERIVE participant). Relative to once-daily ATV/r alone, adding",
    "rifampicin to once-daily ATV/r raises clearance 3.12-fold and cuts",
    "bioavailability by 53.0%, whereas doubling ATV/r to twice daily with",
    "rifampicin raises clearance 2.04-fold and restores bioavailability;",
    "rifampicin reduces ka by 71.0% in both rifampicin arms. Intracellular",
    "atazanavir in peripheral blood mononuclear cells (PBMCs) is an effect",
    "compartment holding a concentration, equilibrating with plasma at a",
    "half-life of 1.13 h toward a pseudo-partition coefficient of 0.533.",
    "Random effects are between-subject variability on clearance (28.0%),",
    "between-visit variability on clearance across the four visits (19.3%),",
    "and eight-occasion between-occasion variability on ka (101%), mean",
    "transit time (60.1%) and bioavailability (45.8%), inflated 1.7-fold on",
    "unobserved dosing occasions; reported percentages are omega standard",
    "deviations on the log scale. Residual error is combined proportional plus",
    "additive for plasma (18.8%, 0.006 mg/L) and PBMC (52.0%, 0.003 mg/L).",
    "This PAGE 2024 interim DERIVE fit precedes and differs in parameter",
    "estimates from the published final DERIVE model in Kengo_2025_atazanavir."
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
  # published DERIVE control stream (Kengo_2025_atazanavir).
  compartmentData <- list(
    depot = list(
      analyte = "atazanavir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "atazanavir",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "atazanavir",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    effect = list(
      analyte = "atazanavir",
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
        "published DERIVE control stream (Kengo_2025_atazanavir, where a 67 kg",
        "typical participant corresponds to TVFFM = 42 kg); see vignette",
        "Assumptions and deviations. Users should supply a measured or",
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
        "equilibrium at every rifampicin-arm observation. Together with",
        "REGI_BID this encodes the three-level regimen categorical of poster",
        "Table 2 (ATV/r OD alone, ATV/r OD + RIF, ATV/r BD + RIF). Doubling",
        "the rifampicin dose from 600 mg to 1200 mg once daily before visit 4",
        "had no significant effect on atazanavir PK, so visits 3 and 4 share",
        "one level."
      ),
      source_name = "RIF"
    ),
    REGI_BID = list(
      description = "ATV/r dosing-regimen indicator (1 = atazanavir/ritonavir 300/100 mg twice daily, 0 = 300/100 mg once daily)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ATV/r 300/100 mg once daily)",
      notes = paste(
        "Interacts with CONMED_RIF only: DERIVE never sampled twice-daily",
        "ATV/r without rifampicin, so setting REGI_BID = 1 with CONMED_RIF = 0",
        "is extrapolation beyond the studied design and selects the unmodified",
        "reference clearance and bioavailability. With rifampicin, doubling",
        "the dosing frequency reduces the rifampicin clearance fold-increase",
        "from 3.12-fold to 2.04-fold and restores bioavailability (poster",
        "Table 2 and abstract Results)."
      ),
      source_name = "VISIT"
    ),
    OCC = list(
      description = "Integer dosing-occasion index used for the between-occasion and between-visit random effects",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Eight occasions spanning the four DERIVE PK visits at two dosing",
        "occasions per visit (unobserved pre-visit dose and observed clinic",
        "dose), matching the structure of Kengo_2025_atazanavir. The visit",
        "index for between-visit variability in clearance is derived from OCC",
        "(occasions 1-2 = visit 1, 3-4 = visit 2, 5-6 = visit 3, 7-8 = visit",
        "4). For simulation, set OCC to the occasion index of each dosing",
        "interval; a single-occasion simulation may use OCC = 1 throughout."
      ),
      source_name = "OCC"
    ),
    SELFADMIN = list(
      description = "Self-administered (not directly observed) dosing-occasion indicator (1 = dose taken unobserved, 0 = directly observed dose)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (directly observed dose)",
      notes = paste(
        "Per-dosing-occasion and time-varying. Encodes poster Table 2",
        "'Scaling factor on BOV for unobserved dose (-fold change) = 1.7'",
        "(footnote e: 'Scaling factor for BOV of data from unobserved dosing'),",
        "multiplying the between-occasion etas of ka, mean transit time, and",
        "bioavailability on unobserved dosing occasions, matching",
        "Kengo_2025_atazanavir. Set SELFADMIN = 0 to simulate a fully",
        "supervised regimen."
      ),
      source_name = "OBS"
    )
  )

  covariatesDataExcluded <- list(
    CONMED_RTV_AUC = list(
      description = "Ritonavir exposure (AUC) over the dosing interval",
      units = "mg*h/L",
      type = "continuous",
      notes = paste(
        "Evaluated and not retained: the PAGE 2024 abstract Results state",
        "'RTV exposures alone didn't account for the observed ATV clearance",
        "differences'."
      )
    ),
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
      "Atazanavir/ritonavir 300/100 mg once daily at visit 1 (days 1-7);",
      "rifampicin 600 mg once daily and dolutegravir 50 mg twice daily added",
      "for 14 days before visit 2 (days 8-21); ATV/r doubled to 300/100 mg",
      "twice daily for 7 days before visit 3 (days 22-28); rifampicin doubled",
      "to 1200 mg once daily for 7 days before visit 4 (days 29-35); washout",
      "on ATV/r 300/100 mg once daily (days 36-42)."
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
    # Table 2, Atazanavir column, with 95% CIs from sampling importance
    # resampling. Quoted for a typical 67 kg participant (42 kg FFM) on
    # ATV/r 300/100 mg once daily without rifampicin (DERIVE visit 1).
    lcl <- log(7.55)
    label("Apparent oral clearance CL/F at FFM = 42 kg, ATV/r once daily without rifampicin (L/h)")  # Poster Table 2 CL 7.55 (6.30-9.03); abstract rounds to 7.6 (6.3-9.0)
    lvc <- log(77.3)
    label("Apparent central volume of distribution Vc/F at FFM = 42 kg (L)")                         # Poster Table 2 central volume 77.3 (68.9-87.6)
    lq <- log(3.51)
    label("Apparent inter-compartmental clearance Q/F at FFM = 42 kg (L/h)")                         # Poster Table 2 inter-compartmental clearance 3.51 (2.41-4.76)
    lvp <- log(48.9)
    label("Apparent peripheral volume of distribution Vp/F at FFM = 42 kg (L)")                      # Poster Table 2 peripheral volume 48.9 (29.7-82.1)
    lka <- fixed(log(6))
    label("First-order absorption rate constant from depot to central without rifampicin (1/h)")     # Poster Table 2 ka '6 Fixed'; row header prints '/L', a unit typo for 1/h
    lmtt <- log(0.501)
    label("Mean transit time through the absorption transit chain (h)")                              # Poster Table 2 MTT 0.501 (0.435-0.575)
    lntr <- fixed(log(10))
    label("Number of absorption transit compartments in the Savic chain (unitless)")                 # Poster Table 2 NN '10 Fixed'
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability at the reference regimen (fraction)")                       # Poster Table 2 bioavailability '1 Fixed'

    # --- PBMC effect-compartment parameters (Poster Table 2). Equilibration
    # half-life 1.13 h converts to ke0 = log(2) / 1.13 = 0.61340 1/h.
    lke0 <- log(log(2) / 1.13)
    label("Plasma-to-PBMC equilibration rate constant (1/h)")                                        # Poster Table 2 PBMC equilibration half-life 1.13 h (0.556-1.90); abstract rounds to 1.1 h
    lkp_pbmc <- log(0.533)
    label("Plasma-to-PBMC pseudo-partition coefficient (fraction)")                                  # Poster Table 2 PBMC max pseudo-partition coefficient 0.533 (0.386-0.767); abstract prints 54%

    # --- Regimen and adherence covariate effects (Poster Table 2).
    cov_rif_qd_cl <- 3.12
    label("Fold-change in CL when rifampicin is added to once-daily ATV/r (unitless)")               # Poster Table 2 fold-increase in CL due to RIF (OD ATV/r) 3.12 (2.71-3.61)
    cov_rif_bid_cl <- 2.04
    label("Fold-change in CL when rifampicin is given with twice-daily ATV/r (unitless)")            # Poster Table 2 fold-increase in CL due to RIF (BD ATV/r) 2.04 (1.82-2.28)
    cov_rif_qd_fdepot <- -0.530
    label("Change in bioavailability when rifampicin is added to once-daily ATV/r (fraction)")       # Poster Table 2 change in F due to RIF (OD ATV/r) -53.0% (-62.1 to -40.2)
    cov_rif_ka <- -0.710
    label("Change in ka on rifampicin, both once- and twice-daily ATV/r (fraction)")                 # Poster Table 2 change in ka due to RIF -71.0% (-78.0 to -56.3)
    cov_selfadmin_iov <- 1.7
    label("Multiplier on the between-occasion etas of ka, MTT and F for a self-administered dose (unitless)")  # Poster Table 2 scaling factor on BOV for unobserved dose 1.7 (1.30-2.17)

    # --- Allometric exponents (theory-based, assumed; poster Table 2 footnote
    # a states allometric scaling by FFM without printing the exponents).
    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on CL and Q, assumed (unitless)")                    # Poster Table 2 footnote a: allometrically scaled by FFM; theory-based 0.75 assumed
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on Vc and Vp, assumed (unitless)")                   # Poster Table 2 footnote a: allometrically scaled by FFM; theory-based 1 assumed

    # --- Random effects (Poster Table 2). Footnote d defines tabulated %CV as
    # sqrt(omega^2) * 100 (log-scale omega SD), so variances are (%CV / 100)^2.
    etalcl ~ 0.0784
    label("Between-subject variability in clearance (log-scale variance)")                           # Poster Table 2 BSV in clearance 28.0% (19.7-36.7); 0.280^2

    # Between-visit variability on clearance across the four PK visits, shared
    # variance across visits 1-4 (visits 2-4 fix()-pinned to visit 1).
    etabvv_cl_1 ~ 0.037249
    label("Between-visit variability in clearance, visit 1 (log-scale variance)")                    # Poster Table 2 BVV in clearance 19.3% (14.4-24.5); 0.193^2
    etabvv_cl_2 ~ fix(0.037249)                                                                      # visit 2 equal to visit 1 per shared BVV variance
    etabvv_cl_3 ~ fix(0.037249)                                                                      # visit 3 equal to visit 1 per shared BVV variance
    etabvv_cl_4 ~ fix(0.037249)                                                                      # visit 4 equal to visit 1 per shared BVV variance

    # Between-occasion variability on ka, MTT, and F over eight dosing
    # occasions, each a single shared variance (occasions 2-8 fix()-pinned).
    etaiov_ka_1 ~ 1.0201
    label("Between-occasion variability in ka, occasion 1 (log-scale variance)")                     # Poster Table 2 BOV in ka 101% (80.8-125); 1.01^2
    etaiov_ka_2 ~ fix(1.0201)                                                                        # occasion 2 equal to occasion 1 per shared BOV variance
    etaiov_ka_3 ~ fix(1.0201)                                                                        # occasion 3 equal to occasion 1 per shared BOV variance
    etaiov_ka_4 ~ fix(1.0201)                                                                        # occasion 4 equal to occasion 1 per shared BOV variance
    etaiov_ka_5 ~ fix(1.0201)                                                                        # occasion 5 equal to occasion 1 per shared BOV variance
    etaiov_ka_6 ~ fix(1.0201)                                                                        # occasion 6 equal to occasion 1 per shared BOV variance
    etaiov_ka_7 ~ fix(1.0201)                                                                        # occasion 7 equal to occasion 1 per shared BOV variance
    etaiov_ka_8 ~ fix(1.0201)                                                                        # occasion 8 equal to occasion 1 per shared BOV variance
    etaiov_mtt_1 ~ 0.361201
    label("Between-occasion variability in mean transit time, occasion 1 (log-scale variance)")      # Poster Table 2 BOV in MTT 60.1% (49.3-73.6); 0.601^2
    etaiov_mtt_2 ~ fix(0.361201)                                                                     # occasion 2 equal to occasion 1 per shared BOV variance
    etaiov_mtt_3 ~ fix(0.361201)                                                                     # occasion 3 equal to occasion 1 per shared BOV variance
    etaiov_mtt_4 ~ fix(0.361201)                                                                     # occasion 4 equal to occasion 1 per shared BOV variance
    etaiov_mtt_5 ~ fix(0.361201)                                                                     # occasion 5 equal to occasion 1 per shared BOV variance
    etaiov_mtt_6 ~ fix(0.361201)                                                                     # occasion 6 equal to occasion 1 per shared BOV variance
    etaiov_mtt_7 ~ fix(0.361201)                                                                     # occasion 7 equal to occasion 1 per shared BOV variance
    etaiov_mtt_8 ~ fix(0.361201)                                                                     # occasion 8 equal to occasion 1 per shared BOV variance
    etaiov_fdepot_1 ~ 0.209764
    label("Between-occasion variability in bioavailability, occasion 1 (log-scale variance)")        # Poster Table 2 BOV in F 45.8% (40.7-53.6); 0.458^2
    etaiov_fdepot_2 ~ fix(0.209764)                                                                  # occasion 2 equal to occasion 1 per shared BOV variance
    etaiov_fdepot_3 ~ fix(0.209764)                                                                  # occasion 3 equal to occasion 1 per shared BOV variance
    etaiov_fdepot_4 ~ fix(0.209764)                                                                  # occasion 4 equal to occasion 1 per shared BOV variance
    etaiov_fdepot_5 ~ fix(0.209764)                                                                  # occasion 5 equal to occasion 1 per shared BOV variance
    etaiov_fdepot_6 ~ fix(0.209764)                                                                  # occasion 6 equal to occasion 1 per shared BOV variance
    etaiov_fdepot_7 ~ fix(0.209764)                                                                  # occasion 7 equal to occasion 1 per shared BOV variance
    etaiov_fdepot_8 ~ fix(0.209764)                                                                  # occasion 8 equal to occasion 1 per shared BOV variance

    # --- Residual error (Poster Table 2). Footnote c: lower bound of additive
    # error fixed to 20% of lower limit of quantification.
    propSd <- 0.188
    label("Proportional residual error for plasma atazanavir (fraction)")                            # Poster Table 2 proportional error (plasma) 18.8% (17.6-20.2)
    addSd <- fixed(0.006)
    label("Additive residual error for plasma atazanavir (mg/L)")                                    # Poster Table 2 additive error (plasma) '0.006 Fixed'; 20% of LLOQ
    propSd_Cpbmc <- 0.520
    label("Proportional residual error for intracellular PBMC atazanavir (fraction)")                # Poster Table 2 proportional error PBMC 52.0% (42.7-63.5)
    addSd_Cpbmc <- fixed(0.003)
    label("Additive residual error for intracellular PBMC atazanavir (mg/L)")                        # Poster Table 2 additive error PBMC '0.003 Fixed'; 20% of LLOQ
  })

  model({
    # 1. Occasion and visit indicators.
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

    iov_scale <- 1 + (cov_selfadmin_iov - 1) * SELFADMIN

    bvv_cl <- (oc1 + oc2) * etabvv_cl_1 + (oc3 + oc4) * etabvv_cl_2 +
      (oc5 + oc6) * etabvv_cl_3 + (oc7 + oc8) * etabvv_cl_4

    # 2. Regimen covariate factors.
    rif_qd <- CONMED_RIF * (1 - REGI_BID)
    rif_bid <- CONMED_RIF * REGI_BID

    cl_rif <- 1 + (cov_rif_qd_cl - 1) * rif_qd + (cov_rif_bid_cl - 1) * rif_bid
    fdepot_rif <- 1 + cov_rif_qd_fdepot * rif_qd
    ka_rif <- 1 + cov_rif_ka * CONMED_RIF

    # 3. Individual parameters (allometrically scaled on FFM, 42 kg reference).
    cl <- exp(lcl + etalcl + bvv_cl) * (FFM / 42)^cov_ffm_cl * cl_rif
    vc <- exp(lvc) * (FFM / 42)^cov_ffm_vc
    q <- exp(lq) * (FFM / 42)^cov_ffm_cl
    vp <- exp(lvp) * (FFM / 42)^cov_ffm_vc
    ka <- exp(lka + iov_ka * iov_scale) * ka_rif
    mtt <- exp(lmtt + iov_mtt * iov_scale)
    ntr <- exp(lntr)
    fdepot <- exp(lfdepot + iov_fdepot * iov_scale) * fdepot_rif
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
