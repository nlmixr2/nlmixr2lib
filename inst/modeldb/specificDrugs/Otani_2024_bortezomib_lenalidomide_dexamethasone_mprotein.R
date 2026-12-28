Otani_2024_bortezomib_lenalidomide_dexamethasone_mprotein <- function() {
  description <- paste(
    "Two-population tumor growth inhibition (TGI) model for longitudinal serum",
    "M-protein (g/dL) in newly diagnosed multiple myeloma patients treated",
    "with first-line bortezomib, lenalidomide, and dexamethasone (VRd) prior",
    "to autologous hematopoietic cell transplantation in the CoMMpass IA16",
    "observational study (Otani 2024). Serum M-protein is decomposed into a",
    "drug-sensitive proliferating population (`cycling_cells`, initial fraction",
    "1 - fres) and a drug-resistant population (`resistant_cells`, initial",
    "fraction fres). Additive drug exposure from three K-PD infusion",
    "compartments (`depot_kpd_bortezomib`, `depot_kpd_dexamethasone`,",
    "`depot_kpd_lenalidomide`, shared first-order decay rate kel = log(2)/day)",
    "kills sensitive cells via the Norton-Simon hypothesis and routes damaged",
    "cells through a three-compartment Simeoni transit delay",
    "(`damaged_cells1` to `damaged_cells3`, per-stage transit time tau = 6.52",
    "days). Baseline R-ISS stage II and III act exponentially on baseline",
    "M-protein (`rbase`), IMWG first response after two cycles (VGPR, PR, SD",
    "vs CR reference) shifts logit(`fres`), and time-varying t(4;14)",
    "translocation increases the resistant growth rate (`kge`) by 42%.",
    "Parameter values follow the authors' fitted Monolix training-set output",
    "(Supplement Data S1 summary.txt, OFV = 2745.03, BICc = 2864.81 matching",
    "Table 3), correcting two row-swap transcription errors in printed Table 2",
    "(gs/gr swapped and k_len/k_dex swapped).",
    sep = " "
  )
  reference <- paste(
    "Otani Y, Zhao Y, Wang G, Labotka R, Rogge M, Gupta N, Vakilynejad M,",
    "Bottino D. Modeling serum M-protein response for early detection of",
    "biochemical relapse in myeloma patients treated with bortezomib,",
    "lenalidomide and dexamethasone. CPT Pharmacometrics Syst Pharmacol.",
    "2024;13(12):2124-2136. doi:10.1002/psp4.13225. PMID: 39287606.",
    "PMCID: PMC11646946.",
    "Structural equations from Methods Eqs 1-7, Figure 2, and Supplement Data",
    "S1 Monolix model (601-y0-gsgr-covariate+regressor.txt) and project file",
    "(602-gsgr-y0-YVALConly-trainingset-etaonK-covmodel-final.mlxtran);",
    "final parameter estimates from Supplement Data S1 training-set Monolix",
    "summary.txt (reconciling printed Table 2 row swaps).",
    sep = " "
  )
  vignette <- "Otani_2024_bortezomib_lenalidomide_dexamethasone_mprotein"

  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "g/dL"
  )
  dosing <- c(
    "depot_kpd_bortezomib",
    "depot_kpd_dexamethasone",
    "depot_kpd_lenalidomide"
  )

  compartmentData <- list(
    depot_kpd_bortezomib = list(
      analyte = "bortezomib",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    depot_kpd_dexamethasone = list(
      analyte = "dexamethasone",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    depot_kpd_lenalidomide = list(
      analyte = "lenalidomide",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    cycling_cells = list(
      analyte = "drug-sensitive myeloma cells (serum M-protein equivalent)",
      units = "g/dL",
      specimen = "serum",
      verified = TRUE
    ),
    resistant_cells = list(
      analyte = "drug-resistant myeloma cells (serum M-protein equivalent)",
      units = "g/dL",
      specimen = "serum",
      verified = TRUE
    ),
    damaged_cells1 = list(
      analyte = "drug-damaged myeloma cells, transit compartment 1 (serum M-protein equivalent)",
      units = "g/dL",
      specimen = "serum",
      verified = TRUE
    ),
    damaged_cells2 = list(
      analyte = "drug-damaged myeloma cells, transit compartment 2 (serum M-protein equivalent)",
      units = "g/dL",
      specimen = "serum",
      verified = TRUE
    ),
    damaged_cells3 = list(
      analyte = "drug-damaged myeloma cells, transit compartment 3 (serum M-protein equivalent)",
      units = "g/dL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    RISS_II = list(
      description = "Baseline Revised International Staging System (R-ISS) stage II indicator: 1 = R-ISS stage II, 0 = stage I or stage III.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (R-ISS stage I when RISS_II = 0 and RISS_III = 0)",
      notes = "Time-fixed baseline covariate. Mutually exclusive with RISS_III. Acts exponentially on baseline serum M-protein rbase (`exp(0.472 * RISS_II)` per Monolix .mlxtran logNormal definition; note Table 2 misprints units as g/dL). Training set (Table 1): 115/300 (38.3%).",
      source_name = "STAGE == 2"
    ),
    RISS_III = list(
      description = "Baseline Revised International Staging System (R-ISS) stage III indicator: 1 = R-ISS stage III, 0 = stage I or stage II.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (R-ISS stage I when RISS_II = 0 and RISS_III = 0)",
      notes = "Time-fixed baseline covariate. Mutually exclusive with RISS_II. Acts exponentially on baseline serum M-protein rbase (`exp(0.371 * RISS_III)` per Monolix .mlxtran logNormal definition; note Table 2 misprints units as g/dL). Training set (Table 1): 79/300 (26.3%).",
      source_name = "STAGE == 3"
    ),
    RESP_VGPR = list(
      description = "IMWG first treatment response after two VRd cycles = very good partial response (VGPR): 1 = VGPR, 0 = CR, PR, or SD.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CR when RESP_VGPR = 0, RESP_PR = 0, and RESP_SD = 0)",
      notes = "Time-fixed landmark covariate determined after two cycles. Mutually exclusive with RESP_PR and RESP_SD. Adds +3.13 to logit(fres) per Monolix .mlxtran logitNormal definition. Training set (Table 1): 97/300 (32.3%).",
      source_name = "FSTRESP == 'VGPR'"
    ),
    RESP_PR = list(
      description = "IMWG first treatment response after two VRd cycles = partial response (PR): 1 = PR, 0 = CR, VGPR, or SD.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CR when RESP_VGPR = 0, RESP_PR = 0, and RESP_SD = 0)",
      notes = "Time-fixed landmark covariate determined after two cycles. Mutually exclusive with RESP_VGPR and RESP_SD. Adds +4.11 to logit(fres) per Monolix .mlxtran logitNormal definition. Training set (Table 1): 189/300 (63.0%).",
      source_name = "FSTRESP == 'PR'"
    ),
    RESP_SD = list(
      description = "IMWG first treatment response after two VRd cycles = stable disease (SD): 1 = SD, 0 = CR, VGPR, or PR.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CR when RESP_VGPR = 0, RESP_PR = 0, and RESP_SD = 0)",
      notes = "Time-fixed landmark covariate determined after two cycles. Mutually exclusive with RESP_VGPR and RESP_PR. Adds +5.049 to logit(fres) per Monolix .mlxtran logitNormal definition. Training set (Table 1): 12/300 (4.0%).",
      source_name = "FSTRESP == 'SD'"
    ),
    TUM_T4_14 = list(
      description = "Time-varying t(4;14) chromosomal translocation indicator: 1 = t(4;14) present, 0 = absent.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (t(4;14) translocation absent)",
      notes = "Time-varying regressor (`T4_14_REG` in Monolix model file 601-y0-gsgr-covariate+regressor.txt) updated from bone-marrow molecular profiling at diagnosis and progression. Multiplies resistant-cell growth rate kge by `(1 + 0.42 * TUM_T4_14)`. Training set baseline prevalence (Table 1): 43/300 (14.3%).",
      source_name = "T4_14_REG"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at baseline.",
      units = "years",
      type = "continuous",
      notes = "Screened via COSSAC and not retained. Training set median 65.0 +/- 10.48 SD, range 27-90 years (Table 1)."
    ),
    SEXF = list(
      description = "Female sex indicator.",
      units = "(binary)",
      type = "binary",
      notes = "Screened via COSSAC (source column Gender_F0M1) and not retained. Training set: 102/300 (34.0%) female (Table 1)."
    ),
    HT = list(
      description = "Body height at baseline.",
      units = "cm",
      type = "continuous",
      notes = "Screened via COSSAC and not retained. Training set median 170.2 +/- 10.96 SD, range 145.0-243.84 cm (Table 1)."
    ),
    WT = list(
      description = "Body weight at baseline.",
      units = "kg",
      type = "continuous",
      notes = "Screened via COSSAC and not retained. Training set median 82.1 +/- 18.74 SD, range 40.0-148.0 kg (Table 1)."
    ),
    ALB = list(
      description = "Serum albumin (baseline and time-varying).",
      units = "g/L",
      type = "continuous",
      notes = "Screened as baseline and time-varying covariate and not retained (constituent of R-ISS). Training set baseline median 31.0 +/- 16.05 SD, range 0.83-50.0 g/L (Table 1)."
    ),
    B2M = list(
      description = "Serum beta-2-microglobulin (baseline and time-varying).",
      units = "mg/L",
      type = "continuous",
      notes = "Screened as baseline and time-varying covariate and not retained (constituent of R-ISS). Training set baseline median 7.3 +/- 15.02 SD, range 0.21-47.0 mg/L (Table 1)."
    ),
    LDH = list(
      description = "Serum lactate dehydrogenase (baseline and time-varying).",
      units = "U/L",
      type = "continuous",
      notes = "Screened as baseline and time-varying covariate and not retained (constituent of R-ISS). Training set baseline median 172.0 +/- 114.58 SD, range 42.0-1851.4 U/L (Table 1)."
    ),
    CRCL = list(
      description = "Serum creatinine clearance (baseline and time-varying).",
      units = "mL/min",
      type = "continuous",
      notes = "Screened as baseline and time-varying covariate and not retained. Training set baseline median 75.0 +/- 37.85 SD, range 8.35-250.18 mL/min (Table 1)."
    ),
    CRP = list(
      description = "Serum C-reactive protein (baseline and time-varying).",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened as baseline and time-varying covariate and not retained. Training set baseline median 0.27 +/- 1.55 SD, range 0-12.76 mg/dL (Table 1)."
    ),
    TUM_17P_DEL = list(
      description = "Deletion(17p) chromosomal abnormality (baseline and time-varying).",
      units = "(binary)",
      type = "binary",
      notes = "Screened as baseline and time-varying covariate and not retained. Training set baseline prevalence: 33/300 (11.0%) (Table 1). Additional unretained covariates from Table 1 without registered canonicals: ECOG PS, plasmacytoma (17.3%), 1q amplification (20.7%), t(14;16) (9.0%), t(14;20) (2.0%), and FGFR3 mutation (15.7%)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 300L,
    n_studies = 1L,
    n_observations = 1465L,
    age_range = "27-90 years",
    age_median = "65.0 years (SD 10.48)",
    weight_range = "40.0-148.0 kg",
    weight_median = "82.1 kg (SD 18.74)",
    height_range = "145.0-243.84 cm",
    height_median = "170.2 cm (SD 10.96)",
    sex_female_pct = 34.0,
    race_ethnicity = c(White = 76.3, Black = 15.0, Asian = 1.7, Others = 7.0),
    disease_state = "Newly diagnosed, previously untreated multiple myeloma treated with first-line VRd prior to autologous HCT, with >= 3 serum M-protein measurements and baseline M-protein >= 0.5 g/dL",
    dose_range = "Typical VRd: bortezomib 1.3 mg/m^2 IV days 1, 4, 8, 11 of 28-day cycle (or 21-day cycle in observational data); lenalidomide 25 mg days 1-21; dexamethasone 40 mg PO/IV days 1, 8, 15, 22; observational schedules varied by patient",
    regions = "United States, Canada, Spain, and Italy (76 clinical sites, MMRF CoMMpass study NCT01454297, IA16 release)",
    baseline_mprotein = "median 3.2 +/- 2.00 SD (range 0.5-10.4) g/dL in training set; 3.5 +/- 1.90 (0.5-9.8) g/dL in testing set",
    riss_distribution = "Training set (n = 300): R-ISS I 106 (35.3%), R-ISS II 115 (38.3%), R-ISS III 79 (26.3%)",
    first_response_distribution = "Training set (n = 300): CR 2 (0.6%), VGPR 97 (32.3%), PR 189 (63.0%), SD 12 (4.0%)",
    notes = paste(
      "Model was fitted to the n = 300 training set (1,465 M-protein observations,",
      "1,173 K-PD infusion records; Supplement Data S1 summary.txt) randomly split",
      "2:1 from 470 evaluable VRd patients (2,344 total observations, median 5",
      "range 3-22 per patient, 7.2% below 0.01 g/dL LOQ) out of 1,143 CoMMpass",
      "IA16 patients; remaining n = 170 patients served as the ROC testing set",
      "(Table 1, Figure 1). Estimated in Monolix 2020R1 using SAEM with censoring",
      "below 0.01 g/dL (note Methods p. 2127 misprints '0.01 mg/L' once while",
      "Methods p. 2125 and Figure S1 confirm 0.01 g/dL).",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- Supplement Data S1 training-set Monolix summary.txt
    # (OFV = 2745.03, BICc = 2864.81 matching Table 3 to the exact decimal).
    # Printed Table 2 swaps gs/gr and k_len/k_dex; see vignette Errata.
    lrbase <- log(2.34)
    label("Baseline serum M-protein M0 for R-ISS stage I (g/dL)")  # Supplement Data S1 summary.txt: y0_pop = 2.34 (RSE 5.34%); Table 2 M0 = 2.34

    cov_riss_ii_rbase <- 0.472
    label("Exponential effect of R-ISS stage II vs I on baseline serum M-protein (unitless)")  # Supplement Data S1 summary.txt: beta_y0_STAGE_2 = 0.472 (RSE 15.4%); Table 2 beta_1 = 0.47

    cov_riss_iii_rbase <- 0.371
    label("Exponential effect of R-ISS stage III vs I on baseline serum M-protein (unitless)")  # Supplement Data S1 summary.txt: beta_y0_STAGE_3 = 0.371 (RSE 22.2%); Table 2 beta_2 = 0.37

    lkge_sens <- log(0.007137)
    label("Sensitive-cell exponential growth rate constant gs (1/day)")  # Supplement Data S1 summary.txt: kgs_pop = 0.007137 (RSE 22.0%, no IIV); swapped into gr row as 7.1e-3 in printed Table 2

    lkge <- log(8.21e-4)
    label("Resistant-cell exponential growth rate constant gr (1/day)")  # Supplement Data S1 summary.txt: kgr_pop = 8.21e-4 (RSE 11.3%); swapped into gs row as 8.2e-4 in printed Table 2 (matches Table 2 bootstrap mean 7.93e-4)

    cov_tum_t4_14_kge <- 0.42
    label("Proportional increase in resistant-cell growth rate with t(4;14) translocation (unitless)")  # Supplement Data S1 summary.txt: p4_pop = 0.42 (RSE 64.2%, no IIV); Table 2 theta_t(4;14) = 0.42

    logitfres <- log(1.22e-3 / (1 - 1.22e-3))
    label("Initial drug-resistant cell fraction p for IMWG CR reference (fraction)")  # Supplement Data S1 summary.txt: fr_pop = 1.22e-3 (RSE 78.8%, logitNormal); Table 2 p = 1.2e-3

    cov_resp_vgpr_fres <- 3.13
    label("Additive logit-scale shift in initial resistant fraction for IMWG VGPR vs CR (unitless)")  # Supplement Data S1 summary.txt: beta_fr_FSTRESP_VGPR = 3.13 (RSE 37.3%); Table 2 beta_3 = 3.13

    cov_resp_pr_fres <- 4.11
    label("Additive logit-scale shift in initial resistant fraction for IMWG PR vs CR (unitless)")  # Supplement Data S1 summary.txt: beta_fr_FSTRESP_PR = 4.11 (RSE 34.0%); Table 2 beta_4 = 4.11

    cov_resp_sd_fres <- 5.049
    label("Additive logit-scale shift in initial resistant fraction for IMWG SD vs CR (unitless)")  # Supplement Data S1 summary.txt: beta_fr_FSTRESP_SD = 5.049 (RSE 30.3%); Table 2 beta_5 = 5.05

    lkkill_bortezomib <- log(3.69)
    label("Bortezomib antitumor kill potency k_bor (day/mg)")  # Supplement Data S1 summary.txt: k3_pop = 3.69 (RSE 40.9%); cmt=3/d3 = Bor; Table 2 k_bor = 3.69

    lkkill_dexamethasone <- log(1.82)
    label("Dexamethasone antitumor kill potency k_dex (day/mg)")  # Supplement Data S1 summary.txt: k6_pop = 1.82 (RSE 22.5%); cmt=6/d6 = Dex; swapped into k_len row in printed Table 2

    lkkill_lenalidomide <- log(0.0312)
    label("Lenalidomide antitumor kill potency k_len (day/mg)")  # Supplement Data S1 summary.txt: k8_pop = 0.0312 (RSE 97.8%); cmt=8/d8 = Len; swapped into k_dex row as 0.03 in printed Table 2

    lktr <- log(1 / 6.52)
    label("Damaged-cell transit rate constant 1/tau across three Simeoni compartments (1/day)")  # Supplement Data S1 summary.txt: tau_pop = 6.52 day (RSE 9.89%, no IIV); Table 2 tau = 6.52 days

    lkel <- fixed(log(log(2)))
    label("K-PD infusion compartment elimination rate constant shared across VRd drugs (1/day)")  # Supplement Data S1 601-y0-gsgr-covariate+regressor.txt: 'kel=log(2) ; arbitrary k elim to have flat PK during infusion'

    # Inter-individual variability -- Monolix reports omega as SD on the log
    # (or logit, for fres) scale; rxode2/nlmixr2 ini() takes variances = SD^2
    # and covariance = corr * sd1 * sd2.
    etalrbase ~ 0.281961  # Supplement Data S1 summary.txt: omega_y0 = 0.531 (RSE 4.84%), var = 0.531^2 = 0.281961; Table 2 53.0%
    etalkge + etalogitfres ~ c(
      1.69,               # Supplement Data S1 summary.txt: omega_kgr = 1.30 (RSE 5.90%), var = 1.30^2 = 1.69; Table 2 130%
      -1.271556, 3.9204   # Supplement Data S1 summary.txt: corr_kgr_fr = -0.494 (RSE 35.6%), cov = -0.494 * 1.30 * 1.98 = -1.271556; omega_fr = 1.98 (RSE 25.4%), var = 1.98^2 = 3.9204
    )
    etalkkill_bortezomib    ~ 3.6481  # Supplement Data S1 summary.txt: omega_k3 = 1.91 (RSE 23.2%), var = 1.91^2 = 3.6481; Table 2 191%
    etalkkill_dexamethasone ~ 2.2201  # Supplement Data S1 summary.txt: omega_k6 = 1.49 (RSE 9.75%), var = 1.49^2 = 2.2201; swapped into k_len row in Table 2
    etalkkill_lenalidomide  ~ 1.0816  # Supplement Data S1 summary.txt: omega_k8 = 1.04 (RSE 17.8%), var = 1.04^2 = 1.0816; swapped into k_dex row in Table 2

    # Residual error -- additive error model (Monolix constant(a))
    addSd <- 0.276
    label("Additive residual error SD on serum M-protein (g/dL)")  # Supplement Data S1 summary.txt: a = 0.276 (RSE 2.71%); Table 2 sigma_add = 0.28
  })

  model({
    # 1. Individual parameters (Monolix .mlxtran [INDIVIDUAL] block)
    rbase <- exp(
      lrbase +
        cov_riss_ii_rbase * RISS_II +
        cov_riss_iii_rbase * RISS_III +
        etalrbase
    )
    kge_sens <- exp(lkge_sens)
    kge <- exp(lkge + etalkge)

    logit_fres_ind <- logitfres +
      cov_resp_vgpr_fres * RESP_VGPR +
      cov_resp_pr_fres * RESP_PR +
      cov_resp_sd_fres * RESP_SD +
      etalogitfres
    fres <- expit(logit_fres_ind)

    kkill_bortezomib    <- exp(lkkill_bortezomib + etalkkill_bortezomib)
    kkill_dexamethasone <- exp(lkkill_dexamethasone + etalkkill_dexamethasone)
    kkill_lenalidomide  <- exp(lkkill_lenalidomide + etalkkill_lenalidomide)
    ktr <- exp(lktr)
    kel <- exp(lkel)

    # 2. Additive VRd antitumor kill term and time-varying t(4;14) effect
    #    (Eq. 1; Monolix 601-y0-gsgr-covariate+regressor.txt)
    kkill <- kkill_bortezomib * depot_kpd_bortezomib +
      kkill_dexamethasone * depot_kpd_dexamethasone +
      kkill_lenalidomide * depot_kpd_lenalidomide
    kge_eff <- kge * (1 + cov_tum_t4_14_kge * TUM_T4_14)

    # 3. K-PD infusion compartments for the three VRd agents
    #    (Monolix ddt_d3, ddt_d6, ddt_d8 with shared kel = log(2)/day)
    d/dt(depot_kpd_bortezomib)    <- -kel * depot_kpd_bortezomib
    d/dt(depot_kpd_dexamethasone) <- -kel * depot_kpd_dexamethasone
    d/dt(depot_kpd_lenalidomide)  <- -kel * depot_kpd_lenalidomide

    # 4. Two-population Norton-Simon TGI with 3-stage Simeoni transit delay
    #    (Eqs. 5a, 5b, 6a-6c; Figure 2; Table 2 footnote)
    d/dt(cycling_cells)   <- kge_sens * cycling_cells * (1 - kkill)
    d/dt(resistant_cells) <- kge_eff * resistant_cells
    d/dt(damaged_cells1)  <- kge_sens * cycling_cells * kkill - ktr * damaged_cells1
    d/dt(damaged_cells2)  <- ktr * (damaged_cells1 - damaged_cells2)
    d/dt(damaged_cells3)  <- ktr * (damaged_cells2 - damaged_cells3)

    # 5. Initial conditions at baseline (Eq. 4; Eq. 7 text; Monolix MPs_0, MPr_0)
    cycling_cells(0)   <- (1 - fres) * rbase
    resistant_cells(0) <- fres * rbase
    damaged_cells1(0)  <- 0
    damaged_cells2(0)  <- 0
    damaged_cells3(0)  <- 0

    # 6. Total serum M-protein observation and additive residual error (Eq. 7)
    mprotein <- cycling_cells + resistant_cells +
      damaged_cells1 + damaged_cells2 + damaged_cells3
    mprotein ~ add(addSd)
  })
}
