Leebeek_2024_vonicogAlfa_bleed <- function() {
  description <- paste(
    "Repeated time-to-event (RTTE) exposure-response model for treated",
    "spontaneous bleeding events in adults with severe von Willebrand",
    "disease (VWD) type 3 on recombinant von Willebrand factor (rVWF,",
    "vonicog alfa) prophylaxis, from Leebeek 2024. A piecewise exponential",
    "additive model: the log hazard is a smooth function of time since the",
    "last bleed (or treatment start) plus a linear effect of the average",
    "VWF:RCo activity over the preceding 24 hours, -0.043 per IU/dL (hazard",
    "ratio 0.651 per 10 IU/dL; analysis excluding the patient with missing",
    "dosing records). The baseline hazard is not tabulated in the paper; it",
    "is encoded as a piecewise-linear log hazard through knots every 10 days",
    "over 0-100 days digitised by the maintainers from Figure 2A, and held",
    "at its day-100 value afterwards. The VWF:RCo two-compartment PK model of",
    "the same paper is embedded; the trailing 24-hour average is computed",
    "exactly from the cumulative AUC of the exogenous activity minus that of",
    "a 24-hour-lagged copy of the PK system, which must receive every dose a",
    "second time (cmt = 'central_lag24', same amount). The cumulative hazard",
    "is an ODE state and the survivor function `sur` is exposed. Sister",
    "PK/PD model: modellib('Leebeek_2024_vonicogAlfa')."
  )
  reference <- paste(
    "Leebeek FWG, Castaman G, Marier JF, Ozen G, Bhattacharya I, Zhang J,",
    "Wang S, Wang Y. Exposure-response relationship between VWF/FVIII",
    "activity and spontaneous bleeding events following recombinant VWF",
    "prophylaxis in severe VWD. TH Open. 2024;8(2):e243-e251.",
    "doi:10.1055/s-0044-1787815. PMID:38938750. PMCID:PMC11211018.",
    "The exposure coefficient is in the Results ('Analysis with Patient 2",
    "Excluded'), the baseline hazard in Figure 2A, and the embedded PK",
    "parameters in Supplementary Table S5.",
    sep = " "
  )
  vignette <- "Leebeek_2024_vonicogAlfa"

  units <- list(
    time = "h",
    dosing = "IU (VWF:RCo activity)",
    concentration = "IU/dL (VWF:RCo activity)"
  )
  dosing <- c("central", "central_lag24")

  # The 24-hour-lagged copy of the PK system and its AUC accumulator exist
  # only to form the trailing 24-hour average exposure of the hazard; they
  # are bookkeeping states particular to this model.
  paper_specific_compartments <- c(
    "central_lag24",
    "peripheral1_lag24",
    "auc_central_lag24"
  )
  paper_specific_parameters <- c(
    "bl_vwf_type3",
    "lbl_vwf"
  )

  compartmentData <- list(
    central = list(
      analyte = "von Willebrand factor (VWF:RCo activity), rVWF or pdVWF",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "von Willebrand factor (VWF:RCo activity), rVWF or pdVWF",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    central_lag24 = list(
      analyte = "von Willebrand factor (VWF:RCo activity), 24-hour-lagged copy of central",
      units = "IU",
      specimen = "not applicable",
      verified = TRUE
    ),
    peripheral1_lag24 = list(
      analyte = "von Willebrand factor (VWF:RCo activity), 24-hour-lagged copy of peripheral1",
      units = "IU",
      specimen = "not applicable",
      verified = TRUE
    ),
    auc_central = list(
      analyte = "cumulative AUC of exogenous VWF:RCo activity",
      units = "IU*h/dL",
      specimen = "not applicable",
      verified = TRUE
    ),
    auc_central_lag24 = list(
      analyte = "cumulative AUC of exogenous VWF:RCo activity, lagged 24 h",
      units = "IU*h/dL",
      specimen = "not applicable",
      verified = TRUE
    ),
    cumhaz = list(
      analyte = "cumulative hazard of a treated spontaneous bleeding event",
      units = NA_character_,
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
        "Acts on the EMBEDDED PK model only: power exponent 0.596 on CL and",
        "Q, 0.598 on Vc and Vp, centred at 70 kg (Supplementary Table S5).",
        "Median (range) 66.7 (47.4-89.9) kg in the prophylaxis study",
        "(Supplementary Table S1)."
      ),
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Acts on the EMBEDDED PK model only: (AGE/35)^0.148 on CL",
        "(Supplementary Table S5). Median (range) 31 (18-77) years in the",
        "prophylaxis study (Supplementary Table S1)."
      ),
      source_name = "Age"
    ),
    TRT_PDFVIII_VWF = list(
      description = paste(
        "Product indicator: 1 = the VWF dose is a plasma-derived VWF/FVIII",
        "concentrate (pdVWF/FVIII), 0 = recombinant VWF (rVWF, vonicog alfa)"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (rVWF)",
      notes = paste(
        "Acts on the EMBEDDED PK model only: CL x1.59 (Supplementary Table S5",
        "note). The paper used it to compare the bleeding risk of pdVWF/FVIII",
        "and rVWF regimens through their VWF:RCo exposure (Figure 3)."
      ),
      source_name = "pdVWF/FVIII"
    ),
    DIS_VON_WILLEBRAND_TYPE3 = list(
      description = "1 = von Willebrand disease type 3, 0 = type 1 or type 2",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (VWD type 3)",
      notes = paste(
        "Selects the endogenous VWF:RCo of the embedded PK model (0.5 IU/dL",
        "fixed for type 3, 8.94 IU/dL with IIV for types 1/2; Supplementary",
        "Table S5). The exposure-response model was fitted to the five type 3",
        "patients with spontaneous bleeds (none of the five type 1/2 patients",
        "bled); applying it to types 1/2 is an extrapolation."
      ),
      source_name = "VWD type"
    ),
    STUDY_NCT00816660 = list(
      description = "1 = patient from the phase 1 rVWF PK, safety and tolerability study NCT00816660",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (reference study is the phase 3 on-demand study NCT01410227)",
      notes = "Acts on the EMBEDDED PK model only: CL x1.26 and Vc x1.22 (Supplementary Table S5 note).",
      source_name = "study"
    ),
    STUDY_NCT02973087 = list(
      description = "1 = patient from the phase 3 rVWF prophylaxis study NCT02973087",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (reference study is the phase 3 on-demand study NCT01410227)",
      notes = paste(
        "Acts on the EMBEDDED PK model only: CL x1.50 and Vc x1.20",
        "(Supplementary Table S5). The bleeding data all come from this study,",
        "so set it to 1 to reproduce the paper's exposure simulations."
      ),
      source_name = "study"
    )
  )

  covariatesDataExcluded <- list(
    PRIOR_VWF_PROPHYLAXIS = list(
      description = "1 = prophylaxis with a pdVWF/FVIII concentrate in the 12 months before the study, 0 = on-demand VWF treatment",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Included in the fitted RTTE model as a covariate on the hazard",
        "(Supplementary Table S4 footnote a: 'Linear models with covariate",
        "accounting for effect of previous therapy') but not significant",
        "(p = 0.656 for VWF:RCo); its coefficient is not reported, so it is",
        "not encoded. 10 of 23 patients were switched from pdVWF/FVIII",
        "prophylaxis (Table 1). Not a registered covariate column."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 23L,
    n_studies = 1L,
    age_range = "18-77 years",
    age_median = "31 years",
    weight_range = "47.4-89.9 kg",
    weight_median = "66.7 kg",
    sex_female_pct = 47.8,
    disease_state = paste(
      "Adults with severe VWD (VWF:RCo < 20 IU/dL) needing VWF therapy in",
      "the prior year: type 3 78%, type 1 13%, type 2A/2B 9%. Five of the",
      "18 type 3 patients had 27 treated spontaneous bleeding events (mostly",
      "mucosal); no type 1/2 patient bled."
    ),
    dose_range = paste(
      "rVWF prophylaxis for up to about 1 year: prior on-demand patients",
      "50 +/- 10 VWF:RCo IU/kg twice weekly; switch patients their prior",
      "weekly pdVWF/FVIII dose split over 1-3 infusions (maximum 80 IU/kg)."
    ),
    regions = "International phase 3 study NCT02973087",
    notes = paste(
      "Bleeding data from the phase 3 rVWF prophylaxis study NCT02973087",
      "(Tables 1 and 2); 373-498 days on study per bleeding patient. The",
      "encoded exposure coefficient is the analysis excluding Patient 2,",
      "who had 11 missing infusion records (n = 22; -0.043 +/- 0.021,",
      "p = 0.041). The all-patient analysis gave -0.032 +/- 0.019",
      "(p = 0.099). The embedded PK model was fitted to 100 patients from",
      "four rVWF studies (Supplementary Table S1)."
    )
  )

  ini({
    # -----------------------------------------------------------------
    # Embedded VWF:RCo PK (Supplementary Table S5); identical to
    # modellib('Leebeek_2024_vonicogAlfa').
    # -----------------------------------------------------------------
    lcl <- log(1.96); label("Clearance of VWF:RCo (dL/h)") # Table S5: CL 1.96 dL/h (RSE 4.1%)
    lvc <- log(37.7); label("Central volume of distribution of VWF:RCo (dL)") # Table S5: Vc 37.7 dL (RSE 3.8%)
    lq <- log(3.55); label("Intercompartmental clearance of VWF:RCo (dL/h)") # Table S5: Q 3.55 dL/h (RSE 11.5%)
    lvp <- log(15.8); label("Peripheral volume of distribution of VWF:RCo (dL)") # Table S5: Vp 15.8 dL (RSE 4.7%)

    cov_wt_cl <- 0.596; label("Power exponent of (WT/70) on CL and Q (unitless)") # Table S5: CL and Q x (WT/70)^0.596
    cov_wt_vc <- 0.598; label("Power exponent of (WT/70) on Vc and Vp (unitless)") # Table S5: Vc and Vp x (WT/70)^0.598
    cov_age_cl <- 0.148; label("Power exponent of (AGE/35) on CL (unitless)") # Table S5: CL x (Age/35)^0.148
    cov_pdvwf_cl <- 1.59; label("Multiplicative factor on CL for pdVWF/FVIII vs rVWF (unitless)") # Table S5 note: CL after pdVWF/FVIII 59% faster than rVWF
    cov_study_nct02973087_cl <- 1.50; label("Multiplicative factor on CL in the prophylaxis study NCT02973087 (unitless)") # Table S5: CL x 1.50 if prophylaxis study (NCT02973087)
    cov_study_nct02973087_vc <- 1.20; label("Multiplicative factor on Vc in the prophylaxis study NCT02973087 (unitless)") # Table S5: Vc x 1.20 if prophylaxis study (NCT02973087)
    cov_study_nct00816660_cl <- 1.26; label("Multiplicative factor on CL in the phase 1 study NCT00816660 (unitless)") # Table S5 note: CL in NCT00816660 26% higher than in NCT01410227
    cov_study_nct00816660_vc <- 1.22; label("Multiplicative factor on Vc in the phase 1 study NCT00816660 (unitless)") # Table S5 note: Vc in NCT00816660 22% higher than in NCT01410227

    lbl_vwf <- log(8.94); label("Endogenous VWF:RCo activity, VWD type 1 or 2 (IU/dL)") # Table S5: baseline endogenous VWF:RCo 8.94 IU/dL (RSE 13.4%) if VWD type 1 or type 2
    bl_vwf_type3 <- fixed(0.5); label("Endogenous VWF:RCo activity, VWD type 3 (IU/dL)") # Table S5: 0.5 if VWD type 3 (fixed)

    # -----------------------------------------------------------------
    # RTTE hazard. Exposure effect: Results 'Analysis with Patient 2
    # Excluded'. Check: exp(-0.043 * 10) = 0.651, the printed HR per
    # 10 IU/dL; exp(-0.043 * 20) = 0.423 (printed 0.424); and
    # exp(-0.043 * (0.5 - 14.0)) = 1.79 (Figure 3 'No treatment' 1.78).
    # -----------------------------------------------------------------
    cov_cavg24_haz <- -0.043; label("Log hazard ratio per IU/dL of 24-hour average VWF:RCo (dL/IU)") # Results: exposure estimate for VWF:RCo over 24 h prior to the spontaneous BE -0.043 +/- 0.021 (p = 0.041)

    # Baseline log hazard (per day, at zero VWF:RCo) at days since the
    # last bleed or treatment start. Figure-derived: digitised by the
    # maintainers from the mean curves of Figure 2A (5, 10 and 20 IU/dL
    # panels, each shifted by +0.043 * C and averaged).
    lhaz_base_d0 <- -5.453; label("Baseline bleeding hazard at zero VWF:RCo, day 0, log scale (1/day)") # figure-derived: Figure 2A, mean curve at day 0
    lhaz_base_d10 <- -5.785; label("Baseline bleeding hazard at zero VWF:RCo, day 10, log scale (1/day)") # figure-derived: Figure 2A, mean curve at day 10
    lhaz_base_d20 <- -6.126; label("Baseline bleeding hazard at zero VWF:RCo, day 20, log scale (1/day)") # figure-derived: Figure 2A, mean curve at day 20
    lhaz_base_d30 <- -6.459; label("Baseline bleeding hazard at zero VWF:RCo, day 30, log scale (1/day)") # figure-derived: Figure 2A, mean curve at day 30
    lhaz_base_d40 <- -6.718; label("Baseline bleeding hazard at zero VWF:RCo, day 40, log scale (1/day)") # figure-derived: Figure 2A, mean curve at day 40
    lhaz_base_d50 <- -6.939; label("Baseline bleeding hazard at zero VWF:RCo, day 50, log scale (1/day)") # figure-derived: Figure 2A, mean curve at day 50
    lhaz_base_d60 <- -7.121; label("Baseline bleeding hazard at zero VWF:RCo, day 60, log scale (1/day)") # figure-derived: Figure 2A, mean curve at day 60
    lhaz_base_d70 <- -7.147; label("Baseline bleeding hazard at zero VWF:RCo, day 70, log scale (1/day)") # figure-derived: Figure 2A, mean curve at day 70
    lhaz_base_d80 <- -7.147; label("Baseline bleeding hazard at zero VWF:RCo, day 80, log scale (1/day)") # figure-derived: Figure 2A, mean curve at day 80
    lhaz_base_d90 <- -7.086; label("Baseline bleeding hazard at zero VWF:RCo, day 90, log scale (1/day)") # figure-derived: Figure 2A, mean curve at day 90
    lhaz_base_d100 <- -6.900; label("Baseline bleeding hazard at zero VWF:RCo, day 100 and later, log scale (1/day)") # figure-derived: Figure 2A, mean curve at day 100

    # -----------------------------------------------------------------
    # IIV and residual error of the embedded PK model (Table S5).
    # -----------------------------------------------------------------
    etalcl ~ 0.07035 # Table S5: BSV CL 27.0%; log(1 + 0.270^2)
    etalvc ~ 0.05876 # Table S5: BSV Vc 24.6%; log(1 + 0.246^2)
    etalbl_vwf ~ 0.27904 # Table S5: BSV baseline endogenous VWF:RCo 56.9% (types 1/2); log(1 + 0.569^2)

    propSd <- 0.174; label("Proportional residual error on VWF:RCo (fraction)") # Table S5: proportional 0.174 (RSE 2.2%)
    addSd <- 3.51; label("Additive residual error on VWF:RCo (IU/dL)") # Table S5: additive 3.51 IU/dL (RSE 3.3%)
  })

  model({
    # 1. Embedded VWF:RCo PK (Supplementary Figure S1, Table S5) --------
    wt_cl <- (WT / 70)^cov_wt_cl
    wt_v <- (WT / 70)^cov_wt_vc
    type12 <- 1 - DIS_VON_WILLEBRAND_TYPE3

    cl <- exp(lcl + etalcl) * wt_cl * (AGE / 35)^cov_age_cl *
      cov_pdvwf_cl^TRT_PDFVIII_VWF *
      cov_study_nct02973087_cl^STUDY_NCT02973087 *
      cov_study_nct00816660_cl^STUDY_NCT00816660
    vc <- exp(lvc + etalvc) * wt_v *
      cov_study_nct02973087_vc^STUDY_NCT02973087 *
      cov_study_nct00816660_vc^STUDY_NCT00816660
    q <- exp(lq) * wt_cl
    vp <- exp(lvp) * wt_v

    bl_vwf_type12 <- exp(lbl_vwf + etalbl_vwf)
    bl_vwf <- DIS_VON_WILLEBRAND_TYPE3 * bl_vwf_type3 + type12 * bl_vwf_type12

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Identical system receiving every dose 24 h later, so that
    # auc_central_lag24(t) = auc_central(t - 24).
    d/dt(central_lag24) <- -kel * central_lag24 - k12 * central_lag24 + k21 * peripheral1_lag24
    d/dt(peripheral1_lag24) <- k12 * central_lag24 - k21 * peripheral1_lag24
    alag(central_lag24) <- 24

    d/dt(auc_central) <- central / vc
    d/dt(auc_central_lag24) <- central_lag24 / vc

    Cc <- central / vc + bl_vwf

    # 2. Exposure: average total VWF:RCo over the preceding 24 h ----------
    # (Supplementary Methods, Exposure Metric 1). Before any dosing the
    # exogenous activity is zero, so the window needs no special case.
    cavg24 <- bl_vwf + (auc_central - auc_central_lag24) / 24

    # 3. Piecewise-linear log baseline hazard in days since the start of
    #    the interval (the last bleed or treatment start), flat after
    #    day 100 (the end of Figure 2) -------------------------------------
    tday <- t / 24
    if (tday < 10) {
      lhaz_base <- lhaz_base_d0 + (lhaz_base_d10 - lhaz_base_d0) * tday / 10
    } else if (tday < 20) {
      lhaz_base <- lhaz_base_d10 + (lhaz_base_d20 - lhaz_base_d10) * (tday - 10) / 10
    } else if (tday < 30) {
      lhaz_base <- lhaz_base_d20 + (lhaz_base_d30 - lhaz_base_d20) * (tday - 20) / 10
    } else if (tday < 40) {
      lhaz_base <- lhaz_base_d30 + (lhaz_base_d40 - lhaz_base_d30) * (tday - 30) / 10
    } else if (tday < 50) {
      lhaz_base <- lhaz_base_d40 + (lhaz_base_d50 - lhaz_base_d40) * (tday - 40) / 10
    } else if (tday < 60) {
      lhaz_base <- lhaz_base_d50 + (lhaz_base_d60 - lhaz_base_d50) * (tday - 50) / 10
    } else if (tday < 70) {
      lhaz_base <- lhaz_base_d60 + (lhaz_base_d70 - lhaz_base_d60) * (tday - 60) / 10
    } else if (tday < 80) {
      lhaz_base <- lhaz_base_d70 + (lhaz_base_d80 - lhaz_base_d70) * (tday - 70) / 10
    } else if (tday < 90) {
      lhaz_base <- lhaz_base_d80 + (lhaz_base_d90 - lhaz_base_d80) * (tday - 80) / 10
    } else if (tday < 100) {
      lhaz_base <- lhaz_base_d90 + (lhaz_base_d100 - lhaz_base_d90) * (tday - 90) / 10
    } else {
      lhaz_base <- lhaz_base_d100
    }

    # Hazard per hour (Figure 2 is per day).
    hazard <- exp(lhaz_base + cov_cavg24_haz * cavg24) / 24

    d/dt(cumhaz) <- hazard
    sur <- exp(-cumhaz)

    Cc ~ add(addSd) + prop(propSd)
  })
}
