Leebeek_2024_vonicogAlfa <- function() {
  description <- paste(
    "Two-compartment population PK model for von Willebrand factor:ristocetin",
    "cofactor activity (VWF:RCo) after intravenous recombinant von Willebrand",
    "factor (rVWF, vonicog alfa) or a plasma-derived VWF/FVIII concentrate",
    "(pdVWF/FVIII), coupled to an indirect-response PK/PD model for factor VIII",
    "activity (FVIII:C), from the Leebeek 2024 exposure-response analysis in",
    "adults with von Willebrand disease (VWD). VWF:RCo is the exogenous",
    "two-compartment activity plus an additive endogenous level (0.5 IU/dL",
    "fixed in VWD type 3, 8.94 IU/dL estimated in types 1 and 2). CL and Q",
    "scale as (WT/70)^0.596 and Vc and Vp as (WT/70)^0.598; CL also scales as",
    "(AGE/35)^0.148 and is 59% faster after pdVWF/FVIII. Study effects:",
    "CL x1.50 and Vc x1.20 in the phase 3 prophylaxis study NCT02973087 and",
    "CL x1.26 and Vc x1.22 in the phase 1 study NCT00816660. FVIII:C is a",
    "turnover pool (volume VFVIII) whose first-order loss kout is inhibited",
    "by total VWF:RCo through a sigmoid Imax function with IC50 fixed at",
    "1 IU/dL; production keeps the pre-dose FVIII:C at its baseline (3.76",
    "IU/dL in type 3, 33.9 IU/dL in types 1 and 2). Exogenous FVIII (the",
    "FVIII of a pdVWF/FVIII concentrate or co-administered rFVIII) can be",
    "dosed into the FVIII pool. Sister repeated time-to-event model for",
    "spontaneous bleeding: modellib('Leebeek_2024_vonicogAlfa_bleed')."
  )
  reference <- paste(
    "Leebeek FWG, Castaman G, Marier JF, Ozen G, Bhattacharya I, Zhang J,",
    "Wang S, Wang Y. Exposure-response relationship between VWF/FVIII",
    "activity and spontaneous bleeding events following recombinant VWF",
    "prophylaxis in severe VWD. TH Open. 2024;8(2):e243-e251.",
    "doi:10.1055/s-0044-1787815. PMID:38938750. PMCID:PMC11211018.",
    "The PK and PK/PD parameter estimates are Supplementary Tables S5 and S6",
    "and the model structures Supplementary Figures S1 and S2.",
    sep = " "
  )
  vignette <- "Leebeek_2024_vonicogAlfa"

  units <- list(
    time = "h",
    dosing = "IU (VWF:RCo activity into central; FVIII activity into fviii)",
    concentration = "IU/dL (VWF:RCo activity; FVIII:C activity)"
  )
  dosing <- c("central", "fviii")

  # `fviii` is the FVIII:C turnover pool of Supplementary Figure S2: an amount
  # of FVIII activity (IU) in the volume VFVIII, with its own endogenous
  # production and degradation, which also receives any concomitant
  # exogenous FVIII. It is a measured plasma analyte, not an abstract effect
  # site, so it is declared as a paper-specific compartment (as in
  # Bauer_2023_vonicogAlfa) rather than reusing `effect`.
  paper_specific_compartments <- c("fviii")
  paper_specific_parameters <- c(
    "bl_vwf_type3",
    "lbl_vwf",
    "lvfviii"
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
    fviii = list(
      analyte = "factor VIII activity (FVIII:C), endogenous plus any exogenous FVIII",
      units = "IU",
      specimen = "plasma",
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
        "Power covariate centred at 70 kg: exponent 0.596 on CL and Q,",
        "0.598 on Vc and Vp (Supplementary Table S5) and 0.617 on the FVIII",
        "volume VFVIII (Supplementary Table S6). Median (range) 72.5",
        "(43.8-145) kg in the pooled PK population (Supplementary Table S1)."
      ),
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on CL centred at 35 years, exponent 0.148",
        "(Supplementary Methods 'PK Model'; Supplementary Table S5). Median",
        "(range) 36 (18-77) years in the pooled PK population",
        "(Supplementary Table S1)."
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
        "Multiplies CL by 1.59 (Supplementary Table S5 note: 'The CL of",
        "VWF:RCo following administration of pdVWF/FVIII was 59% faster than",
        "rVWF'; Supplementary Methods 'PK Model'). pdVWF/FVIII was given only",
        "in the phase 1 study NCT00816660 (8 of 30 patients; Supplementary",
        "Table S1). The FVIII content of a pdVWF/FVIII dose is not added by",
        "this indicator; dose it into `fviii` explicitly if wanted."
      ),
      source_name = "pdVWF/FVIII"
    ),
    DIS_VON_WILLEBRAND_TYPE3 = list(
      description = "1 = von Willebrand disease type 3, 0 = type 1 or type 2",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (VWD type 3 is the typical patient of Supplementary Tables S5 and S6)",
      notes = paste(
        "Selects the endogenous VWF:RCo (0.5 IU/dL fixed for type 3, 8.94",
        "IU/dL with IIV for types 1/2), the baseline FVIII:C (3.76 vs 33.9",
        "IU/dL) and the Hill coefficient (1.95 for type 3, x0.589 for types",
        "1/2). 80 of 100 patients were type 3 (Supplementary Table S1)."
      ),
      source_name = "VWD type"
    ),
    STUDY_NCT00816660 = list(
      description = "1 = patient from the phase 1 rVWF PK, safety and tolerability study NCT00816660",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (reference study is the phase 3 on-demand study NCT01410227)",
      notes = paste(
        "PK: CL x1.26 and Vc x1.22 (Supplementary Table S5 note: 'The CL and",
        "Vc of rVWF in study NCT00816660 were 26 and 22% higher than those",
        "observed in the on-demand study (NCT01410227)'). PK/PD: kout x0.13,",
        "Hill x0.55 and baseline FVIII:C x1.59 (Supplementary Table S6 note:",
        "'87% lower, 45% lower, and 59% higher')."
      ),
      source_name = "study"
    ),
    STUDY_NCT02283268 = list(
      description = "1 = patient from the phase 3 rVWF elective-surgery study NCT02283268",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (reference study is the phase 3 on-demand study NCT01410227)",
      notes = paste(
        "Baseline FVIII:C x0.82 (Supplementary Table S6 note: 'the baseline",
        "FVIII in study NCT02283268 (surgery) was 18% lower')."
      ),
      source_name = "study"
    ),
    STUDY_NCT02973087 = list(
      description = "1 = patient from the phase 3 rVWF prophylaxis study NCT02973087",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (reference study is the phase 3 on-demand study NCT01410227)",
      notes = paste(
        "PK: CL x1.50 and Vc x1.20 (Supplementary Table S5). PK/PD: kout",
        "x0.566, Imax x0.973 and baseline FVIII:C x1.58 (Supplementary Table",
        "S6). Set to 1 to simulate long-term rVWF prophylaxis, as the paper's",
        "exposure-response simulations (Figure 3) do."
      ),
      source_name = "study"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened on VWF:RCo CL and Vc; no effect (Supplementary Methods 'PK Model'). 50% female (Supplementary Table S1)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Reported as previously shown to have no effect on CL (Supplementary Methods 'PK Model'). Median 24.7 (16.5-47.8) kg/m^2 (Supplementary Table S1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 100L,
    n_studies = 4L,
    age_range = "18-77 years",
    age_median = "36 years",
    weight_range = "43.8-145 kg",
    weight_median = "72.5 kg",
    sex_female_pct = 50,
    disease_state = paste(
      "Adults with von Willebrand disease (type 3 80%, types 1/2 20%) and no",
      "VWF or FVIII inhibitors."
    ),
    dose_range = paste(
      "Intravenous VWF:RCo 2-80 IU/kg: rVWF (alone or with rFVIII) for",
      "PK assessment, on-demand treatment of bleeding, elective surgery and",
      "prophylaxis (50 +/- 10 IU/kg twice weekly or the prior pdVWF/FVIII",
      "weekly dose split over 1-3 infusions, up to 80 IU/kg per infusion);",
      "pdVWF/FVIII in the phase 1 study."
    ),
    regions = "International (multicentre phase 1 and phase 3 programme)",
    notes = paste(
      "Pooled from NCT00816660 (phase 1, n=30), NCT01410227 (phase 3",
      "on-demand, n=36), NCT02283268 (phase 3 surgery, n=14) and NCT02973087",
      "(phase 3 prophylaxis, n=23): 100 unique patients, 103 patient records",
      "because three patients enrolled in two studies had separate PK and PD",
      "parameters estimated (Supplementary Table S1). Renal function normal",
      "in 86%, mildly impaired in 13%. NONMEM 7.4.0. The PK and PK/PD models",
      "were developed previously from the first three studies and updated",
      "with the prophylaxis-study data for this analysis."
    )
  )

  ini({
    # -----------------------------------------------------------------
    # VWF:RCo PK (Supplementary Table S5). Typical patient: VWD type 3,
    # 70 kg, 35 years, rVWF monotherapy in the on-demand study
    # NCT01410227 (see the vignette for why the reference study is
    # NCT01410227 although the table note names NCT00816660).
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
    # FVIII:C indirect-response PK/PD (Supplementary Table S6). Typical
    # patient: VWD type 3, 70 kg, on-demand study NCT01410227.
    # -----------------------------------------------------------------
    lkout <- log(3.21); label("First-order degradation rate constant of FVIII:C, Kout (1/h)") # Table S6: Kout 3.21 1/h (RSE 9.0%)
    lvfviii <- log(34.4); label("Volume of distribution of FVIII, VFVIII (dL)") # Table S6: VFVIII 34.4 dL (RSE 3.7%)
    cov_wt_vfviii <- 0.617; label("Power exponent of (WT/70) on VFVIII (unitless)") # Table S6: VFVIII x (WT/70)^0.617
    lic50 <- fixed(log(1)); label("VWF:RCo activity giving half-maximal inhibition of Kout, IC50 (IU/dL)") # Table S6: IC50 1 IU/dL, Fixed
    lhill <- log(1.95); label("Hill coefficient of the VWF:RCo inhibition of Kout, VWD type 3 (unitless)") # Table S6: Hill 1.95 (RSE 5.2%) if VWD type 3
    cov_dis_vwd_type12_hill <- 0.589; label("Multiplicative factor on Hill for VWD type 1 or 2 (unitless)") # Table S6: Hill x 0.589 if VWD type 1/2
    logitimax <- logit(0.974); label("Maximum fractional inhibition of Kout by VWF:RCo, Imax, logit scale (fraction)") # Table S6: Imax 0.974 (RSE 0.3%)
    lrbase <- log(3.76); label("Baseline FVIII:C, VWD type 3 (IU/dL)") # Table S6: baseline FVIII 3.76 IU/dL (RSE 8.6%) for VWD type 3
    lrbase_type12 <- log(33.9); label("Baseline FVIII:C, VWD type 1 or 2 (IU/dL)") # Table S6: baseline FVIII 33.9 IU/dL (RSE 4.9%) for VWD type 1/2

    cov_study_nct02973087_kout <- 0.566; label("Multiplicative factor on Kout in the prophylaxis study NCT02973087 (unitless)") # Table S6: Kout x 0.566 if study NCT02973087 (prophylaxis)
    cov_study_nct02973087_imax <- 0.973; label("Multiplicative factor on Imax in the prophylaxis study NCT02973087 (unitless)") # Table S6: Imax x 0.973 if study NCT02973087 (prophylaxis)
    cov_study_nct02973087_rbase <- 1.58; label("Multiplicative factor on baseline FVIII:C in the prophylaxis study NCT02973087 (unitless)") # Table S6: baseline FVIII x 1.58 if study NCT02973087 (prophylaxis)
    cov_study_nct00816660_kout <- 0.13; label("Multiplicative factor on Kout in the phase 1 study NCT00816660 (unitless)") # Table S6 note: Kout in NCT00816660 87% lower than in NCT01410227
    cov_study_nct00816660_hill <- 0.55; label("Multiplicative factor on Hill in the phase 1 study NCT00816660 (unitless)") # Table S6 note: Hill in NCT00816660 45% lower than in NCT01410227
    cov_study_nct00816660_rbase <- 1.59; label("Multiplicative factor on baseline FVIII:C in the phase 1 study NCT00816660 (unitless)") # Table S6 note: baseline FVIII in NCT00816660 59% higher than in NCT01410227
    cov_study_nct02283268_rbase <- 0.82; label("Multiplicative factor on baseline FVIII:C in the surgery study NCT02283268 (unitless)") # Table S6 note: baseline FVIII in NCT02283268 (surgery) 18% lower

    # -----------------------------------------------------------------
    # IIV. Tables S5 and S6 report BSV as %CV; log-normal variances are
    # omega^2 = log(1 + CV^2). Imax is bounded by 1, so its BSV is
    # carried on the logit scale with SD 0.388 (see the vignette).
    # -----------------------------------------------------------------
    etalcl ~ 0.07035 # Table S5: BSV CL 27.0%; log(1 + 0.270^2)
    etalvc ~ 0.05876 # Table S5: BSV Vc 24.6%; log(1 + 0.246^2)
    etalbl_vwf ~ 0.27904 # Table S5: BSV baseline endogenous VWF:RCo 56.9% (types 1/2); log(1 + 0.569^2)
    etalkout ~ 0.08618 # Table S6: BSV Kout 30.0%; log(1 + 0.300^2)
    etalvfviii ~ 0.02982 # Table S6: BSV VFVIII 17.4%; log(1 + 0.174^2)
    etalhill ~ 0.08458 # Table S6: BSV Hill 29.7%; log(1 + 0.297^2)
    etalogitimax ~ 0.15054 # Table S6: BSV Imax 38.8%; logit-scale SD 0.388 squared
    etalrbase ~ 0.09115 # Table S6: BSV baseline FVIII 30.9%; log(1 + 0.309^2)

    # -----------------------------------------------------------------
    # Residual error: combined proportional + additive on each output.
    # -----------------------------------------------------------------
    propSd <- 0.174; label("Proportional residual error on VWF:RCo (fraction)") # Table S5: proportional 0.174 (RSE 2.2%)
    addSd <- 3.51; label("Additive residual error on VWF:RCo (IU/dL)") # Table S5: additive 3.51 IU/dL (RSE 3.3%)
    propSd_Cfviii <- 0.198; label("Proportional residual error on FVIII:C (fraction)") # Table S6: proportional 0.198 (RSE 0.6%)
    addSd_Cfviii <- 2.56; label("Additive residual error on FVIII:C (IU/dL)") # Table S6: additive 2.56 IU/dL (RSE 2.2%)
  })

  model({
    # 1. Covariate terms ------------------------------------------------
    wt_cl <- (WT / 70)^cov_wt_cl
    wt_v <- (WT / 70)^cov_wt_vc
    type12 <- 1 - DIS_VON_WILLEBRAND_TYPE3

    # 2. VWF:RCo PK (Supplementary Figure S1, Table S5) -----------------
    cl <- exp(lcl + etalcl) * wt_cl * (AGE / 35)^cov_age_cl *
      cov_pdvwf_cl^TRT_PDFVIII_VWF *
      cov_study_nct02973087_cl^STUDY_NCT02973087 *
      cov_study_nct00816660_cl^STUDY_NCT00816660
    vc <- exp(lvc + etalvc) * wt_v *
      cov_study_nct02973087_vc^STUDY_NCT02973087 *
      cov_study_nct00816660_vc^STUDY_NCT00816660
    q <- exp(lq) * wt_cl
    vp <- exp(lvp) * wt_v

    # Endogenous VWF:RCo: fixed 0.5 IU/dL without IIV in type 3, estimated
    # with IIV in types 1/2 (Table S5).
    bl_vwf_type12 <- exp(lbl_vwf + etalbl_vwf)
    bl_vwf <- DIS_VON_WILLEBRAND_TYPE3 * bl_vwf_type3 + type12 * bl_vwf_type12

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Observed VWF:RCo = exogenous activity + endogenous level (Figure S1).
    Cc <- central / vc + bl_vwf

    # 3. FVIII:C indirect response (Supplementary Figure S2, Table S6) ---
    kout <- exp(lkout + etalkout) *
      cov_study_nct02973087_kout^STUDY_NCT02973087 *
      cov_study_nct00816660_kout^STUDY_NCT00816660
    vfviii <- exp(lvfviii + etalvfviii) * (WT / 70)^cov_wt_vfviii
    ic50 <- exp(lic50)
    hill <- exp(lhill + etalhill) * cov_dis_vwd_type12_hill^type12 *
      cov_study_nct00816660_hill^STUDY_NCT00816660
    imax <- expit(logitimax + etalogitimax) *
      cov_study_nct02973087_imax^STUDY_NCT02973087
    rbase <- exp(DIS_VON_WILLEBRAND_TYPE3 * lrbase + type12 * lrbase_type12 + etalrbase) *
      cov_study_nct02973087_rbase^STUDY_NCT02973087 *
      cov_study_nct00816660_rbase^STUDY_NCT00816660 *
      cov_study_nct02283268_rbase^STUDY_NCT02283268

    # Total VWF:RCo (exogenous + endogenous, the dashed box of Figure S2)
    # inhibits the degradation of FVIII.
    inh <- imax * Cc^hill / (ic50^hill + Cc^hill)
    inh0 <- imax * bl_vwf^hill / (ic50^hill + bl_vwf^hill)

    # The baseline FVIII:C is the pre-dose level at the endogenous VWF:RCo,
    # so production balances the partially inhibited degradation there.
    kin <- kout * (1 - inh0) * rbase * vfviii

    fviii(0) <- rbase * vfviii
    d/dt(fviii) <- kin - kout * (1 - inh) * fviii

    Cfviii <- fviii / vfviii

    # 4. Observations -----------------------------------------------------
    Cc ~ add(addSd) + prop(propSd)
    Cfviii ~ add(addSd_Cfviii) + prop(propSd_Cfviii)
  })
}
