Bukkems_2021_vwfFviii_humateP <- function() {
  description <- paste(
    "Integrated population PK model for von Willebrand factor activity",
    "(VWF:Act) and factor VIII activity (FVIII) after perioperative dosing",
    "of the plasma-derived VWF/FVIII concentrate Humate P / Haemate P",
    "(VWF:RCo/FVIII ratio 2.4:1) in children and adults with von Willebrand",
    "disease (VWD), from Bukkems 2021. VWF:Act and FVIII are each a",
    "one-compartment turnover model with zero-order endogenous production",
    "(baseline x clearance) and first-order elimination; the concentrate",
    "doses enter the two pools directly. VWF:Act inhibits FVIII elimination",
    "through 1 - Imax * VWF:Act / (IC50 + VWF:Act) with Imax fixed at 1",
    "(IC50 1.10 IU/mL). Clearances and volumes are allometrically scaled to",
    "70 kg (fixed exponents 0.75 and 1). VWF clearance falls with longer",
    "surgery (power exponent -0.29, reference 68 min); the VWF baseline is",
    "x1.53 in ASA class III/IV and x0.39 / x0.18 in VWD type 2 / type 3 versus",
    "type 1; FVIII clearance is x0.44 / x0.34 in VWD type 2 / type 3. IIV on",
    "VWF CL, VWF V, FVIII CL and both baselines (baselines correlated).",
    "Residual error is combined proportional + additive for FVIII and",
    "proportional for VWF:Act with a separate SD for the ristocetin-cofactor",
    "assay and the GPIb-binding assays."
  )
  reference <- paste(
    "Bukkems LH, Heijdra JM, de Jager NCB, Hazendonk HCAM, Fijnvandraat K,",
    "Meijer K, Eikenboom JCJ, Laros-van Gorkom BAP, Leebeek FWG, Cnossen MH,",
    "Mathot RAA; OPTI-CLOT Study Group. Population pharmacokinetics of the",
    "von Willebrand factor-factor VIII interaction in patients with von",
    "Willebrand disease. Blood Adv. 2021;5(5):1513-1522.",
    "doi:10.1182/bloodadvances.2020003891. PMID:33683340. PMCID:PMC7948283."
  )
  vignette <- "Bukkems_2021_vwfFviii_humateP"

  # `fviii` is the FVIII activity turnover pool. As in
  # Bauer_2023_vwfFviii_humateP.R it is a measured plasma analyte that also
  # receives the FVIII content of the concentrate, so it is declared as a
  # paper-specific compartment; `central` carries VWF:Act.
  paper_specific_compartments <- c("fviii")

  units <- list(
    time = "h",
    dosing = "IU (VWF:RCo activity into central; FVIII activity into fviii)",
    concentration = "IU/mL (VWF:Act; FVIII activity)"
  )
  dosing <- c("central", "fviii")

  compartmentData <- list(
    central = list(
      analyte = "von Willebrand factor activity",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    fviii = list(
      analyte = "factor VIII activity",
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
        "Allometric scaling at a 70 kg reference with exponents fixed a",
        "priori at 0.75 on both clearances and 1 on both volumes",
        "(Supplementary Methods Eq. 3; Table 2 footnote formulas). Cohort",
        "median 77.0 kg (range 8.8-118.0; Table 1)."
      ),
      source_name = "weight"
    ),
    T_SURG = list(
      description = "Duration of the surgical procedure (operative time)",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on VWF clearance, exponent -0.29, centred at 68 min",
        "(Table 2 footnote: '(surgery duration_i/68)^-0.29'). The paper",
        "records duration in minutes; the canonical column is in hours, so",
        "the model centres on 68 / 60 h, which leaves the effect unchanged.",
        "Time-fixed per surgical occasion. Cohort median 67.5 min (range",
        "7-470; Table 1)."
      ),
      source_name = "surgery duration"
    ),
    ASA_GE3 = list(
      description = "American Society of Anesthesiologists physical status class III or higher (1 = ASA III or IV, 0 = ASA II)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ASA class II)",
      notes = paste(
        "Multiplicative factor 1.53 on the VWF preadministration baseline",
        "(Table 2 footnote: '1.53^ASA class 3,4'). All patients had ASA II or",
        "higher (Results). 127 ASA II, 26 ASA III and 1 ASA IV of 154",
        "surgeries with a recorded class (Table 1); missing classes were set",
        "to the comparator category (Supplementary Methods). Time-fixed per",
        "surgical occasion."
      ),
      source_name = "ASA class 3,4"
    ),
    DIS_VON_WILLEBRAND_TYPE2 = list(
      description = "von Willebrand disease type 2 (any subtype 2A, 2B, 2M or 2N) indicator (1 = type 2, 0 = type 1 or type 3)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (VWD type 1 when DIS_VON_WILLEBRAND_TYPE3 is also 0)",
      notes = paste(
        "Multiplicative factors 0.39 on the VWF baseline and 0.44 on FVIII",
        "clearance (Table 2 footnote: '0.39^VWD type 2', '0.44^VWD type 2').",
        "VWD type as diagnosed by the local centre. The paper does not split",
        "the type 2 subtypes in the covariate model; Table 1 lists 2A 32,",
        "2B 9, 2M 11 and 2N 3 patients, all carried here as type 2.",
        "Mutually exclusive with DIS_VON_WILLEBRAND_TYPE3."
      ),
      source_name = "VWD type 2"
    ),
    DIS_VON_WILLEBRAND_TYPE3 = list(
      description = "von Willebrand disease type 3 indicator (1 = type 3, 0 = type 1 or type 2)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (VWD type 1 when DIS_VON_WILLEBRAND_TYPE2 is also 0)",
      notes = paste(
        "Multiplicative factors 0.18 on the VWF baseline and 0.34 on FVIII",
        "clearance (Table 2 footnote: '0.18^VWD type 3', '0.34^VWD type 3').",
        "6 of 118 patients (Table 1). Mutually exclusive with DIS_VON_WILLEBRAND_TYPE2."
      ),
      source_name = "VWD type 3"
    ),
    ASSAY_VWF_RISTOCETIN_COFACTOR = list(
      description = "VWF activity measured by the ristocetin cofactor (VWF:RCo) assay (1) rather than a GPIb-binding assay (VWF:Ab or VWF:GP1bM) (0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (VWF:Ab or VWF:GP1bM assay)",
      notes = paste(
        "Selects the proportional residual SD of the VWF:Act observation:",
        "27.0% for VWF:RCo and 22.6% for VWF:Ab / VWF:GP1bM (Table 2). Per",
        "observation. Four centres used VWF:RCo throughout; the fifth used",
        "VWF:RCo (2000-May 2005), a monoclonal-antibody GPIb-binding-site",
        "assay VWF:Ab (May 2005-2012) and VWF:GP1bM (2012 onward) (Methods;",
        "Supplementary Methods). Does not affect the FVIII observation, which",
        "was always measured by a one-stage assay."
      ),
      source_name = "VWF:RCo vs VWF:Ab / VWF:GP1bM"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Significant in univariate selection on the VWF and FVIII baselines (Results) but removed in backward elimination (P < .01). Cohort median 49 years (range 0.5-82; Table 1)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Significant in univariate selection on VWF volume of distribution (Results) but removed in backward elimination. 78/118 (66%) female (Table 1)."
    ),
    BLOOD_GROUP_O = list(
      description = "ABO blood group O indicator",
      units = "(binary)",
      type = "binary",
      notes = "Significant in univariate selection on the FVIII baseline (Results) but removed in backward elimination. 59/113 (52%) blood group O (Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 118L,
    n_studies = 1L,
    n_surgeries = 174L,
    n_observations = c(VWF_Act = 695L, FVIII = 894L),
    age_range = "0.5-82 years (eight children < 18 years, median 14 years)",
    age_median = "49 years",
    weight_range = "8.8-118.0 kg",
    weight_median = "77.0 kg",
    sex_female_pct = 66,
    race_ethnicity = "not reported; Netherlands cohort",
    disease_state = paste(
      "von Willebrand disease undergoing surgery: type 1 48%, 2A 27%, 2B 8%,",
      "2M 9%, 2N 3%, 3 5%; minor 29% / major 71% surgery; ASA class II 82%,",
      "III 17%, IV 1%"
    ),
    dose_range = paste(
      "Perioperative Humate P / Haemate P (VWF:RCo/FVIII 2.4:1) bolus doses",
      "of 5.5-66.1 IU FVIII/kg (median 20.8 IU/kg; median 5 doses per",
      "surgery, range 1-30) and continuous infusions of 0.19-4.17 IU",
      "FVIII/h/kg (51 records)"
    ),
    regions = "Netherlands (five academic haemophilia treatment centres; OPTI-CLOT; 2000-2018)",
    notes = paste(
      "Retrospective multicentre data set (Hazendonk 2018) of the same",
      "OPTI-CLOT perioperative cohort as de Jager 2020, extended with VWF:Act.",
      "FVIII measured by one-stage clotting assay (LLOQ 0.01 IU/mL; none",
      "below); VWF:Act by VWF:RCo, VWF:Ab or VWF:GP1bM (LLOQ 0.20 IU/mL; 3",
      "samples below LLOQ excluded). Samples from 171 h before to 524 h after",
      "surgery, 96% within 168 h after surgery. Patients on desmopressin or",
      "with other hemostatic disorders were excluded. Estimation by FOCE-I in",
      "NONMEM 7.4.2; 849 of 1000 bootstrap runs successful."
    )
  )

  ini({
    # VWF:Act turnover (Table 2, 'Final model - Estimate' column; typical
    # values for a 70 kg patient with VWD type 1, ASA II and a 68 min surgery).
    lcl <- log(252); label("VWF:Act clearance at 70 kg (mL/h)") # Table 2 final: CL VWF 252 mL/70 kg/h (RSE 6.3%)
    lvc <- log(5060); label("VWF:Act volume of distribution at 70 kg (mL)") # Table 2 final: V VWF 5060 mL/70 kg (RSE 3.9%)
    lrbase <- log(0.68); label("VWF:Act preadministration baseline (IU/mL)") # Table 2 final: Baseline VWF 0.68 IU/mL (RSE 14.1%)

    # FVIII turnover. The FVIII clearance is the value with VWF absent; VWF:Act
    # lowers it through the Imax function below (Results).
    lcl_fviii <- log(1170); label("FVIII clearance at 70 kg in the absence of VWF (mL/h)") # Table 2 final: CL FVIII 1170 mL/70 kg/h (RSE 37.1%)
    lvc_fviii <- log(4440); label("FVIII volume of distribution at 70 kg (mL)") # Table 2 final: V FVIII 4440 mL/70 kg (RSE 6.5%)
    lrbase_fviii <- log(0.64); label("FVIII baseline in the absence of VWF (IU/mL)") # Table 2 final: Baseline FVIII 0.64 IU/mL (RSE 6.9%)

    # VWF:Act inhibition of FVIII elimination (Eq. 1; Supplementary Eq. 5-6).
    lec50 <- log(1.10); label("VWF:Act giving 50% inhibition of FVIII elimination, IC50 (IU/mL)") # Table 2 final: IC50 1.10 IU/mL (RSE 15.5%)
    imax <- fixed(1); label("Maximal fractional inhibition of FVIII elimination by VWF:Act, Imax (fraction)") # Table 2 final: Imax 1 (fixed)

    # Allometric exponents fixed a priori (Supplementary Methods Eq. 3).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of (WT/70) on VWF and FVIII clearance (unitless)") # Supplementary Methods: exponent fixed to 0.75 for clearance parameters
    cov_wt_vc <- fixed(1); label("Allometric exponent of (WT/70) on VWF and FVIII volume (unitless)") # Supplementary Methods: exponent fixed to 1 for volume parameters

    # Covariate effects (Table 2 final; forms in the Table 2 footnote).
    cov_tsurg_cl <- -0.29; label("Power exponent of surgery duration (relative to 68 min) on VWF clearance (unitless)") # Table 2 final: Duration of surgery on CL VWF -0.29 (RSE 30.6%)
    cov_dis_von_willebrand_type2_rbase <- 0.39; label("Multiplicative factor on the VWF baseline for VWD type 2 (unitless)") # Table 2 final: VWD type 2 on baseline VWF 0.39 (RSE 18.8%)
    cov_dis_von_willebrand_type3_rbase <- 0.18; label("Multiplicative factor on the VWF baseline for VWD type 3 (unitless)") # Table 2 final: VWD type 3 on baseline VWF 0.18 (RSE 65.4%)
    cov_asa_ge3_rbase <- 1.53; label("Multiplicative factor on the VWF baseline for ASA class III or IV (unitless)") # Table 2 final: ASA score III/IV on baseline VWF 1.53 (RSE 15.4%)
    cov_dis_von_willebrand_type2_cl_fviii <- 0.44; label("Multiplicative factor on FVIII clearance for VWD type 2 (unitless)") # Table 2 final: VWD type 2 on CL FVIII 0.44 (RSE 26.4%)
    cov_dis_von_willebrand_type3_cl_fviii <- 0.34; label("Multiplicative factor on FVIII clearance for VWD type 3 (unitless)") # Table 2 final: VWD type 3 on CL FVIII 0.34 (RSE 52.8%)

    # IIV, exponential. Table 2 prints CV% = sqrt(exp(omega^2) - 1) * 100, so
    # omega^2 = log(1 + CV^2). The baselines are correlated (r = 0.324);
    # covariance = 0.324 * sqrt(0.0744431 * 0.545751).
    etalcl ~ 0.222344 # Table 2 final: IIV on CL VWF 49.9 CV%; log(1 + 0.499^2)
    etalvc ~ 0.073414 # Table 2 final: IIV on V VWF 27.6 CV%; log(1 + 0.276^2)
    etalcl_fviii ~ 0.547726 # Table 2 final: IIV on CL FVIII 85.4 CV%; log(1 + 0.854^2)
    etalrbase_fviii + etalrbase ~ c(
      0.0744431,
      0.0653062, 0.545751
    ) # Table 2 final: IIV on base FVIII 27.8 CV%, IIV on base VWF 85.2 CV%, correlation 32.4%

    # Residual error (Supplementary Methods Eq. 2: C_obs = C_pred * (1 + eps_prop) + eps_add).
    propSd_Cfviii <- 0.187; label("Proportional residual error on FVIII (fraction)") # Table 2 final: Proportional error FVIII 18.7% (RSE 7.4%)
    addSd_Cfviii <- 0.13; label("Additive residual error on FVIII (IU/mL)") # Table 2 final: Additive error FVIII 0.13 IU/mL (RSE 22.7%)
    propSd_Cc_rco <- 0.270; label("Proportional residual error on VWF:Act by the VWF:RCo assay (fraction)") # Table 2 final: Proportional error VWF:RCo 27.0% (RSE 7.0%)
    propSd_Cc_gpib <- 0.226; label("Proportional residual error on VWF:Act by the VWF:Ab or VWF:GP1bM assay (fraction)") # Table 2 final: Proportional error VWF:Ab and VWF:Gp1bM 22.6% (RSE 6.3%)
  })
  model({
    # Table 2 footnote (final model):
    #   CL VWF    = theta * (weight/70)^0.75 * (surgery duration/68)^-0.29 * exp(eta)
    #   V VWF     = theta * (weight/70)^1 * exp(eta)
    #   BASE VWF  = theta * 1.53^ASA3,4 * 0.39^VWD2 * 0.18^VWD3 * exp(eta)
    #   CL FVIII  = theta * (weight/70)^0.75 * 0.44^VWD2 * 0.34^VWD3 * exp(eta)
    #   V FVIII   = theta * (weight/70)^1
    #   BASE FVIII = theta * exp(eta)
    # Surgery duration is centred at 68 min = 68/60 h (T_SURG is in hours).
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (T_SURG / (68 / 60))^cov_tsurg_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    rbase <- exp(lrbase + etalrbase) *
      cov_asa_ge3_rbase^ASA_GE3 *
      cov_dis_von_willebrand_type2_rbase^DIS_VON_WILLEBRAND_TYPE2 *
      cov_dis_von_willebrand_type3_rbase^DIS_VON_WILLEBRAND_TYPE3

    cl_fviii <- exp(lcl_fviii + etalcl_fviii) *
      (WT / 70)^cov_wt_cl *
      cov_dis_von_willebrand_type2_cl_fviii^DIS_VON_WILLEBRAND_TYPE2 *
      cov_dis_von_willebrand_type3_cl_fviii^DIS_VON_WILLEBRAND_TYPE3
    vc_fviii <- exp(lvc_fviii) * (WT / 70)^cov_wt_vc
    rbase_fviii <- exp(lrbase_fviii + etalrbase_fviii)

    ec50 <- exp(lec50)

    kel <- cl / vc
    kel_fviii <- cl_fviii / vc_fviii

    # VWF:Act in IU/mL (amount in IU over volume in mL).
    Cc <- central / vc

    # Equation 1 / Supplementary Eq. 5: inhibition of FVIII elimination by VWF:Act.
    inhibition <- 1 - imax * Cc / (ec50 + Cc)

    # Supplementary Eq. 4 and 6: zero-order endogenous production
    # (baseline x clearance) and first-order elimination; the FVIII
    # elimination term is multiplied by the VWF:Act inhibition.
    d/dt(central) <- rbase * cl - kel * central
    d/dt(fviii) <- rbase_fviii * cl_fviii - kel_fviii * fviii * inhibition

    # Pre-dose state: the endogenous steady state of each pool. For VWF:Act
    # this is the preadministration baseline. For FVIII, Supplementary Eq. 6
    # balances at rbase_fviii / inhibition(rbase), because rbase_fviii is the
    # baseline in the absence of VWF while elimination is inhibited by the
    # endogenous VWF:Act. The paper does not print an initial condition; see
    # the vignette's Assumptions and deviations section.
    central(0) <- rbase * vc
    fviii(0) <- rbase_fviii * vc_fviii / (1 - imax * rbase / (ec50 + rbase))

    Cfviii <- fviii / vc_fviii

    propSd <- propSd_Cc_rco * ASSAY_VWF_RISTOCETIN_COFACTOR + propSd_Cc_gpib * (1 - ASSAY_VWF_RISTOCETIN_COFACTOR)

    Cc ~ prop(propSd)
    Cfviii ~ add(addSd_Cfviii) + prop(propSd_Cfviii)
  })
}
