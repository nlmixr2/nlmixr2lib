Girgis_2014_rivaroxaban <- function() {
  description <- "Population PK/PD model for oral rivaroxaban in patients with non-valvular atrial fibrillation (Girgis 2014; ROCKET AF PK/PD substudy, 161 patients with time-matched samples: 801 PK, 786 PT, 742 PiCT, 799 factor Xa activity). An oral one-compartment model with first-order absorption describes the PK, with age and serum creatinine on CL/F and lean body mass and age on V/F. Three direct-effect PD outputs share the predicted plasma concentration as driver: prothrombin time (PT, s) and prothrombinase-induced clotting time (PiCT, s) each follow a linear-intercept model with a concentration-declining exponent, Base * (1 - cov_crcl_rbase_PT * (CrCl - 76)) + Slope * Cc^(1 - n_eff * Cc), with creatinine clearance on both the baseline and the exponent-decline rate; chromogenic factor Xa activity (FXa, % of control plasma) falls with concentration through an inhibitory Emax relationship, E0 * (1 - Emax * Cc / (EC50 + Cc)), with a stated-but-unquantified age effect on the baseline."
  reference <- paste(
    "Girgis IG, Patel MR, Peters GR, Moore KT, Mahaffey KW, Nessel CC,",
    "Halperin JL, Califf RM, Fox KAA, Becker RC.",
    "Population Pharmacokinetics and Pharmacodynamics of Rivaroxaban in",
    "Patients with Non-valvular Atrial Fibrillation: Results from ROCKET AF.",
    "J Clin Pharmacol. 2014;54(8):917-927. doi:10.1002/jcph.288"
  )
  vignette <- "Girgis_2014_rivaroxaban"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  # What each ODE state holds, in what amount units, in what biological matrix.
  paper_specific_parameters <- c(
    "lpow_decline_pict",
    "lpow_decline_pt"
  )

  compartmentData <- list(
    depot = list(analyte = "rivaroxaban", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rivaroxaban", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CL/F linearly as (1 - 0.011 * (AGE - 65)) and V/F linearly as",
        "(1 - 0.00133 * (AGE - 65)); 65 years is the current AF-cohort median",
        "(Table 2 footnote example column, p. 923). Age is also the stated",
        "covariate on the factor Xa baseline (p. 924), but the paper reports no",
        "numeric coefficient for it, so cov_age_rbase_FXa is held at 0 (see its",
        "label and the vignette Errata)."
      ),
      source_name = "Age"
    ),
    CREAT = list(
      description = "Baseline serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Serum creatinine (the paper's 'SCrE', effects of serum creatinine) is",
        "the renal-function covariate on CL/F, entering linearly as",
        "(1 - 0.194 * (CREAT - 1.05)); 1.05 mg/dL is the AF-cohort median",
        "(Table 2, p. 923). Distinct from the PD covariate CRCL: the PK model",
        "used serum creatinine, the PD models used creatinine clearance."
      ),
      source_name = "SCrE (serum creatinine, mg/dL)"
    ),
    LBM = list(
      description = "Lean body mass at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters V/F linearly as (1 + 0.0118 * (LBM - 56)); 56 kg is the",
        "AF-cohort median used for the AF re-estimation (Table 2 example",
        "column, p. 923). The original DVT-model footnote equation centred LBM",
        "at 56.62 kg; the current AF model centres at 56 kg (see vignette",
        "Errata)."
      ),
      source_name = "LBM (lean body mass, kg)"
    ),
    CRCL = list(
      description = "Baseline creatinine clearance, Cockcroft-Gault estimate",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Raw Cockcroft-Gault creatinine clearance in mL/min, NOT",
        "BSA-normalized (ROCKET AF defined the 30-49 mL/min moderate-impairment",
        "dose-reduction band on this scale; Methods, Study Design). It is the",
        "covariate on the PT and PiCT baselines and on their concentration",
        "exponent-decline rates, entering each linearly as (1 + coef *",
        "(CRCL - 76)); 76 mL/min is the median (Table 3 footnote b, p. 924).",
        "Distinct from the PK covariate CREAT (serum creatinine)."
      ),
      source_name = "CrCl (creatinine clearance, mL/min)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 161L,
    n_studies = 1L,
    age_range = "mean 65 years (SD 9.5); moderate renal impairment subset mean 74 (SD 7.8)",
    weight_range = "lean body mass mean 57.5 kg (SD 9.9); moderate renal impairment subset mean 50.2 (SD 7.3)",
    race_ethnicity = "not reported for the PK/PD subset",
    disease_state = "non-valvular atrial fibrillation at moderate to high risk of stroke (ROCKET AF)",
    dose_range = "20 mg once daily (15 mg once daily for CrCl 30-49 mL/min), taken in the evening with food",
    regions = "international, selected ROCKET AF countries and sites",
    notes = paste(
      "Prespecified PK/PD substudy of ROCKET AF (NCT00403767), the phase III",
      "trial of rivaroxaban vs dose-adjusted warfarin in 14,264 patients with",
      "non-valvular AF. The modelled subset had time-matched PK and PD samples",
      "(n = 161, including 25 with baseline CrCl 30-49 mL/min on the reduced",
      "15 mg dose): 801 PK, 786 PT, 742 PiCT and 799 factor Xa activity",
      "observations. Samples were drawn at steady state. Structural PK and",
      "PK/PD models were carried over from the DVT phase II analysis (Mueck /",
      "reference 12) and re-estimated on the AF data (NONMEM FOCE with",
      "interaction). Baseline serum creatinine mean 1.09 mg/dL (SD 0.29);",
      "mean CHADS2 score 3.68 (Table 1)."
    )
  )

  # The PT and PiCT IIV on the concentration exponent multiplies the whole
  # exponent term (1 - n_eff * Cc) * exp(eta) rather than a single lX ini
  # parameter, so the two etas are declared paper-specific (the Table 3 row
  # labels this IIV under the exponent-decline rate n; see the vignette for
  # why the full-exponent reading, not a literal IIV on n, matches Figures 1D
  # and 1E).
  paper_specific_etas <- c("etaexp_PT", "etaexp_PiCT")

  ini({
    # --- Pharmacokinetics: oral one-compartment, AF re-estimation (Table 2,
    # p. 923, 'AF (re-estimated with the current dataset)' column). Typical
    # values apply at AGE 65 years, CREAT 1.05 mg/dL (CL/F) and LBM 56 kg (V/F).
    lka <- log(1.16)
    label("Typical first-order absorption rate constant Ka (1/h)") # Table 2 AF: Ka 1.16 (14.1% SE)
    lcl <- log(6.10)
    label("Typical apparent oral clearance CL/F (L/h)") # Table 2 AF: CL/F 6.10 (3.9% SE)
    lvc <- log(79.7)
    label("Typical apparent central volume V/F (L)") # Table 2 AF: V/F 79.7 (6.1% SE)

    cov_age_cl <- -0.011
    label("Linear fractional change in CL/F per year of age above 65 (1/year)") # Table 2 AF: age-on-CL/F -0.011 (26.3% SE); '1.05% decrease per year'
    cov_creat_cl <- -0.194
    label("Linear fractional change in CL/F per mg/dL serum creatinine above 1.05 (dL/mg)") # Table 2 AF: SCrE-on-CL/F -0.194 (34.0% SE); '1.94% decrease per 0.1 mg/dL'
    cov_lbm_vc <- 0.0118
    label("Linear fractional change in V/F per kg lean body mass above 56 (1/kg)") # Table 2 AF: LBM-on-V/F 0.0118 (32.4% SE); '1.18% increase per kg'
    cov_age_vc <- -0.00133
    label("Linear fractional change in V/F per year of age above 65 (1/year)") # Table 2 AF: age-on-V/F -0.00133 (187% SE); kept though imprecise (Results p. 924)

    # --- Prothrombin time (PT, s): linear intercept with a concentration-
    # declining exponent (Table 3 AF column and footnote AF equation, p. 924).
    lrbase_PT <- log(11.40)
    label("Typical baseline prothrombin time at median CrCl (s)") # Table 3 AF PT: Base 11.40 (2.0% SE)
    lslope_PT <- log(0.0426)
    label("Linear slope of prothrombin time on concentration (s/(ug/L))") # Table 3 AF PT footnote equation: Slope 0.0426
    lpow_decline_pt <- log(0.0000551)
    label("Rate of linear decline of the concentration exponent for PT, n ((ug/L)^-1)") # Table 3 AF PT: n 0.0000551 (55.0% SE)
    cov_crcl_rbase_PT <- -0.000192
    label("Linear fractional change in PT baseline per mL/min CrCl above 76 (min/mL)") # Table 3 AF PT footnote: -0.000192 (CrCl-on-baseline)
    cov_crcl_pow_decline_PT <- 0.0174
    label("Linear fractional change in the PT exponent-decline rate per mL/min CrCl above 76 (min/mL)") # Table 3 AF PT: CrCl-on-exponent 0.0174 (100.6% SE)

    # --- Prothrombinase-induced clotting time (PiCT, s): same structure.
    lrbase_PiCT <- log(7.97)
    label("Typical baseline prothrombinase-induced clotting time at median CrCl (s)") # Table 3 AF PiCT: Base 7.97 (5.2% SE)
    lslope_PiCT <- log(0.0954)
    label("Linear slope of PiCT on concentration (s/(ug/L))") # Table 3 AF PiCT footnote equation: Slope 0.0954
    lpow_decline_pict <- log(0.000263)
    label("Rate of linear decline of the concentration exponent for PiCT, n ((ug/L)^-1)") # Table 3 AF PiCT: n 0.000263 (8.4% SE)
    cov_crcl_rbase_PiCT <- -0.0016
    label("Linear fractional change in PiCT baseline per mL/min CrCl above 76 (min/mL)") # Table 3 AF PiCT footnote: -0.0016 (CrCl-on-baseline)
    cov_crcl_pow_decline_PiCT <- 0.00293
    label("Linear fractional change in the PiCT exponent-decline rate per mL/min CrCl above 76 (min/mL)") # Table 3 AF PiCT: CrCl-on-exponent 0.00293 (55.6% SE)

    # --- Factor Xa activity (FXa, % of control plasma): inhibitory Emax,
    # FXa = E0 * (1 - Emax * Cc / (EC50 + Cc)) (Methods p. 919; Results p. 924).
    lrbase_FXa <- log(104)
    label("Baseline factor Xa activity E0, percent of control plasma (%)") # Results p. 924: E0 104% (IIV 16.61%)
    lemax_FXa <- log(1.07)
    label("Relative maximum inhibition of factor Xa activity, Emax (fraction)") # Results p. 924: Emax 107%
    lec50_FXa <- log(760)
    label("Concentration giving half-maximal factor Xa inhibition, EC50 (ug/L)") # Results p. 924: EC50 760 ug/L (IIV 5.97%)
    cov_age_rbase_FXa <- fixed(0)
    label("Linear fractional change in factor Xa baseline per year of age above 65; coefficient not published (1/year)") # Results p. 924: age effect stated ('~30% across the age range') but no coefficient reported -- placeholder, see Errata

    # --- Inter-individual variability. All diagonal (PK and each PD endpoint
    # were fit separately; no cross-endpoint covariance). Variances converted
    # from the reported % CV as omega^2 = log(1 + CV^2).
    etalcl ~ 0.1168083 # Table 2 AF: IIV CL/F 35.2% CV -> log(1 + 0.352^2)
    etalvc ~ 0.0305059 # Table 2 AF: IIV V/F 17.6% CV -> log(1 + 0.176^2)
    etalrbase_PT ~ 0.0498144 # Table 3 AF PT: IIV on Base 22.6% CV -> log(1 + 0.226^2)
    etaexp_PT ~ 0.0019517 # Table 3 AF PT: IIV on exponent 4.42% CV -> log(1 + 0.0442^2); applied to full exponent (see model())
    etalrbase_PiCT ~ 0.1934626 # Table 3 AF PiCT: IIV on Base 46.2% CV -> log(1 + 0.462^2)
    etaexp_PiCT ~ 0.0030866 # Table 3 AF PiCT: IIV on exponent 5.56% CV -> log(1 + 0.0556^2); applied to full exponent
    etalrbase_FXa ~ 0.0272155 # Results p. 924: IIV on E0 16.61% CV -> log(1 + 0.1661^2)
    etalec50_FXa ~ 0.0035578 # Results p. 924: IIV on EC50 5.97% CV -> log(1 + 0.0597^2)

    # --- Residual error (proportional, % CV reported as the SD fraction).
    propSd <- 0.479
    label("Proportional residual SD on rivaroxaban concentration (fraction)") # Table 2 AF: CV residual error 47.9% (6.2% SE)
    propSd_PT <- 0.129
    label("Proportional residual SD on prothrombin time (fraction)") # Table 3 AF PT: CV residual error 12.9% (18.4% SE)
    propSd_PiCT <- 0.221
    label("Proportional residual SD on prothrombinase-induced clotting time (fraction)") # Table 3 AF PiCT: CV residual error 22.1% (21.6% SE)
    propSd_FXa <- 0.1005
    label("Proportional residual SD on factor Xa activity (fraction)") # Results p. 924: residual variability 10.05%
  })

  model({
    # Pharmacokinetics. Covariates enter CL/F and V/F as centred linear terms
    # (Table 2 footnote form, AF cohort: age 65, serum creatinine 1.05, LBM 56).
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) *
      (1 + cov_age_cl * (AGE - 65) + cov_creat_cl * (CREAT - 1.05))
    vc <- exp(lvc + etalvc) *
      (1 + cov_lbm_vc * (LBM - 56) + cov_age_vc * (AGE - 65))
    kel <- cl / vc

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central

    # central in mg, vc in L -> mg/L; x 1000 gives ug/L (= the paper's ug/L Cp).
    Cc <- central / vc * 1000

    # Prothrombin time: PT = Base * (1 - cov_crcl_rbase_PT * (CrCl - 76)) + Slope *
    # Cc^((1 - n_eff * Cc) * exp(eta)), n_eff = n * (1 + cov_crcl_exp *
    # (CrCl - 76)) (Table 3 AF footnote equation). The IIV multiplies the whole
    # exponent, reproducing the Figure 1D spread.
    rbase_PT <- exp(lrbase_PT + etalrbase_PT) *
      (1 + cov_crcl_rbase_PT * (CRCL - 76))
    powEff_PT <- exp(lpow_decline_pt) * (1 + cov_crcl_pow_decline_PT * (CRCL - 76))
    expPT <- (1 - powEff_PT * Cc) * exp(etaexp_PT)
    PT <- rbase_PT + exp(lslope_PT) * Cc^expPT

    # Prothrombinase-induced clotting time: identical structure (Table 3 AF
    # footnote equation for PiCT).
    rbase_PiCT <- exp(lrbase_PiCT + etalrbase_PiCT) *
      (1 + cov_crcl_rbase_PiCT * (CRCL - 76))
    powEff_PiCT <- exp(lpow_decline_pict) *
      (1 + cov_crcl_pow_decline_PiCT * (CRCL - 76))
    expPiCT <- (1 - powEff_PiCT * Cc) * exp(etaexp_PiCT)
    PiCT <- rbase_PiCT + exp(lslope_PiCT) * Cc^expPiCT

    # Factor Xa activity: inhibitory Emax on the baseline E0 (Methods p. 919).
    # The age effect on E0 is stated in the paper but its coefficient is
    # unreported, so cov_age_rbase_FXa is fixed at 0 (see Errata).
    e0_FXa <- exp(lrbase_FXa + etalrbase_FXa) *
      (1 + cov_age_rbase_FXa * (AGE - 65))
    ec50_FXa <- exp(lec50_FXa + etalec50_FXa)
    FXa <- e0_FXa * (1 - exp(lemax_FXa) * Cc / (ec50_FXa + Cc))

    Cc ~ prop(propSd)
    PT ~ prop(propSd_PT)
    PiCT ~ prop(propSd_PiCT)
    FXa ~ prop(propSd_FXa)
  })
}
