Dahmane_2013_tamoxifen <- function() {
  description <- paste(
    "Joint parent + three-metabolite population PK model for oral tamoxifen",
    "and its metabolites N-desmethyltamoxifen (NDTam), 4-hydroxytamoxifen",
    "(4OHTam) and endoxifen in adult women with hormone-sensitive breast",
    "cancer at steady state on 20 mg once or twice daily (Dahmane 2013,",
    "doctoral thesis Chapter V). First-order absorption (ka fixed) into one",
    "shared apparent volume; tamoxifen forms NDTam (k23) and 4OHTam (k24),",
    "and both form endoxifen (k35, k45); each analyte is eliminated by its",
    "own apparent clearance. Covariates: age, CYP3A4 activity (midazolam",
    "metabolic ratio) and low self-reported adherence on tamoxifen CL/F,",
    "CYP3A4 activity on k23, CYP2D6 poor/intermediate phenotype on k24, and",
    "CYP2D6 phenotype and potent/moderate CYP2D6-inhibitor co-medication on",
    "k35."
  )
  reference <- paste(
    "Dahmane EBA. Tamoxifen Pharmacokinetics and Pharmacogenetics in",
    "Endocrine Sensitive Breast Cancer Patients. Doctoral thesis, Universite",
    "de Geneve, 26 November 2013. Chapter V: Dahmane E, Zaman K, Perey L,",
    "Bodmer A, Leyvraz S, Eap CB, Galmiche M, Decosterd LA, Buclin T,",
    "Guidi M, Csajka C. Population pharmacokinetics of tamoxifen and three",
    "of its metabolites in breast cancer patients (in preparation).",
    "doi:10.13097/archive-ouverte/unige:33429."
  )
  vignette <- "Dahmane_2013_tamoxifen"
  units <- list(time = "h", dosing = "mg", concentration = "nmol/L")

  # Dahmane 2013 Section V.3.4: concentrations of all four analytes were
  # converted to nmol/L and fitted with ADVAN5 (first-order transfers between
  # compartments). Each state therefore holds its analyte as an amount in
  # tamoxifen mass equivalents (mg of tamoxifen base carrying the same number
  # of moles), so a first-order transfer conserves moles and one molar mass
  # converts every state to nmol/L.
  paper_specific_parameters <- c(
    "cov_conmed_cyp2d6_inh_mod_k_endox_form_ndmtam",
    "cov_conmed_cyp2d6_inh_strong_k_endox_form_ndmtam"
  )

  compartmentData <- list(
    depot = list(analyte = "tamoxifen", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tamoxifen", units = "mg", specimen = "plasma", verified = TRUE),
    central_ndmtam = list(
      analyte = "N-desmethyltamoxifen",
      units = "mg (tamoxifen mass equivalents)",
      specimen = "plasma",
      verified = TRUE
    ),
    central_ohtam = list(
      analyte = "4-hydroxytamoxifen",
      units = "mg (tamoxifen mass equivalents)",
      specimen = "plasma",
      verified = TRUE
    ),
    central_endox = list(
      analyte = "endoxifen",
      units = "mg (tamoxifen mass equivalents)",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear median-normalised effect on tamoxifen CL/F, (1 + cov_age_cl * (AGE - 50) / 50); 50 years is the cohort median (Dahmane 2013 Table 1, Chapter V).",
      source_name = "Age"
    ),
    CYP3A4 = list(
      description = "CYP3A4/5 phenotype as the midazolam metabolic ratio (1'-hydroxymidazolam / midazolam plasma concentration 30 min after a 0.075 mg oral midazolam probe)",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "One-time probe measurement per subject (Dahmane 2013 Section V.3.3.3). Higher ratio = higher CYP3A4/5 activity. Linear median-normalised effects on tamoxifen CL/F and on k23, (1 + e * (CYP3A4 - 4.81) / 4.81); 4.81 is the cohort median (Table 1, range 0.37-17). The midazolam probe does not separate CYP3A4 from CYP3A5.",
      source_name = "MR"
    ),
    ADHERENCE_LE80 = list(
      description = "Low self-reported adherence indicator: 1 = self-reported tamoxifen intake <= 80% at the visit, 0 = > 80%",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (self-reported adherence above 80%)",
      notes = "Time-varying: recorded at each visit through a semi-quantitative drug-intake-frequency questionnaire (Dahmane 2013 Section V.3.1; Table 1 shows the >95%, 80-95% and 60-80% bins per visit). Proportional increase of 9% in tamoxifen CL/F when = 1 (Section V.4.2.2: 'A 9% increased CLTam/F was associated with lower compliance (<= 80%)').",
      source_name = "Compliance"
    ),
    CYP2D6_PM = list(
      description = "CYP2D6 poor-metabolizer indicator (activity score 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0; with CYP2D6_IM = 0 the reference is the pooled extensive + ultrarapid group",
      notes = "Genotype-predicted phenotype (alleles *3, *4, *5, *6 and the *XN duplication; *4/*XN scored by the dextromethorphan test), Dahmane 2013 Section V.3.3.1. Enters k24 pooled with CYP2D6_IM (-26%) and k35 on its own (-96%). Ultrarapid metabolizers are in the reference group for both (Section V.4.2.2).",
      source_name = "CYP2D6 activity score = 0"
    ),
    CYP2D6_IM = list(
      description = "CYP2D6 intermediate-metabolizer indicator (activity score 1)",
      units = "(binary)",
      type = "binary",
      reference_category = "0; with CYP2D6_PM = 0 the reference is the pooled extensive + ultrarapid group",
      notes = "Genotype-predicted phenotype (Dahmane 2013 Section V.3.3.1). Enters k24 pooled with CYP2D6_PM (-26%) and k35 on its own (-56%).",
      source_name = "CYP2D6 activity score = 1"
    ),
    CONMED_CYP2D6_INH_STRONG = list(
      description = "Co-medication with a potent CYP2D6 inhibitor",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no CYP2D6 inhibitor, or a weak/null one)",
      notes = "Potent inhibitors in the cohort: paroxetine (n = 2) and fluoxetine (n = 1) (Dahmane 2013 Table 1). Inhibitor strength coded 3 = strong, 2 = moderate, 1 = weak, 0 = null (Section V.3.4.3); weak inhibitors (venlafaxine, risperidone) share the reference with null. Effect on k35: -85%.",
      source_name = "CYP2D6 inhibitor score = 3"
    ),
    CONMED_CYP2D6_INH_MOD = list(
      description = "Co-medication with a moderate CYP2D6 inhibitor",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no CYP2D6 inhibitor, or a weak/null one)",
      notes = "Moderate inhibitors in the cohort: citalopram/escitalopram (n = 6) and sertraline (n = 1) (Dahmane 2013 Table 1). Effect on k35: -41%.",
      source_name = "CYP2D6 inhibitor score = 2"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Significant on k35 in univariate and multivariate screening (Dahmane 2013 Section V.4.2.2) but not part of the final covariate model listed in the same section and Table 2."
    ),
    MENOPAUSE = list(
      description = "Menopausal status",
      units = "(binary)",
      type = "binary",
      notes = "Significant on tamoxifen CL/F in univariate analysis only; dropped as correlated with age (Section V.4.2.2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 97,
    n_studies = 1,
    n_observations = 457,
    age_range = "32-78 years (median 50)",
    weight_range = "47-116 kg (median 65)",
    sex_female_pct = 99,
    race_ethnicity = "94 Caucasian, 2 North African, 1 Indian",
    disease_state = "Hormone-sensitive breast cancer on adjuvant tamoxifen for at least 4 months",
    dose_range = "20 mg once daily at baseline, then 20 mg twice daily for up to 4 months",
    regions = "Switzerland (Lausanne, Geneva, Morges; ClinicalTrials.gov NCT00963209)",
    cyp2d6_phenotype = "PM 4, IM 30, EM 60, UM 3 (genotype-predicted)",
    sampling = "Sparse, at random times after the last dose: twice at baseline (inclusion and day 0) and at days 30, 90 and 120 after the dose increase",
    notes = paste(
      "Dahmane 2013 Chapter V Table 1 and Section V.4.1. Table 1 prints the",
      "sex split as '97/1'; Chapter VI (same trial) reports one male patient.",
      "Two patients with inconsistent concentration changes were removed",
      "from the population analysis (Section V.4.2.1)."
    )
  )

  ini({
    # Structural parameters, Dahmane 2013 Chapter V Table 2 (final model).
    lka <- fixed(log(0.7))
    label("Absorption rate constant (1/h)") # Table 2 ka = 0.7 1/h (FIX), from the tamoxifen-only model (Section V.4.2.1)
    lcl <- log(5.8)
    label("Apparent total clearance of tamoxifen, CLTam/F (L/h)") # Table 2 CLTam/F = 5.8 L/h, RSE 3%
    lvc <- log(724)
    label("Apparent central volume shared by tamoxifen and its metabolites, V2/F (L)") # Table 2 V2/F = 724 L, RSE 17%
    lk_ndmtam_form <- log(7.07e-3)
    label("Tamoxifen -> NDTam formation rate constant, k23 (1/h)") # Table 2 k23 = 7.07x10^-3 1/h, RSE 14%
    lk_ohtam_form <- log(5.49e-5)
    label("Tamoxifen -> 4OHTam formation rate constant, k24 (1/h)") # Table 2 k24 = 5.49x10^-5 1/h, RSE 36%
    lk_endox_form_ndmtam <- log(2.84e-4)
    label("NDTam -> endoxifen formation rate constant, k35 (1/h)") # Table 2 k35 = 2.84x10^-4 1/h, RSE 70%
    lk_endox_form_ohtam <- log(0.015)
    label("4OHTam -> endoxifen formation rate constant, k45 (1/h)") # Table 2 k45 = 0.015 1/h, RSE 72%
    lcl_ndmtam <- log(3.4)
    label("Apparent clearance of NDTam, CLNDTam/F (L/h)") # Table 2 CLNDTam/F = 3.4 L/h, RSE 19%
    lcl_ohtam <- log(2.9)
    label("Apparent clearance of 4OHTam, CL4OHTam/F (L/h)") # Table 2 CL4OHTam/F = 2.9 L/h, RSE 48%
    lcl_endox <- log(6.2)
    label("Apparent clearance of endoxifen, CLEndoxifen/F (L/h)") # Table 2 CLEndoxifen/F = 6.2 L/h, RSE 85%

    # Covariate effects. Linear median-normalised form theta * (1 + b * (X - MX) / MX)
    # for continuous covariates and theta * (1 + b * I) for indicators
    # (Section V.3.4.3). Table 2 prints magnitudes; the signs follow the
    # direction stated in Section V.4.2.2 and the abstract.
    cov_age_cl <- -0.5
    label("Linear median-normalised effect of age on tamoxifen CL/F (unitless)") # Table 2 CLTam/F 'Age' = 0.5, RSE 26%; CL/F decreases with age (Section V.4.2.2)
    cov_cyp3a4_cl <- 0.16
    label("Linear median-normalised effect of the midazolam metabolic ratio on tamoxifen CL/F (unitless)") # Table 2 CLTam/F 'MR' = 0.16, RSE 41%; CL/F increases with MR
    cov_adherence_le80_cl <- 0.09
    label("Proportional increase in tamoxifen CL/F with self-reported adherence <= 80% (unitless)") # Table 2 CLTam/F 'Compliance' = 0.09, RSE 43%
    cov_cyp3a4_k_ndmtam_form <- 0.07
    label("Linear median-normalised effect of the midazolam metabolic ratio on k23 (unitless)") # Table 2 k23 'MR' = 0.07, RSE 38%
    cov_cyp2d6_pmim_k_ohtam_form <- -0.26
    label("Proportional change in k24 for CYP2D6 poor or intermediate metabolizers (unitless)") # Table 2 k24 'CYP2D6 PM/IM' = 0.26, RSE 17%; 26% lower (abstract)
    cov_cyp2d6_pm_k_endox_form_ndmtam <- -0.96
    label("Proportional change in k35 for CYP2D6 poor metabolizers (unitless)") # Table 2 k35 'CYP2D6PM' = 0.96, RSE 4%; 96% lower (abstract)
    cov_cyp2d6_im_k_endox_form_ndmtam <- -0.56
    label("Proportional change in k35 for CYP2D6 intermediate metabolizers (unitless)") # Table 2 k35 'CYP2D6 IM' = 0.56, RSE 12%; 56% lower (abstract)
    cov_conmed_cyp2d6_inh_strong_k_endox_form_ndmtam <- -0.85
    label("Proportional change in k35 with a potent CYP2D6 inhibitor (unitless)") # Table 2 k35 'potent 2D6 inhibitor' = 0.85, RSE 12%; 85% lower (abstract)
    cov_conmed_cyp2d6_inh_mod_k_endox_form_ndmtam <- -0.41
    label("Proportional change in k35 with a moderate CYP2D6 inhibitor (unitless)") # Table 2 k35 'moderate 2D6 inhibitor' = 0.41, RSE 30%; 41% lower (abstract)

    # IIV, exponential (Section V.3.4.2). Table 2 reports IIV as CV%; no CV
    # definition is printed, so omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.25^2) # Table 2 IIV CLTam/F = 25%
    etalk_ndmtam_form ~ log(1 + 0.16^2) # Table 2 IIV k23 = 16%
    etalk_ohtam_form + etalk_endox_form_ndmtam ~ c(
      log(1 + 0.26^2),
      0.51 * sqrt(log(1 + 0.26^2) * log(1 + 0.59^2)),
      log(1 + 0.59^2)
    ) # Table 2 IIV k24 = 26%, IIV k35 = 59%, correlation rho(k24, k35) = 51%

    # Proportional residual error per analyte (Table 2 sigma rows, CV%). The
    # source also estimated residual correlations Tam-NDTam (87%) and
    # 4OHTam-endoxifen (75%), which nlmixr2 residual models cannot carry.
    propSd <- 0.17
    label("Proportional residual SD, tamoxifen (fraction)") # Table 2 sigma Tam = 17%
    propSd_ndmtam <- 0.17
    label("Proportional residual SD, NDTam (fraction)") # Table 2 sigma NDTam = 17%
    propSd_ohtam <- 0.18
    label("Proportional residual SD, 4OHTam (fraction)") # Table 2 sigma 4OHTam = 18%
    propSd_endox <- 0.19
    label("Proportional residual SD, endoxifen (fraction)") # Table 2 sigma Endoxifen = 19%
  })
  model({
    # Cohort medians used to centre the continuous covariates (Table 1).
    age_ref <- 50
    mr_ref <- 4.81

    ka <- exp(lka)
    cl <- exp(lcl + etalcl) *
      (1 + cov_age_cl * (AGE - age_ref) / age_ref) *
      (1 + cov_cyp3a4_cl * (CYP3A4 - mr_ref) / mr_ref) *
      (1 + cov_adherence_le80_cl * ADHERENCE_LE80)
    vc <- exp(lvc)
    k_ndmtam_form <- exp(lk_ndmtam_form + etalk_ndmtam_form) *
      (1 + cov_cyp3a4_k_ndmtam_form * (CYP3A4 - mr_ref) / mr_ref)
    k_ohtam_form <- exp(lk_ohtam_form + etalk_ohtam_form) *
      (1 + cov_cyp2d6_pmim_k_ohtam_form * (CYP2D6_PM + CYP2D6_IM))
    # Phenotype and inhibitor effects on k35 combined multiplicatively.
    k_endox_form_ndmtam <- exp(lk_endox_form_ndmtam + etalk_endox_form_ndmtam) *
      (1 + cov_cyp2d6_pm_k_endox_form_ndmtam * CYP2D6_PM + cov_cyp2d6_im_k_endox_form_ndmtam * CYP2D6_IM) *
      (1 + cov_conmed_cyp2d6_inh_strong_k_endox_form_ndmtam * CONMED_CYP2D6_INH_STRONG +
        cov_conmed_cyp2d6_inh_mod_k_endox_form_ndmtam * CONMED_CYP2D6_INH_MOD)
    k_endox_form_ohtam <- exp(lk_endox_form_ohtam)
    cl_ndmtam <- exp(lcl_ndmtam)
    cl_ohtam <- exp(lcl_ohtam)
    cl_endox <- exp(lcl_endox)

    # One apparent volume for all four analytes (Section V.4.2.1).
    vc_ndmtam <- vc
    vc_ohtam <- vc
    vc_endox <- vc

    # Each analyte leaves its compartment at its own apparent clearance; the
    # formation fluxes feed the product without being subtracted from the
    # donor, so CLTam/F, CLNDTam/F and CL4OHTam/F are each the analyte's
    # total apparent clearance. This equals an ADVAN5 system with K20 = CL/V -
    # K23 - K24, K30 = CL3/V - K35 and K40 = CL4/V - K45 (K40 is then
    # negative at the typical values, which a linear system tolerates). It is
    # the reading under which the model reproduces the cohort's observed
    # steady-state concentrations; adding k23 + k24 to CL/V halves the
    # predicted tamoxifen level (see the vignette).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl / vc * central
    d/dt(central_ndmtam) <- k_ndmtam_form * central - cl_ndmtam / vc_ndmtam * central_ndmtam
    d/dt(central_ohtam) <- k_ohtam_form * central - cl_ohtam / vc_ohtam * central_ohtam
    d/dt(central_endox) <- k_endox_form_ndmtam * central_ndmtam + k_endox_form_ohtam * central_ohtam -
      cl_endox / vc_endox * central_endox

    # mg of tamoxifen-equivalents per L -> nmol/L with the tamoxifen base
    # molar mass, C26H29NO = 371.52 g/mol.
    mw_tam <- 371.52
    Cc <- central / vc * 1e6 / mw_tam
    Cc_ndmtam <- central_ndmtam / vc_ndmtam * 1e6 / mw_tam
    Cc_ohtam <- central_ohtam / vc_ohtam * 1e6 / mw_tam
    Cc_endox <- central_endox / vc_endox * 1e6 / mw_tam

    Cc ~ prop(propSd)
    Cc_ndmtam ~ prop(propSd_ndmtam)
    Cc_ohtam ~ prop(propSd_ohtam)
    Cc_endox ~ prop(propSd_endox)
  })
}
