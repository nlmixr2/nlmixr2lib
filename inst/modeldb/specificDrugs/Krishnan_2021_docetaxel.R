Krishnan_2021_docetaxel <- function() {
  description <- paste(
    "Tumor growth inhibition (TGI) model of individual target-lesion longest",
    "diameters in HER2-negative metastatic breast cancer treated with docetaxel",
    "100 mg/m^2 every 3 weeks (Krishnan 2021, docetaxel arm of AVADO). Each",
    "lesion grows exponentially at an organ-specific rate kgrow and shrinks in",
    "proportion to the docetaxel amount in a K-PD compartment, with an",
    "organ-specific kill rate kkill attenuated by a resistance term exp(-res*t)",
    "shared by all organs. The baseline diameter is organ-specific, with a",
    "between-patient eta shared by all lesions of a patient and a lesion-level",
    "eta (nested on LESION) whose variance is larger for 'other' sites. Lesion",
    "organ enters through the LESION_SITE_* indicators of each record (all zero",
    "= other sites). The observation tumor_size is the diameter of the lesion",
    "the record belongs to.",
    sep = " "
  )
  reference <- paste(
    "Krishnan SM, Friberg LE, Bruno R, Beyer U, Jin JY, Karlsson MO.",
    "Tumor growth inhibition modeling of individual lesion dynamics and",
    "interorgan variability in HER2-negative breast cancer patients treated",
    "with docetaxel. CPT Pharmacometrics Syst Pharmacol. 2021;10(5):511-521.",
    "doi:10.1002/psp4.12629.",
    "Final parameter estimates are in Table 2; the NONMEM control stream of the",
    "final lesion model is in the Supporting Information.",
    sep = " "
  )
  vignette <- "Krishnan_2021_docetaxel"

  units <- list(
    time = "week",
    dosing = "mg",
    concentration = "mm (the observable tumor_size is the longest diameter of one RECIST target lesion, not a drug concentration)"
  )
  dosing <- "depot_kpd"

  # The integrated, resistance-attenuated K-PD amount is shared by every lesion
  # of a patient; see the model() comment for why this replaces the source
  # stream's one ODE per lesion slot.
  paper_specific_compartments <- c("auc_kpd_resist")
  compartmentData <- list(
    depot_kpd = list(
      analyte = "docetaxel",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    auc_kpd_resist = list(
      analyte = "docetaxel (time integral of the K-PD amount weighted by the resistance term exp(-res*t))",
      units = "mg*week",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    LESION = list(
      description = "Target-lesion identifier within a patient (1, 2, ...), unique across organs within the patient.",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      source_name = "TMSITECD x LESID combination",
      notes = paste(
        "Consumed by the ini() nesting syntax '~ ... | LESION', which gives every lesion its own inter-lesion (ILV) deviation on the baseline diameter on top of the between-patient eta shared by all lesions of the patient.",
        "The source data identify a lesion by the pair (organ code TMSITECD, lesion number LESID 1-5 within the organ); number the lesions of a patient 1, 2, ... across organs.",
        "Not referenced in model(); rxode2 requires an event table to contain at least two distinct LESION values (also when the random effects are zeroed).",
        sep = " "
      )
    ),
    LESION_SITE_LUNG = list(
      description = "Indicator that the record's target lesion is in the lung (1 = lung, 0 = other organ).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (all LESION_SITE_* indicators 0 = 'other sites': adrenal, skin, pelvis, kidneys and other)",
      source_name = "TMSITECD = 1",
      notes = "Constant within a lesion. At most one LESION_SITE_* indicator is 1 on a record. Selects kgrow_lung, kkill shared with mediastinum and other sites, and the lung baseline diameter."
    ),
    LESION_SITE_LIVER = list(
      description = "Indicator that the record's target lesion is in the liver (1 = liver, 0 = other organ).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (all LESION_SITE_* indicators 0 = 'other sites')",
      source_name = "TMSITECD = 2",
      notes = "Constant within a lesion. Liver shares kgrow with breast and kkill with breast and soft tissue (Table 2)."
    ),
    LESION_SITE_LYMPH_NODE = list(
      description = "Indicator that the record's target lesion is in a lymph node (1 = lymph node, 0 = other organ).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (all LESION_SITE_* indicators 0 = 'other sites')",
      source_name = "TMSITECD = 6",
      notes = "Constant within a lesion. Lymph nodes share kgrow with mediastinum and other sites and have their own kkill (Table 2)."
    ),
    LESION_SITE_SOFT_TISSUE = list(
      description = "Indicator that the record's target lesion is in soft tissue (1 = soft tissue, 0 = other organ).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (all LESION_SITE_* indicators 0 = 'other sites')",
      source_name = "TMSITECD = 9",
      notes = "Constant within a lesion. Soft tissue has its own kgrow and shares kkill with liver and breast (Table 2)."
    ),
    LESION_SITE_BREAST = list(
      description = "Indicator that the record's target lesion is in the breast (1 = breast, 0 = other organ).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (all LESION_SITE_* indicators 0 = 'other sites')",
      source_name = "TMSITECD = 14",
      notes = "Constant within a lesion. Breast shares kgrow with liver and kkill with liver and soft tissue (Table 2)."
    ),
    LESION_SITE_MEDIASTINUM = list(
      description = "Indicator that the record's target lesion is in the mediastinum (1 = mediastinum, 0 = other organ).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (all LESION_SITE_* indicators 0 = 'other sites')",
      source_name = "TMSITECD = 19",
      notes = "Constant within a lesion. Mediastinum shares kgrow with lymph nodes and other sites and kkill with lung and other sites (Table 2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 183L,
    n_studies = 1L,
    age_range = "29-83 years",
    age_median = "55 years",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported",
    disease_state = "HER2-negative metastatic breast cancer with at least one measurable target lesion (docetaxel arm of the phase III AVADO trial, NCT00333775)",
    dose_range = "docetaxel 100 mg/m^2 as a 1-h infusion on day 1 of each 3-week cycle until progression or intolerable toxicity",
    regions = "not reported (multinational phase III trial)",
    n_lesions = 586L,
    n_observations = 2045L,
    notes = paste(
      "Krishnan 2021 Methods, Study population: of 241 docetaxel-arm patients, 34 without measurable target lesions at baseline and 24 who received bevacizumab before progression were excluded.",
      "Table 1: median 3 (1-10) lesions and 2 (1-6) metastatic organs per patient; median baseline lesion diameter 34 mm (10-140); median baseline SLD 69 mm (10-308); median tumor follow-up 32 weeks (5-145).",
      "Results, Data: 2045 lesion observations from 586 lesions in 7 metastatic sites; 49% of patients had at least one liver lesion and 46% at least one lymph-node lesion.",
      "Lesions were measured by CT every 9 weeks for the first 36 weeks and every 12 weeks thereafter (RECIST 1.0, up to 10 target lesions per patient).",
      sep = " "
    )
  )

  ini({
    # Table 2 (final lesion model). Time is in weeks. The source control stream
    # codes each rate as THETA/1000, so Table 2 reports the back-scaled values.
    # Organs that 'did not differ statistically' share one estimate (Methods,
    # Lesion model; Results, Lesion model).
    lkgrow_lung <- log(0.00453)
    label("Tumor growth rate constant kGROW, lung (1/week)") # Table 2: kGROW,Lung = 0.00453 (RSE 37%)
    lkgrow_liver <- log(0.00917)
    label("Tumor growth rate constant kGROW, liver and breast (1/week)") # Table 2: kGROW,Liver = kGROW,Breast = 0.00917 (RSE 32%)
    lkgrow_lymph_node <- log(0.00341)
    label("Tumor growth rate constant kGROW, lymph nodes, mediastinum and other sites (1/week)") # Table 2: kGROW,Lymph nodes = kGROW,Mediastinum = kGROW,Other = 0.00341 (RSE 37%)
    lkgrow_soft_tissue <- log(0.00676)
    label("Tumor growth rate constant kGROW, soft tissue (1/week)") # Table 2: kGROW,Soft tissue = 0.00676 (RSE 48%)

    lkkill_lung <- log(0.000742)
    label("Docetaxel tumor kill rate constant kDRUG, lung, mediastinum and other sites (1/(mg*week))") # Table 2: kDRUG,Lung = kDRUG,Mediastinum = kDRUG,Other = 0.000742 (RSE 27%)
    lkkill_liver <- log(0.00123)
    label("Docetaxel tumor kill rate constant kDRUG, liver, breast and soft tissue (1/(mg*week))") # Table 2: kDRUG,Liver = kDRUG,Breast = kDRUG,Soft tissue = 0.00123 (RSE 27%)
    lkkill_lymph_node <- log(0.00101)
    label("Docetaxel tumor kill rate constant kDRUG, lymph nodes (1/(mg*week))") # Table 2: kDRUG,Lymph nodes = 0.00101 (RSE 28%)

    lkdecay_drug_effect <- log(0.126)
    label("Resistance-appearance rate constant lambda, all organs (1/week)") # Table 2: lambda = 0.126 /week (RSE 26%)

    lrbase_lung <- log(19.1)
    label("Typical baseline lesion diameter LD0, lung (mm)") # Table 2: LD0,Lung = 19.1 mm (RSE 14%)
    lrbase_liver <- log(24.2)
    label("Typical baseline lesion diameter LD0, liver (mm)") # Table 2: LD0,Liver = 24.2 mm (RSE 11%)
    lrbase_lymph_node <- log(20.4)
    label("Typical baseline lesion diameter LD0, lymph nodes (mm)") # Table 2: LD0,Lymph nodes = 20.4 mm (RSE 11%)
    lrbase_soft_tissue <- log(44.0)
    label("Typical baseline lesion diameter LD0, soft tissue (mm)") # Table 2: LD0,Soft tissue = 44.0 mm (RSE 33%)
    lrbase_breast <- log(41.9)
    label("Typical baseline lesion diameter LD0, breast (mm)") # Table 2: LD0,Breast = 41.9 mm (RSE 24%)
    lrbase_mediastinum <- log(23.0)
    label("Typical baseline lesion diameter LD0, mediastinum (mm)") # Table 2: LD0,Mediastinum = 23.0 mm (RSE 25%)
    lrbase_other <- log(28.8)
    label("Typical baseline lesion diameter LD0, other sites (mm)") # Table 2: LD0,Other = 28.8 mm (RSE 31%)

    lkel <- log(0.576)
    label("Docetaxel elimination rate constant kKPD of the K-PD model (1/week)") # Table 2: kKPD = 0.576 /week (RSE 34%)

    # Between-patient variability, shared by all organs and lesions of a patient
    # (Equations 3-4). Table 2 reports CV% = 100*sqrt(omega^2): the $OMEGA
    # values of the Supporting Information control stream (1.84, 0.39, 0.186,
    # 0.102, 0.385) are sqrt-consistent with the Table 2 CVs (136, 62, 43, 32,
    # 62%), not with sqrt(exp(omega^2) - 1). Variances below are (CV/100)^2.
    etalkgrow ~ 1.8225 # Table 2: IIV kGROW 135% CV (RSE 15%); 1.35^2
    etalkkill ~ 0.1849 # Table 2: IIV kDRUG 43% CV (RSE 19%); 0.43^2
    etalkdecay_drug_effect ~ 0.3969 # Table 2: IIV lambda 63% CV (RSE 16%); 0.63^2
    etalrbase ~ 0.0961 # Table 2: IIV LD0 31% CV (RSE 14%); 0.31^2
    etalkel ~ 0.3844 # Table 2: IIV kKPD 62% CV (RSE 16%); 0.62^2

    # Inter-lesion variability on the baseline diameter: one draw per lesion
    # (kappa in Equation 3). Common variance for every organ except 'other
    # sites' (Methods: 'common variance magnitude regardless of the lesion
    # number'; Results: 41% CV, 67% CV for other sites).
    etalrbase_lesion ~ 0.16 | LESION # Table 2: ILV LD0 40% CV (RSE 9%), all organs except other sites; 0.40^2
    etalrbase_lesion_other ~ 0.4489 | LESION # Table 2: ILV LD0,Other 67% CV (RSE 16%); 0.67^2

    # Residual error: Table 2 footnote 'Additive residual error model on log
    # transformed data'; control stream Y = IPRED + W*EPS(1) with W = THETA(12)
    # and $SIGMA 1 FIX, so 0.205 is the SD on the log scale.
    expSd <- 0.205
    label("Additive residual error SD on log(lesion diameter) (unitless)") # Table 2: RUV = 20.5% (RSE 4%)
  })

  model({
    # 1. Organ of the record's lesion. All six indicators 0 = 'other sites'.
    site_other <- 1 - LESION_SITE_LUNG - LESION_SITE_LIVER -
      LESION_SITE_LYMPH_NODE - LESION_SITE_SOFT_TISSUE -
      LESION_SITE_BREAST - LESION_SITE_MEDIASTINUM

    # 2. Organ-specific typical values (Table 2 sharing pattern; control stream
    #    TKG5 = TKG2, TKG6 = TKG7 = TKG3, TDR4 = TDR5 = TDR2, TDR6 = TDR7 = TDR1).
    lkgrow_site <- lkgrow_lung * LESION_SITE_LUNG +
      lkgrow_liver * (LESION_SITE_LIVER + LESION_SITE_BREAST) +
      lkgrow_lymph_node * (LESION_SITE_LYMPH_NODE + LESION_SITE_MEDIASTINUM + site_other) +
      lkgrow_soft_tissue * LESION_SITE_SOFT_TISSUE
    lkkill_site <- lkkill_lung * (LESION_SITE_LUNG + LESION_SITE_MEDIASTINUM + site_other) +
      lkkill_liver * (LESION_SITE_LIVER + LESION_SITE_BREAST + LESION_SITE_SOFT_TISSUE) +
      lkkill_lymph_node * LESION_SITE_LYMPH_NODE
    lrbase_site <- lrbase_lung * LESION_SITE_LUNG +
      lrbase_liver * LESION_SITE_LIVER +
      lrbase_lymph_node * LESION_SITE_LYMPH_NODE +
      lrbase_soft_tissue * LESION_SITE_SOFT_TISSUE +
      lrbase_breast * LESION_SITE_BREAST +
      lrbase_mediastinum * LESION_SITE_MEDIASTINUM +
      lrbase_other * site_other

    # 3. Individual parameters. kgrow, kkill and res carry only the patient
    #    eta (no inter-lesion variability); the baseline diameter adds the
    #    lesion-level eta, whose variance depends on the organ.
    kgrow <- exp(lkgrow_site + etalkgrow)
    kkill <- exp(lkkill_site + etalkkill)
    kdecay_drug_effect <- exp(lkdecay_drug_effect + etalkdecay_drug_effect)
    kel <- exp(lkel + etalkel)
    rbase <- exp(lrbase_site + etalrbase +
      etalrbase_lesion * (1 - site_other) + etalrbase_lesion_other * site_other)

    # 4. K-PD model (Equation 2): the dose (100 mg/m^2 x BSA, in mg) is a bolus
    #    into depot_kpd and decays at kKPD.
    d/dt(depot_kpd) <- -kel * depot_kpd

    # Equation 1, per lesion: dLD/dt = (kgrow - kkill * docetaxel(t) * exp(-res*t)) * LD.
    # It is linear in LD and kgrow, kkill and res are the same for every lesion
    # of a patient within an organ, so its exact solution is
    #   LD(t) = LD0 * exp(kgrow * t - kkill * integral_0^t docetaxel(s) * exp(-res*s) ds).
    # The integral does not depend on the lesion, so one shared state replaces
    # the source stream's 29 lesion-slot ODEs (one per organ x lesion number)
    # without approximation. Time zero is the first docetaxel dose.
    d/dt(auc_kpd_resist) <- depot_kpd * exp(-kdecay_drug_effect * t)

    # 5. Observation: diameter of the record's lesion; additive error on the
    #    log scale.
    tumor_size <- rbase * exp(kgrow * t - kkill * auc_kpd_resist)
    tumor_size ~ lnorm(expSd)
  })
}
