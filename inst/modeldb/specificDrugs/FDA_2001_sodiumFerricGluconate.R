FDA_2001_sodiumFerricGluconate <- function() {
  description <- "Four-compartment population PK model of iron after intravenous sodium ferric gluconate complex (Ferrlecit) in healthy iron-deficient adults: drug-bound iron in serum cleared linearly into the reticuloendothelial system (RES), Michaelis-Menten release from the RES to transferrin, and linear transfer from transferrin to a storage pool; drug-bound iron and transferrin-bound iron fitted simultaneously (FDA NDA 20-955/S-003, 2001)"
  reference <- paste(
    "U.S. Food and Drug Administration. NDA 20-955/S-003 (Ferrlecit, sodium ferric gluconate complex in sucrose injection)",
    "Clinical Pharmacology and Biopharmaceutics Review (S. I. Al-Fayoumi, reviewer; S. Doddapaneni, team leader; signed January 31, 2001;",
    "approval date February 2, 2001), Table 1, and Attachment 1 (sponsor report 'R&D Ferrlecit Pharmacokinetic Modeling Report',",
    "Protocol FER9801, H. Kimko, December 11, 2000), Table 2 and Figure 1.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2001/020955_S003_FERRLECIT_AP.pdf.",
    "Study FER9801 is published as Seligman PA, Dahl NV, Strobos J, Kimko HC, et al. Single-dose pharmacokinetics of sodium ferric",
    "gluconate complex in iron-deficient subjects. Pharmacotherapy 2004;24(5):574-583."
  )
  vignette <- "FDA_2001_sodiumFerricGluconate"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "central"

  # The RES, transferrin-bound iron and iron-storage pools are the
  # physiological compartments of the sponsor's Figure 1 iron-movement model;
  # none has a canonical name in the compartment register.
  paper_specific_compartments <- c("res", "transferrin", "storage")

  compartmentData <- list(
    central = list(
      analyte = "sodium ferric gluconate complex (drug-bound iron)",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    res = list(
      analyte = "iron released from sodium ferric gluconate complex",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    transferrin = list(
      analyte = "transferrin-bound iron derived from the dose",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    storage = list(
      analyte = "stored iron derived from the dose (red blood cells, ferritin)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened by stepwise forward/backward search (Wings for NONMEM autocovariate, FO); not retained (Attachment 1, Section 4.3). Range about 20-45 years (Attachment 1, Figure 2).",
      source_name = "age"
    ),
    SEXF = list(
      description = "Biological sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened, not retained (Attachment 1, Section 4.3). The source coding of the sex column is not stated.",
      source_name = "sex"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained (Attachment 1, Section 4.3). Range about 60-90 kg (Attachment 1, Figure 2).",
      source_name = "wt"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained (Attachment 1, Section 4.3). Range about 160-185 cm (Attachment 1, Figure 2).",
      source_name = "ht"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained (Attachment 1, Section 4.3). Range about 20-32 kg/m^2 (Attachment 1, Figure 2).",
      source_name = "BMI"
    ),
    FERRITIN_BL = list(
      description = "Baseline serum ferritin",
      units = "ug/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained (Attachment 1, Section 4.3). Range about 0-120 (units not printed; Attachment 1, Figure 2).",
      source_name = "Ferrit"
    ),
    BUN = list(
      description = "Blood urea nitrogen",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained (Attachment 1, Section 4.3). Range about 6-14 (units not printed; Attachment 1, Figure 2).",
      source_name = "BUN"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained (Attachment 1, Section 4.3). Range about 3.1-4.1 g/dL, i.e. 31-41 g/L (Attachment 1, Figure 2).",
      source_name = "Alb"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 14L,
    n_studies = 1L,
    age_range = "about 20-45 years (Attachment 1, Figure 2 histogram)",
    weight_range = "about 60-90 kg (Attachment 1, Figure 2 histogram)",
    sex_female_pct = NA_real_,
    disease_state = "Healthy iron-deficient adult volunteers",
    dose_range = "Single IV infusions of 62.5 mg (over 30 or 4 min) or 125 mg (over 60 or 7 min) of iron; each subject received one slow (A or B) and, after re-randomization, one rapid (C or D) regimen",
    regions = "United States (single centre)",
    notes = "Study FER9801, open-label randomized dose-ranging study; 14 male and female volunteers enrolled and completed (Attachment 1, Section 3.1). One occasion of subject 4 (Regimen C) was excluded as erratic (Section 3.2). Sex histogram (Figure 2) shows about 43% and 57% in the two categories, coding not stated. Sampling through 72 h after the end of infusion."
  )

  ini({
    lcl <- log(3.76); label("Iron delivery clearance from drug-bound iron in serum to the RES, CL1 (L/h)") # Table 1 (review p. 5) and Attachment 1 Table 2: CL1 = 3.76 (SE 8.0%)
    lvc <- log(6.30); label("Volume of distribution of drug-bound iron in serum, V1 (L)") # Table 1: V1 = 6.30 (SE 3.6%)
    lvmax <- log(9.11); label("Maximum iron delivery rate from the RES to transferrin, Vmax (mg/h)") # Table 1: Vmax = 9.11 (SE 18.4%)
    lkm <- log(3.85); label("RES iron concentration at half of Vmax, Km (mg/L)") # Table 1: Km = 3.85 (SE 35.8%)
    lv_res <- log(14.6); label("Volume of distribution of the RES, VRES (L)") # Table 1: VRES = 14.6 (SE 23.2%)
    lcl_transferrin <- log(1.84); label("Iron delivery clearance from transferrin to storage, CLT (L/h)") # Table 1: CLT = 1.84 (SE 13.4%)
    lcl_storage <- fixed(log(0.000001)); label("Iron delivery from storage to the RES, CLS (L/h)") # Table 1: CLS = 0.000001 fixed; Attachment 1 Discussion: fixed to 1e-6 to keep the recycling path and avoid numerical problems
    lv_transferrin <- log(3.04); label("Volume of distribution of transferrin-bound iron, VTBI (L)") # Table 1: VTBI = 3.04 (SE 20.4%)
    lrbase <- log(0.78); label("Baseline (endogenous) transferrin-bound iron concentration, TBI0 (mg/L)") # Table 1: TBI0 = 0.78 (SE 11.0%)

    # IIV: theta_i = theta * exp(eta_i) (Attachment 1, Section 3.3.3.1); the
    # printed CV% is converted with omega^2 = log(1 + CV^2).
    etalcl ~ 0.0862 # Table 1: cvCL1 = 30%; log(1 + 0.30^2) = 0.0862
    etalcl_transferrin ~ 0.1156 # Table 1: cvCLT = 35%; log(1 + 0.35^2) = 0.1156
    etalv_transferrin ~ 0.0285 # Table 1: cvVTBI = 17%; log(1 + 0.17^2) = 0.0285
    etalrbase ~ 0.1484 # Table 1: CvTBI0 = 40%; log(1 + 0.40^2) = 0.1484

    addSd <- 0.60; label("Additive residual error for drug-bound iron (mg/L)") # Table 1: Dadd = 0.60 (SE 15.2%)
    propSd <- 0.21; label("Proportional residual error for drug-bound iron (fraction)") # Table 1: Dpro = 21% (SE 9.8%)
    addSd_Ctbi <- 0.34; label("Additive residual error for transferrin-bound iron (mg/L)") # Table 1: Tadd = 0.34 (SE 6.3%)
  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    vmax <- exp(lvmax)
    km <- exp(lkm)
    v_res <- exp(lv_res)
    cl_transferrin <- exp(lcl_transferrin + etalcl_transferrin)
    cl_storage <- exp(lcl_storage)
    v_transferrin <- exp(lv_transferrin + etalv_transferrin)
    rbase <- exp(lrbase + etalrbase)

    c_res <- res / v_res
    c_transferrin <- transferrin / v_transferrin

    # The states carry dose-derived iron only; endogenous transferrin-bound
    # iron enters the observation as the additive baseline rbase (TBI0). The
    # storage volume was not estimated (Attachment 1, Section 4.1), so the
    # negligible storage-to-RES return is written per unit storage amount.
    d/dt(central) <- -cl / vc * central
    d/dt(res) <- cl / vc * central - vmax * c_res / (km + c_res) + cl_storage * storage
    d/dt(transferrin) <- vmax * c_res / (km + c_res) - cl_transferrin * c_transferrin
    d/dt(storage) <- cl_transferrin * c_transferrin - cl_storage * storage

    Cc <- central / vc
    Ctbi <- rbase + c_transferrin

    Cc ~ add(addSd) + prop(propSd)
    Ctbi ~ add(addSd_Ctbi)
  })
}
