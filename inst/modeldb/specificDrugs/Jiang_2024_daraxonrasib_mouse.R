Jiang_2024_daraxonrasib_mouse <- function() {
  description <- paste(
    "Preclinical (mouse; NCI-H441 KRAS G12V NSCLC xenograft).",
    "Blood PK, tumour PK and tumour DUSP6 mRNA PD model for the RAS(ON)",
    "multi-selective inhibitor daraxonrasib (RMC-6236) after oral dosing",
    "(Jiang 2024, Supplementary Methods 'Mouse PK/PD Model').",
    "One-compartment whole-blood PK with first-order absorption and",
    "elimination (apparent CL/F and V/F per kg). The unbound plasma",
    "concentration fu * Cc / B:P, with a concentration-dependent",
    "blood:plasma ratio B:P = B:P0 - Imax * Cc / (IC50 + Cc), drives a",
    "total tumour-tissue concentration with first-order uptake and removal.",
    "Tumour DUSP6 mRNA (percent of vehicle control) follows an indirect",
    "response model with inhibition of its zero-order production by the",
    "tumour concentration (Imax fixed at 1).",
    "Typical-value model fitted in Phoenix WinNonlin to mean profiles; no",
    "between-animal variability or residual error reported."
  )
  reference <- paste(
    "Jiang J, Jiang L, Maldonato BJ, Wang Y, Holderfield M, Aronchik I, et al.",
    "Translational and therapeutic evaluation of RAS-GTP inhibition by RMC-6236",
    "in RAS-driven cancers. Cancer Discov. 2024;14(6):994-1017.",
    "doi:10.1158/2159-8290.CD-24-0027.",
    "Equations from the Supplementary Methods ('PK/PD/Efficacy Modeling');",
    "parameter estimates from the Supplementary Table workbook",
    "'Modeling Parameter Estimates' / 'PKPDTGI Model Estimates'.",
    "Correction: Cancer Discov. 2025 (PMC12498095; Fig. 3A labels and cell-panel",
    "assay text only, no change to the model)."
  )
  vignette <- "Jiang_2024_daraxonrasib"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "nmol/L"
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "daraxonrasib",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "daraxonrasib",
      units = "mg/kg",
      specimen = "whole blood",
      verified = TRUE
    ),
    tumor_tissue = list(
      analyte = "daraxonrasib",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    dusp6 = list(
      analyte = "DUSP6 mRNA (percent of vehicle control)",
      units = "%",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (female immunodeficient, NCI-H441 subcutaneous xenograft)",
    n_subjects = NA_integer_,
    n_studies = 2L,
    sex_female_pct = 100,
    disease_state = "subcutaneous NCI-H441 (KRAS G12V/WT, NSCLC) cell-line-derived xenograft",
    dose_range = "10, 25, 40 and 50 mg/kg oral, single dose or once daily for 10 days",
    regions = "preclinical (Revolution Medicines and contract research facilities)",
    notes = paste(
      "Mean profiles of sparse data (n = 3 mice per time point) were fitted.",
      "Model development: single and 10-day repeat once-daily doses of 25 and",
      "40 mg/kg (study 8); validation: single doses of 10, 25 and 50 mg/kg",
      "(study 6). Both datasets are tabulated in the deposited modelling",
      "dataset workbook (Supplementary Table S9 data)."
    )
  )

  ini({
    lka <- log(0.64831638); label("First-order absorption rate constant Ka (1/h)") # Supplementary Table, 'Modeling Parameter Estimates', NCI-H441 PKPD: Ka = 0.6483 1/h (CV 25.7%)
    lvc <- log(10.199248); label("Apparent volume of distribution V/F per kg; the table prints L (L/kg)") # Supplementary Table, NCI-H441 PKPD: V/F = 10.20 (CV 14.6%)
    lcl <- log(2.9107614); label("Apparent clearance CL/F per kg; the table prints L/h (L/h/kg)") # Supplementary Table, NCI-H441 PKPD: CL/F = 2.911 (CV 9.9%)

    fu <- fixed(0.011); label("Fraction unbound in mouse plasma (fraction)") # Supplementary Methods: fu = 0.011 (98.9% bound in mice)
    bpr0 <- fixed(5.5); label("Blood:plasma ratio at zero concentration B:P0 (unitless)") # Supplementary Methods, Mouse PK/PD Model: BP = 5.5 - ((5.2*C)/(1819+C)); 'In vitro Mouse BP Fitting' E0 = 5.524
    imax_bpr <- fixed(5.2); label("Maximal decrease of the blood:plasma ratio Imax (unitless)") # Supplementary Methods equation; 'In vitro Mouse BP Fitting' Imax = 5.199
    ic50_bpr <- fixed(1819); label("Blood concentration at half-maximal decrease of the blood:plasma ratio IC50 (nmol/L)") # Supplementary Methods equation; 'In vitro Mouse BP Fitting' IC50 = 1.819 (uM)

    lkin_tumor <- fixed(log(115)); label("Uptake rate constant of unbound plasma drug into tumour Kpt (1/h)") # Supplementary Table: Kpt = 115 1/h, 'Manually Fit' to repeat-dose data
    lkout_tumor <- fixed(log(0.1)); label("Removal rate constant of drug from tumour Ktb (1/h)") # Supplementary Table: Ktb = 0.1 1/h, manually fit (no CV)

    limax <- fixed(log(1)); label("Maximal inhibition of DUSP6 production Imax (fraction)") # Supplementary Table: Imax = 1, Fixed
    lic50 <- log(42.261016); label("Tumour concentration at half-maximal inhibition of DUSP6 production IC50 (nmol/L)") # Supplementary Table: IC50 = 42.26 nM (CV 60.2%)
    lkout <- log(2.3856547); label("First-order DUSP6 mRNA degradation rate constant Kout (1/h)") # Supplementary Table: Kout = 2.386 1/h (CV 7.4%)
    lrbase <- fixed(log(100)); label("DUSP6 mRNA baseline, percent of vehicle control (%)") # Supplementary Methods: Baseline = 100
  })
  model({
    # Molecular weight of daraxonrasib (g/mol), implied by the deposited
    # modelling dataset: 10 mg/kg = 12315.272 nmol/kg and 25 mg/kg = 30788.18 nmol/kg.
    mw <- 812

    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    kin_tumor <- exp(lkin_tumor)
    kout_tumor <- exp(lkout_tumor)
    imax <- exp(limax)
    ic50 <- exp(lic50)
    kout <- exp(lkout)
    rbase <- exp(lrbase)
    # Bare kin / kout are the DUSP6 indirect-response production and loss
    # rates; kin_tumor / kout_tumor are the tumour uptake and removal legs.
    kin <- rbase * kout
    kel <- cl / vc

    # Whole-blood concentration C = A1 / V in nmol/L (mg/kg / (L/kg) = mg/L).
    Cc <- central / vc * 1e6 / mw

    # Concentration-dependent blood:plasma partitioning (Supplementary
    # Methods Equation 1) and the unbound plasma driving concentration.
    bpr <- bpr0 - imax_bpr * Cc / (ic50_bpr + Cc)
    Cc_unbound <- fu * Cc / bpr

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    d/dt(tumor_tissue) <- kin_tumor * Cc_unbound - kout_tumor * tumor_tissue
    d/dt(dusp6) <- kin * (1 - imax * tumor_tissue / (tumor_tissue + ic50)) - kout * dusp6
    dusp6(0) <- rbase

    Ctumor <- tumor_tissue
  })
}
