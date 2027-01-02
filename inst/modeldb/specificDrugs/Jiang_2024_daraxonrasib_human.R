Jiang_2024_daraxonrasib_human <- function() {
  description <- paste(
    "Human projection of the mouse blood PK, tumour PK and tumour DUSP6 mRNA",
    "PD model for the RAS(ON) multi-selective inhibitor daraxonrasib (RMC-6236)",
    "after oral dosing (Jiang 2024, Supplementary Methods 'Human PK/PD Model').",
    "One-compartment whole-blood PK with first-order absorption; the",
    "predicted human apparent CL/F and V/F are per kg and scale linearly with",
    "body weight (the authors simulated a 70 kg adult). Human plasma protein",
    "binding and a human concentration-dependent blood:plasma ratio give the",
    "unbound plasma concentration that drives the total tumour-tissue",
    "concentration; the tumour uptake and removal rate constants and the",
    "DUSP6 indirect-response parameters are carried unchanged from the",
    "NCI-H441 xenograft model. A translational prediction, not fitted to",
    "human data: no between-subject variability or residual error."
  )
  reference <- paste(
    "Jiang J, Jiang L, Maldonato BJ, Wang Y, Holderfield M, Aronchik I, et al.",
    "Translational and therapeutic evaluation of RAS-GTP inhibition by RMC-6236",
    "in RAS-driven cancers. Cancer Discov. 2024;14(6):994-1017.",
    "doi:10.1158/2159-8290.CD-24-0027.",
    "Equations from the Supplementary Methods ('PK/PD/Efficacy Modeling');",
    "parameter values from the Supplementary Table workbook",
    "'Modeling Parameter Estimates' / 'PKPDTGI Model Estimates'.",
    "Mouse model: modellib('Jiang_2024_daraxonrasib_mouse').",
    "Correction: Cancer Discov. 2025 (PMC12498095; Fig. 3A labels and cell-panel",
    "assay text only, no change to the model)."
  )
  vignette <- "Jiang_2024_daraxonrasib"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "nmol/L"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "The predicted human CL/F and V/F are per kg; the authors' simulations assumed an average body weight of 70 kg (Methods).",
      source_name = "body weight"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "daraxonrasib",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "daraxonrasib",
      units = "mg",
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
      analyte = "DUSP6 mRNA (percent of untreated baseline)",
      units = "%",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    weight_median = "70 kg (assumed)",
    disease_state = "projected patients with RAS-mutant solid tumours (no human data fitted)",
    dose_range = "100 and 300 mg oral once daily (simulated)",
    regions = "not applicable (translational projection)",
    notes = paste(
      "Human blood PK parameters from the sponsor's IND report (predicted",
      "by multispecies allometric scaling or set to the preclinical average);",
      "human fu (97.7% bound) and blood:plasma partitioning from in-vitro",
      "data. Tumour partitioning and DUSP6 parameters are the NCI-H441",
      "xenograft values, assuming a similarly sensitive human tumour."
    )
  )

  ini({
    lka <- fixed(log(2)); label("First-order absorption rate constant Ka (1/h)") # Supplementary Table, Human Predictions: Ka = 2 1/h
    lvc <- fixed(log(10.828)); label("Apparent volume of distribution V/F per kg (L/kg)") # Supplementary Table, Human Predictions: V/F = 10.828 L/kg ('From IND M4 report')
    lcl <- fixed(log(1)); label("Apparent clearance CL/F per kg (L/h/kg)") # Supplementary Table, Human Predictions: CL/F = 1 L/h/kg

    fu <- fixed(0.023); label("Fraction unbound in human plasma (fraction)") # Supplementary Methods: fu = 0.023 (97.7% bound in humans)
    bpr0 <- fixed(5.7); label("Blood:plasma ratio at zero concentration B:P0 (unitless)") # Supplementary Methods, Human PK/PD Model: BP = 5.7 - ((5.2*C)/(963+C)); 'In vitro Human BP Fitting' E0 = 5.712
    imax_bpr <- fixed(5.2); label("Maximal decrease of the blood:plasma ratio Imax (unitless)") # Supplementary Methods equation; 'In vitro Human BP Fitting' Imax = 5.230
    ic50_bpr <- fixed(963); label("Blood concentration at half-maximal decrease of the blood:plasma ratio IC50 (nmol/L)") # Supplementary Methods equation; 'In vitro Human BP Fitting' IC50 = 0.9628 (uM)

    lkin_tumor <- fixed(log(115)); label("Uptake rate constant of unbound plasma drug into tumour Kpt (1/h)") # Supplementary Table, mouse Kpt = 115 1/h; Methods: tumour partitioning rate constants held constant from the mouse model
    lkout_tumor <- fixed(log(0.1)); label("Removal rate constant of drug from tumour Ktb (1/h)") # Supplementary Table, mouse Ktb = 0.1 1/h; held from the mouse model

    limax <- fixed(log(1)); label("Maximal inhibition of DUSP6 production Imax (fraction)") # Supplementary Table: Imax = 1, Fixed
    lic50 <- fixed(log(42.261016)); label("Tumour concentration at half-maximal inhibition of DUSP6 production IC50 (nmol/L)") # Supplementary Table, mouse IC50 = 42.26 nM; Methods: DUSP6 parameters kept the same in humans
    lkout <- fixed(log(2.3856547)); label("First-order DUSP6 mRNA degradation rate constant Kout (1/h)") # Supplementary Table, mouse Kout = 2.386 1/h; kept the same in humans
    lrbase <- fixed(log(100)); label("DUSP6 mRNA baseline, percent of untreated (%)") # Supplementary Methods: Baseline = 100
  })
  model({
    # Molecular weight of daraxonrasib (g/mol), implied by the deposited
    # modelling dataset: 10 mg/kg = 12315.272 nmol/kg.
    mw <- 812

    ka <- exp(lka)
    cl <- exp(lcl) * WT
    vc <- exp(lvc) * WT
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

    # Whole-blood concentration C = A1 / V in nmol/L (mg / L * 1e6 / MW).
    Cc <- central / vc * 1e6 / mw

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
