Groothuis_2023_BYON3521_human <- function() {
  description <- paste(
    "Human projection (scaled from cynomolgus monkey). Two-compartment",
    "target-mediated drug disposition (TMDD) model for the conjugated",
    "antibody of BYON3521, a site-specifically conjugated duocarmycin",
    "(vc-seco-DUBA) anti-MET antibody-drug conjugate, used to predict the",
    "minimal efficacious first-in-human dose (Groothuis 2023). The monkey",
    "model was scaled allometrically (V1 proportional to body weight;",
    "kel, k12 and k21 with exponent -0.15 from a clearance exponent of",
    "0.85) and the MET binding, internalization and turnover constants",
    "were carried over unchanged. Linear elimination and distribution,",
    "reversible binding to MET in the central compartment, internalization",
    "of the drug-MET complex and zero-order synthesis / first-order",
    "degradation of free MET (Luu 2012 form). Drug, target and complex are",
    "all in ug/mL. Typical-value projection, not fitted to human data; the",
    "authors also simulated a baseline MET of 0.75 ug/mL for doses around",
    "1 mg/kg (set lrbase_target accordingly)."
  )
  reference <- paste(
    "Groothuis PG, Jacobs DCH, Hermens IAT, Damming D, Berentsen K,",
    "Mattaar-Hepp E, et al. Preclinical Profile of BYON3521",
    "Predicts an Effective and Safe MET Antibody-Drug Conjugate. Mol Cancer",
    "Ther. 2023;22(6):765-777. doi:10.1158/1535-7163.MCT-22-0596.",
    "Parameters from Supplementary Table S6B (human column) and Table S6A.",
    "TMDD structure from Luu KT, Bergqvist S, Chen E, Hu-Lowe D, Kraynov E.",
    "A model-based approach to predicting the human pharmacokinetics of a",
    "monoclonal antibody exhibiting target-mediated drug disposition. J",
    "Pharmacol Exp Ther. 2012;341(3):702-708. doi:10.1124/jpet.112.191999.",
    sep = " "
  )
  vignette <- "Groothuis_2023_BYON3521"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales the central volume only (V1 = 38 mL/kg; Table S6B). The",
        "human rate constants are the values scaled from monkey to an",
        "adult human and are not further adjusted for individual body",
        "weight, so concentrations after a mg/kg dose do not depend on WT.",
        "Doses are entered in mg (mg/kg dose x WT)."
      ),
      source_name = "body weight"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "BYON3521 conjugated antibody (free)",
      units = "mg",
      specimen = "plasma",
      verified = FALSE
    ),
    peripheral1 = list(
      analyte = "BYON3521 conjugated antibody (free)",
      units = "mg",
      specimen = "tissue",
      verified = FALSE
    ),
    target = list(
      analyte = "free MET (ug/mL antibody-mass equivalents)",
      units = "ug/mL",
      specimen = "plasma",
      verified = FALSE
    ),
    complex = list(
      analyte = "BYON3521-MET complex (ug/mL antibody-mass equivalents)",
      units = "ug/mL",
      specimen = "plasma",
      verified = FALSE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 0L,
    disease_state = "projected patients with MET-expressing solid tumors (first-in-human dose prediction)",
    dose_range = "0.3 to 12 mg/kg single IV dose simulated (Figure S10)",
    regions = "not applicable",
    notes = paste(
      "No human data: the model is an allometric projection of the",
      "cynomolgus monkey TMDD model (Groothuis_2023_BYON3521_cyno). The",
      "authors used it to find the human dose whose 21-day exposure",
      "matched the efficacious exposure in mouse PDX models (AUC 5920 to",
      "7980 h*ug/mL, Cavg 12 to 16 ug/mL), giving a minimal efficacious",
      "dose of 3 to 4 mg/kg. A first-in-human study is NCT05323045."
    )
  )

  ini({
    lvc <- fixed(log(0.038)); label("Central volume of distribution V1 (L/kg)") # Table S6B, human: V1 = 38 mL/kg (directly proportional to body weight)
    lkel <- fixed(log(0.0043)); label("Linear elimination rate constant from the central compartment kel (1/h)") # Table S6B, human: Kel = 0.0043 1/h (allometric, exponent 0.85)
    lk12 <- fixed(log(0.011)); label("Central-to-peripheral rate constant k12 (1/h)") # Table S6B, human: k12 = 0.011 1/h (allometric, exponent 0.85)
    lk21 <- fixed(log(0.015)); label("Peripheral-to-central rate constant k21 (1/h)") # Table S6B, human: k21 = 0.015 1/h (allometric, exponent 0.85)

    lkon <- fixed(log(1.43)); label("Association rate constant of BYON3521 and MET kon (1/(ug/mL)/h)") # Table S6B, human: kon = 1.43 (same as cynomolgus monkey)
    lkoff <- fixed(log(0.1)); label("Dissociation rate constant of the BYON3521-MET complex koff (1/h)") # Table S6B, human: koff = 0.1 1/h (same as cynomolgus monkey)
    lkint <- fixed(log(1.3)); label("Internalization rate constant of the BYON3521-MET complex kint (1/h)") # Table S6B, human: kint = 1.3 1/h (same as cynomolgus monkey)
    lkdeg <- fixed(log(0.22)); label("Degradation rate constant of free MET kdeg (1/h)") # Table S6B, human: kdeg = 0.22 1/h (same as cynomolgus monkey)
    lrbase_target <- fixed(log(0.3)); label("Baseline free MET concentration R0 (ug/mL)") # Table S6B, human: R0 = 0.30 (or 0.75 for doses around 1 mg/kg); Figure S10 A/B
  })
  model({
    vc <- exp(lvc) * WT
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kon <- exp(lkon)
    koff <- exp(lkoff)
    kint <- exp(lkint)
    kdeg <- exp(lkdeg)
    rbase_target <- exp(lrbase_target)
    # Table S6A: ksyn = R0 * kdeg.
    ksyn <- rbase_target * kdeg

    # Free conjugated antibody (mg/L = ug/mL).
    Cc <- central / vc
    # Net binding flux (ug/mL/h); binding occurs in the central compartment.
    binding <- kon * Cc * target - koff * complex

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - binding * vc
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(target) <- ksyn - kdeg * target - binding
    d/dt(complex) <- binding - kint * complex

    target(0) <- rbase_target
  })
}
