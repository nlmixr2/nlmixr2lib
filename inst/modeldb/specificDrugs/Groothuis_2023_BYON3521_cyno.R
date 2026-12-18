Groothuis_2023_BYON3521_cyno <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Two-compartment target-mediated drug",
    "disposition (TMDD) model for the conjugated antibody of BYON3521, a",
    "site-specifically conjugated duocarmycin (vc-seco-DUBA) anti-MET",
    "antibody-drug conjugate, fitted to the toxicokinetics of a 4-cycle",
    "GLP toxicity study (5, 15 and 25 mg/kg 30-min IV infusion Q3W;",
    "Groothuis 2023). Linear elimination (kel) and distribution (k12, k21)",
    "from the central volume, reversible binding to MET in the central",
    "compartment (kon, koff), internalization of the drug-MET complex",
    "(kint) and zero-order synthesis / first-order degradation of free MET",
    "(ksyn = kdeg * R0), in the form of Luu 2012. Drug, target and complex",
    "are all expressed in ug/mL (kon in 1/(ug/mL)/h). Central volume is",
    "per kg body weight. Typical-value model: no variability estimates",
    "are reported."
  )
  reference <- paste(
    "Groothuis PG, Jacobs DCH, Hermens IAT, Damming D, Berentsen K,",
    "Mattaar-Hepp E, et al. Preclinical Profile of BYON3521",
    "Predicts an Effective and Safe MET Antibody-Drug Conjugate. Mol Cancer",
    "Ther. 2023;22(6):765-777. doi:10.1158/1535-7163.MCT-22-0596.",
    "Parameters from Supplementary Tables S6A and S6B (cynomolgus monkey",
    "column). TMDD structure from Luu KT, Bergqvist S, Chen E, Hu-Lowe D,",
    "Kraynov E. A model-based approach to predicting the human",
    "pharmacokinetics of a monoclonal antibody exhibiting target-mediated",
    "drug disposition. J Pharmacol Exp Ther. 2012;341(3):702-708.",
    "doi:10.1124/jpet.112.191999.",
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
        "rate constants are not weight-dependent within a species, so",
        "concentrations after a mg/kg dose do not depend on WT. Doses",
        "are entered in mg (mg/kg dose x WT)."
      ),
      source_name = "body weight"
    )
  )

  compartmentData <- list(
    central = list(analyte = "BYON3521 conjugated antibody (free)", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(
      analyte = "BYON3521 conjugated antibody (free)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    target = list(
      analyte = "free MET (ug/mL antibody-mass equivalents)",
      units = "ug/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    complex = list(
      analyte = "BYON3521-MET complex (ug/mL antibody-mass equivalents)",
      units = "ug/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "cynomolgus monkey (Macaca fascicularis)",
    n_subjects = 30L,
    n_studies = 1L,
    sex_female_pct = 50,
    disease_state = "healthy, drug-naive animals (GLP toxicity study)",
    dose_range = paste(
      "5 (2 animals/sex actually received 7), 15 or 25 mg/kg as a",
      "30-minute IV infusion once every 3 weeks for 4 cycles"
    ),
    regions = "Germany (GLP toxicity study site)",
    notes = paste(
      "Four groups of 4-5 animals/sex received 0, 5, 15 or 25 mg/kg",
      "BYON3521 (Methods, Safety evaluation). Toxicokinetic group sizes",
      "from Table S5A footnote: 5 mg/kg n = 3/sex, 7 mg/kg n = 2/sex,",
      "15 and 25 mg/kg n = 5/sex. Body weights are not reported."
    )
  )

  ini({
    lvc <- log(0.038); label("Central volume of distribution V1 (L/kg)") # Table S6B, cynomolgus monkey: V1 = 38 mL/kg
    lkel <- log(0.0070); label("Linear elimination rate constant from the central compartment kel (1/h)") # Table S6B, cynomolgus monkey: Kel = 0.0070 1/h
    lk12 <- log(0.017); label("Central-to-peripheral rate constant k12 (1/h)") # Table S6B, cynomolgus monkey: k12 = 0.017 1/h
    lk21 <- log(0.024); label("Peripheral-to-central rate constant k21 (1/h)") # Table S6B, cynomolgus monkey: k21 = 0.024 1/h

    lkon <- log(1.43); label("Association rate constant of BYON3521 and MET kon (1/(ug/mL)/h)") # Table S6A: kon 'Derived from fitting' = 1.43 (1/(ug/mL)*1/h); Table S6B: 1.43
    lkoff <- fixed(log(0.1)); label("Dissociation rate constant of the BYON3521-MET complex koff (1/h)") # Table S6A: koff 'Set to 0.1'; Table S6B: koff = 0.1 1/h
    lkint <- fixed(log(1.3)); label("Internalization rate constant of the BYON3521-MET complex kint (1/h)") # Table S6A: kint 'Cellular internalization' = 1.3 1/h
    lkdeg <- fixed(log(0.22)); label("Degradation rate constant of free MET kdeg (1/h)") # Table S6A: kdeg 'From literature' = 0.22 1/h (ALK1 receptor value)
    lrbase_target <- log(0.3); label("Baseline free MET concentration R0 (ug/mL)") # Table S6A: R0 'Determined from fitting' = 0.3 (0.75 by manual adjustment); Table S6B: 0.30

    # Phoenix NLME used a proportional residual error (Methods), but its
    # magnitude is not reported.
    propSd <- fixed(0); label("Proportional residual error; not reported in the source (fraction)")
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

    Cc ~ prop(propSd)
  })
}
