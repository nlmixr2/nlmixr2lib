Lebrec_2025_sbt115301_cyno <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Two-compartment linear PK model with",
    "first-order intramuscular absorption for SBT115301, a second-generation",
    "CD2-targeting LFA-3-IgG1 Fc fusion protein, fitted to single-dose IV and",
    "5-week multi-dose IM studies in Mauritian cynomolgus macaques",
    "(Lebrec 2025, Supplement Table S5). Parameters are absolute for a 2.5-kg",
    "reference monkey (mL and mL/h); dose in ug into depot (IM) or central",
    "(IV) to obtain serum concentrations in ug/mL. No IIV or residual-error",
    "parameters were reported. This fit is the source of the allometric human",
    "projection Lebrec_2025_sbt115301_human."
  )
  reference <- paste(
    "Lebrec H, Bui J, Clingan JM, Do J, Dubovsky J, Dragone L, Gibiansky E,",
    "Lam WY, Matsuda K, Mihalcik L, Ramsdell F, van der Vuurst de Vries AR,",
    "Xiao Y, Bluestone JA. Second generation CD2-targeting LFA-3 fusion",
    "protein SBT115301 to restore immune homeostasis in autoimmune disease.",
    "iScience. 2025;28(5):112447. doi:10.1016/j.isci.2025.112447"
  )
  vignette <- "Lebrec_2025_sbt115301"
  units <- list(time = "h", dosing = "ug", concentration = "ug/mL")

  # States hold absolute drug amounts in ug for a 2.5-kg reference cynomolgus
  # monkey (Supplement Table S5 volumes in mL; ug / mL = ug/mL).
  compartmentData <- list(
    depot       = list(analyte = "SBT115301", units = "ug", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "SBT115301", units = "ug", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "SBT115301", units = "ug", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species        = "cynomolgus monkey (Mauritian Macaca fascicularis)",
    n_subjects     = 46L,
    n_studies      = 2L,
    age_range      = "26-36 months (males 27-36 months, females 26-34 months)",
    weight_range   = "1.8-5 kg (males 1.8-5 kg, females 1.8-4 kg); 2.5 kg reference weight in Supplement Table S5",
    sex_female_pct = 50,
    disease_state  = "Healthy Mauritian cynomolgus macaques",
    dose_range     = "Single IV bolus 0.3, 1, 3, or 10 mg/kg (n = 16, 2/sex/group); weekly IM x 5 on Days 1, 8, 15, 22, 29 at 3, 10, or 30 mg/kg (n = 30 active, 5/sex/group; plus 10 vehicle controls)",
    regions        = "Charles River Nevada (USA)",
    notes          = paste(
      "NONMEM v7.5.1 population PK fit pooling the 10-day single-dose IV PK/PD",
      "study (Table S3) and the 5-week weekly IM GLP toxicology study (Table S4).",
      "Table S5 reports typical structural parameters at WTm = 2.5 kg with",
      "derived Vss = 225 mL (90 mL/kg) and t1/2 = 230 h, and omits IIV and",
      "residual-error estimates. ADAs were detected in 30-40% of animals in the",
      "multi-dose IM study; ADA effects are not encoded in the linear PK model.",
      "Note a minor text discrepancy: STAR Methods lists the lowest single-dose",
      "IV group as 0.2 mg/kg whereas Results, Figure 3, and Table S3 list 0.3 mg/kg."
    )
  )

  ini({
    # Structural PK parameters for a 2.5-kg cynomolgus monkey (Supplement Table S5).
    # Derived quantities in Table S5: Vss = 225 mL (90 mL/kg), t1/2 = 230 hr.
    lcl     <- log(0.69);  label("Clearance at 2.5 kg reference weight (mL/h)")                       # Supplement Table S5, Model Estimate for Monkey: Clearance = 0.69 mL/hr
    lvc     <- log(106);   label("Central volume of distribution at 2.5 kg reference weight (mL)")    # Supplement Table S5, Model Estimate for Monkey: Vc = 106 mL
    lvp     <- log(119);   label("Peripheral volume of distribution at 2.5 kg reference weight (mL)") # Supplement Table S5, Model Estimate for Monkey: Vp = 119 mL
    lq      <- log(10.5);  label("Intercompartmental clearance at 2.5 kg reference weight (mL/h)")    # Supplement Table S5, Model Estimate for Monkey: Q = 10.5 mL/h
    lfdepot <- log(0.75);  label("Intramuscular bioavailability (fraction)")                          # Supplement Table S5, Model Estimate for Monkey: F = 75%
    lka     <- log(0.195); label("First-order intramuscular absorption rate constant (1/h)")          # Supplement Table S5, Model Estimate for Monkey: Ka = 0.195 1/h

    # Neither IIV nor residual error was reported in Lebrec 2025 or Supplement Table S5.
    propSd  <- fixed(0);   label("Proportional residual error; not reported (fraction)")              # Supplement Table S5: residual error not reported
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q  <- exp(lq)
    ka <- exp(lka)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot)

    # ug / mL = ug/mL (matches Tables S3 and S4)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
