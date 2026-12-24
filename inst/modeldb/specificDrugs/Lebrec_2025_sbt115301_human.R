Lebrec_2025_sbt115301_human <- function() {
  description <- paste(
    "Human first-in-human PROJECTION (no human data were fitted).",
    "Two-compartment linear PK model with first-order intramuscular absorption",
    "for SBT115301, a second-generation CD2-targeting LFA-3-IgG1 Fc fusion",
    "protein, obtained by single-species allometric scaling of the cynomolgus",
    "monkey fit (Lebrec_2025_sbt115301_cyno) from 2.5 kg to 75 kg with",
    "exponents 0.85 (CL), 1 (Vc, Vp), and 0.75 (Q), assumed IM bioavailability",
    "of 75%, and IM Ka derived from the assumed Tmax of 72 h (Lebrec 2025,",
    "Supplement Table S5). Dose in mg into depot (IM) or central (IV) for a",
    "75-kg reference adult to obtain serum concentrations in ug/mL. No IIV or",
    "residual error was reported."
  )
  reference <- paste(
    "Lebrec H, Bui J, Clingan JM, Do J, Dubovsky J, Dragone L, Gibiansky E,",
    "Lam WY, Matsuda K, Mihalcik L, Ramsdell F, van der Vuurst de Vries AR,",
    "Xiao Y, Bluestone JA. Second generation CD2-targeting LFA-3 fusion",
    "protein SBT115301 to restore immune homeostasis in autoimmune disease.",
    "iScience. 2025;28(5):112447. doi:10.1016/j.isci.2025.112447"
  )
  vignette <- "Lebrec_2025_sbt115301"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  # States hold absolute drug amounts in mg for a 75-kg reference adult
  # (volumes in L; mg / L = ug/mL).
  compartmentData <- list(
    depot       = list(analyte = "SBT115301", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "SBT115301", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "SBT115301", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species       = "human",
    n_subjects    = 0L,
    n_studies     = 0L,
    weight_range  = "75 kg reference body weight in allometric scaling (Supplement Table S5)",
    disease_state = "Projected 75-kg healthy adult for first-in-human dose selection (in silico scaling from cynomolgus monkey; Phase 1 SAD study SBT115301-01, NCT05388981, enrolled 40 healthy adults [30 active, 10 placebo], mean age 49.8 years, mean BMI 26.4 kg/m2, 38% female, 95% White; Table S7)",
    dose_range    = "Projected single IM and IV doses of 0.5, 1, 3, 10, 30, and 100 mg (Supplement Table S6); Phase 1 SAD tested 1, 3, 10, 30 mg IM and 3 mg IV (Table S8)",
    regions       = "Not applicable (in silico projection); Phase 1 trial conducted at Celerion, Tempe, AZ, USA",
    notes         = paste(
      "IMPORTANT: this file contains no fitted human parameters. Supplement",
      "Table S5 scales monkey parameters (WTm = 2.5 kg) to a 75-kg human via",
      "Par_h = Par_m * (75 / 2.5)^alpha with alpha = 0.85 (CL), 1 (Vc, Vp),",
      "and 0.75 (Q). Table S5 prints CL = 12.5 mL/h (0.0125 L/h; cf. 0.69 *",
      "30^0.85 = 12.425 mL/h), Vss = 6.76 L (90 mL/kg; cf. 3.18 + 3.57 = 6.75 L),",
      "and t1/2 = 385 h (model terminal half-life 384.3 h), with assumed F = 75%",
      "and assumed IM Tmax = 72 h (based on alefacept IM Tmax). Because Table S5",
      "does not print a numeric human Ka, Ka = 0.02825 1/h was solved uniquely",
      "from dC_IM/dt(72 h) = 0 and independently reproduces Table S6 IM Cmax",
      "across all 6 dose levels within 0.3%. No IIV or residual error was",
      "reported; observed Phase 1 human NCA parameters (Table S8) are compared",
      "in the validation vignette."
    )
  )

  ini({
    # All parameters are allometrically scaled or assumed (no human data fitted),
    # so every entry is wrapped in fixed(). Volumes in L and clearances in L/h
    # give mg / L = ug/mL.
    lcl     <- fixed(log(0.0125));  label("Clearance at 75 kg reference weight (L/h)")                                    # Supplement Table S5, Predicted Value for Humans: 12.5 mL/hr = 0.0125 L/h (alpha = 0.85)
    lvc     <- fixed(log(3.18));    label("Central volume of distribution at 75 kg reference weight (L)")                 # Supplement Table S5: scaled from monkey Vc = 106 mL with alpha = 1: 106 * (75/2.5)^1 = 3180 mL = 3.18 L
    lvp     <- fixed(log(3.57));    label("Peripheral volume of distribution at 75 kg reference weight (L)")              # Supplement Table S5: scaled from monkey Vp = 119 mL with alpha = 1: 119 * (75/2.5)^1 = 3570 mL = 3.57 L
    lq      <- fixed(log(0.1346));  label("Intercompartmental clearance at 75 kg reference weight (L/h)")                 # Supplement Table S5: scaled from monkey Q = 10.5 mL/h with alpha = 0.75: 10.5 * (75/2.5)^0.75 = 134.6 mL/h = 0.1346 L/h
    lfdepot <- fixed(log(0.75));    label("Intramuscular bioavailability, assumed (fraction)")                            # Supplement Table S5, Predicted Value for Humans: Assume 75%
    lka     <- fixed(log(0.02825)); label("First-order intramuscular absorption rate constant, from Tmax 72 h (1/h)")     # Supplement Table S5: Assumed Tmax=72h; uniquely solved from 2-cmt IM dC/dt(72h)=0 (matches Table S6 IM Cmax within 0.3%)

    # Neither IIV nor residual error was reported in Lebrec 2025 or Supplement Table S5.
    propSd  <- fixed(0);            label("Proportional residual error; not reported (fraction)")                         # Supplement Table S5: residual error not reported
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

    # mg / L = ug/mL (matches Tables S6 and S8)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
