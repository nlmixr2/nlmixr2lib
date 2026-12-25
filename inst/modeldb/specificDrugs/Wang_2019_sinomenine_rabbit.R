Wang_2019_sinomenine_rabbit <- function() {
  description <- paste(
    "Preclinical (rabbit).",
    "One-compartment first-order-absorption PK of sinomenine in the knee-joint",
    "articular cavity (measured by microdialysis and UPLC-MS/MS) linked, through",
    "an effect compartment, to a hyperbolic Emax model for the inhibition rate of",
    "the nitric-oxide-cycle amino acids arginine and citrulline, in a rabbit",
    "ovalbumin model of rheumatoid arthritis (Wang 2019).",
    "The same structural PK/PD model was fitted separately to four administration",
    "routes (acupoint ST 36 / Zusanli, acupoint GB 34 / Yanglingquan, direct",
    "knee-joint application, and oral gavage), each at 400 mg/kg, and the PD to",
    "each of the two amino-acid endpoints. The default parameter set is the",
    "ST 36 / arginine fit (the paper's headline route); the validation vignette",
    "reproduces every route and endpoint from Tables 1 and 2.",
    "Typical-value model: the WinNonlin fits are of mean microdialysate profiles,",
    "so no interindividual variability and no residual error were reported",
    "(residual terms are set to zero).",
    "DOSE AMPLITUDE: microdialysate concentrations are recovery-uncalibrated, so",
    "the dose and the distribution volume are identifiable only as the lumped",
    "ratio D/Vc; the model is dosed with that amplitude (concentration units) and",
    "no volume is estimated. The amplitude that reproduces the paper's reported",
    "Cmax and AUC is D/Vc = AUC x k10 (see the ini() notes and the vignette);",
    "the Table 1 'D0/V' row is internally inconsistent with the paper's own Cmax,",
    "AUC and Figure 4 and is not used (see the vignette Errata).",
    sep = " "
  )

  reference <- paste(
    "Wang R, Yang J, Wu S, Li M, Zhao Y, Fan X, Ye J.",
    "The Effect of Acupoint Application of Sinomenine for Rheumatoid Arthritis",
    "Measured by Microdialysis and UPLC-MS/MS.",
    "Evidence-Based Complementary and Alternative Medicine. 2019;2019:5135692.",
    "doi:10.1155/2019/5135692. PMCID: PMC6907056; PMID: 31885649.",
    "PK rate constants and lag time are Table 1; PK/PD parameters (Emax, ECe50,",
    "ke0) are Table 2; the effect-compartment and Emax equations are Equations 2",
    "and 3; concentration-time data are Supplementary Table 3 and Figure 2.",
    sep = " "
  )

  vignette <- "Wang_2019_sinomenine_rabbit"

  units <- list(time = "h", dosing = "ng/mL", concentration = "ng/mL")

  # No covariates. The four administration routes are different fits of the same
  # structural model, reproduced in the vignette by parameter override rather
  # than by a covariate switch.
  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "sinomenine", units = "ng/mL", specimen = "administration site", verified = TRUE),
    central = list(analyte = "sinomenine", units = "ng/mL", specimen = "synovial fluid", verified = TRUE),
    # Plasma-equivalent effect-site concentration (Equation 2), not an amount.
    effect = list(analyte = "sinomenine", units = "ng/mL", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "rabbit (New Zealand; male)",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "6 months",
    weight_range = "2.5-3 kg",
    sex_female_pct = 0,
    disease_state = paste(
      "Ovalbumin-induced rabbit model of rheumatoid arthritis (RA): sensitisation",
      "at the scapular region on day 1 followed by a bilateral knee challenge on",
      "day 29, graded against the ACR/EULAR-informed criteria of Supplementary",
      "Table 1. A blank-control group (n = 4) received no drug.",
      sep = " "
    ),
    dose_range = paste(
      "Sinomenine powder 400 mg/kg single dose by each route: acupoint ST 36",
      "(Zusanli), acupoint GB 34 (Yanglingquan), direct knee-joint application",
      "(all percutaneous), or oral gavage.",
      sep = " "
    ),
    regions = "China (Heilongjiang University of Chinese Medicine)",
    biomarkers = paste(
      "Knee-joint articular-cavity microdialysate sampled at 0.5 h and hourly from",
      "1 to 14 h. Sinomenine by UPLC-MS/MS (parent m/z 330, daughter m/z 181.2;",
      "linear 0.832-208 ng/mL, r = 0.9998). Pharmacodynamic endpoints are the",
      "inhibition rates (IR% = (C0 - Ct)/C0 x 100) of arginine and citrulline,",
      "two amino acids of the nitric-oxide metabolic cycle, measured by HPLC-UV",
      "at 254 nm after derivatisation.",
      sep = " "
    ),
    notes = paste(
      "GROUPS: 20 RA-model rabbits split into blank control (n = 4), oral (n = 4)",
      "and dermal (n = 12) arms, the dermal arm subdivided into ST 36 (n = 4),",
      "GB 34 (n = 4) and knee-joint (n = 4). PK and PD parameters were estimated",
      "with WinNonlin 5.2.1 from the group-mean microdialysate profiles.",
      "DOSE AMPLITUDE: the model is dosed with the lumped D/Vc amplitude in ng/mL",
      "(central volume not identifiable from recovery-uncalibrated microdialysis).",
      "The reproducing amplitude is D/Vc = AUC x k10 per route (Table 1):",
      "ST 36 = 12683.81 x 0.10 = 1268; GB 34 = 9046 x 0.18 = 1628;",
      "knee joint = 11165.71 x 0.06 = 670; oral = 7229.01 x 0.42 = 3036 ng/mL.",
      "Each reproduces the route's reported Cmax to within a few percent and the",
      "effect magnitudes in Figures 3-4; the Table 1 'D0/V' row (257.7 / 323.9 /",
      "128.9 / 274.9) does not and is treated as a source error (vignette Errata).",
      sep = " "
    )
  )

  ini({
    # ==================================================================
    # PHARMACOKINETICS -- Wang 2019 Table 1, ST 36 column. One-compartment
    # first-order absorption with a lag, fitted to the mean knee-joint
    # microdialysate profile (Methods 2.5; Equation 2 is its effect-site
    # solution). k01 / k10 are the WinNonlin absorption / elimination rate
    # constants; the paper's k01_HL and k10_HL are ln(2)/k01 and ln(2)/k10
    # and are reproduced exactly by these values (2.77 h and 6.93 h vs the
    # tabulated 2.78 h and 6.82 h).
    #
    # No explicit volume is estimated: recovery-uncalibrated microdialysate
    # makes only the ratio D/Vc identifiable, so the model uses the K-PD /
    # single-rate-constant elimination form (lkel, no vc) and is dosed with
    # the D/Vc amplitude (see population$notes). The tabulated 'D0/V' is
    # NOT used -- it underpredicts the paper's own Cmax, AUC and Figure 4
    # by ~5x (vignette Errata); D/Vc = AUC x k10 reproduces them.
    # ==================================================================
    lka   <- log(0.25)  ; label("Absorption rate constant k01 (1/h)")                     # Table 1 ST 36 k01 = 0.25 1/h (k01_HL 2.78 h)
    lkel  <- log(0.10)  ; label("Elimination rate constant k10 (1/h)")                    # Table 1 ST 36 k10 = 0.10 1/h (k10_HL 6.82 h)
    ltlag <- log(0.13)  ; label("Absorption lag time Tag (h)")                            # Table 1 ST 36 Tag = 0.13 h

    # ==================================================================
    # PHARMACODYNAMICS -- Wang 2019 Table 2, arginine ST 36 column.
    # Hyperbolic Emax (Equation 3, E = Emax * Ce / (Ce + ECe50)) driven by
    # the effect-compartment concentration Ce (Equation 2, dCe/dt =
    # ke0 * (Cp - Ce)). The endpoint is the inhibition rate of arginine
    # (percent); the citrulline fit and the other three routes are
    # reproduced in the vignette by parameter override.
    # ==================================================================
    lke0  <- log(0.60)   ; label("Effect-compartment equilibration rate constant ke0 (1/h)")             # Table 2 arginine ST 36 ke0 = 0.60 1/h
    lemax <- log(84.7)   ; label("Maximum inhibition-rate effect Emax (%)")                              # Table 2 arginine ST 36 Emax = 84.7%
    lec50 <- log(246.77) ; label("Effect-site concentration at half-maximal effect ECe50 (ng/mL)")      # Table 2 arginine ST 36 ECe50 = 246.77 ng/mL

    # Residual error: the paper fitted group-mean data and reports no error
    # model, so both residual terms are set to zero (typical-value model).
    propSd    <- fixed(0) ; label("Proportional residual SD on microdialysate concentration (fraction)") # not reported (mean-data fit)
    addSd_EIR <- fixed(0) ; label("Additive residual SD on inhibition-rate effect (%)")                  # not reported (mean-data fit)
  })

  model({
    ka   <- exp(lka)
    kel  <- exp(lkel)
    ke0  <- exp(lke0)
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    tlag <- exp(ltlag)

    # One-compartment first-order absorption. States hold a concentration
    # (ng/mL) because the dose is the lumped D/Vc amplitude and no volume is
    # estimated; Cc is therefore the central-state value directly.
    d/dt(depot)   <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    alag(depot)   <- tlag

    Cc <- central

    # Effect compartment (Equation 2): dCe/dt = ke0 * (Cp - Ce).
    d/dt(effect) <- ke0 * (Cc - effect)

    # Hyperbolic Emax on the effect-site concentration (Equation 3). The
    # inhibition rate is a percentage.
    EIR <- emax * effect / (ec50 + effect)

    Cc ~ prop(propSd)
    EIR ~ add(addSd_EIR)
  })
}
