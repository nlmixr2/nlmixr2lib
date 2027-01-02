Xu_2019_MAB1_multiple_dose_cyno <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Two-compartment PK of MAB1, a",
    "non-disclosed human IgG4 antibody (Regeneron), fitted as a",
    "biexponential to the first dosing interval of the 3 mg/kg every-2-week IV study, with first-order",
    "in vivo formation of four post-translational modifications (Fc",
    "deamidation at Asn sites 1, 2 and 3, and N-terminal pyroglutamate;",
    "Xu 2019). Each modified form is tracked as its own species that",
    "shares the disposition of total MAB1; the drug product carries a",
    "fitted initial modified fraction of each attribute. Typical-value",
    "model: no IIV or residual error was reported."
  )
  reference <- paste(
    "Xu X, Huang Y, Pan H, Molden R, Qiu H, Daly TJ, Li N. Quantitation",
    "and modeling of post-translational modifications in a therapeutic",
    "monoclonal antibody",
    "from single- and multiple-dose monkey pharmacokinetic studies using",
    "mass spectrometry. PLoS One. 2019;14(10):e0223899.",
    "doi:10.1371/journal.pone.0223899. PK macro-constants from Table 2",
    "(first dose of multiple-dose study column); modification kinetics from Table 1 and",
    "Equation 4."
  )
  vignette <- "Xu_2019_MAB1_quality_attributes"
  units <- list(time = "day", dosing = "mg/kg", concentration = "ug/mL")

  covariateData <- list()

  # Asn sites 1-3 are MAB1's own site numbering (site 1 'NG' in CH2, site 2
  # 'NG' and site 3 'NN' in CH3; Results), not a cross-antibody attribute.
  paper_specific_compartments <- c(
    "central_deamid_asn1",
    "peripheral1_deamid_asn1",
    "central_deamid_asn2",
    "peripheral1_deamid_asn2",
    "central_deamid_asn3",
    "peripheral1_deamid_asn3"
  )

  compartmentData <- list(
    central = list(analyte = "MAB1, total", units = "mg/kg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "MAB1, total", units = "mg/kg", specimen = "tissue", verified = TRUE),
    central_deamid_asn1 = list(
      analyte = "MAB1 deamidated at Fc Asn site 1 (CH2 NG)",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1_deamid_asn1 = list(
      analyte = "MAB1 deamidated at Fc Asn site 1 (CH2 NG)",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    central_deamid_asn2 = list(
      analyte = "MAB1 deamidated at Fc Asn site 2 (CH3 NG)",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1_deamid_asn2 = list(
      analyte = "MAB1 deamidated at Fc Asn site 2 (CH3 NG)",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    central_deamid_asn3 = list(
      analyte = "MAB1 deamidated at Fc Asn site 3 (CH3 NN)",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1_deamid_asn3 = list(
      analyte = "MAB1 deamidated at Fc Asn site 3 (CH3 NN)",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    central_pyroglu = list(
      analyte = "MAB1 with heavy-chain N-terminal pyroglutamate",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1_pyroglu = list(
      analyte = "MAB1 with heavy-chain N-terminal pyroglutamate",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "cynomolgus monkey (Macaca fascicularis)",
    n_studies = 1L,
    disease_state = "Healthy animals (nonclinical PK study).",
    dose_range = "3 mg/kg IV every 14 days, five doses over 56 days.",
    regions = "China-origin animals; study site not reported.",
    notes = paste(
      "Xu 2019 Methods 'Preclinical sample information': serum sampled",
      "pre-dose, 1 h, 4 h and days 1, 3 and 7 of the first interval, and",
      "before and after the doses on days 14, 28, 42 and 56. The PK",
      "macro-constants were fitted to the first interval only; the",
      "modification kinetics come from the separate single-dose study.",
      "Total MAB1 by ELISA; modification levels by immunocapture",
      "LC-MS peptide mapping. The number of animals and their",
      "demographics are not reported. Fits by nonlinear regression in",
      "JMP; the standard errors in Tables 1 and 2 are estimate",
      "precision, not between-animal variability."
    )
  )

  ini({
    # Table 2 'first dose of multiple-dose study' column. That column labels
    # the slow exponent alpha (0.0413) and the fast one beta (0.9286), the
    # reverse of the single-dose column; here alpha is the fast phase, as in
    # the register and the single-dose model, so the column's B / beta pair
    # is macro_a / alpha and its A / alpha pair is macro_b / beta.
    lmacro_a <- log(25.3133); label("Intercept of the distribution phase at the 3 mg/kg reference dose (ug/mL)") # Table 2 multiple-dose column B = 25.3133 (SE 9.7499)
    lalpha <- log(0.9286); label("Distribution-phase hybrid rate constant (1/day)") # Table 2 multiple-dose column beta = 0.9286 (SE 0.7592)
    lmacro_b <- log(57.8676); label("Intercept of the terminal phase at the 3 mg/kg reference dose (ug/mL)") # Table 2 multiple-dose column A = 57.8676 (SE 9.9061)
    lbeta <- log(0.0413); label("Terminal-phase hybrid rate constant (1/day)") # Table 2 multiple-dose column alpha = 0.0413 (SE 0.0185)

    # Table 1 prints kdeam with a percent sign (0.5394% /day); Results use
    # the fraction form (Pdeam-Asn2(t) = 1 - (1 - 0.01143) exp(-0.005394 t)),
    # so each rate and P0 is divided by 100 here.
    lkmet_deamid_asn1 <- log(3.523e-5); label("Deamidation rate constant at Fc Asn site 1 (1/day)") # Table 1 Asn site 1 kdeam = 0.003523% /day (SE 4.044e-6)
    lkmet_deamid_asn2 <- log(0.005394); label("Deamidation rate constant at Fc Asn site 2 (1/day)") # Table 1 Asn site 2 kdeam = 0.5394% /day (SE 0.0001361)
    lkmet_deamid_asn3 <- log(0.001546); label("Deamidation rate constant at Fc Asn site 3 (1/day)") # Table 1 Asn site 3 kdeam = 0.1546% /day (SE 6.09e-5)
    lkmet_pyroglu <- log(0.002201); label("N-terminal pyroglutamate formation rate constant (1/day)") # Table 1 N-terminal pyroglutamate k = 0.2201% /day (SE 5.22e-5)
    fdose_deamid_asn1 <- 0.001918; label("Initial Asn site 1 deamidated fraction of the dose P0 (fraction)") # Table 1 Asn site 1 P0 = 0.1918% (SE 0.00971)
    fdose_deamid_asn2 <- 0.01143; label("Initial Asn site 2 deamidated fraction of the dose P0 (fraction)") # Table 1 Asn site 2 P0 = 1.143% (SE 0.2758)
    fdose_deamid_asn3 <- 0.008848; label("Initial Asn site 3 deamidated fraction of the dose P0 (fraction)") # Table 1 Asn site 3 P0 = 0.8848% (SE 0.1389)
    fdose_pyroglu <- 0.006868; label("Initial N-terminal pyroglutamate fraction of the dose P0 (fraction)") # Table 1 N-terminal pyroglutamate P0 = 0.6868% (SE 0.1169)
  })

  model({
    dref <- 3 # mg/kg: Methods, multiple-dose study dosed at 3 mg/kg IV every 14 days

    macro_a <- exp(lmacro_a)
    alpha <- exp(lalpha)
    macro_b <- exp(lmacro_b)
    beta <- exp(lbeta)

    # Canonical identities from the IV bolus biexponential to the
    # mammillary micro-constants (dose in mg/kg, A and B in mg/L).
    vc <- dref / (macro_a + macro_b)
    k21 <- (macro_a * beta + macro_b * alpha) / (macro_a + macro_b)
    kel <- alpha * beta / k21
    k12 <- alpha + beta - k21 - kel

    kmet_deamid_asn1 <- exp(lkmet_deamid_asn1)
    kmet_deamid_asn2 <- exp(lkmet_deamid_asn2)
    kmet_deamid_asn3 <- exp(lkmet_deamid_asn3)
    kmet_pyroglu <- exp(lkmet_pyroglu)

    # Total MAB1 (central, peripheral1). Each modified form shares the
    # disposition of total MAB1 and is formed first-order from the
    # unmodified remainder in both compartments, which reproduces
    # Equation 4, P(t) = 1 - (1 - P0) exp(-k t), after one dose and the
    # superposition of Equations 10-11 over repeated doses.
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_deamid_asn1) <- kmet_deamid_asn1 * (central - central_deamid_asn1) - (kel + k12) * central_deamid_asn1 + k21 * peripheral1_deamid_asn1
    d/dt(peripheral1_deamid_asn1) <- kmet_deamid_asn1 * (peripheral1 - peripheral1_deamid_asn1) + k12 * central_deamid_asn1 - k21 * peripheral1_deamid_asn1
    d/dt(central_deamid_asn2) <- kmet_deamid_asn2 * (central - central_deamid_asn2) - (kel + k12) * central_deamid_asn2 + k21 * peripheral1_deamid_asn2
    d/dt(peripheral1_deamid_asn2) <- kmet_deamid_asn2 * (peripheral1 - peripheral1_deamid_asn2) + k12 * central_deamid_asn2 - k21 * peripheral1_deamid_asn2
    d/dt(central_deamid_asn3) <- kmet_deamid_asn3 * (central - central_deamid_asn3) - (kel + k12) * central_deamid_asn3 + k21 * peripheral1_deamid_asn3
    d/dt(peripheral1_deamid_asn3) <- kmet_deamid_asn3 * (peripheral1 - peripheral1_deamid_asn3) + k12 * central_deamid_asn3 - k21 * peripheral1_deamid_asn3
    d/dt(central_pyroglu) <- kmet_pyroglu * (central - central_pyroglu) - (kel + k12) * central_pyroglu + k21 * peripheral1_pyroglu
    d/dt(peripheral1_pyroglu) <- kmet_pyroglu * (peripheral1 - peripheral1_pyroglu) + k12 * central_pyroglu - k21 * peripheral1_pyroglu

    # Each dose is given once into central (full amount) and once into each
    # modified central state (full amount), scaled here to the modified
    # fraction P0 of the drug product.
    f(central_deamid_asn1) <- fdose_deamid_asn1
    f(central_deamid_asn2) <- fdose_deamid_asn2
    f(central_deamid_asn3) <- fdose_deamid_asn3
    f(central_pyroglu) <- fdose_pyroglu

    Cc <- central / vc
    Cc_deamid_asn1 <- central_deamid_asn1 / vc
    Cc_deamid_asn2 <- central_deamid_asn2 / vc
    Cc_deamid_asn3 <- central_deamid_asn3 / vc
    Cc_pyroglu <- central_pyroglu / vc
    pct_deamid_asn1 <- 100 * central_deamid_asn1 / central
    pct_deamid_asn2 <- 100 * central_deamid_asn2 / central
    pct_deamid_asn3 <- 100 * central_deamid_asn3 / central
    pct_pyroglu <- 100 * central_pyroglu / central
  })
}
