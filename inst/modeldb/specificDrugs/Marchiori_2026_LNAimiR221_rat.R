Marchiori_2026_LNAimiR221_rat <- function() {
  description <- paste(
    "Preclinical (rat). Three-compartment population PK model with linear",
    "elimination and a dose lag time for the locked-nucleic-acid antisense",
    "oligonucleotide LNA-i-miR-221 (a miR-221 inhibitor) after repeated",
    "intravenous bolus doses (5, 12.5 and 125 mg/kg/day on days 1-4 and 15-18)",
    "in Sprague-Dawley rats. Typical-value model: the source prints the fixed",
    "effects only, so no between-animal variability is declared and the",
    "residual error is fixed at zero.",
    sep = " "
  )
  reference <- paste(
    "Marchiori H, Schiavon M, Roversi C, Zannoni S, Fonsi M, Tassone P,",
    "Tagliaferri P, Di Martino MT, Tagliavini A, Dalla Man C. Assessment of",
    "Allometric Scaling Methods for the Prediction of Human Pharmacokinetic",
    "of LNA-i-miR-221. CPT Pharmacometrics Syst Pharmacol.",
    "2026;15(11):e70359.",
    "doi:10.1002/psp4.70359. PMCID PMC13740690. Structural model is Equation 1",
    "and the rat fixed effects are Table 1; the model fit itself was first",
    "presented in Marchiori H, 'Nonlinear Mixed Effect Modeling of",
    "LNA-i-miR-221 Kinetics in Rats', Gruppo Nazionale Bioingegneria",
    "proceedings (2025). The rat study design and non-compartmental",
    "toxicokinetics are in Di Martino MT, et al. Mol Ther Nucleic Acids.",
    "2020;20:73-85. doi:10.1016/j.omtn.2020.01.036 (PMC7058714).",
    sep = " "
  )
  vignette <- "Marchiori_2026_LNAimiR221"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "LNA-i-miR-221",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "LNA-i-miR-221",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "LNA-i-miR-221",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 42L,
    n_studies = 1L,
    sex_female_pct = 50,
    disease_state = "healthy (GLP dose-range-finding toxicology study)",
    dose_range = paste(
      "5, 12.5 or 125 mg/kg/day IV bolus on days 1-4 and 15-18 (two 4-day",
      "cycles separated by a 10-day washout)"
    ),
    regions = "France (CiToxLAB)",
    notes = paste(
      "42 Sprague-Dawley rats (21 male, 21 female), Marchiori 2026 Methods",
      "'Data' and Di Martino 2020 Methods. Body weight is not reported in",
      "either source; doses were adjusted to body weight at 1.0 mL/kg."
    )
  )

  ini({
    # Fixed effects -- Marchiori 2026 Table 1 'Rats population parameters'.
    # Parameters are absolute (per animal), not per kg.
    ltlag <- log(0.04); label("Dose lag time (h)") # Table 1, Tlag[h] = 0.04 (RSE 22.2%)
    lcl <- log(0.11); label("Clearance (L/h)") # Table 1, CL[L/h] = 0.11 (RSE 7.26%)
    lvc <- log(0.04); label("Central volume of distribution V1 (L)") # Table 1, V1[L] = 0.04 (RSE 8.60%)
    lq <- log(0.22); label("Intercompartmental clearance central-peripheral1, BCL2 (L/h)") # Table 1, Q2[L/h] = 0.22 (RSE 15.1%)
    lvp <- log(0.15); label("First peripheral volume V2 (L)") # Table 1, V2[L] = 0.15 (RSE 8.99%)
    lq2 <- log(0.03); label("Intercompartmental clearance central-peripheral2, BCL3 (L/h)") # Table 1, Q3[L/h] = 0.03 (RSE 8.59%)
    lvp2 <- log(1.85); label("Second peripheral volume V3 (L)") # Table 1, V3[L] = 1.85 (RSE 27.3%)

    # Residual error: not reported in the article or its supplement.
    # Fixed to 0 so the model returns typical-value (noise-free) predictions.
    propSd <- fixed(0); label("Proportional residual error; 0 - not reported by the source (fraction)") # not reported
  })

  model({
    tlag <- exp(ltlag)
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2)

    # Equation 1 micro-constants: k01 = CL/V1 (Eq. 2), k21 = BCL2/V1 and
    # k12 = BCL2/V2 (Eq. 3), k31 = BCL3/V1 and k13 = BCL3/V3 (Eq. 4).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d / dt(central) <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1
    d / dt(peripheral2) <- k13 * central - k31 * peripheral2

    # Equation 1: the bolus enters the central compartment at t = Tlag.
    alag(central) <- tlag

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
