Dittrich_2007_carboplatin <- function() {
  description <- paste(
    "Two-compartment linear IV population PK model for free (ultrafilterable)",
    "carboplatin in adult patients with refractory solid tumours receiving",
    "carboplatin in combination with indisulam (Dittrich 2007, Table 5).",
    "Includes inter-individual variability on all four PK parameters with a",
    "positive correlation between clearance and central volume (rho = 0.67)",
    "and proportional residual error (log-transformed data in NONMEM V).",
    "Companion exposure-response model for combination thrombocytopenia is",
    "packaged as modellib('Dittrich_2007_indisulam_carboplatin_thrombocytopenia').",
    sep = " "
  )
  reference <- paste(
    "Dittrich C, Zandvliet AS, Gneist M, Huitema ADR, King AAJ, Wanders J.",
    "A phase I and pharmacokinetic study of indisulam in combination with carboplatin.",
    "Br J Cancer. 2007;96(4):559-566. doi:10.1038/sj.bjc.6603606.",
    sep = " "
  )
  vignette <- "Dittrich_2007_indisulam_carboplatin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "carboplatin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "carboplatin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  # No covariates were retained in the Dittrich 2007 Table 5 carboplatin PopPK
  # model. Equations 1 and 2 (Calvert formula with Cockcroft-Gault CLcr) were
  # used to calculate administered doses and to compare predicted vs observed
  # individual CL externally (Figure 2), not as covariates inside the NONMEM fit.
  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 16L,
    n_studies = 1L,
    age_range = "19-81 years",
    age_median = "63 years",
    height_range = "153-185 cm",
    height_median = "164 cm",
    sex_female_pct = 68.75,
    race_ethnicity = c(Caucasian = 100),
    disease_state = "Adults with refractory solid tumours (sarcoma, renal cell, lung, colorectal, ovarian, pancreas, adenocarcinoma, melanoma, gastric)",
    dose_range = paste(
      "Carboplatin dosed via the Calvert formula to target AUC 5 or 6 mg*min/mL",
      "as a 30 min IV infusion on day 2 of a 3-weekly cycle, one day after a 1 h",
      "IV infusion of indisulam (350, 500, or 600 mg/m^2) on day 1"
    ),
    regions = "Austria (Kaiser Franz Josef-Spital, Vienna) and The Netherlands (Netherlands Cancer Institute / Slotervaart Hospital, Amsterdam)",
    notes = paste(
      "Baseline demographics from Dittrich 2007 Table 2 (n = 16 eligible and",
      "PK-evaluable patients: 5 male [31%], 11 female [69%]; body weight not",
      "tabulated in Table 2). Free (ultrafilterable) platinum was collected at",
      "8 time points over 23 h post-infusion in cycle 1 and assayed by",
      "graphite-furnace atomic absorption spectrometry. Fitted in NONMEM V",
      "level 1.1 after logarithmic transformation of concentrations. Indisulam",
      "PK was not re-estimated in this paper; instead, observed indisulam",
      "concentrations were compared against predictions from Zandvliet et al.",
      "(2006)."
    )
  )

  ini({
    # Structural PK parameters (Dittrich 2007 Table 5, 'Current estimate (%SE)')
    lcl <- log(4.87); label("Clearance of ultrafiltrable carboplatin CL (L/h)")                    # Dittrich 2007 Table 5, row 'Clearance CL (l h-1)': 4.87 (%SE 6)
    lvc <- log(15.5); label("Central volume of distribution V1 (L)")                               # Dittrich 2007 Table 5, row 'Central volume of distribution V1 (l)': 15.5 (%SE 20)
    lq  <- log(3.46); label("Intercompartmental clearance Q (L/h)")                                # Dittrich 2007 Table 5, row 'Intercompartmental clearance Q (l h-1)': 3.46 (%SE 18)
    lvp <- log(9.94); label("Peripheral volume of distribution V2 (L)")                            # Dittrich 2007 Table 5, row 'Peripheral volume of distribution V2 (l)': 9.94 (%SE 11)

    # Inter-individual variability (Dittrich 2007 Table 5, 'IIV% (%SE)' and
    # 'Correlation coefficient rho CL~V1'). Converted from log-normal CV% via
    # omega^2 = log(1 + CV^2):
    #   var_cl = log(1 + 0.124^2) = 0.01525902 (CL IIV 12.4%, %SE 29)
    #   var_vc = log(1 + 0.662^2) = 0.36342681 (V1 IIV 66.2%, %SE 147)
    #   cov(cl, vc) = 0.67 * sqrt(var_cl * var_vc) = 0.04988069 (rho = 0.67)
    #   var_q  = log(1 + 0.283^2) = 0.07704318 (Q IIV 28.3%, %SE 39)
    #   var_vp = log(1 + 0.198^2) = 0.03845507 (V2 IIV 19.8%, %SE 41)
    etalcl + etalvc ~ c(
      0.01525902,
      0.04988069, 0.36342681
    )                # Dittrich 2007 Table 5: IIV CL 12.4%, IIV V1 66.2%, rho CL~V1 0.67
    etalq  ~ 0.07704318  # Dittrich 2007 Table 5: IIV Q 28.3% (%SE 39); log(1 + 0.283^2)
    etalvp ~ 0.03845507  # Dittrich 2007 Table 5: IIV V2 19.8% (%SE 41); log(1 + 0.198^2)

    # Residual error (Dittrich 2007 Table 5, 'Proportional residual error (%)').
    # NONMEM V fit on log-transformed concentrations (additive on log scale =
    # proportional in linear concentration space).
    propSd <- 0.095; label("Proportional residual error (fraction)")                               # Dittrich 2007 Table 5, row 'Proportional residual error (%)': 9.50 (%SE 11)
  })

  model({
    # Individual PK parameters
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q  <- exp(lq  + etalq)
    vp <- exp(lvp + etalvp)

    # Micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # Linear two-compartment IV ODE system (30 min IV infusion into central)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                  k12 * central - k21 * peripheral1

    # Ultrafilterable carboplatin concentration: dose in mg, vc in L -> mg/L
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
