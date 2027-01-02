Donnellan_2019_moxifloxacin_extracellular <- function() {
  description <- paste(
    "In vitro (Middlebrook 7H9 broth; extracellular planktonic M. tuberculosis",
    "H37Rv). Capacity-saturated (logistic) growth-and-kill PD model of",
    "planktonic Mtb exposed to static moxifloxacin over 168 h, quantified by",
    "Miles-Misra CFU/mL plating on Middlebrook 7H11 agar (Supplementary",
    "Figure 1). The single bacterial state is the planktonic Mtb count",
    "(CFU/mL, initialised at 1e7 CFU/mL); it grows logistically towards a",
    "carrying capacity POPMAX and is killed by an Emax function of the static",
    "broth moxifloxacin concentration",
    "(d/dt(bacteria) = bacteria * (kgrow * (1 - bacteria/popmax) -",
    "kkill * conc/(kc50 + conc))). Both kill parameters (Emax = 0.23 /h,",
    "EC50 = 356 ng/mL = 0.356 mg/L) are printed in Methods, Results, and",
    "Supplementary Figure 1b. Neither the planktonic growth rate kgrow nor",
    "POPMAX is printed in the paper; both were estimated by the maintainers",
    "from the Supplementary Figure 1a untreated control curve (log-phase",
    "slope ~0.053 /h, plateau ~2.5e8 CFU/mL). No inter-individual or residual",
    "variability model is reported, so the residual SD is fixed to zero",
    "(deterministic typical-value predictions). See the vignette."
  )
  reference <- paste(
    "Donnellan S, Aljayyoussi G, Moyo E, Ardrey A, Martinez-Rodriguez C,",
    "Ward SA, Biagini GA. Intracellular pharmacodynamic modeling is",
    "predictive of the clinical activity of fluoroquinolones against",
    "tuberculosis. Antimicrob Agents Chemother. 2019 Dec 20;64(1):e00989-19",
    "(issue dated Jan 2020). doi:10.1128/AAC.00989-19.",
    "PMID:31611354. PMCID:PMC7187570.",
    "Extracellular (planktonic) moxifloxacin time-kill assay and Emax fit in",
    "Results, Materials and Methods, and Supplementary Figure 1."
  )
  vignette <- "Donnellan_2019_fluoroquinolones_tuberculosis"
  units <- list(
    time = "h",
    dosing = "(none; moxifloxacin enters as the static medium concentration CONC_MOXIFLOXACIN_MGL, mg/L)",
    concentration = "CFU/mL"
  )

  compartmentData <- list(
    bacteria = list(
      analyte = "extracellular (planktonic) M. tuberculosis H37Rv",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONC_MOXIFLOXACIN_MGL = list(
      description = "Static moxifloxacin concentration in Middlebrook 7H9 broth (mg/L)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-invariant applied concentration driving the Emax kill term; 0 for",
        "the untreated control. Two-fold dilution series from 30 to 15360 ng/mL",
        "(0.030 to 15.36 mg/L; Methods and Supplementary Fig 1a). EC50 is",
        "reported as 356 ng/mL and converted here to 0.356 mg/L to match the",
        "CONC_<analyte> mg/L convention."
      ),
      source_name = "MXF conc (Methods; Supplementary Fig 1)"
    )
  )

  population <- list(
    species = "in vitro (Middlebrook 7H9 broth; planktonic M. tuberculosis H37Rv)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = paste(
      "Mid-log-phase planktonic M. tuberculosis H37Rv cultured aerobically at",
      "37 C in supplemented Middlebrook 7H9 broth (2 mL aliquots, initial load",
      "~1e7 CFU/mL) and exposed to static moxifloxacin for 168 h; CFU/mL",
      "enumerated by Miles-Misra plating on Middlebrook 7H11 agar at 0, 24,",
      "48, 72, 96, and 168 h."
    ),
    dose_range = "Static moxifloxacin 0 (control) and 2-fold dilutions 30 to 15360 ng/mL (0.03 to 15.36 mg/L)",
    notes = paste(
      "Extracellular kill parameters (Emax = 0.23 /h, EC50 = 356 ng/mL) were",
      "derived in this study (Supplementary Fig 1b, Results, Methods). The",
      "authors assumed levofloxacin extracellular Emax and EC50 equal to",
      "moxifloxacin rather than fitting them separately."
    )
  )

  ini({
    lkgrow <- fixed(log(0.053))
    label("Maximal extracellular planktonic Mtb growth rate Kgmax (1/h)") # not printed in the paper; maintainer-estimated from Supplementary Fig 1a log-phase untreated control (1e7 CFU/mL at 24 h to ~1.3e8 CFU/mL at 72 h, ln(13)/48 = 0.053 /h); see author_queries/Donnellan_2019_fluoroquinolones_tuberculosis.yaml item q2
    lpopmax <- fixed(log(2.5e8))
    label("Logistic carrying capacity POPMAX of planktonic Mtb culture (CFU/mL)") # not printed in the paper; maintainer-digitised from Supplementary Fig 1a untreated control plateau (~2.5e8 CFU/mL at 96-168 h); see author_queries/Donnellan_2019_fluoroquinolones_tuberculosis.yaml item q2
    lkkill <- fixed(log(0.23))
    label("Maximal extracellular moxifloxacin kill rate Emax (1/h)") # Results and Methods ('0.23 h^-1') and Supplementary Fig 1b ('Emax = 0.23 h^-1')
    lkc50 <- fixed(log(0.356))
    label("Moxifloxacin concentration at half-maximal extracellular kill EC50 (mg/L)") # Methods ('356 ng/ml') and Supplementary Fig 1b ('EC50 = 356 ng/mL') = 0.356 mg/L
    addSd <- fixed(0)
    label("Additive residual SD on planktonic Mtb load (CFU/mL)") # no residual-error model reported for the extracellular fits
  })

  model({
    kgrow <- exp(lkgrow)
    popmax <- exp(lpopmax)
    kkill <- exp(lkkill)
    kc50 <- exp(lkc50)

    # Static medium moxifloxacin concentration (Emax kill driver).
    conc <- CONC_MOXIFLOXACIN_MGL
    kill <- kkill * conc / (kc50 + conc)

    # Capacity-saturated growth with Emax drug kill (Supplementary Fig 1).
    d/dt(bacteria) <- bacteria * (kgrow * (1 - bacteria / popmax) - kill)
    bacteria(0) <- 1e7

    bacteria ~ add(addSd)
  })
}
