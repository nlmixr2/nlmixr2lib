Aljayyoussi_2017_ethambutol_intracellular <- function() {
  description <- paste(
    "In vitro (THP-1 macrophage; intracellular M. tuberculosis H37Rv-GFP).",
    "Capacity-saturated (logistic) growth-and-kill PD model of intracellular",
    "Mtb residing inside macrophages exposed to static ethambutol, measured by",
    "high-content imaging over 120 h. The single bacterial state is the",
    "relative intracellular Mtb load (normalised to 1 at t = 0); it grows",
    "logistically towards a carrying capacity POPMAX and is killed by an Emax",
    "function of the static medium ethambutol concentration",
    "(d/dt(bacteria) = bacteria * (kgrow * (1 - bacteria/popmax) -",
    "kkill * conc/(kc50 + conc))). The growth rate kgrow and the carrying",
    "capacity POPMAX are shared with the rifampicin, isoniazid and pyrazinamide",
    "intracellular models (Control row of Table 1); the kill parameters are",
    "ethambutol-specific. No inter-individual or residual variability model is",
    "reported for the intracellular fits, so the residual SD is fixed to zero",
    "(deterministic typical-value predictions). POPMAX is not printed in the",
    "paper and was digitised by the maintainers from the Figure 2 control",
    "plateau (~2.0 relative units); it is weakly identified and only shapes the",
    "untreated-control curve, not the drug-kill predictions. See the vignette."
  )
  reference <- paste(
    "Aljayyoussi G, Jenkins VA, Sharma R, Ardrey A, Donnellan S, Ward SA,",
    "Biagini GA. Pharmacokinetic-Pharmacodynamic modelling of intracellular",
    "Mycobacterium tuberculosis growth and kill rates is predictive of",
    "clinical treatment duration. Sci Rep. 2017;7:502.",
    "doi:10.1038/s41598-017-00529-6.",
    "Structural equations 1-2 (Methods, Pharmacodynamic data analysis) and",
    "Table 1 (Macrophage / intracellular column); growth kinetics in",
    "Supplementary Fig. 1 and Figure 2 (control curve)."
  )
  vignette <- "Aljayyoussi_2017_intracellular_tuberculosis"
  units <- list(
    time = "h",
    dosing = "(none; ethambutol enters as the static medium concentration CONC_ETHAMBUTOL_MGL, mg/L)",
    concentration = "relative intracellular Mtb load (dimensionless; normalised to 1 at t = 0)"
  )

  compartmentData <- list(
    bacteria = list(
      analyte = "intracellular M. tuberculosis H37Rv-GFP (relative load)",
      units = "relative (dimensionless; 1 at t = 0)",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONC_ETHAMBUTOL_MGL = list(
      description = "Static ethambutol concentration in the macrophage assay medium (mg/L)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-invariant applied concentration driving the Emax kill term; 0 for",
        "the untreated control. The assay used a gradient of 12 concentrations",
        "from 0.5 ng/mL to 32 ug/mL (Methods); Table 1 reports the half-maximal",
        "kill concentration in ng/mL, converted here to mg/L to match the",
        "CONC_<DRUG>_MGL family units."
      ),
      source_name = "ETB conc (Fig 2 legend; Methods assay range)"
    )
  )

  population <- list(
    species = "in vitro (THP-1 macrophage; M. tuberculosis H37Rv-GFP)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = paste(
      "Differentiated THP-1 macrophages infected with GFP-H37Rv M. tuberculosis",
      "at a multiplicity of infection of 1:5, then exposed to static",
      "ethambutol; intracellular bacterial load read by high-content imaging",
      "(total GFP area per cell area) over 120 h."
    ),
    dose_range = "Static ethambutol 0 (control), 2, 8, 30, 130, 500, 2000, 8000, 32000, 128000 ng/mL",
    notes = paste(
      "Parameters derived from multiple independent experiments (n >= 3) in",
      "triplicate; mean Z'-factor 0.67. Intracellular (macrophage) column of",
      "Table 1. The extracellular (liquid-culture) parameters in Table 1 are",
      "based on in-house and published values (refs 24, 25) and are carried as",
      "a comparator in the vignette only, not as a separate model."
    )
  )

  ini({
    lkgrow <- fixed(log(0.033))
    label("Maximal intracellular Mtb growth rate Kgmax (1/h)") # Table 1, intracellular Control Kgmax = 0.033 /h (doubling time 21 h)
    lpopmax <- fixed(log(2.0))
    label("Logistic carrying capacity POPMAX of the relative Mtb load (unitless)") # not printed in the paper; maintainer-digitised from the Fig 2 control plateau (~2.0 relative units); weakly identified, see vignette Errata
    lkkill <- fixed(log(0.053))
    label("Maximal ethambutol kill rate Emax (1/h)") # Table 1, intracellular Ethambutol Emax = 0.053 /h
    lkc50 <- fixed(log(0.0795))
    label("Ethambutol concentration at half-maximal kill EC50 (mg/L)") # Table 1, intracellular Ethambutol EC50 = 79.5 ng/mL = 0.0795 mg/L
    addSd <- fixed(0)
    label("Additive residual SD on the relative Mtb load (unitless)") # no residual-error model reported for the intracellular fits; see vignette Errata
  })

  model({
    kgrow <- exp(lkgrow)
    popmax <- exp(lpopmax)
    kkill <- exp(lkkill)
    kc50 <- exp(lkc50)

    # Static medium ethambutol concentration (Emax kill driver).
    conc <- CONC_ETHAMBUTOL_MGL
    kill <- kkill * conc / (kc50 + conc)

    # Capacity-saturated growth (Eq. 1) with the Emax drug kill (Eq. 2).
    d/dt(bacteria) <- bacteria * (kgrow * (1 - bacteria / popmax) - kill)
    bacteria(0) <- 1

    bacteria ~ add(addSd)
  })
}
