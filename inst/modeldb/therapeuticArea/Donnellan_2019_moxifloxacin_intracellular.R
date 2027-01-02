Donnellan_2019_moxifloxacin_intracellular <- function() {
  description <- paste(
    "In vitro (THP-1 macrophage; intracellular M. tuberculosis H37Rv-mCherry).",
    "Capacity-saturated (logistic) growth-and-kill PD model of intracellular",
    "Mtb residing inside macrophages exposed to static moxifloxacin, measured",
    "by Varioskan live fluorimetry (EC50) and Operetta high-content imaging",
    "(Emax) over 144-168 h. The single bacterial state is the relative",
    "intracellular Mtb load (normalised to 1 at t = 0); it grows logistically",
    "towards a carrying capacity POPMAX and is killed by an Emax function of",
    "the static medium moxifloxacin concentration",
    "(d/dt(bacteria) = bacteria * (kgrow * (1 - bacteria/popmax) -",
    "kkill * conc/(kc50 + conc))). The growth rate kgrow (0.033 /h, doubling",
    "time 21 h) and carrying capacity POPMAX are shared with the levofloxacin",
    "intracellular model (Control row of Supplementary Table 5), continuing",
    "the Aljayyoussi 2017 PDi framework. No inter-individual or residual",
    "variability model is reported for the in vitro fits, so the residual SD",
    "is fixed to zero (deterministic typical-value predictions). POPMAX is",
    "not printed in the paper and was digitised by the maintainers from the",
    "Figure 1a/1d untreated control plateau (~15 normalised fluorescence",
    "units); it is weakly identified and only shapes the untreated-control",
    "curve, not the drug-kill predictions. See the vignette."
  )
  reference <- paste(
    "Donnellan S, Aljayyoussi G, Moyo E, Ardrey A, Martinez-Rodriguez C,",
    "Ward SA, Biagini GA. Intracellular pharmacodynamic modeling is",
    "predictive of the clinical activity of fluoroquinolones against",
    "tuberculosis. Antimicrob Agents Chemother. 2019 Dec 20;64(1):e00989-19",
    "(issue dated Jan 2020). doi:10.1128/AAC.00989-19.",
    "PMID:31611354. PMCID:PMC7187570.",
    "Intracellular PDi parameters in Supplementary Table 1, Supplementary",
    "Table 5, Figure 2a, and Figure 3c; structural framework from",
    "Aljayyoussi G et al. (2017) Sci Rep 7:502",
    "(doi:10.1038/s41598-017-00529-6)."
  )
  vignette <- "Donnellan_2019_fluoroquinolones_tuberculosis"
  units <- list(
    time = "h",
    dosing = "(none; moxifloxacin enters as the static medium concentration CONC_MOXIFLOXACIN_MGL, mg/L)",
    concentration = "relative intracellular Mtb load (dimensionless; normalised to 1 at t = 0)"
  )

  compartmentData <- list(
    bacteria = list(
      analyte = "intracellular M. tuberculosis H37Rv-mCherry (relative load)",
      units = "relative (dimensionless; 1 at t = 0)",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONC_MOXIFLOXACIN_MGL = list(
      description = "Static moxifloxacin concentration in the macrophage assay medium (mg/L)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-invariant applied concentration driving the Emax kill term; 0 for",
        "the untreated control. The Varioskan assay tested 0.05 to 100 mg/L",
        "(Fig 1a, Methods: 0.01 to 100 mg/L across fluoroquinolones) and the",
        "Operetta assay tested 100 mg/L (Fig 3c). Supplementary Table 5 reports",
        "EC50 in ng/mL (238.0 ng/mL) and Supplementary Table 1 in mg/L",
        "(0.238 mg/L), matching the CONC_<analyte> mg/L convention."
      ),
      source_name = "MXF conc (Fig 1a, Fig 2a, Methods)"
    )
  )

  population <- list(
    species = "in vitro (THP-1 macrophage; M. tuberculosis H37Rv-mCherry)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = paste(
      "PMA-differentiated THP-1 macrophages infected with H37Rv-mCherry",
      "M. tuberculosis at a multiplicity of infection of 1:5 for 24 h, washed,",
      "and exposed to static moxifloxacin for up to 144-168 h; intracellular",
      "load read by live Varioskan fluorimetry (EC50) and Operetta",
      "high-content imaging (Emax)."
    ),
    dose_range = "Static moxifloxacin 0 (control), 0.05, 0.1, 0.5, 1.0, 5.0, 25.0, 100 mg/L",
    notes = paste(
      "Derived from multiple independent biological experiments (n >= 3)",
      "performed at least in triplicate (n = 6 in 3 independent replicates",
      "for Fig 2; n = 12-18 in Supplementary Table 1; Varioskan Z'-factor",
      "0.57). Intracellular growth rate normalised to doubling time 21.0 h",
      "(Kgmax = 0.033 /h) per Supplementary Table 5 and Methods."
    )
  )

  ini({
    lkgrow <- fixed(log(0.033))
    label("Maximal intracellular Mtb growth rate Kgmax (1/h)") # Supplementary Table 5, Control Kgmax = 0.033 /h (doubling time 21.0 h)
    lpopmax <- fixed(log(15.0))
    label("Logistic carrying capacity POPMAX of the relative Mtb load (unitless)") # not printed in the paper; maintainer-digitised from Fig 1a/1d untreated control plateau (~12-15 normalised fluorescence units at 144-168 h); see author_queries/Donnellan_2019_fluoroquinolones_tuberculosis.yaml item q1
    lkkill <- fixed(log(0.055))
    label("Maximal intracellular moxifloxacin kill rate Emax (1/h)") # Supplementary Table 5, Moxifloxacin Emax = 0.055 /h; Results text 0.055 /h intracellular (Operetta Fig 3c)
    lkc50 <- fixed(log(0.238))
    label("Moxifloxacin concentration at half-maximal intracellular kill EC50 (mg/L)") # Supplementary Table 1 (0.238 mg/L), Supplementary Table 5 (238.0 ng/mL = 0.238 mg/L), Fig 2a (0.238 ug/mL)
    addSd <- fixed(0)
    label("Additive residual SD on the relative Mtb load (unitless)") # no residual-error model reported for the intracellular fits
  })

  model({
    kgrow <- exp(lkgrow)
    popmax <- exp(lpopmax)
    kkill <- exp(lkkill)
    kc50 <- exp(lkc50)

    # Static medium moxifloxacin concentration (Emax kill driver).
    conc <- CONC_MOXIFLOXACIN_MGL
    kill <- kkill * conc / (kc50 + conc)

    # Capacity-saturated growth with Emax drug kill (Aljayyoussi 2017 / Donnellan 2019 PDi framework).
    d/dt(bacteria) <- bacteria * (kgrow * (1 - bacteria / popmax) - kill)
    bacteria(0) <- 1

    bacteria ~ add(addSd)
  })
}
