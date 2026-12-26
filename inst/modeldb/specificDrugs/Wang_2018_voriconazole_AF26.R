Wang_2018_voriconazole_AF26 <- function() {
  description <- paste(
    "In vitro (A549 human pulmonary epithelial cells infected with Aspergillus fumigatus",
    "clinical isolate AF26, voriconazole MIC 0.064 mg/L). Static concentration-effect model",
    "for the intracellular antifungal activity of voriconazole: the 24 h change in",
    "intracellular A. fumigatus colony-forming units (log10 cfu) relative to the initial",
    "intracellular inoculum, as a sigmoid function of the extracellular voriconazole",
    "concentration with the slope fixed at 1. e0 is the growth at zero drug (log10 cfu",
    "increase), emax the span from e0 to the maximal kill; Wang 2018 Table 1 reports the",
    "plateaus as Emin = 0.20 and Emax = -0.84 log10 cfu, so emax = 0.20 - (-0.84) = 1.04.",
    "No time course is modelled: the effect is read at the single 24 h incubation endpoint",
    "and added to the initial intracellular burden. Sibling models from the same paper:",
    "Wang_2018_voriconazole_AF293 (reference strain) and Wang_2018_voriconazole_pooled",
    "(both strains on the Ce/MIC scale)."
  )
  reference <- paste(
    "Wang T, Zhang T, Meng T, Li Y, Chen L, Yang Q, Dong H, Lei J, Chen L, Dong Y. (2018).",
    "A strategy for designing voriconazole dosage regimens to prevent invasive pulmonary",
    "aspergillosis based on a cellular pharmacokinetics/pharmacodynamics model.",
    "Journal of Translational Medicine 16:157. doi:10.1186/s12967-018-1533-4.",
    "PMID 29880050; PMCID PMC5992762.",
    "Model: Methods 'Cellular pharmacodynamics of voriconazole' (sigmoid model with a slope",
    "of -1, GraphPad Prism 5); parameters: Table 1, AF26 row; MIC: Results 'Minimum",
    "inhibitory concentrations'."
  )
  vignette <- "Wang_2018_voriconazole"
  units <- list(
    time = "h",
    dosing = "mg/L (extracellular voriconazole concentration, supplied as a covariate)",
    concentration = "log10 cfu/mL (observation)"
  )

  covariateData <- list(
    CONC_VORICONAZOLE_MGL = list(
      description = "Static extracellular voriconazole concentration in the culture medium of the infected A549 cells over the 24 h incubation",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Wang 2018 tested 0.0155 to 64 mg/L (Methods, 'Cellular pharmacodynamics of",
        "voriconazole'), chosen to span the voriconazole epithelial-lining-fluid",
        "concentrations reported in transplant patients. Set to 0 for a drug-free well,",
        "where the predicted 24 h change equals e0."
      ),
      source_name = "Ce (extracellular concentration; Wang 2018 Methods and Figure 2a)"
    )
  )

  population <- list(
    species = "in vitro (A549 human pulmonary epithelial cell line infected with Aspergillus fumigatus AF26)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Aspergillus fumigatus AF26 (clinical isolate, Department of Laboratory, The First Affiliated Hospital of Xi'an Jiaotong University); voriconazole E-test MIC 0.064 mg/L after 48 h on Sabouraud dextrose agar",
    system = paste(
      "A549 cells (5 x 10^5 per well, six-well plates) were exposed to conidia at a 1:5",
      "cell:conidia ratio for 3 h at 37 C, washed, and treated with nystatin for 3 h to kill",
      "adherent extracellular conidia. Infected cells were then incubated with voriconazole",
      "for 24 h, lysed with 0.5% Triton X-100 and plated on Sabouraud dextrose agar. The",
      "initial intracellular inoculum was 1-2 x 10^5 cfu/mL per plate. LDH release stayed",
      "below 11.5% across 0.0155-64 mg/L, so cell viability was not affected."
    ),
    disease_state = "in vitro model of the first step of invasive pulmonary aspergillosis (conidia internalised by pulmonary epithelial cells)",
    dose_range = "Static extracellular voriconazole 0.0155-64 mg/L for 24 h",
    regions = "China (The First Affiliated Hospital of Xi'an Jiaotong University)",
    notes = paste(
      "Data are means of three independent experiments, duplicate plate counts each",
      "(Methods, 'Statistical analysis'). Fit R^2 = 0.9828 (Table 1)."
    )
  )

  ini({
    # Wang 2018 Methods 'Cellular pharmacodynamics of voriconazole': the
    # 24 h change in cfu from the initial intracellular inoculum, plotted
    # against log10 Ce, "were fitted with a sigmoid model having a slope of
    # -1" (GraphPad Prism 5). In linear concentration this is
    #   dlog10cfu = Emin + (Emax - Emin) * Ce / (EC50 + Ce)
    # with Emin the plateau at zero drug and Emax the plateau at infinite
    # drug. Written with the canonical increment emax = Emin - Emax.
    e0 <- 0.20
    label("Change in intracellular cfu over 24 h at zero voriconazole, e0 (log10 CFU/mL)") # Table 1, AF26 row, 'Emin' = 0.20 (95% CI 0.16-0.24) lg cfu
    lemax <- log(1.04)
    label("Span from e0 to the maximal-kill plateau, emax (log10 CFU/mL)") # Table 1, AF26 row: Emin - Emax = 0.20 - (-0.84) = 1.04 lg cfu; 'Emax' = -0.84 (95% CI -0.89 to -0.78)
    lec50 <- log(2.11)
    label("Extracellular voriconazole concentration at half the span, ec50 (mg/L)") # Table 1, AF26 row, EC50 = 2.11 mg/L (95% CI 1.63-2.73)
    lhill <- fixed(log(1))
    label("Hill coefficient of the concentration-effect curve (unitless)") # Methods: 'sigmoid model having a slope of -1'; Table 1 footnote c: 'slope factor of -1'

    # Initial intracellular burden, a design input. Results 'Cellular
    # pharmacodynamics of voriconazole against AF293 and AF26': 'The initial
    # intracellular inoculum (at 0 h) was 1-2 x 10^5 cfu/mL per plate'; the
    # midpoint 1.5 x 10^5 is used. Set it to the inoculum being simulated.
    log10_cfu0 <- fixed(5.176)
    label("Initial intracellular inoculum at 0 h, log10 of 1.5 x 10^5 (log10 CFU/mL)") # midpoint of 1-2 x 10^5 cfu/mL, Results 'Cellular pharmacodynamics of voriconazole against AF293 and AF26'

    addSd <- fixed(0)
    label("Additive residual SD on log_cfu; not reported (log10 CFU/mL)") # Table 1 reports R^2 only, no residual SD
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    ce <- CONC_VORICONAZOLE_MGL

    # Change in intracellular log10 cfu from 0 h to 24 h; e0 at zero drug,
    # approaching e0 - emax (= Emax = -0.84) at saturating concentration.
    dlog10cfu <- e0 - emax * ce^hill / (ce^hill + ec50^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
