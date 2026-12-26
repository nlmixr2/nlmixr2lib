Wang_2018_voriconazole_pooled <- function() {
  description <- paste(
    "In vitro (A549 human pulmonary epithelial cells infected with Aspergillus fumigatus",
    "strains AF293 and AF26 pooled). Inhibitory sigmoid Emax model for the intracellular",
    "antifungal effect of voriconazole driven by the extracellular concentration divided by",
    "the strain MIC (Ce/MIC): E = Emin - (Emin - Emax) * (Ce/MIC)^H / (E50^H + (Ce/MIC)^H),",
    "where E is the intracellular A. fumigatus burden after 24 h as a percentage of the",
    "initial intracellular inoculum. Wang 2018 Figure 3a gives the fitted equation",
    "E = 159.4 - 143.4 * (Ce/MIC)^1.1 / (12.2^1.1 + (Ce/MIC)^1.1) (WinNonlin 4.1,",
    "R^2 = 0.9738): 159.4% surviving at zero drug, 16.0% at saturating Ce/MIC, and 50%",
    "surviving at Ce/MIC = 35.53, the PK/PD breakpoint the paper uses for its Monte Carlo",
    "dose selection. The percentage is converted to the log10 cfu scale of the sibling",
    "per-strain models by log_cfu = log10_cfu0 + log10(E / 100). No time course is",
    "modelled: the effect is read at the single 24 h incubation endpoint. Sibling models",
    "from the same paper: Wang_2018_voriconazole_AF293 and Wang_2018_voriconazole_AF26",
    "(per-strain fits on absolute Ce)."
  )
  reference <- paste(
    "Wang T, Zhang T, Meng T, Li Y, Chen L, Yang Q, Dong H, Lei J, Chen L, Dong Y. (2018).",
    "A strategy for designing voriconazole dosage regimens to prevent invasive pulmonary",
    "aspergillosis based on a cellular pharmacokinetics/pharmacodynamics model.",
    "Journal of Translational Medicine 16:157. doi:10.1186/s12967-018-1533-4.",
    "PMID 29880050; PMCID PMC5992762.",
    "Model: Methods 'Inhibitory effect sigmoid Emax model', formula 1; fitted equation:",
    "Figure 3a caption; plateaus and breakpoints: Results 'Cellular PK/PD of voriconazole'."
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
        "Numerator of the Ce/MIC driver. Wang 2018 tested 0.0155 to 64 mg/L (Methods,",
        "'Cellular pharmacodynamics of voriconazole'). For the paper's clinical",
        "application (Methods, formula 2) Ce is the epithelial-lining-fluid",
        "concentration, plasma concentration x R_ELF/plasma (11.5 +/- 6.9). Set to 0 for a",
        "drug-free well, where the predicted burden is 159.4% of the initial inoculum."
      ),
      source_name = "Ce (extracellular concentration; Wang 2018 formulas 1 and 2)"
    ),
    MIC = list(
      description = "Voriconazole minimum inhibitory concentration against the Aspergillus fumigatus strain (E-test, 48 h)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Denominator of the Ce/MIC driver. Wang 2018 Results 'Minimum inhibitory",
        "concentrations': 0.19 mg/L for AF293 and 0.064 mg/L for AF26. The Monte Carlo",
        "simulation drew MICs from the EUCAST A. fumigatus distribution (Table 2 covers",
        "0.03125-16 mg/L)."
      ),
      source_name = "MIC"
    )
  )

  population <- list(
    species = "in vitro (A549 human pulmonary epithelial cell line infected with Aspergillus fumigatus AF293 and AF26)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Aspergillus fumigatus AF293 (Fungal Genetics Stock Center reference strain, voriconazole MIC 0.19 mg/L) and AF26 (clinical isolate, MIC 0.064 mg/L); E-test MICs after 48 h on Sabouraud dextrose agar",
    system = paste(
      "A549 cells (5 x 10^5 per well, six-well plates) were exposed to conidia at a 1:5",
      "cell:conidia ratio for 3 h at 37 C, washed, and treated with nystatin for 3 h to kill",
      "adherent extracellular conidia. Infected cells were then incubated with voriconazole",
      "0.0155-64 mg/L for 24 h, lysed with 0.5% Triton X-100 and plated on Sabouraud",
      "dextrose agar. The initial intracellular inoculum was 1-2 x 10^5 cfu/mL per plate."
    ),
    disease_state = "in vitro model of the first step of invasive pulmonary aspergillosis (conidia internalised by pulmonary epithelial cells)",
    dose_range = "Static extracellular voriconazole 0.0155-64 mg/L for 24 h (Ce/MIC about 0.08-1000)",
    regions = "China (The First Affiliated Hospital of Xi'an Jiaotong University)",
    notes = paste(
      "Both strains' data are fitted together on the Ce/MIC scale (Figure 3a), because",
      "the per-strain curves overlap once Ce is expressed in multiples of the MIC",
      "(Figure 2b). Fit by WinNonlin 4.1; correlation coefficient 0.97, R^2 = 0.9738."
    )
  )

  ini({
    # Wang 2018 formula 1 (Methods 'Inhibitory effect sigmoid Emax model'):
    #   E = Emin - (Emin - Emax) * (Ce/MIC)^H / (E50^H + (Ce/MIC)^H)
    # Emin is the effect at infinitely low Ce/MIC (> 100%), Emax at
    # infinitely high Ce/MIC (< 100%). The canonical e0 is the paper's Emin
    # and the canonical increment emax is the paper's (Emin - Emax), which
    # Figure 3a prints directly as 143.4.
    #
    # Results 'Cellular PK/PD of voriconazole' gives the plateaus to two
    # decimals as 'increased by 59.36%' (Emin = 159.36) and 'suppressed by
    # 84.01%' (Emax = 15.99, so Emin - Emax = 143.37); these agree with the
    # Figure 3a equation to the rounding of its printed values, which are
    # used here so that every parameter comes from the one fitted equation.
    e0 <- 159.4
    label("Intracellular burden after 24 h at zero voriconazole as a percentage of the initial inoculum, Emin (%)") # Figure 3a caption: effect index = 159.4 - 143.4 * ...
    lemax <- log(143.4)
    label("Span from Emin to the plateau at saturating Ce/MIC as a percentage of the initial inoculum, Emin - Emax (%)") # Figure 3a caption: effect index = 159.4 - 143.4 * ...
    lec50 <- log(12.2)
    label("Ce/MIC at which the burden is halfway between Emin and Emax, E50 (unitless)") # Figure 3a caption: ... / (12.2^1.1 + (Ce/MIC)^1.1)
    lhill <- log(1.1)
    label("Hill coefficient H of the Ce/MIC-effect curve (unitless)") # Figure 3a caption: (Ce/MIC)^1.1; Results 'Cellular PK/PD of voriconazole': 'a slope of 1.10'

    # Initial intracellular burden, a design input used only to place the
    # percentage on the log10 cfu scale. Results 'Cellular pharmacodynamics
    # of voriconazole against AF293 and AF26': 1-2 x 10^5 cfu/mL per plate;
    # midpoint 1.5 x 10^5. Discussion corroborates: the 15.99% that survives
    # at the plateau is 'about 4.4 lg cfu', i.e. an initial 10^5.2 cfu/mL.
    log10_cfu0 <- fixed(5.176)
    label("Initial intracellular inoculum at 0 h, log10 of 1.5 x 10^5 (log10 CFU/mL)") # midpoint of 1-2 x 10^5 cfu/mL, Results 'Cellular pharmacodynamics of voriconazole against AF293 and AF26'

    addSd <- fixed(0)
    label("Additive residual SD on log_cfu; not reported (log10 CFU/mL)") # Figure 3a reports R^2 only, no residual SD
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD driver of formulas 1 and 2: extracellular concentration over MIC.
    ce_mic <- CONC_VORICONAZOLE_MGL / MIC

    # Intracellular burden after 24 h, % of the initial inoculum (formula 1).
    effect_pct <- e0 - emax * ce_mic^hill / (ec50^hill + ce_mic^hill)

    # Same quantity on the log10 cfu scale of the per-strain models.
    log_cfu <- log10_cfu0 + log10(effect_pct / 100)
    log_cfu ~ add(addSd)
  })
}
