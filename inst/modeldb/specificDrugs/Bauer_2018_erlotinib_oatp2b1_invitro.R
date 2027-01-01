Bauer_2018_erlotinib_oatp2b1_invitro <- function() {
  description <- paste(
    "In vitro (A431 human epidermoid carcinoma cells stably overexpressing human",
    "OATP2B1/SLCO2B1). Modified Michaelis-Menten plus non-saturable passive-diffusion",
    "cellular uptake velocity model for OATP2B1-specific (vector-control subtracted)",
    "uptake of [11C]erlotinib across 0.05-2.05 uM at pH 7.4 and 37 C (7.5 min",
    "incubation; Bauer 2018 Supplementary Methods Eq. 1 and Figure 5c).",
    "Static concentration-velocity model driven by the transport-buffer erlotinib",
    "concentration covariate CP_ERLOTINIB_UM (umol/L), outputting total cellular",
    "uptake velocity v_uptake (pmol/min/10^6 cells) as the sum of a saturable",
    "high-affinity low-capacity OATP2B1 component (Km = 0.324 uM, Vmax = 0.212",
    "pmol/min/10^6 cells) and a linear non-saturable component (P_dif = 0.103",
    "uL/min/10^6 cells). No inter-individual variability or residual error is",
    "reported (single concentration-response experiment fitted in GraphPad Prism).",
    "Companion model Bauer_2018_erlotinib carries the human [11C]erlotinib liver",
    "PET compartmental PK model from the same paper.",
    sep = " "
  )

  reference <- paste(
    "Bauer M, Matsuda A, Wulkersdorfer B, Philippe C, Traxl A, Ozvegy-Laczka C,",
    "Stanek J, Nics L, Klebermass EM, Poschner S, Jager W, Patik I, Bakos E,",
    "Szakacs G, Wadsak W, Hacker M, Zeitlinger M, Langer O.",
    "Influence of OATPs on Hepatic Disposition of Erlotinib Measured With",
    "Positron Emission Tomography.",
    "Clin Pharmacol Ther. 2018;104(1):139-147.",
    "doi:10.1002/cpt.888. PMID: 28940241. PMCID: PMC6083370.",
    "Model equation: Supplementary Methods Equation 1 (citing Hirano et al. 2004,",
    "J Pharmacol Exp Ther 311:139-146).",
    "Parameter estimates (+/- SE): Figure 5c panel annotation (Km also printed",
    "in Results 'In vitro uptake experiments', p. 142).",
    sep = " "
  )

  vignette <- "Bauer_2018_erlotinib"

  units <- list(
    time = "min",
    dosing = "(none; static in vitro concentration-velocity model driven by buffer erlotinib concentration covariate CP_ERLOTINIB_UM)",
    concentration = "(output v_uptake is OATP2B1-specific erlotinib uptake velocity in pmol/min per 10^6 cells; driving covariate CP_ERLOTINIB_UM is erlotinib concentration in transport buffer in umol/L)"
  )

  covariateData <- list(
    CP_ERLOTINIB_UM = list(
      description = "Erlotinib concentration in the transport buffer during the 7.5-min cellular uptake incubation",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supplementary Methods 'In vitro uptake experiments' and Figure 5c:",
        "0.05 uM [11C]erlotinib (~2 MBq/well) plus 0, 50, 100, 200, 400, 700,",
        "1000, or 2000 nM unlabelled erlotinib (total 0.05-2.05 uM) in HBSS +",
        "10 mM HEPES (pH 7.4, 37 C) supplemented with 0.002% (v/v) polysorbate-80.",
        "Set to 0 for a zero-substrate reference where v_uptake = 0.",
        sep = " "
      ),
      source_name = "S"
    )
  )

  population <- list(
    species = "in vitro (A431 human epidermoid carcinoma cells stably overexpressing human OATP2B1/SLCO2B1)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "not applicable (in vitro)",
    dose_range = "0.05-2.05 uM erlotinib in transport buffer (7.5 min incubation at pH 7.4, 37 C)",
    notes = paste(
      "A431 cells stably overexpressing human OATP2B1 (SLCO2B1) seeded at",
      "5 x 10^5 cells/well in 24-well plates for 24 h (Supplementary Methods).",
      "OATP2B1-specific uptake was obtained by subtracting uptake in empty-vector",
      "control cells from uptake in OATP2B1-overexpressing cells. Concentration-",
      "dependency experiment performed once with three technical replicates per",
      "concentration (Figure 5c caption). Fitted by nonlinear regression in",
      "GraphPad Prism 6.0.",
      sep = " "
    )
  )

  paper_specific_compartments <- c("v_uptake")

  ini({
    # Modified Michaelis-Menten plus linear passive-diffusion uptake kinetics
    # (Supplementary Methods Eq. 1; point estimates +/- SE printed in Figure 5c).
    # Note: lvmax and lcl_passive_diffusion are per 10^6 cells, not per subject.
    lvmax <- log(0.212)
    label("Maximum saturable OATP2B1 uptake velocity V_max; per 10^6 cells (pmol/min)") # Figure 5c panel annotation: V_max = 0.212 +/- 0.076 pmol/min/10^6 cells

    lkm <- log(0.324)
    label("Michaelis constant K_m of saturable OATP2B1 erlotinib uptake (umol/L)") # Results p. 142 and Figure 5c panel annotation: K_m = 0.324 +/- 0.182 uM

    lcl_passive_diffusion <- log(0.103)
    label("Non-saturable passive-diffusion uptake clearance P_dif; per 10^6 cells (uL/min)") # Figure 5c panel annotation: P_dif = 0.103 +/- 0.030 uL/min/10^6 cells

    # Residual error not reported by GraphPad Prism nonlinear regression; held at 0.
    addSd <- fixed(0)
    label("Additive residual SD on cellular uptake velocity; not reported, per 10^6 cells (pmol/min)") # Supplementary Methods: GraphPad Prism 6.0 nonlinear regression; residual SD not reported
  })

  model({
    vmax <- exp(lvmax)
    km <- exp(lkm)
    cl_passive_diffusion <- exp(lcl_passive_diffusion)

    # Supplementary Methods Eq. 1: v = Vmax * S / (Km + S) + Pdif * S
    # Units: (pmol/min/10^6 cells) * (uM / uM) + (uL/min/10^6 cells) * (pmol/uL)
    #      = pmol/min/10^6 cells (since 1 uM = 1 umol/L = 1 pmol/uL).
    v_saturable <- vmax * CP_ERLOTINIB_UM / (km + CP_ERLOTINIB_UM)
    v_nonsaturable <- cl_passive_diffusion * CP_ERLOTINIB_UM
    v_uptake <- v_saturable + v_nonsaturable

    v_uptake ~ add(addSd)
  })
}
