Jamieson_2025_legionella_intracellular <- function() {
  description <- paste0(
    "QSP (in vitro, U937-derived human macrophages). Piecewise logistic ",
    "model of intracellular Legionella replication inside one infected ",
    "macrophage (Jamieson 2025, Eq. 3.1): the intracellular count is held at ",
    "one organism for the first hour after phagocytosis, while the bacterium ",
    "adapts and forms its Legionella-containing phagosome, and then grows ",
    "logistically at rate kgrow towards the per-macrophage carrying capacity ",
    "popmax. Written here as the equivalent ODE with ",
    "bacteria_intracellular(0) = 1, which integrates to Eq. 3.1 exactly. The ",
    "mean rupture size used by the host-level model ",
    "modellib('Jamieson_2025_legionella_withinhost') is this curve evaluated ",
    "at the median macrophage rupture time 1 / delta, reported here as ",
    "burst_size_pred. Fitted by nonlinear least squares to the mean ",
    "intracellular count at 1, 24, 48 and 72 h in U937-derived human ",
    "macrophages (Xiong 2017), three replicate experiments; no ",
    "between-subject variability and no residual error are reported."
  )

  reference <- paste(
    "Jamieson N, Charalambous C, Schultz DM, Hall I. (2025).",
    "A within-host birth-death and time-dose-response model for",
    "Legionnaires' disease. R Soc Open Sci 12(8):250226.",
    "doi:10.1098/rsos.250226. PMC12368862.",
    "Structural model: Eq. 3.1 and Figure 2b.",
    "Parameter estimates: Table 3, at the full precision carried in the",
    "authors' deposited code (github.com/NyallJamieson/WH-paper,",
    "Zenodo doi:10.5281/zenodo.15528397,",
    "'Parameter point estimates and plots.R').",
    "Intracellular-growth data: Xiong L, Yamasaki S, Chen H, Shi L, Mo Z.",
    "(2017) Biol Pharm Bull 40:1035-1042. doi:10.1248/bpb.b17-00033.",
    sep = " "
  )

  vignette <- "Jamieson_2025_legionella"

  # The per-macrophage intracellular bacterial load has no canonical
  # compartment.
  paper_specific_compartments <- c("bacteria_intracellular")
  paper_specific_parameters <- c(
    "burst_size_pred",
    "t_adapt"
  )

  units <- list(
    time = "h",
    dosing = "bacteria (not dosed; the state starts at the single engulfed organism)",
    concentration = "bacteria per macrophage (a count, not a concentration)"
  )

  compartmentData <- list(
    bacteria_intracellular = list(
      analyte = "Legionella pneumophila, intracellular, within one infected macrophage",
      units = "bacteria per macrophage",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (U937-derived human macrophages)",
    n_subjects = 3L,
    disease_state = "U937-derived human macrophages infected with Legionella pneumophila in culture; extracellular bacteria washed off before counting.",
    notes = paste0(
      "Three replicate experiments, averaged to one mean intracellular count ",
      "per time point at 1, 24, 48 and 72 h post-infection (Xiong 2017, as ",
      "reproduced in the authors' code: 1, 59.41733, 161.69467 and 189.78458 ",
      "Legionella per macrophage). Aggregate data only; no individual-level ",
      "data and no between-subject variability."
    )
  )

  ini({
    lpopmax <- fixed(log(177.95295))
    label("Carrying capacity of one macrophage for intracellular Legionella Psi (organisms/cell)") # Table 3 Psi = 177.953 (159.958, 195.903) bacteria; code A = 177.95295 (nls SE 9.08241)
    lkgrow <- fixed(log(0.19242))
    label("Logistic growth rate of intracellular Legionella omega (1/h)") # Table 3 omega = 0.192 (0.165, 0.219) 1/h; code w = 0.19242 (nls SE 0.01391); doubling time log(2) / omega = 3.6 h
    t_adapt <- fixed(1)
    label("Delay before replication begins, while the bacterium adapts and forms its Legionella-containing phagosome (h)") # Eq. 3.1: g(t) = 1 for 0 <= t <= 1
    lkdeath_infected <- fixed(log(0.04050593))
    label("Rupture rate of an infected macrophage lambda, used only to place the median rupture time 1 / lambda on this curve (1/h)") # Table 3 lambda = 0.041 1/h; code params lambda = 0.04050593
  })

  model({
    popmax <- exp(lpopmax)
    kgrow <- exp(lkgrow)
    kdeath_infected <- exp(lkdeath_infected)

    # Eq. 3.1 as an ODE. Integrating from bacteria_intracellular(1) = 1 gives
    # popmax / (1 + (popmax - 1) * exp(-kgrow * (t - t_adapt))) for t > t_adapt,
    # which is Eq. 3.1 exactly.
    d/dt(bacteria_intracellular) <- (t > t_adapt) * kgrow *
      bacteria_intracellular * (1 - bacteria_intracellular / popmax)
    bacteria_intracellular(0) <- 1

    # Mean rupture size: Eq. 3.1 evaluated at the median rupture time 1 / delta.
    burst_size_pred <- popmax /
      (1 + (popmax - 1) * exp(-kgrow * (1 / kdeath_infected - t_adapt)))
  })
}
