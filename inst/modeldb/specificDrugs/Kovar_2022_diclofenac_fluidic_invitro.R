Kovar_2022_diclofenac_fluidic_invitro <- function() {
  description <- paste(
    "In vitro (16HBE human bronchial epithelial cell line). Twelve-",
    "compartment in-silico model of the MultiCompartmental Bioreactor",
    "(MCmB) QuasiVivo QV600 fluidic system for diclofenac permeation",
    "across a 16HBE lung-cell barrier (Kovar 2022). An apical circuit",
    "(reservoir -> tube -> lung chamber apical -> sampling port -> tube ->",
    "reservoir) and a basolateral circuit (lung chamber basolateral ->",
    "tube -> second chamber -> sampling port -> tube -> reservoir -> tube)",
    "are each driven by a fixed medium flow Q (200 uL/min), and the apical",
    "and basolateral lung-chamber compartments exchange through the",
    "apparent permeability papp_diclofenac scaled by the membrane area",
    "(Equations 3-5). All volumes and the flow are fixed to experimentally",
    "determined values; papp_diclofenac is the static cell-barrier",
    "permeability reduced by the estimated fluidic adaptation factor",
    "F = 0.17 (P16 = 2.35e-4 cm/min). A 1.5 umol dose enters the apical",
    "reservoir. Observed apical/basolateral concentrations are the sampling",
    "ports (C2 and C9). Sampling-induced reservoir volume loss (Methods",
    "4.10) is not encoded; see the vignette. Static companion model:",
    "Kovar_2022_diclofenac_static_invitro."
  )
  reference <- paste(
    "Kovar L, Wien L, Selzer D, Kohl Y, Bals R, Lehr T.",
    "In Vitro-In Silico Modeling of Caffeine and Diclofenac Permeation in",
    "Static and Fluidic Systems with a 16HBE Lung Cell Barrier.",
    "Pharmaceuticals (Basel). 2022;15(2):250. doi:10.3390/ph15020250.",
    "Fluidic model ODEs: Equations 3-5 and compartment layout Figure 8",
    "(Materials and Methods 4.10). Compartment volumes and flow rate:",
    "Materials and Methods 4.10. Fluidic adaptation factor F = 0.17 and",
    "resulting P16 = 2.35e-4 cm/min: Results 2.2 and Discussion.",
    sep = " "
  )
  vignette <- "Kovar_2022_caffeine_diclofenac_permeation"
  dosing <- "apical_reservoir"
  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = "uM"
  )

  # Bookkeeping: the twelve fluidic plumbing compartments of Figure 8 (lung
  # chamber halves, sampling ports, reservoirs and connecting tubes) are
  # device compartments, not biological ones.
  paper_specific_compartments <- c(
    "lung_apical",
    "apical_port",
    "apical_tube1",
    "apical_reservoir",
    "apical_tube2",
    "lung_basolateral",
    "baso_tube1",
    "second_chamber",
    "baso_port",
    "baso_tube2",
    "baso_reservoir",
    "baso_tube3"
  )

  compartmentData <- list(
    lung_apical = list(analyte = "diclofenac", units = "nmol", specimen = "culture medium", verified = TRUE),
    apical_port = list(analyte = "diclofenac", units = "nmol", specimen = "culture medium", verified = TRUE),
    apical_tube1 = list(analyte = "diclofenac", units = "nmol", specimen = "culture medium", verified = TRUE),
    apical_reservoir = list(analyte = "diclofenac", units = "nmol", specimen = "culture medium", verified = TRUE),
    apical_tube2 = list(analyte = "diclofenac", units = "nmol", specimen = "culture medium", verified = TRUE),
    lung_basolateral = list(analyte = "diclofenac", units = "nmol", specimen = "culture medium", verified = TRUE),
    baso_tube1 = list(analyte = "diclofenac", units = "nmol", specimen = "culture medium", verified = TRUE),
    second_chamber = list(analyte = "diclofenac", units = "nmol", specimen = "culture medium", verified = TRUE),
    baso_port = list(analyte = "diclofenac", units = "nmol", specimen = "culture medium", verified = TRUE),
    baso_tube2 = list(analyte = "diclofenac", units = "nmol", specimen = "culture medium", verified = TRUE),
    baso_reservoir = list(analyte = "diclofenac", units = "nmol", specimen = "culture medium", verified = TRUE),
    baso_tube3 = list(analyte = "diclofenac", units = "nmol", specimen = "culture medium", verified = TRUE)
  )

  population <- list(
    species = "in vitro (16HBE human bronchial epithelial cell line)",
    n_subjects = NA_integer_,
    disease_state = "n/a (in-vitro fluidic MCmB QuasiVivo QV600 permeation assay)",
    dose_range = "100 uM diclofenac applied to the apical circuit (1.5 umol in 15 mL)",
    notes = paste(
      "Fluidic permeation study in the MCmB QuasiVivo QV600 (Kirkstall),",
      "apical and basolateral circuits each 15 mL at t = 0, continuous",
      "200 uL/min flow via a peristaltic pump, 16HBE insert (0.4 um pore,",
      "0.6 cm2) cultured 5 days then placed in the chamber. The dose was",
      "injected at the apical sampling port followed by 0.5 mL rinse and so",
      "is assumed to start in the apical reservoir (C4). 500 uL samples",
      "were drawn without replacement from both circuits at 15 min, 1.25 h,",
      "2 h, 22 h, 24 h, 46 h, 48 h and 72 h, reducing the reservoir volumes",
      "over the run. Mean of n = 3 (diclofenac) replicate experiments.",
      "Measured apical diclofenac barely declined and was overpredicted by",
      "the model (Figure 3b / Figure 5b)."
    )
  )

  ini({
    # -------------------------------------------------------------------
    # Fluidic apparent permeability P16 (cm/min). Derived as the static
    # cell-barrier permeability (1.38e-3 cm/min) multiplied by the
    # estimated fluidic adaptation factor F = 0.17, giving 2.35e-4 cm/min.
    # Transfer was overpredicted in the fluidic system when the unadjusted
    # static permeability was used; F was estimated by maximum likelihood
    # (Equation 7) to describe the fluidic cell data.
    # -------------------------------------------------------------------
    papp_diclofenac <- 2.35e-4
    label("Diclofenac fluidic apparent permeability P16, 16HBE barrier (cm/min)") # Results 2.2 / Discussion: P16 diclofenac = F(0.17) x P12(1.38e-3) = 2.35e-4 cm/min

    # Residual error carried over from the static cell experiment
    # (Materials and Methods 4.11); no additional fluidic-system
    # variability was estimated. Table 1 cell variances; SD = sqrt(var).
    propSd <- 0.0772
    label("Proportional residual error SD (fraction)") # Table 1 cell: sigma_p^2 = 0.00596; SD = sqrt(0.00596) = 0.0772 (carried over, Methods 4.11)
    addSd <- 1.543
    label("Additive residual error SD (uM)") # Table 1 cell: sigma_a^2 = 2.38 uM^2; SD = sqrt(2.38) = 1.543 uM (carried over, Methods 4.11)
    propSd_Cc_basolateral <- 0.0772
    label("Proportional residual error SD, basolateral (fraction)") # Table 1 cell sigma_p^2 = 0.00596 (same pooled estimate as apical)
    addSd_Cc_basolateral <- 1.543
    label("Additive residual error SD, basolateral (uM)") # Table 1 cell sigma_a^2 = 2.38 uM^2 (same pooled estimate as apical)
  })

  model({
    # Fixed experimental geometry and flow (Materials and Methods 4.10).
    area <- 0.6 # cm^2 filter membrane area in the lung chamber
    # Compartment volumes (mL) at t = 0, Vj for compartment Cj.
    v1 <- 1.5 # C1 lung chamber, apical
    v2 <- 0.53 # C2 apical sampling port + preceding tubes
    v3 <- 0.53 # C3 tube: apical port -> apical reservoir
    v4 <- 11.62 # C4 apical medium reservoir (dose enters here)
    v5 <- 0.82 # C5 tube: apical reservoir -> lung chamber
    v6 <- 2 # C6 lung chamber, basolateral
    v7 <- 0.44 # C7 tube: lung basolateral -> second chamber
    v8 <- 2.5 # C8 second chamber (for additional tissue)
    v9 <- 0.49 # C9 basolateral sampling port + preceding tubes
    v10 <- 0.53 # C10 tube: basolateral port -> basolateral reservoir
    v11 <- 8.49 # C11 basolateral medium reservoir
    v12 <- 0.55 # C12 tube: basolateral reservoir -> lung chamber

    # papp [cm/min] * area [cm^2] = [mL/min]; * 60 = [mL/h] permeation
    # clearance. Flow Q = 0.2 mL/min; q60 = 12 mL/h on the hour grid.
    perm_cl <- papp_diclofenac * area * 60
    q60 <- 0.2 * 60

    # Compartment concentrations (uM = nmol/mL).
    c1 <- lung_apical / v1
    c2 <- apical_port / v2
    c3 <- apical_tube1 / v3
    c4 <- apical_reservoir / v4
    c5 <- apical_tube2 / v5
    c6 <- lung_basolateral / v6
    c7 <- baso_tube1 / v7
    c8 <- second_chamber / v8
    c9 <- baso_port / v9
    c10 <- baso_tube2 / v10
    c11 <- baso_reservoir / v11
    c12 <- baso_tube3 / v12

    # Apical circuit flow loop C4 -> C5 -> C1 -> C2 -> C3 -> C4, with the
    # apical<->basolateral barrier at the lung chamber (Equations 3, 5).
    d/dt(lung_apical) <- perm_cl * (c6 - c1) + q60 * (c5 - c1)
    d/dt(apical_port) <- q60 * (c1 - c2)
    d/dt(apical_tube1) <- q60 * (c2 - c3)
    d/dt(apical_reservoir) <- q60 * (c3 - c4)
    d/dt(apical_tube2) <- q60 * (c4 - c5)

    # Basolateral circuit flow loop C6 -> C7 -> C8 -> C9 -> C10 -> C11 ->
    # C12 -> C6 (Equations 4, 5).
    d/dt(lung_basolateral) <- perm_cl * (c1 - c6) + q60 * (c12 - c6)
    d/dt(baso_tube1) <- q60 * (c6 - c7)
    d/dt(second_chamber) <- q60 * (c7 - c8)
    d/dt(baso_port) <- q60 * (c8 - c9)
    d/dt(baso_tube2) <- q60 * (c9 - c10)
    d/dt(baso_reservoir) <- q60 * (c10 - c11)
    d/dt(baso_tube3) <- q60 * (c11 - c12)

    # Reported apical and basolateral concentrations are the sampling
    # ports C2 and C9 (Figure 3/4 captions).
    Cc <- c2
    Cc_basolateral <- c9

    Cc ~ add(addSd) + prop(propSd)
    Cc_basolateral ~ add(addSd_Cc_basolateral) + prop(propSd_Cc_basolateral)
  })
}
