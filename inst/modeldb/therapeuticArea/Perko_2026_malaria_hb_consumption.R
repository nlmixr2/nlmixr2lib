Perko_2026_malaria_hb_consumption <- function() {
  description <- paste(
    "QSP (in vitro). Minimal Lotka-Volterra predator-prey model of",
    "intracellular hemoglobin (Hb) consumption by Plasmodium falciparum",
    "(strain NF54) across the 48-h asexual blood-stage cycle, fitted to",
    "single-cell quantitative-phase-imaging measurements of host-cell Hb",
    "in cultured human O+ red blood cells. Host-cell Hb is the prey and",
    "parasite biomass the predator: d(hb)/dt = -c * hb * parasites,",
    "d(parasites)/dt = (aconv * c) * hb * parasites, with the effective",
    "consumption rate c drawn per cell from a bimodal mixture (a 90%",
    "low-rate subpopulation and a 10% roughly threefold-higher subpopulation,",
    "rxode2 mix()). Between-cell variability in the pre-infection Hb content",
    "of uninfected red cells (CV ~17%) is carried as log-normal IIV on the",
    "initial Hb; this host heterogeneity, amplified non-linearly by the",
    "dynamics, reproduces the observed spread in Hb consumption (Fig. 4).",
    "Hb is on a scale normalised to the mean uninfected red-cell Hb (= 1),",
    "parasite biomass on an arbitrary scale with initial biomass 1; there is",
    "no drug input and no residual-error model (deterministic fit to the",
    "stage-ordered mean trajectory, R^2 = 0.987).",
    sep = " "
  )
  reference <- paste(
    "Perko JR, Singh A, Lopez SI, Estrada A, Singh S, Moser JM, Haupfear K,",
    "Klarmann GJ, Tuson SJ, Ho VB, Luckhart S, Vasdekis AE. Non-genetic red",
    "blood cell variability can modulate hemoglobin consumption by",
    "intracellular Plasmodium falciparum. mSystems. 2026.",
    "doi:10.1128/msystems.00554-26. Equations 4-9 of Materials and Methods;",
    "parameter values from the paragraph following equation 9.",
    sep = " "
  )
  vignette <- "Perko_2026_malaria_hb_consumption"

  paper_specific_parameters <- c("gcons_low", "gcons_high", "aconv")

  units <- list(
    time = "h",
    dosing = "none (no drug; initial parasite biomass is set in the model)",
    concentration = paste(
      "normalised host-cell hemoglobin (1 = mean [Hb] of uninfected red",
      "cells); parasite biomass on an arbitrary scale with initial value 1"
    )
  )

  covariateData <- list()

  compartmentData <- list(
    hb = list(
      analyte = "Intracellular host-cell hemoglobin (prey), y(t)",
      units = "normalised to mean uninfected red-cell [Hb] (= 1)",
      specimen = "tissue",
      verified = TRUE
    ),
    parasites = list(
      analyte = "Intraerythrocytic P. falciparum biomass (predator), x(t)",
      units = "arbitrary biomass scale (initial value 1)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (Plasmodium falciparum NF54 in cultured human O+ red blood cells)",
    n_subjects = 0L,
    n_studies = 1L,
    disease_state = "P. falciparum asexual blood-stage infection (in vitro culture)",
    dose_range = "none (no drug)",
    notes = paste(
      "Single-cell hemoglobin was measured by spatial-light-interferometric",
      "quantitative-phase imaging in ~1,130 observations per condition from a",
      "single commercial O+ donor lot (Grifols); parasite stages R, LR-ET, T",
      "and schizont were mapped to 13, 26, 32 and 43 h post-invasion. The",
      "model parameters were fitted to the stage-ordered mean Hb trajectory",
      "(Fig. 4a) and the between-cell initial-Hb distribution was taken from",
      "the uninfected red cells (CV 17.1% in [Hb]). The mixture fraction f =",
      "0.9 (low-rate subpopulation) is a fitted population parameter; the",
      "per-cell subpopulation is set with a 'mixest' data column (1 = low,",
      "2 = high) at simulation time."
    )
  )

  ini({
    # Effective Hb-consumption rate g = c * x0 (equation 7). With the initial
    # parasite biomass x0 = 1 the model's rate constant c equals g. The paper
    # reports a bimodal distribution: a low-rate subpopulation and a roughly
    # threefold-higher subpopulation (text following equation 9). Both are in
    # 1/h: the printed 'day^-1' unit on g_low is a typo, since the paper
    # states the high rate is ~threefold the low (1.1e-5 / 3.5e-6 = 3.1) and
    # the fit is against the hour time axis of Fig. 4a.
    gcons_low <- fixed(3.5e-6)
    label("Effective Hb-consumption rate, low subpopulation (1/h)") # Text after eq. 9: 'glow ~ 3.5e-6'
    gcons_high <- fixed(1.1e-5)
    label("Effective Hb-consumption rate, high subpopulation (1/h)") # Text after eq. 9: 'ghigh ~ 1.1e-5 h^-1'

    # Mixture weight. Equation 8 writes the mean as f * (low) + (1 - f) *
    # (high) with f = 0.9, so cohort 1 is the low-rate subpopulation and takes
    # the fraction f.
    p_cohort1 <- fixed(0.9)
    label("Probability of the low-consumption subpopulation (fraction)") # Text after eq. 9: 'f = 0.9'

    # Dimensionless conversion/yield constant a (equation 6, a = d / (c * x0)).
    # The paper reports the product a * y0 ~ 90,820 for the mean trajectory
    # (y0 = 1 on the normalised scale), so a = 90,820; the biomass-conversion
    # rate d = aconv * c. Holding a fixed while the initial Hb y0 varies per
    # cell makes a * y0 vary with host heterogeneity, which is the amplifying
    # mechanism the paper describes.
    aconv <- fixed(90820)
    label("Hb-to-biomass conversion constant a = d/(c*x0) (unitless)") # Text after eq. 9: 'a * y0 ~ 90,820' with y0 = 1

    # Pre-infection host-cell Hb, normalised to the mean uninfected red cell
    # (= 1). The between-cell spread is the uninfected-[Hb] CV of 17.1%
    # (Results: 'CV ~17% in uninfected RBCs'); log-normal omega^2 =
    # log(1 + CV^2).
    le0 <- fixed(log(1))
    label("Log typical initial host-cell hemoglobin, normalised to mean uninfected cell = 1 (unitless)") # Normalised scale; Fig. 4a y-axis is [Hb]/[Hb](t=0)
    etale0 ~ 0.028945
    label("IIV on initial host-cell hemoglobin") # Results: uninfected [Hb] CV 17.1%; log(1 + 0.171^2)
  })

  model({
    # Per-cell effective consumption rate drawn from the bimodal mixture
    # (equation 8). mix() assigns one subpopulation per subject; a 'mixest'
    # data column (1 = low, 2 = high) pins it at simulation time.
    crate <- mix(gcons_low, p_cohort1, gcons_high)

    # Initial conditions: host-cell Hb carries the between-cell variability,
    # parasite biomass starts at 1 (x0, the normalising scale for g and a).
    e0 <- exp(le0 + etale0)
    hb(0) <- e0
    parasites(0) <- 1

    # Lotka-Volterra predator-prey system (equations 4-5). c is the per-capita
    # Hb-consumption rate; d = aconv * c converts consumed Hb into biomass.
    d/dt(hb) <- -crate * hb * parasites
    d/dt(parasites) <- aconv * crate * hb * parasites

    # Observed readout: host-cell Hb normalised to its own initial value, the
    # quantity plotted in Fig. 4a ([Hb]/[Hb] at t = 0).
    hb_norm <- hb / e0
  })
}
