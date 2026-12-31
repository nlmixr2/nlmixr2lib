Chandrasekaran_2021_staph_aureus <- function() {
  description <- "QSP. Deterministic two-compartment (2C) model of Staphylococcus aureus growth on human skin (Chandrasekaran 2021, Eqs. 1-2): inoculated bacteria enter an un-adjusted (lag-phase) state that dies (r1) or transitions (r2) to a host-adjusted state with logistic growth (r3, carrying capacity imax). The inoculum (CFU) is dosed into the unadjusted state; states are amounts in CFU on the inoculated area A, so the paper's densities are amount / area. Includes the two no-alcohol (soap-washed skin) hypotheses through the hyp_soap switch: r1* (faster death of un-adjusted bacteria) and rmf (resident-microflora death of both states). The mean of the stochastic model Chandrasekaran_2021_staph_aureus_tauleap, which carries the dose-response (unaffected / carrier / lesion) probabilities. No between-subject variability or residual error (fitted by least squares on log10 density)."
  reference <- paste(
    "Chandrasekaran S, Jiang SC. (2021). A dose response model for",
    "Staphylococcus aureus. Sci Rep 11:12542. doi:10.1038/s41598-021-91822-y.",
    "Inoculation area and fitted no-alcohol hypothesis constants from the",
    "authors' deposited code (github.com/JiangLabUCI/TwoCompartment,",
    "commit 0d60af6).",
    sep = " "
  )
  vignette <- "Chandrasekaran_2021_staph_aureus"

  # The un-adjusted (S1) and host-adjusted (S2) bacterial states have no canonical compartment analogue.
  paper_specific_compartments <- c("unadjusted", "adjusted")
  paper_specific_parameters <- c(
    "area_skin_inoculated",
    "dens_max",
    "hyp_soap",
    "k_unadjusted_adjusted",
    "klogis"
  )

  dosing <- "unadjusted"

  units <- list(
    time = "day",
    dosing = "CFU (Staphylococcus aureus colony-forming units applied to the skin)",
    concentration = "CFU for the unadjusted / adjusted states and cfu; CFU/cm^2 for dens; log10(CFU/cm^2) for log_dens"
  )

  compartmentData <- list(
    unadjusted = list(
      analyte = "Staphylococcus aureus, un-adjusted (lag-phase) state S1",
      units = "CFU",
      specimen = "tissue",
      verified = TRUE
    ),
    adjusted = list(
      analyte = "Staphylococcus aureus, host-adjusted (growing) state S2",
      units = "CFU",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    disease_state = "Healthy adult volunteers experimentally inoculated with Staphylococcus aureus on the forearm skin under an occlusive polyethylene patch (Singh 1971; skin pre-treated with alcohol). The no-alcohol hypotheses were fitted to the soap-washed-skin growth data of Rose and Haas 1999.",
    dose_range = "Inoculum densities of 400, 1.5e4 and 2e7 CFU/cm^2 in the growth data (Singh 1971 Fig. 1); 40 to 1e7 CFU/cm^2 in the dose-response data.",
    n_subjects = 120,
    regions = "United States (Singh 1971, Philadelphia)",
    notes = "Aggregate (mean) growth curves only; no individual-level data and no between-subject variability. Growth data: 3 inoculum densities followed for 6 days (Singh 1971 Fig. 1). Dose-response data: 6 doses x 20 volunteers (Supplementary Table S1), used only by the stochastic model."
  )

  ini({
    # ---- Deterministic 2C rate constants: Pareto rank-1 solution with fdev = 6.34 (the one plotted in Figs. 3c and 4) ----
    kdeath_unadj <- fixed(1.69); label("Death rate of un-adjusted bacteria r1, alcohol-treated skin (1/day)") # Table S2 row 5: r1 = 1.69
    k_unadjusted_adjusted <- fixed(0.0102); label("Un-adjusted to host-adjusted transition rate r2 (1/day)") # Table S2 row 5: r2 = 1.02e-02
    klogis <- fixed(3.91e-7); label("Logistic growth rate constant of adjusted bacteria r3 (cm^2/(CFU*day))") # Table S2 row 5: r3 = 3.91e-07
    dens_max <- fixed(8.70e6); label("Logistic carrying capacity imax (CFU/cm^2)") # Table S2 row 5: imax = 8.70e+06
    area_skin_inoculated <- fixed(3); label("Skin area over which the inoculum is spread A (cm^2)") # authors' code staph/utils/data.py get_singh_data(): A = 3.0 cm^2

    # ---- No-alcohol (soap-washed skin, inoculated 24 h later) hypotheses ----
    kdeath_unadj_soap <- fixed(13.43); label("r1* hypothesis: death rate of un-adjusted bacteria on soap-washed skin (1/day)") # authors' code results/pred_consts.csv Dataset 2, Parameterset 5, Hyp 2: 13.4345
    kdeath_mf <- fixed(11.62); label("rmf hypothesis: resident-microflora death rate on both states (1/day)") # authors' code results/pred_consts.csv Dataset 2, Parameterset 5, Hyp 6: 11.6192
    hyp_soap <- fixed(0); label("Skin-condition switch: 0 = alcohol-treated (Singh 1971), 1 = r1* hypothesis, 2 = rmf hypothesis (unitless)") # Results 'Parameters in the absence of alcohol pre-treatment'
  })
  model({
    # ---- Effective first-order death rates for the chosen skin condition ----
    if (hyp_soap > 1.5) {
      kdh <- kdeath_unadj + kdeath_mf
      kdi <- kdeath_mf
    } else {
      if (hyp_soap > 0.5) {
        kdh <- kdeath_unadj_soap
      } else {
        kdh <- kdeath_unadj
      }
      kdi <- 0
    }

    # Eqs. (1)-(2) multiplied through by A: amounts (CFU) instead of densities (CFU/cm^2)
    d/dt(unadjusted) <- -kdh * unadjusted - k_unadjusted_adjusted * unadjusted
    d/dt(adjusted) <- k_unadjusted_adjusted * unadjusted + klogis * adjusted * (dens_max - adjusted / area_skin_inoculated) - kdi * adjusted

    cfu <- unadjusted + adjusted
    dens <- cfu / area_skin_inoculated
    log_dens <- log10(dens)
  })
}
