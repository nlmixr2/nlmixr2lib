Shetty_2026_covid19_tcle_macaque <- function() {
  description <- paste(
    "Preclinical (cynomolgus macaque). Target-cell-limited model with eclipse",
    "phase (TCLE) for SARS-CoV-2 nasopharyngeal viral load, as used by Shetty &",
    "Dobrovolny (2026) to analyse viral kinetics in 30 macaques treated with the",
    "oral antiviral favipiravir (untreated control plus 100, 150 and 180 mg/kg",
    "BID) from the challenge study of Marlin et al. (2022).",
    "Four ODE states: relative uninfected target cells 'target' (T) are infected",
    "by free virus at rate beta, becoming eclipse-phase cells 'eclipse' (E) that",
    "convert at rate k to productively infected cells 'infected' (I); infected",
    "cells die at rate delta and produce free virus 'virus' (V, copies/mL) at",
    "rate p, and virus is cleared at rate c. Time is days since infection, with",
    "T(0) = 1 (relative count), E(0) = I(0) = 0, and V(0) the measured day-0",
    "viral load. The shipped parameters are the untreated-control",
    "geometric-mean-averaged group fit (Table 4), which reproduces the control",
    "panel of Figure 7; V(0) is digitised from that panel. The paper's primary",
    "individual-animal analysis found NO statistically significant favipiravir",
    "effect on any parameter at any dose (Mann-Whitney U, all p > 0.06), and the",
    "apparent dose differences seen when fitting group-averaged curves were",
    "shown to be artefacts of averaging; the treated-group and individual-fit",
    "parameter sets are documented in the validation vignette rather than",
    "shipped as separate models. Deterministic fit by least squares, so the etas",
    "and residual SD are carried as fixed(0). The eclipse-phase state and V(0)",
    "are declared paper-specific, as in Agyeman_2022_covid19_tcle_neant."
  )
  reference <- paste(
    "Shetty A, Dobrovolny HM. Estimation of SARS-CoV-2 Viral Dynamics Parameters",
    "in Favipiravir-Treated Cynomolgus Macaques: Comparison of Individual and",
    "Group Average Model Fitting. Pathogens. 2026;15(10):1007.",
    "doi:10.3390/pathogens15101007"
  )
  vignette <- "Shetty_2026_covid19_favipiravir_macaque"

  paper_specific_compartments <- c("eclipse")
  units <- list(
    time = "day",
    dosing = "no dosing (favipiravir effect modelled implicitly as a change in the viral-dynamics parameters, not as explicit drug input)",
    concentration = "copies/mL (observed as log10 copies/mL); relative count for target, eclipse and infected cells"
  )

  covariateData <- list()

  compartmentData <- list(
    target = list(
      analyte = "uninfected respiratory epithelial target cells (relative count)",
      units = "relative",
      specimen = "tissue",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "eclipse-phase (latently) infected respiratory epithelial cells (relative count)",
      units = "relative",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected respiratory epithelial cells (relative count)",
      units = "relative",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "SARS-CoV-2 viral RNA (free virus), nasopharyngeal swab",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "cynomolgus macaque (Macaca fascicularis)",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "Not reported in Shetty 2026 (see Marlin et al. 2022).",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "Experimental SARS-CoV-2 infection (hCoV-19/France/lDF0372/2020 strain, 1e6 pfu by combined intranasal and intratracheal challenge).",
    dose_range = "Favipiravir, oral, twice daily: untreated control (n=10) and 100 mg/kg (n=5), 150 mg/kg (n=10) or 180 mg/kg (n=5) maintenance, each after a 200 mg/kg loading dose; treatment started 2 days before challenge.",
    regions = "France.",
    notes = paste(
      "Longitudinal nasopharyngeal viral load from the challenge study of Marlin",
      "et al. (Nat Commun 2022), re-analysed by Shetty & Dobrovolny. Swabs were",
      "taken daily for 7 days post-infection. The shipped parameters are the",
      "untreated-control geometric-mean-averaged group fit (Table 4). See the",
      "vignette for the individual-fit medians (Table 2) and the other dose",
      "groups (Table 4)."
    )
  )

  ini({
    lkinfect <- log(1.94e-6)
    label("Rate constant for target-cell infection beta ((copies/mL)^-1*day^-1)") # Table 4, Control column: beta = 1.94e-6 mL copies^-1 d^-1 (group-averaged fit)
    lktr_eclipse <- log(3.82)
    label("Eclipse-to-infected conversion rate k (1/day)") # Table 4, Control column: k = 3.82 1/day
    lkdeath_infected <- log(3.82)
    label("Death rate of productively infected cells delta (1/day)") # Table 4, Control column: delta = 3.82 1/day
    lprod_virus <- log(2.77e8)
    label("Viral production rate p (copies/mL/cell/day)") # Table 4, Control column: p = 2.77e8 copies mL^-1 cell^-1 d^-1
    lkel_virus <- log(0.93)
    label("Viral clearance rate c (1/day)") # Table 4, Control column: c = 0.93 1/day

    lvirus0 <- fixed(log(10^2.4))
    label("Free virus at day 0 V(0) (copies/mL)") # Section 2.3: V(0) set to the measured day-0 viral load; control group-averaged day-0 digitised from Figure 7 as 10^2.4 copies/mL

    # Section 2.3: parameters estimated per animal by least squares (no mixed
    # effects), so there is no reported IIV; the etas are carried at zero.
    etalkinfect ~ fixed(0)
    etalktr_eclipse ~ fixed(0)
    etalkdeath_infected ~ fixed(0)
    etalprod_virus ~ fixed(0)
    etalkel_virus ~ fixed(0)

    # Equation 2: fit minimised the SSR of log10 viral load; no residual-error
    # model was estimated, so the additive SD on log10 viral load is held at zero.
    addSd <- fixed(0)
    label("Additive residual SD on log10 viral load; not estimated (log10 copies/mL)")
  })

  model({
    kinfect <- exp(lkinfect + etalkinfect)
    ktr_eclipse <- exp(lktr_eclipse + etalktr_eclipse)
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    prod_virus <- exp(lprod_virus + etalprod_virus)
    kel_virus <- exp(lkel_virus + etalkel_virus)
    virus0 <- exp(lvirus0)

    # Equation 1 (target-cell-limited model with eclipse phase). The virus
    # equation is dV/dt = p*I - c*V as printed; unlike some TCLE formulations it
    # does NOT subtract the beta*T*V infection flux from the virus pool.
    d/dt(target) <- -kinfect * target * virus
    d/dt(eclipse) <- kinfect * target * virus - ktr_eclipse * eclipse
    d/dt(infected) <- ktr_eclipse * eclipse - kdeath_infected * infected
    d/dt(virus) <- prod_virus * infected - kel_virus * virus
    # Section 2.3: relative target-cell count T(0) = 1; E(0) = I(0) = 0.
    target(0) <- 1
    eclipse(0) <- 0
    infected(0) <- 0
    virus(0) <- virus0

    log10_viral_load <- log10(virus)
    log10_viral_load ~ add(addSd)
  })
}
