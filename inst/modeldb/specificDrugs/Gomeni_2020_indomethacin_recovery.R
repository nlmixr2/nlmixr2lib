Gomeni_2020_indomethacin_recovery <- function() {
  description <- paste(
    "Preclinical (dog, canine coronavirus infection) with a human projection.",
    "Weibull time-course models for the percentage of CCoV-infected dogs recovered",
    "and for faecal CCoV viral load (percent of the pre-treatment level) during",
    "oral indomethacin 1 mg/kg/day, fitted to published group-level data. Model time",
    "is days since the start of treatment. Recovery(%) = 100 * (1 - exp(-(t/td)^g))",
    "and viral load(%) = 100 * exp(-(t/td)^g), td being the time to 63% of the",
    "response and g the shape. For the human projection the recovery td is scaled",
    "by the proportionality rule td = td_dog * T_dog / T, where T is the time per day",
    "that the indomethacin concentration of a regimen stays above the effective",
    "antiviral concentration (supplied as a covariate, h/day) and T_dog = 2.5 h/day",
    "is that of the dog regimen. The viral-load model is the dog fit only and is not",
    "projected."
  )
  reference <- paste(
    "Gomeni R, Xu T, Gao X, Bressolle-Gomeni F. Model based approach for estimating",
    "the dosage regimen of indomethacin a potential antiviral treatment of patients",
    "infected with SARS CoV-2. J Pharmacokinet Pharmacodyn. 2020;47(3):189-198.",
    "doi:10.1007/s10928-020-09690-4. Weibull models: Equations 1-2 and Table 1;",
    "translational td adjustment: Results 'Translational model' and Tables 3-4.",
    "Source data: recovery, Xu T et al. 2020 (doi:10.1101/2020.04.01.017624);",
    "viral load, Amici C et al. Antivir Ther. 2006;11(8):1021-1030."
  )
  vignette <- "Gomeni_2020_indomethacin"
  units <- list(time = "day", dosing = "mg", concentration = "%")

  covariateData <- list(
    TIME_ABOVE_EFFECTIVE_CONC_INDOMETHACIN = list(
      description = "Time per day that the indomethacin plasma concentration of a dosing regimen stays at or above the effective antiviral concentration",
      units = "h/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "A per-regimen exposure summary computed from a PK simulation (the",
        "Gomeni_2020_indomethacin_dog/_ir/_sr models) over the treatment course,",
        "not a measured patient characteristic. The effective concentration is",
        "0.358 mg/L (in vitro SARS-CoV-2 pseudovirus IC50 of 1 uM) or 1.074 mg/L",
        "(IC95). Set to 2.5 for the dog regimen (1 mg/kg/day, IC50 threshold), which",
        "leaves td at its fitted dog value. Paper values for human regimens are in",
        "Table 3 (2.70-22.50 h/day)."
      ),
      source_name = "Time above effective exposure (h/day)"
    )
  )

  population <- list(
    species = "dog (canine coronavirus-infected); human projection by proportionality rule",
    n_subjects = NA_integer_,
    n_studies = 2L,
    weight_range = "Mean weight 8.5 kg (treated dogs)",
    disease_state = "Canine coronavirus (CCoV) infection",
    dose_range = "Oral indomethacin 1 mg/kg once daily (4 days in the viral-load study; 5 days to complete recovery in the recovery study)",
    notes = paste(
      "Recovery: dogs confirmed CCoV-positive 2-3 days after symptom onset, recovery",
      "defined as disappearance of symptoms plus a negative CCoV test (Xu 2020).",
      "Viral load: faecal CCoV RNA by real-time RT-PCR, treatment started on day 4",
      "post-infection (Amici 2006). Fitted to group-level percentages digitised",
      "from the source publications; the numbers of dogs are not stated in",
      "Gomeni 2020."
    )
  )

  paper_specific_parameters <- c("lwtscale_recovery", "lwtscale_viral_load", "tceff_ref")

  ini({
    # Table 1. Standard errors were all < 0.001.
    lwtscale_recovery <- log(2.30)
    label("Weibull time to 63% recovery in dogs, td (day)") # Table 1: td = 2.30 day (Rate of recovery)
    lwgamma_recovery <- log(1.64)
    label("Weibull shape of the recovery time course, g (unitless)") # Table 1: g = 1.64 (Rate of recovery)
    lwtscale_viral_load <- log(1.01)
    label("Weibull time to 63% viral-load inhibition in dogs, td (day)") # Table 1: td = 1.01 day (Viral load)
    lwgamma_viral_load <- log(1.36)
    label("Weibull shape of the viral-load time course, g (unitless)") # Table 1: g = 1.36 (Viral load)

    # Results, 'Translational model': 'The estimated time during which the
    # exposure was above 0.358 mg/L was 2.5 h/day' (dog, 1 mg/kg/day).
    tceff_ref <- fixed(2.5)
    label("Reference time above the effective concentration, dog regimen (h/day)") # Results 'Translational model': 2.5 h/day

    # No residual error is reported for the Weibull fits.
    addSd_recovery_pct <- fixed(0)
    label("Additive residual error SD, recovery (%)") # not reported; fixed at 0
    addSd_viral_load_pct <- fixed(0)
    label("Additive residual error SD, viral load (%)") # not reported; fixed at 0
  })
  model({
    wgamma_recovery <- exp(lwgamma_recovery)
    wgamma_viral_load <- exp(lwgamma_viral_load)
    wtscale_viral_load <- exp(lwtscale_viral_load)

    # Proportionality rule (Results, 'Translational model'): td scales inversely
    # with the time per day above the effective concentration. Reproduces
    # Table 4, e.g. 2.30 * 2.5 / 11.10 = 0.52 day for 25 mg IR three times a day
    # at the IC50 threshold.
    wtscale_recovery <- exp(lwtscale_recovery) * tceff_ref / TIME_ABOVE_EFFECTIVE_CONC_INDOMETHACIN

    # Equation 1 (rising recovery) and Equation 2 (falling viral load, which the
    # paper labels 'viral load inhibition (%)' but defines as 100% at the
    # pre-treatment level and 0% at full inhibition).
    recovery_pct <- 100 * (1 - exp(-(t / wtscale_recovery)^wgamma_recovery))
    viral_load_pct <- 100 * exp(-(t / wtscale_viral_load)^wgamma_viral_load)

    recovery_pct ~ add(addSd_recovery_pct)
    viral_load_pct ~ add(addSd_viral_load_pct)
  })
}
