Barter_2025_ketamine_rabbit <- function() {
  description <- "Preclinical (rabbit). Direct-effect inhibitory Emax (Imax) pharmacodynamic model relating plasma ketamine concentration to the minimum alveolar concentration (MAC) of isoflurane in isoflurane-anaesthetised New Zealand White rabbits (Barter 2025). Increasing plasma ketamine reduces isoflurane MAC: MAC(C) = MAC0 - Imax * C / (IC50 + C). Ketamine plasma concentration is supplied as a time-varying covariate driver (CP_KETAMINE_UGML); the model carries no ketamine PK compartment (the ketamine PK was characterised separately in Barter 2024). Interindividual variability was estimated on Imax only. Fitted by first-order conditional estimation (FOCE-ELS) in Phoenix NLME."
  reference <- paste(
    "Barter LS, Epstein SE, Pypendop BH.",
    "Increasing plasma ketamine concentrations decrease the minimum",
    "alveolar concentration of isoflurane in rabbits.",
    "Front Vet Sci. 2025;12:1604553.",
    "doi:10.3389/fvets.2025.1604553.",
    sep = " "
  )
  vignette <- "Barter_2025_ketamine_rabbit"
  units <- list(
    time = "min",
    dosing = "none (PD-only model; plasma ketamine enters as the CP_KETAMINE_UGML covariate)",
    concentration = "ug/mL (plasma ketamine driver); isoflurane MAC output in % atm"
  )

  covariateData <- list(
    CP_KETAMINE_UGML = list(
      description = "Measured plasma ketamine concentration at the record time, used as the direct-effect PD driver on isoflurane MAC",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying; the independent variable of the Barter 2025 PD model. Maintained at pseudo-steady state by a target-controlled infusion and quantified by LC-MS/MS (Barter 2025 Methods 'Plasma drug analysis'). Six targeted concentrations (0.5, 1, 2, 4, 8, 12 ug/mL) with measured means 0.53, 1.25, 2.64, 5.11, 8.96 and 18.07 ug/mL. Set to 0 for the drug-free baseline MAC. New canonical entry registered in data-raw/registers/covariates/ alongside this model.",
      source_name = "C"
    )
  )

  population <- list(
    species = "rabbit (New Zealand White)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "adult",
    weight_range = "4.21 +/- 0.35 kg (mean +/- SD)",
    sex_female_pct = 100,
    disease_state = "Healthy adult female rabbits (Oryctolagus cuniculus) anaesthetised with isoflurane in oxygen; normal physical examinations at admission and after a 2-week acclimation.",
    dose_range = "Ketamine IV target-controlled infusion to pseudo-steady-state plasma targets of 0.5, 1, 2, 4, 8 and 12 ug/mL; isoflurane MAC determined in duplicate at each target.",
    regions = "United States (University of California, Davis)",
    notes = "Each rabbit anaesthetised on two occasions >= 7 days apart, three targets per day in ascending order. Drug-free isoflurane MAC was 1.83 +/- 0.12 % atm (Barter 2025 Results, from Barter 2024). MAC by the bracketing electrical-stimulus method (supramaximal 50 Hz, 6.5 ms, 15 V)."
  )

  paper_specific_compartments <- c("inhalant_mac")

  ini({
    # Fixed-effect estimates from Barter 2025 Results (paragraph beginning
    # 'MAC0, Imax (interindividual variability), and IC50 were predicted to
    # be 1.85%, 1.25 (11) %, and 2.96 ug/mL') and the Abstract / Figure 3
    # equation MAC(C) = 1.85 - 1.25 * C / (2.96 + C). Non-linear mixed-effect
    # modelling in Phoenix NLME 8.5, FOCE-ELS (Barter 2025 Methods
    # 'Pharmacodynamic modeling'). A regular (non-sigmoid) inhibitory Emax
    # was the selected final model; interindividual variability was retained
    # only on Imax (others omitted for shrinkage > 0.4).

    lrbase <- log(1.85)
    label("Baseline (drug-free) isoflurane minimum alveolar concentration, MAC0, in % atm (%)")
    # Barter 2025 Results: MAC0 = 1.85 % atm.

    limax <- log(1.25)
    label("Maximum ketamine-induced reduction in isoflurane MAC, Imax, in % atm (%)")
    # Barter 2025 Results: Imax = 1.25 % atm (11% interindividual variability).

    lec50 <- log(2.96)
    label("Plasma ketamine concentration producing 50% of Imax, IC50 (ug/mL)")
    # Barter 2025 Results: IC50 = 2.96 ug/mL.

    # IIV: exponential (log-normal) on Imax only; CV = 11% (Barter 2025
    # Results). omega^2 = log(1 + CV^2) = log(1 + 0.11^2) = 0.0120268 on the
    # log-normal variance scale used in nlmixr2 ini(). MAC0 and IC50 carried
    # no interindividual variability in the final model (shrinkage > 0.4).
    etalimax ~ 0.0120268
    # Barter 2025 Results: Imax interindividual variability = 11% CV.

    # Residual error. Barter 2025 states that different error structures were
    # attempted (Methods 'Pharmacodynamic modeling') but does not report the
    # final residual magnitude in the text, table or supplement. Following the
    # precedent of inst/modeldb/specificDrugs/Shin_2014_sevoflurane.R, an
    # additive residual placeholder on MAC is supplied for the user to tune at
    # fit time; it is not a published value. See vignette Assumptions and
    # deviations.
    addSd_inhalant_mac <- 0.1
    label("Additive residual error on isoflurane MAC, % atm scale; placeholder, not from the source -- see vignette Assumptions (%)")
  })

  model({
    # Plasma ketamine concentration driving the direct effect (covariate).
    conc <- CP_KETAMINE_UGML

    # Individual structural parameters.
    rbase <- exp(lrbase)
    imax <- exp(limax + etalimax)
    ec50 <- exp(lec50)

    # Direct-effect inhibitory Emax: isoflurane MAC falls from the drug-free
    # baseline MAC0 toward MAC0 - Imax as plasma ketamine rises (Barter 2025
    # Abstract / Figure 3 / Results equation). Output canonical inhalant_mac
    # (agent-general inhalant minimum alveolar concentration, % atm); the
    # agent (isoflurane) is named in the file metadata.
    inhalant_mac <- rbase - imax * conc / (ec50 + conc)

    inhalant_mac ~ add(addSd_inhalant_mac)
  })
}
