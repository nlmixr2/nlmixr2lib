Hijazi_2018_blinatumomab_bcell <- function() {
  description <- paste(
    "Static exposure-response simple Emax model relating the first-dose",
    "average steady-state serum blinatumomab concentration (Css, supplied as",
    "the covariate CAV in pg/mL) to the initial B-cell-specific depletion",
    "rate in peripheral blood (kdep, percent of circulating B cells lost per",
    "hour over the first 6 hours of infusion) in adults with relapsed or",
    "refractory non-Hodgkin lymphoma given continuous intravenous blinatumomab",
    "0.5-90 ug/m^2/day (Hijazi 2018). The model is",
    "bcell_depletion_rate = emax * CAV / (ec50 + CAV), with kdep,max = 81 %/h",
    "and EC50 = 1,456 pg/mL, fitted in Phoenix WinNonlin 6.2.1 to n = 28",
    "patients with measurable B cells before and during treatment. There is",
    "no structural pharmacokinetic component: the paper's pharmacokinetics",
    "are noncompartmental, so the exposure enters as a per-subject covariate",
    "rather than through dose events. No inter-individual variability and no",
    "residual error are reported, so the model returns the deterministic",
    "curve. Companion model Hijazi_2018_blinatumomab_spd carries the paper's",
    "second, independently fitted exposure-response model (tumour size).",
    sep = " "
  )

  reference <- paste(
    "Hijazi Y, Klinger M, Kratzer A, Wu B, Baeuerle PA, Kufer P, Wolf A,",
    "Nagorsen D, Zhu M. Pharmacokinetic and Pharmacodynamic Relationship of",
    "Blinatumomab in Patients with Non-Hodgkin Lymphoma.",
    "Curr Clin Pharmacol. 2018;13(1):55-64.",
    "doi:10.2174/1574884713666180518102514. PMID 29773068. PMCID PMC6327122.",
    "Model form in Methods section 2.5.2 'Depletion of B-lymphocytes';",
    "estimates in Results section 3.4.1 'B-cell Depletion'; fitted curve in",
    "Figure 2b. Companion model from the same paper:",
    "modellib('Hijazi_2018_blinatumomab_spd').",
    sep = " "
  )

  vignette <- "Hijazi_2018_blinatumomab"

  units <- list(
    time = "h",
    dosing = "not applicable (static exposure-response model; blinatumomab exposure enters through the covariate CAV rather than through rxode2 dose events)",
    concentration = "%/h (the modelled observation bcell_depletion_rate is a B-cell depletion rate, NOT a drug concentration; the driving covariate CAV is the first-dose average steady-state serum blinatumomab concentration in pg/mL)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual average steady-state serum blinatumomab concentration (Css) after the first dose of the first 4-week treatment period, the exposure metric that drives the Emax term.",
      units = "pg/mL",
      type = "continuous",
      reference_category = NULL,
      source_name = "Css",
      notes = paste(
        "Noncompartmental: Hijazi 2018 Methods section 2.5.1 'Average individual steady-state concentration (Css) was calculated based on concentrations collected at >=10 hours from infusion initiation', measured by a CD69-activation bioassay with LLOQ 100 pg/mL. Under continuous infusion Css is the average concentration, which is why the canonical average-concentration column CAV carries it.",
        "Patients at doses <= 5 ug/m^2/day were generally below the LLOQ and were assigned Css from the dose-proportionality regression Css (pg/mL) = 42.5 x dose (ug/m^2/day) (Results section 3.2, Figure 1); the extrapolated means at 0.5 and 1.5 ug/m^2/day were 21 and 63 pg/mL.",
        "Figure 2b spans Css of roughly 200-6,000 pg/mL; the model is not supported outside that range."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 28L,
    n_studies = 1L,
    age_range = "20-80 years (median 65) in the 76 treated patients; not reported separately for the 28-patient analysis set",
    weight_range = "not reported",
    sex_female_pct = 25,
    disease_state = "Relapsed or refractory non-Hodgkin lymphoma (follicular lymphoma n = 28, mantle cell lymphoma n = 24, diffuse large B-cell lymphoma n = 14, other n = 10 of the 76 treated patients)",
    dose_range = "Blinatumomab by continuous intravenous infusion for 4 weeks at 0.5, 1.5, 5, 15, 30, 60 or 90 ug/m^2/day, flat or stepwise (5-60, 15-60, 5-15-60 ug/m^2/day); Supplemental Table 1",
    regions = "not reported (multicentre phase 1 study NCT00274742, enrolment February 2004 to August 2011)",
    endpoint = "Initial B-cell-specific depletion rate kdep = (1 - exp(-lambda)) x 100 (%/h), lambda from a log-linear regression of peripheral B-cell count on time over 0-6 hours after infusion start (3-4 points).",
    notes = paste(
      "28 of the 76 treated patients (37%) had measurable B cells before and during treatment and enough samples between 0 and 6 hours for kdep to be estimated (Results section 3.4.1); observed kdep ranged from 4.5% to 86% per hour.",
      "Demographics (age, sex, histology) are for all 76 treated patients (Results section 3.1); the paper does not break them down by analysis set."
    )
  )

  paper_specific_compartments <- c("bcell_depletion_rate")

  ini({
    # Simple Emax model, Hijazi 2018 Methods section 2.5.2:
    #   kdep = (kdep,max x C) / (EC50 + C), C = first-dose Css.
    emax <- 81
    label("Maximum B-cell-specific depletion rate kdep,max (%/h)") # Results section 3.4.1 'The estimated kdep,max was 81% per hour'

    lec50 <- log(1456)
    label("First-dose Css giving half of kdep,max (pg/mL)") # Results section 3.4.1 'the EC50 was 1,456 pg/mL'; CV% of both estimates < 30%

    # No inter-individual variability and no residual-error magnitude are
    # reported (the WinNonlin fit publishes point estimates only), so the
    # residual SD is held at zero and the model returns the deterministic
    # curve.
    addSd <- fixed(0)
    label("Additive residual error on the B-cell depletion rate; not reported in source (%/h)")
  })

  model({
    ec50 <- exp(lec50)

    # CAV and ec50 are both pg/mL, so the quotient is dimensionless and the
    # output carries emax's units (%/h). At CAV = 0 the rate is 0; at
    # CAV = ec50 it is emax / 2 = 40.5 %/h.
    bcell_depletion_rate <- emax * CAV / (ec50 + CAV)

    bcell_depletion_rate ~ add(addSd)
  })
}
