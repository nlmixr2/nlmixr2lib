Hipp_2021_basmisanil_rat <- function() {
  description <- paste(
    "Preclinical (rat, female Sprague-Dawley). Direct-effect Emax model of in vivo GABAA-alpha5 receptor occupancy by basmisanil (RO5186582) in the hippocampus as a function of basmisanil total plasma concentration (Hipp 2021).",
    "Occupancy was measured by ex vivo [3H]-Ro 15-4513 autoradiography 60 min after oral basmisanil and 15 min after intravenous radioligand, with the binding of a 10 mg/kg L-655,708 cohort defined as 100% blockade, and was paired with each animal's individual plasma concentration.",
    "occupancy = emax * Cp / (Cp + ec50), the Hill equation (Hipp 2021 Eq. 1) with Hill coefficient fixed to 1, so a simple Emax with zero occupancy at zero concentration.",
    "The fitted curve approached a maximum of 77%: the remaining 23% of [3H]-Ro 15-4513 sites are non-alpha5 subtypes the radioligand also binds and that basmisanil (>200-fold alpha5-selective) cannot occupy, so emax is a method-limited asymptote, not biological incompleteness of alpha5 occupancy.",
    "PD-only model: basmisanil total plasma concentration is supplied as the covariate CP_BASMISANIL_NGML (ng/mL). Sibling models from the same paper: Hipp_2021_basmisanil_human (human PET occupancy), Hipp_2021_basmisanil_invitro (in vitro functional alpha5 inhibition)."
  )
  reference <- paste(
    "Hipp JF, Knoflach F, Comley R, Ballard TM, Honer M, Trube G, Gasser R, Prinssen E,",
    "Wallace TL, Rothfuss A, Knust H, Lennon-Chrimes S, Derks M, Bentley D, Squassante L,",
    "Khwaja O, Boak L, Kletzl H, Pardo-Lozano R, Croft R, Fonseca R, Umbricht D, Hernandez M-C (2021).",
    "Basmisanil, a highly selective GABAA-alpha5 negative allosteric modulator: preclinical",
    "pharmacology and demonstration of functional target engagement in man.",
    "Sci Rep 11:7700.",
    "doi:10.1038/s41598-021-87307-7. PMCID: PMC8032764.",
    "Model equation: Eq. 1 (Hill equation, D = 1). Parameters: Results 'Dose-dependent GABAA-alpha5 receptor occupancy by basmisanil in rat brain' and Discussion; curve Figure 3b.",
    sep = " "
  )
  vignette <- "Hipp_2021_basmisanil"
  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external basmisanil total-plasma-concentration covariate)",
    concentration = "(observation occupancy is GABAA-alpha5 receptor occupancy in %; the driving covariate CP_BASMISANIL_NGML is total plasma basmisanil in ng/mL)"
  )

  covariateData <- list(
    CP_BASMISANIL_NGML = list(
      description = "Total basmisanil plasma concentration at the time of the receptor-occupancy measurement, supplied as a covariate from observed samples or an external PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives occupancy = emax * CP_BASMISANIL_NGML / (CP_BASMISANIL_NGML + ec50).",
        "In Hipp 2021 (rat) this was each animal's individual total plasma concentration drawn when the brain was collected, 60 min after oral basmisanil (Figure 3b).",
        "The EC50 of 544 ng/mL total plasma corresponds to 171 nM free (rat free fraction 14%); the paper plots Figure 3b against free plasma concentration (nM), but the model and its EC50 are expressed on the total-plasma basis the text reports first, so occupancy is invariant to the basis.",
        "Set to 0 for drug-free (vehicle) records; occupancy is then 0."
      ),
      source_name = "individual plasma concentration (Hipp 2021 Figure 3b; EC50 544 ng/mL total plasma)"
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley, female)",
    n_subjects = 18L,
    n_studies = 1L,
    age_range = "not reported",
    weight_range = "approximately 180 g",
    sex_female_pct = 100,
    disease_state = "healthy; female rats were used because they show 5- to 11-fold higher systemic basmisanil exposure than males (lower intrinsic clearance)",
    dose_range = "basmisanil 3 (n = 4), 10 (n = 4), 30 (n = 4) or 100 (n = 2) mg/kg orally, 60 min before brain collection; a vehicle group and a 10 mg/kg i.p. L-655,708 blockade cohort (each n = 4) anchored 0% and 100% occupancy",
    notes = paste(
      "In vivo GABAA-alpha5 occupancy was estimated by ex vivo quantitative [3H]-Ro 15-4513 autoradiography in the hippocampus: 0.1 mCi/kg (0.6 ug/kg) radioligand i.v. 45 min after basmisanil, brains collected 15 min later.",
      "Specific binding was the vehicle-minus-L-655,708 difference; percent occupancy y = 100 * (1 - S_basmisanil / S_vehicle).",
      "Occupancy was plotted against individual plasma concentration and fitted with the Hill equation (D = 1).",
      "The highest dose (100 mg/kg) reduced specific hippocampal binding by 70 +/- 6%; the fitted asymptote was 77% (Discussion)."
    )
  )

  ini({
    # Hipp 2021 rat in vivo occupancy -- Hill equation (Eq. 1) with Hill
    # coefficient D = 1, i.e. a simple Emax. Both typical values are from
    # the Results / Discussion text (there is no parameter table; the
    # curve is Figure 3b).

    lemax <- log(77)
    label("Maximum fitted GABAA-alpha5 receptor occupancy in rat hippocampus; Emax (%)")
    # Discussion: 'The PK-occupancy curve for basmisanil approached a maximum
    # at 77%'; the missing 23% is non-alpha5 [3H]-Ro 15-4513 binding the
    # radioligand cannot resolve, not incomplete alpha5 occupancy.

    lec50 <- log(544)
    label("Total basmisanil plasma concentration giving half-maximal occupancy; EC50 (ng/mL)")
    # Results: EC50 = 544 +/- 125 ng/mL total plasma (171 +/- 16 nM free plasma).

    # Hipp 2021 reports no residual error and no between-animal variance for
    # this naive-pooled Hill fit, so the residual SD is fixed to 0 and the
    # model predicts the typical value only.
    addSd <- fixed(0)
    label("Additive residual SD on occupancy; percentage points; not reported by Hipp 2021 (%)")
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # Hipp 2021 Eq. 1 (Hill equation) with D = 1: occupancy (%) is 0 at
    # zero concentration and approaches emax (77%) at saturating exposure.
    occupancy <- emax * CP_BASMISANIL_NGML / (CP_BASMISANIL_NGML + ec50)
    occupancy ~ add(addSd)
  })
}
