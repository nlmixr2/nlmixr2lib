Hipp_2021_basmisanil_invitro <- function() {
  description <- paste(
    "In vitro (Xenopus oocytes expressing human recombinant GABAA alpha5-beta3-gamma2 receptors). Sigmoidal Emax (Hill) model of the negative allosteric modulation of basmisanil (RO5186582): fractional inhibition of the GABA-evoked chloride current as a function of basmisanil concentration (Hipp 2021).",
    "GABA was applied repetitively at a concentration evoking about 10% of its maximal response (EC10, 5 uM for alpha5-beta3-gamma2) in two-electrode voltage-clamp recordings, and the reduction of that current by basmisanil was measured.",
    "inhibition = imax * Cp^hill / (ec50^hill + Cp^hill), zero inhibition at zero concentration.",
    "Basmisanil is a partial NAM at alpha5: the maximal inhibition plateaued at about 42% (versus 52% for the non-selective NAM beta-CCM), so imax = 42%; the fitted IC50 was 8 nM and the Hill slope 0.9.",
    "PD-only model: basmisanil concentration in the incubation is supplied as the covariate CP_BASMISANIL_NM (nM). Sibling models from the same paper: Hipp_2021_basmisanil_rat (rat ex vivo occupancy), Hipp_2021_basmisanil_human (human PET occupancy)."
  )
  reference <- paste(
    "Hipp JF, Knoflach F, Comley R, Ballard TM, Honer M, Trube G, Gasser R, Prinssen E,",
    "Wallace TL, Rothfuss A, Knust H, Lennon-Chrimes S, Derks M, Bentley D, Squassante L,",
    "Khwaja O, Boak L, Kletzl H, Pardo-Lozano R, Croft R, Fonseca R, Umbricht D, Hernandez M-C (2021).",
    "Basmisanil, a highly selective GABAA-alpha5 negative allosteric modulator: preclinical",
    "pharmacology and demonstration of functional target engagement in man.",
    "Sci Rep 11:7700.",
    "doi:10.1038/s41598-021-87307-7. PMCID: PMC8032764.",
    "Model parameters: Results 'Basmisanil exhibits functional selectivity for human GABAA-alpha5 receptors' (IC50 8 nM, Hill slope 0.9, maximal inhibition 42%); curve Figure 2b.",
    sep = " "
  )
  vignette <- "Hipp_2021_basmisanil"
  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external basmisanil incubation-concentration covariate)",
    concentration = "(observation inhibition is the fractional inhibition of the GABA-evoked current in %; the driving covariate CP_BASMISANIL_NM is the basmisanil incubation concentration in nM)"
  )

  covariateData <- list(
    CP_BASMISANIL_NM = list(
      description = "Basmisanil concentration in the oocyte two-electrode voltage-clamp incubation, supplied as a covariate; the independent variable of the in vitro concentration-inhibition curve.",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives inhibition = imax * CP_BASMISANIL_NM^hill / (ec50^hill + CP_BASMISANIL_NM^hill).",
        "In Hipp 2021 basmisanil was applied at a range of concentrations up to 1000 nM (1 uM) against an EC10 GABA stimulus (5 uM for alpha5-beta3-gamma2); the current reduction was fitted with a Hill equation (Figure 2b, n = 7).",
        "This is a nominal in vitro bath concentration, not a plasma concentration, so it is kept separate from the total-plasma covariate CP_BASMISANIL_NGML used by the in vivo occupancy sibling models.",
        "Set to 0 for the GABA-only control; inhibition is then 0."
      ),
      source_name = "basmisanil concentration (Hipp 2021 Figure 2b; IC50 8 nM, Hill 0.9)"
    )
  )

  population <- list(
    species = "in vitro (Xenopus laevis oocytes expressing human recombinant GABAA alpha5-beta3-gamma2)",
    n_subjects = 7L,
    n_studies = 1L,
    system = "Two-electrode voltage-clamp recordings in Xenopus oocytes; GABA applied at EC10 (5 uM for alpha5-beta3-gamma2) and the inhibition of the evoked chloride current by basmisanil measured. The maximum possible negative allosteric modulation was referenced to the non-selective NAM methyl beta-carboline-3-carboxylate (beta-CCM, 52 +/- 6%).",
    disease_state = "in vitro recombinant receptor",
    notes = paste(
      "Basmisanil is highly alpha5-selective: at other subtypes (alpha1-beta2-gamma2, alpha2-beta3-gamma2, alpha3-beta3-gamma2) it gave <10% inhibition at 3000 nM, so this model is specific to the alpha5-beta3-gamma2 subtype.",
      "The partial maximal inhibition (42%) reflects basmisanil's intrinsic efficacy as a NAM, not incomplete occupancy.",
      "Binding affinity at human alpha5-beta3-gamma2 was Ki = 5 +/- 1 nM ([3H]-flumazenil competition) / 7.6 +/- 0.3 nM ([3H]-Ro 15-4513 displacement), consistent with the 8 nM functional IC50."
    )
  )

  ini({
    # Hipp 2021 in vitro functional NAM curve (Results, 'Basmisanil exhibits
    # functional selectivity for human GABAA-alpha5 receptors'; Figure 2b,
    # n = 7). Sigmoidal Emax (Hill) fit of fractional current inhibition.

    limax <- log(42)
    label("Maximal fractional inhibition of the GABA-evoked alpha5 current; Imax (%)")
    # Results: basmisanil 'reduced the GABA-evoked current by up to 42 +/- 1%'
    # at the highest concentration tested (1 uM >> IC50), i.e. the plateau;
    # slightly less effective than beta-CCM (52 +/- 6%).

    lec50 <- log(8)
    label("Basmisanil concentration giving half-maximal inhibition; IC50 (nM)")
    # Results: 'The IC50 value and Hill slope ... were 8 nM and 0.9'.

    lhill <- log(0.9)
    label("Hill slope of the concentration-inhibition curve (unitless)")
    # Results: Hill slope 0.9.

    # Hipp 2021 reports no residual error or between-oocyte variance for this
    # fit, so the residual SD is fixed to 0 and the model predicts the
    # typical value only.
    addSd <- fixed(0)
    label("Additive residual SD on inhibition; percentage points; not reported by Hipp 2021 (%)")
  })

  model({
    imax <- exp(limax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Hipp 2021 Figure 2b sigmoidal Emax (Hill) curve: fractional inhibition
    # (%) is 0 at zero concentration and approaches imax (42%) at saturating
    # basmisanil concentration.
    inhibition <- imax * CP_BASMISANIL_NM^hill / (ec50^hill + CP_BASMISANIL_NM^hill)
    inhibition ~ add(addSd)
  })
}
