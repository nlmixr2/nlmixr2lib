Hipp_2021_basmisanil_human <- function() {
  description <- paste(
    "Human. Direct-effect Emax model of in vivo GABAA-alpha5 receptor occupancy by basmisanil (RO5186582) in healthy volunteers as a function of basmisanil total plasma concentration (Hipp 2021).",
    "Occupancy was measured by [11C]-Ro 15-4513 PET as the fractional reduction of the regional binding potential BPND from a drug-free baseline scan (simplified reference tissue model, cerebellum reference), and was paired with the plasma concentration drawn around the post-dose scan (3-5 h post dose).",
    "occupancy = emax * Cp / (Cp + ec50), a simple Emax (no Hill coefficient) with zero occupancy at zero concentration.",
    "PD-only model: basmisanil total plasma concentration is supplied as the covariate CP_BASMISANIL_NGML (ng/mL). Hipp 2021 reports only EC50 (approximately 541 ng/mL total plasma); Emax is fixed to 100% here (full occupancy, the physical bound the PET occupancy approaches), because the PET method measures occupancy as a fraction of the alpha5-specific baseline, so the asymptote is complete occupancy rather than the method-limited 77% of the rat ex vivo assay.",
    "Sibling models from the same paper: Hipp_2021_basmisanil_rat (rat ex vivo occupancy), Hipp_2021_basmisanil_invitro (in vitro functional alpha5 inhibition)."
  )
  reference <- paste(
    "Hipp JF, Knoflach F, Comley R, Ballard TM, Honer M, Trube G, Gasser R, Prinssen E,",
    "Wallace TL, Rothfuss A, Knust H, Lennon-Chrimes S, Derks M, Bentley D, Squassante L,",
    "Khwaja O, Boak L, Kletzl H, Pardo-Lozano R, Croft R, Fonseca R, Umbricht D, Hernandez M-C (2021).",
    "Basmisanil, a highly selective GABAA-alpha5 negative allosteric modulator: preclinical",
    "pharmacology and demonstration of functional target engagement in man.",
    "Sci Rep 11:7700.",
    "doi:10.1038/s41598-021-87307-7. PMCID: PMC8032764.",
    "Model equation: Results 'Pharmacokinetic-target occupancy analysis' (E = Emax * [basmisanil] / (EC50 + [basmisanil])). EC50: Results / Discussion; data Figure 5b and Supplementary Table S5.",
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
        "In Hipp 2021 (human) this was the total plasma concentration measured around the post-dose PET scan (3-5 h post single oral dose of 20-1000 mg), carried as total plasma ng/mL as in Figure 5b and Supplementary Table S5.",
        "The EC50 of 541 ng/mL total plasma corresponds to 67 nM free (human free fraction 5.5%).",
        "Set to 0 for the drug-free baseline scan; occupancy is then 0."
      ),
      source_name = "basmisanil in plasma (ng/mL) (Hipp 2021 Supplementary Table S5; Figure 5b x-axis)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 9L,
    n_studies = 1L,
    age_range = "21-39 years (mean 25.3, SD 5.6)",
    weight_range = "60.2-91.4 kg (mean 78.6, SD 8.8)",
    sex_female_pct = 22.2,
    race_ethnicity = "White 6, Asian 2, Black or African American 1",
    disease_state = "healthy volunteers",
    dose_range = "single oral basmisanil 20 mg (n = 2), 40 mg (n = 2), 80 mg (n = 1), 160 mg (n = 2) or 1000 mg (n = 2)",
    regions = "United Kingdom (PET at Imanova Centre for Imaging Sciences, London; Protocol BP25611, NCT01667367)",
    notes = paste(
      "GABAA-alpha5 occupancy was measured by [11C]-Ro 15-4513 PET: a baseline scan then a post-dose scan 3-5 h after a single oral dose, occupancy = (BPND_baseline - BPND_basmisanil) / BPND_baseline (simplified reference tissue model, cerebellum reference).",
      "The Emax model was fitted to the nine (concentration, occupancy) pairs in GraphPad Prism 5.03.",
      "Occupancy reached 94% in the hippocampus at the 1000 mg dose; Supplementary Table S5 gives five-region occupancy per subject.",
      "The study also enrolled four subjects with Down syndrome whose data are not shown."
    )
  )

  ini({
    # Hipp 2021 human PET occupancy -- simple Emax fitted in GraphPad Prism
    # (Results, 'Pharmacokinetic-target occupancy analysis'):
    #   E = Emax * [basmisanil] / (EC50 + [basmisanil]).
    # The paper reports only EC50; Emax is not printed.

    lemax <- fixed(log(100))
    label("Maximum GABAA-alpha5 receptor occupancy; Emax (%)")
    # Fixed at 100%: the PET occupancy is a fraction of the alpha5-specific
    # baseline BPND, so the asymptote is complete occupancy. The paper does
    # not print Emax; an unconstrained refit of the Supplementary Table S5
    # hippocampus data gives Emax ~118%/EC50 ~785 ng/mL, and with Emax fixed
    # at 100% the hippocampus EC50 is ~504 and the regional-mean EC50 ~579,
    # bracketing the paper's reported ~541 (see the vignette).

    lec50 <- log(541)
    label("Total basmisanil plasma concentration giving half-maximal occupancy; EC50 (ng/mL)")
    # Results / Discussion: EC50 approximately 541 ng/mL total plasma
    # (67 nM free plasma concentration).

    # Hipp 2021 reports no residual error and no between-subject variance for
    # this naive-pooled Emax fit, so the residual SD is fixed to 0 and the
    # model predicts the typical value only.
    addSd <- fixed(0)
    label("Additive residual SD on occupancy; percentage points; not reported by Hipp 2021 (%)")
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # Hipp 2021 Results Emax equation: occupancy (%) is 0 at zero
    # concentration and approaches emax (100%) at saturating exposure.
    occupancy <- emax * CP_BASMISANIL_NGML / (CP_BASMISANIL_NGML + ec50)
    occupancy ~ add(addSd)
  })
}
