ChandraDeb_2024_enrofloxacin_cattle <- function() {
  description <- "QSP (within-host, cattle). Deterministic ODE model of subcutaneous enrofloxacin (modelled as combined enrofloxacin + ciprofloxacin) in steers and its effect on two bacterial populations: commensal Escherichia coli in the gut (colon) and the respiratory pathogen Pasteurella multocida in the lung. A subcutaneous depot feeds a plasma concentration state (via a conversion factor); plasma distributes to colon and lung drug states, each eliminated first-order. Each bacterial species is split into a susceptible and a resistant subpopulation that grow logistically against a shared carrying capacity, are killed by a sigmoidal (Emax) concentration-dependent death term at the respective site (higher half-maximal concentration for the resistant subpopulation), and carry a fractional fitness cost on the resistant growth rate; P. multocida additionally has an immunological clearance term. Used to compare approved and non-approved enrofloxacin dose regimens for the trade-off between clearing P. multocida and selecting resistance in commensal E. coli. No IIV or residual error is reported; the packaged model is for typical-value (deterministic) simulation."
  reference <- paste(
    "Chandra Deb L, Timsina A, Lenhart S, Foster D, Lanzas C (2024).",
    "Quantifying trade-offs between therapeutic efficacy and resistance",
    "dissemination for enrofloxacin dose regimens in cattle.",
    "Scientific Reports 14:20516.",
    "doi:10.1038/s41598-024-70741-8.",
    "PK structure and the drug/E. coli parameters derive from",
    "Erwin et al. (2020) PLoS ONE 15(2):e0228138; doi:10.1371/journal.pone.0228138.",
    sep = " "
  )
  vignette <- "ChandraDeb_2024_enrofloxacin_cattle"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/mL"
  )

  # Enrofloxacin is dosed as a subcutaneous bolus into depot_sc. The dose is
  # the TOTAL milligrams delivered = (mg/kg regimen) x (body weight in kg); the
  # per-steer data the model was fit to entered the dose this way (Erwin 2020
  # supplementary data file, DOSE column = mg/kg x body weight, e.g. 2987.5 mg
  # for a 239 kg steer at 12.5 mg/kg). Steers weighed 124-241 kg; a 200 kg
  # reference reproduces the published plasma peaks (~1-3 ug/mL) and the Table 3
  # resistant-E. coli percentages.
  dosing <- "depot_sc"

  # Non-canonical ODE states: the plasma / lung drug-concentration states and
  # the four bacterial subpopulation states are specific to this within-host
  # model. depot_sc and colon are canonical.
  paper_specific_compartments <- c(
    "plasma",
    "lung",
    "ecoli_s",
    "ecoli_r",
    "pmult_s",
    "pmult_r"
  )
  paper_specific_parameters <- c(
    "c50_ecoli_r",
    "c50_ecoli_s",
    "c50_pmult_r",
    "c50_pmult_s",
    "ecoli_r0",
    "ecoli_s0",
    "fcost_ecoli",
    "fcost_pmult",
    "growth_ecoli",
    "growth_pmult",
    "k_ce",
    "k_le",
    "k_plasma_colon",
    "k_plasma_lung",
    "kkill_ecoli",
    "kkill_pmult",
    "pmult_r0",
    "pmult_s0",
    "popmax_ecoli",
    "popmax_pmult"
  )

  # Issue #482: what each ODE state holds, its state units, and the biological
  # matrix. The drug states hold the combined concentration of enrofloxacin and
  # its active metabolite ciprofloxacin (modelled together); their units are a
  # concentration, not an amount, because the published model integrates
  # concentration directly. The bacterial states hold colony-forming-unit
  # counts.
  compartmentData <- list(
    depot_sc = list(
      analyte = "enrofloxacin + ciprofloxacin (combined active)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    plasma = list(
      analyte = "enrofloxacin + ciprofloxacin (combined active)",
      units = "ug/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    colon = list(
      analyte = "enrofloxacin + ciprofloxacin (combined active)",
      units = "ug/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    lung = list(
      analyte = "enrofloxacin + ciprofloxacin (combined active)",
      units = "ug/mL",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    ecoli_s = list(
      analyte = "Escherichia coli (susceptible, MIC <= ECOFF)",
      units = "CFU",
      specimen = "faeces",
      verified = TRUE
    ),
    ecoli_r = list(
      analyte = "Escherichia coli (resistant, MIC > ECOFF)",
      units = "CFU",
      specimen = "faeces",
      verified = TRUE
    ),
    pmult_s = list(
      analyte = "Pasteurella multocida (susceptible, MIC <= ECOFF)",
      units = "CFU",
      specimen = "epithelial lining fluid",
      verified = FALSE
    ),
    pmult_r = list(
      analyte = "Pasteurella multocida (resistant, MIC > ECOFF)",
      units = "CFU",
      specimen = "epithelial lining fluid",
      verified = FALSE
    )
  )

  population <- list(
    species = "cattle (Holstein-Friesian steers); within-host model",
    n_subjects = 12,
    n_studies = 2,
    age_range = "6 months",
    weight_range = "124-241 kg",
    disease_state = "healthy steers; model represents bovine respiratory disease (Pasteurella multocida) and commensal gut Escherichia coli",
    dose_range = "enrofloxacin 3.75-12.5 mg/kg subcutaneous, single or repeated (24 h apart)",
    notes = "PK fit to 12 steers over two experiments (Foster 2016 PLoS ONE / J Vet Pharmacol Ther, re-analysed by Erwin 2020 PLoS ONE). E. coli measured as CFU in faeces; P. multocida dynamics calibrated to a cleared-infection scenario. Parameter values in Chandra Deb 2024 Table 1."
  )

  ini({
    # Every value is a fixed constant of the published deterministic model
    # (Chandra Deb 2024 Table 1): the drug and E. coli parameters were estimated
    # in Monolix or taken from the literature, and the P. multocida parameters
    # were calibrated to an infection-cleared scenario. No estimation
    # uncertainty, IIV, or residual error is reported, so every parameter is
    # held fixed for typical-value simulation.

    # ---- Drug disposition (enrofloxacin + ciprofloxacin combined) -----------
    ka <- fixed(0.44)
    label("Drug absorption rate, subcutaneous depot -> plasma (1/h)")  # Table 1 'k'; fixed from Erwin et al. 2020
    f_plasma <- fixed(0.0016)
    label("Drug conversion factor into plasma (ug*kg/mg/mL)")  # Table 1 'beta' = 0.0016 ug mg-1 kg mL-1; estimated
    k_plasma_colon <- fixed(0.16)
    label("Net drug transfer rate, plasma -> colon (1/h)")  # Table 1 'alpha'; estimated
    k_plasma_lung <- fixed(0.16)
    label("Net drug transfer rate, plasma -> lung (1/h)")  # Table 1 'gamma'; estimated
    k_ce <- fixed(0.53)
    label("Drug elimination rate from colon (1/h)")  # Table 1 'vartheta'; estimated
    k_le <- fixed(0.24)
    label("Drug elimination rate from lung (1/h)")  # Table 1 'delta'; estimated

    # ---- Commensal E. coli (gut / colon) ------------------------------------
    growth_ecoli <- fixed(0.28)
    label("E. coli net growth rate (1/h)")  # Table 1 'sigma'; estimated
    popmax_ecoli <- fixed(484577)
    label("E. coli maximum carrying capacity (CFU)")  # Table 1 'Nemax'; estimated
    kkill_ecoli <- fixed(1.01)
    label("E. coli maximum drug-induced death rate (1/h)")  # Table 1 'd'; calibrated
    c50_ecoli_s <- fixed(0.25)
    label("Colon drug concentration for half-maximal kill, susceptible E. coli (ug/mL)")  # Table 1 'Cs50'; Liu et al. 2021
    c50_ecoli_r <- fixed(0.471)
    label("Colon drug concentration for half-maximal kill, resistant E. coli (ug/mL)")  # Table 1 'Cr50'; calibrated
    fcost_ecoli <- fixed(0.05)
    label("Fitness cost of resistant E. coli (fraction)")  # Table 1 'c'; calibrated

    # ---- Pathogen P. multocida (lung) ---------------------------------------
    growth_pmult <- fixed(0.25)
    label("P. multocida net growth rate (1/h)")  # Table 1 'lambda'; calibrated
    popmax_pmult <- fixed(512861)
    label("P. multocida maximum carrying capacity (CFU)")  # Table 1 'Nmmax'; calibrated
    kkill_pmult <- fixed(0.40)
    label("P. multocida maximum drug-induced death rate (1/h)")  # Table 1 'eta'; calibrated
    c50_pmult_s <- fixed(0.016)
    label("Lung drug concentration for half-maximal kill, susceptible P. multocida (ug/mL)")  # Table 1 'Ls50'; Bello et al. 2019
    c50_pmult_r <- fixed(0.125)
    label("Lung drug concentration for half-maximal kill, resistant P. multocida (ug/mL)")  # Table 1 'Lr50'; Bello et al. 2019
    fcost_pmult <- fixed(0.05)
    label("Fitness cost of resistant P. multocida (fraction)")  # Table 1 'p' = 0.05 (0.10 for the infection-cleared scenario); calibrated
    kdeath_imm_pmult <- fixed(0.14)
    label("P. multocida immunological death rate (1/h)")  # Table 1 'phi' = 0.14 (0.22 for the infection-cleared scenario); calibrated

    # ---- Initial bacterial populations --------------------------------------
    ecoli_s0 <- fixed(400000)
    label("Initial susceptible E. coli (CFU)")  # Model description, initial conditions
    ecoli_r0 <- fixed(1000)
    label("Initial resistant E. coli (CFU)")  # Model description, initial conditions
    pmult_s0 <- fixed(40000)
    label("Initial susceptible P. multocida (CFU)")  # Model description, initial conditions
    pmult_r0 <- fixed(1000)
    label("Initial resistant P. multocida (CFU)")  # Model description, initial conditions
  })

  model({
    # Initial conditions for the bacterial populations (drug states start at 0).
    ecoli_s(0) <- ecoli_s0
    ecoli_r(0) <- ecoli_r0
    pmult_s(0) <- pmult_s0
    pmult_r(0) <- pmult_r0

    # ---- Drug disposition ---------------------------------------------------
    # depot_sc holds total mg of drug; plasma/colon/lung are concentrations.
    d/dt(depot_sc) <- -ka * depot_sc
    d/dt(plasma) <- f_plasma * ka * depot_sc - (k_plasma_colon + k_plasma_lung) * plasma
    d/dt(colon) <- k_plasma_colon * plasma - k_ce * colon
    d/dt(lung) <- k_plasma_lung * plasma - k_le * lung

    # ---- Commensal E. coli in the gut ---------------------------------------
    # Logistic growth against the shared carrying capacity, minus a sigmoidal
    # (Emax) drug-kill term driven by the colon concentration. The resistant
    # subpopulation grows at a fitness-cost-reduced rate and has a higher
    # half-maximal killing concentration.
    d/dt(ecoli_s) <-
      growth_ecoli * (1 - (ecoli_s + ecoli_r) / popmax_ecoli) * ecoli_s -
      kkill_ecoli * colon / (colon + c50_ecoli_s) * ecoli_s
    d/dt(ecoli_r) <-
      (1 - fcost_ecoli) * growth_ecoli * (1 - (ecoli_s + ecoli_r) / popmax_ecoli) * ecoli_r -
      kkill_ecoli * colon / (colon + c50_ecoli_r) * ecoli_r

    # ---- Pathogen P. multocida in the lung ----------------------------------
    # Same structure as E. coli, with an additional immunological clearance
    # term (kdeath_imm_pmult) on both subpopulations. The printed dSm/dt in
    # Chandra Deb 2024 (Eq. for susceptible P. multocida) multiplies the growth
    # term by Rm rather than Sm; that is a transcription error (the susceptible
    # subpopulation self-replicates, as in the matching dSe/dt and the text's
    # logistic-growth description), so pmult_s is used here. See the vignette's
    # Assumptions and deviations section.
    d/dt(pmult_s) <-
      growth_pmult * (1 - (pmult_s + pmult_r) / popmax_pmult) * pmult_s -
      kkill_pmult * lung / (lung + c50_pmult_s) * pmult_s -
      kdeath_imm_pmult * pmult_s
    d/dt(pmult_r) <-
      (1 - fcost_pmult) * growth_pmult * (1 - (pmult_s + pmult_r) / popmax_pmult) * pmult_r -
      kkill_pmult * lung / (lung + c50_pmult_r) * pmult_r -
      kdeath_imm_pmult * pmult_r

    # ---- Reported outputs ---------------------------------------------------
    ecoli_total <- ecoli_s + ecoli_r
    pmult_total <- pmult_s + pmult_r
  })
}
