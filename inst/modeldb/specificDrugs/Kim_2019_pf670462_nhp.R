Kim_2019_pf670462_nhp <- function() {
  description <- "Preclinical (cynomolgus monkey) brain-distribution PK sub-model of the CK1 (casein kinase 1 delta/epsilon) inhibitor PF-670462: the plasma-brain-cytoplasm-nucleus free-drug transfer chain of a 274-variable systems chronopharmacology (circadian clock) model; the circadian-clock layer is not included (see vignette Errata)"
  reference <- "Kim DW, Chang C, Chen X, Doran A, Gaudreault F, Wager T, DeMarco GJ, Kim JK. Systems approach reveals photosensitivity and PER2 level as determinants of clock-modulator efficacy. Mol Syst Biol. 2019 Jul 26;15(7):e8838. doi: 10.15252/msb.20198838. PMID: 31353796; PMCID: PMC6613017."
  vignette <- "Kim_2019_pf670462_nhp"

  # Concentration-state QSP model: the states are free PF-670462 concentrations
  # (nM), governed by first-order transfer rate constants (1/h). A dose is
  # entered as the free-plasma concentration increment it produces: prodi =
  # 6562.5 nM corresponds to 10 mg/kg (mpk) SC and scales linearly with dose
  # (Dataset EV1 header: 'Depending on the dose level, the value of prodi is
  # scaled').
  units <- list(time = "h", dosing = "nM", concentration = "nM")

  # Dose into the free-plasma compartment. Fast absorption into brain tissue
  # (tmax < 0.75 h; Fig 1B / EV1A) justifies a bolus into plasma rather than an
  # absorption depot.
  dosing <- "pInh"

  covariateData <- list()

  # The four free-drug distribution states of the PF-670462 PK module
  # (Appendix Equation S1 'Kinetics and dynamics of PF-670462'; Table EV1).
  # Held as CONCENTRATIONS (nM), not amounts. The CK1-binding terms that couple
  # these states to the circadian-clock protein tensor x[j][k][l][m][n] are
  # dropped here (see vignette Errata), leaving the linear plasma-brain-
  # cytoplasm-nucleus transfer chain.
  compartmentData <- list(
    pInh = list(analyte = "PF-670462", units = "nM", specimen = "plasma", verified = TRUE),
    bInh = list(analyte = "PF-670462", units = "nM", specimen = "brain ISF", verified = TRUE),
    Inh = list(analyte = "PF-670462", units = "nM", specimen = "tissue", verified = TRUE),
    nInh = list(analyte = "PF-670462", units = "nM", specimen = "tissue", verified = TRUE)
  )

  # These seven transfer/clearance constants belong to this paper's own
  # circadian-clock QSP model and to no other; declared here rather than
  # registered (parameter-names.md, 'Paper-specific parameters'). The eighth
  # modified constant, prodi (the 10-mpk free-plasma dose concentration), is a
  # dose amount entered via the event table, not a model parameter.
  paper_specific_parameters <- c("nlpin", "nepin", "nlbin", "nebin", "k_cytoplasm_nucleus", "k_nucleus_cytoplasm")
  # The four free-drug states carry the authors' Kim-Forger model names.
  paper_specific_compartments <- c("pInh", "bInh", "Inh", "nInh")

  population <- list(
    species = "cynomolgus monkey (Macaca fascicularis)",
    n_subjects = 2L,
    n_studies = 1L,
    age_range = "5-6 years (behavioural cohort); PK cohort age not reported",
    sex = "male",
    disease_state = "healthy",
    dose_range = "10 mg/kg SC (single dose for the PK disposition study)",
    route = "subcutaneous",
    notes = "PK disposition was characterised in N = 2 male cynomolgus macaques given a single 10 mg/kg SC dose (serial plasma sampling 0-24 h; free brain concentration derived from free plasma with fu = 0.15 and a free brain/free plasma ratio Cbu/Cpu = 1). The six bolded PK transfer constants of the PF-670462 module were re-estimated for the NHP against these data and the dark-dark phase-delay effect; the six pharmacodynamic constants and the entire circadian-clock layer were carried unchanged from the mouse model (Kim et al, CPT:PSP 2013). Only the free-drug PK transfer chain is packaged here."
  )

  ini({
    # Dataset EV1 (MSB-19-8838), nM and 1/h. These are among the modified
    # parameters re-estimated for the NHP ('The modified eight parameters are
    # highlighted in red'; six are the bold transfer rates of Fig EV1A). The
    # eighth, prodi = 6562.5 nM (free-plasma concentration for a 10 mg/kg dose),
    # is the dose amount applied in the event table, not a model parameter.
    kel <- 2; label("Clearance rate constant for free PF-670462 from plasma (1/h)") # Dataset EV1 'Clearance rate constant for free CK1 inhibitor in plasma' uinp = 2 /hr
    nlpin <- 1; label("Transfer rate constant, plasma to brain (1/h)") # Dataset EV1 'Transfer rate from plasma to brain for CK1 inhibitor' nlpin = 1 /hr
    nepin <- 1; label("Transfer rate constant, brain to plasma (1/h)") # Dataset EV1 'Transfer rate from brain to plasma for CK1 inhibitor' nepin = 1 /hr (assumed equal to nlpin; EV1A)
    nlbin <- 0.15; label("Transfer rate constant, brain to cytoplasm (1/h)") # Dataset EV1 'Transfer rate from brain to cell for CK1 inhibitor' nlbin = 0.15 /hr
    nebin <- 23; label("Transfer rate constant, cytoplasm to brain (1/h)") # Dataset EV1 'Transfer rate from cell to brain for CK1 inhibitor' nebin = 23 /hr
    k_cytoplasm_nucleus <- 0.533; label("Nuclear localization rate constant, cytoplasm to nucleus (1/h)") # Dataset EV1 'Nuclear localization rate constant for CK1 inhibitor' nlin = 0.533 /hr
    k_nucleus_cytoplasm <- 0.192; label("Nuclear export rate constant, nucleus to cytoplasm (1/h)") # Dataset EV1 'Nuclear export rate constant for CK1 inhibitor' nein = 0.192 /hr
  })
  model({
    # Appendix Equation S1 'Kinetics and dynamics of PF-670462', with the
    # CK1-binding Sum[] terms (which couple to the clock protein tensor)
    # removed. plasma <-> brain tissue <-> cytoplasm <-> nucleus, first-order,
    # eliminated only from plasma at uinp.
    d/dt(pInh) <- -(kel + nlpin) * pInh + nepin * bInh
    d/dt(bInh) <- nlpin * pInh - (nepin + nlbin) * bInh + nebin * Inh
    d/dt(Inh) <- nlbin * bInh - (nebin + k_cytoplasm_nucleus) * Inh + k_nucleus_cytoplasm * nInh
    d/dt(nInh) <- k_cytoplasm_nucleus * Inh - k_nucleus_cytoplasm * nInh
    # Free brain concentration is the measured/validated quantity (Fig 1B);
    # equal to free plasma by the model's assumption nlpin = nepin and the
    # authors' Cbu/Cpu = 1.
    Cc <- bInh
  })
}
