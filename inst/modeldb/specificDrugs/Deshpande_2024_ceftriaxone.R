Deshpande_2024_ceftriaxone <- function() {
  description <- paste(
    "Monte Carlo simulation PK model for intravenous ceftriaxone in virtual",
    "adults with Mycobacterium avium complex lung disease (Deshpande 2024).",
    "One-compartment model with the Fraschini 1986 population estimates (total",
    "clearance 1.29 L/h, volume 12.91 L; log-normal IIV 9% and 17.43% CV)",
    "entered as the ADAPT 5 PRIOR, given as a 30-minute infusion once daily.",
    "The epithelial lining fluid (ELF) concentration is the total serum",
    "concentration times the ELF-to-plasma ratio of 12.18 (Dong 2023), and is",
    "treated as unbound. The paper's target is %T>MIC 100% in the ELF. No",
    "residual error (simulation-only model)."
  )
  reference <- paste(
    "Deshpande D, Magombedze G, Boorgula GD, Chapagain M, Srivastava S, Gumbo T.",
    "Ceftriaxone efficacy for Mycobacterium avium complex lung disease in the",
    "hollow fiber and translation to sustained sputum culture conversion in",
    "patients. J Infect Dis. 2024;230(2):e230-e240. doi:10.1093/infdis/jiad545.",
    "PMID 38036299. PMCID PMC11326821.",
    "PK prior from the Supplementary Methods, 'Ceftriaxone clinical dose",
    "selection in silico experiments' (Fraschini F et al. Chemotherapy.",
    "1986;32:192-199, doi:10.1159/000238415); ELF ratio from the Methods (Dong",
    "YN et al. Br J Clin Pharmacol. 2023;89:1491-1494, doi:10.1111/bcp.15616)."
  )
  vignette <- "Deshpande_2024_ceftriaxone"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "ceftriaxone", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 10000L,
    age_range = "not reported (virtual adults)",
    weight_range = "not reported (no covariates in the model)",
    race_ethnicity = "not reported",
    disease_state = paste(
      "Virtual patients with Mycobacterium avium complex pulmonary disease; the",
      "model is a Monte Carlo simulation model, not fitted to patient data."
    ),
    dose_range = paste(
      "Ceftriaxone 0.5, 1, 2 and 3 g once daily as a 30-minute intravenous",
      "infusion (Figure 6C; the Supplementary Methods name 1, 2 and 3 g)."
    ),
    regions = "not applicable (in silico)",
    notes = paste(
      "10000 virtual patients per dose (Methods; the Figure 6C legend says",
      "100000). The authors validated the prior externally against the",
      "clearance, volume, peak and trough after a 2 g dose in Pollock 1982.",
      "Probability of target attainment was calculated against the MIC",
      "distribution of 59 clinical MAC isolates; 2 g once daily gave a",
      "cumulative fraction of response of 93.07% and a PK/PD susceptibility",
      "breakpoint of 64 mg/L."
    )
  )

  ini({
    # Supplementary Methods: 'total clearance 1.29 L/hr (9%) and volume of
    # 12.91 L (17.43%)' from Fraschini et al., entered into the ADAPT PRIOR.
    lcl <- log(1.29); label("Total ceftriaxone clearance (L/h)") # Supplementary Methods, Ceftriaxone clinical dose selection: 'total clearance 1.29 L/hr (9%)'
    lvc <- log(12.91); label("Volume of distribution (L)") # Supplementary Methods, Ceftriaxone clinical dose selection: 'volume of 12.91 L (17.43%)'

    # ELF-to-plasma concentration ratio (Dong 2023), a fixed constant of the
    # Monte Carlo experiment.
    lratio_elf_plasma <- fixed(log(12.18)); label("ELF-to-total-serum concentration ratio (unitless)") # Methods: 'assuming an ELF-to-plasma ratio of 12.18'

    # IIV printed as '% coefficient of variation'; log-normal,
    # omega^2 = log(1 + CV^2).
    etalcl ~ 0.0080676 # Supplementary Methods: CL IIV 9%; log(1 + 0.09^2)
    etalvc ~ 0.0299549 # Supplementary Methods: V IIV 17.43%; log(1 + 0.1743^2)

    # Residual error: not reported; the source performs simulation only.
    propSd <- fixed(0); label("Proportional residual error, serum; ZERO - not reported in source (fraction)") # not reported: simulation-only model
    propSd_Celf <- fixed(0); label("Proportional residual error, ELF; ZERO - not reported in source (fraction)") # not reported: simulation-only model
  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    ratio_elf_plasma <- exp(lratio_elf_plasma)
    kel <- cl / vc

    d/dt(central) <- -kel * central

    Cc <- central / vc
    # ELF concentration; ELF protein is low, so it is taken as unbound (Introduction).
    Celf <- ratio_elf_plasma * Cc
    Cc ~ prop(propSd)
    Celf ~ prop(propSd_Celf)
  })
}
