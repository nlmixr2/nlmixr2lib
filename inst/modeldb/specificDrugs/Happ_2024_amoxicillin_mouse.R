Happ_2024_amoxicillin_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, C57BL/6J). Two-compartment population PK model for",
    "single intragastric amoxicillin (10-350 ug) in naive and",
    "Influenza A / Streptococcus pneumoniae superinfected mice (Happ 2024,",
    "PAGE 32 Abstr 10809, FAIR study). First-order absorption from gut",
    "(depot) and first-order elimination and distribution with apparent (/F)",
    "parameters; peripheral volume Vp/F fixed to 36 mL during model",
    "development. Superinfection lowers CL/F to 66.7% (23.8 vs 35.7 mL/h)",
    "and increases Vc/F to 203.4% (30.1 vs 14.8 mL) of naive estimates,",
    "prolonging central elimination half-life 3.1-fold. Log-additive",
    "residual error (SD = 0.433 on log scale); inter-individual variability",
    "not reported (76 serum samples from 76 mice) and encoded as fixed(0).",
    sep = " "
  )
  reference <- paste(
    "Happ MSR, Aulin LBS, Mondeme M, Baldry M, Huisinga W, Faveeuw C,",
    "Sirard JC, Kloft C, Michelet R. Quantifying the impact of infection on",
    "murine antibiotic exposure in the framework of non-conventional",
    "treatment modalities within the FAIR study. PAGE 32 (2024) Abstr 10809",
    "[www.page-meeting.org/?abstract=10809].",
    sep = " "
  )
  vignette <- "Happ_2024_amoxicillin_mouse"
  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ug/mL"
  )

  compartmentData <- list(
    depot = list(
      analyte = "amoxicillin",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "amoxicillin",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "amoxicillin",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    DIS_INFECT_ACTIVE = list(
      description = "Active murine Influenza A / Streptococcus pneumoniae superinfection status (1 = superinfected mouse, 0 = naive uninfected mouse).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (naive mouse)",
      notes = paste(
        "Time-fixed per mouse. Experimental superinfection protocol (Abstract",
        "Methods and Poster Methods): intranasal Influenza A virus (H3N2,",
        "70 PFU) 7 days before intranasal Streptococcus pneumoniae D39",
        "(5 x 10^4 CFU), with single intragastric amoxicillin administered",
        "12 h after bacterial inoculation. Enters as a log-additive shift on",
        "CL/F (23.8 vs 35.7 mL/h; 66.7% of naive) and Vc/F (30.1 vs 14.8 mL;",
        "203.4% of naive, reported as 204% in abstract text; both p < 0.01).",
        "Note that sex and age differed between groups in the source data",
        "(naive: female, 7 weeks old; superinfected: male, 8 weeks old).",
        sep = " "
      ),
      source_name = "infection status (naive vs superinfection)"
    )
  )

  population <- list(
    species = "mouse (C57BL/6J)",
    n_subjects = 76L,
    n_observations = 76L,
    n_studies = 2L,
    age_range = "7-8 weeks (naive: 7 weeks; superinfected: 8 weeks)",
    sex_female_pct = 34.2,
    disease_state = paste(
      "Naive uninfected mice (n = 26, female, 7 weeks old) and",
      "superinfected pneumonia mice (n = 50, male, 8 weeks old) inoculated",
      "intranasally with Influenza A virus H3N2 (70 PFU) at -7 days and",
      "Streptococcus pneumoniae D39 (5 x 10^4 CFU) at -12 h prior to dosing.",
      sep = " "
    ),
    dose_range = paste(
      "Single intragastric (i.g.) amoxicillin: naive mice 10 ug (n = 2),",
      "50 ug (n = 22), or 350 ug (n = 2); superinfected mice 150 ug",
      "(n = 50), given 12 h after bacterial inoculation.",
      sep = " "
    ),
    regions = "France (Institut Pasteur de Lille) and Germany (Freie Universitaet Berlin; University of Potsdam)",
    notes = paste(
      "Abstract Methods/Results and Poster Methods/Figure 1. Total of 76",
      "serum samples collected up to 8 h post-dose from 76 C57BL/6J mice",
      "(1 sample per mouse) and assayed by LC-MS/MS-ESI (LLOQ = 0.05 ug/mL);",
      "7 of 76 samples (9.21%) were below LLOQ and handled using the Beal",
      "M3 method in NONMEM 7.5.1. All estimated parameters had RSE < 36%.",
      "Body weight was not reported in the abstract or poster.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters -- Happ 2024 PAGE 32 Poster Figure 1.
    # Apparent oral (/F) values; F is not separated. Reference state is the
    # naive uninfected mouse (DIS_INFECT_ACTIVE = 0). All estimated parameters
    # had RSE < 36%; Vp/F was fixed to 36 mL during model development.
    lka <- log(4.71);      label("First-order absorption rate constant ka (1/h)")                    # Poster Figure 1: Absorption rate constant = 4.71 h^-1
    lcl <- log(35.7);      label("Apparent oral clearance in naive mice, CL/F (mL/h)")               # Poster Figure 1: Clearance/F naive = 35.7 mL/h
    lvc <- log(14.8);      label("Apparent central volume of distribution in naive mice, Vc/F (mL)") # Poster Figure 1: Central distribution volume/F naive = 14.8 mL
    lq  <- log(5.65);      label("Apparent intercompartmental clearance Q/F (mL/h)")                 # Poster Figure 1: Distributional clearance = 5.65 mL/h
    lvp <- fixed(log(36)); label("Apparent peripheral volume of distribution Vp/F (mL)")             # Poster Figure 1: Peripheral distribution volume/F = 36 mL* (footnote: fixed to respective value during model development)

    # Covariate effects of superinfection (DIS_INFECT_ACTIVE = 1 vs naive = 0).
    # Poster Figure 1 reports separate typical values for naive and
    # superinfection states (CL/F: 35.7 vs 23.8 mL/h; Vc/F: 14.8 vs 30.1 mL);
    # Abstract Results states CL in infected = 66.7% and Vc = 204% of naive
    # (p < 0.01). Exact log ratios reproduce the printed Figure 1 estimates.
    cov_dis_infect_active_cl <- log(23.8 / 35.7); label("Log-scale effect of superinfection on CL/F (unitless)") # Poster Figure 1: CL/F superinfection 23.8 vs naive 35.7 mL/h (66.7%, Abstract Results)
    cov_dis_infect_active_vc <- log(30.1 / 14.8); label("Log-scale effect of superinfection on Vc/F (unitless)") # Poster Figure 1: Vc/F superinfection 30.1 vs naive 14.8 mL (203.4%; 204% in Abstract Results)

    # Inter-individual variability -- NOT reported in the Happ 2024 abstract
    # or poster (76 serum samples from 76 mice, 1 sample per mouse, so IIV
    # is not identifiable separately from residual variability). Encoded as
    # fixed(0) rather than substituting placeholders; see vignette Errata.
    etalka ~ fixed(0) # IIV not reported in Happ 2024 abstract or poster
    etalcl ~ fixed(0) # IIV not reported in Happ 2024 abstract or poster
    etalvc ~ fixed(0) # IIV not reported in Happ 2024 abstract or poster
    etalq  ~ fixed(0) # IIV not reported in Happ 2024 abstract or poster
    etalvp ~ fixed(0) # IIV not reported in Happ 2024 abstract or poster

    # Residual error -- Poster Figure 1: 'SD additive residual error, log scale: 0.433'.
    expSd <- 0.433; label("Log-additive residual error SD on natural-log scale (unitless)") # Poster Figure 1: SD additive residual error, log scale = 0.433
  })

  model({
    # 1. Individual PK parameters (naive reference when DIS_INFECT_ACTIVE = 0;
    #    superinfected when DIS_INFECT_ACTIVE = 1).
    ka <- exp(lka + etalka)
    cl <- exp(lcl + cov_dis_infect_active_cl * DIS_INFECT_ACTIVE + etalcl)
    vc <- exp(lvc + cov_dis_infect_active_vc * DIS_INFECT_ACTIVE + etalvc)
    q  <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    # 2. Micro-constants (1/h)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment ODE system with first-order absorption from gut (depot).
    #    Amounts in ug; rates in 1/h.
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 4. Serum amoxicillin concentration: ug / mL = ug/mL.
    Cc <- central / vc

    # 5. Additive residual error on the natural-log scale (SD = 0.433).
    Cc ~ lnorm(expSd)
  })
}
