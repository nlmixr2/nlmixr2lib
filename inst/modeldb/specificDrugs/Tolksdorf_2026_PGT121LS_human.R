Tolksdorf_2026_PGT121LS_human <- function() {
  description <- "Two-compartment PK model with linear elimination for PGT121-LS reference protein (recombinant anti-HIV-1 V3-glycan broadly neutralizing IgG1 antibody, M428L/N434S Fc) in a typical 70 kg adult, projected by allometric scaling from the rhesus macaque model (Tolksdorf 2026). Typical values only; first-in-human projection, not fitted to human data. The RNA-LNP-encoded (RibobNAb) projection is not packaged because its translation parameters (ka, Fmax, FD50) are not published."
  reference <- "Tolksdorf F, Nelke J, Johannson R, Caesar J, Chaturvedi A, Kopp A, Fischer L, Malz A, Kratochvil S, Gerhard I, Bogen JP, Morin C, Kullmann M, Seaman MS, Tomaras GD, Yates NL, Ackerman ME, Weiner JA, Ellinghaus U, Stadler CR, Sahin U, Le Douce V. RNA-encoded PGT121-LS anti-HIV antibody: Comprehensive preclinical characterization and translational pharmacokinetics. Mol Ther Nucleic Acids. 2026;37:103102. doi:10.1016/j.omtn.2026.103102. PMCID PMC13676711. Parameters from Supplemental Table S5 ('Predicted human parameters' column); allometric exponents from Haraya K, Tachibana T. 2023 (Tolksdorf 2026 reference 79)."
  vignette <- "Tolksdorf_2026_PGT121LS"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "PGT121-LS", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "PGT121-LS", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA,
    n_studies = NA,
    age_range = NA,
    weight_range = "Typical 70 kg adult (reference weight assumed; the paper does not state the human body weight used)",
    sex_female_pct = NA,
    race_ethnicity = NA,
    disease_state = "Projected adults (people with HIV-1 are the intended population); no human data were fitted.",
    dose_range = "Projections in the source: 1 and 2 mg/kg IV single dose and every 3 months (Figure 6D, 6E).",
    regions = NA,
    notes = "Allometric projection from the rhesus macaque reference-protein model (Tolksdorf_2026_PGT121LS_monkey) with exponents 0.55 (CL), 0.6 (Q) and 0.95 (Vc, Vp) for LS-engineered IgG (Supplemental Table S5, citing Haraya and Tachibana 2023). The printed human values are reproduced, within rounding, by scaling the monkey per-kg values for an animal of about 5.1 kg to 70 kg. No inter-individual or residual variability is part of the projection."
  )

  ini({
    lcl <- log(0.04); label("Clearance (L/day)") # Table S5, CL 'Predicted human parameters' 0.04 (L/day)
    lvc <- log(2.03); label("Central volume of distribution (L)") # Table S5, Vc 'Predicted human parameters' 2.03 (L)
    lq <- log(0.25); label("Intercompartmental clearance (L/day)") # Table S5, Q 'Predicted human parameters' 0.25 (L/day)
    lvp <- log(1.55); label("Peripheral volume of distribution (L)") # Table S5, Vp 'Predicted human parameters' 1.55 (L)
  })
  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
  })
}
