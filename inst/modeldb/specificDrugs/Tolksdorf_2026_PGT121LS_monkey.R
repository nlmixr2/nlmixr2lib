Tolksdorf_2026_PGT121LS_monkey <- function() {
  description <- "Preclinical (rhesus macaque). Two-compartment population PK model with linear elimination for PGT121-LS reference protein (recombinant anti-HIV-1 V3-glycan broadly neutralizing IgG1 antibody carrying the M428L/N434S FcRn-enhancing mutations) after a single 1 mg/kg IV dose in male rhesus macaques (Tolksdorf 2026). Typical values only; the RNA-LNP translation sub-model the paper fitted on top of this structure (ka, Fmax, FD50) is not packaged because its parameter values are not published."
  reference <- "Tolksdorf F, Nelke J, Johannson R, Caesar J, Chaturvedi A, Kopp A, Fischer L, Malz A, Kratochvil S, Gerhard I, Bogen JP, Morin C, Kullmann M, Seaman MS, Tomaras GD, Yates NL, Ackerman ME, Weiner JA, Ellinghaus U, Stadler CR, Sahin U, Le Douce V. RNA-encoded PGT121-LS anti-HIV antibody: Comprehensive preclinical characterization and translational pharmacokinetics. Mol Ther Nucleic Acids. 2026;37:103102. doi:10.1016/j.omtn.2026.103102. PMCID PMC13676711. Structural parameters from Supplemental Table S5 ('NHP parameters' column)."
  vignette <- "Tolksdorf_2026_PGT121LS"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "PGT121-LS", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "PGT121-LS", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight. Required because the Table S5 'NHP parameters' are per-kilogram values referenced to 70 kg (see notes); the model divides them by 70 and multiplies by WT to obtain absolute clearances and volumes for a monkey.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear (exponent 1) weight normalisation, which is how the printed values relate to the observed data, not an estimated allometric exponent. Concentrations predicted for a mg/kg dose do not depend on WT. Study animals weighed 3.7-5.9 kg at dosing (Tolksdorf 2026 Methods, Animals and husbandry). Time-fixed.",
      source_name = "BW"
    )
  )

  population <- list(
    species = "rhesus macaque (Macaca mulatta)",
    n_subjects = 3,
    n_studies = 1,
    age_range = "4-6 years",
    weight_range = "3.7-5.9 kg at the onset of dosing (all 15 study animals)",
    sex_female_pct = 0,
    race_ethnicity = NA,
    disease_state = "Healthy, SHIV-uninfected, non-naive male rhesus macaques; no anti-drug antibodies detected in any IV-dosed animal over 180 days.",
    dose_range = "Single 1.0 mg/kg IV dose of PGT121-LS reference protein (n = 3), sampled for 180 days. The RNA-LNP arms (0.5 and 1.6 mg/kg IV RNA-LNP, n = 3 each) were fitted with this structure fixed and are not represented here.",
    regions = "Charles River Laboratories Montreal ULC, Laval, Canada",
    notes = "Fitted in Phoenix NLME 8.3.5 (FOCE-ELS). The paper reports IIV on CL, Vc and Vp and a residual error model but no magnitudes; both are fixed to zero here. Concentrations are serum PGT121-LS titers by binding antibody multiplex assay (BAMA)."
  )

  ini({
    # Supplemental Table S5 prints the 'NHP parameters' with absolute units
    # (L, L/day), but the values are per-kg quantities multiplied by 70:
    # CL = Dose / AUC0-inf = 1 mg/kg / 546.1 mg*day/L (Figure 4D, reference
    # protein) = 0.00183 L/day/kg, and 0.00183 * 70 = 0.128, the printed 0.13.
    # Read as absolute, the printed Vc = 2.32 L would give a 1 mg/kg C0 of
    # about 2 ug/mL in a 5 kg monkey, against an observed Cmax of 33.1 ug/mL.
    # The human column of the same table is reproduced only under this reading
    # (see Tolksdorf_2026_PGT121LS_human). Values are therefore divided by 70
    # here and multiplied by WT in model().
    lcl <- log(0.13 / 70); label("Clearance per kg body weight (L/day/kg)") # Table S5, CL 'NHP parameters' 0.13 (L/day), per 70 kg
    lvc <- log(2.32 / 70); label("Central volume of distribution per kg body weight (L/kg)") # Table S5, Vc 'NHP parameters' 2.32 (L), per 70 kg
    lq <- log(0.74 / 70); label("Intercompartmental clearance per kg body weight (L/day/kg)") # Table S5, Q 'NHP parameters' 0.74 (L/day), per 70 kg
    lvp <- log(1.77 / 70); label("Peripheral volume of distribution per kg body weight (L/kg)") # Table S5, Vp 'NHP parameters' 1.77 (L), per 70 kg

    etalcl ~ fixed(0) # Results 'inter-individual variability was identified on CL, Vc, and Vp'; magnitude not reported
    etalvc ~ fixed(0) # Results 'inter-individual variability was identified on CL, Vc, and Vp'; magnitude not reported
    etalvp ~ fixed(0) # Results 'inter-individual variability was identified on CL, Vc, and Vp'; magnitude not reported

    propSd <- fixed(0); label("Proportional residual error, form and magnitude not reported (fraction)")
  })
  model({
    cl <- exp(lcl + etalcl) * WT
    vc <- exp(lvc + etalvc) * WT
    q <- exp(lq) * WT
    vp <- exp(lvp + etalvp) * WT

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
