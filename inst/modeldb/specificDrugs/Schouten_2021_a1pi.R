Schouten_2021_a1pi <- function() {
  description <- "Two-compartment population PK model for intravenous plasma-derived alpha-1 antitrypsin (alpha-1 proteinase inhibitor, A1-PI) after a single monthly 240 mg/kg augmentation infusion in adults with severe alpha-1 antitrypsin deficiency (Schouten 2021). Linear elimination, no covariates, log-normal IIV on CL, V1 and Q, proportional residual error. The PR3 footprint AaVal541 was measured alongside but was not modelled."
  reference <- paste(
    "Schouten IGM, Mumford RA, Moes DJAR, Hiemstra PS, Stolk J. The Course of",
    "AalphaVal541 as a Proteinase 3 Specific Neo-Epitope after",
    "Alpha-1-Antitrypsin Augmentation in Severe Deficient Patients. Int J Mol",
    "Sci. 2021;22(15):8031. doi:10.3390/ijms22158031.",
    sep = " "
  )
  vignette <- "Schouten_2021_a1pi"
  units <- list(time = "day", dosing = "g", concentration = "g/L")

  # Plasma AAT was measured in g/L by immunoturbidimetry (Methods Section
  # 4.4). Doses are entered in grams so that central / vc is in g/L directly.
  compartmentData <- list(
    central = list(analyte = "alpha-1 antitrypsin", units = "g", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "alpha-1 antitrypsin", units = "g", specimen = "plasma", verified = TRUE)
  )

  # The final model has no covariates: Table 2 lists only CL, V1, Q, V2 and
  # three IIV terms, and the Methods describe no covariate search. The dose
  # is weight-based (240 mg/kg), so body weight enters only through the dose
  # amount in the event table.
  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "50-65 years (median 57.5, IQR 52.5-63.3)",
    weight_range = "52.1-92.0 kg (Table 3; median 71.05 kg)",
    sex_female_pct = 70,
    race_ethnicity = NA_character_,
    disease_state = "Adults with severe alpha-1 antitrypsin deficiency carrying Z/Rare or Rare/Rare SERPINA1 genotypes (Z/Q0Bellingham 2, Z/Q0Amersfoort 1, Z/MProcida 2, Z/MHeerlen 2, Q0Amersfoort/MHeerlen 2, MHeerlen/MHeerlen 1) and emphysema; post-bronchodilator FEV1 54.5 %predicted (IQR 41.3-78.8), KCO 66 %predicted (IQR 36.8-71.3); 6 ex-smokers, no current smokers.",
    dose_range = "Single monthly intravenous infusion of 240 mg/kg plasma-derived AAT (Respreeza, or Prolastin during supply shortages). Five patients received their first-ever infusion; five had received 1-4 earlier monthly infusions.",
    regions = "The Netherlands (Leiden University Medical Center)",
    notes = "Cohort study with blood sampled as part of routine care over the month after one monthly infusion; 20 age-matched healthy non-smokers provided AaVal541 reference values only. Baseline characteristics from Table 1; individual weights and ages from Table 3. NONMEM 7.4.4, FOCE-I; final model checked with a pcVPC (500 simulations) and a 1000-sample bootstrap (Methods Section 4.5)."
  )

  ini({
    # Table 2: 'Estimated pharmacokinetic parameters of the two-compartment
    # population pharmacokinetic model of a single dose of 240 mg/kg AAT'.
    lcl <- log(0.605); label("Clearance of AAT (L/day)") # Table 2 CL (L/day) = 0.605
    lvc <- log(3.14); label("Central volume of distribution (L)") # Table 2 Vcentral (L) = 3.14
    lq <- log(2.11); label("Intercompartmental clearance (L/day)") # Table 2 Q (L/day) = 2.11
    lvp <- log(3.09); label("Peripheral volume of distribution (L)") # Table 2 Vperipheral (L) = 3.09

    # Table 2 prints IIV as CV% without stating the formula; the log-normal
    # conversion omega^2 = log(1 + CV^2) is used (see the vignette for the
    # sqrt(omega^2) alternative). No IIV is reported on V2.
    etalcl ~ log(1 + 0.234^2) # Table 2 Inter-individual variability CL (CV%) = 23.4
    etalvc ~ log(1 + 0.424^2) # Table 2 Inter-individual variability Vcentral (CV%) = 42.4
    etalq ~ log(1 + 1.184^2) # Table 2 Inter-individual variability Q (CV%) = 118.4

    # Section 2.5: 'a two-compartment model in which a proportional error was
    # applied'. The magnitude of the proportional error is not reported in
    # the article or the supplement, so it is fixed to zero here.
    propSd <- fixed(0); label("Proportional residual error; magnitude not reported (fraction)") # Section 2.5 names a proportional error model; its SD is not reported
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Intravenous infusion into the central compartment (Figure S7). Patients
    # have near-absent endogenous AAT, and the model (Figure S5 individual
    # predictions start at zero) carries no endogenous baseline.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in g / volume in L -> plasma AAT in g/L, the units of Table 3 and
    # Figure 5.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
