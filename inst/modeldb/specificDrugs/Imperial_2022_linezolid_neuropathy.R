Imperial_2022_linezolid_neuropathy <- function() {
  description <- paste(
    "Sequential PK-toxicodynamic proportional-odds model of peripheral",
    "neuropathy symptom category (0 = normal, 1 = minimal, 2 = modest,",
    "3 = severe) during and after linezolid treatment of extensively",
    "drug-resistant tuberculosis in the Nix-TB trial (Imperial 2022). An",
    "effect compartment (rate constant ke0) lags the plasma concentration",
    "of the embedded Imperial 2022 linezolid population PK model; the",
    "effect-site concentration drives a sigmoidal Emax increment added to",
    "the cumulative logits, and one inter-individual random effect shifts",
    "the base logit. Higher linezolid exposure raises the probability of",
    "worse neuropathy categories. The PK layer",
    "(modellib('Imperial_2022_linezolid')) is embedded with its parameters",
    "fixed, as in the paper's sequential fit.",
    sep = " "
  )
  reference <- paste(
    "Imperial MZ, Nedelman JR, Conradie F, Savic RM.",
    "Proposed Linezolid Dosing Strategies to Minimize Adverse Events for",
    "Treatment of Extensively Drug-Resistant Tuberculosis.",
    "Clin Infect Dis. 2022;74(10):1736-1747.",
    "doi:10.1093/cid/ciab699. PMID:34604901. PMCID:PMC9155613.",
    sep = " "
  )
  vignette <- "Imperial_2022_linezolid"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "(ordinal neuropathy category 0-3; p0-p2 are per-category probabilities, not a drug concentration)"
  )

  compartmentData <- list(
    depot = list(analyte = "linezolid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "linezolid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "linezolid", units = "mg", specimen = "tissue", verified = TRUE),
    effect = list(analyte = "linezolid (effect-site)", units = "mg/L", specimen = "not applicable", verified = TRUE)
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened on the logits, not retained (Supplemental Methods; Table 2)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened on the logits, not retained."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened on the logits, not retained."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened on the logits, not retained."
    ),
    STUDY_GSUS2004072 = list(
      description = "HIV-positive status indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV negative)",
      notes = "Screened on the logits, not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 88L,
    n_studies = 1L,
    age_range = "18-60 years (Table 1)",
    weight_range = "29-112 kg (Table 1)",
    sex_female_pct = 48,
    disease_state = "Pulmonary XDR-TB or TI/NR MDR-TB; 42-54% living with HIV (Table 1).",
    dose_range = "Oral linezolid 1200 mg daily (600 mg twice daily or 1200 mg once daily) within the 6-month BPaL regimen, with recorded dose reductions/interruptions.",
    regions = "South Africa (Nix-TB trial, NCT02333799)",
    notes = paste(
      "800 neuropathy scores in the 88 model-development participants (970",
      "across all 104). Brief Peripheral Neuropathy Screen maximum symptom",
      "score binned into 4 ordered categories. Sequential PK-toxicodynamic",
      "fit in NONMEM 7.4.1 with the Imperial 2022 linezolid PK model's",
      "individual concentration-time profiles as the exposure driver."
    )
  )

  ini({
    # ---- Embedded Imperial 2022 linezolid PK layer (fixed, sequential fit) ----
    lvmax <- fixed(log(126.4))
    label("Maximum rate of saturable linezolid elimination, Vmax = CLint * Km (mg/h)")
    # Supp Table 2 CLint 7.9 L/h * Km 16 mg/L = 126.4 mg/h (fixed from the PK model)
    lkm <- fixed(log(16))
    label("Michaelis-Menten constant Km (mg/L)")
    # Supp Table 2 Km = 16 mg/L
    lvc <- fixed(log(49))
    label("Apparent central volume of distribution Vc/F (L)")
    # Supp Table 2 Vc = 49 L
    lka <- fixed(log(1.1))
    label("First-order absorption rate constant ka (1/h)")
    # Supp Table 2 ka = 1.1 1/h
    lq <- fixed(log(0.8))
    label("Apparent intercompartmental clearance Q/F (L/h)")
    # Supp Table 2 Q = 0.8 L/h
    lvp <- fixed(log(14))
    label("Apparent peripheral volume of distribution Vp/F (L)")
    # Supp Table 2 Vp = 14 L
    etalvmax ~ fixed(0.031886)
    # Supp Table 2 IIV CLint 18% CV -> 0.031886 (fixed)
    etalvc ~ fixed(0.09749)
    # Supp Table 2 IIV Vc 32% CV -> 0.09749 (fixed)
    etalka ~ fixed(0.543777)
    # Supp Table 2 IIV ka 85% CV -> 0.543777 (fixed)

    # ---- Peripheral neuropathy proportional-odds layer (Supp Table 3) ----
    logit_grade_ge1 <- -1.9
    label("Base cumulative logit for a neuropathy score >= minimal, theta1 (unitless)")
    # Supp Table 3 'Base logit value for score >= minimal, theta1' = -1.9 (RSE 18)
    dlogit_grade_ge2 <- -1.2
    label("Additive logit increment for a score >= modest, theta2 (unitless)")
    # Supp Table 3 'Additive base logit value for score >= modest, theta2' = -1.2 (RSE 9)
    dlogit_grade_ge3 <- -1.9
    label("Additive logit increment for a score = severe, theta3 (unitless)")
    # Supp Table 3 'Additive base logit value for score = severe, theta3' = -1.9 (RSE 9)
    lke0 <- log(5.2e-5)
    label("Effect-compartment equilibration rate constant ke0 (1/h)")
    # Supp Table 3 'ke0' = 5.2E-5 1/h (RSE 3)
    lemax <- log(3.9)
    label("Maximum logit increment of the effect-site exposure response, Emax_PN (unitless)")
    # Supp Table 3 'Emax_PN' = 3.9 (RSE 31)
    lec50 <- log(1.3)
    label("Effect-site concentration for half-maximal effect, ICE50_PN (mg/L)")
    # Supp Table 3 'ICE50_PN' = 1.3 mg/L (RSE 38)
    hill <- 2.4
    label("Hill coefficient of the effect-site exposure response, HILL_PN (unitless)")
    # Supp Table 3 'HILL_PN' = 2.4 (RSE 39)

    etalogit_grade_ge1 ~ 3.61
    # Supp Table 3 inter-individual SD of the base logit = 1.9 (RSE 10) -> variance 1.9^2 = 3.61
  })

  model({
    # ---- Embedded PK layer (Supp Table 1) ----
    vmax <- exp(lvmax + etalvmax)
    km <- exp(lkm)
    vc <- exp(lvc + etalvc)
    ka <- exp(lka + etalka)
    q <- exp(lq)
    vp <- exp(lvp)

    Cc <- central / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - vmax * Cc / (km + Cc) + q / vp * peripheral1 - q / vc * central
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1

    # ---- Effect compartment: dCe/dt = ke0*(Cp - Ce) (Supplemental Methods) ----
    ke0 <- exp(lke0)
    d/dt(effect) <- ke0 * (Cc - effect)
    effect(0) <- 0

    # ---- Sigmoidal effect-site exposure response added to the logits ----
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    e_pn <- emax * effect^hill / (ec50^hill + effect^hill)

    # Proportional-odds cumulative logits (Supplemental Methods):
    #   B1 = theta1 + E_PN + eta; B2 = B1 + theta2; B3 = B2 + theta3.
    b1 <- logit_grade_ge1 + e_pn + etalogit_grade_ge1
    b2 <- b1 + dlogit_grade_ge2
    b3 <- b2 + dlogit_grade_ge3
    l1 <- expit(b1)
    l2 <- expit(b2)
    l3 <- expit(b3)

    # Prob0 = 1 - L1; Prob1 = L1 - L2; Prob2 = L2 - L3; Prob3 = L3 (implied).
    p0 <- 1 - l1
    p1 <- l1 - l2
    p2 <- l2 - l3

    # rxode2 ordinal endpoint on the generic registered `score` state: 4
    # categories carry p0, p1, p2 and 1 - (p0 + p1 + p2); simulated category
    # k is the neuropathy category k - 1 (0 normal, 1 minimal, 2 modest,
    # 3 severe).
    score ~ c(p0, p1, p2)
  })
}
