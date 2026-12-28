Hughes_2025_clofazimine <- function() {
  description <- paste(
    "Two-compartment population PK model for oral clofazimine (50-mg soft",
    "gel capsules) in South African children aged 0 to <18 years treated for",
    "multidrug/rifampicin-resistant tuberculosis (Hughes 2025). First-order",
    "absorption (ka 0.06 1/h) and linear elimination; apparent clearance",
    "3.07 L/h, central volume 282 L, intercompartmental clearance 6.62 L/h",
    "and peripheral volume 9450 L at the mean body weight of 24.9 kg, with",
    "fixed allometric exponents of 0.75 on the clearances and 1 on the",
    "volumes. Between-subject variability on clearance, between-occasion",
    "variability on bioavailability (first semi-intensive sampling occasion",
    "versus all later occasions) and an additive residual error in ug/L."
  )
  reference <- paste(
    "Hughes JA, Solans BP, Garcia-Prats AJ, Draper HR, Schaaf HS, Nielsen JC,",
    "Nortier E, Courtney I, Palmer M, van der Laan L, Savic RM, Hesseling AC",
    "(2025). Pharmacokinetics and Safety of Clofazimine in Children With",
    "Rifampicin-Resistant Tuberculosis. J Infect Dis 231(5):e873-e881.",
    "doi:10.1093/infdis/jiaf057"
  )
  vignette <- "Hughes_2025_clofazimine"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  compartmentData <- list(
    depot = list(
      analyte = "clofazimine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "clofazimine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "clofazimine",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric descriptor for CL/F and Q/F (fixed exponent 0.75) and",
        "V/F and VP/F (fixed exponent 1), normalised to the mean population",
        "weight of 24.9 kg (Table 4 footnote a; Results, Pharmacokinetic",
        "Modeling). Body weight described the data better than fat-free mass."
      ),
      source_name = "WT"
    ),
    OCC = list(
      description = "Sampling occasion for between-occasion variability on bioavailability",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Two occasion levels: OCC = 1 is the first semi-intensive sampling",
        "occasion (week 2 of study clofazimine) and OCC = 2 is every other",
        "sampling occasion (baseline sparse samples, week 16 and the",
        "post-treatment samples), following Results, Pharmacokinetic",
        "Modeling: 'interoccasion variability between the first",
        "semi-intensive sampling occasion and the rest of the sampling",
        "occasions was included on F'. Any other OCC value (for example 0)",
        "switches the between-occasion variability off."
      ),
      source_name = "OCC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = paste(
      "0 to <18 years (eligibility); median 6.0 years (IQR 1.6-14.4);",
      "cohort 1 median 1.6 (0.7-2.1), cohort 2 median 14.4 (13.6-15.8)"
    ),
    weight_range = paste(
      "Median 19.1 kg (IQR 9.5-41.8); cohort 1 (5 to <15 kg) median 9.5",
      "(8.4-11.5), cohort 2 (>=15 kg) median 41.8 (31.6-46.1); mean 24.9 kg"
    ),
    sex_female_pct = 70,
    race_ethnicity = "Not reported (Cape Town, South Africa)",
    disease_state = paste(
      "Multidrug/rifampicin-resistant tuberculosis (80% bacteriologically",
      "confirmed; 90% pulmonary only, 10% pulmonary plus abdominal); 10%",
      "living with HIV (lopinavir/ritonavir- or atazanavir/ritonavir-based",
      "antiretroviral therapy)."
    ),
    dose_range = paste(
      "Clofazimine 50-mg soft gel capsules by WHO weight band (Table 1):",
      "5 to <10 kg 50 mg every second day; 10 to <20 kg 50 mg daily;",
      ">=20 kg 100 mg daily; taken within 30 minutes after a fat-containing",
      "meal. Baseline sparse samples were taken on the routine 100-mg",
      "capsules before the switch to the study formulation."
    ),
    regions = "South Africa (Cape Town)",
    co_medication = paste(
      "Levofloxacin 90%, bedaquiline 50% (all of cohort 2), delamanid 15%",
      "(Table 2)."
    ),
    notes = paste(
      "Open-label phase 1/2 trial (South African National Clinical Trials",
      "Register DOH-27-0620-6415), planned interim analysis of the first 20",
      "evaluable children (10 per weight cohort). Baseline sparse sampling",
      "(2-6 h post-dose and pre-dose), semi-intensive sampling at weeks 2",
      "and 16 (0, 1, 2, 4, 8, 24 h, plus 48 h on alternate-day dosing; 14",
      "children at week 16) and two post-treatment samples in 7 children.",
      "NONMEM 7.5, FOCE-I. Baseline demographics are Table 2; final",
      "estimates are Table 4."
    )
  )

  ini({
    # --- Structural parameters, Table 4 'Pharmacokinetic model' typical
    # values at the mean body weight of 24.9 kg (footnote a).
    lka <- log(0.06)
    label("First-order absorption rate constant ka (1/h)") # Table 4 'Ka, 1/h' = 0.06 (RSE 37%)
    lcl <- log(3.07)
    label("Apparent clearance CL/F at WT = 24.9 kg (L/h)") # Table 4 'CL/F, L/h' = 3.07 (RSE 28%)
    lvc <- log(282)
    label("Apparent central volume V/F at WT = 24.9 kg (L)") # Table 4 'V/F, L' = 282 (RSE 47%)
    lq <- log(6.62)
    label("Apparent intercompartmental clearance Q/F at WT = 24.9 kg (L/h)") # Table 4 'Q/F, L/h' = 6.62 (RSE 14%)
    lvp <- log(9450)
    label("Apparent peripheral volume VP/F at WT = 24.9 kg (L)") # Table 4 'VP/F, L' = 9450 (RSE 41%)
    lfdepot <- fixed(log(1))
    label("Bioavailability F (fraction)") # Table 4 'F' = 1 fix

    # --- Allometric exponents, Table 4 footnote a: 'Scaled to mean body
    # weight (24.9 kg), with exponents of 0.75 for CL and Q and 1 for V and VP'.
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL/F (unitless)") # Table 4 footnote a
    cov_wt_q <- fixed(0.75)
    label("Allometric exponent of body weight on Q/F (unitless)") # Table 4 footnote a
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V/F (unitless)") # Table 4 footnote a
    cov_wt_vp <- fixed(1)
    label("Allometric exponent of body weight on VP/F (unitless)") # Table 4 footnote a

    # --- Between-subject variability, exponential (Methods, Pharmacokinetic
    # Analysis). CV% converted as omega^2 = log(CV^2 + 1).
    etalcl ~ 0.294329 # Table 4 CL/F interindividual 58.5% CV (RSE 27%); log(0.585^2 + 1)

    # --- Between-occasion variability on F, one eta per occasion slot with a
    # common variance (Results, Pharmacokinetic Modeling).
    etaiov_fdepot_1 ~ 0.087282 # Table 4 F interoccasion 30.2% CV (RSE 22%); log(0.302^2 + 1)
    etaiov_fdepot_2 ~ 0.087282 # same variance on the second occasion slot

    # --- Residual error.
    addSd <- 185
    label("Additive residual error SD (ug/L)") # Table 4 'Residual error: additive, ug/L' = 185 (RSE 11%)
  })

  model({
    # 1. Occasion indicators for the between-occasion variability on F.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2

    # 2. Individual parameters, allometric scaling on the mean weight 24.9 kg.
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 24.9)^cov_wt_cl
    vc <- exp(lvc) * (WT / 24.9)^cov_wt_vc
    q <- exp(lq) * (WT / 24.9)^cov_wt_q
    vp <- exp(lvp) * (WT / 24.9)^cov_wt_vp
    fdepot <- exp(lfdepot + iov_fdepot)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. ODE system.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- fdepot

    # 4. Observation: dose in mg and volumes in L give mg/L; x 1000 for ug/L.
    Cc <- 1000 * central / vc
    Cc ~ add(addSd)
  })
}
