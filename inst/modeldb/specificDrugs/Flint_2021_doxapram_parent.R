Flint_2021_doxapram_parent <- function() {
  description <- paste(
    "Doxapram-only population PK model in very preterm infants (Flint",
    "2021, final 'parent' model, fitted to doxapram concentrations",
    "alone). Two-compartment disposition with a first-order gastroenteral",
    "depot (ka 1 1/h, oral bioavailability 73.8%) and a single total",
    "clearance maturing with postnatal and gestational age as power",
    "functions. Inter-individual variability on clearance and central",
    "volume, and inter-occasion variability on clearance. Fitted in",
    "molar equivalents; doses are mg of doxapram hydrochloride and the",
    "output is mg/L of doxapram. The joint doxapram + keto-doxapram final",
    "model of the same paper is modellib('Flint_2021_doxapram')."
  )
  reference <- paste(
    "Flint RB, Simons SHP, Andriessen P, Liem KD, Degraeuwe PLJ, Reiss IKM,",
    "Ter Heine R, Engbers AGJ, Koch BCP, de Groot R, Burger DM, Knibbe CAJ,",
    "Voller S; DINO Research Group. The bioavailability and maturing",
    "clearance of doxapram in preterm infants. Pediatr Res.",
    "2021;89(5):1268-1277. doi:10.1038/s41390-020-1037-9.",
    sep = " "
  )
  vignette <- "Flint_2021_doxapram"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )
  # Intravenous doses (bolus or continuous infusion) enter central; gastroenteral
  # doses enter depot (bioavailability fdepot).
  dosing <- c("central", "depot")

  covariateData <- list(
    PNA = list(
      description = "Postnatal age (time since birth); time-varying",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Flint 2021 Table 2 uses PNA in DAYS centred on the 29-day cohort",
        "median: CL_i = CL_p * (PNA_i / 29)^theta. model() recovers days",
        "with PNA * 30.4375. Power exponent 0.631 on total clearance.",
        "Supply it per record; it advances during treatment."
      ),
      source_name = "PNA"
    ),
    GA = list(
      description = "Gestational age at birth",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Centred on 25.6 weeks (Table 2 legend). Power exponent 6.09 on total clearance.",
      source_name = "GA"
    ),
    OCC = list(
      description = "Occasion index for the inter-occasion variability on doxapram clearance",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- nesting level of the inter-occasion random effect",
      notes = paste(
        "Consumed by the ini() nesting syntax 'etaiov_lcl ~ ... | OCC'.",
        "The occasion definition is not reported in Flint 2021 or its",
        "supplement."
      ),
      source_name = "occasion (definition not reported)"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Current body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened and not retained (Methods; Supplementary Fig. S2). Median 0.95 kg (0.48-1.61), Table 1."
    ),
    WT_BIRTH = list(
      description = "Birth weight",
      units = "kg",
      type = "continuous",
      notes = "Screened and not retained. Median 0.82 kg (0.39-1.29), Table 1."
    ),
    PMA = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      notes = "Screened and not retained; GA and PNA were selected (Supplementary File, parent model)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened and not retained (Supplementary Fig. S2). 28 of 75 female."
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "doxapram",
      units = "mg doxapram hydrochloride equivalents",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "doxapram",
      units = "mg doxapram hydrochloride equivalents",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "doxapram",
      units = "mg doxapram hydrochloride equivalents",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 75,
    n_studies = 1,
    n_observations = "302 doxapram plasma concentrations",
    age_range = "postnatal age 1-52 days at start of doxapram (median 17)",
    ga_range = "23.9-29.4 weeks (median 25.6)",
    weight_range = "0.48-1.61 kg at start of doxapram (median 0.95); birth weight 0.39-1.29 kg (median 0.82)",
    sex_female_pct = 37.3,
    disease_state = paste(
      "Very preterm infants (born before 32 weeks of gestation) with",
      "apnea of prematurity persisting despite caffeine and maximal",
      "noninvasive respiratory support."
    ),
    dose_range = paste(
      "Doxapram hydrochloride: optional IV loading dose 2.0-2.5 mg/kg over",
      "15 min, then continuous 0.5-2.0 mg/kg/h IV or gastroenteral (IV",
      "solution via nasogastric tube)."
    ),
    regions = "The Netherlands (four NICUs)",
    notes = "DINO study, NCT02421068 (Flint 2021 Methods and Table 1)."
  )

  ini({
    # Flint 2021 Table 2, column 'Final parent model'.
    lka <- fixed(log(1))
    label("Gastroenteral absorption rate constant ka (1/h)")          # Flint 2021 Methods 'Population PK analysis': ka fixed to 1 h-1
    lfdepot <- log(0.738)
    label("Oral (gastroenteral) bioavailability F1 (fraction)")       # Flint 2021 Table 2 parent model: F1 = 0.738 (9%) [0.616-0.874]
    lcl <- log(0.788)
    label("Total doxapram clearance at PNA 29 d, GA 25.6 wk (L/h)")    # Flint 2021 Table 2 parent model: CLp = 0.788 L/h (7%) [0.683-0.901]
    cov_pna_cl <- 0.631
    label("Power exponent of PNA/29 d on clearance (unitless)")        # Flint 2021 Table 2 parent model: theta PNA = 0.631 (14%) [0.453-0.794]
    cov_ga_cl <- 6.09
    label("Power exponent of GA/25.6 wk on clearance (unitless)")      # Flint 2021 Table 2 parent model: theta GA = 6.09 (21%) [3.60-8.39]
    lvc <- log(2.66)
    label("Doxapram central volume V2 (L)")                             # Flint 2021 Table 2 parent model: V2 = 2.66 L (17%) [1.84-3.61]
    lq <- log(0.0366)
    label("Doxapram intercompartmental clearance Q1 (L/h)")             # Flint 2021 Table 2 parent model: Q1 = 0.0366 L/h (28%) [0.021-0.061]
    lvp <- log(6.40)
    label("Doxapram peripheral volume V4 (L)")                          # Flint 2021 Table 2 parent model: V4 = 6.40 L (139%) [1.25-31.5]

    # Percent variability converted with omega^2 = log(1 + CV^2); Table 2
    # does not define its percentages.
    etalcl ~ log(1 + 0.411^2)             # Flint 2021 Table 2 parent model: IIV on CLTotal = 41.1% (23%)
    etalvc ~ log(1 + 0.747^2)             # Flint 2021 Table 2 parent model: IIV on V2 = 74.7% (45%)
    etaiov_lcl ~ log(1 + 0.304^2) | OCC   # Flint 2021 Table 2 parent model: inter-occasion variability on CL = 30.4% (25%)

    propSd <- 0.31
    label("Proportional residual error (fraction)")                    # Flint 2021 Table 2 parent model: Proportional = 31% (15%) [26.4-35.7]
    addSd <- 0.0094
    label("Additive residual error (mg/L)")                            # Flint 2021 Table 2 parent model: Additive = 0.0094 mg/L (31%) [0.0057-0.0169]
  })

  model({
    # Fitted in molar equivalents (Flint 2021 Methods). States hold mg of
    # doxapram hydrochloride (Ph. Eur./USP monohydrate,
    # C24H30N2O2.HCl.H2O); the output is mg/L of doxapram base
    # (C24H30N2O2). The salt and hydrate form is not named in the paper.
    mw_doxapram_hcl <- 432.99
    mw_doxapram <- 378.51

    pna_days <- PNA * 30.4375

    ka <- exp(lka)
    fdepot <- exp(lfdepot)
    cl <- exp(lcl + etalcl + etaiov_lcl) * (pna_days / 29)^cov_pna_cl * (GA / 25.6)^cov_ga_cl
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl * central / vc - q * (central / vc - peripheral1 / vp)
    d/dt(peripheral1) <- q * (central / vc - peripheral1 / vp)

    f(depot) <- fdepot

    Cc <- central / vc * mw_doxapram / mw_doxapram_hcl

    Cc ~ add(addSd) + prop(propSd)
  })
}
