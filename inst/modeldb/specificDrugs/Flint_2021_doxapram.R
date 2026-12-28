Flint_2021_doxapram <- function() {
  description <- paste(
    "Joint parent-metabolite population PK model for doxapram and its",
    "active metabolite keto-doxapram in very preterm infants (Flint 2021,",
    "final 'parent and metabolite' model; the same model drives the",
    "model-based exposures of the Poppe 2020 precision-dosing case",
    "series). Doxapram: two-compartment disposition with a first-order",
    "gastroenteral depot (ka 1 1/h, oral bioavailability 73.5%) and two",
    "parallel elimination routes from the central compartment -- formation",
    "of keto-doxapram and clearance through other routes -- each maturing",
    "with postnatal and gestational age as power functions. Keto-doxapram:",
    "two-compartment disposition with central volume held at 1 L.",
    "Inter-individual variability on doxapram other-route clearance,",
    "central volume and keto-doxapram formation clearance, and",
    "inter-occasion variability on doxapram other-route clearance. The",
    "model was fitted in molar equivalents; doses are mg of doxapram",
    "hydrochloride and both outputs are mg/L of the free analyte. The",
    "doxapram-only final model of the same paper is",
    "modellib('Flint_2021_doxapram_parent')."
  )
  reference <- paste(
    "Flint RB, Simons SHP, Andriessen P, Liem KD, Degraeuwe PLJ, Reiss IKM,",
    "Ter Heine R, Engbers AGJ, Koch BCP, de Groot R, Burger DM, Knibbe CAJ,",
    "Voller S; DINO Research Group. The bioavailability and maturing",
    "clearance of doxapram in preterm infants. Pediatr Res.",
    "2021;89(5):1268-1277. doi:10.1038/s41390-020-1037-9.",
    "Applied in: Poppe JA, van Weteringen W, Sebek LLG, Knibbe CAJ, Reiss IKM,",
    "Simons SHP, Flint RB. Precision Dosing of Doxapram in Preterm Infants Using",
    "Continuous Pharmacodynamic Data and Model-Based Pharmacokinetics: An",
    "Illustrative Case Series. Front Pharmacol. 2020;11:665.",
    "doi:10.3389/fphar.2020.00665.",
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
        "with PNA * 30.4375. Power exponent 0.634 on doxapram other-route",
        "clearance and 0.377 on keto-doxapram formation clearance. PNA",
        "advances during treatment (the paper's Fig. 4 profiles fall",
        "over the first days of life as clearance matures), so supply it",
        "per record."
      ),
      source_name = "PNA"
    ),
    GA = list(
      description = "Gestational age at birth",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centred on 25.6 weeks (Table 2 legend, 'median GA = 25.6",
        "weeks'; Table 1 median 25.6, range 23.9-29.4). Power exponent",
        "5.92 on doxapram other-route clearance and 1.96 on keto-doxapram",
        "formation clearance."
      ),
      source_name = "GA"
    ),
    OCC = list(
      description = "Occasion index for the inter-occasion variability on doxapram other-route clearance",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- nesting level of the inter-occasion random effect",
      notes = paste(
        "Consumed by the ini() nesting syntax 'etaiov_lcl ~ ... | OCC'.",
        "Neither Flint 2021 nor its supplement states how an occasion was",
        "defined in the opportunistic-sampling DINO data. Supply an",
        "integer occasion per record."
      ),
      source_name = "occasion (definition not reported)"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Current body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Screened in the stepwise covariate search (Methods, 'Population",
        "PK analysis') and not retained; the parameters are absolute",
        "(L, L/h), not per kg. The Discussion notes a weight effect on",
        "volume may have been missed. Weight enters only through the",
        "mg/kg dose. Median 0.95 kg (0.48-1.61), Table 1."
      )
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
      notes = paste(
        "Screened; on keto-doxapram formation clearance PMA reduced the",
        "OFV by 23.1 points, comparable to GA + PNA (21.8), but the",
        "authors kept GA and PNA separately to reflect intra- and",
        "extra-uterine maturation (Results)."
      )
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened and not retained (Discussion; Supplementary Fig. S5). 28 of 75 female, Methods 'Dataset'."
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
    ),
    central_ketodoxapram = list(
      analyte = "keto-doxapram",
      units = "mg doxapram hydrochloride equivalents",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_ketodoxapram = list(
      analyte = "keto-doxapram",
      units = "mg doxapram hydrochloride equivalents",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 75,
    n_studies = 1,
    n_observations = "302 doxapram and 294 keto-doxapram plasma concentrations",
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
      "15 min (44 of 75 infants; median 2.3 mg/kg), then continuous",
      "maintenance 0.5-2.0 mg/kg/h by IV infusion or by continuous",
      "gastroenteral administration of the IV solution via a nasogastric",
      "tube (median 2.0 mg/kg/h at start); 30 infants switched from IV to",
      "gastroenteral."
    ),
    regions = "The Netherlands (four NICUs)",
    notes = paste(
      "DINO (Drug dosage Improvement in NeOnates) study, ClinicalTrials.gov",
      "NCT02421068, September 2014 - July 2017; sparse opportunistic",
      "sampling (Flint 2021 Methods and Table 1). The abstract quotes a",
      "median GA of 25.9 weeks; Table 1 and the Table 2 centring value",
      "are 25.6 weeks. Poppe 2020 applied the model to 8 of 61 infants",
      "from a separate retrospective doxapram cohort (Poppe 2020 Table 1)."
    )
  )

  ini({
    # ================================================================
    # Doxapram (parent). Flint 2021 Table 2, column 'Final doxapram and
    # keto-doxapram model'. The same point estimates are reprinted in
    # Poppe 2020 Supplementary Table 1 (which differs only in the RSEs
    # and in the additive residual error; see addSd below).
    # ================================================================
    lka <- fixed(log(1))
    label("Gastroenteral absorption rate constant ka (1/h)")          # Flint 2021 Methods 'Population PK analysis': ka fixed to 1 h-1 (sensitivity 0.01-100 showed no influence)
    lfdepot <- log(0.735)
    label("Oral (gastroenteral) bioavailability F1 (fraction)")       # Flint 2021 Table 2: F1 = 0.735 (SIR RSE 10%) [0.616-0.900]
    lcl <- log(0.645)
    label("Doxapram clearance through routes other than keto-doxapram formation at PNA 29 d, GA 25.6 wk (L/h)") # Flint 2021 Table 2: CL DOXAPRAM OTHER ROUTES,p = 0.645 L/h (9%) [0.544-0.767]
    cov_pna_cl <- 0.634
    label("Power exponent of PNA/29 d on doxapram other-route clearance (unitless)") # Flint 2021 Table 2: theta PNA = 0.634 (20%) [0.394-0.881]
    cov_ga_cl <- 5.92
    label("Power exponent of GA/25.6 wk on doxapram other-route clearance (unitless)") # Flint 2021 Table 2: theta GA = 5.92 (23%) [3.38-8.78]
    lvc <- log(1.54)
    label("Doxapram central volume V2 (L)")                             # Flint 2021 Table 2: V2 CENTRAL DOXAPRAM = 1.54 L (26%) [1.02-2.60]
    lq <- log(0.103)
    label("Doxapram intercompartmental clearance Q1 (L/h)")             # Flint 2021 Table 2: Q1 DOXAPRAM = 0.103 L/h (18%) [0.074-0.146]
    lvp <- log(2.18)
    label("Doxapram peripheral volume V4 (L)")                          # Flint 2021 Table 2: V4 PERIPHERAL DOXAPRAM = 2.18 L (18%) [1.46-3.04]

    # ================================================================
    # Keto-doxapram formation and disposition (Table 2, same column).
    # ================================================================
    lcl_form_ketodoxapram <- log(0.115)
    label("Keto-doxapram formation clearance from doxapram at PNA 29 d, GA 25.6 wk (L/h)") # Flint 2021 Table 2: CL FORMATION KETO-DOXAPRAM,p = 0.115 L/h (12%) [0.090-0.147]
    cov_pna_cl_form_ketodoxapram <- 0.377
    label("Power exponent of PNA/29 d on keto-doxapram formation clearance (unitless)") # Flint 2021 Table 2: theta PNA = 0.377 (16%) [0.263-0.501]
    cov_ga_cl_form_ketodoxapram <- 1.96
    label("Power exponent of GA/25.6 wk on keto-doxapram formation clearance (unitless)") # Flint 2021 Table 2: theta GA = 1.96 (41%) [0.41-3.51]
    lcl_ketodoxapram <- log(0.256)
    label("Keto-doxapram elimination clearance (L/h)")                  # Flint 2021 Table 2: CL elimination KETO-DOXAPRAM = 0.256 L/h (12%) [0.202-0.323]
    lvc_ketodoxapram <- fixed(log(1))
    label("Keto-doxapram central volume V3 (L)")                        # Flint 2021 Table 2: V3 CENTRAL KETO-DOXAPRAM = 1 (fixed); Methods: could not be estimated, fixed to 1 L for identifiability
    lq_ketodoxapram <- log(0.0443)
    label("Keto-doxapram intercompartmental clearance Q2 (L/h)")        # Flint 2021 Table 2: Q2 KETO-DOXAPRAM = 0.0443 L/h (43%) [0.0148-0.0867]
    lvp_ketodoxapram <- log(1.24)
    label("Keto-doxapram peripheral volume V5 (L)")                     # Flint 2021 Table 2: V5 PERIPHERAL KETO-DOXAPRAM = 1.24 L (34%) [0.63-2.29]

    # ================================================================
    # Variability. Table 2 reports IIV and IOV in percent with no stated
    # definition; converted with the log-normal identity
    # omega^2 = log(1 + CV^2).
    # ================================================================
    etalcl ~ log(1 + 0.502^2)                # Flint 2021 Table 2: IIV on CL DOXAPRAM OTHER ROUTES = 50.2% (25%)
    etalvc ~ log(1 + 1.196^2)                # Flint 2021 Table 2: IIV on V2 CENTRAL DOXAPRAM = 119.6% (31%)
    etalcl_form_ketodoxapram ~ log(1 + 0.258^2)   # Flint 2021 Table 2: IIV on CL FORMATION KETO-DOXAPRAM = 25.8% (36%)
    etaiov_lcl ~ log(1 + 0.556^2) | OCC      # Flint 2021 Table 2: inter-occasion variability on CL DOXAPRAM OTHER ROUTES = 55.6% (17%)

    # ================================================================
    # Residual error. Table 2 reports ONE combined proportional +
    # additive error for the joint model, applied to both analytes.
    # nlmixr2 does not allow two endpoints to share residual
    # parameters, so the same values are carried twice.
    # ================================================================
    propSd <- 0.313
    label("Proportional residual error, doxapram (fraction)")          # Flint 2021 Table 2: Proportional = 31.3% (9%) [28.9-34.3]
    addSd <- 0.0092
    label("Additive residual error, doxapram (mg/L)")                  # Flint 2021 Table 2: Additive = 0.0092 mg/L (17%) [0.0063-0.0125]; Poppe 2020 Supplementary Table 1 prints 0.0035
    propSd_ketodoxapram <- 0.313
    label("Proportional residual error, keto-doxapram (fraction)")     # Flint 2021 Table 2: Proportional = 31.3%, shared by both analytes
    addSd_ketodoxapram <- 0.0092
    label("Additive residual error, keto-doxapram (mg/L)")             # Flint 2021 Table 2: Additive = 0.0092 mg/L, shared by both analytes
  })

  model({
    # Molecular weights (g/mol). Flint 2021 Methods: 'Amounts of
    # administered doxapram hydrochloride, and concentrations of doxapram
    # and keto-doxapram in plasma, were expressed in molar equivalents.'
    # States hold mg of doxapram hydrochloride equivalents, so a molar
    # model is recovered by converting each concentration to mg/L of
    # its own analyte. Doxapram hydrochloride is the Ph. Eur./USP
    # monohydrate C24H30N2O2.HCl.H2O; doxapram base C24H30N2O2;
    # keto-doxapram C24H28N2O3. The salt and hydrate form is not named in
    # the paper.
    mw_doxapram_hcl <- 432.99
    mw_doxapram <- 378.51
    mw_ketodoxapram <- 392.50

    pna_days <- PNA * 30.4375

    ka <- exp(lka)
    fdepot <- exp(lfdepot)
    cl <- exp(lcl + etalcl + etaiov_lcl) * (pna_days / 29)^cov_pna_cl * (GA / 25.6)^cov_ga_cl
    cl_form_ketodoxapram <- exp(lcl_form_ketodoxapram + etalcl_form_ketodoxapram) *
      (pna_days / 29)^cov_pna_cl_form_ketodoxapram * (GA / 25.6)^cov_ga_cl_form_ketodoxapram
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

    cl_ketodoxapram <- exp(lcl_ketodoxapram)
    vc_ketodoxapram <- exp(lvc_ketodoxapram)
    q_ketodoxapram <- exp(lq_ketodoxapram)
    vp_ketodoxapram <- exp(lvp_ketodoxapram)

    # Flint 2021 Fig. 1: gastroenteral doses enter the depot (V1), IV
    # doses the doxapram central compartment; keto-doxapram is formed
    # from the doxapram central compartment only.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (cl + cl_form_ketodoxapram) * central / vc -
      q * (central / vc - peripheral1 / vp)
    d/dt(peripheral1) <- q * (central / vc - peripheral1 / vp)
    d/dt(central_ketodoxapram) <- cl_form_ketodoxapram * central / vc -
      cl_ketodoxapram * central_ketodoxapram / vc_ketodoxapram -
      q_ketodoxapram * (central_ketodoxapram / vc_ketodoxapram - peripheral1_ketodoxapram / vp_ketodoxapram)
    d/dt(peripheral1_ketodoxapram) <- q_ketodoxapram * (central_ketodoxapram / vc_ketodoxapram - peripheral1_ketodoxapram / vp_ketodoxapram)

    f(depot) <- fdepot

    # Amount/volume is mg/L of doxapram hydrochloride equivalents;
    # rescale by molecular weight to mg/L of each measured analyte.
    Cc <- central / vc * mw_doxapram / mw_doxapram_hcl
    Cc_ketodoxapram <- central_ketodoxapram / vc_ketodoxapram * mw_ketodoxapram / mw_doxapram_hcl

    Cc ~ add(addSd) + prop(propSd)
    Cc_ketodoxapram ~ add(addSd_ketodoxapram) + prop(propSd_ketodoxapram)
  })
}
