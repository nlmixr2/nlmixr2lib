Kim_2023_propofol_bis <- function() {
  description <- paste(
    "Pharmacodynamic inhibitory sigmoid Emax model for the Bispectral Index",
    "(BIS, dimensionless 0-100 processed-EEG sedation index) versus propofol",
    "effect-site concentration (Ce, ug/mL) during stepwise effect-site",
    "target-controlled infusion (TCI) induction in 49 female adult patients",
    "scheduled for breast cancer surgery with (n = 24) or without (n = 25)",
    "prior neoadjuvant chemotherapy (Kim 2023). BIS declines from a drug-free",
    "baseline E0 = 94.20 toward a maximal-effect plateau Emax = 42.00",
    "(encoded as lrmax_bis) with Ce50 = 2.98 ug/mL and Hill slope gamma =",
    "3.41. No inter-individual random variability was assumed (naive pooled",
    "NONMEM 7.5 fit), and no residual-error magnitude was reported (addSd_BIS",
    "held at 0 for deterministic typical-value simulation). Age and history",
    "of neoadjuvant chemotherapy were screened as covariates and neither was",
    "retained. Propofol PK was not fit in the source paper -- effect-site Ce",
    "is supplied as the time-varying covariate CEFFECT (predicted by the",
    "Schnider 1998 TCI controller in the source study). The companion",
    "ordinal MOAA/S sedation-probability model is",
    "modellib('Kim_2023_propofol_moaas').",
    sep = " "
  )
  reference <- paste(
    "Kim M, Lee J, Kim J, Choi B, Ki S. (2023).",
    "Effect of neoadjuvant chemotherapy on effect-site concentration of",
    "propofol for sedation in patients with breast cancer.",
    "Anesthesia and Pain Medicine 18(1):29-36.",
    "doi:10.17085/apm.22201. PMID: 36746899. PMCID: PMC9902627.",
    sep = " "
  )
  vignette <- "Kim_2023_propofol"
  units <- list(
    time = "min",
    dosing = "(not applicable; propofol effect-site concentration is supplied as the time-varying covariate CEFFECT)",
    concentration = "ug/mL (propofol effect-site concentration via CEFFECT); output BIS is a unitless 0-100 index"
  )

  covariateData <- list(
    CEFFECT = list(
      description = "Time-varying propofol effect-site concentration (ug/mL) driving the inhibitory sigmoid Emax BIS response",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "In the source study, CEFFECT is the propofol effect-site concentration",
        "(Ce, ug/mL) predicted by the Orchestra Base Primea effect-site TCI",
        "pump (Fresenius Kabi, France) running the Schnider 1998 propofol",
        "pharmacokinetic/pharmacodynamic model (Kim 2023 Methods). Target Ce",
        "started at 1.5 ug/mL and was raised in 0.2 ug/mL steps once plasma",
        "and effect-site concentrations equilibrated (maintained for 2 min",
        "whenever MOAA/S decreased) until MOAA/S reached 0; BIS was recorded",
        "every 30 s alongside MOAA/S. Users supply CEFFECT from a TCI",
        "simulation or from a propofol PK model coupled to an effect",
        "compartment. Set to 0 for the drug-free baseline."
      ),
      source_name = "Ce"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age at baseline.",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened in NONMEM 7.5 using a minimum objective function value",
        "reduction threshold of 3.84 (df = 1, P < 0.05) and not retained in",
        "the final model (Kim 2023 Methods and Table 4). Cohort eligibility",
        "19-75 years; Group C mean +/- SD 54.08 +/- 12.05 years, Group N",
        "54.52 +/- 9.58 years (Table 1)."
      )
    ),
    PRIOR_CHEMO = list(
      description = "History of neoadjuvant chemotherapy for breast cancer prior to surgery (1 = Group C, received neoadjuvant chemotherapy; 0 = Group N, chemotherapy-naive).",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened in NONMEM 7.5 (delta MOFV >= 3.84, P < 0.05) and not a",
        "significant covariate (Kim 2023 Results: 'A history of neoadjuvant",
        "chemotherapy was not a significant covariate'). Although mean BIS at",
        "LOC was lower in Group C than Group N by t-test (63.87 +/- 7.04 vs",
        "68.44 +/- 6.01, P = 0.018; Table 2), chemotherapy history did not",
        "significantly improve the NONMEM BIS concentration-response model."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 49L,
    n_studies = 1L,
    age_range = "19-75 years (eligibility); Group C 54.08 +/- 12.05 years, Group N 54.52 +/- 9.58 years (mean +/- SD, Kim 2023 Table 1)",
    weight_range = "Group C 61.69 +/- 8.18 kg, Group N 59.04 +/- 6.96 kg (mean +/- SD, Kim 2023 Table 1)",
    height_range = "Group C 157.48 +/- 5.54 cm, Group N 158.76 +/- 4.94 cm (mean +/- SD, Kim 2023 Table 1)",
    bmi_range = "18-29.9 kg/m^2 (eligibility); Group C 24.83 +/- 2.90 kg/m^2, Group N 23.43 +/- 2.70 kg/m^2 (mean +/- SD, Kim 2023 Table 1)",
    sex_female_pct = 100,
    race_ethnicity = "Korean (single centre in Busan; race not tabulated)",
    disease_state = paste(
      "Female adult patients (ASA physical status I-III) scheduled for breast",
      "cancer surgery under general anesthesia. Group C (n = 24 analysed, 1",
      "dropout due to low BIS signal quality index): received neoadjuvant",
      "chemotherapy (AC n = 9, TC n = 7, TCHP n = 7, ED n = 1; mean 25.89",
      "+/- 12.30 days, range 6-62 days since last cycle). Group N (n = 25):",
      "chemotherapy-naive. Exclusions: chemotherapy for non-breast disease,",
      "chronic alcoholism, communication difficulty, anticipated airway",
      "difficulty, sedatives or neuropsychiatric medications."
    ),
    dose_range = paste(
      "Propofol (Fresofol MCT 2%, Fresenius Kabi Korea) via effect-site TCI",
      "(Orchestra Base Primea pump, Schnider 1998 model): initial target Ce",
      "1.5 ug/mL, stepped up by 0.2 ug/mL until MOAA/S = 0. Total propofol",
      "to LOC (MOAA/S <= 1): Group C 126.35 +/- 26.91 mg (2.06 +/- 0.43",
      "mg/kg) over 12.37 +/- 1.89 min; Group N 117.06 +/- 25.23 mg (1.99",
      "+/- 0.38 mg/kg) over 11.66 +/- 2.15 min (Kim 2023 Table 1). No dose",
      "is modelled here; Ce enters as CEFFECT."
    ),
    regions = "Korea (Busan Paik Hospital, Inje University College of Medicine, Busan)",
    biomarkers = paste(
      "Bispectral Index (BIS, Covidien, USA), a dimensionless 0-100",
      "processed-EEG index of hypnotic depth; recorded every 30 s alongside",
      "the MOAA/S assessment. One patient in Group C dropped out due to low",
      "BIS signal quality index (SQI)."
    ),
    notes = paste(
      "Prospective single-centre observational study (IRB BP IRB",
      "2019-01-171); 50 enrolled (25 per group), 49 analysed; 17",
      "postmenopausal in Group C and 15 in Group N (Kim 2023 Table 1).",
      "Population PD modelling in NONMEM 7.5 with 1,000 nonparametric",
      "bootstrap replicates; no inter-individual random variability was",
      "assumed (Table 4 footnote). Parameter estimates are from Kim 2023",
      "Table 4 ('Final model') and verified against Figure 3."
    )
  )

  ini({
    # Fixed-effect estimates from Kim 2023 Table 4 ('Final model'; 'No
    # interindividual random variability was assumed'). The Methods equation
    # defines Emax as the BIS value at maximal effect (an attained minimum
    # plateau level, NOT an increment), so it is encoded under the canonical
    # plateau-level name lrmax_bis rather than lemax.
    le0 <- log(94.20)
    label("Baseline drug-free Bispectral Index, E0 (unitless)") # Table 4 Final model: E0 = 94.20 (RSE 1.10%); bootstrap median 93.80 (92.70, 94.70)
    lrmax_bis <- log(42.00)
    label("Minimum attainable Bispectral Index at maximal effect, Emax (unitless)") # Table 4 Final model: Emax = 42.00 (RSE 11.57%); bootstrap median 43.50 (40.10, 65.41); plateau level
    lec50 <- log(2.98)
    label("Propofol effect-site Ce at half-maximal BIS response, Ce50 (ug/mL)") # Table 4 Final model: Ce50 = 2.98 ug/mL (RSE 1.20%); bootstrap median 2.97 (2.22, 3.00)
    hill <- 3.41
    label("Hill steepness coefficient gamma for Ce versus BIS (unitless)") # Table 4 Final model: gamma = 3.41 (RSE 13.11%); bootstrap median 4.00 (3.18, 5.47); bare natural-scale estimate

    # Kim 2023 Table 4 reports no residual-error parameter for the BIS model.
    # Held at 0 so the model returns deterministic typical-value predictions
    # without inventing an unreported variance (see vignette Assumptions and
    # deviations).
    addSd_BIS <- fixed(0)
    label("Additive residual error on BIS; not reported (unitless)") # Kim 2023 Table 4 reports no residual-error magnitude
  })

  model({
    # 1. Effect-site propofol concentration (ug/mL) from the CEFFECT covariate.
    conc <- max(CEFFECT, 0)

    # 2. Back-transformed structural PD parameters; no IIV in the source model.
    e0 <- exp(le0)
    rmax_bis <- exp(lrmax_bis)
    ec50 <- exp(lec50)

    # 3. Inhibitory sigmoid Emax model for BIS (Kim 2023 Methods, Population
    #    PD analysis, second equation):
    #      E = E0 + (Emax - E0) * Ce^gamma / (Ce50^gamma + Ce^gamma).
    #    At Ce = 0, BIS = e0 = 94.20; at Ce = ec50 = 2.98, BIS = 68.10;
    #    as Ce -> infinity, BIS -> rmax_bis = 42.00.
    BIS <- e0 + (rmax_bis - e0) * conc^hill / (ec50^hill + conc^hill)

    # 4. Observation with zero residual SD (unreported in Kim 2023 Table 4).
    BIS ~ add(addSd_BIS)
  })
}
