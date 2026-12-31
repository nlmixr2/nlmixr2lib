Krzyzanski_2023_creatinine <- function() {
  description <- paste(
    "Population model of serum creatinine (sCr) over the first 10 days of",
    "life in (near)term neonates with moderate-to-severe hypoxic-ischemic",
    "encephalopathy treated with therapeutic hypothermia (Krzyzanski 2023).",
    "Quasi-steady-state creatinine kinetics with no dosing and no ODE: sCr =",
    "(1 + Q(PNA)/UF) * (ksyn/GFR0) / (GFR(PNA)/GFR0), with a Gaussian",
    "tubular back-flow Q(PNA)/UF peaking at PNAp and a sigmoid Emax rise of",
    "GFR/GFR0 from 1 at birth to GFRss/GFR0. Time is postnatal age in days.",
    "Acute kidney injury selects PNA50 and the Hill coefficient, and acute",
    "kidney injury crossed with neonatal death selects ksyn/GFR0 (cell-means",
    "form). The back-flow parameters and their gestational-age slopes are",
    "fixed from the reference-population model of Krzyzanski 2021.",
    sep = " "
  )
  reference <- paste(
    "Krzyzanski W, Wintermark P, Annaert P, Groenendaal F, Sahin S,",
    "Oncel MY, Armangil D, Koc E, Battin MR, Gunn AJ, Frymoyer A,",
    "Chock VY-L, Keles E, Mekahli D, van den Anker J, Smits A, Allegaert K.",
    "A Population Model of Time-Dependent Changes in Serum Creatinine in",
    "(Near)term Neonates with Hypoxic-Ischemic Encephalopathy During and",
    "After Therapeutic Hypothermia. AAPS J. 2023;26(1):4.",
    "doi:10.1208/s12248-023-00851-0.",
    "Fixed back-flow parameters from: Krzyzanski W, Smits A, Van Den Anker J,",
    "Allegaert K. Population model of serum creatinine as time-dependent",
    "covariate in neonates. AAPS J. 2021;23:86. doi:10.1208/s12248-021-00612-x.",
    sep = " "
  )
  vignette <- "Krzyzanski_2023_creatinine"
  units <- list(
    time = "day (postnatal age, PNA)",
    dosing = "n/a (no exogenous dosing; endogenous creatinine model)",
    concentration = "mg/dL"
  )

  covariateData <- list(
    GA = list(
      description = "Gestational age at birth",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject. Acts only through the fixed linear",
        "relationships on PNAp and Qmax/UF carried from Krzyzanski 2021,",
        "P = theta * (1 + slope * (GA - 34.2)) (Eq. 6). GA was not retained",
        "as a covariate on the parameters estimated in the hypothermia",
        "cohort. Cohort median 39 weeks (range 34-42; Table I)."
      ),
      source_name = "GA"
    ),
    DIS_ARF = list(
      description = "Acute kidney injury (KDIGO, any stage) during the first 10 days of life",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = any KDIGO acute kidney injury (sCr rise >= 0.3 mg/dL within",
        "48 h, or >= 1.5-fold the lowest prior sCr within 7 days; urine",
        "output not available), 0 = none. Time-fixed per subject. Selects",
        "PNA50 and the Hill coefficient, and (with DEATH_NEONATAL) the",
        "ksyn/GFR0 cell. 79 of 975 subjects (Table I)."
      ),
      source_name = "AKI"
    ),
    DEATH_NEONATAL = list(
      description = "Neonatal death (day 1-28 of life)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = died within the neonatal period (day 1-28), 0 = survived past",
        "day 28. An outcome-defined stratum, not a predictor available at",
        "dosing. With DIS_ARF it selects the ksyn/GFR0 cell. 148 of 975",
        "subjects (Table I)."
      ),
      source_name = "DEATH"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 975,
    n_observations = 4636,
    age_range = "postnatal age 0-10 days (sampling median 3 days, range 1-10)",
    ga_range = "34-42 weeks (median 39)",
    weight_range = "birth weight 1750-6230 g (median 3340 g)",
    sex_female_pct = NA,
    disease_state = paste(
      "(Near)term neonates with moderate-to-severe hypoxic-ischemic",
      "encephalopathy treated with therapeutic hypothermia during the first",
      "3 days of life; 79 with acute kidney injury, 148 neonatal deaths"
    ),
    dose_range = "n/a (endogenous creatinine)",
    regions = "Multicentre pooled cohort (Keles 2022); centres not listed in this paper",
    notes = paste(
      "Retrospective pooled sCr data of Keles et al. (Neonatology",
      "2022;119:686-94), restricted to sCr <= 2 mg/dL and GA <= 42 weeks",
      "(1136 subjects and 4724 observations before restriction). Jaffe",
      "values were converted to IDMS-traceable enzymatic equivalents",
      "(Eq. 1). Sex was not reported."
    )
  )

  paper_specific_parameters <- c("lgfrmax_gfrbirth", "lpna_backflow_peak", "lqmax_uf")

  ini({
    # Final model, Krzyzanski 2023 Table II. Estimated typical values are
    # cell means (Eq. 7): theta = theta_COV=1 * COV + theta_COV=0 * (1 - COV).
    # Stratum levels: nrf / arf = DIS_ARF 0 / 1; surv / died = DEATH_NEONATAL 0 / 1.
    lpna50_nrf <- log(1.94)
    label("PNA at half of the GFR rise, no acute kidney injury (day)") # Table II, PNA50 AKI=0 = 1.94 day (RSE 3.5%)
    lpna50_arf <- log(6.21)
    label("PNA at half of the GFR rise, acute kidney injury (day)") # Table II, PNA50 AKI=1 = 6.21 day (RSE 10.8%)
    lgfrmax_gfrbirth <- log(1.74)
    label("Steady-state GFR relative to GFR at birth, GFRss/GFR0 (unitless)") # Table II, GFRss/GFR0 = 1.74 (RSE 2.0%)
    lksyn_gfrbirth_nrf_surv <- log(0.631)
    label("Creatinine synthesis rate over GFR at birth, no AKI, survived (mg/dL)") # Table II, ksyn/GFR0 AKI=0 DEATH=0 = 0.631 mg/dL (RSE 1.4%)
    lksyn_gfrbirth_arf_surv <- log(0.785)
    label("Creatinine synthesis rate over GFR at birth, AKI, survived (mg/dL)") # Table II, ksyn/GFR0 AKI=1 DEATH=0 = 0.785 mg/dL (RSE 2.9%)
    lksyn_gfrbirth_nrf_died <- log(0.750)
    label("Creatinine synthesis rate over GFR at birth, no AKI, died (mg/dL)") # Table II, ksyn/GFR0 AKI=0 DEATH=1 = 0.750 mg/dL (RSE 2.9%)
    lksyn_gfrbirth_arf_died <- log(0.834)
    label("Creatinine synthesis rate over GFR at birth, AKI, died (mg/dL)") # Table II, ksyn/GFR0 AKI=1 DEATH=1 = 0.834 mg/dL (RSE 4.4%)
    hill_nrf <- 4.46
    label("Hill coefficient of the GFR rise, no acute kidney injury (unitless)") # Table II, gamma AKI=0 = 4.46 (RSE 7.7%)
    hill_arf <- 22.8
    label("Hill coefficient of the GFR rise, acute kidney injury (unitless)") # Table II, gamma AKI=1 = 22.8 (RSE 28.2%)

    # Back-flow parameters fixed from the reference model (Table II '**';
    # Krzyzanski 2021 Table 1 final model).
    lk_backflow <- fixed(log(0.709))
    label("Time-scale factor of the Gaussian back-flow, 1/SD (1/day)") # Table II, K = 0.709 1/day, fixed
    lpna_backflow_peak <- fixed(log(2.42))
    label("PNA at the back-flow peak at GA 34.2 weeks (day)") # Table II, PNAp = 2.42 day, fixed
    lqmax_uf <- fixed(log(0.575))
    label("Peak back-flow relative to urine flow, Qmax/UF, at GA 34.2 weeks (unitless)") # Table II, Qmax/UF = 0.575, fixed
    cov_ga_pna_backflow_peak <- fixed(-0.0747)
    label("Fractional change in PNAp per week of GA from 34.2 weeks (1/week)") # Table II, GA_PNAp = -0.0747, fixed
    cov_ga_qmax_uf <- fixed(0.0178)
    label("Fractional change in Qmax/UF per week of GA from 34.2 weeks (1/week)") # Table II, GA_Qmax/UF = 0.0178, fixed

    # IIV variances (log-normal), Table II final model.
    etalpna50 ~ 0.220 # Table II, PNA50 IIV 0.220 (49.6% CV)
    etalgfrmax_gfrbirth ~ 0.0955 # Table II, GFRss/GFR0 IIV 0.0955 (31.7% CV)
    etalksyn_gfrbirth ~ 0.0180 # Table II, ksyn/GFR0 IIV 0.0180 (13.5% CV)
    etahill ~ 0.168 # Table II, gamma IIV 0.168 (42.8% CV)
    etalk_backflow ~ fixed(0.207) # Table II, K IIV 0.207 (48.0% CV), from Krzyzanski 2021
    etalpna_backflow_peak ~ fixed(0.11) # Table II, PNAp IIV 0.11 (34.1% CV), from Krzyzanski 2021
    etalqmax_uf ~ fixed(0.153) # Table II, Qmax/UF IIV 0.153 (40.7% CV), from Krzyzanski 2021

    # Additive error on log(sCr) (Eq. 8), sigma^2 = 0.0227.
    expSd <- sqrt(0.0227)
    label("Residual SD of log serum creatinine (unitless)") # Table II, sigma^2 = 0.0227 (RSE 3.2%)
  })

  model({
    # Time is postnatal age in days.
    pna <- time
    ga_dev <- GA - 34.2

    # Eq. 6: proportional GA relationships fixed from Krzyzanski 2021.
    pna_backflow_peak <- exp(lpna_backflow_peak + etalpna_backflow_peak) * (1 + cov_ga_pna_backflow_peak * ga_dev)
    qmax_uf <- exp(lqmax_uf + etalqmax_uf) * (1 + cov_ga_qmax_uf * ga_dev)
    k_backflow <- exp(lk_backflow + etalk_backflow)

    # Eq. 7 cell means selected by acute kidney injury and neonatal death.
    pna50 <- exp(
      lpna50_arf * DIS_ARF + lpna50_nrf * (1 - DIS_ARF) + etalpna50
    )
    hill_i <- (hill_arf * DIS_ARF + hill_nrf * (1 - DIS_ARF)) * exp(etahill)
    lksyn_cell <- lksyn_gfrbirth_nrf_surv *
      (1 - DIS_ARF) *
      (1 - DEATH_NEONATAL) +
      lksyn_gfrbirth_arf_surv * DIS_ARF * (1 - DEATH_NEONATAL) +
      lksyn_gfrbirth_nrf_died * (1 - DIS_ARF) * DEATH_NEONATAL +
      lksyn_gfrbirth_arf_died * DIS_ARF * DEATH_NEONATAL
    ksyn_gfrbirth <- exp(lksyn_cell + etalksyn_gfrbirth)
    gfrmax_gfrbirth <- exp(lgfrmax_gfrbirth + etalgfrmax_gfrbirth)

    # Eq. 3: Gaussian tubular back-flow relative to urine flow.
    q_uf <- qmax_uf * exp(-k_backflow^2 / 2 * (pna - pna_backflow_peak)^2)
    # Eq. 4 divided by GFR0: GFR relative to its value at birth.
    gfr_gfrbirth <- 1 +
      (gfrmax_gfrbirth - 1) * pna^hill_i / (pna50^hill_i + pna^hill_i)
    # Eq. 2: quasi-steady-state serum creatinine (mg/dL).
    Cc <- (1 + q_uf) * ksyn_gfrbirth / gfr_gfrbirth

    Cc ~ lnorm(expSd)
  })
}
