Tanneau_2022_bedaquiline_delamanid_QTcF <- function() {
  description <- "Population concentration-QTcF model for the pharmacodynamic interaction between bedaquiline and delamanid in adults with multidrug-resistant tuberculosis (DELIBERATE trial). The Fridericia-corrected QT interval (QTcF, ms) is the sum of a covariate-adjusted individual baseline, a first-order approach over weeks on treatment to a maximal time effect, a two-harmonic (24 h and 12 h) circadian rhythm on clock time, and a competitive-interaction drug effect in which the two active metabolites - bedaquiline's M2 and delamanid's DM-6705 - act as agonists on a common cardiac receptor and reduce each other's apparent potency (Eq. 3). Baseline QTcF carries additive effects of serum potassium, female sex, Black race and age; IIV is log-normal on baseline and EC50,M2 and proportional on the time effect (a correlated 3x3 block), with Box-Cox-transformed IIV on each of two additive residual-error components. PD-only: the M2 and DM-6705 plasma concentrations are supplied as time-varying covariates, for example from upstream PK models."
  reference <- paste(
    "Tanneau L, Karlsson MO, Rosenkranz SL, Cramer YS, Shenje J, Upton CM,",
    "Morganroth J, Diacon AH, Maartens G, Dooley KE, Svensson EM.",
    "Assessing Prolongation of the Corrected QT Interval with Bedaquiline and",
    "Delamanid Coadministration to Predict the Cardiac Safety of Simplified",
    "Dosing Regimens. Clin Pharmacol Ther. 2022;112(4):873-881.",
    "doi:10.1002/cpt.2685"
  )
  vignette <- "Tanneau_2022_bedaquiline_delamanid_QTcF"
  paper_specific_etas <- c("eta_re_add", "eta_re_repl")
  paper_specific_residual_sds <- c("addSdRepl")
  units <- list(
    time = "h",
    dosing = "(none; PD-only model driven by time on treatment, clock time and two plasma-concentration covariates)",
    concentration = "(observation QTcF is in ms; driving covariates CP_BEDAQUILINE_M2_NGML and CP_DM6705_NGML are in ng/mL)"
  )

  covariateData <- list(
    CP_BEDAQUILINE_M2_NGML = list(
      description = "Plasma concentration of M2 (N-desmethyl bedaquiline), the active metabolite of bedaquiline, at the time of each ECG observation",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying. In Tanneau 2022 this was the individual model-predicted M2 concentration from the previously published bedaquiline PK model (Methods, 'Pharmacokinetic models'; ref 16); for simulation it can be taken from an upstream bedaquiline/M2 PK model. M2, not bedaquiline, drives the QTcF effect (Results). Median (10th, 90th percentile) across ECG timepoints 196.4 (113.9, 344.6) ng/mL (Table 1). Set to 0 to recover the metabolite-free prediction.",
      source_name = "CONCM2"
    ),
    CP_DM6705_NGML = list(
      description = "Plasma concentration of DM-6705, the major metabolite of delamanid, at the time of each ECG observation",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying. In Tanneau 2022 this was the individual model-predicted DM-6705 concentration from the previously published delamanid PK model (Methods; ref 17); for simulation it can be taken from the Cc_dm6705 output of Sasaki_2022_delamanid. DM-6705, not delamanid, drives the QTcF effect (Results). Median (10th, 90th percentile) across ECG timepoints 67.4 (26.27, 121.6) ng/mL (Table 1). Set to 0 to recover the metabolite-free prediction.",
      source_name = "CONCM1"
    ),
    POT = list(
      description = "Baseline serum potassium",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the baseline QTcF linearly as cov_pot_rbase * (POT - 4.150), centred at the 4.150 mmol/L population median (Table 2 footnote c; the paper writes the unit as 'IU/L', a typo for mmol/L - potassium in Table 1 is in mmol/L). Missing values were imputed to the median 4.150 (Methods; control stream 'IF(BPOT.EQ.-99) K2 = 4.150').",
      source_name = "BPOT"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Male is the reference. The control stream codes SEX 0 = male, 1 = female, which is SEXF directly. Adds cov_sexf_rbase = 6.67 ms to the baseline QTcF (Table 2 'Effect of being a female').",
      source_name = "SEX"
    ),
    RACE_BLACK = list(
      description = "Black African race indicator, 1 = Black African, 0 = other",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Reference is non-Black African. The control stream sets BLACK = 1 when the race code is 3 (Black African), 0 otherwise. Adds cov_race_black_rbase = -7.14 ms to the baseline QTcF (Table 2 'Effect of being black'). The DELIBERATE cohort was 41% Black African, 45% mixed race, 1% White (Table 1).",
      source_name = "RACE (== 3)"
    ),
    AGE = list(
      description = "Age at enrolment",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the baseline QTcF linearly as cov_age_rbase * (AGE - 35), centred at the 35-year population median (Table 2 footnote d). Missing values were imputed to the median 35 (control stream 'IF(AGE.EQ.-99) AGE2 = 35').",
      source_name = "AGE"
    ),
    TCLOCK = list(
      description = "Wall-clock time of day of each ECG, on a 0-24 hour scale",
      units = "hour",
      type = "continuous",
      no_reference = paste(
        "Clock time sets the phase of a circadian cosine, which is periodic rather than a shift",
        "away from a reference level, so no value of the clock leaves the effect at one."
      ),
      reference_category = NULL,
      notes = "Time-varying. Drives the two-harmonic circadian rhythm circ = amp1 * cos(2*pi*(TCLOCK - tacro1)/24) + amp2 * cos(2*pi*(TCLOCK - tacro2)/12). ECGs were taken about 4-6 hours post dose, before lunch (Methods). Control stream column CTIME.",
      source_name = "CTIME"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 80L,
    n_studies = 1L,
    age_range = "18-73 years",
    age_median = "35 years",
    weight_range = "35-83 kg",
    weight_median = "54 kg",
    sex_female_pct = 24,
    race_ethnicity = c(`Black African` = 41, `Mixed race` = 45, White = 1, Other = 1, Missing = 11),
    disease_state = "Multidrug-resistant tuberculosis on a multidrug background regimen that excluded clofazimine and moxifloxacin; 38% living with HIV-1",
    dose_range = "Bedaquiline 400 mg daily for 2 weeks then 200 mg thrice weekly for 22 weeks; delamanid 100 mg twice daily with food for 24 weeks; randomised 1:1:1 to bedaquiline, delamanid, or both",
    regions = "South Africa (DELIBERATE trial, NCT02583048)",
    notes = "Phase II open-label randomised controlled trial. 80 of 84 enrolled participants received study treatment and are in the analysis (28 bedaquiline, 26 delamanid, 26 combination). Triplicate ECGs at baseline and every 2 weeks to Week 24; none exceeded 500 ms absolute QTcF. The concentration-QTcF model is built on the base M2-QTcF model of ref 18 (430-participant bedaquiline dataset), refitted here with the NONMEM PRIOR functionality; no covariate search was performed on top of the base model."
  )

  ini({
    # Structural and covariate values are the final estimates of Table 2
    # ('Parameters estimates and uncertainty of the final model'). The
    # supplemental control stream CPT-112-873-s001.mod carries initial
    # estimates, so structural values come from Table 2, not the deck.

    # --- Baseline QTcF ---
    lrbase <- log(401)
    label("Typical baseline QTcF for the reference subject (ms)") # Table 2 'QTcF 0' = 401 (RSE 0.312%)
    cov_pot_rbase <- -1.25
    label("Additive effect of serum potassium on baseline QTcF, per mmol/L from 4.150 (ms/(mmol/L))") # Table 2 'Effect of potassium levels' = -1.25 (RSE 36.2%)
    cov_sexf_rbase <- 6.67
    label("Additive effect of female sex on baseline QTcF (ms)") # Table 2 'Effect of being a female' = 6.67 (RSE 21%)
    cov_race_black_rbase <- -7.14
    label("Additive effect of Black African race on baseline QTcF (ms)") # Table 2 'Effect of being black' = -7.14 (RSE 18.6%)
    cov_age_rbase <- 0.366
    label("Additive effect of age on baseline QTcF, per year from 35 (ms/year)") # Table 2 'Effect of age' = 0.366 (RSE 15%)

    # --- Drug effect (competitive interaction, Eq. 3) ---
    emax <- 25.9
    label("Shared maximal QTcF effect of M2 and DM-6705 (ms)") # Table 2 'E max' = 25.9 (RSE 14.4%); footnote a: same E max for M2 and DM-6705
    lec50_m2 <- log(695)
    label("M2 concentration for half-maximal QTcF effect EC50,M2 (ng/mL)") # Table 2 'EC 50,M2' = 695 (RSE 30.1%)
    ec50_dm6705 <- 205
    label("DM-6705 concentration for half-maximal QTcF effect EC50,DM-6705 (ng/mL)") # Table 2 'EC 50,DM-6705' = 205 (RSE 40.9%)

    # --- Time-on-treatment effect ---
    qtmax <- 7.09
    label("Maximal effect of time on treatment on QTcF (ms)") # Table 2 'QT max' = 7.09 (RSE 8.72%)
    thalf_qtmax <- 7.52
    label("Time on treatment to reach half of QT max (week)") # Table 2 'T 1/2' = 7.52 (RSE 13%)

    # --- Circadian rhythm (two harmonics on clock time) ---
    amp1 <- 2.96
    label("Amplitude of the 24-hour circadian QTcF rhythm (ms)") # Table 2 'A 24' = 2.96 (RSE 40.9%)
    tacro1 <- 4.76
    label("Acrophase (clock-time peak) of the 24-hour circadian QTcF rhythm (h)") # Table 2 'phi24' = 4.76 (RSE 27.3%)
    amp2 <- 1.51
    label("Amplitude of the 12-hour circadian QTcF rhythm (ms)") # Table 2 'A 12' = 1.51 (RSE 25.6%)
    tacro2 <- 4.32
    label("Acrophase (clock-time peak) of the 12-hour circadian QTcF rhythm (h)") # Table 2 'phi12' = 4.32 (RSE 24.1%)

    # --- Interindividual variability ---
    # Correlated 3x3 block on baseline QTcF, QT max and EC50,M2. The diagonal
    # variances are Table 2's final %CV squared (footnote: 'CV is reported as
    # the square root of the variance'): 3.73% -> 0.0013913, 166% -> 2.7556,
    # 155% -> 2.4025. Table 2 prints no off-diagonals, so the correlations are
    # taken from the authors' initial-estimate control stream (OMEGA BLOCK(3):
    # r = -0.1103, +0.2650, +0.3195) and combined with the final variances;
    # cov = r * sqrt(var_i * var_j). The resulting matrix is positive-definite
    # (eigenvalues 3.420, 1.738, 0.00123). The baseline eta is exponential, the
    # QT max eta is proportional and the EC50,M2 eta is exponential.
    etalrbase + etaqtmax + etalec50_m2 ~ c(
      0.0013913,
      -0.0068267, 2.7556,
      0.0153203, 0.8220941, 2.4025
    ) # Table 2 IIV %CV QTcF 0 3.73, QT max 166 (proportional), EC50,M2 155; off-diagonal correlations from control-stream OMEGA BLOCK(3)

    # Box-Cox-transformed IIV on each additive residual-error component. The
    # control stream (lines 80-81) carries an off-by-one THETA index typo for
    # the Box-Cox exponents (it applies THETA(15) and THETA(16)=205, the
    # EC50,DM-6705, so exp(eta)^205 overflows); the fitted model used the
    # standard Petersson (2009) transform with each component's own lambda
    # (Table 2), applied below in model().
    eta_re_add ~ 0.0400 # Table 2 'IIV' of 'Additive RUV' = 20.0% -> 0.200^2 (control-stream OMEGA(4) = 0.0398)
    eta_re_repl ~ 0.055225 # Table 2 'IIV' of 'Additive RUV repl' = 23.5% -> 0.235^2 (control-stream OMEGA(5) = 0.0552)

    boxcox_re_add <- 3.89
    label("Box-Cox shape lambda of the IIV on the additive residual error (unitless)") # Table 2 'Box-Cox IIV RUV' = 3.89 (RSE 21.5%)
    boxcox_re_repl <- 0.874
    label("Box-Cox shape lambda of the IIV on the replicate additive residual error (unitless)") # Table 2 'Box-Cox IIV RUV repl' = 0.874 (RSE 34.7%)

    # --- Residual error ---
    addSd <- 8.77
    label("Additive residual error SD, per ECG timepoint (ms)") # Table 2 'Additive RUV' = 8.77 (RSE 3.98%)
    addSd_repl <- 5.29
    label("Additive residual error SD, per ECG replicate (ms)") # Table 2 'Additive RUV repl' = 5.29 (RSE 3.13%)
  })

  model({
    # Reference / median covariate values (control-stream centring and the
    # median-imputation of missing covariates).
    pot_ref <- 4.150
    age_ref <- 35

    # Baseline QTcF: additive covariate effects on the linear baseline, with
    # log-normal IIV applied multiplicatively (control stream: BASEL =
    # TVBASEL * EXP(ETA1), TVBASEL = THETA(1) + covariate terms).
    base_tv <- exp(lrbase) +
      cov_pot_rbase * (POT - pot_ref) +
      cov_sexf_rbase * SEXF +
      cov_race_black_rbase * RACE_BLACK +
      cov_age_rbase * (AGE - age_ref)
    basel <- base_tv * exp(etalrbase)

    # Drug effect: competitive-interaction model (Eq. 3). Each metabolite is an
    # agonist whose apparent EC50 is inflated by the other metabolite's
    # occupancy of the shared receptor; the two share the maximal effect emax.
    ec50_m2 <- exp(lec50_m2 + etalec50_m2)
    ee_m2 <- emax * CP_BEDAQUILINE_M2_NGML /
      (ec50_m2 * (1 + CP_DM6705_NGML / ec50_dm6705) + CP_BEDAQUILINE_M2_NGML)
    ee_dm6705 <- emax * CP_DM6705_NGML /
      (ec50_dm6705 * (1 + CP_BEDAQUILINE_M2_NGML / ec50_m2) + CP_DM6705_NGML)
    de <- ee_m2 + ee_dm6705

    # Time-on-treatment effect: first-order approach over weeks to the plateau
    # qtmax (proportional IIV). Time axis is hours, converted to weeks.
    timw <- t / 24 / 7
    k_qtmax <- log(2) / thalf_qtmax
    timeff <- qtmax * (1 + etaqtmax) * (1 - exp(-k_qtmax * timw))

    # Two-harmonic circadian rhythm on clock time (absolute amplitudes, ms).
    circ <- amp1 * cos(2 * pi * (TCLOCK - tacro1) / 24) +
      amp2 * cos(2 * pi * (TCLOCK - tacro2) / 12)

    QTcF <- basel + timeff + circ + de

    # Residual error: two additive components (a per-timepoint misspecification
    # error and a per-ECG-replicate error), each scaled by Box-Cox-transformed
    # IIV in the Petersson (2009) form phi = (exp(eta)^lambda - 1) / lambda.
    # The control stream adds the two EPS terms on one record; the marginal SD
    # of a single reading is their root-sum-of-squares.
    phi_re_add <- (exp(eta_re_add)^boxcox_re_add - 1) / boxcox_re_add
    phi_re_repl <- (exp(eta_re_repl)^boxcox_re_repl - 1) / boxcox_re_repl
    sd_qtc <- sqrt((addSd * exp(phi_re_add))^2 + (addSd_repl * exp(phi_re_repl))^2)
    QTcF ~ add(sd_qtc)
  })
}
