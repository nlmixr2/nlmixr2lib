Winzenborg_2020_elagolix <- function() {
  description <- paste(
    "Discrete-time first-order Markov exposure-response model for monthly",
    "dysmenorrhea (DYS) and nonmenstrual pelvic pain (NMPP) responder status",
    "and dropout in premenopausal women with moderate-to-severe",
    "endometriosis-associated pain treated with elagolix 150 mg QD, 200 mg",
    "BID or placebo (Winzenborg 2020). Two three-state chains (nonresponder,",
    "responder, dropout), one per endpoint, are linked by correlated",
    "between-subject variability on the logit of the nonresponder ->",
    "responder transition. The monthly mean of the daily average elagolix",
    "concentration (CSS_ELAGOLIX, from the upstream population PK model)",
    "drives Emax terms on the logits of the nonresponder -> responder and",
    "responder -> nonresponder transitions, with a regimen effect (200 mg",
    "BID vs 150 mg QD) on the DYS Emax terms, an age effect on the shared",
    "NMPP EC50, and baseline pain-score effects on the placebo logits.",
    "Dropout probabilities are constant, with a separate probability at",
    "month 7 (the transition into the open-label extension studies). The",
    "chains are simulated record by record: each record is one monthly",
    "visit, starting with a month-0 record in the nonresponder state."
  )
  reference <- paste(
    "Winzenborg I, Polepally AR, Nader A, Mostafa NM, Noertersheuser P, Ng J.",
    "Effect of Elagolix Exposure on Clinical Efficacy End Points in Phase III",
    "Trials in Women With Endometriosis-Associated Pain: An Application of",
    "Markov Model. CPT Pharmacometrics Syst Pharmacol. 2020;9(8):466-475.",
    "doi:10.1002/psp4.12545. Final-model estimates from Table 2; model",
    "structure and covariate forms from the NONMEM control stream in",
    "Supplementary Material S2."
  )
  vignette <- "Winzenborg_2020_elagolix"
  units <- list(
    time = "month (one record per 28-day study month; the chains advance one step per record)",
    dosing = "none (the drug enters only through the CSS_ELAGOLIX covariate; the model consumes no rxode2 dose events)",
    concentration = "ng/mL (CSS_ELAGOLIX)",
    outcome = "state_dys / state_nmpp: simulated state (0 = nonresponder, 1 = responder, 2 = dropped out); p<from><to>_dys / _nmpp: monthly transition probabilities (fraction)"
  )

  covariateData <- list(
    CSS_ELAGOLIX = list(
      description = "Monthly mean of the individual daily average elagolix plasma concentration (Cavg) for the study month that ends at the record",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Derived by the authors from empirical Bayes estimates of the",
        "Winzenborg 2018 elagolix population PK model, accounting for each",
        "patient's compliance (Methods, 'Exposure variable'). The control",
        "stream reads the monthly average daily AUC (MAUC, ng*h/mL) and",
        "computes CAVG = MAUC / 24, so this column is MAUC / 24. 0 for",
        "placebo. Overall mean (5th-95th percentile) 46.5 (14.2-99.9) ng/mL",
        "for 150 mg QD and 130 (38.2-262) ng/mL for 200 mg BID (Results).",
        "Time-varying: each monthly record carries that month's value."
      ),
      source_name = "MAUC / 24 (CAVG)"
    ),
    REGI_BID = list(
      description = "Elagolix dosing regimen indicator: 1 = 200 mg twice daily, 0 = 150 mg once daily (or placebo)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (150 mg QD). The regimen effect multiplies both DYS Emax terms; it has no effect on placebo because CSS_ELAGOLIX = 0 there.",
      notes = "Control stream: REGEFF = 1; IF (TRT.EQ.2) REGEFF = THETA(21), with TRT = 2 for 200 mg BID. Added to correct a VPC misfit of the DYS response by regimen (Results, 'Regimen effect').",
      source_name = "TRT (TRT = 2)"
    ),
    SCORE_DYS = list(
      description = "Baseline dysmenorrhea pain score: mean of the daily Daily Assessment of Endometriosis Pain dysmenorrhea ratings (0 = none to 3 = severe) over the last 35 days of screening",
      units = "(score, 0-3)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value. Centred on 2.17 (control stream) in a proportional effect on the DYS placebo logits: logit = theta * (1 + e * (SCORE_DYS - 2.17)). Table 1 mean 2.2 (range 0.0-3.0).",
      source_name = "BLDYS"
    ),
    SCORE_NMPP = list(
      description = "Baseline nonmenstrual pelvic pain score: mean of the daily Daily Assessment of Endometriosis Pain nonmenstrual pelvic pain ratings (0 = none to 3 = severe) over the last 35 days of screening",
      units = "(score, 0-3)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value. Centred on 1.54 (control stream) in a proportional effect on the NMPP nonresponder -> responder placebo logit. Table 1 mean 1.6 (range 0.1-3.0).",
      source_name = "BLNMPP"
    ),
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Centred on 32 years (median, control stream) in a proportional effect on log10 EC50 of the shared NMPP EC50: log10(EC50) = theta * (1 + e * (AGE - 32)). Table 1 mean 32 (range 18-49).",
      source_name = "AGE"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the stepwise covariate search (Methods, 'Covariate data'); not retained. Table 1 mean 74 kg (range 40-148)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not retained. Table 1 mean 28 (range 16-55)."
    ),
    RACE_BLACK = list(
      description = "Black race indicator (vs white and other)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (white and other)",
      notes = "Screened; not retained. 9% Black (Table 1)."
    ),
    REGION_USA = list(
      description = "Enrolled in the United States (vs outside the United States)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (outside the United States)",
      notes = "Screened; not retained."
    ),
    ESTRADIOL = list(
      description = "Baseline serum estradiol",
      units = "pg/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened together with baseline FSH, LH and progesterone, Hispanic ethnicity, time since endometriosis diagnosis, screening bleeding days and menstrual intensity, previous GnRH therapy, baseline analgesic use, and tobacco or alcohol use; none retained (Methods, 'Covariate data'; Results, 'Covariate analysis')."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1671L,
    n_studies = 4L,
    age_range = "18-49 years (mean 32)",
    weight_range = "40-148 kg (mean 74)",
    sex_female_pct = 100,
    race_ethnicity = c(`White and other` = 91, Black = 9),
    disease_state = "Premenopausal women with surgically diagnosed endometriosis and moderate-to-severe endometriosis-associated pain",
    dose_range = "Placebo, elagolix 150 mg QD or elagolix 200 mg BID orally for 6 months (pivotal), then 6 further months of elagolix 150 mg QD or 200 mg BID (extension; placebo patients who entered the extension were excluded)",
    regions = "United States and outside the United States",
    treatment_arms = c(placebo = 731L, `150 mg QD` = 469L, `200 mg BID` = 471L),
    n_observations = "12143 monthly responder observations per endpoint (DYS and NMPP)",
    baseline_pain = "Baseline DYS score mean 2.2 (0.0-3.0); baseline NMPP score mean 1.6 (0.1-3.0)",
    notes = "Elaris EM-I (NCT01620528) and EM-II (NCT01931670) and their extensions EM-I-ext (NCT01760954) and EM-II-ext (NCT02143713). Winzenborg 2020 Table 1 and Results, 'Patients and data'. Responder status assessed every 28-day month."
  )

  ini({
    # ---- DYS: nonresponder -> responder (Table 2; control stream THETA 1, 7, 8, 23)
    logitp01_dys <- logit(0.0995); label("Placebo logit of the DYS nonresponder -> responder transition at SCORE_DYS 2.17 (Pla01D; probability 0.0995)") # Table 2 'Pla01D' = 0.0995 (estimated on the logit scale, back-transformed for the table)
    emax_01_dys <- 2.42; label("Maximum elagolix effect on the DYS nonresponder -> responder logit, 150 mg QD (Emax,01D; logit units)") # Table 2 'Emax,01D' = 2.42
    lec50_01_dys <- log(36.1); label("Log CSS_ELAGOLIX giving half of emax_01_dys (EC50,01D; ng/mL)") # Table 2 'EC50,01D' = 36.1 ng/mL (estimated as log10, back-transformed for the table)
    e_score_dys_logitp01_dys <- -0.282; label("Proportional change in the Pla01D logit per unit SCORE_DYS above 2.17 (per score unit)") # Table 2 'BLDYS on logit Pla01D' = -0.282

    # ---- DYS: responder -> nonresponder (Table 2; control stream THETA 2, 9, 10, 25)
    logitp10_dys <- logit(0.402); label("Placebo logit of the DYS responder -> nonresponder transition at SCORE_DYS 2.17 (Pla10D; probability 0.402)") # Table 2 'Pla10D' = 0.402 (logit scale, back-transformed for the table)
    emax_10_dys <- -3.03; label("Maximum elagolix effect on the DYS responder -> nonresponder logit, 150 mg QD (Emax,10D; logit units)") # Table 2 'Emax,10D' = -3.03
    lec50_10_dys <- log(134); label("Log CSS_ELAGOLIX giving half of emax_10_dys (EC50,10D; ng/mL)") # Table 2 'EC50,10D' = 134 ng/mL (log10 scale, back-transformed for the table)
    e_score_dys_logitp10_dys <- 0.826; label("Proportional change in the Pla10D logit per unit SCORE_DYS above 2.17 (per score unit)") # Table 2 'BLDYS on logit Pla10D' = 0.826

    # ---- DYS regimen effect (Table 2; control stream THETA 21)
    e_regi_bid_emax_dys <- 1.30; label("Multiplier on emax_01_dys and emax_10_dys for 200 mg BID vs 150 mg QD (REGEFF)") # Table 2 'REGEFF on Emax,01D and Emax,10D' = 1.30

    # ---- NMPP: nonresponder -> responder (Table 2; control stream THETA 11, 17, 18, 22, 24)
    logitp01_nmpp <- logit(0.168); label("Placebo logit of the NMPP nonresponder -> responder transition at SCORE_NMPP 1.54 (Pla01N; probability 0.168)") # Table 2 'Pla01N' = 0.168 (logit scale, back-transformed for the table)
    emax_01_nmpp <- 1.23; label("Maximum elagolix effect on the NMPP nonresponder -> responder logit (Emax,01N; logit units)") # Table 2 'Emax,01N' = 1.23
    lec50_nmpp <- log(53.8); label("Log CSS_ELAGOLIX giving half of the NMPP Emax terms at age 32 years, shared by both NMPP transitions (EC50,01N = EC50,10N; ng/mL)") # Table 2 'EC50,01N = EC50,10N' = 53.8 ng/mL (log10 scale, back-transformed for the table)
    e_age_lec50_nmpp <- -0.0234; label("Proportional change in log EC50 of the NMPP transitions per year of age above 32 (per year)") # Table 2 'Age on EC50,01N = EC50,10N' = -0.0234
    e_score_nmpp_logitp01_nmpp <- -0.422; label("Proportional change in the Pla01N logit per unit SCORE_NMPP above 1.54 (per score unit)") # Table 2 'BLNMPP on logit Pla01N' = -0.422

    # ---- NMPP: responder -> nonresponder (Table 2; control stream THETA 12, 19)
    logitp10_nmpp <- logit(0.195); label("Placebo logit of the NMPP responder -> nonresponder transition (Pla10N; probability 0.195)") # Table 2 'Pla10N' = 0.195 (logit scale, back-transformed for the table)
    emax_10_nmpp <- -1.43; label("Maximum elagolix effect on the NMPP responder -> nonresponder logit (Emax,10N; logit units)") # Table 2 'Emax,10N' = -1.43

    # ---- Dropout (Table 2; control stream THETA 3, 5, 13, 14)
    logitp02_dys <- logit(0.0459); label("Logit of the monthly DYS dropout probability from either state, months 1-6 and 8 onward (P02D = P12D; probability 0.0459)") # Table 2 'P 02D/P 12D' = 0.0459 (logit scale, back-transformed for the table)
    logitp02_nmpp <- logit(0.0522); label("Logit of the monthly NMPP dropout probability from the nonresponder state, months 1-6 and 8 onward (P02N; probability 0.0522)") # Table 2 'P 02N' = 0.0522 (logit scale, back-transformed for the table)
    logitp12_nmpp <- logit(0.0375); label("Logit of the monthly NMPP dropout probability from the responder state, months 1-6 and 8 onward (P12N; probability 0.0375)") # Table 2 'P 12N' = 0.0375 (logit scale, back-transformed for the table)
    logitp03 <- logit(0.242); label("Logit of the month-7 dropout probability from either state, both endpoints (P03D = P13D = P03N = P13N; probability 0.242)") # Table 2 'P 03D = P 13D = P 03N = P 13N' = 0.242 (logit scale, back-transformed for the table)

    # ---- Between-subject variability (Table 2; $OMEGA BLOCK(2)). Additive on
    # the nonresponder -> responder logits. Table 2 lists the two diagonal
    # elements and their covariance, i.e. the raw OMEGA block (variances).
    etalogitp01_dys + etalogitp01_nmpp ~ c(1.26, 1.64, 2.17) # Table 2 'IIV on P 01D' = 1.26, 'Covariance between IIV on P 01D and IIV on P 01N' = 1.64, 'IIV on P 01N' = 2.17
  })

  model({
    # Transition logits (Supplementary Material S2, $PRED). Covariate effects
    # are proportional on the logit, e.g. PLA01D = THETA(1) *
    # (1 + THETA(23) * (BLDYS - 2.17)).
    # REGEFF = 1, or THETA(21) for 200 mg BID (TRT = 2).
    regeff <- e_regi_bid_emax_dys^REGI_BID

    # EC50s are estimated on the log10 scale; the age effect is proportional on
    # log10(EC50), which is the same as on log(EC50): 10^(a * f) = exp(ln(10^a) * f).
    ec50_01_dys <- exp(lec50_01_dys)
    ec50_10_dys <- exp(lec50_10_dys)
    ec50_nmpp <- exp(lec50_nmpp * (1 + e_age_lec50_nmpp * (AGE - 32)))

    eff01_dys <- emax_01_dys * regeff * CSS_ELAGOLIX / (ec50_01_dys + CSS_ELAGOLIX)
    eff10_dys <- emax_10_dys * regeff * CSS_ELAGOLIX / (ec50_10_dys + CSS_ELAGOLIX)
    eff01_nmpp <- emax_01_nmpp * CSS_ELAGOLIX / (ec50_nmpp + CSS_ELAGOLIX)
    eff10_nmpp <- emax_10_nmpp * CSS_ELAGOLIX / (ec50_nmpp + CSS_ELAGOLIX)

    lgt01_dys <- logitp01_dys * (1 + e_score_dys_logitp01_dys * (SCORE_DYS - 2.17)) +
      etalogitp01_dys + eff01_dys
    lgt10_dys <- logitp10_dys * (1 + e_score_dys_logitp10_dys * (SCORE_DYS - 2.17)) + eff10_dys
    lgt01_nmpp <- logitp01_nmpp * (1 + e_score_nmpp_logitp01_nmpp * (SCORE_NMPP - 1.54)) +
      etalogitp01_nmpp + eff01_nmpp
    lgt10_nmpp <- logitp10_nmpp + eff10_nmpp

    # Paper's transition probabilities (P01, P10, P02, P12). The month-7 record
    # (the step from the end of the pivotal studies into the extensions) uses
    # the month-7 dropout probability instead (IF (MONTH.EQ.7) in S2).
    pc01_dys <- expit(lgt01_dys)
    pc10_dys <- expit(lgt10_dys)
    pc01_nmpp <- expit(lgt01_nmpp)
    pc10_nmpp <- expit(lgt10_nmpp)
    pd0_dys <- expit(logitp02_dys)
    pd1_dys <- expit(logitp02_dys)
    pd0_nmpp <- expit(logitp02_nmpp)
    pd1_nmpp <- expit(logitp12_nmpp)
    if (time > 6.5 & time < 7.5) {
      pd0_dys <- expit(logitp03)
      pd1_dys <- expit(logitp03)
      pd0_nmpp <- expit(logitp03)
      pd1_nmpp <- expit(logitp03)
    }

    # Full one-month transition matrices (S2 likelihood): dropout is resolved
    # first and the responder transition applies to those who stay, e.g.
    # P(0 -> 1) = P01 * (1 - P02). Each row sums to 1; dropout is absorbing.
    p02_dys <- pd0_dys
    p01_dys <- pc01_dys * (1 - pd0_dys)
    p00_dys <- 1 - p02_dys - p01_dys
    p12_dys <- pd1_dys
    p10_dys <- pc10_dys * (1 - pd1_dys)
    p11_dys <- 1 - p12_dys - p10_dys
    p02_nmpp <- pd0_nmpp
    p01_nmpp <- pc01_nmpp * (1 - pd0_nmpp)
    p00_nmpp <- 1 - p02_nmpp - p01_nmpp
    p12_nmpp <- pd1_nmpp
    p10_nmpp <- pc10_nmpp * (1 - pd1_nmpp)
    p11_nmpp <- 1 - p12_nmpp - p10_nmpp

    # Simulated chains (0 = nonresponder, 1 = responder, 2 = dropped out). Every
    # subject starts as a nonresponder; lag() is NA on a subject's first record,
    # which is the month-0 record and makes no transition. Each later record is
    # one monthly step. The two endpoints share only the correlated etas.
    u_drop_dys <- rxunif(0, 1)
    u_resp_dys <- rxunif(0, 1)
    u_drop_nmpp <- rxunif(0, 1)
    u_resp_nmpp <- rxunif(0, 1)

    state_prev_dys <- lag(state_dys)
    if (is.na(state_prev_dys)) state_prev_dys <- 3
    state_dys <- state_prev_dys
    if (state_prev_dys == 3) {
      state_dys <- 0
    } else if (state_prev_dys == 0) {
      if (u_drop_dys < pd0_dys) {
        state_dys <- 2
      } else if (u_resp_dys < pc01_dys) {
        state_dys <- 1
      }
    } else if (state_prev_dys == 1) {
      if (u_drop_dys < pd1_dys) {
        state_dys <- 2
      } else if (u_resp_dys < pc10_dys) {
        state_dys <- 0
      }
    }

    state_prev_nmpp <- lag(state_nmpp)
    if (is.na(state_prev_nmpp)) state_prev_nmpp <- 3
    state_nmpp <- state_prev_nmpp
    if (state_prev_nmpp == 3) {
      state_nmpp <- 0
    } else if (state_prev_nmpp == 0) {
      if (u_drop_nmpp < pd0_nmpp) {
        state_nmpp <- 2
      } else if (u_resp_nmpp < pc01_nmpp) {
        state_nmpp <- 1
      }
    } else if (state_prev_nmpp == 1) {
      if (u_drop_nmpp < pd1_nmpp) {
        state_nmpp <- 2
      } else if (u_resp_nmpp < pc10_nmpp) {
        state_nmpp <- 0
      }
    }
  })
}
