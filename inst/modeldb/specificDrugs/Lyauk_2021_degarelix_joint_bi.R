Lyauk_2021_degarelix_joint_bi <- function() {
  description <- paste(
    "Joint bounded-integer (BI) longitudinal model of three symptom scales --",
    "the total International Prostate Symptom Score (IPSS, 0-35), the IPSS",
    "quality-of-life question (QoL, 0-6) and the BPH impact index (BII, 0-13)",
    "-- in men with moderate-to-severe lower urinary tract symptoms secondary",
    "to benign prostatic hyperplasia after a single subcutaneous dose of",
    "degarelix or placebo (Lyauk 2021, joint BI model). One latent value on",
    "the IPSS probit scale (baseline + exponential placebo effect + a",
    "dose-independent offset degarelix effect from day 0) drives all three",
    "scales. The IPSS cut-offs are the fixed probits qnorm((1:35) / 36); the",
    "QoL and BII cut-offs lie on the same latent scale. IPSS and QoL share a",
    "scaling SD g() with a log-normal random effect correlated with the",
    "baseline random effect; the BII has its own scaling SD and random effect.",
    "The QoL and BII cut-offs are the latent midpoints of the IPSS bins in",
    "which Figure 4 of the paper places them, because their final estimates",
    "are not printed."
  )
  reference <- paste(
    "Lyauk YK, Jonker DM, Hooker AC, Lund TM, Karlsson MO. Bounded integer",
    "modeling of symptom scales specific to lower urinary tract symptoms",
    "secondary to benign prostatic hyperplasia. AAPS J. 2021;23(2):33.",
    "doi:10.1208/s12248-021-00568-y.",
    "Model structure from the Supplemental Material section 3.2 NONMEM code;",
    "longitudinal estimates from Supplemental Table 2.1; QoL and BII cut-offs",
    "digitised from Figure 4.",
    sep = " "
  )
  vignette <- "Lyauk_2021_degarelix_bph_symptom_scales"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; treatment enters as the covariate ON_TREATMENT)",
    concentration = "ipssprobit (latent value on the IPSS probit scale); ipss on the continuous 0-36 scale; ipssqol and bii are ordinal endpoints (simulated category k is score k - 1)"
  )

  paper_specific_etas <- c("etapmax", "etaRUV")
  depends <- c("ON_TREATMENT")

  covariateData <- list(
    ON_TREATMENT = list(
      description = "Randomized to any degarelix dose (10, 20 or 30 mg) rather than placebo",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo arm)",
      notes = "Switches on the offset drug effect from the first post-dose record (Supplement 3.2 code 'IF(TIME.GT.0.AND.GRP.GT.0) DRUG=THETA(5)'). Time-fixed per subject.",
      source_name = "GRP"
    )
  )

  paper_specific_parameters <- c(
    "lthalf_placebo",
    "gsd_bii",
    "probitstep1_ipssqol",
    "probitstep2_ipssqol",
    "probitstep3_ipssqol",
    "probitstep4_ipssqol",
    "probitstep5_ipssqol",
    "probitstep1_bii",
    "probitstep2_bii",
    "probitstep3_bii",
    "probitstep4_bii",
    "probitstep5_bii",
    "probitstep6_bii",
    "probitstep7_bii",
    "probitstep8_bii",
    "probitstep9_bii",
    "probitstep10_bii",
    "probitstep11_bii",
    "probitstep12_bii"
  )

  population <- list(
    species = "human",
    n_subjects = 403L,
    n_studies = 1L,
    n_observations = 7352L,
    age_range = "50-87 years (median 65-66 by arm)",
    weight_range = "54.1-183.8 kg (median 84-87 by arm)",
    sex_female_pct = 0,
    disease_state = "Moderate-to-severe lower urinary tract symptoms secondary to benign prostatic hyperplasia (IPSS >= 13 and IPSS quality-of-life score >= 3 at screening)",
    dose_range = "Single subcutaneous injection of placebo or degarelix 10, 20 or 30 mg (40 mg/mL); followed 182 days",
    regions = "Not reported in this paper",
    notes = "Ferring phase II trial CS36 (NCT00947882): placebo n = 98, 10 mg n = 101, 20 mg n = 99, 30 mg n = 105. IPSS and QoL recorded at baseline and days 14, 30, 61, 91, 121, 152 and 182; BII at baseline and days 91 and 182 (3117 IPSS, 3119 QoL and 1116 BII observations). Demographics are from Lyauk 2020 (AAPS J 22:115, Table I), which analysed the same data set."
  )

  ini({
    probitrbase <- 0.13
    label("Baseline latent value on the IPSS probit scale; z-score (unitless)") # Supplemental Table 2.1 'Baseline' = 0.13 (RSE 13.3%)
    pmax <- -0.298
    label("Maximal placebo effect on the IPSS probit scale; z-score (unitless)") # Supplemental Table 2.1 'Asymptote' = -0.298 (RSE 8.9%)
    lthalf_placebo <- log(22.3)
    label("Half-life to reach the maximal placebo effect, Tprog (day)") # Supplemental Table 2.1 'Progression half-life' = 22.3 (RSE 9.8%)
    cov_on_treatment_ipssprobit <- -0.142
    label("Offset degarelix effect on the IPSS probit scale from day 0; z-score (unitless)") # Supplemental Table 2.1 'Drug effect' = -0.142 (RSE 14.4%)
    addSd_ipssprobit <- 0.208
    label("Typical BI scaling SD g() of the IPSS and QoL; z-score (unitless)") # Supplemental Table 2.1 'Standard deviation IPSS and QoL (g())' = 0.208 (RSE 4.1%)
    gsd_bii <- 0.469
    label("Typical BI scaling SD g() of the BII; z-score (unitless)") # Supplemental Table 2.1 'Standard deviation BII (g())' = 0.469 (RSE 5.7%)

    # QoL cut-offs on the IPSS latent scale: the lowest cut-off and the
    # increments to each next one (Supplement 3.2: CO1 = THETA(6), CO2 = CO1 +
    # THETA(7), ...). The final estimates are not printed; each cut-off is the
    # latent midpoint (qnorm(b / 36) + qnorm((b + 1) / 36)) / 2 of the IPSS
    # bin b in which Figure 4 draws it.
    probite0_ipssqol <- -1.48811
    label("QoL 0|1 cut-off on the IPSS latent scale; z-score (unitless)") # Figure 4: QoL 0|1 line at IPSS 2|3 -> bin 2 midpoint -1.48811 (control-stream start -1.42)
    probitstep1_ipssqol <- 0.76851
    label("Increment from the QoL 0|1 to the 1|2 cut-off; z-score (unitless)") # Figure 4: QoL 1|2 line at IPSS 8|9 -> bin 8 midpoint -0.71960 (start -0.764)
    probitstep2_ipssqol <- 0.32649
    label("Increment from the QoL 1|2 to the 2|3 cut-off; z-score (unitless)") # Figure 4: QoL 2|3 line at IPSS 12|13 -> bin 12 midpoint -0.39311 (start -0.373)
    probitstep3_ipssqol <- 0.35827
    label("Increment from the QoL 2|3 to the 3|4 cut-off; z-score (unitless)") # Figure 4: QoL 3|4 line at IPSS 17|18 -> bin 17 midpoint -0.03484 (start -0.038)
    probitstep4_ipssqol <- 0.28116
    label("Increment from the QoL 3|4 to the 4|5 cut-off; z-score (unitless)") # Figure 4: QoL 4|5 line at IPSS 21|22 -> bin 21 midpoint 0.24632 (start 0.271)
    probitstep5_ipssqol <- 0.47328
    label("Increment from the QoL 4|5 to the 5|6 cut-off; z-score (unitless)") # Figure 4: QoL 5|6 line at IPSS 27|28 -> bin 27 midpoint 0.71960 (start 0.672)

    # BII cut-offs, encoded the same way (Supplement 3.2: CO1 = THETA(12), ...)
    probite0_bii <- -1.30182
    label("BII 0|1 cut-off on the IPSS latent scale; z-score (unitless)") # Figure 4: BII 0|1 line at IPSS 3|4 -> bin 3 midpoint -1.30182 (start -1.21)
    probitstep1_bii <- 0.38729
    label("Increment from the BII 0|1 to the 1|2 cut-off; z-score (unitless)") # Figure 4: BII 1|2 line at IPSS 6|7 -> bin 6 midpoint -0.91453 (start -0.948)
    probitstep2_bii <- 0.19493
    label("Increment from the BII 1|2 to the 2|3 cut-off; z-score (unitless)") # Figure 4: BII 2|3 line at IPSS 8|9 -> bin 8 midpoint -0.71960 (start -0.704)
    probitstep3_bii <- 0.24999
    label("Increment from the BII 2|3 to the 3|4 cut-off; z-score (unitless)") # Figure 4: BII 3|4 line at IPSS 11|12 -> bin 11 midpoint -0.46961 (start -0.494)
    probitstep4_bii <- 0.15075
    label("Increment from the BII 3|4 to the 4|5 cut-off; z-score (unitless)") # Figure 4: BII 4|5 line at IPSS 13|14 -> bin 13 midpoint -0.31885 (start -0.299)
    probitstep5_bii <- 0.14378
    label("Increment from the BII 4|5 to the 5|6 cut-off; z-score (unitless)") # Figure 4: BII 5|6 line at IPSS 15|16 -> bin 15 midpoint -0.17507 (start -0.161)
    probitstep6_bii <- 0.14023
    label("Increment from the BII 5|6 to the 6|7 cut-off; z-score (unitless)") # Figure 4: BII 6|7 line at IPSS 17|18 -> bin 17 midpoint -0.03484 (start -0.022)
    probitstep7_bii <- 0.20991
    label("Increment from the BII 6|7 to the 7|8 cut-off; z-score (unitless)") # Figure 4: BII 7|8 line at IPSS 20|21 -> bin 20 midpoint 0.17507 (start 0.177)
    probitstep8_bii <- 0.37390
    label("Increment from the BII 7|8 to the 8|9 cut-off; z-score (unitless)") # Figure 4: BII 8|9 line at IPSS 25|26 -> bin 25 midpoint 0.54897 (start 0.504)
    probitstep9_bii <- 0.17063
    label("Increment from the BII 8|9 to the 9|10 cut-off; z-score (unitless)") # Figure 4: BII 9|10 line at IPSS 27|28 -> bin 27 midpoint 0.71960 (start 0.685)
    probitstep10_bii <- 0.30677
    label("Increment from the BII 9|10 to the 10|11 cut-off; z-score (unitless)") # Figure 4: BII 10|11 line at IPSS 30|31 -> bin 30 midpoint 1.02637 (start 0.933)
    probitstep11_bii <- 0.27544
    label("Increment from the BII 10|11 to the 11|12 cut-off; z-score (unitless)") # Figure 4: BII 11|12 line at IPSS 32|33 -> bin 32 midpoint 1.30182 (start 1.218)
    probitstep12_bii <- 0.89859
    label("Increment from the BII 11|12 to the 12|13 cut-off; z-score (unitless)") # Figure 4: BII 12|13 line inside the open IPSS bin 35 -> qnorm(71/72) = 2.20041, the median of that bin (start 1.94)

    # Supplemental Table 2.1 reports IIV as 100 x SD (sqrt(omega)), the
    # convention of Tables I-III. Baseline and Pmax are additive normal
    # random effects; Tprog and both g() are log-normal.
    etaprobitrbase + etaRUV ~ c(0.059536, 0.072777, 0.366025) # Supplemental Table 2.1 IIV 'Baseline' = 24.4% (0.244^2), 'Standard deviation IPSS and QoL' = 60.5% (0.605^2), 'Baseline - Standard deviation IPSS and QoL correlation' = 49.3% (0.493 * 0.244 * 0.605)
    etapmax ~ 0.146689 # Supplemental Table 2.1 IIV 'Asymptote' = 38.3% -> 0.383^2
    etalthalf_placebo ~ 0.556516 # Supplemental Table 2.1 IIV 'Progression half-life' = 74.6% -> 0.746^2
    etagsd_bii ~ 0.094249 # Supplemental Table 2.1 IIV 'Standard deviation BII' = 30.7% -> 0.307^2
  })

  model({
    # Individual parameters (Supplement 3.2: BASE = THETA + ETA, ASY = THETA +
    # ETA, TPROG = THETA * EXP(ETA), SD = THETA * EXP(ETA) for IPSS/QoL and for
    # BII separately; no drift term)
    rbase_i <- probitrbase + etaprobitrbase
    pmax_i <- pmax + etapmax
    thalf_placebo <- exp(lthalf_placebo + etalthalf_placebo)
    gi <- addSd_ipssprobit * exp(etaRUV)
    gbii <- gsd_bii * exp(etagsd_bii)

    # Offset drug effect for every post-dose record of a degarelix-arm subject
    drug <- 0
    if (ON_TREATMENT == 1 && t > 0) drug <- cov_on_treatment_ipssprobit

    # Latent value shared by the three scales (Supplement 3.2 IPRED); time in
    # days since the dose
    ipssprobit <- rbase_i + pmax_i * (1 - exp(-log(2) / thalf_placebo * t)) + drug

    # IPSS: cut-offs qnorm((1:35) / 36), so the integer score is
    # floor(36 * pnorm(ipssprobit + g * eps)); ipss is its median on the
    # continuous scale.
    ipss <- probitInv(ipssprobit, 0, 36)

    # QoL: P(QoL <= m) = pnorm((cut_(m+1) - latent) / g), the BI category
    # probability of the Methods with the estimated cut-offs.
    cq1 <- probite0_ipssqol
    cq2 <- cq1 + probitstep1_ipssqol
    cq3 <- cq2 + probitstep2_ipssqol
    cq4 <- cq3 + probitstep3_ipssqol
    cq5 <- cq4 + probitstep4_ipssqol
    cq6 <- cq5 + probitstep5_ipssqol
    pq0 <- phi((cq1 - ipssprobit) / gi)
    pq1 <- phi((cq2 - ipssprobit) / gi) - phi((cq1 - ipssprobit) / gi)
    pq2 <- phi((cq3 - ipssprobit) / gi) - phi((cq2 - ipssprobit) / gi)
    pq3 <- phi((cq4 - ipssprobit) / gi) - phi((cq3 - ipssprobit) / gi)
    pq4 <- phi((cq5 - ipssprobit) / gi) - phi((cq4 - ipssprobit) / gi)
    pq5 <- phi((cq6 - ipssprobit) / gi) - phi((cq5 - ipssprobit) / gi)

    # BII: the same with the BII cut-offs and the BII scaling SD
    cb1 <- probite0_bii
    cb2 <- cb1 + probitstep1_bii
    cb3 <- cb2 + probitstep2_bii
    cb4 <- cb3 + probitstep3_bii
    cb5 <- cb4 + probitstep4_bii
    cb6 <- cb5 + probitstep5_bii
    cb7 <- cb6 + probitstep6_bii
    cb8 <- cb7 + probitstep7_bii
    cb9 <- cb8 + probitstep8_bii
    cb10 <- cb9 + probitstep9_bii
    cb11 <- cb10 + probitstep10_bii
    cb12 <- cb11 + probitstep11_bii
    cb13 <- cb12 + probitstep12_bii
    pb0 <- phi((cb1 - ipssprobit) / gbii)
    pb1 <- phi((cb2 - ipssprobit) / gbii) - phi((cb1 - ipssprobit) / gbii)
    pb2 <- phi((cb3 - ipssprobit) / gbii) - phi((cb2 - ipssprobit) / gbii)
    pb3 <- phi((cb4 - ipssprobit) / gbii) - phi((cb3 - ipssprobit) / gbii)
    pb4 <- phi((cb5 - ipssprobit) / gbii) - phi((cb4 - ipssprobit) / gbii)
    pb5 <- phi((cb6 - ipssprobit) / gbii) - phi((cb5 - ipssprobit) / gbii)
    pb6 <- phi((cb7 - ipssprobit) / gbii) - phi((cb6 - ipssprobit) / gbii)
    pb7 <- phi((cb8 - ipssprobit) / gbii) - phi((cb7 - ipssprobit) / gbii)
    pb8 <- phi((cb9 - ipssprobit) / gbii) - phi((cb8 - ipssprobit) / gbii)
    pb9 <- phi((cb10 - ipssprobit) / gbii) - phi((cb9 - ipssprobit) / gbii)
    pb10 <- phi((cb11 - ipssprobit) / gbii) - phi((cb10 - ipssprobit) / gbii)
    pb11 <- phi((cb12 - ipssprobit) / gbii) - phi((cb11 - ipssprobit) / gbii)
    pb12 <- phi((cb13 - ipssprobit) / gbii) - phi((cb12 - ipssprobit) / gbii)

    ipssprobit ~ add(gi)
    # rxode2 ordinal endpoints: the last category carries 1 - sum of the
    # listed probabilities, so simulated category k is score k - 1.
    ipssqol ~ c(pq0, pq1, pq2, pq3, pq4, pq5)
    bii ~ c(pb0, pb1, pb2, pb3, pb4, pb5, pb6, pb7, pb8, pb9, pb10, pb11, pb12)
  })
}
