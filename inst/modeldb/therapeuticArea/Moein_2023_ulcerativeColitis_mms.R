Moein_2023_ulcerativeColitis_mms <- function() {
  description <- paste0(
    "Longitudinal item-response-theory bounded-integer (IRT-BI) disease model ",
    "predicting modified Mayo Score (mMS) subscores (rectal bleeding, stool ",
    "frequency, endoscopy), physician's global assessment (PGA), placebo ",
    "response, active treatment response (etrolizumab 105 mg SC Q4W), and ",
    "remission status in adult patients with moderately-to-severely active ",
    "ulcerative colitis (Moein 2023, n = 1390 across four phase 3 trials: ",
    "HIBISCUS I, HIBISCUS II, HICKORY, and LAUREL; externally evaluated on ",
    "755 placebo patients from five TransCelerate trials). Each of the four ",
    "Mayo Clinical Score subscores (0-3) is modelled as a bounded-integer ",
    "ordinal endpoint on the probit scale cut at qnorm(1/4), qnorm(2/4), and ",
    "qnorm(3/4). RB, SF, and ENDO form the mMS IRT block sharing a latent ",
    "sum-of-two-mono-exponentials trajectory (placebo response plus additive ",
    "active-treatment response when ON_TREATMENT = 1) and a shared exponential ",
    "dispersion random effect, with baseline serum albumin (centred at 41 g/L) ",
    "modifying baseline SF and ENDO locations multiplicatively. PGA is ",
    "estimated jointly in the same model with completely separate baseline, ",
    "dispersion (no IIV on SD), placebo, and active-treatment parameters so ",
    "total Mayo Clinical Score responders can be evaluated without biasing ",
    "the mMS IRT estimates."
  )
  reference <- paste(
    "Moein A, Langenhorst J, Plan EL, Jin JY, Kagedal M, Kassir N.",
    "A disease model predicting placebo response and remission status of",
    "patients with ulcerative colitis using modified Mayo score.",
    "Clin Transl Sci. 2023;16(11):2310-2322. doi:10.1111/cts.13632.",
    "Corrigendum (Data S2 NONMEM control stream): Clin Transl Sci.",
    "2024;17(5):e13814. doi:10.1111/cts.13814.",
    "Final fixed-effect estimates from Table 2; structural equations, albumin",
    "centring (41 g/L), treatment-arm variance gating, and final $OMEGA",
    "variances from Corrigendum Data S2."
  )
  vignette <- "Moein_2023_ulcerativeColitis_mms"
  units <- list(
    time = "day (time since first dose; the control stream TSFDD column)",
    dosing = "n/a (no dose events; treatment arm enters via binary ON_TREATMENT)",
    concentration = "n/a (Mayo subscores are ordinal 0-3; escore_* are expected subscores on 0-3, escore_mms on 0-9, and escore_mcs on 0-12)"
  )

  covariateData <- list(
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per subject (control stream column ALBUMBL, baseline albumin in g/L). Centred at 41 g/L and applied multiplicatively to baseline SF and ENDO probit locations: TVBASE * (1 + slope * (ALB - 41)).",
      source_name = "ALBUMBL"
    ),
    ON_TREATMENT = list(
      description = "Active treatment arm indicator (1 = etrolizumab 105 mg SC Q4W, 0 = placebo)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo)",
      notes = "Time-fixed per subject (derived from control stream TRTAN: ACT = 0, PLAC = 1 for TRTAN 0 or 2 [placebo]; ACT = 1, PLAC = 0 for TRTAN 1, 3, or 4 [etrolizumab]). Gates the additive active-treatment mono-exponential response and switches response IIV from the placebo random effect (ON_TREATMENT = 0) to the active-treatment random effect (ON_TREATMENT = 1).",
      source_name = "ACT"
    )
  )

  paper_specific_parameters <- c(
    "actmax_irt",
    "actmax_pga",
    "lsd_endo",
    "lsd_pga",
    "lsd_rb",
    "lsd_sf",
    "pmax_irt",
    "pmax_pga",
    "probitbase_endo",
    "probitbase_pga",
    "probitbase_rb",
    "probitbase_sf"
  )

  population <- list(
    species = "human",
    n_subjects = 1390L,
    n_studies = 4L,
    n_observations = "31,090 RB, SF, and ENDO observations from 1,390 patients (238 induction / 27 maintenance placebo; 1,152 induction / 261 maintenance etrolizumab) and 7,893 PGA observations from 1,382 patients (Table 1 and Table S3)",
    disease_state = "moderately-to-severely active ulcerative colitis (HIBISCUS I/II and LAUREL TNF-naive; HICKORY TNF-IR); baseline mean subscores (placebo / etrolizumab, Table S2): RB 1.79 / 1.77, SF 2.23 / 2.22, ENDO 2.47 / 2.48, PGA 2.36 / 2.37",
    dose_range = "placebo or etrolizumab 105 mg SC Q4W; induction 10 weeks (HIBISCUS I/II, LAUREL) or 14 weeks (HICKORY), maintenance 52 weeks (HICKORY, LAUREL)",
    regions = "multinational (HIBISCUS I NCT02163759, HIBISCUS II NCT02171429, HICKORY NCT02100696, LAUREL NCT02165215)",
    notes = paste0(
      "Patients who switched from active treatment to placebo at end of ",
      "induction were excluded from maintenance. Patient demographics for the ",
      "four phase 3 trials were published previously (references 13-15, 22-23); ",
      "baseline serum albumin is centred at 41 g/L in the Data S2 control ",
      "stream. Externally evaluated on 755 placebo patients (220 entering ",
      "maintenance) pooled from five TransCelerate phase 2/3 trials ",
      "(NCT00385736, NCT00408629, NCT00410410, NCT00787202, NCT00853099). ",
      "Fitted in NONMEM 7.4 with conditional Laplace estimation."
    )
  )

  ini({
    # ==================================================================
    # Fixed-effect estimates are from Moein 2023 Table 2 ('Value' column,
    # bounded-integer probit scale). Corrigendum Data S2 (10.1111/cts.13814)
    # prints the unrounded 6-significant-digit final $THETA estimates and
    # the final $OMEGA variances (Table 2 prints IIV as SD = sqrt(variance)).
    # ==================================================================

    # ----- Item baseline locations on the bounded-integer probit scale -----
    probitbase_rb <- 0.130; label("Baseline location of the rectal bleeding subscore on the bounded-integer probit scale (unitless)")  # Table 2 'BASERB' = 0.130 (RSE 9.19%, score scale 1.65); Data S2 THETA(1) = 0.129582
    probitbase_sf <- 0.557; label("Baseline location of the stool frequency subscore at albumin 41 g/L on the bounded-integer probit scale (unitless)")  # Table 2 'BASESF' = 0.557 (RSE 2.96%, score scale 2.13); Data S2 THETA(3) = 0.55741
    probitbase_pga <- 0.598; label("Baseline location of the physician global assessment subscore on the bounded-integer probit scale (unitless)")  # Table 2 'BASEPGA' = 0.598 (RSE 2.01%, score scale 2.18); Data S2 THETA(5) = 0.598133
    probitbase_endo <- 0.798; label("Baseline location of the endoscopy subscore at albumin 41 g/L on the bounded-integer probit scale (unitless)")  # Table 2 'BASEENDO' = 0.798 (RSE 1.90%, score scale 2.36); Data S2 THETA(7) = 0.797872

    # ----- Item dispersions (SD) on the bounded-integer probit scale -----
    lsd_rb <- log(0.308); label("Dispersion (SD) of the rectal bleeding subscore on the bounded-integer probit scale (unitless)")  # Table 2 'SDRB' = 0.308 (RSE 1.49%, score scale 0.360); Data S2 THETA(2) = 0.307929
    lsd_sf <- log(0.315); label("Dispersion (SD) of the stool frequency subscore on the bounded-integer probit scale (unitless)")  # Table 2 'SDSF' = 0.315 (RSE 1.52%, score scale 0.319); Data S2 THETA(4) = 0.314648
    lsd_pga <- log(0.327); label("Dispersion (SD) of the physician global assessment subscore on the bounded-integer probit scale (unitless)")  # Table 2 'SDPGA' = 0.327 (RSE 1.35%, score scale 0.324); Data S2 THETA(6) = 0.327139
    lsd_endo <- log(0.498); label("Dispersion (SD) of the endoscopy subscore on the bounded-integer probit scale (unitless)")  # Table 2 'SDENDO' = 0.498 (RSE 2.73%, score scale 0.427); Data S2 THETA(8) = 0.497506

    # ----- Latent placebo response trajectory (Equation 1) -----
    pmax_irt <- -0.630; label("Maximum placebo response RMaxPL,IRT shared across RB, SF, and ENDO on the probit scale (unitless)")  # Table 2 'R MaxPL,IRT' = -0.630 (RSE 4.39%, score scale -0.731); Data S2 THETA(9) = -0.630452
    pmax_pga <- -0.592; label("Maximum placebo response RMaxPL,PGA for PGA on the probit scale (unitless)")  # Table 2 'R MaxPL,PGA' = -0.592 (RSE 5.88%, score scale -0.669); Data S2 THETA(10) = -0.59242
    lthalf_pbo_irt <- log(2.67); label("Time to half of the maximum placebo response T50PL,IRT for mMS subscores (week)")  # Table 2 'T50PL,IRT' = 2.67 weeks (RSE 3.21%); Data S2 THETA(11) = 2.66892
    lthalf_pbo_pga <- log(1.85); label("Time to half of the maximum placebo response T50PL,PGA for PGA (week)")  # Table 2 'T50PL,PGA' = 1.85 weeks (RSE 7.87%); Data S2 THETA(12) = 1.84781

    # ----- Latent active treatment (etrolizumab) response trajectory (Equation 1) -----
    actmax_irt <- -0.125; label("Maximum active treatment response RMaxACT,IRT added on top of placebo across RB, SF, and ENDO on the probit scale (unitless)")  # Table 2 'R MaxACT,IRT' = -0.125 (RSE 26.4%, score scale -0.137); Data S2 THETA(15) = -0.125357
    actmax_pga <- -0.157; label("Maximum active treatment response RMaxACT,PGA added on top of placebo for PGA on the probit scale (unitless)")  # Table 2 'R MaxACT,PGA' = -0.157 (RSE 28.7%, score scale -0.164); Data S2 THETA(16) = -0.156607
    lthalf_act_irt <- log(4.57); label("Time to half of the maximum active treatment response T50ACT,IRT for mMS subscores (week)")  # Table 2 'T50ACT,IRT' = 4.57 weeks (RSE 3.77%); Data S2 THETA(17) = 4.56615
    lthalf_act_pga <- log(4.88); label("Time to half of the maximum active treatment response T50ACT,PGA for PGA (week)")  # Table 2 'T50ACT,PGA' = 4.88 weeks (RSE 5.30%); Data S2 THETA(18) = 4.88353

    # ----- Covariate effects of baseline serum albumin centred at 41 g/L -----
    e_alb_probitbase_sf <- -0.038; label("Fractional shift in baseline SF probit location per g/L of baseline albumin from 41 g/L (L/g)")  # Table 2 'COVBASE SF:Albumin' = -0.038 (RSE 16.3%); Data S2 THETA(13) = -0.0382613
    e_alb_probitbase_endo <- -0.047; label("Fractional shift in baseline ENDO probit location per g/L of baseline albumin from 41 g/L (L/g)")  # Table 2 'COVBASE ENDO:Albumin' = -0.047 (RSE 10.3%); Data S2 THETA(14) = -0.0469227

    # ----- Interindividual variability (variances from Corrigendum Data S2 $OMEGA) -----
    # Table 2 reports each IIV as standard deviation (sqrt($OMEGA)).
    etaprobitbase_rb ~ 0.141061     # Data S2 $OMEGA(1) = 0.141061; Table 2 'IIVBASE,RB' SD = 0.376 (RSE 2.57%, 0.376^2 = 0.1414)
    etaprobitbase_sf ~ 0.303783     # Data S2 $OMEGA(2) = 0.303783; Table 2 'IIVBASE,SF' SD = 0.551 (RSE 2.32%, 0.551^2 = 0.3036)
    etaprobitbase_pga ~ 0.0363496   # Data S2 $OMEGA(3) = 0.0363496; Table 2 'IIVBASE,PGA' SD = 0.191 (RSE 5.45%, 0.191^2 = 0.0365)
    etaprobitbase_endo ~ 0.0823934  # Data S2 $OMEGA(4) = 0.0823934; Table 2 'IIVBASE,ENDO' SD = 0.287 (RSE 5.45%, 0.287^2 = 0.0824)
    etalsd ~ 0.141515               # Data S2 $OMEGA(5) = 0.141515; Table 2 'IIVSD,IRT' SD = 0.376 (RSE 3.85%, 0.376^2 = 0.1414); exponential on RB, SF, ENDO SD only
    etapmax_irt ~ 0.290809          # Data S2 $OMEGA(6) = 0.290809; Table 2 'IIV R MaxPL,IRT' SD = 0.539 (RSE 6.13%, 0.539^2 = 0.2905); gated by (1 - ON_TREATMENT)
    etapmax_pga ~ 0.157265          # Data S2 $OMEGA(7) = 0.157265; Table 2 'IIV R MaxPL,PGA' SD = 0.397 (RSE 7.81%, 0.397^2 = 0.1576); gated by (1 - ON_TREATMENT)
    etaactmax_irt ~ 0.439022        # Data S2 $OMEGA(8) = 0.439022; Table 2 'IIV R MaxACT,IRT' SD = 0.663 (RSE 2.71%, 0.663^2 = 0.4396); gated by ON_TREATMENT
    etaactmax_pga ~ 0.381121        # Data S2 $OMEGA(9) = 0.381121; Table 2 'IIV R MaxACT,PGA' SD = 0.617 (RSE 4.01%, 0.617^2 = 0.3807); gated by ON_TREATMENT
  })

  model({
    # Latent placebo and active-treatment trajectories (Equation 1).
    # Data S2 evaluates time in weeks via (TSFDD / 7); time here is in days.
    # For placebo patients (ON_TREATMENT = 0, plac = 1), response IIV comes
    # from etapmax_*; for active-treatment patients (ON_TREATMENT = 1,
    # plac = 0), placebo IIV is turned off and total response IIV is carried
    # by etaactmax_*.
    plac <- 1 - ON_TREATMENT
    t_wk <- time / 7

    thalf_pbo_irt <- exp(lthalf_pbo_irt)
    thalf_pbo_pga <- exp(lthalf_pbo_pga)
    thalf_act_irt <- exp(lthalf_act_irt)
    thalf_act_pga <- exp(lthalf_act_pga)

    pmax_irt_i <- pmax_irt + etapmax_irt
    pbo_irt <- (pmax_irt * ON_TREATMENT + pmax_irt_i * plac) * (1 - exp(-log(2) / thalf_pbo_irt * t_wk))
    actmax_irt_i <- actmax_irt + etaactmax_irt
    act_irt <- actmax_irt_i * (1 - exp(-log(2) / thalf_act_irt * t_wk))
    trteff_irt <- pbo_irt + act_irt * ON_TREATMENT

    pmax_pga_i <- pmax_pga + etapmax_pga
    pbo_pga <- (pmax_pga * ON_TREATMENT + pmax_pga_i * plac) * (1 - exp(-log(2) / thalf_pbo_pga * t_wk))
    actmax_pga_i <- actmax_pga + etaactmax_pga
    act_pga <- actmax_pga_i * (1 - exp(-log(2) / thalf_act_pga * t_wk))
    trteff_pga <- pbo_pga + act_pga * ON_TREATMENT

    # Baseline serum albumin covariate modifiers (Data S2 BASE2COV, BASE4COV)
    cov_alb_sf <- 1 + e_alb_probitbase_sf * (ALB - 41)
    cov_alb_endo <- 1 + e_alb_probitbase_endo * (ALB - 41)

    # Bounded-integer cut points: qnorm(1:3 / 4), the control stream CO1-CO3.
    cut1 <- -0.6744897502
    cut2 <- 0
    cut3 <- 0.6744897502

    # Rectal bleeding (RB; TYPE = 1)
    mean_rb <- probitbase_rb + etaprobitbase_rb + trteff_irt
    sd_rb <- exp(lsd_rb + etalsd)
    p0_rb <- phi((cut1 - mean_rb) / sd_rb)
    p1_rb <- phi((cut2 - mean_rb) / sd_rb) - phi((cut1 - mean_rb) / sd_rb)
    p2_rb <- phi((cut3 - mean_rb) / sd_rb) - phi((cut2 - mean_rb) / sd_rb)
    p3_rb <- 1 - phi((cut3 - mean_rb) / sd_rb)
    escore_rb <- p1_rb + 2 * p2_rb + 3 * p3_rb

    # Stool frequency (SF; TYPE = 2)
    mean_sf <- probitbase_sf * cov_alb_sf + etaprobitbase_sf + trteff_irt
    sd_sf <- exp(lsd_sf + etalsd)
    p0_sf <- phi((cut1 - mean_sf) / sd_sf)
    p1_sf <- phi((cut2 - mean_sf) / sd_sf) - phi((cut1 - mean_sf) / sd_sf)
    p2_sf <- phi((cut3 - mean_sf) / sd_sf) - phi((cut2 - mean_sf) / sd_sf)
    p3_sf <- 1 - phi((cut3 - mean_sf) / sd_sf)
    escore_sf <- p1_sf + 2 * p2_sf + 3 * p3_sf

    # Physician's global assessment (PGA; TYPE = 3; no IIV on dispersion SD)
    mean_pga <- probitbase_pga + etaprobitbase_pga + trteff_pga
    sd_pga <- exp(lsd_pga)
    p0_pga <- phi((cut1 - mean_pga) / sd_pga)
    p1_pga <- phi((cut2 - mean_pga) / sd_pga) - phi((cut1 - mean_pga) / sd_pga)
    p2_pga <- phi((cut3 - mean_pga) / sd_pga) - phi((cut2 - mean_pga) / sd_pga)
    p3_pga <- 1 - phi((cut3 - mean_pga) / sd_pga)
    escore_pga <- p1_pga + 2 * p2_pga + 3 * p3_pga

    # Endoscopy (ENDO; TYPE = 4)
    mean_endo <- probitbase_endo * cov_alb_endo + etaprobitbase_endo + trteff_irt
    sd_endo <- exp(lsd_endo + etalsd)
    p0_endo <- phi((cut1 - mean_endo) / sd_endo)
    p1_endo <- phi((cut2 - mean_endo) / sd_endo) - phi((cut1 - mean_endo) / sd_endo)
    p2_endo <- phi((cut3 - mean_endo) / sd_endo) - phi((cut2 - mean_endo) / sd_endo)
    p3_endo <- 1 - phi((cut3 - mean_endo) / sd_endo)
    escore_endo <- p1_endo + 2 * p2_endo + 3 * p3_endo

    # Expected composite scores: modified Mayo Score (0-9) and total MCS (0-12)
    escore_mms <- escore_rb + escore_sf + escore_endo
    escore_mcs <- escore_mms + escore_pga

    # Ordinal endpoints. rxode2 numbers categories 1-4, so category k is
    # subscore k - 1 and carries p0, p1, p2, and 1 - p0 - p1 - p2.
    mms_rb ~ c(p0_rb, p1_rb, p2_rb)
    mms_sf ~ c(p0_sf, p1_sf, p2_sf)
    mcs_pga ~ c(p0_pga, p1_pga, p2_pga)
    mms_endo ~ c(p0_endo, p1_endo, p2_endo)
  })
}
