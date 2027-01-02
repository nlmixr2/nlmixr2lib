Netterberg_2018_breast_cancer_FN_tte_preFN <- function() {
  description <- "Parametric time-to-event (TTE) submodel for febrile neutropenia (FN) in early breast cancer patients (n=49) receiving adjuvant FEC and docetaxel chemotherapy: the 'prior-to-FN' variant whose hazard combines a baseline-available baseline ANC (NEUT) effect and a time-varying IL-6 effect routed through a first-order effect compartment. The hazard form is h(t) = h0 * exp(beta2 * CE_LN_IL6(t) + beta3 * (NEUT - 3.53)) (Netterberg 2018 Eq. 3b). The underlying joint IL-6 / CRP biomarker turnover model (see Netterberg_2018_breast_cancer_FN_biomarkers) is embedded inline so this submodel can be simulated standalone. The hazard is fixed to 0 for t < 84 h (3.5 days) per the paper."
  reference <- paste(
    "Netterberg I, Karlsson MO, Nielsen EI, Quartino AL, Lindman H, Friberg LE.",
    "The risk of febrile neutropenia in breast cancer patients following adjuvant",
    "chemotherapy is predicted by the time course of interleukin-6 and C-reactive",
    "protein by modelling.",
    "Br J Clin Pharmacol. 2018;84(3):490-500.",
    "doi:10.1111/bcp.13477.",
    "Companion biomarker model (same paper):",
    "modellib('Netterberg_2018_breast_cancer_FN_biomarkers').",
    sep = " "
  )
  vignette <- "Netterberg_2018_breast_cancer_FN"
  units <- list(
    time = "h",
    dosing = "n/a (no drug doses; the cycle anchors t = 0 at the start of chemotherapy)",
    concentration = "IL-6 in pg/mL; CRP in mg/L; `sur` is a survival probability"
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  paper_specific_parameters <- c("lsa_il6", "lsa_crp", "lsw_il6", "lsw_crp", "lpt_il6", "lpt_crp_plus")

  compartmentData <- list(
    il6 = list(analyte = "IL-6", units = NA_character_, specimen = "plasma", verified = FALSE),
    crp = list(analyte = "CRP", units = NA_character_, specimen = "plasma", verified = FALSE),
    effect = list(analyte = "None", units = NA_character_, specimen = "not applicable", verified = FALSE),
    cumhaz = list(analyte = "None", units = NA_character_, specimen = "not applicable", verified = FALSE)
  )

  covariateData <- list(
    NEUT = list(
      description = "Cycle-specific absolute neutrophil count (ANC) baseline as estimated by the upstream Friberg / Netterberg myelosuppression model (Netterberg 2018 reference [18]).",
      units = "10^9 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per (subject, cycle). Used as a centred deviation `(NEUT - 3.53)` inside the hazard (Netterberg 2018 Eq. 3b). Reference value 3.53 x 10^9 cells/L is the population typical ANC baseline cited in the Discussion (a value of 2.5 vs the population typical of 3.53 yields a 5.1x higher FN risk; exp(-1.07 * (2.5 - 3.53)) = 3.00 in this submodel using beta3 = -1.07 per Table 2). Source paper presents the value as ANC0,i, where the `i` subscript indicates the per-individual posterior baseline from the upstream myelosuppression model (not the observed baseline ANC_0). Reported cohort range: 2.3-5.5 x 10^9 cells/L (Table 1).",
      source_name = "ANC0,i"
    ),
    MIX_ELEV_IL6 = list(
      description = "Binary cycle-level indicator: 1 = elevated IL-6 production surge active in this cycle; 0 = no elevated IL-6 production. Time-fixed within the cycle.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Mirrors the corresponding covariate in Netterberg_2018_breast_cancer_FN_biomarkers. For simulation, draw as a Bernoulli random variable with probability Pelevation_IL6 = 0.634 (Netterberg 2018 Table 2).",
      source_name = "mixture component (NONMEM MIXTURE/PMIX)"
    ),
    MIX_ELEV_CRP = list(
      description = "Binary cycle-level indicator: 1 = elevated CRP production surge active in this cycle; 0 = no elevated CRP production (the CRP may still rise via Slope * RCFB_IL6 when MIX_ELEV_IL6 = 1).",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Mirrors the corresponding covariate in Netterberg_2018_breast_cancer_FN_biomarkers. For simulation, draw as a Bernoulli random variable with probability Pelevation_CRP = 0.443 (Netterberg 2018 Table 2). Carried here so the embedded biomarker layer matches the standalone biomarker model exactly; CRP itself does not enter Eq. 3b but is integrated alongside IL-6 in this coupled implementation.",
      source_name = "mixture component (NONMEM MIXTURE/PMIX)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 49L,
    n_studies = 1L,
    age_range = "31-73 years; median 54 years (Netterberg 2018 Table 1)",
    weight_range = "54-111 kg; median 70 kg (Netterberg 2018 Table 1)",
    sex_female_pct = 100,
    disease_state = "Early breast cancer; receiving adjuvant chemotherapy.",
    dose_range = "FEC (epirubicin 75 mg/m^2 + 5-FU 600 mg/m^2 + cyclophosphamide 600 mg/m^2) and docetaxel 80 mg/m^2 Q3W (typical regimen).",
    regions = "Sweden (Uppsala University Hospital).",
    notes = "Hazard delayed: h(t) = 0 for t < 84 h (3.5 days). The effect compartment integrates LN_IL-6(t) with rate ke0 = 0.491/h (Table 2); this produces a delay between IL-6 elevation and the increased hazard of ~1.4 days half-life. Per Figure 1 caption, the effect compartment input is the population (TV) IL-6 time course; here we route the individual IL-6 through the effect compartment so the model is self-contained per subject."
  )

  ini({
    # ----- Biomarker turnover parameters (inherited from the biomarker model; Table 2) -----
    lrbase_il6   <- log(2.50);   label("Typical baseline IL-6 IL-60 (pg/mL)")                # Netterberg 2018 Table 2 IL-60 = 2.50
    lrbase_crp   <- log(1.88);   label("Typical baseline CRP CRP0 (mg/L)")                   # Netterberg 2018 Table 2 CRP0 = 1.88
    lkout_il6 <- log(0.0141); label("IL-6 turnover rate constant kout_IL-6 (1/h)")          # Netterberg 2018 Table 2 kout,IL-6 = 0.0141
    lkout_crp <- log(0.0224); label("CRP turnover rate constant kout_CRP (1/h)")            # Netterberg 2018 Table 2 kout,CRP = 0.0224
    lsa_il6   <- log(7.99);   label("IL-6 surge amplitude SA_IL-6 (unitless)")                          # Netterberg 2018 Table 2 SA_IL-6 = 7.99
    lsa_crp   <- log(4.40);   label("CRP surge amplitude SA_CRP (unitless)")                            # Netterberg 2018 Table 2 SA_CRP  = 4.40
    lsw_il6   <- log(32.4);   label("IL-6 surge width SW_IL-6 (h)")                          # Netterberg 2018 Table 2 SW_IL-6 = 32.4
    lsw_crp   <- log(53.8);   label("CRP surge width SW_CRP (h)")                            # Netterberg 2018 Table 2 SW_CRP  = 53.8
    lpt_il6   <- log(137.0);  label("IL-6 surge peak time PT_IL-6 (h)")                      # Netterberg 2018 Table 2 PT_IL-6 = 137
    lpt_crp_plus <- log(50.3); label("PT_CRP+ added to PT_IL-6 to get PT_CRP (h)")           # Netterberg 2018 Table 2 PT_CRP+ = 50.3
    slope_il6_crp <- 1.05;    label("Slope of RCFB_IL-6(t) into CRP production (unitless)")             # Netterberg 2018 Table 2 Slope = 1.05

    # ----- TTE prior-to-FN parameters (Eq. 3b; Table 2 prior-to-FN column) -----
    lhaz_rate    <- log(3.30e-4); label("Log baseline FN hazard h0 (1/h)")                       # Netterberg 2018 Table 2 prior-to-FN h0 = 3.30e-4 (RSE 110%)
    lke0   <- log(0.491);   label("Log effect-compartment rate constant ke0 (1/h)")        # Netterberg 2018 Table 2 prior-to-FN ke0 = 0.491 (RSE 40%); half-life ~1.4 d
    slope_il6_haz  <- 3.13;          label("Hazard log-linear coefficient on CE_LN_IL-6(t) (unitless)")        # Netterberg 2018 Table 2 prior-to-FN beta2 = 3.13 (RSE 15%); paper Table units LN_IL-6(t)^-1
    slope_neut_haz  <- -1.07;         label("Hazard log-linear coefficient on (NEUT - 3.53); L per 10^9 cells (L/10^9 cells)")  # Netterberg 2018 Table 2 prior-to-FN beta3 = -1.07 (RSE 33%)

    # ----- Biomarker IIV / IOV (mirror the biomarker model) -----
    etalrbase_il6     ~ log(1 + 0.68^2)  # IIV(IL-60) = 68.0% CV
    etalrbase_crp     ~ log(1 + 0.805^2)  # IIV(CRP0) = 80.5% CV
    etalkout_il6   ~ 0.9883  # IIV(kout,IL-6) = 130% CV
    etalsa_crp     ~ 0.3198  # IOV(SA_CRP) = 61.4% CV
    etalsw_crp     ~ log(1 + 0.838^2)  # IOV(SW_CRP) = 83.8% CV
    etalpt_il6     ~ log(1 + 0.597^2)  # IOV(PT_IL-6) = 59.7% CV
    etalpt_crp_plus ~ log(1 + 0.813^2)  # IOV(PT_CRP+) = 81.3% CV

    # ----- Biomarker residual errors (kept so the embedded biomarker layer is observable in simulation) -----
    propSd_Cc_il6 <- 0.547; label("Proportional residual error on IL-6 (fraction)")  # Netterberg 2018 Table 2
    expSd_Cc_crp <- 0.530; label("Residual SD on the log scale, CRP (unitless)")   # Netterberg 2018 Table 2

    # TTE has no IIV, no residual error: parametric exact-likelihood fit.
  })

  model({
    # ----- Biomarker layer (same as Netterberg_2018_breast_cancer_FN_biomarkers) -----
    bl_il6     <- exp(lrbase_il6   + etalrbase_il6)
    bl_crp     <- exp(lrbase_crp   + etalrbase_crp)
    kout_il6_i <- exp(lkout_il6 + etalkout_il6)
    kout_crp_i <- exp(lkout_crp)

    sa_il6_i      <- exp(lsa_il6)
    sa_crp_i      <- exp(lsa_crp      + etalsa_crp)
    sw_il6_i      <- exp(lsw_il6)
    sw_crp_i      <- exp(lsw_crp      + etalsw_crp)
    pt_il6_i      <- exp(lpt_il6      + etalpt_il6)
    pt_crp_plus_i <- exp(lpt_crp_plus + etalpt_crp_plus)
    pt_crp_i      <- pt_il6_i + pt_crp_plus_i

    g_il6 <- MIX_ELEV_IL6 * sa_il6_i / (((t - pt_il6_i) / sw_il6_i)^4 + 1)
    g_crp <- MIX_ELEV_CRP * sa_crp_i / (((t - pt_crp_i) / sw_crp_i)^4 + 1)

    rin_il6 <- kout_il6_i * bl_il6
    rin_crp <- kout_crp_i * bl_crp

    d/dt(il6) <- rin_il6 * (1 + g_il6) - kout_il6_i * il6
    il6(0)    <- bl_il6

    rcfb_il6 <- (il6 - bl_il6) / bl_il6
    d/dt(crp) <- rin_crp * (1 + g_crp + slope_il6_crp * rcfb_il6) - kout_crp_i * crp
    crp(0)    <- bl_crp

    # ----- LN_IL-6(t) effect compartment (Eq. 3b) -----
    # LN_IL-6(t) = log(IL-6(t) / IL-60). The effect compartment integrates this
    # with rate ke0; per Netterberg 2018 Figure 1 caption "CEIL-6 is the effect
    # concentration of the log of IL-6(t)/IL-60,population time course". This
    # implementation routes the individual LN_IL-6 through the effect compartment
    # so the model is self-contained per subject; see Assumptions section of the
    # vignette for details.
    ln_il6   <- log(il6 / bl_il6)
    ke0_i    <- exp(lke0)
    d/dt(effect) <- ke0_i * (ln_il6 - effect)
    effect(0)    <- 0

    # ----- Hazard (Eq. 3b) with 3.5-day delay -----
    haz_rate <- exp(lhaz_rate)
    haz_raw <- haz_rate * exp(slope_il6_haz * effect + slope_neut_haz * (NEUT - 3.53))
    hazard  <- ifelse(t < 84, 0, haz_raw)

    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)

    # ----- Biomarker observations (so simulations expose the biomarker trace) -----
    Cc_il6 <- il6
    Cc_crp <- crp
    Cc_il6 ~ prop(propSd_Cc_il6)
    Cc_crp ~ lnorm(expSd_Cc_crp)
  })
}
