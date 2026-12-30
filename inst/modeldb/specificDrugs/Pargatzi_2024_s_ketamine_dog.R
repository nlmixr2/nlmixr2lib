Pargatzi_2024_s_ketamine_dog <- function() {
  description <- "Preclinical (beagle dog). Population parent-metabolite PK model of S-ketamine and S-norketamine after low-dose intravenous racemic ketamine (1 mg/kg bolus over 2 min, or 0.5 mg/kg over 1 min followed by 0.01 mg/kg/min for 1 h) in awake, unmedicated male beagles (Pargatzi 2024). S-ketamine has two-compartment disposition with linear elimination; S-norketamine is formed by a first-order rate constant out of the S-ketamine central compartment into a one-compartment metabolite pool that shares the S-ketamine central volume (Monolix parent-metabolite library) and is eliminated linearly. Volumes and clearances are per kg and are multiplied by body weight here; the S-ketamine elimination clearance also carries an uncentred exponential body-weight effect. Variability is inter-occasion only (no inter-individual variability), on S-ketamine clearance and intercompartmental clearance (correlated) and on the formation rate constant. Dose the S-enantiomer amount, half of a racemic ketamine dose, into `central`; concentrations are mg/L (the fitting units)."
  reference <- paste(
    "Pargatzi G, Bergadano A, Spadavecchia C, Theurillat R, Thormann W, Levionnois OL.",
    "Stereoselective Pharmacokinetics of Ketamine Administered at a Low Dose in Awake Dogs.",
    "Animals (Basel). 2024;14(7):1012. doi:10.3390/ani14071012",
    sep = " "
  )
  vignette <- "Pargatzi_2024_ketamine_dog"
  units <- list(time = "min", dosing = "mg", concentration = "mg/L")
  dosing <- c("central")

  covariateData <- list(
    WT = list(
      description = "Body weight (kg).",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Used twice. (1) Every volume and clearance in Table 1 is per kg (L/kg, L/kg/min) and is multiplied by WT to give litres and L/min. (2) S-ketamine elimination clearance carries an uncentred exponential effect, log(Cl) = log(Cl_pop) + beta * Weight (Supplementary Material S1, section 2.2 'Final model equations', beta_Cl_Weight_kg_ = -0.13; Table 1 '-0.13 BW'). Cl_pop = 0.42 L/kg/min is therefore the value at WT = 0; at the cohort mean of 9.1 kg the typical elimination clearance is 0.129 L/kg/min. The cohort weighed 7.6 to 12.7 kg; do not extrapolate far outside that range.",
      source_name = "Weight (kg)"
    ),
    OCC = list(
      description = "Occasion index for inter-occasion variability: 1 or 2 (one treatment session each).",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Each dog received the two treatments (BOL and INF) at least 4 days apart; each treatment is one occasion. The model carries inter-occasion variability only, written as two indicator-selected sets of occasion etas (occasion 2 fixed to the occasion-1 variances, the Monolix assumption of one IOV distribution shared by all occasions). OCC is required in every event table, also for zeroRe() runs; a value other than 1 or 2 switches the occasion variability off.",
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    central = list(analyte = "S-ketamine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "S-ketamine", units = "mg", specimen = "tissue", verified = TRUE),
    central_snk = list(
      analyte = "S-norketamine",
      units = "mg (S-norketamine mass as fitted; no molecular-weight conversion)",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "dog (beagle)",
    n_subjects = 9L,
    n_studies = 1L,
    weight_range = "7.6-12.7 kg (mean 9.1, SD 1.5)",
    sex_female_pct = 0,
    disease_state = "Healthy, intact male laboratory beagles, awake and unmedicated, fasted 6 h",
    dose_range = "Racemic ketamine IV: 1 mg/kg over 2 min (BOL), or 0.5 mg/kg over 1 min then 0.01 mg/kg/min for 60 min (INF); crossover, at least 4 days apart",
    regions = "Switzerland (Vetsuisse Faculty, University of Bern)",
    notes = "Nine dogs enrolled; samples from 8 dogs were analysed per treatment (blood could not be drawn in one dog per treatment). Plasma S- and R-ketamine and S- and R-norketamine by chiral capillary electrophoresis, LOQ 2.5 ng/mL. Sampling at 1, 2, 4, 8, 16 and 30 min after the end of the bolus (BOL) or 1, 20, 40, 60 and 80 min (INF). Fitted with SAEM in Monolix 2023R1; BLQ handled as LOQ/2."
  )

  ini({
    lvc <- log(1.05); label("S-ketamine central volume V(S-1) per kg (L/kg)") # Table 1 'VS/R-1' S-Ket = 1.05 L/kg; Suppl. S1 Table S1_2.2.4 V1_pop = 1.05 (RSE 11.5%)
    lvp <- log(2.82); label("S-ketamine peripheral volume V(S-2) per kg (L/kg)") # Table 1 'VS/R-2' S-Ket = 2.82 L/kg; Suppl. S1 Table S1_2.2.4 V2_pop = 2.82 (RSE 12.9%)
    lq <- log(0.18); label("S-ketamine intercompartmental clearance Cl(S-12) per kg (L/kg/min)") # Table 1 'ClS/R-12' S-Ket = 0.18; Suppl. S1 Table S1_2.2.4 Q_pop = 0.18 (RSE 27.6%)
    lcl <- log(0.42); label("S-ketamine elimination clearance Cl(Se) per kg at WT = 0 (L/kg/min)") # Table 1 'ClS/R-e' S-Ket = 0.42; Suppl. S1 Table S1_2.2.4 Cl_pop = 0.42 (RSE 53.7%)
    cov_wt_cl <- -0.13; label("Uncentred exponential body-weight effect on log S-ketamine elimination clearance (1/kg)") # Table 1 'ClS/R-e' covariate '-0.13 BW'; Suppl. S1 Table S1_2.2.4 beta_Cl_Weight_kg_ = -0.13 (RSE 45.8%)
    lkmet_snk <- log(0.062); label("S-norketamine formation rate constant Kpm out of the S-ketamine central compartment (1/min)") # Table 1 'ClS/R-1N' S-Ket = 0.062; Suppl. S1 Table S1_2.2.4 Kpm_pop = 0.062 (RSE 12.6%)
    lcl_snk <- log(0.079); label("S-norketamine elimination clearance Cl(SNe) per kg (L/kg/min)") # Table 1 'ClS/R-Ne' S-Ket = 0.079; Suppl. S1 Table S1_2.2.4 Clm_pop = 0.079 (RSE 17.6%)

    # Inter-occasion variability only; Monolix gamma values are log-scale SDs,
    # squared here. Cl-Q correlation corr2_Q_Cl = 0.77, so
    # cov = 0.77 * 0.40 * 0.88 = 0.27104. One eta set per occasion (BOL, INF);
    # occasion 2 repeats the occasion-1 distribution.
    etaiov_lcl_1 + etaiov_lq_1 ~ c(0.16, 0.27104, 0.7744) # Suppl. S1 Table S1_2.2.4 gamma_Cl = 0.40, gamma_Q = 0.88, corr2_Q_Cl = 0.77; Table 1 IOV 0.4 and 0.88
    etaiov_lcl_2 + etaiov_lq_2 ~ c(fixed(0.16), fixed(0.27104), fixed(0.7744)) # same distribution on occasion 2
    etaiov_lkmet_snk_1 ~ 0.1296 # Suppl. S1 Table S1_2.2.4 gamma_Kpm = 0.36 (squared); Table 1 'ClS/R-1N' IOV 0.36
    etaiov_lkmet_snk_2 ~ fixed(0.1296) # same distribution on occasion 2

    # Monolix fitted both analytes with a lognormal observation distribution.
    # S-ketamine: constant error on log(Cc), i.e. lnorm(). S-norketamine:
    # 'proportional' error, whose SD multiplies the log-transformed prediction
    # (propT). With the untransformed prediction (0.02-0.06 mg/L) the log-scale
    # SD would be about 0.003, which cannot give the near-identical OFVs that
    # Table S1_2.2.2 prints for constant and proportional metabolite error; on
    # the log scale it is about 0.2, the size of the constant error a1.
    expSd <- 0.26; label("S-ketamine log-scale residual SD, constant error on log concentration (unitless)") # Suppl. S1 Table S1_2.2.4 a1 = 0.26 (RSE 9.64%)
    propSd_snk <- 0.066; label("S-norketamine residual error, proportional to the log-transformed prediction (unitless)") # Suppl. S1 Table S1_2.2.4 b2 = 0.066 (RSE 9.17%)
  })

  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_cl <- oc1 * etaiov_lcl_1 + oc2 * etaiov_lcl_2
    iov_q <- oc1 * etaiov_lq_1 + oc2 * etaiov_lq_2
    iov_kmet_snk <- oc1 * etaiov_lkmet_snk_1 + oc2 * etaiov_lkmet_snk_2

    # Per-kg Monolix parameters multiplied by body weight (L and L/min).
    vc <- exp(lvc) * WT
    vp <- exp(lvp) * WT
    q <- exp(lq + iov_q) * WT
    cl <- exp(lcl + cov_wt_cl * WT + iov_cl) * WT
    cl_snk <- exp(lcl_snk) * WT
    kmet_snk <- exp(lkmet_snk + iov_kmet_snk)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    # The Monolix parent-metabolite library gives the metabolite the parent's
    # central volume (Vm = V1); the metabolite volume is not identifiable.
    vc_snk <- vc
    kel_snk <- cl_snk / vc_snk

    d/dt(central) <- -(kel + k12 + kmet_snk) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_snk) <- kmet_snk * central - kel_snk * central_snk

    Cc <- central / vc
    Cc_snk <- central_snk / vc_snk

    Cc ~ lnorm(expSd)
    Cc_snk ~ lnorm(NA) + propT(propSd_snk)
  })
}
