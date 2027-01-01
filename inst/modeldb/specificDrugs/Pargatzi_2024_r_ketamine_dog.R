Pargatzi_2024_r_ketamine_dog <- function() {
  description <- "Preclinical (beagle dog). Population parent-metabolite PK model of R-ketamine and R-norketamine after low-dose intravenous racemic ketamine (1 mg/kg bolus over 2 min, or 0.5 mg/kg over 1 min followed by 0.01 mg/kg/min for 1 h) in awake, unmedicated male beagles (Pargatzi 2024). R-ketamine has two-compartment disposition with linear elimination; R-norketamine is formed by a first-order rate constant out of the R-ketamine central compartment into a one-compartment metabolite pool that shares the R-ketamine central volume (Monolix parent-metabolite library) and is eliminated linearly. Volumes and clearances are per kg and are multiplied by body weight here; the R-norketamine formation rate constant also carries an uncentred exponential body-weight effect. Variability is inter-occasion only (no inter-individual variability), on R-ketamine clearance and intercompartmental clearance (correlated) and on the formation rate constant. Dose the R-enantiomer amount, half of a racemic ketamine dose, into `central`; concentrations are mg/L (the fitting units)."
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
      notes = "Used twice. (1) Every volume and clearance in Table 1 is per kg (L/kg, L/kg/min) and is multiplied by WT to give litres and L/min. (2) The R-norketamine formation rate constant carries an uncentred exponential effect, log(Kpm) = log(Kpm_pop) + beta * Weight (Supplementary Material S1, section 4.2 'Final model equations', beta_Kpm_Weight_kg_ = 0.11; Table 1 '+0.11 BW'). Kpm_pop = 0.016 1/min is therefore the value at WT = 0; at the cohort mean of 9.1 kg the typical formation rate constant is 0.0436 1/min. The cohort weighed 7.6 to 12.7 kg; do not extrapolate far outside that range.",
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
    central = list(analyte = "R-ketamine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "R-ketamine", units = "mg", specimen = "tissue", verified = TRUE),
    central_rnk = list(
      analyte = "R-norketamine",
      units = "mg (R-norketamine mass as fitted; no molecular-weight conversion)",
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
    lvc <- log(1.52); label("R-ketamine central volume V(R-1) per kg (L/kg)") # Table 1 'VS/R-1' R-Ket = 1.52 L/kg; Suppl. S1 Table S1_4.2.4 V1_pop = 1.52 (RSE 8.31%)
    lvp <- log(4.14); label("R-ketamine peripheral volume V(R-2) per kg (L/kg)") # Table 1 'VS/R-2' R-Ket = 4.14 L/kg; Suppl. S1 Table S1_4.2.4 V2_pop = 4.14 (RSE 16.8%)
    lq <- log(0.16); label("R-ketamine intercompartmental clearance Cl(R-12) per kg (L/kg/min)") # Table 1 'ClS/R-12' R-Ket = 0.16; Suppl. S1 Table S1_4.2.4 Q_pop = 0.16 (RSE 26.4%)
    lcl <- log(0.11); label("R-ketamine elimination clearance Cl(Re) per kg (L/kg/min)") # Table 1 'ClS/R-e' R-Ket = 0.11; Suppl. S1 Table S1_4.2.4 Cl_pop = 0.11 (RSE 16.8%)
    lkmet_rnk <- log(0.016); label("R-norketamine formation rate constant Kpm out of the R-ketamine central compartment at WT = 0 (1/min)") # Table 1 'ClS/R-1N' R-Ket = 0.016; Suppl. S1 Table S1_4.2.4 Kpm_pop = 0.016 (RSE 50.4%)
    cov_wt_kmet_rnk <- 0.11; label("Uncentred exponential body-weight effect on log R-norketamine formation rate constant (1/kg)") # Table 1 'ClS/R-1N' covariate '+0.11 BW'; Suppl. S1 Table S1_4.2.4 beta_Kpm_Weight_kg_ = 0.11 (RSE 49.6%)
    lcl_rnk <- log(0.091); label("R-norketamine elimination clearance Cl(RNe) per kg (L/kg/min)") # Table 1 'ClS/R-Ne' R-Ket = 0.091; Suppl. S1 Table S1_4.2.4 Clm_pop = 0.091 (RSE 15.4%)

    # Inter-occasion variability only; Monolix gamma values are log-scale SDs,
    # squared here. Cl-Q correlation corr2_Q_Cl = 0.61, so
    # cov = 0.61 * 0.46 * 0.92 = 0.258152. One eta set per occasion (BOL, INF);
    # occasion 2 repeats the occasion-1 distribution.
    etaiov_lcl_1 + etaiov_lq_1 ~ c(0.2116, 0.258152, 0.8464) # Suppl. S1 Table S1_4.2.4 gamma_Cl = 0.46, gamma_Q = 0.92, corr2_Q_Cl = 0.61; Table 1 IOV 0.46 and 0.92
    etaiov_lcl_2 + etaiov_lq_2 ~ c(fixed(0.2116), fixed(0.258152), fixed(0.8464)) # same distribution on occasion 2
    etaiov_lkmet_rnk_1 ~ 0.0625 # Suppl. S1 Table S1_4.2.4 gamma_Kpm = 0.25 (squared); Table 1 'ClS/R-1N' IOV 0.25
    etaiov_lkmet_rnk_2 ~ fixed(0.0625) # same distribution on occasion 2

    # Monolix fitted both analytes with a lognormal observation distribution.
    # R-ketamine: constant error on log(Cc), i.e. lnorm(). R-norketamine:
    # 'proportional' error, whose SD multiplies the log-transformed prediction
    # (propT). With the untransformed prediction (0.02-0.06 mg/L) the log-scale
    # SD would be about 0.003, which cannot give the OFVs that Table S1_4.2.2
    # prints (proportional metabolite error better than constant by 12 points);
    # on the log scale it is about 0.3, the size of the constant error a1.
    expSd <- 0.22; label("R-ketamine log-scale residual SD, constant error on log concentration (unitless)") # Suppl. S1 Table S1_4.2.4 a1 = 0.22 (RSE 10.2%)
    propSd_rnk <- 0.097; label("R-norketamine residual error, proportional to the log-transformed prediction (unitless)") # Suppl. S1 Table S1_4.2.4 b2 = 0.097 (RSE 9.15%)
  })

  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_cl <- oc1 * etaiov_lcl_1 + oc2 * etaiov_lcl_2
    iov_q <- oc1 * etaiov_lq_1 + oc2 * etaiov_lq_2
    iov_kmet_rnk <- oc1 * etaiov_lkmet_rnk_1 + oc2 * etaiov_lkmet_rnk_2

    # Per-kg Monolix parameters multiplied by body weight (L and L/min).
    vc <- exp(lvc) * WT
    vp <- exp(lvp) * WT
    q <- exp(lq + iov_q) * WT
    cl <- exp(lcl + iov_cl) * WT
    cl_rnk <- exp(lcl_rnk) * WT
    kmet_rnk <- exp(lkmet_rnk + cov_wt_kmet_rnk * WT + iov_kmet_rnk)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    # The Monolix parent-metabolite library gives the metabolite the parent's
    # central volume (Vm = V1); the metabolite volume is not identifiable.
    vc_rnk <- vc
    kel_rnk <- cl_rnk / vc_rnk

    d/dt(central) <- -(kel + k12 + kmet_rnk) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_rnk) <- kmet_rnk * central - kel_rnk * central_rnk

    Cc <- central / vc
    Cc_rnk <- central_rnk / vc_rnk

    Cc ~ lnorm(expSd)
    Cc_rnk ~ lnorm(NA) + propT(propSd_rnk)
  })
}
