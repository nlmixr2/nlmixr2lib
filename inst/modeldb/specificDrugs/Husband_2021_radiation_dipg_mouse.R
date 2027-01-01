Husband_2021_radiation_dipg_mouse <- function() {
  description <- "Preclinical (mouse, orthotopic DIPG patient-derived xenografts). Joint tumour-dynamics and survival model of fractionated whole-brain radiation therapy in CD1-nude mice bearing luciferase-labelled SJDIPGx7 or SJDIPGx37 diffuse intrinsic pontine glioma xenografts (Husband 2021). Tumour bioluminescence (BLI, photons/s) follows logistic growth from the observed baseline BLI. Each radiation fraction (Gy) is a bolus into a fast-decaying radiation compartment whose output drives a linear kill rate through a three-compartment signal-distribution chain (transit time tau), and the cumulative delivered dose inhibits the growth rate by a Hill function (IC50 32.8 Gy, Hill coefficient 5). Covariates: cell line on the growth rate and the Weibull scale, baseline BLI as a power covariate on the kill rate and as a >4e6 p/s indicator on tau, and radiated-vs-untreated on the Weibull scale. Survival is a Weibull hazard multiplied by the current tumour BLI."
  reference <- paste(
    "Husband HR, Campagne O, He C, Zhu X, Bianski BM, Baker SJ, Shelat AA,",
    "Tinkle CL, Stewart CF. (2021). Model-based",
    "evaluation of image-guided fractionated whole-brain radiation therapy",
    "in pediatric diffuse intrinsic pontine glioma xenografts.",
    "CPT Pharmacometrics Syst Pharmacol 10(6):599-610.",
    "doi:10.1002/psp4.12627."
  )
  vignette <- "Husband_2021_radiation_dipg_mouse"
  units <- list(
    time = "day",
    dosing = "Gy",
    concentration = "photons/s (tumour bioluminescence total flux; the model has no drug concentration)"
  )
  dosing <- "rad_depot"

  covariateData <- list(
    TUM_BIOLUMINESCENCE = list(
      description = "Observed baseline tumour bioluminescence (BLI total flux) at enrollment; initial condition of the tumour state, power covariate on the radiation kill rate, and (above 4e6 p/s) the high-baseline indicator on the transduction time.",
      units = "photons/s",
      type = "continuous",
      reference_category = NULL,
      notes = "Mlxtran regressor BASE (Supplementary Material; 'A6_0 = BASE'), the observed BLI 1 to 4 days before the first fraction. Kill-rate covariate (BASE / 843900)^beta_base, 843900 p/s being the median baseline (Table 1 footnote). HIGHBASE = 1 when BASE > 4e6 p/s (Table 1 footnote; Results 'Tumor growth inhibition model'). Mice were enrolled at BLI > 2e5 p/s.",
      source_name = "BASE"
    ),
    CELLLINE_SJDIPGX7 = list(
      description = "Implanted xenograft line: 1 = SJDIPGx7 (H3F3A wild-type/K27M, TP53-mutant), 0 = SJDIPGx37 (H3F3A K27M/K27M, TP53 wild-type).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (SJDIPGx37, the reference line of every covariate equation)",
      notes = "Paper covariate LINE ('LINE equals 1 for DIPGx7 and 0 otherwise', Table 1 footnote). Shifts log(kg) by -0.639 and log(Te) by +0.323.",
      source_name = "LINE"
    ),
    ON_TREATMENT = list(
      description = "Radiated (1) versus untreated control (0) mouse; time-fixed per animal.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (untreated control)",
      notes = "Paper covariate TREATMENT ('TREATMENT equals 1 for radiated mice and 0 for untreated mice', Table 1 footnote). Shifts log(Te) of the survival hazard by +0.663. Set it to 1 for every record of a mouse that receives any radiation, including records before the first fraction.",
      source_name = "TREATMENT"
    )
  )

  compartmentData <- list(
    rad_depot = list(
      analyte = "whole-brain radiation dose input (Gy), decaying at 100/day",
      units = "Gy",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect1 = list(
      analyte = "radiation kill signal, first transit compartment (M1)",
      units = "1/day",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect2 = list(
      analyte = "radiation kill signal, second transit compartment (M2)",
      units = "1/day",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect3 = list(
      analyte = "radiation kill signal, third transit compartment (M3), the kill rate applied to the tumour",
      units = "1/day",
      specimen = "not applicable",
      verified = TRUE
    ),
    rad_dose_cum = list(
      analyte = "cumulative delivered radiation dose",
      units = "Gy",
      specimen = "not applicable",
      verified = TRUE
    ),
    tumor_size = list(
      analyte = "tumour bioluminescence (BLI total flux), a surrogate of tumour burden",
      units = "photons/s",
      specimen = "not applicable",
      verified = TRUE
    ),
    cumhaz = list(
      analyte = "cumulative hazard of death (moribund)",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (CD1-nude, orthotopic SJDIPGx7 or SJDIPGx37 DIPG patient-derived xenograft)",
    n_subjects = 70L,
    n_studies = 4L,
    age_range = "6 weeks or older at implantation",
    disease_state = "Luciferase-labelled diffuse intrinsic pontine glioma patient-derived orthotopic xenografts implanted in the brain cortex (SJDIPGx7 H3F3A WT/K27M, TP53-mutant; SJDIPGx37 H3F3A K27M/K27M, TP53 wild-type)",
    dose_range = "Image-guided whole-brain radiation, 1 or 2 Gy per fraction, 5 days on / 2 days off, to 20 or 54 Gy; untreated controls",
    regions = "St. Jude Children's Research Hospital, Memphis TN (USA)",
    notes = "Husband 2021 Methods and Results 'Bioluminescence and survival data'. Studies L7S1 (6 mice/group: control, 20 Gy at 1 or 2 Gy/fraction, 54 Gy at 2 Gy/fraction), L7S2 (7/group: control, 20 Gy at 2 Gy/fraction), L7S3 (8/group) and L37S1 (8/group). Model building: 64 mice (all controls and 2 Gy/fraction groups); external validation: the 6 mice of L7S1 given 20 Gy at 1 Gy/fraction. Treatment started 15 to 27 days after implantation; mean enrollment BLI 3.38e5 to 9.26e6 p/s by study. BLI below 2e5 p/s was censored (M3). Sex not reported."
  )

  ini({
    # Tumour growth (logistic), fitted to the untreated mice (Table 1).
    lkgrow <- log(0.388)
    label("Tumour growth rate constant kg, SJDIPGx37 reference (1/day)") # Table 1: kg = 0.388 per day (RSE 11.9%)
    cov_sjdipgx7_kgrow <- -0.639
    label("Log-scale shift in kg for the SJDIPGx7 line (unitless)") # Table 1: beta line7 on kg = -0.639 (RSE 21.6%)
    ltsmax <- log(1.44e9)
    label("Maximum tumour BLI TVMAX (photons/s)") # Table 1: TVMAX = 1.44 x 10^9 p/s (RSE 28%)

    # Radiation effect: signal distribution model (Table 1).
    lkkill <- log(34.9)
    label("Radiation killing rate constant k1 at the median baseline BLI, per Gy in rad_depot (1/(Gy*day))") # Table 1: k1 = 34.9 per day (RSE 5.3%)
    cov_tum_bioluminescence_kkill <- -0.259
    label("Power exponent of baseline BLI / 843900 p/s on k1 (unitless)") # Table 1: beta base = -0.259 (RSE 14.6%)
    lmtt_effect <- log(3.29)
    label("Radiation effect transduction time tau (day)") # Table 1: tau = 3.29 (RSE 7.3%)
    cov_tum_bioluminescence_high_mtt_effect <- -0.46
    label("Log-scale shift in tau for baseline BLI > 4e6 p/s (unitless)") # Table 1: beta high base on tau = -0.46 (RSE 29%)
    lic50 <- log(32.8)
    label("Cumulative radiation dose giving 50% inhibition of kg, IC50 (Gy)") # Table 1: IC50 = 32.8 Gy (RSE 3.5%); Results text 'estimated at 32.8 Gy'
    hill <- fixed(5)
    label("Hill coefficient of the cumulative-dose inhibition of kg (unitless)") # Supplementary Material Mlxtran code: 'gamma = 5 ; Hill coefficient' (not in Table 1)

    # Survival: Weibull hazard scaled by tumour BLI (Table 1).
    lhaz_rate <- log(1320)
    label("Weibull scale Te of the survival hazard, SJDIPGx37 untreated reference (day)") # Table 1: Te = 1320 (RSE 6.3%)
    lhaz_shape <- log(5.3)
    label("Weibull shape p of the survival hazard (unitless)") # Table 1: p = 5.3 (RSE 0.36%)
    cov_sjdipgx7_haz_rate <- 0.323
    label("Log-scale shift in Te for the SJDIPGx7 line (unitless)") # Table 1: beta line7 on Te = 0.323 (RSE 19.5%)
    cov_on_treatment_haz_rate <- 0.663
    label("Log-scale shift in Te for radiated mice (unitless)") # Table 1: beta treat on Te = 0.663 (RSE 8.3%)

    # IIV: Table 1 reports the SD of the log-normal random effect; variance = SD^2.
    etalkgrow ~ 0.099225 # Table 1: IIV kg SD 0.315 (RSE 14.2%) -> 0.315^2
    etaltsmax ~ 1.1236 # Table 1: IIV TVMAX SD 1.06 (RSE 19.7%) -> 1.06^2
    etalkkill ~ 0.057121 # Table 1: IIV k1 SD 0.239 (RSE 16.7%) -> 0.239^2
    etalmtt_effect ~ 0.082944 # Table 1: IIV tau SD 0.288 (RSE 16.2%) -> 0.288^2
    etalhaz_rate ~ 0.013225 # Table 1: IIV Te SD 0.115 (RSE 29%) -> 0.115^2

    # Residual error on BLI (proportional).
    propSd <- 0.39
    label("Proportional residual error on tumour BLI (fraction)") # Table 1: epsilon prop = 0.39 in both the growth (RSE 6.2%) and inhibition (RSE 5.0%) fits
  })

  model({
    # Individual parameters (Table 1 footnote covariate equations).
    high_bli <- 0
    if (TUM_BIOLUMINESCENCE > 4e6) high_bli <- 1
    kgrow <- exp(lkgrow + cov_sjdipgx7_kgrow * CELLLINE_SJDIPGX7 + etalkgrow)
    tsmax <- exp(ltsmax + etaltsmax)
    kkill <- exp(lkkill + etalkkill) * (TUM_BIOLUMINESCENCE / 843900)^cov_tum_bioluminescence_kkill
    mtt_effect <- exp(lmtt_effect + cov_tum_bioluminescence_high_mtt_effect * high_bli + etalmtt_effect)
    ic50 <- exp(lic50)
    haz_rate <- exp(lhaz_rate + cov_sjdipgx7_haz_rate * CELLLINE_SJDIPGX7 +
      cov_on_treatment_haz_rate * ON_TREATMENT + etalhaz_rate)
    haz_shape <- exp(lhaz_shape)

    # Radiation input: each fraction (Gy) is a bolus into rad_depot, which
    # empties at a fixed 100/day (Mlxtran 'ddt_A1 = -100*A1'); the emptied
    # amount accumulates as the delivered dose.
    krad <- 100
    d/dt(rad_depot) <- -krad * rad_depot
    d/dt(rad_dose_cum) <- krad * rad_depot

    # Signal distribution: three transit compartments with rate 1/tau
    # (Figure S1; Mlxtran A2-A4). effect3 is the kill rate on the tumour.
    d/dt(effect1) <- (kkill * rad_depot - effect1) / mtt_effect
    d/dt(effect2) <- (effect1 - effect2) / mtt_effect
    d/dt(effect3) <- (effect2 - effect3) / mtt_effect

    # Logistic growth inhibited by the cumulative dose (Hill function),
    # minus first-order radiation kill (Mlxtran A6).
    inh <- rad_dose_cum^hill / (ic50^hill + rad_dose_cum^hill)
    tumor_size(0) <- TUM_BIOLUMINESCENCE
    d/dt(tumor_size) <- kgrow * tumor_size * (1 - tumor_size / tsmax) * (1 - inh) -
      effect3 * tumor_size

    # Survival: Weibull hazard multiplied by the current BLI; the Mlxtran
    # code sets the hazard to 0 before t = 0.1 day.
    haz <- tumor_size * (haz_shape / haz_rate) * (t / haz_rate)^(haz_shape - 1)
    if (t < 0.1) haz <- 0
    d/dt(cumhaz) <- haz
    surv <- exp(-cumhaz)

    tumor_size ~ prop(propSd)
  })
}
