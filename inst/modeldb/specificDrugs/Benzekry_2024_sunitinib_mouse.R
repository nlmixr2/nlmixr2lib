Benzekry_2024_sunitinib_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, orthotopic LM2-4LUC+ human breast cancer xenograft",
    "with surgical resection of the primary tumor). Population",
    "kinetics-pharmacodynamics (K-PD) model of neoadjuvant sunitinib on",
    "pre-surgical primary tumor growth and post-surgical metastatic burden",
    "(Benzekry 2024). The primary tumor and every metastasis grow by the",
    "Gompertz-exponential law min(kgrow, alpha - beta * ln(v / v0)) * v;",
    "sunitinib multiplies the primary tumor growth rate by (1 - kinhib * C)",
    "(Norton-Simon) and does not act on metastases. C is a mono-exponential",
    "K-PD concentration (dose / Vd, elimination rate kel). Metastases are",
    "born at rate mu * (primary tumor size in cells) until resection",
    "(T_RESECTION). The metastatic burden, a convolution of the birth rate",
    "with the size of a metastasis of a given age, is computed with",
    "one-day birth cohorts (ODE states met_cohort1..met_cohort50). Full",
    "log-normal covariance on mu, alpha, beta and kinhib.",
    sep = " "
  )
  reference <- paste(
    "Benzekry S, Mastri M, Nicolo C, Ebos JML. Machine-learning and",
    "mechanistic modeling of metastatic breast cancer after neoadjuvant",
    "treatment. PLoS Comput Biol. 2024;20(5):e1012088.",
    "doi:10.1371/journal.pcbi.1012088. Structure from the Methods equations;",
    "parameter values from Table 1; the full random-effect covariance",
    "matrix, the bioluminescence-per-cell conversion and the dosing times",
    "from the authors' published code",
    "(https://gitlab.inria.fr/benzekry/metamats.burden.treatment, files",
    "fit_PT_met_SAEM/fit.mat, constants.m, model_all_Su_log.m).",
    sep = " "
  )
  vignette <- "Benzekry_2024_sunitinib_mouse"

  units <- list(
    time = "day",
    dosing = "mg/kg (sunitinib oral gavage dose, entered as a K-PD bolus into central)",
    concentration = paste(
      "Cc is the K-PD virtual sunitinib concentration, dose (mg/kg) divided by",
      "the Table 1 Vd of 12 (printed as L); tumor is the primary tumor volume",
      "(mm^3); mb_cells is the metastatic burden (cells). The two fitted",
      "outputs are log_tumor = ln(primary tumor volume in mm^3) and log_mb =",
      "ln(metastatic burden in bioluminescence photons/s)."
    )
  )

  paper_specific_compartment_pattern <- "^met_cohort[0-9]+$"

  paper_specific_parameters <- c("bli_per_cell", "vol_inj", "lk_formation_metastases")

  compartmentData <- c(
    list(
      central = list(
        analyte = "sunitinib (K-PD virtual amount)",
        units = "mg/kg",
        specimen = "not applicable",
        verified = TRUE
      ),
      tumor = list(
        analyte = "primary tumor volume",
        units = "mm^3",
        specimen = "tumor",
        verified = TRUE
      )
    ),
    stats::setNames(
      lapply(seq_len(50), function(j) {
        list(
          analyte = sprintf("number of metastases born in [%d, %d) days after implantation", j - 1L, j),
          units = "count",
          specimen = "tumor",
          verified = TRUE
        )
      }),
      paste0("met_cohort", seq_len(50))
    )
  )

  covariateData <- list(
    T_RESECTION = list(
      description = "Time of surgical resection of the primary tumor, days after orthotopic implantation (model time zero)",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Primary tumor growth and metastatic seeding stop at t >= T_RESECTION.",
        "Day 34 or 38 in the experiments (Supplementary Table S1); 27 to 45 in",
        "the Figure 3 neoadjuvant-duration simulations."
      ),
      source_name = "resection_time (authors' code); 'time of surgery' / DPI (Table S1)"
    )
  )

  population <- list(
    species = "mouse (female SCID, orthotopic LM2-4LUC+ human breast cancer xenograft)",
    n_subjects = 104L,
    n_studies = 1L,
    age_range = "6 to 8 weeks at implantation",
    sex_female_pct = 100,
    disease_state = paste(
      "Orthotopic (right inguinal mammary fat pad) implantation of 1e6",
      "LM2-4LUC+ cells (luciferase-expressing lung-metastatic variant of",
      "MDA-MB-231 triple-negative breast cancer), primary tumor surgically",
      "removed on day 34 or 38, spontaneous post-surgical metastasis."
    ),
    dose_range = paste(
      "Vehicle, or sunitinib 60 mg/kg/day for 3, 7 or 14 days, or 120",
      "mg/kg/day for 3 days followed by 60 mg/kg/day for 0, 4, 8 or 11 days,",
      "by oral gavage within the 14 days before surgery (Supplementary",
      "Table S1)."
    ),
    regions = "preclinical (Roswell Park Comprehensive Cancer Center, Buffalo, NY, USA)",
    notes = paste(
      "128 mice in 11 groups; the 104 mice of the seven training groups",
      "(Table S1 groups 1-7, Figure 2 caption) were fitted jointly by SAEM",
      "(Matlab nlmefitsa); groups 8-11 (24 mice, surgery on day 38) were",
      "held out for validation. Primary tumor volume was measured with",
      "calipers (mm^3) and metastatic burden by bioluminescence imaging",
      "(photons/s). Data deposited at doi:10.5281/zenodo.10607753."
    )
  )

  ini({
    lk_formation_metastases <- log(2.12e-11)
    label("Metastatic dissemination coefficient mu (1/(cell*day))") # Table 1 mu = 2.12e-11 cell-1.day-1 (rse 17.3%)
    lkgrow_gompertz <- log(1.94)
    label("Gompertz growth parameter alpha, relative growth rate at one cell (1/day)") # Table 1 alpha = 1.94 day-1 (rse 2%)
    lkdecay_growth <- log(0.0911)
    label("Gompertz growth parameter beta (1/day)") # Table 1 beta = 0.0911 day-1 (rse 2.21%)
    lkinhib <- log(0.446)
    label("Sunitinib efficacy on primary tumor growth k (L/mg)") # Table 1 k = 0.446 L/mg (rse 6.34%)

    lkgrow <- fixed(log(0.837))
    label("In vitro proliferation rate lambda capping the Gompertz rate (1/day)") # Table 1 lambda = 0.837 day-1 (fixed)
    lkel <- fixed(log(3.26))
    label("Sunitinib K-PD elimination rate constant ke (1/day)") # Table 1 ke = 3.26 day-1 (fixed, from Zhou and Gallo 2010)
    lvc <- fixed(log(12))
    label("Sunitinib K-PD volume of distribution Vd (L)") # Table 1 Vd = 12 L (fixed, from Zhou and Gallo 2010)
    vol_inj <- fixed(1)
    label("Primary tumor volume at implantation Vi (mm^3)") # Methods eq 2: Vi = 1 mm3 (1e6 injected cells)
    cell_density <- fixed(1e6)
    label("Tumor cells per mm^3 of tumor volume (cells/mm^3)") # Methods: '1 mm3 = 10^6 cells'
    bli_per_cell <- fixed(10)
    label("Bioluminescence signal per tumor cell (photons/(s*cell))") # authors' code constants.m convPhotCell = 10 (V0 = 10 photons/s for metastases)

    # Full covariance of the log-normal random effects, order (mu, alpha,
    # beta, k). Table 1 prints only CV = SD / median of each log-normal
    # parameter (1480, 18.1, 19.7, 32.1 %); the matrix is psi of the final
    # fit in the authors' code (fit_PT_met_SAEM/fit.mat), whose diagonal
    # reproduces those CVs as sqrt(exp(omega^2) * (exp(omega^2) - 1)).
    etalk_formation_metastases + etalkgrow_gompertz + etalkdecay_growth + etalkinhib ~ c(
      2.6975,
      -0.022443, 0.031480,
      -0.017658, 0.033939, 0.036820,
      -0.011861, -0.0094500, -0.014383, 0.089684
    )

    # One proportional error parameter on the log-transformed data was
    # estimated for both outputs (Methods eq; Table 1 sigma = 3.91%).
    # nlmixr2 needs one parameter per endpoint, so the shared value is
    # carried twice.
    propSd_log_tumor <- 0.0391
    label("Proportional residual error on ln(primary tumor volume) (fraction)") # Table 1 sigma-bar = 3.91 %
    propSd_log_mb <- 0.0391
    label("Proportional residual error on ln(metastatic burden) (fraction)") # Table 1 sigma-bar = 3.91 % (same parameter as for the primary tumor)
  })
  model({
    k_formation_metastases <- exp(lk_formation_metastases + etalk_formation_metastases)
    kgrow_gompertz <- exp(lkgrow_gompertz + etalkgrow_gompertz)
    kdecay_growth <- exp(lkdecay_growth + etalkdecay_growth)
    kinhib <- exp(lkinhib + etalkinhib)
    kgrow <- exp(lkgrow)
    kel <- exp(lkel)
    vc <- exp(lvc)

    # One cell: v0 in mm^3 for the primary tumor, 1 cell for metastases.
    v0_pt <- 1 / cell_density
    v0_met <- 1

    # K-PD sunitinib concentration: C(t) = sum_i D_i exp(-ke (t - tau_i)) / Vd
    d/dt(central) <- -kel * central
    Cc <- central / vc

    # Primary tumor (Methods eqs 1, 2 and 6). Growth and seeding stop at
    # resection.
    resected <- 0
    if (t >= T_RESECTION) {
      resected <- 1
    }
    grate_pt <- min(kgrow, kgrow_gompertz - kdecay_growth * log(tumor / v0_pt))
    tumor(0) <- vol_inj
    d/dt(tumor) <- (1 - resected) * grate_pt * (1 - kinhib * Cc) * tumor

    # Dissemination d(Vp) = mu * Vp with Vp in cells (Methods eq 3).
    birth <- (1 - resected) * k_formation_metastases * cell_density * tumor

    # Size of one metastasis of age a, the closed-form solution of
    # dv/da = min(kgrow, alpha - beta * ln(v / v0)) * v from one cell:
    # ln(v / v0) = kgrow * a up to the switch age a_eg, Gompertz after it.
    x_inf <- kgrow_gompertz / kdecay_growth
    x_eg <- max((kgrow_gompertz - kgrow) / kdecay_growth, 0)
    a_eg <- x_eg / kgrow

    # Metastatic burden M(t) = integral_0^t d(Vp(s)) V(t - s) ds (Methods
    # eq 5). Births are pooled into one-day cohorts (cohort j collects
    # births in [j - 1, j); the last is open-ended); each cohort is
    # assigned the size of a metastasis born at the midpoint of its
    # effective birth window [j - 1, min(t, j, T_RESECTION)].
    # --- Birth cohorts ---
    d/dt(met_cohort1) <- birth * (t < 1)
    d/dt(met_cohort2) <- birth * (t >= 1) * (t < 2)
    d/dt(met_cohort3) <- birth * (t >= 2) * (t < 3)
    d/dt(met_cohort4) <- birth * (t >= 3) * (t < 4)
    d/dt(met_cohort5) <- birth * (t >= 4) * (t < 5)
    d/dt(met_cohort6) <- birth * (t >= 5) * (t < 6)
    d/dt(met_cohort7) <- birth * (t >= 6) * (t < 7)
    d/dt(met_cohort8) <- birth * (t >= 7) * (t < 8)
    d/dt(met_cohort9) <- birth * (t >= 8) * (t < 9)
    d/dt(met_cohort10) <- birth * (t >= 9) * (t < 10)
    d/dt(met_cohort11) <- birth * (t >= 10) * (t < 11)
    d/dt(met_cohort12) <- birth * (t >= 11) * (t < 12)
    d/dt(met_cohort13) <- birth * (t >= 12) * (t < 13)
    d/dt(met_cohort14) <- birth * (t >= 13) * (t < 14)
    d/dt(met_cohort15) <- birth * (t >= 14) * (t < 15)
    d/dt(met_cohort16) <- birth * (t >= 15) * (t < 16)
    d/dt(met_cohort17) <- birth * (t >= 16) * (t < 17)
    d/dt(met_cohort18) <- birth * (t >= 17) * (t < 18)
    d/dt(met_cohort19) <- birth * (t >= 18) * (t < 19)
    d/dt(met_cohort20) <- birth * (t >= 19) * (t < 20)
    d/dt(met_cohort21) <- birth * (t >= 20) * (t < 21)
    d/dt(met_cohort22) <- birth * (t >= 21) * (t < 22)
    d/dt(met_cohort23) <- birth * (t >= 22) * (t < 23)
    d/dt(met_cohort24) <- birth * (t >= 23) * (t < 24)
    d/dt(met_cohort25) <- birth * (t >= 24) * (t < 25)
    d/dt(met_cohort26) <- birth * (t >= 25) * (t < 26)
    d/dt(met_cohort27) <- birth * (t >= 26) * (t < 27)
    d/dt(met_cohort28) <- birth * (t >= 27) * (t < 28)
    d/dt(met_cohort29) <- birth * (t >= 28) * (t < 29)
    d/dt(met_cohort30) <- birth * (t >= 29) * (t < 30)
    d/dt(met_cohort31) <- birth * (t >= 30) * (t < 31)
    d/dt(met_cohort32) <- birth * (t >= 31) * (t < 32)
    d/dt(met_cohort33) <- birth * (t >= 32) * (t < 33)
    d/dt(met_cohort34) <- birth * (t >= 33) * (t < 34)
    d/dt(met_cohort35) <- birth * (t >= 34) * (t < 35)
    d/dt(met_cohort36) <- birth * (t >= 35) * (t < 36)
    d/dt(met_cohort37) <- birth * (t >= 36) * (t < 37)
    d/dt(met_cohort38) <- birth * (t >= 37) * (t < 38)
    d/dt(met_cohort39) <- birth * (t >= 38) * (t < 39)
    d/dt(met_cohort40) <- birth * (t >= 39) * (t < 40)
    d/dt(met_cohort41) <- birth * (t >= 40) * (t < 41)
    d/dt(met_cohort42) <- birth * (t >= 41) * (t < 42)
    d/dt(met_cohort43) <- birth * (t >= 42) * (t < 43)
    d/dt(met_cohort44) <- birth * (t >= 43) * (t < 44)
    d/dt(met_cohort45) <- birth * (t >= 44) * (t < 45)
    d/dt(met_cohort46) <- birth * (t >= 45) * (t < 46)
    d/dt(met_cohort47) <- birth * (t >= 46) * (t < 47)
    d/dt(met_cohort48) <- birth * (t >= 47) * (t < 48)
    d/dt(met_cohort49) <- birth * (t >= 48) * (t < 49)
    d/dt(met_cohort50) <- birth * (t >= 49)

    # --- Ages ---
    age1 <- max(t - (0 + min(t, 1, T_RESECTION)) / 2, 0)
    age2 <- max(t - (1 + min(t, 2, T_RESECTION)) / 2, 0)
    age3 <- max(t - (2 + min(t, 3, T_RESECTION)) / 2, 0)
    age4 <- max(t - (3 + min(t, 4, T_RESECTION)) / 2, 0)
    age5 <- max(t - (4 + min(t, 5, T_RESECTION)) / 2, 0)
    age6 <- max(t - (5 + min(t, 6, T_RESECTION)) / 2, 0)
    age7 <- max(t - (6 + min(t, 7, T_RESECTION)) / 2, 0)
    age8 <- max(t - (7 + min(t, 8, T_RESECTION)) / 2, 0)
    age9 <- max(t - (8 + min(t, 9, T_RESECTION)) / 2, 0)
    age10 <- max(t - (9 + min(t, 10, T_RESECTION)) / 2, 0)
    age11 <- max(t - (10 + min(t, 11, T_RESECTION)) / 2, 0)
    age12 <- max(t - (11 + min(t, 12, T_RESECTION)) / 2, 0)
    age13 <- max(t - (12 + min(t, 13, T_RESECTION)) / 2, 0)
    age14 <- max(t - (13 + min(t, 14, T_RESECTION)) / 2, 0)
    age15 <- max(t - (14 + min(t, 15, T_RESECTION)) / 2, 0)
    age16 <- max(t - (15 + min(t, 16, T_RESECTION)) / 2, 0)
    age17 <- max(t - (16 + min(t, 17, T_RESECTION)) / 2, 0)
    age18 <- max(t - (17 + min(t, 18, T_RESECTION)) / 2, 0)
    age19 <- max(t - (18 + min(t, 19, T_RESECTION)) / 2, 0)
    age20 <- max(t - (19 + min(t, 20, T_RESECTION)) / 2, 0)
    age21 <- max(t - (20 + min(t, 21, T_RESECTION)) / 2, 0)
    age22 <- max(t - (21 + min(t, 22, T_RESECTION)) / 2, 0)
    age23 <- max(t - (22 + min(t, 23, T_RESECTION)) / 2, 0)
    age24 <- max(t - (23 + min(t, 24, T_RESECTION)) / 2, 0)
    age25 <- max(t - (24 + min(t, 25, T_RESECTION)) / 2, 0)
    age26 <- max(t - (25 + min(t, 26, T_RESECTION)) / 2, 0)
    age27 <- max(t - (26 + min(t, 27, T_RESECTION)) / 2, 0)
    age28 <- max(t - (27 + min(t, 28, T_RESECTION)) / 2, 0)
    age29 <- max(t - (28 + min(t, 29, T_RESECTION)) / 2, 0)
    age30 <- max(t - (29 + min(t, 30, T_RESECTION)) / 2, 0)
    age31 <- max(t - (30 + min(t, 31, T_RESECTION)) / 2, 0)
    age32 <- max(t - (31 + min(t, 32, T_RESECTION)) / 2, 0)
    age33 <- max(t - (32 + min(t, 33, T_RESECTION)) / 2, 0)
    age34 <- max(t - (33 + min(t, 34, T_RESECTION)) / 2, 0)
    age35 <- max(t - (34 + min(t, 35, T_RESECTION)) / 2, 0)
    age36 <- max(t - (35 + min(t, 36, T_RESECTION)) / 2, 0)
    age37 <- max(t - (36 + min(t, 37, T_RESECTION)) / 2, 0)
    age38 <- max(t - (37 + min(t, 38, T_RESECTION)) / 2, 0)
    age39 <- max(t - (38 + min(t, 39, T_RESECTION)) / 2, 0)
    age40 <- max(t - (39 + min(t, 40, T_RESECTION)) / 2, 0)
    age41 <- max(t - (40 + min(t, 41, T_RESECTION)) / 2, 0)
    age42 <- max(t - (41 + min(t, 42, T_RESECTION)) / 2, 0)
    age43 <- max(t - (42 + min(t, 43, T_RESECTION)) / 2, 0)
    age44 <- max(t - (43 + min(t, 44, T_RESECTION)) / 2, 0)
    age45 <- max(t - (44 + min(t, 45, T_RESECTION)) / 2, 0)
    age46 <- max(t - (45 + min(t, 46, T_RESECTION)) / 2, 0)
    age47 <- max(t - (46 + min(t, 47, T_RESECTION)) / 2, 0)
    age48 <- max(t - (47 + min(t, 48, T_RESECTION)) / 2, 0)
    age49 <- max(t - (48 + min(t, 49, T_RESECTION)) / 2, 0)
    age50 <- max(t - (49 + min(t, T_RESECTION)) / 2, 0)

    # --- log sizes ---
    xmet1 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age1, a_eg) - a_eg)) +
      kgrow * (min(age1, a_eg) - a_eg)
    xmet2 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age2, a_eg) - a_eg)) +
      kgrow * (min(age2, a_eg) - a_eg)
    xmet3 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age3, a_eg) - a_eg)) +
      kgrow * (min(age3, a_eg) - a_eg)
    xmet4 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age4, a_eg) - a_eg)) +
      kgrow * (min(age4, a_eg) - a_eg)
    xmet5 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age5, a_eg) - a_eg)) +
      kgrow * (min(age5, a_eg) - a_eg)
    xmet6 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age6, a_eg) - a_eg)) +
      kgrow * (min(age6, a_eg) - a_eg)
    xmet7 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age7, a_eg) - a_eg)) +
      kgrow * (min(age7, a_eg) - a_eg)
    xmet8 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age8, a_eg) - a_eg)) +
      kgrow * (min(age8, a_eg) - a_eg)
    xmet9 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age9, a_eg) - a_eg)) +
      kgrow * (min(age9, a_eg) - a_eg)
    xmet10 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age10, a_eg) - a_eg)) +
      kgrow * (min(age10, a_eg) - a_eg)
    xmet11 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age11, a_eg) - a_eg)) +
      kgrow * (min(age11, a_eg) - a_eg)
    xmet12 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age12, a_eg) - a_eg)) +
      kgrow * (min(age12, a_eg) - a_eg)
    xmet13 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age13, a_eg) - a_eg)) +
      kgrow * (min(age13, a_eg) - a_eg)
    xmet14 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age14, a_eg) - a_eg)) +
      kgrow * (min(age14, a_eg) - a_eg)
    xmet15 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age15, a_eg) - a_eg)) +
      kgrow * (min(age15, a_eg) - a_eg)
    xmet16 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age16, a_eg) - a_eg)) +
      kgrow * (min(age16, a_eg) - a_eg)
    xmet17 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age17, a_eg) - a_eg)) +
      kgrow * (min(age17, a_eg) - a_eg)
    xmet18 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age18, a_eg) - a_eg)) +
      kgrow * (min(age18, a_eg) - a_eg)
    xmet19 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age19, a_eg) - a_eg)) +
      kgrow * (min(age19, a_eg) - a_eg)
    xmet20 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age20, a_eg) - a_eg)) +
      kgrow * (min(age20, a_eg) - a_eg)
    xmet21 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age21, a_eg) - a_eg)) +
      kgrow * (min(age21, a_eg) - a_eg)
    xmet22 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age22, a_eg) - a_eg)) +
      kgrow * (min(age22, a_eg) - a_eg)
    xmet23 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age23, a_eg) - a_eg)) +
      kgrow * (min(age23, a_eg) - a_eg)
    xmet24 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age24, a_eg) - a_eg)) +
      kgrow * (min(age24, a_eg) - a_eg)
    xmet25 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age25, a_eg) - a_eg)) +
      kgrow * (min(age25, a_eg) - a_eg)
    xmet26 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age26, a_eg) - a_eg)) +
      kgrow * (min(age26, a_eg) - a_eg)
    xmet27 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age27, a_eg) - a_eg)) +
      kgrow * (min(age27, a_eg) - a_eg)
    xmet28 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age28, a_eg) - a_eg)) +
      kgrow * (min(age28, a_eg) - a_eg)
    xmet29 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age29, a_eg) - a_eg)) +
      kgrow * (min(age29, a_eg) - a_eg)
    xmet30 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age30, a_eg) - a_eg)) +
      kgrow * (min(age30, a_eg) - a_eg)
    xmet31 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age31, a_eg) - a_eg)) +
      kgrow * (min(age31, a_eg) - a_eg)
    xmet32 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age32, a_eg) - a_eg)) +
      kgrow * (min(age32, a_eg) - a_eg)
    xmet33 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age33, a_eg) - a_eg)) +
      kgrow * (min(age33, a_eg) - a_eg)
    xmet34 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age34, a_eg) - a_eg)) +
      kgrow * (min(age34, a_eg) - a_eg)
    xmet35 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age35, a_eg) - a_eg)) +
      kgrow * (min(age35, a_eg) - a_eg)
    xmet36 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age36, a_eg) - a_eg)) +
      kgrow * (min(age36, a_eg) - a_eg)
    xmet37 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age37, a_eg) - a_eg)) +
      kgrow * (min(age37, a_eg) - a_eg)
    xmet38 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age38, a_eg) - a_eg)) +
      kgrow * (min(age38, a_eg) - a_eg)
    xmet39 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age39, a_eg) - a_eg)) +
      kgrow * (min(age39, a_eg) - a_eg)
    xmet40 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age40, a_eg) - a_eg)) +
      kgrow * (min(age40, a_eg) - a_eg)
    xmet41 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age41, a_eg) - a_eg)) +
      kgrow * (min(age41, a_eg) - a_eg)
    xmet42 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age42, a_eg) - a_eg)) +
      kgrow * (min(age42, a_eg) - a_eg)
    xmet43 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age43, a_eg) - a_eg)) +
      kgrow * (min(age43, a_eg) - a_eg)
    xmet44 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age44, a_eg) - a_eg)) +
      kgrow * (min(age44, a_eg) - a_eg)
    xmet45 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age45, a_eg) - a_eg)) +
      kgrow * (min(age45, a_eg) - a_eg)
    xmet46 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age46, a_eg) - a_eg)) +
      kgrow * (min(age46, a_eg) - a_eg)
    xmet47 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age47, a_eg) - a_eg)) +
      kgrow * (min(age47, a_eg) - a_eg)
    xmet48 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age48, a_eg) - a_eg)) +
      kgrow * (min(age48, a_eg) - a_eg)
    xmet49 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age49, a_eg) - a_eg)) +
      kgrow * (min(age49, a_eg) - a_eg)
    xmet50 <- x_inf - (x_inf - x_eg) * exp(-kdecay_growth * (max(age50, a_eg) - a_eg)) +
      kgrow * (min(age50, a_eg) - a_eg)

    mb_cells <- v0_met * (
      met_cohort1 * exp(xmet1) +
      met_cohort2 * exp(xmet2) +
      met_cohort3 * exp(xmet3) +
      met_cohort4 * exp(xmet4) +
      met_cohort5 * exp(xmet5) +
      met_cohort6 * exp(xmet6) +
      met_cohort7 * exp(xmet7) +
      met_cohort8 * exp(xmet8) +
      met_cohort9 * exp(xmet9) +
      met_cohort10 * exp(xmet10) +
      met_cohort11 * exp(xmet11) +
      met_cohort12 * exp(xmet12) +
      met_cohort13 * exp(xmet13) +
      met_cohort14 * exp(xmet14) +
      met_cohort15 * exp(xmet15) +
      met_cohort16 * exp(xmet16) +
      met_cohort17 * exp(xmet17) +
      met_cohort18 * exp(xmet18) +
      met_cohort19 * exp(xmet19) +
      met_cohort20 * exp(xmet20) +
      met_cohort21 * exp(xmet21) +
      met_cohort22 * exp(xmet22) +
      met_cohort23 * exp(xmet23) +
      met_cohort24 * exp(xmet24) +
      met_cohort25 * exp(xmet25) +
      met_cohort26 * exp(xmet26) +
      met_cohort27 * exp(xmet27) +
      met_cohort28 * exp(xmet28) +
      met_cohort29 * exp(xmet29) +
      met_cohort30 * exp(xmet30) +
      met_cohort31 * exp(xmet31) +
      met_cohort32 * exp(xmet32) +
      met_cohort33 * exp(xmet33) +
      met_cohort34 * exp(xmet34) +
      met_cohort35 * exp(xmet35) +
      met_cohort36 * exp(xmet36) +
      met_cohort37 * exp(xmet37) +
      met_cohort38 * exp(xmet38) +
      met_cohort39 * exp(xmet39) +
      met_cohort40 * exp(xmet40) +
      met_cohort41 * exp(xmet41) +
      met_cohort42 * exp(xmet42) +
      met_cohort43 * exp(xmet43) +
      met_cohort44 * exp(xmet44) +
      met_cohort45 * exp(xmet45) +
      met_cohort46 * exp(xmet46) +
      met_cohort47 * exp(xmet47) +
      met_cohort48 * exp(xmet48) +
      met_cohort49 * exp(xmet49) +
      met_cohort50 * exp(xmet50)
    )

    # Fitted outputs: natural logs of the primary tumor volume (mm^3) and
    # of the bioluminescence metastatic burden (photons/s), each with a
    # proportional error on the log scale (Methods: ln y = ln f (1 + sigma
    # eps)). The floor mirrors the authors' log(max(f, realmin)).
    log_tumor <- log(max(tumor, 1e-300))
    log_mb <- log(max(bli_per_cell * mb_cells, 1e-300))
    log_tumor ~ prop(propSd_log_tumor)
    log_mb ~ prop(propSd_log_mb)
  })
}
