Sturrock_2018_bevacizumab_folfox_ts2 <- function() {
  description <- "QSP. Preclinical (mouse, BALB/c nu/nu with subcutaneous HCT116 colorectal-cancer xenografts). Vascular tumour growth model for bevacizumab plus FOLFOX scheduling (Sturrock 2018), best-fit parameter set of the Treatment Schedule 2 experiment (Figure 5): Gompertzian tumour volume (state tumor_size) growing towards a dynamic vasculature-determined carrying capacity (state carrying_capacity) with a prevascular-volume offset (Argyri 2016), bevacizumab suppressing angiogenic stimulation of the carrying capacity, and FOLFOX killing tumour volume through a switch-like (Hill) dependence on the carrying capacity (the 'threshold' chemotherapy function selected by Bayesian model choice); each drug has two-compartment linear PK with a 30-minute infusion. Deterministic: no inter-animal variability or residual error was estimated (ABC fit to mean tumour volumes)."
  reference <- paste(
    "Sturrock M, Miller IS, Kang G, Hannis Arba'ie N, O'Farrell AC, Barat A, Marston G,",
    "Coletta PL, Byrne AT, Prehn JH. Anti-angiogenic drug scheduling optimisation with",
    "application to colorectal cancer. Sci Rep. 2018;8(1):11182. doi:10.1038/s41598-018-29318-5.",
    "Author Correction: Sci Rep. 2018;8(1):14705. doi:10.1038/s41598-018-31456-9 (authorship note only; no model value changed).",
    "Prevascular volume and the form of the angiogenic-stimulation term are inherited from",
    "Argyri KD, Dionysiou DD, Misichroni FD, Stamatakos GS. Numerical simulation of vascular",
    "tumour growth under antiangiogenic treatment: addressing the paradigm of single-agent",
    "bevacizumab therapy with the use of experimental data. Biol Direct. 2016;11:12.",
    "doi:10.1186/s13062-016-0114-9."
  )
  vignette <- "Sturrock_2018_bevacizumab_folfox"
  paper_specific_parameters <- c(
    "clearance_vasc_stimulator",
    "offset_vasc_abnormal",
    "cap50_folfox",
    "kinh_cap",
    "kloss_cap",
    "kstim_cap",
    "pow_vasc",
    "tumor_prevasc",
    "ratio_popmax_tumor_baseline"
  )
  units <- list(
    time = "day",
    dosing = "mg (dose per animal = dose in mg/kg x 0.025 kg mouse weight; Sturrock 2018 Table 1 gives 10 mg/kg bevacizumab and 56 mg/kg FOLFOX, so 0.25 mg and 1.4 mg; each dose is a 30-minute infusion, dur = 1/48 day, into central_bevacizumab or central_folfox)",
    concentration = "mg/mL for Cc_bevacizumab and Cc_folfox; tumour volume and carrying capacity in mm^3"
  )
  dosing <- c("central_bevacizumab", "central_folfox")

  compartmentData <- list(
    tumor_size = list(
      analyte = "tumour volume (caliper)",
      units = "mm^3",
      specimen = "not applicable",
      verified = TRUE
    ),
    carrying_capacity = list(
      analyte = "vasculature-determined tumour carrying capacity",
      units = "mm^3",
      specimen = "not applicable",
      verified = TRUE
    ),
    central_bevacizumab = list(analyte = "bevacizumab", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_bevacizumab = list(analyte = "bevacizumab", units = "mg", specimen = "tissue", verified = TRUE),
    central_folfox = list(
      analyte = "FOLFOX (folinic acid + 5-fluorouracil + oxaliplatin, modelled as one agent)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_folfox = list(
      analyte = "FOLFOX (folinic acid + 5-fluorouracil + oxaliplatin, modelled as one agent)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    TUM_VOL = list(
      description = "Tumour volume at the start of the simulation; initial condition of tumor_size (and, times k0_ratio, of carrying_capacity).",
      units = "mm^3",
      type = "continuous",
      reference_category = NULL,
      notes = "Sturrock 2018 Figure 4 and Figure 5 captions: 'Initial conditions for tumour volume were chosen to be the first non-zero value from experimental data and initial conditions for the carrying capacity was taken to be this value multiplied by 5.' The initial condition applies at simulation time 0, so set time 0 to the day of that first measurement. Must exceed the prevascular volume tumor_prevasc (0.52 mm^3).",
      source_name = "V(0)"
    )
  )

  population <- list(
    species = "mouse (BALB/c nu/nu, subcutaneous HCT116-luc colorectal-cancer xenograft)",
    n_subjects = 48L,
    n_studies = 1L,
    age_range = "not reported",
    weight_range = "0.025 kg average (Sturrock 2018 Table 1, w)",
    sex_female_pct = NA_real_,
    race_ethnicity = NA,
    disease_state = "HCT116 colorectal-cancer xenograft in the right flank (2 x 10^6 cells); treatment started when tumours reached about 200 mm^3",
    dose_range = "bevacizumab 10 mg/kg once weekly and FOLFOX (folinic acid 13.4 mg/kg + 5-FU 40 mg/kg + oxaliplatin 2.4 mg/kg) once weekly, IP, alone or combined, for 4 weeks; vehicle 5% glucose + PBS",
    regions = "Ireland (Royal College of Surgeons in Ireland / University College Dublin)",
    notes = "Treatment Schedule 2 (TS2) experiment: FOLFOX given 24 h before bevacizumab in the combination arm; treatment could not begin until day 37 and only 3 weekly rounds were given. Methods: mice divided into cohorts of 12 (vehicle, bevacizumab, FOLFOX, combination); n = 12 mice remained at day 56 (Figure 5C). The model was fitted by ABC-SMC (10,000 particles) to the MEAN tumour-volume time courses of the vehicle, bevacizumab and FOLFOX monotherapy arms jointly; the combination arms are model predictions. The parameter values are the least-squares best-fit particle printed in the Figure 5 caption (total NRMSE 0.24)."
  )

  ini({
    # Tumour growth and angiogenesis -- Sturrock 2018 Figure 5 caption (best fit, TS2 experiment)
    kgrow <- 0.085; label("Gompertzian tumour growth constant lambda1 (1/day)") # Sturrock 2018 Fig 5 caption lambda1 = 0.085 day-1
    kloss_cap <- 2.51e-3; label("Carrying-capacity loss rate lambda2 (endothelial-cell half-life term) (1/day)") # Sturrock 2018 Fig 5 caption lambda2 = 2.51e-3 day-1
    kstim_cap <- 0.60; label("Vasculature recruitment rate by tumour c (mg/(kg*day))") # Sturrock 2018 Fig 5 caption c = 0.60 mg/(day*mm^3p*kg); p = 0 so the mm^3p factor is 1
    clearance_vasc_stimulator <- 5.59e-3; label("Stimulator clearance rate alpha (mg/kg)") # Sturrock 2018 Fig 5 caption alpha = 5.59e-3 mg/(mm^3p*kg); p = 0 so the mm^3p factor is 1
    kinh_cap <- 0.80; label("Endogenous inhibition of tumour vasculature d (1/(day*mm^2))") # Sturrock 2018 Fig 5 caption d = 0.80 day-1 mm-2
    offset_vasc_abnormal <- fixed(1); label("Extent of the abnormal phenotype of tumour vasculature beta (unitless)") # Sturrock 2018 Table 1 beta = 1 mm^3p (fixed, ref 19); p = 0 makes it dimensionless
    pow_vasc <- fixed(0); label("Exponent of the abnormal phenotype of tumour vasculature p (unitless)") # Sturrock 2018 Table 1 p = 0 (fixed, ref 19)
    tumor_prevasc <- fixed(0.52); label("Prevascular (avascular) tumour volume V* (mm^3)") # not printed in Sturrock 2018; inherited from Argyri 2016 Methods ('tumour diameter equal to 1 mm ... corresponds to a tumour volume equal to 0.52 mm^3')
    ratio_popmax_tumor_baseline <- fixed(5); label("Initial carrying capacity as a multiple of the initial tumour volume (unitless)") # Sturrock 2018 Fig 5 caption: K(0) = first non-zero tumour volume multiplied by 5

    # FOLFOX tumour kill, threshold function (Sturrock 2018 Eq. 5 and Eq. 8)
    kkill_folfox <- 1.65; label("Tumour cell degradation rate due to FOLFOX KF (mL/(mg*day))") # Sturrock 2018 Fig 5 caption KF = 1.65 (printed unit day-1 mm-2; see vignette)
    cap50_folfox <- 720.8; label("Half-maximal carrying capacity (K - V*) for FOLFOX-mediated degradation alpha2 (mm^3)") # Sturrock 2018 Fig 5 caption alpha2 = 720.8 (printed unit mg/nl; Table 1 mg/ml); compared with K - V* in mm^3
    hill <- 12.24; label("Hill coefficient of the carrying capacity for FOLFOX-mediated degradation p1 (unitless)") # Sturrock 2018 Fig 5 caption p1 = 12.24 (Eq. 8 prints the exponent as p2)

    # Bevacizumab two-compartment PK
    lvc <- fixed(log(7.975)); label("Central volume shared by bevacizumab and FOLFOX Vc (mL)") # Sturrock 2018 Table 1 Vc = 7.975 ml (fixed, refs 18, 35)
    lk12_bevacizumab <- log(0.45); label("Bevacizumab central-to-peripheral rate constant Bk12 (1/day)") # Sturrock 2018 Fig 5 caption Bk12 = 0.45 day-1
    lk21_bevacizumab <- log(0.008); label("Bevacizumab peripheral-to-central rate constant Bk21 (1/day)") # Sturrock 2018 Fig 5 caption Bk21 = 0.008 day-1
    lkel_bevacizumab <- log(0.78); label("Bevacizumab elimination rate constant Bke (1/day)") # Sturrock 2018 Fig 5 caption Bke = 0.78 day-1

    # FOLFOX two-compartment PK
    lk12_folfox <- log(0.05); label("FOLFOX central-to-peripheral rate constant Fk12 (1/day)") # Sturrock 2018 Fig 5 caption Fk12 = 0.05 day-1
    lk21_folfox <- log(0.22); label("FOLFOX peripheral-to-central rate constant Fk21 (1/day)") # Sturrock 2018 Fig 5 caption Fk21 = 0.22 day-1
    lkel_folfox <- log(0.50); label("FOLFOX elimination rate constant Fke (1/day)") # Sturrock 2018 Fig 5 caption Fke = 0.50 day-1
  })

  model({
    vc <- exp(lvc)
    k12_bevacizumab <- exp(lk12_bevacizumab)
    k21_bevacizumab <- exp(lk21_bevacizumab)
    kel_bevacizumab <- exp(lkel_bevacizumab)
    k12_folfox <- exp(lk12_folfox)
    k21_folfox <- exp(lk21_folfox)
    kel_folfox <- exp(lkel_folfox)

    # Plasma concentrations I1 (bevacizumab) and I2 (FOLFOX), mg/mL. The paper
    # writes the closed-form two-compartment infusion solution; these ODEs are
    # the same linear system.
    Cc_bevacizumab <- central_bevacizumab / vc
    Cc_folfox <- central_folfox / vc

    # Volumes above the prevascular volume V* (Argyri 2016 Eqs. 3-4)
    tumor_vasc <- tumor_size - tumor_prevasc
    cap_vasc <- carrying_capacity - tumor_prevasc

    # Angiogenic stimulation with bevacizumab suppression. The numerator is
    # (beta + (V - V*)^p), as in Argyri 2016 Eqs. 5-6; Sturrock 2018 Eqs. 2, 4
    # and 6 print beta * (V - V*)^p, which does not reproduce the paper's own
    # Figure 4B / 5B vehicle and bevacizumab curves (see vignette).
    stim_cap <- kstim_cap * (offset_vasc_abnormal + tumor_vasc^pow_vasc) * tumor_vasc /
      (clearance_vasc_stimulator * (offset_vasc_abnormal + tumor_vasc^pow_vasc) + Cc_bevacizumab)

    # Threshold FOLFOX function f = (V - V*) (K - V*)^p1 / (alpha2^p1 + (K - V*)^p1)
    # (Sturrock 2018 Eq. 8), written in the overflow-safe ratio form.
    f_folfox <- tumor_vasc / (1 + (cap50_folfox / cap_vasc)^hill)

    d/dt(tumor_size) <- -kgrow * tumor_vasc * log(tumor_vasc / cap_vasc) -
      kkill_folfox * Cc_folfox * f_folfox
    d/dt(carrying_capacity) <- -kloss_cap * cap_vasc + stim_cap -
      kinh_cap * cap_vasc * tumor_vasc^(2 / 3)

    d/dt(central_bevacizumab) <- -(k12_bevacizumab + kel_bevacizumab) * central_bevacizumab +
      k21_bevacizumab * peripheral1_bevacizumab
    d/dt(peripheral1_bevacizumab) <- k12_bevacizumab * central_bevacizumab - k21_bevacizumab * peripheral1_bevacizumab
    d/dt(central_folfox) <- -(k12_folfox + kel_folfox) * central_folfox + k21_folfox * peripheral1_folfox
    d/dt(peripheral1_folfox) <- k12_folfox * central_folfox - k21_folfox * peripheral1_folfox

    tumor_size(0) <- TUM_VOL
    carrying_capacity(0) <- ratio_popmax_tumor_baseline * TUM_VOL
  })
}
