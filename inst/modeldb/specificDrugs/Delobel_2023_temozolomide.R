Delobel_2023_temozolomide <- function() {
  description <- paste(
    "QSP-style mechanistic tumour-volume model of acquired temozolomide (TMZ)",
    "resistance through drug-tolerant persister cells in WHO grade II",
    "low-grade glioma (Delobel 2023). Five well-mixed tumour populations",
    "(sensitive, damaged, intermediate persister, stabilised persister,",
    "resistant) are driven by a normalised K-PD TMZ effect E that jumps by 1",
    "per oral dose and decays with the 2-h TMZ half-life. Sensitive cells",
    "grow exponentially and, under drug, are damaged (then die by mitotic",
    "catastrophe) or enter an intermediate persister state; intermediate",
    "persisters stabilise only once E has washed out (tanh switch), revert",
    "to sensitive without drug, and become irreversibly resistant (faster",
    "exponential growth) when re-exposed to a later dose. The paper fits the",
    "model to each of 7 patients separately by least squares and reports",
    "no population model: ini() carries patient 3's Table 1 fit (the",
    "patient the paper uses to illustrate alternative schedules in Figure",
    "4), with no between-patient variability. Observation is total tumour",
    "volume in cm^3; time is in days.",
    sep = " "
  )
  reference <- paste(
    "Delobel T, Ayala-Hernandez LE, Bosque JJ, Perez-Beteta J, Chulian S,",
    "Garcia-Ferrer M, Pinero P, Schucht P, Murek M, Perez-Garcia VM.",
    "Overcoming chemotherapy resistance in low-grade gliomas: A",
    "computational approach. PLoS Comput Biol. 2023;19(11):e1011208.",
    "doi:10.1371/journal.pcbi.1011208. Model code and patient data:",
    "https://github.com/ThibDelo/LGG_resistance",
    "(doi:10.5281/zenodo.8387519).",
    sep = " "
  )
  vignette <- "Delobel_2023_temozolomide"
  units <- list(
    time = "day",
    dosing = "normalised TMZ effect (1 = peak effect of one standard oral dose)",
    concentration = "cm^3 (tumour volume)"
  )
  dosing <- "depot_kpd"

  paper_specific_compartments <- c(
    "tumor_sensitive",
    "tumor_damaged",
    "tumor_persister_int",
    "tumor_persister",
    "tumor_resistant"
  )
  paper_specific_parameters <- c(
    "e_switch",
    "lk_persister_resistant",
    "lk_sensitive_persister",
    "lk_persister_int_persister",
    "lk_sensitive_damaged",
    "lk_persister_sensitive"
  )

  compartmentData <- list(
    depot_kpd = list(
      analyte = "temozolomide (normalised effect E)",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    ),
    tumor_sensitive = list(
      analyte = "TMZ-sensitive glioma cells (V_S)",
      units = "cm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_damaged = list(
      analyte = "TMZ-damaged glioma cells awaiting mitotic catastrophe (V_D)",
      units = "cm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_persister_int = list(
      analyte = "intermediate (temporary) persister glioma cells (V_PI)",
      units = "cm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_persister = list(
      analyte = "stabilised drug-tolerant persister glioma cells (V_P)",
      units = "cm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_resistant = list(
      analyte = "fully TMZ-resistant glioma cells (V_R)",
      units = "cm^3",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 7L,
    n_studies = 1L,
    age_range = "37-59 years",
    age_median = "49 years",
    sex_female_pct = 0,
    disease_state = paste(
      "Histologically confirmed WHO grade II low-grade glioma (4",
      "oligodendroglioma, 3 diffuse astrocytoma), biopsied but not resected,",
      "treated with TMZ and showing volumetric regrowth under TMZ after an",
      "initial response (acquired resistance)."
    ),
    dose_range = paste(
      "Standard TMZ cycles (one oral dose per day on days 1-5 of each",
      "28-day cycle; 40-297 doses per patient over 2-3 treatment sessions).",
      "Patient 7 first received a Stupp-protocol concomitant course",
      "(5 doses per week for 6 weeks, encoded as half-strength doses)."
    ),
    regions = "Switzerland (Bern), Spain (Seville: Virgen Macarena and Virgen del Rocio)",
    notes = paste(
      "Seven of 91 screened patients met the inclusion criteria (Methods,",
      "'LGG patients imaging data'). Tumour volumes from FLAIR/T2 MRI by",
      "ellipsoid approximation V = D1*D2*D3/2 (patients 1-6) or",
      "semi-automatic segmentation (patient 7); 8-15 MRIs per patient",
      "(S1 File). Three patients also had radiotherapy, which the model does",
      "not represent. Each patient was fitted separately (Nelder-Mead",
      "least squares on total volume); Table 1 lists the seven individual",
      "parameter sets."
    )
  )

  ini({
    # Initial sensitive-cell volume. The paper sets V_S(0) to each patient's
    # first observed tumour volume (Eqs 1-6 initial conditions); it is data,
    # not an estimate. Patient 3's first MRI volume, S1 File sheet P3.
    lrbase <- fixed(log(17.3)); label("Initial tumour volume, all sensitive cells V_S0 (cm^3)") # S1 File sheet P3, first MRI (2005-03-04) = 17.3 cm^3; Methods, Eqs 1-6 initial conditions

    # Patient-specific rates, patient 3 row of Table 1 (all in 1/day).
    lkgrow_sensitive <- log(12.6e-4); label("Sensitive-cell proliferation rate rho1 (1/day)") # Table 1 patient 3: rho1 = 12.6 x 10^-4
    lkgrow_resistant <- log(4.35e-3); label("Resistant-cell proliferation rate rho2 (1/day)") # Table 1 patient 3: rho2 = 4.35 x 10^-3
    lkdeath_tumor_damaged <- log(2.89e-3); label("Damaged-cell death rate tau (1/day)") # Table 1 patient 3: tau = 2.89 x 10^-3
    lk_sensitive_damaged <- log(5.33e-1); label("TMZ damage rate of sensitive cells psi, per unit effect E (1/day)") # Table 1 patient 3: psi = 5.33 x 10^-1
    lk_sensitive_persister <- log(3.5e-1); label("TMZ-induced sensitive-to-intermediate-persister rate alpha1, per unit E (1/day)") # Table 1 patient 3: alpha1 = 3.5 x 10^-1
    lk_persister_resistant <- log(6e-2); label("TMZ-induced persister-to-resistant rate alpha2, per unit E (1/day)") # Table 1 patient 3: alpha2 = 6 x 10^-2

    # Fixed for every patient.
    lk_persister_sensitive <- fixed(log(0.1)); label("Persister-to-sensitive reversion rate beta (1/day)") # Methods 'Estimation of patient-specific parameters': beta = 0.1 d^-1 set for all patients after preliminary fits (S3 File)
    lkel <- fixed(log(24 * log(2) / 2)); label("TMZ effect elimination rate lambda (1/day)") # Methods 'Modeling of the TMZ effect': lambda = 24*ln(2)/2 = 8.32 day^-1 from t1/2 = 2 h; code: lamb = -(log(1/2)/2)*24
    lk_persister_int_persister <- fixed(log(15)); label("Maximum intermediate-to-stabilised persister rate lambda1, reached as E -> 0 (1/day)") # Eq 7 f(E) = 7.5*(1 - tanh((E - 0.01)/0.01)) = 15 * (1/2)*(1 - tanh(...)); code rLGG_model.py l1 = 15 times (1/2)(1 - tanh)
    e_switch <- fixed(0.01); label("Switch centre and width of the tanh activation function f(E) (unitless)") # Eq 7: (E - 0.01)/0.01

    # The fits minimised unweighted RMSE and report no residual SD; the paper
    # states an 18% volume-measurement uncertainty (ellipsoid vs segmentation)
    # and draws it as the error bar on every ellipsoid-derived observation.
    propSd <- fixed(0.18); label("Proportional volume-measurement error (fraction)") # Methods 'Tumor volume measurement': 18% average difference between methods, used as the uncertainty and error bar
  })
  model({
    rbase <- exp(lrbase)
    kgrow_sensitive <- exp(lkgrow_sensitive)
    kgrow_resistant <- exp(lkgrow_resistant)
    kdeath_tumor_damaged <- exp(lkdeath_tumor_damaged)
    k_sensitive_damaged <- exp(lk_sensitive_damaged)
    k_sensitive_persister <- exp(lk_sensitive_persister)
    k_persister_resistant <- exp(lk_persister_resistant)
    k_persister_sensitive <- exp(lk_persister_sensitive)
    kel <- exp(lkel)
    k_persister_int_persister <- exp(lk_persister_int_persister)

    # Normalised TMZ effect E (Eq 6); each dose adds E0 = 1 (Eq 13).
    tmz_effect <- depot_kpd
    # Activation function f(E) (Eq 7): ~0 while E is high, lambda1 once E has
    # washed out, so new persisters cannot turn resistant on the same dose.
    f_act <- k_persister_int_persister * 0.5 * (1 - tanh((tmz_effect - e_switch) / e_switch))

    d/dt(depot_kpd) <- -kel * depot_kpd
    d/dt(tumor_sensitive) <- kgrow_sensitive * tumor_sensitive - k_sensitive_damaged * tumor_sensitive * tmz_effect -
      k_sensitive_persister * tumor_sensitive * tmz_effect + k_persister_sensitive * tumor_persister
    d/dt(tumor_damaged) <- k_sensitive_damaged * tumor_sensitive * tmz_effect - kdeath_tumor_damaged * tumor_damaged
    d/dt(tumor_persister_int) <- k_sensitive_persister * tumor_sensitive * tmz_effect - f_act * tumor_persister_int
    d/dt(tumor_persister) <- f_act * tumor_persister_int - k_persister_resistant * tumor_persister * tmz_effect -
      k_persister_sensitive * tumor_persister
    d/dt(tumor_resistant) <- kgrow_resistant * tumor_resistant + k_persister_resistant * tumor_persister * tmz_effect

    tumor_sensitive(0) <- rbase

    tumor_vol <- tumor_sensitive + tumor_damaged + tumor_persister_int + tumor_persister + tumor_resistant
    tumor_vol ~ prop(propSd)
  })
}
