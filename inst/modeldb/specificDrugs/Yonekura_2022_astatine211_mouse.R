Yonekura_2022_astatine211_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, K1-NIS human papillary thyroid carcinoma xenograft).",
    "Targeted alpha radionuclide therapy with [211At]NaAt: a four-box",
    "biodistribution model (blood, tumour, body organs, excretion) with physical",
    "decay drives the tumour absorbed-dose rate, which kills proliferating",
    "tumour cells (logistic growth slowed by the accumulated dose); killed cells",
    "lose their volume with a time delay. Deterministic, no between-animal",
    "variability."
  )
  reference <- paste(
    "Yonekura Y, Toki H, Watabe T, Kaneda-Nakashima K, Shirakami Y, Ooe K,",
    "Toyoshima A, Nakajima H, Tomiyama Y, Shimosegawa E, Fukuda T, Sato N,",
    "Hatazawa J. Mathematical Model for Evaluation of Tumor Response in Targeted",
    "Radionuclide Therapy with 211At Using Implanted Mouse Tumor.",
    "Int J Mol Sci. 2022;23(24):15966. doi:10.3390/ijms232415966.",
    "PMID 36555608; PMCID PMC9788218."
  )
  vignette <- "Yonekura_2022_astatine211_mouse"
  # The 211At activity states are in MBq (activity, not decay-corrected); the
  # tumour-cell states are cell counts; the tumour-volume output is in mm^3.
  units <- list(time = "day", dosing = "MBq", concentration = "mm^3")
  dosing <- "a_blood"

  paper_specific_parameters <- c(
    "lk_blood_tumor",
    "k_blood_tumor",
    "lk_blood_body",
    "k_blood_body",
    "lk_blood_excreted",
    "k_blood_excreted",
    "k_tumor_blood",
    "k_body_blood",
    "drate_mbq",
    "lrad_kill",
    "rad_kill",
    "lkclear_damaged",
    "kclear_damaged",
    "t_damage",
    "lncells0",
    "ncells0",
    "lncells_max",
    "ncells_max",
    "lrbase_tumor",
    "rbase_tumor",
    "vcell",
    "drate",
    "kgrow_mod",
    "vol_cycling",
    "vol_damaged"
  )
  paper_specific_compartments <- c(
    "a_tumor",
    "a_body",
    "a_excreted",
    "damaged_cells"
  )

  compartmentData <- list(
    a_blood = list(analyte = "astatine-211", units = "MBq", specimen = "whole blood", verified = TRUE),
    a_tumor = list(analyte = "astatine-211", units = "MBq", specimen = "tumor", verified = TRUE),
    a_body = list(analyte = "astatine-211", units = "MBq", specimen = "tissue", verified = TRUE),
    a_excreted = list(analyte = "astatine-211", units = "MBq", specimen = "not applicable", verified = TRUE),
    rad_dose_cum = list(analyte = "absorbed radiation dose", units = "Gy", specimen = "tumor", verified = TRUE),
    cycling_cells = list(analyte = "proliferating tumour cells", units = "cells", specimen = "tumor", verified = TRUE),
    damaged_cells = list(
      analyte = "radiation-damaged tumour cells",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (SCID; subcutaneous K1-NIS human papillary thyroid carcinoma xenograft)",
    n_subjects = NA_integer_,
    n_studies = 1,
    disease_state = paste(
      "Subcutaneous K1 human papillary thyroid carcinoma cells transfected with",
      "the sodium/iodide symporter (NIS), 1-2 x 10^7 cells implanted"
    ),
    dose_range = "[211At]NaAt 0 (control), 0.1, 0.4 and 1 MBq, single intravenous injection",
    regions = "Japan (Osaka University)",
    notes = paste(
      "Re-analysis of the tumour-volume data of an earlier 211At therapy experiment",
      "(Watabe et al., ref. 7 of the source), plotted per mouse in Figure 3.",
      "Treatment started when the tumour reached about 10 mm diameter (37 days",
      "after implantation on average). Table 1 regression used n = 6 control",
      "mice. The number of treated mice is not stated in the source."
    )
  )

  ini({
    # --- 211At biodistribution (Section 4.2, Eq. 1 and Eq. 6) ---
    # Eq. 6 coefficients are per hour (y = log(2)/7.21 h); converted to per day
    # (x 24) for the day-based tumour model. They were chosen by hand to
    # reproduce the measured biodistribution ("The coefficients alpha are fixed").
    lk_blood_tumor <- fixed(log(0.33 * 24)); label("Transfer rate blood to tumour, alpha12 (1/day)") # Eq. 6: alpha12 = 0.33 /h
    lk_blood_body <- fixed(log(1 * 24)); label("Transfer rate blood to body organs, alpha13 (1/day)") # Eq. 6: alpha13 = 1 /h
    lk_blood_excreted <- fixed(log(0.5 * 24)); label("Transfer rate blood to excretion, alpha14 (1/day)") # Eq. 6: alpha14 = 0.5 /h
    # Return paths: Eq. 6 prints alpha21 = 0.1 /h and alpha31 = 0.5 /h for the
    # Figure 2 biodistribution curves, but the tumour-response simulations
    # (Figures 6 and 7) use the analytical solution with the return paths
    # dropped (Section 2.1, Eqs. 3-4 and 7), so both are 0 here. Set
    # k_tumor_blood = 0.1 * 24 and k_body_blood = 0.5 * 24 to recover Figure 2a.
    k_tumor_blood <- fixed(0); label("Return rate tumour to blood, alpha21 (1/day)") # Section 2.1 / Eq. 3-4: alpha21 = 0 (Eq. 6 value 0.1 /h for Figure 2)
    k_body_blood <- fixed(0); label("Return rate body organs to blood, alpha31 (1/day)") # Section 2.1 / Eq. 3-4: alpha31 = 0 (Eq. 6 value 0.5 /h for Figure 2)
    lambda_phy <- fixed(log(2) / 7.21 * 24); label("Physical decay rate of 211At, y (1/day)") # Eq. 6: y = log(2)/7.21 = 0.096 /h

    # --- Absorbed dose rate in the tumour (Section 4.2) ---
    # 1 MBq of 211At in a 1.5 g tumour gives 5.45 Gy/h; with Eqs. 6-7 this
    # integrates to 9.7 Gy per MBq injected, the value used for Figures 6-7.
    drate_mbq <- fixed(5.45 * 24); label("Tumour absorbed-dose rate per MBq of 211At in the tumour (Gy/day/MBq)") # Section 4.2: 5.45 Gy per hour per MBq (1.5 g tumour)

    # --- Tumour growth and radiation response (Section 4.3) ---
    lkgrow <- log(0.14); label("Tumour growth rate, lambda (1/day)") # Table 1 / Section 2.2: lambda = 0.14 /day
    lrad_kill <- log(0.3); label("Radiation cell-kill coefficient, b (1/Gy)") # Section 4.3 and Discussion: b = 0.3 /Gy
    lkclear_damaged <- fixed(log(0.1)); label("Volume-loss rate of damaged cells, c (1/day)") # Section 4.3 (Eq. 16): c = 0.1
    t_damage <- fixed(0); label("Duration of the radiation effect, t0 (day)") # Section 4.3 (Eq. 16): t0 = 0
    lncells0 <- fixed(log(2e9)); label("Initial number of tumour cells, N0 (cells)") # Section 4.3 and Figure 4 legend: N0 = 2 x 10^9
    lncells_max <- fixed(log(4e10)); label("Maximum number of tumour cells, Nm (cells)") # Figure 4 legend: Nm = 4 x 10^10
    lrbase_tumor <- log(577); label("Tumour volume at 211At injection, V0 (mm^3)") # Table 1: V0 mean = 577 mm^3 (assumed to correspond to N0)
  })

  model({
    # 1. Rate constants
    k_blood_tumor <- exp(lk_blood_tumor)
    k_blood_body <- exp(lk_blood_body)
    k_blood_excreted <- exp(lk_blood_excreted)
    kgrow <- exp(lkgrow)
    rad_kill <- exp(lrad_kill)
    kclear_damaged <- exp(lkclear_damaged)
    ncells0 <- exp(lncells0)
    ncells_max <- exp(lncells_max)
    rbase_tumor <- exp(lrbase_tumor)

    # 2. 211At biodistribution, Eq. 1 (amounts as activity in MBq; the injected
    # activity Q is a bolus into a_blood, Eq. 5)
    d/dt(a_blood) <- -(k_blood_tumor + k_blood_body + k_blood_excreted) * a_blood +
      k_tumor_blood * a_tumor + k_body_blood * a_body - lambda_phy * a_blood
    d/dt(a_tumor) <- k_blood_tumor * a_blood - k_tumor_blood * a_tumor - lambda_phy * a_tumor
    d/dt(a_body) <- k_blood_body * a_blood - k_body_blood * a_body - lambda_phy * a_body
    d/dt(a_excreted) <- k_blood_excreted * a_blood - lambda_phy * a_excreted

    # 3. Tumour absorbed-dose rate d(t) (Gy/day) and accumulated dose D(t), Eq. 18
    drate <- drate_mbq * a_tumor
    d/dt(rad_dose_cum) <- drate

    # 4. Growth rate impaired by the accumulated dose, Eq. 17
    kgrow_mod <- kgrow / (1 + max(rad_dose_cum, 0)^(1 / 4))

    # 5. Proliferating cells (Eq. 19) and radiation-damaged cells (Eq. 15)
    d/dt(cycling_cells) <- (kgrow_mod - rad_kill * drate) * cycling_cells * (1 - cycling_cells / ncells_max)
    d/dt(damaged_cells) <- rad_kill * drate * cycling_cells
    cycling_cells(0) <- ncells0

    # 6. Tumour volume, Eqs. 12, 13 and 16. The single-cell volume v is not
    # printed; it is taken as V0 / N0. Eq. 16 measures time from the 211At
    # injection, so the injection must be at time 0.
    vcell <- rbase_tumor / ncells0
    vol_cycling <- vcell * cycling_cells
    vol_damaged <- vcell * damaged_cells * exp(-kclear_damaged * (t - t_damage))
    tumor_vol <- vol_cycling + vol_damaged
  })
}
attr(Yonekura_2022_astatine211_mouse, "message") <-
  "Dose the injected [211At]NaAt activity (MBq) as a bolus into a_blood at time 0 (Eq. 16 measures time from the injection). Output tumor_vol is the tumour volume (mm^3); rad_dose_cum is the accumulated tumour absorbed dose (Gy)."
Yonekura_2022_astatine211_mouse
