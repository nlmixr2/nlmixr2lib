Almquist_2020_azd8601_wound_mouse <- function() {
  description <- "Preclinical (mouse). Population PD model of open wound area in diabetic db/db mice after intradermal AZD8601 (VEGF-A mRNA): logistic growth of the healed area from a proliferating rim, exponential wound recoil, and a sustained sigmoid Emax stimulation of the healing rate driven by the accumulated AZD8601 dose (the accumulated dose model; Almquist 2020)"
  reference <- "Almquist J, Rikard SM, Wagberg M, Bruce AC, Gennemark P, Fritsche-Danielson R, Chien KR, Peirce SM, Hansson K, Lundahl A. Model-Based Analysis Reveals a Sustained and Dose-Dependent Acceleration of Wound Healing by VEGF-A mRNA (AZD8601). CPT Pharmacometrics Syst Pharmacol. 2020;9(7):384-394. doi:10.1002/psp4.12516"
  vignette <- "Almquist_2020_azd8601_wound_healing"
  units <- list(time = "day", dosing = "ug", concentration = "cm^2 (open wound area)")
  dosing <- "dose_cum"

  covariateData <- list(
    STUDY_AZD8601_S2 = list(
      description = "1 = animal from Study 2 of the Almquist 2020 pooled AZD8601 wound-healing analysis; 0 = Study 1 or Study 3",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study 1, when STUDY_AZD8601_S3 is also 0)",
      notes = "Time-fixed per animal. Selects the Study 2 initial wound area A0, its Study 2 IIV, the Study 2 basal healing rate r and the Study 2 Emax (Almquist 2020 Table 2). Study 1 is the reference (both study indicators 0).",
      source_name = "Study"
    ),
    STUDY_AZD8601_S3 = list(
      description = "1 = animal from Study 3 of the Almquist 2020 pooled AZD8601 wound-healing analysis; 0 = Study 1 or Study 2",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study 1, when STUDY_AZD8601_S2 is also 0)",
      notes = "Time-fixed per animal. Selects the Study 3 initial wound area A0, its Study 3 IIV, the Study 3 basal healing rate r and the Study 3 Emax (Almquist 2020 Table 2).",
      source_name = "Study"
    )
  )

  paper_specific_parameters <- c("lwidth_proliferating", "lwidth_recoil")

  compartmentData <- list(
    area_healed = list(
      analyte = "healed wound area (re-epithelialised)",
      units = "cm^2",
      specimen = "not applicable",
      verified = TRUE
    ),
    dose_cum = list(
      analyte = "AZD8601 (VEGF-A mRNA), accumulated injected dose",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (B6.BKS(D)-Leprdb/J, diabetic db/db)",
    n_subjects = 131,
    n_studies = 3,
    age_range = "8 weeks at wounding",
    disease_state = "Diabetic (Leprdb/db) mice with one surgically created ~1 cm^2 circular full-thickness dorsal skin wound",
    dose_range = "Vehicle or AZD8601 30, 100 or 200 ug per dosing occasion (4 x 7.5, 4 x 25 or 4 x 50 ug intradermal injections around the wound edge), given once on day 0, once on day 3, or on days 0 and 3",
    regions = "University of Virginia, United States, and AstraZeneca, Gothenburg, Sweden (the paper does not map studies to sites)",
    notes = "Almquist 2020 Methods 'Wound healing studies' and Figure 1b; 584 open wound area measurements (ImageJ tracing of the region lacking an epithelial layer). Study 1 (n = 32): vehicle or 100 ug on day 0 or days 0 and 3, imaged days 0-18. Study 2 (n = 71): vehicle, 30, 100 or 200 ug on day 0 (imaged days 0-3) or days 0 and 3 (imaged days 0-13). Study 3 (n = 28): vehicle or 100 ug on day 3 or days 0 and 3, imaged days 0-17. Group sizes from the Supplementary Data. The model does not distinguish single from double vehicle injections."
  )

  paper_specific_compartments <- c("dose_cum", "area_healed")

  ini({
    # One typical value per study for A0, r and Emax (Almquist 2020 Table 2,
    # 'Accumulated dose model' columns, with the three-decimal estimates of
    # Table S2). Every study carries a level suffix; Study 1 is selected when
    # both study indicators are 0.
    lrbase_study1 <- log(0.972); label("Initial wound area A0, Study 1 (cm^2)") # Table S2 'A0 Study 1' = 0.972 (RSE 3%); Table 2 0.97
    lrbase_study2 <- log(1.000); label("Initial wound area A0, Study 2 (cm^2)") # Table S2 'A0 Study 2' = 1.000 (RSE 1%)
    lrbase_study3 <- log(1.149); label("Initial wound area A0, Study 3 (cm^2)") # Table S2 'A0 Study 3' = 1.149 (RSE 1%); Table 2 1.15

    lkgrow_healing_study1 <- log(0.157); label("Basal (vehicle) healing rate r, Study 1 (1/day)") # Table S2 'r Study 1' = 0.157 (RSE 17%); Table 2 0.16
    lkgrow_healing_study2 <- log(0.100); label("Basal (vehicle) healing rate r, Study 2 (1/day)") # Table S2 'r Study 2' = 0.100 (RSE 18%)
    lkgrow_healing_study3 <- log(0.185); label("Basal (vehicle) healing rate r, Study 3 (1/day)") # Table S2 'r Study 3' = 0.185 (RSE 15%); Table 2 0.19

    lwidth_proliferating <- log(0.086); label("Annulus width of the initially proliferating region, DeltaP (cm)") # Table S2 'Delta P' = 0.086 (RSE 29%)
    lwidth_recoil <- log(0.032); label("Annulus width of the wound recoil region, DeltaR (cm)") # Table S2 'Delta R' = 0.032 (RSE 21%)
    lkrecoil <- fixed(log(24)); label("Wound recoil rate constant kR (1/day)") # Methods 'Wound healing model for vehicle-treated mice': kR fixed to 24 day-1

    lemax_study1 <- log(0.054); label("Maximal stimulation of the healing rate Emax, Study 1 (1/day)") # Table S2 'Emax Study 1' = 0.054 (RSE 50%)
    lemax_study2 <- log(0.050); label("Maximal stimulation of the healing rate Emax, Study 2 (1/day)") # Table S2 'Emax Study 2' = 0.050 (RSE 22%)
    lemax_study3 <- log(0.122); label("Maximal stimulation of the healing rate Emax, Study 3 (1/day)") # Table S2 'Emax Study 3' = 0.122 (RSE 24%); Table 2 0.12
    led50 <- log(91.762); label("Accumulated AZD8601 dose giving half-maximal stimulation, ED50 (ug)") # Table S2 'ED50' = 91.762 (RSE 21%); Table 2 91.8
    hill <- 4.955; label("Sigmoidicity of the accumulated-dose stimulation, gamma (unitless)") # Table S2 'gamma' = 4.955 (RSE 65%); Table 2 4.96

    # Table S2 footnote: IIV reported as the SD of the random effect. A0 has a
    # separate IIV per study; r has one IIV common to all studies.
    etalrbase_study1 ~ 0.030976 # Table S2 'IIV A0 Study 1' SD 0.176 -> 0.176^2; Table 2 %IIV 18
    etalrbase_study2 ~ 0.006724 # Table S2 'IIV A0 Study 2' SD 0.082 -> 0.082^2; Table 2 %IIV 8
    etalrbase_study3 ~ 0.002025 # Table S2 'IIV A0 Study 3' SD 0.045 -> 0.045^2; Table 2 %IIV 4
    etalp ~ 0.0576 # Table S2 'IIV r' SD 0.240 -> 0.240^2; Table 2 %IIV 24

    addSd <- 0.080; label("Additive residual error SD on open wound area (cm^2)") # Table S2 'sigma' = 0.080 (RSE 5%); Table 2 'Residual error SD'
  })
  model({
    study1 <- 1 - STUDY_AZD8601_S2 - STUDY_AZD8601_S3

    # Study-specific A0 with its own study-specific IIV; one line per study
    # keeps each eta mu-referenced.
    rbase_study1 <- exp(lrbase_study1 + etalrbase_study1)
    rbase_study2 <- exp(lrbase_study2 + etalrbase_study2)
    rbase_study3 <- exp(lrbase_study3 + etalrbase_study3)
    rbase <- rbase_study1 * study1 + rbase_study2 * STUDY_AZD8601_S2 + rbase_study3 * STUDY_AZD8601_S3

    lp_study <- lkgrow_healing_study1 * study1 + lkgrow_healing_study2 * STUDY_AZD8601_S2 + lkgrow_healing_study3 * STUDY_AZD8601_S3
    p <- exp(lp_study + etalp)

    emax <- exp(lemax_study1 * study1 + lemax_study2 * STUDY_AZD8601_S2 + lemax_study3 * STUDY_AZD8601_S3)
    ed50 <- exp(led50)
    width_proliferating <- exp(lwidth_proliferating)
    width_recoil <- exp(lwidth_recoil)
    krecoil <- exp(lkrecoil)

    # Annulus areas around a circular wound of area A0 = rbase (radius
    # sqrt(A0 / pi)): the initially proliferating rim AP and the recoil rim AR.
    area_proliferating <- 2 * width_proliferating * sqrt(pi * rbase) + pi * width_proliferating^2
    area_recoil <- 2 * width_recoil * sqrt(pi * rbase) + pi * width_recoil^2

    # DOSE(t): accumulated AZD8601 dose injected up to time t. Each dosing
    # occasion is a bolus into `dose_cum`, which has no outflow, so for doses
    # on days 0 and 3 it equals the printed D0 * H(t) + D3 * H(t - 3). max()
    # keeps a solver round-off below zero from producing NaN under the power.
    dose_acc <- max(dose_cum, 0)
    stim <- emax * dose_acc^hill / (ed50^hill + dose_acc^hill)

    d/dt(dose_cum) <- 0
    d/dt(area_healed) <- (p + stim) * (area_healed + area_proliferating) *
      (1 - area_healed / (rbase + area_recoil))

    # Time is measured from wounding (t = 0); AH(0) = 0.
    wound_area <- rbase + area_recoil * (1 - exp(-krecoil * t)) - area_healed
    wound_area ~ add(addSd)
  })
}
