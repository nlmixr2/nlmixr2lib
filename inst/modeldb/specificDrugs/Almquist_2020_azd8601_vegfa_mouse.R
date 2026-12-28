Almquist_2020_azd8601_vegfa_mouse <- function() {
  description <- "Preclinical (mouse). Population PK model of VEGF-A protein in skin after intradermal AZD8601 (VEGF-A mRNA) in diabetic db/db mice: first-order degradation of the injected mRNA, mRNA-driven first-order VEGF-A synthesis and first-order VEGF-A degradation, with interindividual variability on the mRNA degradation rate (Almquist 2020)"
  reference <- "Almquist J, Rikard SM, Wagberg M, Bruce AC, Gennemark P, Fritsche-Danielson R, Chien KR, Peirce SM, Hansson K, Lundahl A. Model-Based Analysis Reveals a Sustained and Dose-Dependent Acceleration of Wound Healing by VEGF-A mRNA (AZD8601). CPT Pharmacometrics Syst Pharmacol. 2020;9(7):384-394. doi:10.1002/psp4.12516"
  vignette <- "Almquist_2020_azd8601_wound_healing"
  units <- list(time = "h", dosing = "ug", concentration = "pg/mg")
  dosing <- "mrna"

  covariateData <- list()

  compartmentData <- list(
    mrna = list(analyte = "AZD8601 (VEGF-A mRNA)", units = "ug", specimen = "administration site", verified = TRUE),
    vegf = list(analyte = "VEGF-A protein", units = "pg/mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "mouse (B6.BKS(D)-Leprdb/J, diabetic db/db)",
    n_subjects = 13,
    n_studies = 1,
    age_range = "8 weeks at wounding",
    disease_state = "Diabetic (Leprdb/db) mice; dorsal skin with full-thickness cutaneous wounds",
    dose_range = "Single intradermal dose of 100 ug AZD8601 (4 x 25 ug injections around the wound edge) in 10 mM citrate / 130 mM saline",
    notes = "Almquist 2020 Methods 'Pharmacokinetic study': intradermal injections given in up to three separate positions in 13 mice; each injection site (35 sites, Supplementary Data sheet 'PK data') was excised once at 6, 24, 48, 72 or 144 h for VEGF-A protein in skin (pg/mg tissue). LLOQ 0.156 pg/mg; 10 of 12 observations at 144 h were below the LLOQ and were handled with the M3 method in the fit."
  )

  ini({
    # Almquist 2020 Table 1 rounds to two significant figures; Table S1 (column
    # 'IIV on k1', the selected model) gives the same estimates to three.
    lkdeg_mrna <- log(0.055); label("First-order degradation rate constant of AZD8601 mRNA at the injection site (1/h)") # Table 1 / Table S1 'k1' = 0.055 (RSE 19%)
    lksyn_vegf <- log(0.155); label("VEGF-A synthesis rate constant per unit mRNA amount ((pg/mg)/(ug*h))") # Table S1 'k2' = 0.155 (RSE 25%); Table 1 0.16
    lkdeg_vegf <- log(0.229); label("First-order degradation rate constant of VEGF-A protein in skin (1/h)") # Table S1 'k3' = 0.229 (RSE 53%); Table 1 0.23

    # Table S1 footnote: IIV reported as the SD of the random effect.
    etalkdeg_mrna ~ 0.056169 # Table S1 'IIV on k1' SD 0.237 -> 0.237^2; Table 1 %IIV 24

    expSd <- 0.348; label("Log-normal residual error SD on VEGF-A concentration, log scale (unitless)") # Table S1 'sigma' = 0.348 (RSE 9%); Table 1 35%
  })
  model({
    kdeg_mrna <- exp(lkdeg_mrna + etalkdeg_mrna)
    ksyn_vegf <- exp(lksyn_vegf)
    kdeg_vegf <- exp(lkdeg_vegf)

    # Dose the mRNA amount (ug) into `mrna`; `vegf` is the VEGF-A protein
    # concentration in skin (pg/mg tissue), so ksyn_vegf converts amount to
    # concentration. mRNA(0) = VEGF(0) = 0.
    d/dt(mrna) <- -kdeg_mrna * mrna
    d/dt(vegf) <- ksyn_vegf * mrna - kdeg_vegf * vegf

    Cvegf <- vegf
    Cvegf ~ lnorm(expSd)
  })
}
