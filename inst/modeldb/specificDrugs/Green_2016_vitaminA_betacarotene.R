Green_2016_vitaminA_betacarotene <- function() {
  description <- "Mechanistic WinSAAM compartmental model of whole-body vitamin A (retinol) kinetics and provitamin-A beta-carotene bioefficacy in healthy young adults with low vitamin A stores (Green 2016). A dual stable-isotope study tracks oral [13C10]retinyl acetate as plasma [13C10]retinol and oral [13C10]beta-carotene as plasma [13C5]retinol, each through a parallel chain of gut lumen (dose site and unabsorbed loss), enterocyte, a chylomicron-processing delay, liver, plasma retinol bound to retinol-binding protein, and an extravascular storage pool that is the system's site of irreversible loss. The two chains share the plasma and storage transfer coefficients; relative beta-carotene bioefficacy is the ratio of the two plasma fraction-of-dose AUCs. First-order fractional transfer coefficients [L(I,J)]; typical values only (means of per-subject WinSAAM fits, n = 30; no between-subject random effects or residual error reported)."
  reference <- paste(
    "Green MH, Ford JL, Oxley A, Green JB, Park H, Berry P, Boddy AV, Lietz G. (2016).",
    "Plasma Retinol Kinetics and beta-Carotene Bioefficacy Are Quantified by Model-Based",
    "Compartmental Analysis in Healthy Young Adults with Low Vitamin A Stores.",
    "J Nutr 146(10):2129-2136. doi:10.3945/jn.116.233486"
  )
  vignette <- "Green_2016_vitaminA_betacarotene"
  paper_specific_parameters <- c(
    "ldt_chylo_pfa",
    "ldt_chylo_pro",
    "lk_ent_plasma_pfa",
    "lk_ent_plasma_pro",
    "lk_gut_enterocyte",
    "lk_liver_plasma_pfa",
    "lk_liver_plasma_pro",
    "lk_plasma_store",
    "lk_store_loss",
    "lk_store_plasma",
    "lratio_gut_loss_uptake_bc_unconverted"
  )
  units <- list(time = "day", dosing = "fraction of dose")

  # The dose is administered as a unit fraction into each gut lumen compartment;
  # every compartment amount is then a fraction of the ingested [13C] dose (FD),
  # the quantity Green 2016 plots and models (Equation 1).
  dosing <- c("gut_pfa", "gut_pro")

  # All 26 states are WinSAAM compartmental-model states that do not map onto the
  # canonical PK roles; the regex declares them so checkModelConventions() does
  # not flag the names. The 8-state chylomicron chains are WinSAAM delay elements.
  paper_specific_compartment_pattern <- "^(gut|enterocyte|chylo|liver|plasma|store)_(pfa|pro)[0-9]*$"

  compartmentData <- list(
    gut_pfa = list(
      analyte = "[13C10]retinyl acetate",
      units = "fraction of dose",
      specimen = "administration site",
      verified = TRUE
    ),
    enterocyte_pfa = list(analyte = "[13C10]retinol", units = "fraction of dose", specimen = "tissue", verified = TRUE),
    chylo_pfa1 = list(analyte = "[13C10]retinol", units = "fraction of dose", specimen = "lymph", verified = TRUE),
    chylo_pfa2 = list(analyte = "[13C10]retinol", units = "fraction of dose", specimen = "lymph", verified = TRUE),
    chylo_pfa3 = list(analyte = "[13C10]retinol", units = "fraction of dose", specimen = "lymph", verified = TRUE),
    chylo_pfa4 = list(analyte = "[13C10]retinol", units = "fraction of dose", specimen = "lymph", verified = TRUE),
    chylo_pfa5 = list(analyte = "[13C10]retinol", units = "fraction of dose", specimen = "lymph", verified = TRUE),
    chylo_pfa6 = list(analyte = "[13C10]retinol", units = "fraction of dose", specimen = "lymph", verified = TRUE),
    chylo_pfa7 = list(analyte = "[13C10]retinol", units = "fraction of dose", specimen = "lymph", verified = TRUE),
    chylo_pfa8 = list(analyte = "[13C10]retinol", units = "fraction of dose", specimen = "lymph", verified = TRUE),
    liver_pfa = list(analyte = "[13C10]retinol", units = "fraction of dose", specimen = "tissue", verified = TRUE),
    plasma_pfa = list(analyte = "[13C10]retinol", units = "fraction of dose", specimen = "plasma", verified = TRUE),
    store_pfa = list(analyte = "[13C10]retinol", units = "fraction of dose", specimen = "tissue", verified = TRUE),
    gut_pro = list(
      analyte = "[13C10]beta-carotene",
      units = "fraction of dose",
      specimen = "administration site",
      verified = TRUE
    ),
    enterocyte_pro = list(analyte = "[13C5]retinol", units = "fraction of dose", specimen = "tissue", verified = TRUE),
    chylo_pro1 = list(analyte = "[13C5]retinol", units = "fraction of dose", specimen = "lymph", verified = TRUE),
    chylo_pro2 = list(analyte = "[13C5]retinol", units = "fraction of dose", specimen = "lymph", verified = TRUE),
    chylo_pro3 = list(analyte = "[13C5]retinol", units = "fraction of dose", specimen = "lymph", verified = TRUE),
    chylo_pro4 = list(analyte = "[13C5]retinol", units = "fraction of dose", specimen = "lymph", verified = TRUE),
    chylo_pro5 = list(analyte = "[13C5]retinol", units = "fraction of dose", specimen = "lymph", verified = TRUE),
    chylo_pro6 = list(analyte = "[13C5]retinol", units = "fraction of dose", specimen = "lymph", verified = TRUE),
    chylo_pro7 = list(analyte = "[13C5]retinol", units = "fraction of dose", specimen = "lymph", verified = TRUE),
    chylo_pro8 = list(analyte = "[13C5]retinol", units = "fraction of dose", specimen = "lymph", verified = TRUE),
    liver_pro = list(analyte = "[13C5]retinol", units = "fraction of dose", specimen = "tissue", verified = TRUE),
    plasma_pro = list(analyte = "[13C5]retinol", units = "fraction of dose", specimen = "plasma", verified = TRUE),
    store_pro = list(analyte = "[13C5]retinol", units = "fraction of dose", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    age_mean = "24.5 y (SD 4.2)",
    weight_mean = "65.2 kg (SD 10)",
    bmi_mean = "22.5 kg/m2 (SD 1.9)",
    sex_female_pct = 56.7,
    disease_state = "Healthy young adults of European ancestry with moderate preformed vitamin A intake and low to moderate vitamin A total body stores (mean 123 umol); normal plasma retinol (mean 1.53 umol/L).",
    dose_range = "Single oral dose of 2.954 umol [13C10]retinyl acetate (1 mg) and 3.237 umol [13C10]all-trans-beta-carotene + 0.366 umol cis-beta-carotene + 0.055 umol alpha-carotene (2 mg; 6.895 umol retinol activity equivalents) in sunflower oil, with a 56%-fat muffin and smoothie.",
    regions = "United Kingdom (Newcastle)",
    notes = "Green 2016 (reanalysis of the kinetic study of Oxley et al. 2014, J Lipid Res 55:319). 13 men, 17 women; mean age 24.5 y. Plasma sampled at 0, 2, 4, 6, 8, 10, 12 h and 1, 2, 7, 14 d. Fitted subject by subject in WinSAAM 3.0.8 with a fractional standard deviation of 0.05 as the weighting factor; the values here are the across-subject means of the individual fits (Table 2). Three initial-stage parameters [L(2,1), L(5,2), L(15,12)] were poorly identified (large FSDs)."
  )

  ini({
    # First-order fractional transfer coefficients L(I,J), the fraction of
    # retinol in compartment J transferred to compartment I per day, with the
    # WinSAAM 6-component retinol model and its parallel beta-carotene model of
    # Green 2016 Figure 1. Values are the across-subject means of the per-subject
    # WinSAAM fits (Green 2016 Table 2); they are fixed typical values (the paper
    # reports no mixed-effects random-effect or residual-error model).
    lk_gut_enterocyte <- fixed(log(24.2))
    label("Gut lumen to enterocyte, and enterocyte to chylomicron delay, transfer (1/day)") # Table 2 'L(2,1)' = 24.2 /d; constrained equal to L(3,2), L(12,11), L(13,12)
    lk_ent_plasma_pfa <- fixed(log(0.114))
    label("Direct enterocyte to plasma retinol transfer, preformed vitamin A chain (1/day)") # Table 2 'L(5,2)' = 0.114 /d (poorly identified)
    lk_ent_plasma_pro <- fixed(log(0.110))
    label("Direct enterocyte to plasma retinol transfer, beta-carotene chain (1/day)") # Table 2 'L(15,12)' = 0.110 /d (poorly identified)
    lk_liver_plasma_pfa <- fixed(log(2.98))
    label("Liver to plasma retinol secretion, preformed vitamin A chain (1/day)") # Table 2 'L(5,4)' = 2.98 /d
    lk_liver_plasma_pro <- fixed(log(1.43))
    label("Liver to plasma retinol secretion, beta-carotene chain (1/day)") # Table 2 'L(15,14)' = 1.43 /d
    lk_plasma_store <- fixed(log(5.50))
    label("Plasma retinol to extravascular stores transfer (1/day)") # Table 2 'L(6,5)' = 5.50 /d; shared, L(16,15) = L(6,5)
    lk_store_plasma <- fixed(log(0.169))
    label("Extravascular stores to plasma retinol transfer (1/day)") # Table 2 'L(5,6)' = 0.169 /d; shared, L(15,16) = L(5,6)
    lk_store_loss <- fixed(log(0.0599))
    label("Irreversible loss of vitamin A from stores (1/day)") # Table 2 'L(10,6)' = 0.0599 /d; shared, L(20,16) = L(10,6)
    ldt_chylo_pfa <- fixed(log(0.113))
    label("Chylomicron-processing delay time, preformed vitamin A chain (day)") # Table 2 'DT(3)' = 0.113 d (2.7 h)
    ldt_chylo_pro <- fixed(log(0.152))
    label("Chylomicron-processing delay time, beta-carotene chain (day)") # Table 2 'DT(13)' = 0.152 d (3.6 h)
    lratio_gut_loss_uptake_bc_unconverted <- fixed(log(10.9))
    label("Proportionality constant for unconverted beta-carotene loss, L(0,11) = P(11) * L(12,11) (unitless)") # Table 2 'P(11)' = 10.9
  })

  model({
    k_gut_enterocyte <- exp(lk_gut_enterocyte)
    k_ent_plasma_pfa <- exp(lk_ent_plasma_pfa)
    k_ent_plasma_pro <- exp(lk_ent_plasma_pro)
    k_liver_plasma_pfa <- exp(lk_liver_plasma_pfa)
    k_liver_plasma_pro <- exp(lk_liver_plasma_pro)
    k_plasma_store <- exp(lk_plasma_store)
    k_store_plasma <- exp(lk_store_plasma)
    k_store_loss <- exp(lk_store_loss)
    ratio_gut_loss_uptake_bc_unconverted <- exp(lratio_gut_loss_uptake_bc_unconverted)

    # Absorption efficiency of preformed vitamin A fixed at 75% (rat data,
    # Green 2016 Methods): the unabsorbed fraction leaves gut compartment 1 at
    # L(0,1) = 0.333 * L(2,1), because 25% not absorbed is one-third of 75%.
    k_gut_loss_pfa <- 0.333 * k_gut_enterocyte
    # beta-carotene unabsorbed / unconverted loss from gut compartment 11:
    # L(0,11) = P(11) * L(12,11), with L(12,11) = k_gut_enterocyte.
    k_gut_loss_pro <- ratio_gut_loss_uptake_bc_unconverted * k_gut_enterocyte

    # WinSAAM delay elements (components 3 and 13) encoded as chains of 8
    # identical transit subcompartments (DN = 8, the Green/Ford-lab value for
    # these delay components read from the on-disk WinSAAM deck of the
    # same-lineage model Ford 2020, J Nutr 150:411; Green 2016 prints only the
    # delay times DT, not DN). The per-subcompartment rate is DN / DT so the
    # mean transit time through each chain equals its DT.
    kd_pfa <- 8 / exp(ldt_chylo_pfa)
    kd_pro <- 8 / exp(ldt_chylo_pro)

    # --- Preformed vitamin A chain: [13C10]retinol from [13C10]retinyl acetate
    #     (Green 2016 Figure 1A, compartments 1-6) ---
    d/dt(gut_pfa) <- -(k_gut_enterocyte + k_gut_loss_pfa) * gut_pfa
    d/dt(enterocyte_pfa) <- k_gut_enterocyte * gut_pfa -
      (k_gut_enterocyte + k_ent_plasma_pfa) * enterocyte_pfa
    d/dt(chylo_pfa1) <- k_gut_enterocyte * enterocyte_pfa - kd_pfa * chylo_pfa1
    d/dt(chylo_pfa2) <- kd_pfa * chylo_pfa1 - kd_pfa * chylo_pfa2
    d/dt(chylo_pfa3) <- kd_pfa * chylo_pfa2 - kd_pfa * chylo_pfa3
    d/dt(chylo_pfa4) <- kd_pfa * chylo_pfa3 - kd_pfa * chylo_pfa4
    d/dt(chylo_pfa5) <- kd_pfa * chylo_pfa4 - kd_pfa * chylo_pfa5
    d/dt(chylo_pfa6) <- kd_pfa * chylo_pfa5 - kd_pfa * chylo_pfa6
    d/dt(chylo_pfa7) <- kd_pfa * chylo_pfa6 - kd_pfa * chylo_pfa7
    d/dt(chylo_pfa8) <- kd_pfa * chylo_pfa7 - kd_pfa * chylo_pfa8
    d/dt(liver_pfa) <- kd_pfa * chylo_pfa8 - k_liver_plasma_pfa * liver_pfa
    d/dt(plasma_pfa) <- k_ent_plasma_pfa * enterocyte_pfa +
      k_liver_plasma_pfa * liver_pfa +
      k_store_plasma * store_pfa -
      k_plasma_store * plasma_pfa
    d/dt(store_pfa) <- k_plasma_store * plasma_pfa -
      (k_store_plasma + k_store_loss) * store_pfa

    # --- Provitamin A chain: [13C5]retinol from [13C10]beta-carotene
    #     (Green 2016 Figure 1B, compartments 11-16) ---
    d/dt(gut_pro) <- -(k_gut_enterocyte + k_gut_loss_pro) * gut_pro
    d/dt(enterocyte_pro) <- k_gut_enterocyte * gut_pro -
      (k_gut_enterocyte + k_ent_plasma_pro) * enterocyte_pro
    d/dt(chylo_pro1) <- k_gut_enterocyte * enterocyte_pro - kd_pro * chylo_pro1
    d/dt(chylo_pro2) <- kd_pro * chylo_pro1 - kd_pro * chylo_pro2
    d/dt(chylo_pro3) <- kd_pro * chylo_pro2 - kd_pro * chylo_pro3
    d/dt(chylo_pro4) <- kd_pro * chylo_pro3 - kd_pro * chylo_pro4
    d/dt(chylo_pro5) <- kd_pro * chylo_pro4 - kd_pro * chylo_pro5
    d/dt(chylo_pro6) <- kd_pro * chylo_pro5 - kd_pro * chylo_pro6
    d/dt(chylo_pro7) <- kd_pro * chylo_pro6 - kd_pro * chylo_pro7
    d/dt(chylo_pro8) <- kd_pro * chylo_pro7 - kd_pro * chylo_pro8
    d/dt(liver_pro) <- kd_pro * chylo_pro8 - k_liver_plasma_pro * liver_pro
    d/dt(plasma_pro) <- k_ent_plasma_pro * enterocyte_pro +
      k_liver_plasma_pro * liver_pro +
      k_store_plasma * store_pro -
      k_plasma_store * plasma_pro
    d/dt(store_pro) <- k_plasma_store * plasma_pro -
      (k_store_plasma + k_store_loss) * store_pro

    # Fraction of the ingested [13C] dose present in plasma retinol (the modelled
    # observable of Green 2016 Figure 2): upper curve [13C10]retinol, lower curve
    # [13C5]retinol.
    fd_pfa <- plasma_pfa
    fd_pro <- plasma_pro
  })
}
