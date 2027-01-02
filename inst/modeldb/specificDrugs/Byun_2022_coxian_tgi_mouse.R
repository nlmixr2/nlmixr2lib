Byun_2022_coxian_tgi_mouse <- function() {
  description <- paste(
    "Preclinical (mouse xenograft). Coxian transit-compartment tumor growth",
    "inhibition model (Byun 2022 Eq. 5 with n = 4 damaged-cell compartments):",
    "Simeoni exponential-then-linear growth of proliferating cells, a kill term",
    "linear in plasma drug concentration, and a chain of four damaged-cell",
    "compartments in which a damaged cell passes to the next compartment with",
    "probability ptransit and otherwise dies directly (Coxian residence-time",
    "distribution). Setting ptransit = 1 gives the classical Simeoni (Erlang)",
    "transit model the paper compares against. Driven by the two-compartment",
    "intravenous-bolus PK model of Magni 2006 for an anticancer agent the paper",
    "does not name (10 daily doses from day 13, mouse 1507). Every parameter",
    "except ptransit is reproduced from Magni 2006; only ptransit was",
    "estimated by Byun 2022. Time is in days (PK rate constants are given in",
    "1/h and converted), doses in ng/kg, plasma concentration in ng/mL and",
    "tumor weight in g (output tumor_vol, as in the Simeoni 2004 library",
    "model)."
  )
  reference <- paste(
    "Byun JH, Yoon IS, Lee SY, Cho HJ, Jung IH. Extended transit compartment",
    "model to describe tumor delay using Coxian distribution. Sci Rep.",
    "2022;12:10086. doi:10.1038/s41598-022-13836-4"
  )
  vignette <- "Byun_2022_coxian_transit_tumor_delay"
  paper_specific_parameters <- c(
    "ptransit"
  )

  units <- list(time = "day", dosing = "ng/kg", concentration = "ng/mL")
  dosing <- "central"

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "anticancer agent (unnamed)", units = "ng/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "anticancer agent (unnamed)", units = "ng/kg", specimen = "tissue", verified = TRUE),
    cycling_cells = list(analyte = "proliferating tumor cells u", units = "g", specimen = "tumor", verified = TRUE),
    damaged_cells1 = list(analyte = "damaged tumor cells y1", units = "g", specimen = "tumor", verified = TRUE),
    damaged_cells2 = list(analyte = "damaged tumor cells y2", units = "g", specimen = "tumor", verified = TRUE),
    damaged_cells3 = list(analyte = "damaged tumor cells y3", units = "g", specimen = "tumor", verified = TRUE),
    damaged_cells4 = list(analyte = "damaged tumor cells y4", units = "g", specimen = "tumor", verified = TRUE)
  )

  population <- list(
    species = "mouse (xenograft; Magni 2006 mouse 1507)",
    n_subjects = 1L,
    n_studies = 1L,
    disease_state = "subcutaneously implanted tumor xenograft, 0.0121 g at implantation on day 0",
    dose_range = "4.5e7 ng/kg intravenous bolus once daily for 10 days starting on day 13",
    notes = paste(
      "Byun 2022 refits a single published tumor-weight profile (10",
      "observations, mouse 1507 of Magni 2006) with MATLAB lsqnonlin. The",
      "drug is not named in Byun 2022. PK and growth parameters are taken",
      "from Magni 2006 as printed in Byun 2022 'Parameter values'."
    )
  )

  ini({
    # Two-compartment PK (Byun 2022 Eq. 6, 'Parameter values'; reproduced from
    # Magni 2006). Byun's k21 is the central-to-peripheral and k12 the
    # peripheral-to-central rate constant (Eq. 6). Time unit 1/h, deduced from
    # Figure 2c (the fast phase spans hours).
    lkel <- fixed(log(1.6)); label("Elimination rate constant k01 (1/h)") # Parameter values: k01 = 1.6
    lk12 <- fixed(log(0.2353)); label("Central-to-peripheral rate constant, Byun k21 (1/h)") # Parameter values: k21 = 0.2353
    lk21 <- fixed(log(0.1699)); label("Peripheral-to-central rate constant, Byun k12 (1/h)") # Parameter values: k12 = 0.1699
    lvc <- fixed(log(1028)); label("Central volume V (mL/kg)") # Parameter values: V = 1028

    # Simeoni growth and kill (Byun 2022 'Growth and mortality functions' and
    # 'Parameter values'; reproduced from Magni 2006).
    lrbase_tumor <- fixed(log(0.0121)); label("Tumor weight at implantation w0 (g)") # Parameter values: w0 = 0.0121
    ltumor_exp_growth <- fixed(log(0.25)); label("Exponential tumor growth rate lambda0 (1/day)") # Parameter values: lambda0 = 0.25
    ltumor_lin_growth <- fixed(log(0.4603)); label("Linear tumor growth rate lambda1 (g/day)") # Parameter values: lambda1 = 0.4603
    pow_growth_switch <- fixed(20); label("Switch sharpness between exponential and linear growth phi (unitless)") # Parameter values: phi = 20
    # Text prints eta = 0.7816 and k1 = 0.2859; the Figure 3a/3b legend prints
    # (eta, k1) = (0.2859, 0.7816). Only the legend assignment reproduces
    # Figure 3 (the text assignment eradicates the tumor), so it is used here.
    ldamage_transit <- fixed(log(0.7816)); label("Damaged-cell transit rate constant k1 (1/day)") # Figure 3a legend: k1 = 0.7816
    ldrug_slope <- fixed(log(0.2859)); label("Second-order drug potency eta (mL/ug/day)") # Figure 3a legend: eta = 0.2859

    # Coxian continuation probability: the only parameter Byun 2022
    # estimated for this data set.
    ptransit <- 0.44268; label("Probability that a damaged cell transits to the next compartment rather than dying, p (fraction)") # Parameter values: p = 0.44268

    # Least-squares fit (lsqnonlin); no residual-error model reported.
    addSd_tumor_vol <- fixed(0); label("Additive residual error on tumor weight; not reported (g)")
  })

  model({
    kel <- exp(lkel) * 24
    k12 <- exp(lk12) * 24
    k21 <- exp(lk21) * 24
    vc <- exp(lvc)
    rbase_tumor <- exp(lrbase_tumor)
    tumorExpGrowth <- exp(ltumor_exp_growth)
    tumorLinGrowth <- exp(ltumor_lin_growth)
    damageTransit <- exp(ldamage_transit)
    drugSlope <- exp(ldrug_slope)

    # PK (Eq. 6): dose ng/kg, volume mL/kg -> ng/mL
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    Cc <- central / vc

    # Coxian TCM (Eq. 5) with Simeoni growth kin(u, w) and kout = eta * C * u;
    # eta is per ug/mL, so ng/mL / 1000.
    tumor_vol <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3 + damaged_cells4
    growth <- tumorExpGrowth * cycling_cells / (1 + (tumorExpGrowth / tumorLinGrowth * tumor_vol)^pow_growth_switch)^(1 / pow_growth_switch)
    kill <- drugSlope * Cc / 1000 * cycling_cells

    cycling_cells(0) <- rbase_tumor
    d/dt(cycling_cells) <- growth - kill
    d/dt(damaged_cells1) <- kill - damageTransit * damaged_cells1
    d/dt(damaged_cells2) <- ptransit * damageTransit * damaged_cells1 - damageTransit * damaged_cells2
    d/dt(damaged_cells3) <- ptransit * damageTransit * damaged_cells2 - damageTransit * damaged_cells3
    d/dt(damaged_cells4) <- ptransit * damageTransit * damaged_cells3 - damageTransit * damaged_cells4

    tumor_vol ~ add(addSd_tumor_vol)
  })
}
