Kang_2021_botulinumToxinA_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, male C57BL/6 bearing subcutaneous syngeneic B16-F10",
    "melanoma). Kinetic-pharmacodynamic (K-PD) tumor-growth-inhibition model of",
    "intratumoral botulinum neurotoxin type A1 (BoNT/A1), fitted to the",
    "BoNT/A1-treated groups: a virtual K-PD dose compartment empties at a",
    "first-order rate, and the resulting virtual infusion rate drives an Emax",
    "kill coefficient on a modified Simeoni exponential-then-linear tumor",
    "growth model with a zero-order tumor-volume input. The growth rates are",
    "fixed from the vehicle-group fit (Kang_2021_botulinumToxinA_mouse_control).",
    "Time in hours from tumor-cell inoculation, doses in units (U) of BoNT/A1",
    "per mouse into depot_kpd, tumor volume in mm^3."
  )
  reference <- paste(
    "Kang W-H, Ryu H-J, Kwak S, Yun H-Y. Model-Based Anticancer Effect of",
    "Botulinum Neurotoxin Type A1 on Syngeneic Melanoma Mice. Front Pharmacol.",
    "2021;12:793349. doi:10.3389/fphar.2021.793349.",
    "Tumor growth law from Simeoni M, Magni P, Cammia C, De Nicolao G, Croci V,",
    "Pesenti E, et al. Predictive pharmacokinetic-pharmacodynamic modeling of",
    "tumor growth kinetics in xenograft models after administration of",
    "anticancer agents. Cancer Res. 2004;64(3):1094-1101.",
    "doi:10.1158/0008-5472.CAN-03-2524.",
    sep = " "
  )
  vignette <- "Kang_2021_botulinumToxinA"

  units <- list(
    time = "h",
    dosing = "U",
    concentration = "mm^3"
  )
  dosing <- "depot_kpd"

  covariateData <- list()

  compartmentData <- list(
    depot_kpd = list(
      analyte = "botulinum neurotoxin type A1 (virtual K-PD amount)",
      units = "U",
      specimen = "administration site",
      verified = TRUE
    ),
    tumor_vol = list(
      analyte = "B16-F10 melanoma tumor volume",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (male C57BL/6, syngeneic B16-F10 melanoma)",
    n_subjects = 28L,
    n_studies = 1L,
    age_range = "6 weeks at purchase",
    sex_female_pct = 0,
    disease_state = paste(
      "subcutaneous syngeneic B16-F10 melanoma in the right flank (about 5 x",
      "10^5 cells implanted at 0 h); mice with tumor volumes above 25 mm^3 at",
      "192 h were randomised"
    ),
    dose_range = paste(
      "single intratumoral BoNT/A1 (CORETOX) injection of 1.5, 5, 15 or 50",
      "U/kg at 192 h after tumor-cell inoculation"
    ),
    regions = "Republic of Korea (preclinical)",
    notes = paste(
      "Kang 2021 Table 1: five groups of 7 mice (G1 vehicle, G2-G5 BoNT/A1);",
      "tumor volume (caliper, length x width^2 / 2) at 192, 264, 336 and",
      "432 h. Table 3 reports a separate vehicle-group fit (the growth rates",
      "L0 and L1, packaged as Kang_2021_botulinumToxinA_mouse_control) and a",
      "BoNT/A1-treated-group fit (this model) in which L0 and L1 are fixed and",
      "W0, the K-PD and the drug-effect parameters are estimated; the",
      "treated-group fit is taken to use the 28 treated mice. Body weight is",
      "not reported; the Discussion equates 13.8 U/kg with 0.27 U, i.e. about",
      "20 g per mouse."
    )
  )

  ini({
    # Kang 2021 Table 3, 'BoNT/A1 treated group' rows.
    lkel <- log(0.0292); label("First-order loss rate of the virtual K-PD compartment KDE (1/h)") # Table 3 treated: KDE = 0.0292 h-1 (RSE 37.3%)
    ltumor_exp_growth <- fixed(log(0.013)); label("Exponential tumor growth rate L0 (1/h)") # Table 3 treated: L0 = 0.013 h-1 FIX (vehicle-group estimate)
    ltumor_lin_growth <- fixed(log(16.7)); label("Linear tumor growth rate L1; Table 3 prints the unit as h-1 (mm^3/h)") # Table 3 treated: L1 = 16.7 FIX (vehicle-group estimate)
    pow_growth_switch <- fixed(20); label("Switch sharpness between exponential and linear growth psi (unitless)") # not printed in Kang 2021; Simeoni 2004 fixes psi = 20
    lkin <- log(0.0631); label("Zero-order tumor-volume input W0; Table 3 prints the unit as mm3 (mm^3/h)") # Table 3 treated: WO = 0.0631 mm3 (RSE 4.3%); additive term of Eq. 7
    lkkill <- log(0.0427); label("Tumor kill rate constant at a kill coefficient of 1 KCD (1/h)") # Table 3 treated: KCD = 0.0427 h-1 (RSE 45.7%)
    lemax <- log(0.164); label("Maximum kill coefficient Emax; Table 3 prints the unit as mol (unitless)") # Table 3 treated: EMAX = 0.164 (RSE 35.1%)
    ledk50 <- log(0.00116); label("Virtual infusion rate giving half the maximum kill coefficient EDK50 (U/h)") # Table 3 treated: EDK50 = 0.00116 Unit/h (RSE 93.1%)

    # IIV: Table 3 reports CV%; variance = log(1 + CV^2).
    etaltumor_exp_growth ~ 0.00771417 # Table 3 treated: IIV L0 = 8.8% (RSE 17.2%)
    etaltumor_lin_growth ~ 0.32706 # Table 3 treated: IIV L1 = 62.2% (RSE 43.9%)

    propSd <- 0.246; label("Proportional residual error on tumor volume (fraction)") # Table 3 treated: Proportional error = 0.246 (RSE 6.9%)
  })

  model({
    kel <- exp(lkel)
    tumorExpGrowth <- exp(ltumor_exp_growth + etaltumor_exp_growth)
    tumorLinGrowth <- exp(ltumor_lin_growth + etaltumor_lin_growth)
    kin <- exp(lkin)
    kkill <- exp(lkkill)
    emax <- exp(lemax)
    edk50 <- exp(ledk50)

    # Kang 2021 Eq. 4-5: virtual K-PD compartment and virtual infusion rate
    # VIR (U/h) leaving it.
    d/dt(depot_kpd) <- -kel * depot_kpd
    dr <- kel * depot_kpd

    # Eq. 6: kill coefficient COEF.
    coef <- emax * dr / (edk50 + dr)

    # Eq. 7 as printed: W0 enters as an additive zero-order input to the
    # tumor-volume derivative, and the volume starts from 0 at tumor-cell
    # inoculation (t = 0). The Simeoni growth term switches from exponential
    # (rate L0) to linear (rate L1) growth near L1 / L0 = 1285 mm^3.
    d/dt(tumor_vol) <- kin +
      tumorExpGrowth * tumor_vol /
        (1 + (tumorExpGrowth / tumorLinGrowth * tumor_vol)^pow_growth_switch)^(1 / pow_growth_switch) -
      kkill * coef * tumor_vol
    tumor_vol(0) <- 0

    tumor_vol ~ prop(propSd)
  })
}
