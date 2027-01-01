Kang_2021_botulinumToxinA_mouse_control <- function() {
  description <- paste(
    "Preclinical (mouse, male C57BL/6 bearing subcutaneous syngeneic B16-F10",
    "melanoma). Untreated tumor-growth model of the vehicle-control group of",
    "the botulinum neurotoxin type A1 (BoNT/A1) K-PD study: a modified Simeoni",
    "exponential-then-linear tumor growth model with a zero-order tumor-volume",
    "input. Its growth rates were fixed in the BoNT/A1-treated-group fit",
    "(Kang_2021_botulinumToxinA_mouse), and the paper uses it as the",
    "untreated reference for tumor growth inhibition. Time in hours from",
    "tumor-cell inoculation, tumor volume in mm^3; no drug input."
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

  covariateData <- list()

  compartmentData <- list(
    tumor_vol = list(
      analyte = "B16-F10 melanoma tumor volume",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (male C57BL/6, syngeneic B16-F10 melanoma)",
    n_subjects = 7L,
    n_studies = 1L,
    age_range = "6 weeks at purchase",
    sex_female_pct = 0,
    disease_state = paste(
      "subcutaneous syngeneic B16-F10 melanoma in the right flank (about 5 x",
      "10^5 cells implanted at 0 h); mice with tumor volumes above 25 mm^3 at",
      "192 h were randomised"
    ),
    dose_range = "vehicle only (single intratumoral vehicle injection at 192 h)",
    regions = "Republic of Korea (preclinical)",
    notes = paste(
      "Kang 2021 Table 1, group G1: 7 vehicle-treated mice with tumor volume",
      "(caliper, length x width^2 / 2) at 192, 264, 336 and 432 h. Table 3",
      "'Vehicle group' rows. Results: the coefficient of variation of the",
      "observed vehicle tumor volumes at the last measurement was about 47%."
    )
  )

  ini({
    # Kang 2021 Table 3, 'Vehicle group' rows.
    ltumor_exp_growth <- log(0.013); label("Exponential tumor growth rate L0 (1/h)") # Table 3 vehicle: L0 = 0.013 h-1 (RSE 8.9%)
    ltumor_lin_growth <- log(16.7); label("Linear tumor growth rate L1; Table 3 prints the unit as h-1 (mm^3/h)") # Table 3 vehicle: L1 = 16.7 (RSE 15.6%)
    pow_growth_switch <- fixed(20); label("Switch sharpness between exponential and linear growth psi (unitless)") # not printed in Kang 2021; Simeoni 2004 fixes psi = 20
    lkin <- log(0.0736); label("Zero-order tumor-volume input W0; Table 3 prints the unit as mm3 (mm^3/h)") # Table 3 vehicle: W0 = 0.0736 mm3 (RSE 14.9%); additive term of Eq. 7

    # IIV: Table 3 reports CV%; variance = log(1 + CV^2).
    etaltumor_exp_growth ~ 0.0180609 # Table 3 vehicle: IIV L0 = 13.5% (RSE 21.9%)

    propSd <- 0.285; label("Proportional residual error on tumor volume (fraction)") # Table 3 vehicle: Proportional error = 0.285 (RSE 8.9%)
  })

  model({
    tumorExpGrowth <- exp(ltumor_exp_growth + etaltumor_exp_growth)
    tumorLinGrowth <- exp(ltumor_lin_growth)
    kin <- exp(lkin)

    # Kang 2021 Eq. 7 without the drug term (the vehicle arm of Figure 1C):
    # W0 enters as an additive zero-order input to the tumor-volume
    # derivative, and the volume starts from 0 at tumor-cell inoculation
    # (t = 0).
    d/dt(tumor_vol) <- kin +
      tumorExpGrowth * tumor_vol /
        (1 + (tumorExpGrowth / tumorLinGrowth * tumor_vol)^pow_growth_switch)^(1 / pow_growth_switch)
    tumor_vol(0) <- 0

    tumor_vol ~ prop(propSd)
  })
}
