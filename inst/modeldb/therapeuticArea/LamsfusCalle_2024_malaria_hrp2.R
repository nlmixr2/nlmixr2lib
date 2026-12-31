LamsfusCalle_2024_malaria_hrp2 <- function() {
  description <- paste(
    "Two-compartment first-order elimination model for Plasmodium",
    "falciparum histidine-rich protein 2 (HRP2) in capillary whole blood",
    "after artesunate/amodiaquine treatment of uncomplicated malaria in",
    "Gabonese children and young adults (Lamsfus Calle 2024). The rate",
    "constants kel, k12 and k21 were derived by the authors from a",
    "method-of-residuals (curve-stripping) biexponential fit; HRP2 is in",
    "ELISA arbitrary units (AU) with an implicit unit volume, so the",
    "post-treatment HRP2 level enters as a bolus into central. Typical",
    "values only: the paper reports no between-subject or residual",
    "variability. Transfer is routed through q / vp with vc = 1 so a",
    "default rxSolve() keeps the peripheral compartment.",
    sep = " "
  )
  reference <- paste(
    "Lamsfus Calle C, Schaumburg F, Rieck T, Nkoma Mouima AM,",
    "Martinez de Salazar P, Breil S, Behringer J, Kremsner PG,",
    "Mordmuller B, Fendel R. Slow clearance of histidine-rich protein-2",
    "in Gabonese with uncomplicated malaria. Microbiol Spectr.",
    "2024;12(10):e00994-24. doi:10.1128/spectrum.00994-24.",
    sep = " "
  )
  vignette <- "LamsfusCalle_2024_malaria_hrp2"
  # HRP2 was quantified by sandwich ELISA in haemolysed whole blood and
  # expressed as arbitrary units relative to an undiluted P. falciparum
  # culture standard (Methods, 'HRP2 enzyme-linked immunosorbent assay').
  # No volume is defined, so central holds the whole-blood HRP2 level itself.
  units <- list(
    time = "day",
    dosing = "AU (HRP2 level at the start of the decay, entered as a bolus into central; unit volume)",
    concentration = "AU"
  )
  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "Plasmodium falciparum histidine-rich protein 2 (HRP2)",
      units = "AU",
      specimen = "whole blood",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "Plasmodium falciparum histidine-rich protein 2 (HRP2)",
      units = "AU",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 9L,
    n_studies = 1L,
    age_range = "6 months to 25 years eligible; enrolled cohort (n = 27) mean 8 (SD 5) years, median 7 (range 1-23) years",
    weight_range = "Enrolled cohort (n = 27) mean 28 (SD 18) kg, median 21 (range 8-68) kg",
    sex_female_pct = 70,
    disease_state = "Uncomplicated Plasmodium falciparum mono-infection malaria treated with a 3-day oral course of artesunate/amodiaquine (days 0, 1 and 2)",
    dose_range = "Artesunate/amodiaquine (Coarsucam) dosed by age or weight once daily on days 0, 1 and 2; HRP2 sampled on days 0, 1, 2, 3, 5, 7, 12, 17, 22 and 28",
    regions = "Gabon (Lambarene region), January-March 2009",
    baseline_hrp2 = "2.48 AU (95% CI 1.38-4.44) at inclusion, all participants",
    notes = paste(
      "Observational cohort of 27 enrolled participants (Supplemental",
      "Table 2 demographics). The two-compartment analysis used the 9",
      "participants with no post-treatment gametocytes, no",
      "recrudescence or reinfection and HRP2 above the ELISA lower limit",
      "of detection (0.01 AU) beyond day 7 (Results 'Half-life HRP2',",
      "Fig. 3, Fig. S5). Demographics are reported for the 27 only."
    )
  )

  ini({
    # Results, 'Half-life HRP2' paragraph: 'The resulting constant values are
    # kel 0.23 days-1 (5.46 hours-1), k12 0.17 days-1 (4.12 hours-1), and k21
    # 0.22 days-1 (5.27 hours-1).' The per-day values are used; the
    # 'hours-1' figures are the per-day values multiplied by 24 (an error in
    # the paper; see the vignette).
    lkel <- log(0.23); label("Elimination rate constant of HRP2 from the central compartment (1/day)") # Results 'Half-life HRP2': kel 0.23 days-1
    lk12 <- log(0.17); label("Central-to-peripheral transfer rate constant (1/day)") # Results 'Half-life HRP2': k12 0.17 days-1
    lk21 <- log(0.22); label("Peripheral-to-central transfer rate constant (1/day)") # Results 'Half-life HRP2': k21 0.22 days-1
  })
  model({
    # The rate constants are derived from the biexponential by Eqs. 4-6
    # (k21 = (A*beta + B*alpha)/(A + B); kel = alpha*beta/k21;
    # k12 = alpha + beta - k21 - kel). There is no volume: vc = 1 makes the
    # transfer flow numerically equal to k12 and keeps Cc in AU.
    vc <- 1
    kout <- exp(lkel)
    kcp <- exp(lk12)
    kpc <- exp(lk21)
    q <- kcp * vc
    vp <- q / kpc

    kel <- kout
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
  })
}
