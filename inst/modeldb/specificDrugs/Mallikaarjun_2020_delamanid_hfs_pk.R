Mallikaarjun_2020_delamanid_hfs_pk <- function() {
  description <- paste(
    "In vitro (hollow fiber system model of tuberculosis, HFS-TB). One-",
    "compartment model of delamanid concentrations in the hollow-fiber central",
    "compartment (Mallikaarjun 2020 supplement section 3.1): first-order",
    "elimination with rate constant kel = 0.023 1/h (half-life 31 h) and",
    "volume 5.40 L, the drug infused over 4 h once daily (dose the central",
    "compartment with dur = 4 h). The hollow-fiber system was run to mimic the",
    "human plasma Cmax at 4 h and the 30-38 h human half-life; it is a device",
    "model, not a patient PK model. Its AUC0-24 on day 7 is the exposure",
    "that drives the hollow-fiber exposure-response models",
    "Mallikaarjun_2020_delamanid_hfs_logphase and",
    "Mallikaarjun_2020_delamanid_hfs_ph58. Typical values only: the paper",
    "reports the mean and SD of the per-system estimates and no residual",
    "error, so there are no etas and propSd is fixed at 0."
  )
  reference <- paste(
    "Mallikaarjun S, Chapagain ML, Sasaki T, Hariguchi N, Deshpande D,",
    "Srivastava S, Berg A, Hirota K, Inoue Y, Matsumoto M, Hafkin J,",
    "Geiter L, Wang X, Gumbo T, Liu Y. Cumulative fraction of response for",
    "once- and twice-daily delamanid in patients with pulmonary",
    "multidrug-resistant tuberculosis. Antimicrob Agents Chemother.",
    "2020;65(1):e01207-20. doi:10.1128/AAC.01207-20.",
    "PMCID: PMC7927872. Parameters from supplemental material section 3.1",
    "(HFS-TB pharmacokinetics); infusion design from Methods (log-phase-growth",
    "study)."
  )
  vignette <- "Mallikaarjun_2020_delamanid"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )

  compartmentData <- list(
    central = list(analyte = "delamanid", units = "mg", specimen = "culture medium", verified = TRUE)
  )

  population <- list(
    species = "in vitro (hollow fiber system model of tuberculosis, HFS-TB)",
    n_studies = 2L,
    system = paste(
      "Polysulfone hollow-fiber cartridges (FiberCell Systems) with Middlebrook",
      "7H9 broth plus 0.1% Tween 80 and 10% bovine serum albumin. Each daily",
      "dose was prepared in 2 mL and infused over 4 h by syringe pump into the",
      "central compartment for 28 days. Central-compartment samples were drawn",
      "15 min before the day-28 dose and 2, 4, 12, 20, 24, 48 and 72 h after the",
      "start of the last infusion, and assayed by UPLC-MS/MS."
    ),
    dose_range = paste(
      "Infusion rates were set so that the steady-state AUC0-24 hit targets",
      "of 0.076-19.5 mg*h/L (log-phase-growth study, Table S3) and",
      "1.22-78 mg*h/L (pH 5.8 study, Table S4), with peaks at a Cmax/AUC0-24",
      "ratio of 0.051. The daily doses printed in Tables S3 and S4",
      "(8.736-8960 mg) are human-equivalent doses, not the amounts infused",
      "into the hollow-fiber system."
    ),
    notes = paste(
      "Per-system estimates across both hollow-fiber studies, mean +/- SD:",
      "kel 0.023 +/- 0.001 1/h, half-life 31 +/- 1.1 h, CL 0.12 +/- 0.006 L/h",
      "(calculated), V 5.40 +/- 0.001 L, Tmax 4 h. Observed versus predicted",
      "concentrations had slope 0.998 +/- 0.002 (r^2 0.999, Figure S3). The",
      "number of systems behind the means is not stated."
    )
  )

  ini({
    lkel <- log(0.023)
    label("Elimination rate constant kel (1/h)") # Supplement section 3.1: 'The primary PK parameter, Kel, was a mean +/- standard deviation of 0.023 +/- 0.001 hr-1, or a half-life of 31 +/- 1.1 hours'
    lvc <- log(5.40)
    label("Central-compartment volume V (L)") # Supplement section 3.1: 'volume of distribution of 5.40 +/- 0.001 L'

    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)") # Supplement section 3.1 and Figure S3 report the observed-versus-predicted slope and r^2 only
  })

  model({
    kel <- exp(lkel)
    vc <- exp(lvc)

    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
