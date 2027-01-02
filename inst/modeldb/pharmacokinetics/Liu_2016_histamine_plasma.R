Liu_2016_histamine_plasma <- function() {
  description <- paste(
    "Population PK model of plasma histamine after subcutaneous injection,",
    "fitted by Liu 2016 to digitized literature data (Middleton 1 mg; Li 0.5",
    "and 1 mg) to validate the local-partitioning structure of the companion",
    "HILD PK/PD model modellib('Liu_2016_histamine'). Histamine is absorbed",
    "first-order from the injection depot into a local subcutaneous",
    "compartment (transit1) and partitions into plasma (central) at the rate",
    "CLpar/V1 carried over from the local model, where it is eliminated. The",
    "absorption rate ka and the partitioning rate are fixed to the local-model",
    "values; plasma clearance CL/F and volume V2/F are estimated.",
    sep = " "
  )
  reference <- paste(
    "Liu T, Gobburu JVS, Becker ML, Pearce RE, Leeder JS, Ganguly S, Abdel-Rahman SM.",
    "Population pharmacokinetic/pharmacodynamic modeling of histamine response",
    "measured by histamine iontophoresis laser Doppler.",
    "J Pharmacokinet Pharmacodyn. 2016;43(5):469-479.",
    "doi:10.1007/s10928-016-9478-9.",
    "Plasma-PK validation model, Table 3 and supplemental figures 3B / 4;",
    "see modellib('Liu_2016_histamine').",
    sep = " "
  )
  vignette <- "Liu_2016_histamine"
  # Dosing is carried in ug so that central / vc is directly ug/L, matching the
  # paper's plasma histamine concentrations and additive residual (Table 3);
  # the subcutaneous doses of 0.5 and 1 mg are 500 and 1000 ug.
  units <- list(time = "min", dosing = "ug", concentration = "ug/L")

  compartmentData <- list(
    depot = list(analyte = "histamine", units = "ug", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "histamine", units = "ug", specimen = "tissue", verified = TRUE),
    central = list(analyte = "histamine", units = "ug", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 2L,
    disease_state = "Not applicable (digitized averaged plasma histamine profiles from published subcutaneous-injection studies)",
    dose_range = "0.5-1 mg histamine (500-1000 ug), subcutaneous injection",
    notes = paste(
      "Fitted to averaged plasma histamine concentrations digitized from",
      "Middleton et al. (1 mg) and Li et al. (0.5 mg, 1 mg) subcutaneous-dose",
      "studies (Liu 2016 Discussion; Figure 4). ka, the partitioning rate and",
      "the local volume are fixed to the companion HILD local-model values;",
      "CL/F and V2/F are estimated (Table 3)."
    )
  )

  ini({
    # Plasma-PK validation model, Liu 2016 Table 3.
    lka <- fixed(log(0.094))
    label("Absorption rate constant ka from injection depot into the local compartment (1/min)") # Table 3: ka 0.094 fixed (from the local model)
    lk_transit1_central <- fixed(log(0.0006 / 0.006))
    label("Partitioning rate constant from the local subcutaneous compartment into plasma, = CLpar/F / (V1/F) (1/min)") # Table 3: CLpar/F 0.0006 fixed and V1/F 0.006 fixed; Discussion gives CLpar/V1 = 0.1/min
    lcl <- log(5.09)
    label("Apparent plasma clearance CL/F (L/min)") # Table 3: CL/F 5.09 (95% CI 2.96-76.2)
    lvc <- log(50.5)
    label("Apparent plasma volume of distribution V2/F (L)") # Table 3: V2/F 50.5 (95% CI 24.8-7.23 as printed)

    # Exponential BSV (variances of the log-normal etas). The partitioning-rate
    # BSV is the CLpar/F BSV because V1/F is fixed, so var(log(ktr)) =
    # var(log(CLpar/F)).
    etalcl ~ 0.124 # Table 3: 'omega2 - CL/F' 0.124 (RSE 64.3%)
    etalvc ~ 0.306 # Table 3: 'omega2 - V2/F' 0.306 (RSE 34.3%)
    etalk_transit1_central ~ 0.488 # Table 3: 'omega2 - CLpar/F' 0.488 (RSE 42.4%); V1/F fixed, so this is the ktr BSV

    # Additive residual error; sigma2 = 0.98 (ug/L)^2 is a variance, so the SD
    # is sqrt(0.98) = 0.99 ug/L.
    addSd <- sqrt(0.98)
    label("Additive residual error on plasma histamine concentration (ug/L)") # Table 3: 'sigma2 (additive, ug/L)' 0.98 (RSE 41.2%); SD = sqrt(0.98)
  })

  model({
    ka <- exp(lka)
    k_transit1_central <- exp(lk_transit1_central + etalk_transit1_central)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(transit1) <- ka * depot - k_transit1_central * transit1
    d/dt(central) <- k_transit1_central * transit1 - kel * central

    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
