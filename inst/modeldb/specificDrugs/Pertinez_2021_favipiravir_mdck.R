Pertinez_2021_favipiravir_mdck <- function() {
  description <- paste(
    "In vitro (MDCK cell line). Empirical model of intracellular favipiravir",
    "ribofuranosyl-5'-triphosphate (FAVI-RTP, uM) in Madin-Darby canine",
    "kidney cell monolayers incubated with favipiravir (Pertinez 2021,",
    "fitted to the data of Smee et al.). FAVI-RTP is formed at kin x the",
    "applied medium favipiravir concentration (a covariate, uM, set to 0",
    "after the 24 h medium wash/replace) and eliminated first-order (kout).",
    "kin declines log-linearly with the medium concentration (kin = 0.088 -",
    "0.012 x ln(C)), the relationship carried into the paper's in vivo",
    "simulations, and kout is the mean of the four per-concentration fits",
    "(0.108 1/h). The per-concentration kin and kout estimates of Table 2 can",
    "be reproduced by overriding lkmet_favipiravirtp, setting",
    "cov_logc_kmet_favipiravirtp to 0 and overriding lkel_favipiravirtp."
  )
  reference <- paste(
    "Pertinez H, Rajoli RKR, Khoo SH, Owen A (2021). Pharmacokinetic",
    "modelling to estimate intracellular favipiravir",
    "ribofuranosyl-5'-triphosphate exposure to support posology for",
    "SARS-CoV-2. J Antimicrob Chemother 76(8):2121.",
    "doi:10.1093/jac/dkab135."
  )
  vignette <- "Pertinez_2021_favipiravir"
  units <- list(time = "h", dosing = "none (driven by the medium-concentration covariate)", concentration = "uM")

  compartmentData <- list(
    cells_favipiravirtp = list(
      analyte = "favipiravir ribofuranosyl-5'-triphosphate (FAVI-RTP)",
      units = "uM",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONC_FAVIPIRAVIR_UM = list(
      description = "Favipiravir concentration in the incubation medium, taken to equal the free concentration",
      units = "uM",
      type = "continuous",
      notes = paste(
        "Time-varying: the nominal medium concentration (32, 100, 320 or",
        "1000 uM in Smee et al.) from time 0 until the 24 h medium",
        "wash/replace, then 0 (blank medium). The medium concentration is",
        "treated as constant during incubation because well under 1 percent",
        "of the favipiravir is converted (Methods).",
        "Reference as the source reports it: n/a; kin is referenced to 1 uM (ln(1) = 0)."
      ),
      source_name = "[favipiravir]media"
    )
  )

  population <- list(
    species = "in vitro (MDCK cell line)",
    n_studies = 1L,
    disease_state = "Uninfected confluent Madin-Darby canine kidney (MDCK) cell monolayers in T-25 flasks, medium with 10 percent FBS",
    dose_range = "Favipiravir 32, 100, 320 or 1000 uM in the medium for 24 h, then favipiravir-free medium to 36 h",
    notes = paste(
      "Data digitised by Pertinez 2021 from Smee et al. (one time course",
      "per medium concentration). FAVI-RTP in pmol per 10^6 cells was",
      "converted to uM with an MDCK cell volume of 2.08 pL (Bitterman and",
      "Goss). Fitted with lsqnonlin (pracma) in R 4.0.3."
    )
  )

  ini({
    lkmet_favipiravirtp <- log(0.088); label("kin at a medium favipiravir concentration of 1 uM (1/h)") # Figure 3 annotation 'Intercept (at 1uM) = 0.088'; Eq 6 kin_intercept
    cov_logc_kmet_favipiravirtp <- -0.012; label("Change in kin per unit ln(medium favipiravir, uM) (1/h)") # Figure 3 annotation 'Slope = -0.012'; Eq 6 kin_slope
    lkel_favipiravirtp <- log(0.108); label("Intracellular FAVI-RTP elimination rate constant kout (1/h)") # Results: mean of the four Table 2 kout estimates = 0.108 1/h

    # Least-squares fit (lsqnonlin) with no reported residual magnitude
    addSd <- fixed(0); label("Additive residual error on intracellular FAVI-RTP; not reported (uM)") # Methods: lsqnonlin non-linear regression; residual not reported
  })

  model({
    kel_favipiravirtp <- exp(lkel_favipiravirtp)

    # Eq 6: kin = ln([favipiravir]media) x kin_slope + kin_intercept. The
    # guard covers the blank medium after the 24 h wash/replace, where the
    # formation flux is 0.
    if (CONC_FAVIPIRAVIR_UM > 0) {
      kmet_favipiravirtp <- exp(lkmet_favipiravirtp) + cov_logc_kmet_favipiravirtp * log(CONC_FAVIPIRAVIR_UM)
      rtp_formation <- kmet_favipiravirtp * CONC_FAVIPIRAVIR_UM
    } else {
      kmet_favipiravirtp <- exp(lkmet_favipiravirtp)
      rtp_formation <- 0
    }

    # Eq 1: intracellular FAVI-RTP (uM), zero at time 0
    d/dt(cells_favipiravirtp) <- rtp_formation - kel_favipiravirtp * cells_favipiravirtp
    Ccells_favipiravirtp <- cells_favipiravirtp

    Ccells_favipiravirtp ~ add(addSd)
  })
}
