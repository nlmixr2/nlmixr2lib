Erameh_2026_lassa_ct_gpc <- function() {
  description <- "Linear mixed-effects model of the Lassa virus GPC-gene RT-PCR cycle threshold (Ct) over time in hospitalised Nigerian adults with mild-to-moderate Lassa fever treated with oral favipiravir or intravenous ribavirin (SAFARI phase 2 trial): Ct rises linearly from its value at study inclusion, Ct = Ct0 + alpha * t, with a slower rise on favipiravir than on ribavirin, correlated normally distributed (proportional) inter-individual variability on Ct0 and alpha, and proportional residual error. Ct above 45 cycles (negative RT-PCR) was handled with the M3 method"
  reference <- "Erameh C, Okwaraeke K, Kleist C, Edeawe O, et al. Favipiravir for Lassa fever: an open-label, randomized controlled phase 2 trial. Nat Med. 2026;32(7):2522-2532. doi:10.1038/s41591-026-04402-w"
  vignette <- "Erameh_2026_lassa_fever"
  units <- list(
    time = "h",
    dosing = "n/a (no drug input; the treatment arm enters through TRT_FAVIPIRAVIR)",
    concentration = "cycles (the observable `pcr_ct` is the GPC-gene RT-PCR cycle threshold)"
  )

  covariateData <- list(
    TRT_FAVIPIRAVIR = list(
      description = "Randomised treatment arm: 1 = oral favipiravir, 0 = intravenous ribavirin (standard of care)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ribavirin)",
      notes = "Selects the typical Ct slope: Extended Data Table 4 prints alpha separately for ribavirin (0.0714 1/h) and favipiravir (0.0467 1/h). Constant within a subject.",
      source_name = "study drug (favipiravir or ribavirin)"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      notes = "Tested on Ct0 and alpha (prespecified in the statistical analysis plan) but not retained."
    ),
    STUDY_SITE = list(
      description = "Study site (Irrua Specialist Teaching Hospital or Federal Medical Center Owo)",
      units = "(categorical)",
      type = "categorical",
      notes = "Tested on Ct0 and alpha but not retained."
    ),
    AUC = list(
      description = "Individual drug AUC from the population PK models",
      units = "mg*h/L",
      type = "continuous",
      notes = "Tested as a continuous covariate on alpha together with Cmax and CL/F but not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 40L,
    n_studies = 1L,
    age_range = "20-70 years (median 40 favipiravir, 36 ribavirin)",
    weight_range = "median 63 kg (favipiravir) and 64 kg (ribavirin)",
    sex_female_pct = 46.3,
    race_ethnicity = "100% Black/African",
    disease_state = "Hospitalised adults with mild-to-moderate RT-PCR-confirmed Lassa fever",
    dose_range = "Favipiravir 2400/2400/1200 mg on day 1 then 1200 mg twice daily on days 2-10 (oral); ribavirin Irrua regimen 100 mg/kg day 1, 25 mg/kg days 2-7, 12.5 mg/kg days 8-10 (intravenous)",
    regions = "Nigeria (Irrua Specialist Teaching Hospital, Edo; Federal Medical Center Owo, Ondo)",
    notes = "SAFARI open-label randomised phase 2 trial (NCT04907682); per-protocol population of 40 participants (20 per arm). LASV RT-PCR Ct measured before treatment and every other day during the 10-day course. Median baseline GPC Ct 34.4 (ribavirin) and 34.9 (favipiravir); median rise over the study 9.4 and 8.9 cycles (Table 4). Fitted in NONMEM 7.5 with the M3 method for Ct above the 45-cycle upper limit (negative RT-PCR)."
  )

  ini({
    rbase <- 34.5
    label("Typical Ct at study inclusion, Ct0, in PCR cycles (unitless)") # Extended Data Table 4 GPC gene 'Theta Ct0' = 34.5 (95% CI 33.5-35.6)
    slope <- 0.0714
    label("Typical rise of Ct per hour on ribavirin, alpha, in PCR cycles per hour (1/h)") # Extended Data Table 4 GPC gene 'Theta alpha, ribavirin' = 0.0714 1/h (95% CI 0.0496-0.1047)
    cov_trt_favipiravir_slope <- 0.0467 / 0.0714 - 1
    label("Fractional change in alpha on favipiravir vs ribavirin (unitless)") # Extended Data Table 4 GPC gene 'Theta alpha, favipiravir' = 0.0467 1/h (95% CI 0.0346-0.0597); effect = 0.0467/0.0714 - 1 = -0.346

    # Normally distributed IIV reported as omega = sqrt(omega^2) in %CV
    # (Extended Data Table 4 footnote), i.e. a proportional normal eta,
    # Ct0_i = Ct0 * (1 + eta): variance = (CV/100)^2.
    etarbase + etaslope ~ c(
      0.084^2,
      0.0134, 0.359^2
    ) # Extended Data Table 4 GPC gene 'omega IIV Ct0' = 8.4 %CV, 'omega IIV alpha' = 35.9 %CV, 'omega IIV Ct0, alpha' covariance = 0.0134 (44 %CV, i.e. correlation 0.44)

    propSd_pcr_ct <- 0.090
    label("Proportional residual error on Ct (fraction)") # Extended Data Table 4 GPC gene 'sigma proportional' = 9.0 %CV (95% CI 7.9-10.1)
  })

  model({
    # Methods (Statistical analysis): Ct = Ct0 + alpha * t, t in hours since
    # study inclusion; normal IIV on both parameters.
    rbase_i <- rbase * (1 + etarbase)
    slope_i <- slope * (1 + cov_trt_favipiravir_slope * TRT_FAVIPIRAVIR) * (1 + etaslope)
    pcr_ct <- rbase_i + slope_i * t
    pcr_ct ~ prop(propSd_pcr_ct)
  })
}
