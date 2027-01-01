Theodore_2026_10E8iMab_viralLoad <- function() {
  description <- "Closed-form biphasic HIV-1 viral-load decay curve applied to viremic adults living with HIV-1 after a single 10 mg/kg IV infusion of the bispecific broadly neutralizing antibody 10E8.4/iMab: the combination-ART decay model V(t) = V0 * (A1 exp(-delta t) + A2 exp(-mu_m t) + (1 - A1 - A2) exp(-c t)) started after a 2-day lag, with first- and second-phase half-lives fixed to ART values (0.69 and 25 days), free-virus clearance fixed at 23/day, and only the composite infection parameter K fitted per participant. Not exposure-driven: it assumes full antiviral effect and describes the decline up to rebound only (Theodore 2026, group H)."
  reference <- "Theodore DA, Huang Y, Mayer BT, et al. Bispecific 10E8.4/iMab broadly neutralizing antibody in people with or without HIV-1: a partially randomized phase 1 trial. Nat Med. 2026;32(7):2533-2545. doi:10.1038/s41591-026-04472-w"
  vignette <- "Theodore_2026_10E8iMab"
  paper_specific_parameters <- c("k_virus_target_composite", "log10_vl0")
  units <- list(time = "day", dosing = "mg", concentration = "log10 copies/mL")

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 3L,
    n_studies = 1L,
    age_range = "Not reported for group H separately (PLWH cohort 28-58 years; Table 1).",
    weight_range = "Not reported for group H separately (PLWH cohort 55-107 kg; Table 1).",
    sex_female_pct = 0,
    disease_state = "Viremic adults living with HIV-1 (group H: HIV-1 RNA 1,000-100,000 copies/mL, CD4+ T-cell count > 350 cells/mm^3), not starting or changing ART for 6 weeks after the infusion.",
    dose_range = "Single 60-min IV infusion of 10E8.4/iMab 10 mg/kg.",
    regions = "United States.",
    notes = "Baseline viral load 17,600-19,600 copies/mL (4.25-4.29 log10); nadir on day 14 in all three participants (209-389 copies/mL); rebound between days 14 and 21 (Results 'Antiviral activity'; Extended Data Table 3). The curve was fitted to each participant separately by non-linear least squares (R nls, Golub-Pereyra), so there is no population variance; the typical values here are the medians of the three per-participant estimates."
  )

  ini({
    # Extended Data Table 3, median row of the three per-participant fits.
    log10_vl0 <- 4.38; label("Viral load at the start of antiviral activity (day 2), V0 (log10 copies/mL)") # Extended Data Table 3 'Model V0' median = 4.38 (participants 4.01, 4.50, 4.38); Methods: the day-2 measurement is used as V0
    k_virus_target_composite <- 22.58; label("Composite virus-target-cell interaction parameter K (1/day)") # Extended Data Table 3 'Model parameter K' median = 22.58 (participants 22.14, 22.65, 22.58)

    # Methods 'VL analysis': constants fixed to combination-ART values.
    kdeath_infected <- fixed(log(2) / 0.69); label("Death rate of productively infected peripheral target cells, delta (1/day)") # Methods: first-phase half-life log(2)/delta = 0.69 days
    kdeath_infected_long_lived <- fixed(log(2) / 25); label("Death rate of long-lived infected cells, mu_M (1/day)") # Methods: second-phase half-life 25 days
    cl_virus <- fixed(23); label("Clearance rate of free plasma virus, c (1/day)") # Methods: c = 23 per day (ref 44)
    tlag_vl <- fixed(2); label("Lag before the onset of antiviral activity (day)") # Methods: 2-day lag period

    # The least-squares residual is not reported.
    addSd <- fixed(0); label("Additive residual error on log10 viral load; not reported (log10 copies/mL)")
  })
  model({
    # Methods 'VL analysis': A1 = K / (c - delta), A2 = (c - K) / (c - mu_M).
    a1 <- k_virus_target_composite / (cl_virus - kdeath_infected)
    a2 <- (cl_virus - k_virus_target_composite) / (cl_virus - kdeath_infected_long_lived)

    # Time since the start of antiviral activity; the curve is defined from the
    # end of the lag (the model starts at day 2) and is held at V0 before it.
    tau <- 0
    if (time > tlag_vl) {
      tau <- time - tlag_vl
    }
    vl_ratio <- a1 * exp(-kdeath_infected * tau) + a2 * exp(-kdeath_infected_long_lived * tau) + (1 - a1 - a2) * exp(-cl_virus * tau)
    log10_viral_load <- log10_vl0 + log10(vl_ratio)

    log10_viral_load ~ add(addSd)
  })
}
