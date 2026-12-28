Thuresson_2006_bde209 <- function() {
  description <- paste(
    "Toxicokinetic apparent-half-life model of decabromodiphenyl ether",
    "(BDE-209), a polybrominated diphenyl ether (PBDE) flame retardant, in",
    "human serum (Thuresson et al. 2006, Environ Health Perspect). A",
    "nonlinear mixed-effects model was fit to lipid-adjusted serum PBDE",
    "concentrations in occupationally exposed Swedish workers (electronics",
    "dismantlers and deca-BDE rubber mixers) sampled before, during and",
    "after a work-free summer vacation, together with unexposed referents",
    "(clerks, cleaners, abattoir workers, rubber millers). Each subject's",
    "serum concentration is modelled as a constant non-work-related",
    "background level plus a work-related steady-state level that, once",
    "work-related exposure stops at the start of vacation (t = 0), relaxes",
    "mono-exponentially toward the background:",
    "Cserum = Cbackground + Cwork * exp(-ln(2) * t / t_half) (Equation 1).",
    "The apparent serum half-life of BDE-209 is 15 days (95% CI 11-18). The",
    "typical work-related level carried here is that of the rubber mixers",
    "(the group with the richest BDE-209 time course, Figure 2); the",
    "electronics-dismantler level and the full nona-, octa- and hepta-BDE",
    "congener panel (apparent half-lives 18-94 days) are reproduced in the",
    "vignette. Environmental contaminant, not a therapeutic drug; no dosing",
    "events (the model is an initial-condition decay)."
  )
  reference <- paste(
    "Thuresson K, Hoglund P, Hagmar L, Sjodin A, Bergman A, Jakobsson K.",
    "Apparent half-lives of hepta- to decabrominated diphenyl ethers in",
    "human serum as determined in occupationally exposed workers. Environ",
    "Health Perspect. 2006;114(2):176-181. doi:10.1289/ehp.8350."
  )
  vignette <- "Thuresson_2006_bde209"

  units <- list(
    time = "day",
    dosing = "pmol/g lipid",
    concentration = "pmol/g lipid"
  )

  # Single lipid-adjusted serum BDE-209 concentration state that relaxes
  # toward the non-work-related background; not a canonical PK compartment.
  paper_specific_compartments <- c("serum")
  paper_specific_parameters <- c("lrwork")

  compartmentData <- list(
    serum = list(
      analyte = "BDE-209 (decabromodiphenyl ether)",
      units = "pmol/g lipid",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 68L,
    n_studies = 1L,
    age_range = "24-61 years",
    sex_female_pct = NA_real_,
    disease_state = paste(
      "occupationally PBDE-exposed workers (electronics dismantlers, deca-BDE",
      "rubber mixers) plus unexposed referents (clerks, cleaners, abattoir",
      "workers, rubber millers)"
    ),
    dose_range = "environmental and occupational PBDE exposure (no administered dose)",
    regions = "Sweden",
    notes = paste(
      "107 observations in 68 individuals were available for BDE-209 (and",
      "BDE-183). The decay was informed by four electronics dismantlers and",
      "four rubber mixers each sampled 2-7 times across a 28-43 day vacation",
      "(Table 2); referent groups (clerks, cleaners, abattoir workers, rubber",
      "millers) anchored the non-work-related background. Serum PBDEs were",
      "measured by GC-MS (ECNI) and expressed per gram of serum lipid. Values",
      "below the limit of quantification were set to LOQ/2. Fit in NONMEM",
      "(version 5)."
    )
  )

  ini({
    lkel <- log(log(2) / 15)
    label("Apparent first-order elimination rate constant of serum BDE-209 (1/day)") # Table 3, BDE-209: t_half = 15 days (SE 1.7; 95% CI 11-18); kel = ln(2)/15

    lrbase <- log(0.86)
    label("Non-work-related (background) lipid-adjusted serum BDE-209 level, all groups (pmol/g)") # Table 3, BDE-209 'Baseline (all)' Est = 0.86 (SE 0.18; CV 150%)

    lrwork <- log(70)
    label("Work-related lipid-adjusted serum BDE-209 level at vacation start, rubber mixers (pmol/g)") # Table 3, BDE-209 'Addition rubber mixers' Est = 70 (SE 22; CV 73%). Electronics-dismantler level = 1.6 (SE 0.86; CV 87%)

    # IIV reported in Table 3 as a coefficient of variation (CV%); encoded as
    # log-normal, omega^2 = log(1 + CV^2).
    etalrbase ~ 1.1787 # Table 3, BDE-209 Baseline CV 150%: log(1 + 1.50^2) = 1.1787
    etalrwork ~ 0.4273 # Table 3, BDE-209 Addition rubber mixers CV 73%: log(1 + 0.73^2) = 0.4273

    propSd <- 0.3
    label("Proportional residual error; not reported, placeholder for simulation (fraction)") # Table 3 tabulates no separate residual-error estimate; value assumed for VPC only
  })

  model({
    kel <- exp(lkel)
    rbase <- exp(lrbase + etalrbase)
    rwork <- exp(lrwork + etalrwork)

    # Serum BDE-209 relaxes toward the non-work-related background rbase at
    # rate kel; at vacation start (t = 0) the work-related exposure adds rwork
    # on top of rbase. Closed-form solution reproduces Equation 1:
    # serum(t) = rbase + rwork * exp(-kel * t).
    serum(0) <- rbase + rwork
    d/dt(serum) <- -kel * (serum - rbase)

    Cc <- serum
    Cc ~ prop(propSd)
  })
}
