Beaulieu_2024_tixagevimab_cilgavimab <- function() {
  description <- paste(
    "Joint mechanistic population model of serum neutralizing-antibody",
    "activity (ED50) and SARS-CoV-2 nasopharyngeal viral dynamics for",
    "tixagevimab plus cilgavimab (Evusheld, AZD7442; 600 mg single IV",
    "infusion) in 199 hospitalized COVID-19 patients from the randomized",
    "DisCoVeRy trial (NCT04315948; Beaulieu et al. 2024). Endogenous serum",
    "neutralization activity follows an adapted sigmoid Gompertz curve from",
    "the time of infection (t = 0; incubation period fixed at 5 days), with",
    "maximal endogenous ED50 shifted upward by prior SARS-CoV-2 vaccination",
    "(SARS_VACCINE_GE1DOSE: 6272 vs 1501). Evusheld administration enters",
    "through the time-varying active-treatment indicator ON_TREATMENT as an",
    "immediate additive step D in serum ED50 (5956 for Pre-Omicron, 263 for",
    "Omicron BA.1, and 4325 for Omicron BA.2/5 via SARS_VARIANT_OMICRON_BA1",
    "and SARS_VARIANT_OMICRON_BA2), assuming no pharmacological delay or",
    "antibody decay over the acute infection window. Viral dynamics follow",
    "an 8-ODE target-cell-limited model with eclipse phase, interferon-",
    "mediated refractory cells, infectious and non-infectious free virions,",
    "and reversible virus-antibody complexes (bound infectious and non-",
    "infectious virions cleared at rate gamma = 30/day); total normalized",
    "viral load is observed as log10(f * (Vi + Vni + CBi + CBni)) in log10",
    "RNA copies/10^4 cells alongside log10(ED50). Fitted in Monolix 2018R2",
    "(SAEM) with log-normal IIV on endogenous ED50_bar, Gompertz steepness",
    "g, inflection time tau (omega fixed at 0.10), Evusheld increment D,",
    "and basic reproductive number R0, and additive residual error on both",
    "log10 outputs.",
    sep = " "
  )
  reference <- paste(
    "Beaulieu M, Gaymard A, Massonnaud C, Peiffer-Smadja N,",
    "Bouscambert-Duchamp M, Carcelain G, Lingas G, Mentre F, Ader F,",
    "Hites M, Poignard P, Guedj J; DisCoVeRy study group. (2024).",
    "Antiviral effect of Evusheld in COVID-19 hospitalized patients infected",
    "with pre-Omicron or Omicron variants: a modelling analysis of the",
    "randomized DisCoVeRy trial. J Antimicrob Chemother 79(11):2887-2895.",
    "doi:10.1093/jac/dkae301. PMID 39236218. PMCID PMC11531825.",
    "Equations 1-2 (pp. 2888-2889), patient characteristics in Table 1,",
    "and final parameter estimates in Supplementary Table S1.",
    sep = " "
  )
  vignette <- "Beaulieu_2024_tixagevimab_cilgavimab"

  # Mechanistic viral-dynamics states not in the canonical compartment register:
  # interferon-protected refractory cells (R), eclipse-phase infected cells (I1),
  # free non-infectious virions (Vni), and antibody-bound non-infectious virions (CBni).
  paper_specific_compartments <- c("refractory", "eclipse", "virus_ni", "complex_ni")
  paper_specific_parameters <- c(
    "ld_evusheld",
    "lk_gompertz",
    "ltinflection_ed50",
    "lk_target_refractory",
    "lk_refractory_target",
    "f_virus_infectious"
  )

  units <- list(
    time = "day",
    dosing = "no dosing; Evusheld 600 mg IV (300 mg tixagevimab + 300 mg cilgavimab) enters via ON_TREATMENT step increment D in serum ED50",
    concentration = paste(
      "cells (target, refractory, eclipse, infected) and virions (virus,",
      "virus_ni, complex, complex_ni) in the nasopharyngeal tract; observed",
      "as log10_viral_load (log10 RNA copies/10^4 cells) and log10_ed50",
      "(log10 ED50)"
    )
  )

  compartmentData <- list(
    target = list(
      analyte = "uninfected susceptible nasopharyngeal epithelial target cells (T)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    refractory = list(
      analyte = "interferon-induced refractory (protected) nasopharyngeal epithelial cells (R)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "eclipse-phase (non-productive) infected epithelial cells (I1)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected epithelial cells (I2)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "free infectious SARS-CoV-2 virions (Vi)",
      units = "virions",
      specimen = "tissue",
      verified = TRUE
    ),
    virus_ni = list(
      analyte = "free non-infectious SARS-CoV-2 virions (Vni)",
      units = "virions",
      specimen = "tissue",
      verified = TRUE
    ),
    complex = list(
      analyte = "antibody-bound infectious SARS-CoV-2 virion complexes (CBi)",
      units = "virions",
      specimen = "tissue",
      verified = TRUE
    ),
    complex_ni = list(
      analyte = "antibody-bound non-infectious SARS-CoV-2 virion complexes (CBni)",
      units = "virions",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    ON_TREATMENT = list(
      description = "Active Evusheld treatment indicator: 1 = post-Evusheld administration (t > tx), 0 = placebo arm or pre-treatment (t <= tx)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo / pre-treatment)",
      notes = paste(
        "Time-varying binary switch implementing Equation 1 (Evusheld 600 mg",
        "single IV infusion: 300 mg tixagevimab + 300 mg cilgavimab within",
        "24 h of randomization). Set to 0 for all t in placebo subjects; for",
        "Evusheld-treated subjects set to 0 for t <= tx and 1 for t > tx",
        "(with rxode2 locf interpolation, switch from 0 to 1 at the treatment",
        "start time tx). Time t is days since infection (fixed 5-day",
        "incubation period; median tx = 12 days = 5 + 7 days post-symptom",
        "onset, IQR 11-14 days)."
      ),
      source_name = "t > tx (Evusheld vs placebo arm, Equation 1)"
    ),
    SARS_VACCINE_GE1DOSE = list(
      description = "SARS-CoV-2 vaccination status prior to infection: 1 = partially or fully vaccinated (>= 1 dose), 0 = unvaccinated",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (unvaccinated)",
      notes = paste(
        "Time-fixed per subject. Shifts maximal endogenous serum",
        "neutralization activity ED50_bar in Equation 1 from 1501",
        "(unvaccinated) to 6272 (partially or fully vaccinated; P < 10^-4,",
        "Wald test; Results p. 2890 and Table S1). Table S1 abbreviates the",
        "vaccinated row label as 'Fully vaccinated', whereas Table 1 and",
        "Results explicitly define the covariate as partially or fully",
        "vaccinated (45% Evusheld, 49% placebo)."
      ),
      source_name = "Fully or partially vaccinated (Table 1; Table S1 ED50{Fully vaccinated})"
    ),
    SARS_VARIANT_OMICRON_BA1 = list(
      description = "Infecting SARS-CoV-2 variant indicator for Omicron BA.1: 1 = Omicron BA.1, 0 = other variant",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-BA.1; Pre-Omicron when SARS_VARIANT_OMICRON_BA2 = 0)",
      notes = paste(
        "Time-fixed per subject; mutually exclusive with",
        "SARS_VARIANT_OMICRON_BA2 (reference (0, 0) = Pre-Omicron). Shifts",
        "Evusheld neutralization increment D from 5956 (Pre-Omicron) to 263",
        "(Omicron BA.1; Table S1 and Results p. 2890). Present in 29% of",
        "Evusheld and 22% of placebo patients (Table 1)."
      ),
      source_name = "Omicron BA.1 (Table 1; Table S1 D{Omicron BA.1})"
    ),
    SARS_VARIANT_OMICRON_BA2 = list(
      description = "Infecting SARS-CoV-2 variant indicator for Omicron BA.2/5: 1 = Omicron BA.2 or BA.5, 0 = other variant",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-BA.2/5; Pre-Omicron when SARS_VARIANT_OMICRON_BA1 = 0)",
      notes = paste(
        "Time-fixed per subject; mutually exclusive with",
        "SARS_VARIANT_OMICRON_BA1 (reference (0, 0) = Pre-Omicron). Shifts",
        "Evusheld neutralization increment D from 5956 (Pre-Omicron) to 4325",
        "(Omicron BA.2/5; Table S1 and Results p. 2890). Pools 21 Omicron",
        "BA.2 patients and 1 Omicron BA.5 patient based on equivalent in",
        "vitro neutralization (Methods p. 2888; Table 1 footnote a)."
      ),
      source_name = "Omicron BA.2/5 (Table 1; Table S1 D{Omicron BA.2})"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex indicator: 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      notes = "Screened via COSSAC (Methods p. 2889; Table 1 reports male gender 63% Evusheld, 72% placebo); not retained in the final model."
    ),
    AGE_GE65 = list(
      description = "Age >= 65 years indicator: 1 = age >= 65 years, 0 = age < 65 years",
      units = "(binary)",
      type = "binary",
      notes = "Screened via COSSAC (Methods p. 2889 writes 'age > 65 years'; Table 1 reports 'Age >= 65 years': 50% Evusheld, 58% placebo); not retained in the final model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 199L,
    n_studies = 1L,
    age_range = "Adults; 107/199 (54%) aged >= 65 years (55/109 [50%] Evusheld, 52/90 [58%] placebo)",
    weight_range = "Not reported",
    sex_female_pct = 32.7,
    race_ethnicity = "Not reported",
    disease_state = paste(
      "Hospitalized patients with SARS-CoV-2 infection (COVID-19) in the",
      "DisCoVeRy randomized phase III trial (NCT04315948); baseline WHO",
      "7-point ordinal scale 3-4 (164/199, 82%) or 5 (35/199, 18%);",
      "infected with pre-Omicron (125/199, 63%), Omicron BA.1 (52/199, 26%),",
      "Omicron BA.2 (21/199, 10.6%), or Omicron BA.5 (1/199, 0.5%)."
    ),
    dose_range = "Single IV infusion of 600 mg Evusheld (300 mg tixagevimab + 300 mg cilgavimab) within 24 h of randomization (n = 109) vs saline placebo (n = 90)",
    regions = "Europe (63 sites across France, Belgium, Norway, Luxembourg, Greece, and Portugal)",
    notes = paste(
      "Table 1 (p. 2889) and Results (p. 2890). Enrolled April 2021 to June",
      "2022; 226 randomized, 218 with >= 1 viral load and >= 1 neutralization",
      "measurement, 199 included after variant determination (Figure S1).",
      "Vaccination (partially or fully): 93/199 (47%; 45% Evusheld, 49%",
      "placebo). Baseline positive serology: 128/199 (64%; 63% Evusheld,",
      "66% placebo). Median baseline viral load: 4.25 log10 copies/10^4",
      "cells (IQR 3.02-5.23 Evusheld, 3.45-5.40 placebo; LoD = 10 copies/",
      "10^4 cells). Baseline neutralization ED50 below LoD (30) in 52%",
      "Evusheld and 55% placebo (median 1.48 log10 ED50). Median time from",
      "symptom onset to hospitalization: 7 days (IQR 6-9) in both arms;",
      "incubation period fixed at 5 days. Clinical status (WHO 7-point",
      "ordinal scale 3-4 vs 5) was also screened via COSSAC and not retained."
    )
  )

  ini({
    # =========================================================================
    # Serum neutralization activity -- adapted sigmoid Gompertz model (Eq. 1)
    # Estimates from Supplementary Table S1 and Results (p. 2890).
    # =========================================================================
    led50_max <- log(1501)
    label("Maximal endogenous serum neutralization ED50_bar, unvaccinated (unitless)") # Table S1: ED50{Unvaccinated} = 1501 (RSE 46%)
    cov_sars_vaccine_ge1dose_ed50_max <- log(6272 / 1501)
    label("Log ratio of maximal endogenous ED50_bar in vaccinated vs unvaccinated patients (unitless)") # Table S1: ED50{Fully vaccinated} = 6272 (RSE 23%) vs 1501; Results p. 2890
    lk_gompertz <- log(0.14)
    label("Steepness of endogenous Gompertz neutralization increase g (1/day)") # Table S1: g = 0.14 (RSE 16%)
    ltinflection_ed50 <- log(22.26)
    label("Gompertz inflection time of endogenous neutralization activity tau (day)") # Table S1: tau = 22.26 days (RSE 9%)

    ld_evusheld <- log(5956)
    label("Evusheld-conferred serum neutralization increment D, Pre-Omicron reference (unitless)") # Table S1: D{Pre-Omicron} = 5956 (RSE 12%)
    cov_sars_variant_omicron_ba1_d_evusheld <- log(263 / 5956)
    label("Log ratio of Evusheld neutralization increment D for Omicron BA.1 vs Pre-Omicron (unitless)") # Table S1: D{Omicron BA.1} = 263 (RSE 36%) vs 5956
    cov_sars_variant_omicron_ba2_d_evusheld <- log(4325 / 5956)
    label("Log ratio of Evusheld neutralization increment D for Omicron BA.2/5 vs Pre-Omicron (unitless)") # Table S1: D{Omicron BA.2} = 4325 (RSE 17%) vs 5956

    # =========================================================================
    # SARS-CoV-2 viral dynamics with virus-antibody complexes (Eq. 2)
    # Estimated structural parameters from Supplementary Table S1 & Results.
    # =========================================================================
    lreproduction_basic <- log(4.51)
    label("Within-host basic reproductive number R0 (unitless)") # Table S1: R0 = 4.51 (RSE 21%); Results p. 2890: 4.51 (95% CI 2.69-6.33)
    lprod_virus <- log(2.86e7)
    label("Viral production rate per productively infected cell p (1/day)") # Table S1: p = 2.86 x 10^7 virus cells^-1 day^-1 (RSE 47%)
    lkdeath_infected <- log(2.37)
    label("Loss rate of productively infected cells delta (1/day)") # Table S1: delta = 2.37 day^-1 (RSE 53%)
    lk_target_refractory <- log(2.02e-6)
    label("Conversion rate of target cells to refractory state per infected cell phi (1/day)") # Table S1: phi = 2.02 x 10^-6 cells^-1 day^-1 (RSE 82%)
    lk_refractory_target <- log(1.01)
    label("Reversion rate from refractory to susceptible target cells rho (1/day)") # Table S1: rho = 1.01 day^-1 (RSE 28%)
    lkon <- log(0.0018)
    label("Virus-antibody association rate constant kON per unit ED50 (1/day)") # Table S1: kON = 0.0018 day^-1 ED50^-1 (RSE 52%)

    # =========================================================================
    # Viral-dynamic constants held at literature values (Methods p. 2889).
    # =========================================================================
    lktr_eclipse <- fixed(log(4))
    label("Eclipse-to-productive transition rate constant k (1/day)") # Methods p. 2889: k = 4 d^-1 (ref 22)
    lkel_virus <- fixed(log(10))
    label("Free-virion clearance rate constant c (1/day)") # Methods p. 2889: c = 10 d^-1 (ref 22)
    f_virus_infectious <- fixed(1e-4)
    label("Proportion of produced virions that are infectious mu (fraction)") # Methods p. 2889: mu = 10^-4 (ref 23)
    lkoff <- fixed(log(2.16))
    label("Virus-antibody complex dissociation rate constant kOFF (1/day)") # Methods p. 2889: kOFF = 2.16 d^-1 (ref 21)
    lkel_complex <- fixed(log(30))
    label("Elimination rate constant of antibody-bound virions gamma = 3*c (1/day)") # Methods p. 2889: gamma = 3 x c = 30 d^-1 (ref 21)
    target0 <- fixed(4e6)
    label("Initial number of susceptible nasopharyngeal target cells T0 (unitless)") # Methods p. 2889: T0 = 4 x 10^6 cells
    fscale <- fixed(2.5e-6)
    label("Proportion of nasopharyngeal viral particles observed per 10^4 cells f (unitless)") # Methods p. 2889: f = 2.5 x 10^-6 (ref 4)

    # =========================================================================
    # Inter-individual variability (Supplementary Table S1).
    # Monolix reports SD of the log-normal random effect (omega); variances in
    # ini() are omega^2.
    # =========================================================================
    etaled50_max ~ 3.0276        # Table S1: omega ED50 = 1.74 (RSE 8%), shared across vaccination strata; 1.74^2
    etalk_gompertz ~ 0.0576               # Table S1: omega g = 0.24 (RSE 20%); 0.24^2
    etaltinflection_ed50 ~ fixed(0.01)        # Table S1: omega tau = 0.10, held constant; 0.10^2
    etald_evusheld ~ 0.4624      # Table S1: omega D = 0.68 (RSE 18%), shared across variant strata; 0.68^2
    etalreproduction_basic ~ 0.5329              # Table S1: omega R0 = 0.73 (RSE 6%); 0.73^2

    # =========================================================================
    # Residual error (Supplementary Table S1): additive on log10 scales.
    # =========================================================================
    addSd_log10_ed50 <- 0.43
    label("Additive residual error SD on log10 serum neutralization ED50 (unitless)") # Table S1: sigma1 = 0.43 log10 ED50 (RSE 5%)
    addSd_log10_viral_load <- 1.17
    label("Additive residual error SD on log10 normalized viral load (unitless)") # Table S1: sigma2 = 1.17 log10 RNA copies/10^4 cells (RSE 4%)
  })

  model({
    # 1. Individual parameters (log-normal IIV per Monolix Table S1)
    ed50_max <- exp(led50_max + cov_sars_vaccine_ge1dose_ed50_max * SARS_VACCINE_GE1DOSE + etaled50_max)
    k_gompertz <- exp(lk_gompertz + etalk_gompertz)
    tinflection_ed50 <- exp(ltinflection_ed50 + etaltinflection_ed50)
    d_evusheld <- exp(
      ld_evusheld +
        cov_sars_variant_omicron_ba1_d_evusheld * SARS_VARIANT_OMICRON_BA1 +
        cov_sars_variant_omicron_ba2_d_evusheld * SARS_VARIANT_OMICRON_BA2 +
        etald_evusheld
    )
    R0 <- exp(lreproduction_basic + etalreproduction_basic)
    prod_virus <- exp(lprod_virus)
    kdeath_infected <- exp(lkdeath_infected)
    k_target_refractory <- exp(lk_target_refractory)
    k_refractory_target <- exp(lk_refractory_target)
    kon <- exp(lkon)
    ktr_eclipse <- exp(lktr_eclipse)
    kel_virus <- exp(lkel_virus)
    koff <- exp(lkoff)
    kel_complex <- exp(lkel_complex)

    # 2. Derived infection-rate constant beta from R0 = beta * p * T0 * mu / (c * delta)
    # Note: the inline R0 expression in Beaulieu 2024 Methods (p. 2889) prints
    # beta*c*delta/(p*T0*mu), a typographical inversion of the standard Baccam/Guedj
    # dimensionless reproductive ratio; beta = R0 * c * delta / (p * T0 * mu) is
    # required for dimensional consistency and reproduces Figures 5-7.
    beta <- R0 * kel_virus * kdeath_infected / (prod_virus * target0 * f_virus_infectious)

    # 3. Serum neutralization activity ED50(t) -- Equation 1
    ed50 <- ed50_max * exp(-exp(-k_gompertz * (t - tinflection_ed50))) + d_evusheld * ON_TREATMENT

    # 4. Viral-dynamics ODE system with virus-antibody complexes -- Equation 2
    d/dt(target) <- -beta * virus * target - k_target_refractory * infected * target + k_refractory_target * refractory
    d/dt(refractory) <- k_target_refractory * infected * target - k_refractory_target * refractory
    d/dt(eclipse) <- beta * virus * target - ktr_eclipse * eclipse
    d/dt(infected) <- ktr_eclipse * eclipse - kdeath_infected * infected
    d/dt(virus) <- prod_virus * f_virus_infectious * infected - kon * ed50 * virus + koff * complex - kel_virus * virus
    d/dt(virus_ni) <- prod_virus * (1 - f_virus_infectious) * infected - kon * ed50 * virus_ni + koff * complex_ni - kel_virus * virus_ni
    d/dt(complex) <- kon * ed50 * virus - koff * complex - kel_complex * complex
    d/dt(complex_ni) <- kon * ed50 * virus_ni - koff * complex_ni - kel_complex * complex_ni

    # Initial conditions at infection time t = 0 (Methods p. 2889):
    # T(0) = T0, I2(0) = 1, all other states = 0.
    target(0) <- target0
    infected(0) <- 1

    # 5. Observations and residual errors (Methods p. 2889 & Table S1)
    # Measured viral load is the sum of free and antibody-bound virions scaled by f.
    vl_obs <- fscale * (virus + virus_ni + complex + complex_ni)
    log10_viral_load <- log10(max(vl_obs, 1e-10))
    log10_ed50 <- log10(max(ed50, 1e-10))

    log10_ed50 ~ add(addSd_log10_ed50)
    log10_viral_load ~ add(addSd_log10_viral_load)
  })
}
