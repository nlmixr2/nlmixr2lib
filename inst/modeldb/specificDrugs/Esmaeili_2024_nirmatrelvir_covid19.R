Esmaeili_2024_nirmatrelvir_covid19 <- function() {
  description <- paste(
    "QSP (within-host viral dynamics + PK/PD). SARS-CoV-2 nasal viral-load",
    "model with an innate refractory-cell response and a delayed acquired",
    "cytolytic response (Ke et al. model), fitted by Esmaeili et al. (2024) to",
    "1510 untreated infections of the National Basketball Association (NBA)",
    "cohort, combined with a two-compartment oral nirmatrelvir PK model",
    "(ritonavir-boosted; fitted to 8 healthy volunteers) and an in vitro Hill",
    "PD model whose IC50 is scaled by an in vivo potency reduction factor",
    "(prf). Nirmatrelvir efficacy blocks virion production, (1 - eps) * pi.",
    "Five viral-dynamic states: susceptible 'target' cells (S), refractory",
    "cells 'refractory' (R), eclipse-phase 'eclipse' (IE) and productively",
    "infected 'infected' (IP) cells, and free virus 'virus' (V, copies/mL);",
    "three PK states: gut 'depot', plasma 'central', lung 'peripheral1' (mg).",
    "Time is days since infection (V(0) = 97 copies/mL, S(0) = 1e7); the",
    "infection-to-detection delay is tzero and the acquired response switches",
    "on at tzero + tau. Viral-dynamic parameters are the NBA population",
    "estimates of Table S1 (variant and vaccination covariates on phi and tau,",
    "applied with the category assignment of the authors' deposited Monolix",
    "output); the prf distribution (median 40.3, log-SD 0.826) is the one the",
    "paper draws from in its rebound simulations (Table S5). Set lprf to",
    "log(61) or log(37) for the EPIC-HR or PLATCOV mean-curve estimates.",
    "The joint PLATCOV fit is Esmaeili_2024_nirmatrelvir_covid19_platcov.",
    "Solve with hmax = 0.05 day (or an output grid of 0.05 day or finer):",
    "the acquired-response switch is a discontinuity inside model() that a",
    "coarse integration step can cross late."
  )
  reference <- paste(
    "Esmaeili S, Owens K, Wagoner J, Polyak SJ, White JM, Schiffer JT.",
    "A unifying model to explain frequent SARS-CoV-2 rebound after",
    "nirmatrelvir treatment and limited prophylactic efficacy.",
    "Nat Commun. 2024;15:5478. doi:10.1038/s41467-024-49458-9"
  )
  vignette <- "Esmaeili_2024_nirmatrelvir_covid19"

  paper_specific_compartments <- c("refractory", "eclipse")
  paper_specific_parameters <- c("lratio_ic50_invivo_invitro", "lk_refractory_target", "lk_target_refractory")

  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ug/mL (nirmatrelvir plasma, Cc); log10 copies/mL (log10_viral_load)"
  )

  covariateData <- list(
    SARS_VARIANT_OMICRON = list(
      description = "Infecting SARS-CoV-2 lineage is Omicron",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = Delta or other pre-Omicron lineage (with SARS_VARIANT_UNKNOWN = 0)",
      notes = paste(
        "Monolix covariate tCat_LineageBroad, group G_Omicron. Shifts log10(phi)",
        "by +0.324 and log(tau) by -0.364. Table S1 prints these rows as the",
        "deviation for 'delta/other'; the deposited populationParameters.txt",
        "names them beta_..._G_Omicron, and Omicron typical values computed that",
        "way match the paper's separate Omicron-only fit (Table S5)."
      ),
      source_name = "cat_LineageBroad"
    ),
    SARS_VARIANT_UNKNOWN = list(
      description = "Infecting SARS-CoV-2 lineage was not determined",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = lineage determined",
      notes = paste(
        "Monolix covariate tCat_LineageBroad, group G_None (lineage 'None' in",
        "the NBA data, 101 of 1510 infections). Shifts log10(phi) by +1.525 and",
        "log(tau) by -0.422; reported only in the deposited",
        "populationParameters.txt, not in Table S1."
      ),
      source_name = "cat_LineageBroad"
    ),
    SARS_VACCINE_GE2DOSES = list(
      description = "Received at least two SARS-CoV-2 vaccine doses (second dose or booster)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = unvaccinated, first dose only, or no vaccination record",
      notes = paste(
        "Monolix covariate tCat_VaccStatus, group G_Boosted_Second_dose. Shifts",
        "log(tau) by -0.141. Table S1 prints the row as the deviation for",
        "'unvaccinated/no record'; the deposited populationParameters.txt names",
        "it beta_tau_tCat_VaccStatus_G_Boosted_Second_dose."
      ),
      source_name = "cat_VaccStatus"
    )
  )

  compartmentData <- list(
    target = list(
      analyte = "susceptible nasal epithelial cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    refractory = list(
      analyte = "interferon-induced refractory (infection-resistant) epithelial cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "eclipse-phase (infected, not yet virus-producing) epithelial cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected epithelial cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "SARS-CoV-2 viral RNA (free virus, nasal swab)",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    depot = list(
      analyte = "nirmatrelvir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "nirmatrelvir",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "nirmatrelvir",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1440L,
    n_studies = 3L,
    age_range = "Not reported for the NBA cohort; PK volunteers were healthy adults.",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported.",
    disease_state = paste(
      "Viral dynamics: 1510 SARS-CoV-2 infections (any symptom status) in",
      "1440 NBA players and staff with at least 4 positive quantitative",
      "samples; lineages Omicron 1023, Delta 163, other 223, undetermined 101.",
      "PK: 8 healthy adults (4 fed, 4 fasted) given a single 250 mg / 100 mg",
      "nirmatrelvir/ritonavir dose (Singh et al. 2022). PD: in vitro",
      "Calu-3 cell infections with the Delta variant (5 replicates)."
    ),
    dose_range = "Single oral 250 mg nirmatrelvir with 100 mg ritonavir (PK fit); simulated 150-900 mg twice daily.",
    regions = "United States (NBA cohort).",
    notes = paste(
      "Viral-load data from Hay et al. (NBA cohort, frequent PCR testing",
      "regardless of symptoms); PK concentrations digitised from Fig. 4 of the",
      "nirmatrelvir Emergency Use Authorization; PD efficacy measured at the",
      "University of Washington with the efflux inhibitor CP-100356. All fits",
      "in Monolix 2023R1 except the PD Hill fit (least squares)."
    )
  )

  ini({
    # ---- Viral dynamics, NBA cohort (Table S1; deposited populationParameters.txt) ----
    # The paper estimates beta, pi, rho and phi on the log10 scale with normal
    # random effects; they are carried here on the natural-log scale, exactly:
    # ln(x) = log10(x) * log(10), so ln-scale SDs are log10-scale SDs * log(10).
    lkinfect <- log(10^-7.30607)
    label("Viral infectivity beta (mL/copies/day)") # Table S1 'log10 beta' = -7.31; deposit log10beta_pop = -7.30607
    lprod_virus <- log(10^2.73847)
    label("Virion production rate per productively infected cell pi (copies/mL/cell/day)") # Table S1 'log10 pi' = 2.74; deposit log10pi_pop = 2.73847
    lk_refractory_target <- log(10^-1.62033)
    label("Reversion rate of refractory to susceptible cells rho (1/day)") # Table S1 'log10 rho' = -1.62; deposit log10rho_pop = -1.62033
    lk_target_refractory <- log(10^-5.29267)
    label("Conversion rate of susceptible to refractory cells phi (1/cell/day)") # Table S1 'log10 phi' = -5.29; deposit log10phi_pop = -5.29267
    lkdeath_infected <- log(1.37931)
    label("Infected-cell clearance rate delta (1/day)") # Table S1 'delta' = 1.38; deposit delta_pop = 1.37931
    lm_adapt <- log(16.3609)
    label("Acquired-immunity increase in infected-cell clearance m (1/day)") # Table S1 'm' = 16.4; deposit m_pop = 16.3609
    ltdelay_adapt <- log(15.9489)
    label("Onset of acquired immunity relative to detection tau (day)") # Table S1 'tau' = 15.9; deposit tau_pop = 15.9489
    logitt_detection <- log(2.07532 / (20 - 2.07532))
    label("Delay from infection to detection tzero, logit of tzero on (0, 20) days (unitless)") # Table S1 't0' = 2.08, 'logit[0,20]'; deposit tzero_pop = 2.07532

    cov_omicron_k_target_refractory <- 0.323549
    label("Omicron shift in log10 phi, log10 scale (unitless)") # Table S1 row 'Deviation from log10 phi' = 0.324; deposit beta_log10phi_tCat_LineageBroad_G_Omicron = 0.323549
    cov_unknownvariant_k_target_refractory <- 1.52550
    label("Undetermined-lineage shift in log10 phi, log10 scale (unitless)") # deposit beta_log10phi_tCat_LineageBroad_G_None = 1.52550 (not printed in Table S1)
    cov_omicron_tau <- -0.364109
    label("Omicron shift in log tau, log scale (unitless)") # Table S1 row 'Deviation from tau' = -0.364; deposit beta_tau_tCat_LineageBroad_G_Omicron = -0.364109
    cov_unknownvariant_tau <- -0.422383
    label("Undetermined-lineage shift in log tau, log scale (unitless)") # deposit beta_tau_tCat_LineageBroad_G_None = -0.422383 (not printed in Table S1)
    cov_vacc_tau <- -0.141255
    label("Two-or-more-dose vaccination shift in log tau, log scale (unitless)") # Table S1 row 'Deviation from tau' = -0.141; deposit beta_tau_tCat_VaccStatus_G_Boosted_Second_dose = -0.141255

    lvirus0 <- fixed(log(97))
    label("Viral inoculum at infection V0 (copies/mL)") # Table S1 'V0' = 97 (fixed); Methods 'We fix the level of inoculum (V0) at 97 copies/ml'
    ltarget0 <- fixed(log(1e7))
    label("Susceptible cells at infection S0 (cells)") # Table S1 'S0' = 1 x 10^7; Methods 'We start the simulations with 10^7 susceptible cells'
    lkel_virus <- fixed(log(15))
    label("Free-virus clearance rate gamma (1/day)") # Table S1 'gamma' = 15 (Goyal et al.); Methods 'gamma = 15'
    lktr_eclipse <- fixed(log(4))
    label("Eclipse-to-productive transition rate kappa (1/day)") # Table S1 '1/k' = 1/4; Methods 'kappa = 4'

    # ---- Nirmatrelvir PK (Table S2; deposited NIRpopulationParameters(2).txt) ----
    lka <- log(9.98138)
    label("Absorption rate constant ka (1/day)") # Table S2 'kappa_a' = 9.98; deposit ka_pop = 9.98138
    lk12 <- log(1.58482)
    label("Plasma-to-lung transfer rate constant kPL (1/day)") # Table S2 'kappa_PL' = 1.58; deposit kPL_pop = 1.58482
    lk21 <- log(1.22169)
    label("Lung-to-plasma transfer rate constant kLP (1/day)") # Table S2 'kappa_LP' = 1.22; deposit kLP_pop = 1.22169
    lkel <- log(4.96698)
    label("Elimination rate constant kCL (1/day)") # Table S2 'kappa_CL' = 4.96; deposit kCl_pop = 4.96698
    lvc <- log(41.7433)
    label("Plasma volume Vol (L)") # Table S2 'Vol' = 41743 mL; deposit Vol_pop = 41743.31 mL

    # ---- Nirmatrelvir PD (Table S4; authors' simulation code) ----
    emax <- fixed(0.9999)
    label("Maximum antiviral efficacy Emax (fraction)") # Table S4 'Emax' = 99.9%; authors' code Emax = 0.9999 (see vignette)
    lic50 <- fixed(log(0.0436))
    label("In vitro IC50 of nirmatrelvir (umol/L)") # Table S4 'IC50' = 43.6 (nM); authors' code IC50 = 0.0436 (uM)
    hill <- fixed(3.16)
    label("Hill coefficient n (unitless)") # Table S4 'n' = 3.16
    lratio_ic50_invivo_invitro <- log(40.3)
    label("In vivo potency reduction factor prf = IC50 in vivo / IC50 in vitro (unitless)") # Table S5 'prf' = 40.3; Fig. 3h median 39.79; authors' code prf_mean = 40.33

    # ---- IIV ----
    etalkinfect ~ 0.0116506 # Table S1 log10 beta random-effect SD 0.047 (deposit 0.0468769) x log(10), squared
    etalprod_virus + etalk_target_refractory + etalkdeath_infected ~ c(
      0.529643,
      0.371338, 7.61999,
      0.134380, -0.380018, 0.319114
    ) # Table S1 SDs log10 pi 0.316, log10 phi 1.2 (x log(10)), delta 0.565; deposit corr_log10pi_log10phi 0.184842, corr_log10pi_delta 0.326866, corr_log10phi_delta -0.243699
    etaltdelay_adapt + etalk_refractory_target ~ c(
      0.212716,
      -0.555761, 5.01245
    ) # Table S1 SDs tau 0.461, log10 rho 0.972 (x log(10)); deposit corr_tau_log10rho -0.538223
    etalm_adapt ~ 0.252460 # Table S1 m random-effect SD 0.502 (deposit 0.502454), squared
    etalogitt_detection ~ 0.214143 # Table S1 t0 random-effect SD 0.463 (deposit 0.462756) on the logit scale, squared
    etalka ~ 0.140085 # Table S2 ka SD 0.37 (deposit omega_ka 0.374279), squared
    etalk12 ~ 0.0104714 # Table S2 kPL SD 0.1 (deposit omega_kPL 0.102330), squared
    etalk21 ~ 0.00979142 # Table S2 kLP SD 0.1 (deposit omega_kLP 0.0989516), squared
    etalkel ~ 0.00105002 # Table S2 kCL SD 0.03 (deposit omega_kCl 0.0324040), squared
    etalvc ~ 0.0150529 # Table S2 Vol SD 0.12 (deposit omega_Vol 0.122690), squared
    etalratio_ic50_invivo_invitro ~ 0.682276 # Table S5 prf random-effect SD 0.826, squared

    # ---- Residual error ----
    propSd <- 0.339869
    label("Proportional residual error, nirmatrelvir plasma concentration (fraction)") # Table S2 'Error parameter b' = 0.34; deposit b = 0.339869
    addSd_log10_viral_load <- fixed(0.4)
    label("Additive residual error, log10 viral load (log10 copies/mL)") # deposit populationParameters.txt a = 0.4 (fixed); Table S1 caption states 0.25 (see vignette)
  })

  model({
    # 1. Individual viral-dynamic parameters. Covariate shifts on phi are on the
    # log10 scale in the source, hence the log(10) factor.
    kinfect <- exp(lkinfect + etalkinfect)
    prod_virus <- exp(lprod_virus + etalprod_virus)
    k_refractory_target <- exp(lk_refractory_target + etalk_refractory_target)
    k_target_refractory <- exp(lk_target_refractory + log(10) * (cov_omicron_k_target_refractory * SARS_VARIANT_OMICRON + cov_unknownvariant_k_target_refractory * SARS_VARIANT_UNKNOWN) + etalk_target_refractory)
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    m_adapt <- exp(lm_adapt + etalm_adapt)
    tdelay_adapt <- exp(ltdelay_adapt + cov_omicron_tau * SARS_VARIANT_OMICRON + cov_unknownvariant_tau * SARS_VARIANT_UNKNOWN + cov_vacc_tau * SARS_VACCINE_GE2DOSES + etaltdelay_adapt)
    logittzero_i <- logitt_detection + etalogitt_detection
    t_detection <- 20 / (1 + exp(-logittzero_i))
    kel_virus <- exp(lkel_virus)
    ktr_eclipse <- exp(lktr_eclipse)

    # Acquired cytolytic response m(t): 0 before, m after tzero + tau days
    # since infection (tau is measured from detection, Eq. 1f).
    t_adapt <- t_detection + tdelay_adapt
    madapt_t <- 0
    if (t >= t_adapt) madapt_t <- m_adapt

    # 2. Individual PK parameters
    ka <- exp(lka + etalka)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    kel <- exp(lkel + etalkel)
    vc <- exp(lvc + etalvc)

    # 3. PD: Hill efficacy on the molar plasma concentration; in vivo IC50 is
    # prf x the in vitro IC50 (Fig. 1b, Eq. 5). 499.5 g/mol is the molar mass
    # of nirmatrelvir used in the authors' code.
    ratio_ic50_invivo_invitro <- exp(lratio_ic50_invivo_invitro + etalratio_ic50_invivo_invitro)
    ic50_invivo <- ratio_ic50_invivo_invitro * exp(lic50)
    Cc <- central / vc
    c_umol <- Cc * 1000 / 499.5
    eps <- emax * c_umol^hill / (c_umol^hill + ic50_invivo^hill)

    # 4. ODEs: PK (Eq. 2a-c) and viral dynamics (Eq. 1a-1e with Eq. 4).
    # virus_pos keeps round-off negatives of a cleared infection from seeding
    # an exponential negative rebound; identical for non-negative solutions.
    virus_pos <- max(virus, 0)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot + k21 * peripheral1 - (kel + k12) * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(target) <- -kinfect * target * virus_pos - k_target_refractory * infected * target + k_refractory_target * refractory
    d/dt(refractory) <- k_target_refractory * infected * target - k_refractory_target * refractory
    d/dt(eclipse) <- kinfect * target * virus_pos - ktr_eclipse * eclipse
    d/dt(infected) <- ktr_eclipse * eclipse - kdeath_infected * infected - madapt_t * infected
    d/dt(virus) <- (1 - eps) * prod_virus * infected - kel_virus * virus

    target(0) <- exp(ltarget0)
    virus(0) <- exp(lvirus0)

    # 5. Outputs
    log10_viral_load <- log10(virus_pos + 1e-300)
    Cc ~ prop(propSd)
    log10_viral_load ~ add(addSd_log10_viral_load)
  })
}
