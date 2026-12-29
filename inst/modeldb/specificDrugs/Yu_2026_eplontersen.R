Yu_2026_eplontersen <- function() {
  description <- "Typical-value two-compartment population PK and indirect-response PD model for the GalNAc3-conjugated antisense oligonucleotide eplontersen after subcutaneous dosing, fit to pooled data from three phase 1 studies in healthy adults and the phase 3 NEURO-TTRansform study in hereditary transthyretin amyloidosis with polyneuropathy (Yu 2026). Parallel slow first-order and fast 3-transit-compartment absorption, parallel linear and Michaelis-Menten elimination, and Imax inhibition of transthyretin (TTR) production. The paper prints the structural typical values only; covariate effects, between-subject variability and residual error are not reported, so the model is typical-value only for a 70 kg reference subject."
  reference <- "Yu RZ, Diep JK, Gao X, Arfvidsson C, Quartino A. Clinical Pharmacology of Eplontersen, the First Approved GalNAc-Conjugated Antisense Oligonucleotide. J Clin Pharmacol. 2026. doi:10.1002/jcph.70276"
  vignette <- "Yu_2026_eplontersen"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Each SC dose is given twice in the event table, once into `depot` (slow
  # first-order pathway) and once into `depot2` (fast transit pathway); the
  # f() split below routes fdepot of the dose to `depot` and 1 - fdepot to
  # `depot2`.
  dosing <- c("depot", "depot2")

  compartmentData <- list(
    depot = list(analyte = "eplontersen", units = "mg", specimen = "administration site", verified = TRUE),
    depot2 = list(analyte = "eplontersen", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "eplontersen", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "eplontersen", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "eplontersen", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "eplontersen", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "eplontersen", units = "mg", specimen = "tissue", verified = TRUE),
    effect = list(analyte = "transthyretin", units = "mg/dL", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Retained in the final PopPK model (the most influential PK covariate; reference 70 kg) and in the final PopPK/PD model, but Yu 2026 prints no coefficient or equation. The paper reports only its consequence at steady state after 45 mg Q4W: at 92 kg AUC0-tau,ss -36%, Cmax,ss -46%, Ctrough,ss -26%; at 52 kg +47%, +88%, +22% versus 70 kg (Results, 'Population PK, PKPD Analysis').",
      source_name = "body weight"
    ),
    RACE_ASIAN = list(
      description = "Race (categories not stated in the paper)",
      units = "(binary)",
      type = "binary",
      reference_category = "not stated",
      notes = "Race is a statistically significant covariate on PK and on PD in Yu 2026; neither the race categories nor the coefficients are printed. Named here for the Japanese-descent phase 1 cohort (Study 2), which is the most likely contrast, but the category split is unconfirmed.",
      source_name = "race"
    ),
    CRCL = list(
      description = "Baseline estimated glomerular filtration rate",
      units = "mL/min/1.73m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Statistically significant covariate on PK in Yu 2026 ('baseline renal function (eGFR)'); coefficient and parameter not printed.",
      source_name = "eGFR"
    ),
    INJSITE_ARM = list(
      description = "SC injection site arm (versus abdomen or thigh)",
      units = "(binary)",
      type = "binary",
      reference_category = "not stated",
      notes = "Injection site is a statistically significant PK covariate in Yu 2026 (abdomen, arm and thigh were all used, Table 1 footnotes); coefficients and reference site not printed.",
      source_name = "injection site"
    ),
    INJSITE_THIGH = list(
      description = "SC injection site thigh (versus abdomen or arm)",
      units = "(binary)",
      type = "binary",
      reference_category = "not stated",
      notes = "See INJSITE_ARM.",
      source_name = "injection site"
    ),
    DEVICE_AI = list(
      description = "Drug-product presentation autoinjector (versus vial and syringe)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (vial and syringe)",
      notes = "Statistically significant PK covariate in Yu 2026 ('drug product presentation (vial and syringe vs autoinjector)'); coefficient not printed.",
      source_name = "drug product presentation"
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Statistically significant covariate on PD in Yu 2026; not significant on PK. Coefficient not printed.",
      source_name = "sex"
    ),
    DIS_HEALTHY = list(
      description = "Healthy participant (versus patient with ATTRv-PN)",
      units = "(binary)",
      type = "binary",
      reference_category = "not stated",
      notes = "Disease status is a statistically significant covariate on PD (not on PK) in Yu 2026; coefficient not printed.",
      source_name = "disease status"
    ),
    SNP_TTR_RS28933979 = list(
      description = "TTR Val30Met (p.Val50Met, rs28933979) variant carrier",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Val30Met)",
      notes = "Statistically significant covariate on PD (not on PK) in Yu 2026; coefficient not printed.",
      source_name = "Val30Met variant"
    )
  )

  population <- list(
    species = "human",
    n_subjects = "not stated for the pooled PopPK/PD dataset; studies enrolled 47 + 24 + 57 healthy adults and 168 patients",
    n_studies = 4L,
    disease_state = "Healthy adults (Studies 1-3) and adults with hereditary transthyretin amyloidosis with polyneuropathy, ATTRv-PN (Study 4).",
    dose_range = "Subcutaneous eplontersen 45, 60 or 90 mg Q4W (4 doses) or 120 mg single dose (Study 1); 45, 60 or 90 mg single dose (Study 2); 45 mg single dose by three presentations in a 3-period crossover (Study 3); 45 mg Q4W for up to 85 weeks (Study 4).",
    regions = "Study 1 in Canada; Study 2 in participants of Japanese descent; Study 4 global multicentre.",
    studies = "Study 1 NCT03728634 (first-in-human dose escalation), Study 2 NCT04302064 (Japanese single ascending dose), Study 3 (bioequivalence of presentations), Study 4 NCT04136184 (NEURO-TTRansform, phase 3).",
    notes = "Yu 2026 Methods and Table S1. PK samples at and after ADA onset were excluded from the PopPK analysis; placebo participants were excluded from the PopPK/PD analysis. NONMEM 7.4. Demographics of the pooled analysis dataset are not printed; full details are deferred to Ueckert et al. (PAGE 2026)."
  )

  ini({
    # Structural PK typical values (Yu 2026 Results, 'Population PK, PKPD
    # Analysis and Exposure-Response Analysis'; no parameter table is
    # printed). Reference subject: 70 kg.
    lka <- log(0.178); label("First-order absorption rate constant of the slow pathway, ka1 (1/h)") # Results: 'ka1, first-order' 0.178 (RSE 3.0%) per hour
    lka_depot2 <- log(0.607); label("Absorption and transit rate constant of the fast 3-transit pathway, ka2 (1/h)") # Results: 'ka2, transit' 0.607 (RSE 5.15%) per hour
    lfdepot <- fixed(log(0.814)); label("Fraction of the dose absorbed by the slow first-order pathway (fraction)") # Results: 'fraction of dose absorbed via the slow pathway was 0.814 (fixed from prior model)'
    lvc <- log(12.9); label("Apparent central volume of distribution Vc/F (L)") # Results: central volume 12.9 (RSE 5.8%) L; the ADME paragraph quotes 12.2 L
    lvp <- fixed(log(11100)); label("Apparent peripheral volume of distribution Vp/F (L)") # Results: 'peripheral volume was 11, 100 L (fixed from prior model)'
    lcl <- log(6.94); label("Apparent linear clearance CL/F (L/h)") # Results: CL/F 6.94 (RSE 8.0%) L/h
    lq <- fixed(log(14.8)); label("Apparent intercompartmental clearance Q/F (L/h)") # Results: Q/F 14.8 L/h, printed with no RSE; read as fixed
    lvmax <- log(0.366); label("Maximum rate of the Michaelis-Menten elimination Vmax (mg/h)") # Results: Vmax 0.366 (RSE 10.3%) mg/h
    lkm <- log(2.87); label("Michaelis-Menten constant Km (ng/mL)") # Results: Km 2.87 (RSE 11.7%) ng/mL

    # Structural PD typical values (Results, indirect-response paragraph).
    imax <- 0.957; label("Maximum fractional inhibition of TTR production Imax (fraction)") # Results: Imax 95.7% (RSE 0.8%)
    lec50 <- log(0.0455); label("Plasma eplontersen concentration giving half-maximal inhibition EC50 (ng/mL)") # Results: EC50 0.0455 (RSE 9.5%) ng/mL
    lrbase <- log(20.4); label("Baseline serum TTR (mg/dL)") # Results: baseline 20.4 (RSE 2.0%) mg/dL
    lkout <- log(0.00314); label("First-order TTR elimination rate constant kout (1/h)") # Results: kout 0.00314 (RSE 6.5%) per hour

    # Residual error: not reported in Yu 2026 (deferred to Ueckert et al.,
    # PAGE 2026). Held at fixed(0); the error-model form is a placeholder.
    propSd <- fixed(0); label("Proportional residual error on plasma eplontersen; not reported (fraction)") # not reported
    propSd_ttr <- fixed(0); label("Proportional residual error on serum TTR; not reported (fraction)") # not reported
  })

  model({
    # Individual parameters (typical values; no IIV reported)
    ka <- exp(lka)
    ka_depot2 <- exp(lka_depot2)
    fdepot <- exp(lfdepot)
    vc <- exp(lvc)
    vp <- exp(lvp)
    cl <- exp(lcl)
    q <- exp(lq)
    vmax <- exp(lvmax)
    km <- exp(lkm)

    rbase <- exp(lrbase)
    kout <- exp(lkout)
    ec50 <- exp(lec50)
    kin <- rbase * kout

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Plasma concentration in ng/mL (amounts in mg, volumes in L), the unit of
    # Km and EC50.
    Cc <- central / vc * 1000

    # Slow pathway: depot -> central (first order, ka1). Fast pathway:
    # depot2 -> transit1 -> transit2 -> transit3 -> central, every transfer at
    # ka2 ('3-transit compartment absorption').
    d/dt(depot) <- -ka * depot
    d/dt(depot2) <- -ka_depot2 * depot2
    d/dt(transit1) <- ka_depot2 * depot2 - ka_depot2 * transit1
    d/dt(transit2) <- ka_depot2 * transit1 - ka_depot2 * transit2
    d/dt(transit3) <- ka_depot2 * transit2 - ka_depot2 * transit3
    d/dt(central) <- ka * depot + ka_depot2 * transit3 - kel * central -
      k12 * central + k21 * peripheral1 - vmax * Cc / (km + Cc)
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot
    f(depot2) <- 1 - fdepot

    # Indirect response: zero-order TTR production inhibited by an Imax
    # function of the individual plasma concentration; first-order loss.
    d/dt(effect) <- kin * (1 - imax * Cc / (ec50 + Cc)) - kout * effect
    effect(0) <- rbase
    ttr <- effect

    Cc ~ prop(propSd)
    ttr ~ prop(propSd_ttr)
  })
}
