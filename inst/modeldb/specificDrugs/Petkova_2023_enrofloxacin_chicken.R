Petkova_2023_enrofloxacin_chicken <- function() {
  description <- "Preclinical (chicken). Two-compartment population PK model with first-order absorption, absorption lag time, and linear elimination for enrofloxacin administered intravenously (10 mg/kg) or orally (20 mg/kg) to healthy Ross broiler chickens alone or with oral cyclosporine A or activated charcoal. Body weight scales CL (exponent 0.77) and Vc (exponent 2.11) relative to the cohort mean weight (1.412 kg); oral activated charcoal co-administration increases CL by exp(0.204) (~22.6%), whereas cyclosporine A had no retained covariate effect. Diagonal IIV on Tlag, CL, Q, and Vp (unreported off-diagonal correlations among CL, Q, and Vp set to zero) with combined additive and proportional residual error (Petkova 2023)."
  reference <- "Petkova T, Milanova A, Pozniak B. The effects of cyclosporine A or activated charcoal co-administration on the pharmacokinetics of enrofloxacin in chickens. Poult Sci. 2023;102(1):102225. doi:10.1016/j.psj.2022.102225"
  vignette <- "Petkova_2023_enrofloxacin_chicken"
  dosing <- c("depot", "central")
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(analyte = "enrofloxacin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "enrofloxacin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "enrofloxacin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Measured the day before treatment (time-fixed). Enters CL and Vc via Monolix log-normalized BW = log(BW / weighted mean BW), with the reference weight set to 1.412 kg (arithmetic mean of the five equal-size n = 12 group means: 1.41, 1.38, 1.37, 1.39, and 1.51 kg; Materials and Methods, Experimental Design and Inclusion of Covariates).",
      source_name = "BW"
    ),
    CONMED_CHARCOAL = list(
      description = "Oral activated charcoal co-administration indicator (1 = activated charcoal co-administered, 0 = no activated charcoal)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Group 3 received activated charcoal in feed (1 g/kg BW) 24 h before dosing, two intraingluvial gavage suspensions (1 g/kg BW, 1 h apart) before IV enrofloxacin, and feed mixed with activated charcoal (1 g/kg BW) until the end of the study. Enters CL exponentially as exp(cov_charcoal_cl * CONMED_CHARCOAL) (Table 2, beta_Cl co-adm.ACh = 0.204, RSE 28.6%).",
      source_name = "co-adm.ACh"
    )
  )

  covariatesDataExcluded <- list(
    CONMED_CSA = list(
      description = "Oral cyclosporine A co-administration indicator (1 = cyclosporine A 50 mg/kg BW split as two 25 mg/kg doses 1 h apart via crop gavage, 0 = no cyclosporine A)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Evaluated as a categorical covariate on PK parameters in Groups 2 (IV + CsA) and 5 (PO + CsA) and excluded from the final model (Results, Population Pharmacokinetic Analysis: effect of CsA on CL was fixed to 0 due to lack of statistical significance and high RSE%; neither co-administration nor BW had a significant effect on ka, V2, or Q).",
      source_name = "CsA"
    )
  )

  population <- list(
    species = "chicken (Ross broiler)",
    n_subjects = 60L,
    n_studies = 1L,
    age_range = "30 days at treatment",
    weight_range = "group means 1.37-1.51 kg (IV control 1.41 +/- 0.13 kg, IV + CsA 1.38 +/- 0.18 kg, IV + AC 1.37 +/- 0.11 kg, PO control 1.39 +/- 0.20 kg, PO + CsA 1.51 +/- 0.22 kg; overall mean 1.412 kg)",
    sex_female_pct = NA_real_,
    disease_state = "Healthy Ross hybrid (Cornish female x Plymouth Rock male) broiler chickens, feed-restricted for 12 h before treatment",
    dose_range = "Enrofloxacin single IV bolus 10 mg/kg BW (Baytril 50 mg/mL, v. subcutanea ulnaris; Groups 1-3) or single oral crop gavage 20 mg/kg BW (Baytril 10% oral solution, 100 mg/mL; Groups 4-5)",
    co_medication = "Oral cyclosporine A (Sandimmun 50 mg/mL; 50 mg/kg BW split into two 25 mg/kg crop doses 1 h apart, 1 h before ENR; Groups 2 and 5) or activated charcoal (1 g/kg BW in feed 24 h before, two 1 g/kg crop suspensions 1 h apart before IV ENR, and 1 g/kg in feed through study end; Group 3)",
    regions = "Bulgaria (Faculty of Veterinary Medicine, Trakia University, Stara Zagora)",
    sampling = "Sparse sampling (n = 6 chickens per group at each time point, <= 9 samples per chicken in first 24 h) at 0, 0.033 (IV) or 0.083 (PO), 0.25, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2, 3, 6, 9, 12, 14, 24, 30, 36, and 48 h; 530/537 enrofloxacin concentrations above LC-MS/MS LOQ (0.011 ug/mL; 7 BLOQ samples = 1.3% excluded).",
    notes = "Five experimental groups of n = 12 chickens each (total N = 60). Population PK model fitted simultaneously to all IV and PO enrofloxacin plasma concentrations in Monolix Suite 2021R1 (SAEM). Ciprofloxacin metabolite concentrations were also measured by LC-MS/MS (LOQ 0.004 ug/mL) and summarized by non-compartmental analysis only (Phoenix 8.3.1, Table 1), not included in the population PK model."
  )

  ini({
    # Structural PK parameters (Table 2, Monolix 2021R1 SAEM final estimates;
    # reference body weight 1.412 kg, no activated charcoal).
    lfdepot <- log(1.00);  label("Oral bioavailability F; estimated on logit-normal scale bounded at 1 (fraction)") # Table 2, tvF = 1.00 (RSE 0.074%)
    ltlag   <- log(0.054); label("Oral absorption lag time Tlag (h)") # Table 2, tvTlag = 0.054 h (RSE 19.2%)
    lka     <- log(1.26);  label("First-order oral absorption rate constant ka (1/h)") # Table 2, tvka = 1.26 1/h (RSE 10.4%)
    lcl     <- log(0.829); label("Total body clearance CL at cohort mean body weight 1.412 kg without activated charcoal (L/h)") # Table 2, tvCl = 0.829 L/h (RSE 2.90%)
    lvc     <- log(2.11);  label("Central compartment volume of distribution V1 at cohort mean body weight 1.412 kg (L)") # Table 2, tvV1 = 2.11 L (RSE 6.52%)
    lq      <- log(3.82);  label("Intercompartmental clearance Q (L/h)") # Table 2, tvQ = 3.82 L/h (RSE 13.4%)
    lvp     <- log(4.01);  label("Peripheral compartment volume of distribution V2 (L)") # Table 2, tvV2 = 4.01 L (RSE 5.82%)

    # Covariate effects (Table 2; Monolix log-linear form).
    cov_wt_cl       <- 0.77;  label("Allometric exponent of log-normalized body weight on CL (unitless)") # Table 2, beta_Cl BW = 0.77 (RSE 23.3%)
    cov_wt_vc       <- 2.11;  label("Allometric exponent of log-normalized body weight on V1 (unitless)") # Table 2, beta_V1 BW = 2.11 (RSE 19.5%)
    cov_charcoal_cl <- 0.204; label("Log-scale shift in CL with oral activated charcoal co-administration (unitless)") # Table 2, beta_Cl co-adm.ACh = 0.204 (RSE 28.6%)

    # Inter-individual variability (Table 2, Omega column).
    # Monolix Suite 2021R1 reports omega as standard deviation (confirmed by the
    # eta axis scales in Figure 5), so variances omega^2 are entered here.
    # Random effects on F, ka, and V1 were excluded from the final model
    # (Results, Population Pharmacokinetic Analysis).
    # DEVIATION: The final model included random-effect correlations among CL, Q,
    # and V2 (Results and Figure 5), but the three numerical correlation estimates
    # are not reported in Table 2 or the text. Per the standing policy not to
    # invent unreported covariance values, off-diagonal covariances are set to 0
    # (diagonal Omega); marginal IIV variances are exact as published.
    etaltlag ~ 0.3249   # Table 2, omega Tlag = 0.57 (RSE 24.9%, shrinkage 1.87%); variance = 0.57^2 = 0.3249
    etalcl   ~ 0.0324   # Table 2, omega Cl = 0.18 (RSE 12.2%, shrinkage -5.47%); variance = 0.18^2 = 0.0324
    etalq    ~ 0.5929   # Table 2, omega Q = 0.77 (RSE 12.6%, shrinkage -7.9%); variance = 0.77^2 = 0.5929
    etalvp   ~ 0.110224 # Table 2, omega V2 = 0.332 (RSE 15.1%, shrinkage -5.11%); variance = 0.332^2 = 0.110224

    # Residual error (Table 2; Monolix Combined 2 error model: SD = sqrt(a^2 + (b * Cc)^2)).
    addSd  <- 0.014; label("Additive residual error SD a (ug/mL)") # Table 2, a = 0.014 (RSE 15.98%)
    propSd <- 0.29;  label("Proportional residual error SD b (fraction)") # Table 2, b = 0.29 (RSE 4.41%)
  })

  model({
    # Individual PK parameters (Monolix log-normal distribution; BW centered on
    # cohort mean 1.412 kg from the five n = 12 group means in Experimental Design).
    fdepot <- exp(lfdepot)
    tlag   <- exp(ltlag + etaltlag)
    ka     <- exp(lka)
    cl     <- exp(lcl + etalcl) * (WT / 1.412)^cov_wt_cl * exp(cov_charcoal_cl * CONMED_CHARCOAL)
    vc     <- exp(lvc) * (WT / 1.412)^cov_wt_vc
    q      <- exp(lq + etalq)
    vp     <- exp(lvp + etalvp)

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment ODE system (IV bolus into central, oral bolus into depot)
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Oral bioavailability and absorption lag time
    f(depot)    <- fdepot
    alag(depot) <- tlag

    # Central plasma concentration (mg / L = ug / mL) and Monolix Combined 2 error
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined2()
  })
}
