McCarthy_2020_mmv390048 <- function() {
  description <- paste(
    "Population PK / PD model of the Plasmodium phosphatidylinositol 4-kinase",
    "inhibitor MMV390048 in healthy adults (McCarthy 2020). PK is",
    "two-compartment with linear elimination and zero-order absorption",
    "directly into the central compartment, fitted to 111 subjects pooled from",
    "five phase 1 studies; relative bioavailability depends on formulation",
    "(tartaric acid tablet A reference, tablet B, powder-in-bottle), apparent",
    "clearance on sex (higher in men) and the zero-order absorption duration",
    "on fed state. PD is a natural-log parasitaemia model fitted to the",
    "induced blood-stage malaria volunteer infection studies: ln parasitaemia",
    "grows at a net first-order rate GR from its value at inoculation and is",
    "reduced by a sigmoid-Emax clearance rate driven by the plasma",
    "concentration (Hill fixed to 3)."
  )
  reference <- paste(
    "McCarthy JS, Donini C, Chalon S, Woodford J, Marquart L, Collins KA,",
    "Rozenberg FD, Fidock DA, Cherkaoui-Rbati MH, Gobeau N, Mohrle JJ.",
    "A Phase 1, Placebo-controlled, Randomized, Single Ascending Dose Study",
    "and a Volunteer Infection Study to Characterize the Safety,",
    "Pharmacokinetics, and Antimalarial Activity of the Plasmodium",
    "Phosphatidylinositol 4-Kinase Inhibitor MMV390048.",
    "Clin Infect Dis. 2020;71(10):e657-e664. doi:10.1093/cid/ciaa368."
  )
  vignette <- "McCarthy_2020_mmv390048"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  dosing <- "central"

  # The PD state is the natural logarithm of parasitaemia, the scale the
  # source ODE is written on (Supplementary 'PK/PD modelling methods and
  # results': dPL/dt = GR - Emax * Cc^Hill / (Cc^Hill + EC50^Hill)). Keeping
  # the log scale avoids underflow of a linear parasite count over the 20+
  # log10 units of killing the model predicts at higher doses, so the state is
  # declared here rather than as the canonical linear `parasites` pool.
  paper_specific_compartments <- c("parasitemia_ln")

  compartmentData <- list(
    central = list(analyte = "MMV390048", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "MMV390048", units = "mg", specimen = "tissue", verified = TRUE),
    parasitemia_ln = list(
      analyte = "Plasmodium falciparum blood-stage parasitaemia (18S rRNA qPCR), natural-log-transformed",
      units = "ln(parasites/mL)",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  covariateData <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female) is the source reference; the male effect enters as (1 - SEXF)",
      notes = paste(
        "Supplementary Table S4 'beta CL,SEX2 = 0.555, Gender Male on CL'",
        "(SEX = 2 = male). Monolix categorical effect on a log-normal",
        "parameter, so log(CL) = log(0.616) + 0.555 * (1 - SEXF): typical",
        "CL/F is 0.616 L/h in women and 1.07 L/h in men, consistent with the",
        "supplement's statement that men have the faster clearance. Only 8 of",
        "the 111 PK subjects were female (Table S2)."
      ),
      source_name = "SEX"
    ),
    FORM_MMV390048_B = list(
      description = "MMV390048 tablet formulation B indicator (vs tartaric acid tablet formulation A)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (tablet formulation A, tartaric acid)",
      notes = paste(
        "Supplementary Table S4 'beta Fabs0,FORM2 = 0.449, MMV390048",
        "Formulation B on Fabs0'. Formulation B is the second tablet of the",
        "formulation optimisation study (NCT02554799); the main text names",
        "the two tablets 'tartaric acid and Syloid', and the supplement names",
        "formulation A as the tartaric acid tablet. Log-scale effect on",
        "relative bioavailability: F = exp(0.449) = 1.57 relative to A."
      ),
      source_name = "FORM (2 = formulation B)"
    ),
    FORM_MMV390048_PIB = list(
      description = "MMV390048 powder-in-bottle oral formulation indicator (vs tartaric acid tablet formulation A)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (tablet formulation A, tartaric acid)",
      notes = paste(
        "Supplementary Table S4 'beta Fabs0,FORM3 = -0.471, MMV390048",
        "Formulation PIB on Fabs0'. The powder-in-bottle formulation was used",
        "in the first-in-human study (NCT02230579) and the earlier 20 mg",
        "volunteer infection study (NCT02281344). Log-scale effect on relative",
        "bioavailability: F = exp(-0.471) = 0.62 relative to A."
      ),
      source_name = "FORM (3 = powder-in-bottle)"
    ),
    FED = list(
      description = "Fed state at dosing (1 = fed, 0 = fasted)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = paste(
        "Supplementary Table S4 'beta Tk0,FOOD2 = 1.09, MMV390048 Food",
        "Status Fed on Tk0'. Log-scale effect on the zero-order absorption",
        "duration: Tk0 = 1.43 * exp(1.09) = 4.26 h fed vs 1.43 h fasted. The",
        "only fed cohort was the 40 mg fed arm of the first-in-human study",
        "(Table S1); all other doses were given fasted."
      ),
      source_name = "FOOD (2 = fed)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 111L,
    n_studies = 5L,
    age_range = "19-54 years (mean 30.9, SD 10.1)",
    weight_range = "52.8-108 kg (mean 74.2, SD 12.8)",
    sex_female_pct = 7.2,
    race_ethnicity = c(
      White = 31.5,
      Black = 35.1,
      Caucasian = 11.7,
      `Mixed Race/Cape Colored` = 9.9,
      Asian = 4.5,
      Other = 7.2
    ),
    disease_state = paste(
      "Healthy adults; the PD subset were malaria-naive volunteers inoculated",
      "intravenously with ~2800 viable P. falciparum-infected erythrocytes",
      "(induced blood-stage malaria model)"
    ),
    dose_range = "Single oral doses of 5-120 mg MMV390048 (placebo subjects also in the dataset)",
    regions = "South Africa and Australia",
    notes = paste(
      "PK dataset (N = 111; Supplementary Tables S1-S3): first-in-human",
      "powder-in-bottle study (NCT02230579, 5-120 mg and 40 mg fed),",
      "formulation optimisation tablet study (NCT02554799, 40 mg), single",
      "ascending dose tablet study (NCT02783820, 40/80/120 mg), and two",
      "volunteer infection studies (NCT02281344, 20 mg powder-in-bottle;",
      "NCT02783833, 40/80 mg tablet). PD dataset (N = 21, all male): the two",
      "volunteer infection studies. The PD parameters were estimated",
      "sequentially with each subject's individual PK parameters fixed",
      "(Supplementary 'Methods'). Race categories are reproduced as printed",
      "in Table S2 ('Black' 31.5% plus 'Black African' 1.8% and 'Black Or",
      "African American' 1.8% are pooled as Black)."
    )
  )

  ini({
    # ---- PK: Supplementary Table S4 (final covariate PK model) ----------------
    lfdepot <- fixed(log(1)); label("Relative bioavailability Fabs0 of tablet formulation A (fraction)") # Table S4 'Fabs,0 = 1 (FIX)'
    lcl <- log(0.616); label("Apparent clearance CL/F in women (L/h)") # Table S4 'CL = 0.616 (RSE 20.6%)'
    lvc <- log(138); label("Apparent central volume Vc/F (L)") # Table S4 'Vc = 138 (RSE 9.71%)'
    lq <- log(30.2); label("Apparent intercompartmental clearance Q1/F (L/h)") # Table S4 'Q1 = 30.2 (RSE 13.7%)'
    lvp <- log(115); label("Apparent peripheral volume Vp,1/F (L)") # Table S4 'Vp,1 = 115 (RSE 8.84%)'
    ld1 <- log(1.43); label("Zero-order absorption duration Tk0, fasted (h)") # Table S4 'Tk,0 = 1.43 (RSE 7.55%)'

    cov_form_b_fdepot <- 0.449; label("Log-scale effect of tablet formulation B on relative bioavailability (unitless)") # Table S4 'beta Fabs,0,FORM2 = 0.449 (RSE 39.2%)'
    cov_form_pib_fdepot <- -0.471; label("Log-scale effect of the powder-in-bottle formulation on relative bioavailability (unitless)") # Table S4 'beta Fabs,0,FORM3 = -0.471 (RSE 22.4%)'
    cov_male_cl <- 0.555; label("Log-scale effect of male sex on CL/F (unitless)") # Table S4 'beta CL,SEX2 = 0.555 (RSE 35.9%)'
    cov_fed_d1 <- 1.09; label("Log-scale effect of fed state on the zero-order absorption duration (unitless)") # Table S4 'beta Tk,0,FOOD2 = 1.09 (RSE 24.6%)'

    # ---- PD: Supplementary Table S5 (final PD model) --------------------------
    rbase_parasitemia_ln <- -3.05; label("Natural-log parasitaemia at inoculation PLbase (ln parasites/mL)") # Table S5 'PLbase = -3.05 (RSE 13.2%)'
    lkgrow <- log(0.0674); label("Net parasite growth rate GR (1/h)") # Table S5 'GR = 0.0674 (RSE 4.13%)'
    lemax <- log(0.243); label("Maximum parasite clearance rate Emax (1/h)") # Table S5 'Emax = 0.243 (RSE 9.16%)'
    lec50 <- log(0.114); label("MMV390048 concentration giving half the maximum clearance rate EC50 (ug/mL)") # Table S5 'EC50 = 0.114 (RSE 7.89%)'
    lhill <- fixed(log(3)); label("Hill coefficient of the concentration-clearance relationship (unitless)") # Table S5 'Hill = 3 (FIX)'

    # ---- IIV: Monolix omegas are SDs; variance = omega^2 ----------------------
    etalfdepot ~ 0.181476 # Table S4 'omega Fabs,0 = 0.426' log-normal; 0.426^2
    etalcl ~ 0.207025 # Table S4 'omega CL = 0.455' log-normal; 0.455^2
    etalvc ~ 0.208849 # Table S4 'omega Vc = 0.457' log-normal; 0.457^2
    etald1 ~ 0.380689 # Table S4 'omega Tk,0 = 0.617' log-normal; 0.617^2
    etarbase_parasitemia_ln ~ fixed(0.04) # Table S5 'omega PLbase = 0.2 (FIX)' normal (additive on the ln scale); 0.2^2
    etalkgrow ~ 0.00755161 # Table S5 'omega GR = 0.0869' log-normal; 0.0869^2
    etalemax ~ fixed(0.04) # Table S5 'omega Emax = 0.2 (FIX)' log-normal; 0.2^2
    etalec50 ~ fixed(0.04) # Table S5 'omega EC50 = 0.2 (FIX)' log-normal; 0.2^2

    # ---- Residual error --------------------------------------------------------
    addSd <- 3e-04; label("Additive residual error on MMV390048 concentration (ug/mL)") # Table S4 'errorADD1 = 3e-04 (RSE 19.2%)'
    propSd <- 0.213; label("Proportional residual error on MMV390048 concentration (fraction)") # Table S4 'errorPROP1 = 0.213 (RSE 2.2%)'
    addSd_parasitemia_ln <- 1.19; label("Additive residual error on natural-log parasitaemia (ln parasites/mL)") # Table S5 'errorADD1 = 1.19 (RSE 3.11%)'
  })
  model({
    # ---- Individual PK parameters (Table S4) -----------------------------------
    # Monolix categorical covariates act on the log scale of log-normal
    # parameters: log(P_i) = log(P_pop) + beta * indicator + eta.
    fdepot <- exp(lfdepot + cov_form_b_fdepot * FORM_MMV390048_B +
      cov_form_pib_fdepot * FORM_MMV390048_PIB + etalfdepot)
    cl <- exp(lcl + cov_male_cl * (1 - SEXF) + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    d1 <- exp(ld1 + cov_fed_d1 * FED + etald1)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ---- Individual PD parameters (Table S5) -----------------------------------
    kgrow <- exp(lkgrow + etalkgrow)
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50 + etalec50)
    hill <- exp(lhill)
    rbase_parasitemia_ln_i <- rbase_parasitemia_ln + etarbase_parasitemia_ln

    # Zero-order absorption directly into central, no lag time; doses need
    # rate = -2 so the modelled duration d1 applies.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(central) <- fdepot
    dur(central) <- d1

    # Dose in mg and volume in L give mg/L = ug/mL, the unit of EC50 and of
    # the additive residual error in Tables S4-S5.
    Cc <- central / vc

    # Supplementary equation: dPL/dt = GR - Emax * Cc^Hill / (Cc^Hill + EC50^Hill),
    # PL(t0) = PLbase. PL is natural-log parasitaemia (the simulation section
    # gives a 10-fold-per-48 h growth as GR = 0.048 1/h = ln(10)/48), and t0 is
    # the time of the first observation, the day of inoculation (Figure S1).
    kkill <- emax * Cc^hill / (Cc^hill + ec50^hill)
    d/dt(parasitemia_ln) <- kgrow - kkill
    parasitemia_ln(0) <- rbase_parasitemia_ln_i

    Cc ~ add(addSd) + prop(propSd) + combined1()
    parasitemia_ln ~ add(addSd_parasitemia_ln)
  })
}
