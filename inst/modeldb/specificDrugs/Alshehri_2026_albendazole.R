Alshehri_2026_albendazole <- function() {
  description <- "Joint parent-metabolite population PK model for albendazole and its active metabolite albendazole sulfoxide (ricobendazole) after a single oral 400 mg albendazole dose given with ivermectin and diethylcarbamazine (IDA triple therapy) to adults with and without lymphatic filariasis in Cote d'Ivoire and Papua New Guinea (Alshehri 2026). Savic transit-compartment absorption into an absorption compartment that empties either into the two-compartment albendazole disposition (Ka) or directly into the albendazole sulfoxide central compartment by pre-systemic gut formation (Kgut). All systemic albendazole clearance forms albendazole sulfoxide (formation fraction fixed to 1), which has two-compartment disposition with linear elimination. Male sex raises albendazole sulfoxide apparent clearance and central volume. All clearances and volumes are apparent (relative to the unknown oral bioavailability). Albendazole sulfoxide concentrations are on the albendazole-equivalent mass scale the model was fitted on (observed sulfoxide concentrations multiplied by the molecular-mass ratio 0.943)."
  reference <- paste(
    "Alshehri A, King CL, Murry DJ. Population pharmacokinetics modeling of",
    "albendazole and its active metabolite, albendazole sulfoxide in mass",
    "drug administration against lymphatic filariasis. Antimicrob Agents",
    "Chemother. 2026;70(11):e00562-26. doi:10.1128/aac.00562-26.",
    sep = " "
  )
  vignette <- "Alshehri_2026_albendazole"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # The dose enters the absorption compartment through rxode2's analytic
  # Savic transit() input, so the dosed state is `depot` (f(depot) <- 0
  # suppresses the ordinary bolus).
  dosing <- "depot"

  paper_specific_parameters <- c("lk_ricobendazole_form")

  compartmentData <- list(
    depot = list(
      analyte = "albendazole (absorption compartment fed by the transit chain)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "albendazole",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "albendazole",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    central_ricobendazole = list(
      analyte = "albendazole sulfoxide (ricobendazole), in albendazole-equivalent mass",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_ricobendazole = list(
      analyte = "albendazole sulfoxide (ricobendazole), in albendazole-equivalent mass",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female)",
      notes = paste(
        "The paper codes Sex as 0 = female, 1 = male (Results equation for",
        "CL_ALB-OX/F and V_ALB-OX/F), so the paper's indicator equals",
        "1 - SEXF and the male effect is applied as exp(e_male * (1 - SEXF)).",
        "Female is the reference level of the typical values in both",
        "parameterisations, so no estimate changes sign or value.",
        "70% of the 140 subjects were male (Table 2)."
      ),
      source_name = "Sex"
    )
  )

  # Covariates screened in the stepwise covariate search (Methods,
  # 'Population pharmacokinetic modeling') but not retained in the final
  # model (Results).
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as a power covariate normalised to the median and as allometric scaling on CL and V of both analytes; neither explained IIV (Results). Median 60.45 kg (range 46-135; Table 2).",
      source_name = "Weight"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "ETA plots suggested a downward trend of ALB-OX CL and V ETAs with age, but the effect was not statistically significant (Results, Figure 3). Median 35 years (range 18-66; Table 2).",
      source_name = "Age"
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not retained. Median 26 U/L (range 12-67; Table 2).",
      source_name = "ALT"
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not retained. Median 30 U/L (range 15-73; Table 2).",
      source_name = "AST"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not retained. Median 1 mg/dL (range 0.3-1.7; Table 2).",
      source_name = "plasma creatinine"
    ),
    CONMED_MOXIDECTIN = list(
      description = "Co-administered single oral moxidectin dose (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no moxidectin)",
      notes = "Screened; not retained. Given to selected subjects of NCT04410406 in place of ivermectin-based arms (Methods, 'Clinical studies').",
      source_name = "co-administration of moxidectin"
    ),
    CONMED_AZITHROMYCIN = list(
      description = "Co-administered single oral azithromycin dose (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no azithromycin)",
      notes = "Screened; not retained. Given to selected subjects of NCT03664063 (Methods, 'Clinical studies').",
      source_name = "co-administration of azithromycin"
    ),
    DIS_LYMPHATIC_FILARIASIS = list(
      description = "Wuchereria bancrofti (lymphatic filariasis) infection status (1 = infected, 0 = uninfected)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (uninfected)",
      notes = "Screened; LF infection status did not explain IIV of either analyte (Results, Discussion). 64% of subjects LF-positive (Table 2). Screened-only, so the name is not added to the covariate register.",
      source_name = "LF infection status"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 140L,
    n_studies = 3L,
    n_observations = 2545L,
    age_range = "18-66 years",
    age_median = "35 years",
    weight_range = "46-135 kg",
    weight_median = "60.45 kg",
    sex_female_pct = 30,
    disease_state = "adults with Wuchereria bancrofti lymphatic filariasis (90 subjects, 64%) and uninfected or healthy adults (50 subjects, 36%) in lymphatic-filariasis-endemic areas",
    dose_range = "single oral albendazole 400 mg with ivermectin and diethylcarbamazine (IDA), after a fatty breakfast",
    regions = "Cote d'Ivoire (114 subjects, 81%) and Papua New Guinea (26 subjects, 19%)",
    co_medication = "ivermectin and diethylcarbamazine in all subjects; moxidectin (NCT04410406) or azithromycin (NCT03664063) in selected subjects; neither retained as a covariate",
    notes = "Pooled from NCT02845713, NCT04410406 and NCT03664063 (Table 1). Plasma ALB LLOQ 0.1 ng/mL and ALB-OX LLOQ 0.5 ng/mL; BLQ samples were modelled at their reported values. Estimated with Phoenix NLME 8.4 FOCE-ELS."
  )

  ini({
    # Albendazole (parent). Table 3, 'Mean value estimate (CV%)' column;
    # the CV% in parentheses is the estimate's relative standard error.
    lvc <- log(550.4); label("Apparent central volume of albendazole V_ALB/F (L)") # Table 3 'VALB/F (L) 550.4 (22)'
    lvp <- log(976.2); label("Apparent peripheral volume of albendazole Vp_ALB/F (L)") # Table 3 'VpALB/F (L) 976.2 (23)'
    lcl <- log(267); label("Apparent clearance of albendazole CL_ALB/F, all forming albendazole sulfoxide (L/h)") # Table 3 'CLALB/F (L/h) 267 (21)'
    lq <- log(60.6); label("Apparent intercompartmental clearance of albendazole Q_ALB (L/h)") # Table 3 'QALB (L/h) 60.6 (24)'
    lka <- log(0.14); label("Absorption rate constant from the absorption compartment into the albendazole central compartment Ka (1/h)") # Table 3 'Ka (1/h) 0.14 (46)'
    lmtt <- log(2.2); label("Mean transit time of the absorption transit chain MTT (h)") # Table 3 'MTT (h) 2.2 (9)'
    lntr <- log(3); label("Number of transit compartments NTC (unitless)") # Table 3 'NTC 3 (12)'
    lk_ricobendazole_form <- log(1.5); label("Pre-systemic gut formation rate constant of albendazole sulfoxide from the absorption compartment Kgut (1/h)") # Table 3 'Kgut (1/h) 1.5 (38)'

    # Albendazole sulfoxide (metabolite), female reference values.
    lvc_ricobendazole <- log(569.5); label("Apparent central volume of albendazole sulfoxide V_ALB-OX/F in females (L)") # Table 3 'VALB-OX/F (L) 569.5 (16)'; Results '569.5 L for women'
    lvp_ricobendazole <- log(108.5); label("Apparent peripheral volume of albendazole sulfoxide Vp_ALB-OX/F (L)") # Table 3 'VpALB-OX/F (L) 108.5 (22)'
    lcl_ricobendazole <- log(61.2); label("Apparent clearance of albendazole sulfoxide CL_ALB-OX/F in females (L/h)") # Table 3 'CLALB-OX/F (L/h) 61.2 (14)'; Results '61.2 L/h ... in women'
    lq_ricobendazole <- log(20.3); label("Apparent intercompartmental clearance of albendazole sulfoxide Q_ALB-OX (L/h)") # Table 3 'QALB-OX (L/h) 20.3 (32)'

    # Male sex effects, exp(theta * Sex) with Sex = 1 for males.
    cov_male_cl_ricobendazole <- 0.44; label("Male sex effect on log CL_ALB-OX/F, applied as (1 - SEXF) (unitless)") # Table 3 'Sex (male) on CLALB-OX/F 0.44 (29)'; Results equation 'e^(0.44 x Sex)'
    cov_male_vc_ricobendazole <- 0.44; label("Male sex effect on log V_ALB-OX/F, applied as (1 - SEXF) (unitless)") # Table 3 'Sex (male) on VALB-OX/F 0.44 (32)'; Results equation 'e^(0.44 x Sex)'

    # Inter-individual variability. Table 3 random-effect values are
    # omega^2 variances: the parenthesised CV% equals
    # 100 * sqrt(exp(omega^2) - 1) (e.g. 0.05 -> 22.6%, 0.54 -> 84.6%).
    # No IIV on V_ALB/F or Q_ALB-OX (Table 3 '-', high shrinkage).
    etalvp ~ 0.54 # Table 3 random effect 'VpALB/F 0.54 (84)'
    etalcl ~ 0.05 # Table 3 random effect 'CLALB/F 0.05 (22)'
    etalq ~ 0.56 # Table 3 random effect 'QALB 0.56 (86)'
    etalka ~ 1.2 # Table 3 random effect 'Ka 1.2 (150)'
    etalmtt ~ 0.13 # Table 3 random effect 'MTT 0.13 (37)'
    etalntr ~ 0.96 # Table 3 random effect 'NTC 0.96 (120)'
    etalk_ricobendazole_form ~ 0.68 # Table 3 random effect 'Kgut 0.68 (98)'
    # Block: V_ALB-OX/F variance 0.4, CL_ALB-OX/F variance 0.3, correlation
    # 0.88 -> covariance 0.88 * sqrt(0.4 * 0.3) = 0.304841.
    etalvc_ricobendazole + etalcl_ricobendazole ~ c(0.4, 0.304841, 0.3) # Table 3 'VALB-OX/F 0.4 (70)', 'CLALB-OX/F 0.3 (59)', 'Correlation (VALB-OX/F, CLALB-OX/F) 0.88'
    etalvp_ricobendazole ~ 0.4 # Table 3 random effect 'VpALB-OX/F 0.4 (70)'

    # Residual error.
    propSd <- 0.57; label("Proportional residual error, albendazole (fraction)") # Table 3 'Proportional residual error (ALB) 0.57 (7)'
    addSd_ricobendazole <- 0.43; label("Additive residual error, albendazole sulfoxide on the albendazole-equivalent scale (ng/mL)") # Table 3 'Additive residual error (ALB-OX) (ng/mL) 0.43 (4)'
    propSd_ricobendazole <- 0.23; label("Proportional residual error, albendazole sulfoxide (fraction)") # Table 3 'Proportional residual error (ALB-OX) 0.23 (2)'
  })

  model({
    # ---- Individual parameters -------------------------------------------
    vc <- exp(lvc)
    vp <- exp(lvp + etalvp)
    cl <- exp(lcl + etalcl)
    q <- exp(lq + etalq)
    ka <- exp(lka + etalka)
    mtt <- exp(lmtt + etalmtt)
    ntr <- exp(lntr + etalntr)
    k_ricobendazole_form <- exp(lk_ricobendazole_form + etalk_ricobendazole_form)

    male <- 1 - SEXF
    vc_ricobendazole <- exp(lvc_ricobendazole + etalvc_ricobendazole + cov_male_vc_ricobendazole * male)
    vp_ricobendazole <- exp(lvp_ricobendazole + etalvp_ricobendazole)
    cl_ricobendazole <- exp(lcl_ricobendazole + etalcl_ricobendazole + cov_male_cl_ricobendazole * male)
    q_ricobendazole <- exp(lq_ricobendazole)

    # ---- Micro-constants -------------------------------------------------
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_ricobendazole <- cl_ricobendazole / vc_ricobendazole
    k12_ricobendazole <- q_ricobendazole / vc_ricobendazole
    k21_ricobendazole <- q_ricobendazole / vp_ricobendazole

    # ---- ODEs --------------------------------------------------------------
    # Savic transit-chain input into the absorption compartment (Phoenix
    # NLME transit(), ktr = (NTC + 1) / MTT, the same closed form as
    # rxode2's transit()). The absorption compartment empties into the
    # albendazole central compartment (Ka) and, pre-systemically, straight
    # into the albendazole sulfoxide central compartment (Kgut) (Figure 2).
    d/dt(depot) <- transit(ntr, mtt) - (ka + k_ricobendazole_form) * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    # All systemic albendazole clearance forms the sulfoxide (formation
    # fraction fixed to 1; Methods). Amounts stay in albendazole-equivalent
    # mass because the sulfoxide observations were rescaled by the
    # molecular-mass ratio 0.943 before fitting (Results).
    d/dt(central_ricobendazole) <- k_ricobendazole_form * depot + kel * central -
      (kel_ricobendazole + k12_ricobendazole) * central_ricobendazole +
      k21_ricobendazole * peripheral1_ricobendazole
    d/dt(peripheral1_ricobendazole) <- k12_ricobendazole * central_ricobendazole -
      k21_ricobendazole * peripheral1_ricobendazole

    f(depot) <- 0

    # ---- Observations ----------------------------------------------------
    # Dose in mg and volumes in L give mg/L; x 1000 converts to ng/mL.
    # Cc_ricobendazole is in albendazole-equivalent ng/mL (the fitted scale);
    # divide by 0.943 for the sulfoxide's own mass concentration.
    Cc <- 1000 * central / vc
    Cc_ricobendazole <- 1000 * central_ricobendazole / vc_ricobendazole

    Cc ~ prop(propSd)
    Cc_ricobendazole ~ add(addSd_ricobendazole) + prop(propSd_ricobendazole) + combined2()
  })
}
