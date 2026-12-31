Hethey_2021_aluminium_pbtk <- function() {
  description <- paste(
    "PBTK (whole-body, Monolix/mlxR). Physiologically based toxicokinetic",
    "model for aluminium (Al) in rats and humans after single intravenous or",
    "oral doses of aqueous Al citrate or Al chloride (Hethey et al. 2021, Arch",
    "Toxicol). One joint cross-species NLME model: SPECIES_RAT = 0 selects a",
    "static human reference individual (male / female by SEXF), SPECIES_RAT = 1",
    "a static Fischer-344 rat (young 250 g / old 475 g by WT); all organ",
    "volumes, blood flows and GFR are the reference-individual constants",
    "(Huisinga 2012, Brown 1997). Ten compartments: two blood Al species",
    "(blood_cit = administered citrate, blood_mix = quasi-steady-state mixture",
    "incl. transferrin-bound Al) with first-order citrate-to-mix conversion; an",
    "oral depot; perfusion/retention-limited liver, spleen, muscle, bone and",
    "kidney, a brain sink, a rest-of-body compartment; and a cumulative urine",
    "state. Renal clearance of each species is a GFR x filtered-fraction",
    "well-stirred clearance. Dosing routes: i.v. Al chloride (into blood_mix),",
    "i.v. Al citrate (into blood_cit) and oral Al salts (into depot, with",
    "bioavailability F). Amounts and observations are fractions of the ingested",
    "dose (fid); intended for typical-value and stochastic simulation of Al",
    "tissue distribution, not a classical plasma-PK model. Predecessor of the",
    "Hartung 2025 dynamic-physiology extension."
  )
  reference <- paste(
    "Hethey C, Hartung N, Wangorsch G, Weisser K, Huisinga W. Physiology-based",
    "toxicokinetic modelling of aluminium in rat and man. Arch Toxicol.",
    "2021;95(9):2977-3000. doi:10.1007/s00204-021-03107-y. Model structure,",
    "physiological reference individuals and parameter estimates from the paper",
    "(Tables 1, 3) and the authors' Monolix code supplement (MLXTRAN model",
    "al_pk_262.txt, project al_pk_run613 population estimates).",
    sep = " "
  )
  vignette <- "Hethey_2021_aluminium_pbtk"
  units <- list(
    time = "h",
    dosing = "fraction of ingested dose",
    concentration = "fraction of ingested dose"
  )

  # Ten ODE states hold Al AMOUNTS expressed as the fraction of the ingested
  # dose (fid): a single-dose event with amt = 1 represents the whole dose. The
  # observed outputs are these amounts directly (the paper converted every
  # measurement -- plasma, blood, tissue and urine -- to fid). analyte/specimen
  # verified against the MLXTRAN source.
  compartmentData <- list(
    blood_cit = list(
      analyte = "aluminium",
      units = "fraction of ingested dose",
      specimen = "whole blood",
      verified = TRUE
    ),
    blood_mix = list(
      analyte = "aluminium",
      units = "fraction of ingested dose",
      specimen = "whole blood",
      verified = TRUE
    ),
    depot = list(
      analyte = "aluminium",
      units = "fraction of ingested dose",
      specimen = "administration site",
      verified = TRUE
    ),
    liver = list(analyte = "aluminium", units = "fraction of ingested dose", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "aluminium", units = "fraction of ingested dose", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "aluminium", units = "fraction of ingested dose", specimen = "tissue", verified = TRUE),
    bone = list(analyte = "aluminium", units = "fraction of ingested dose", specimen = "tissue", verified = TRUE),
    brain = list(analyte = "aluminium", units = "fraction of ingested dose", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "aluminium", units = "fraction of ingested dose", specimen = "tissue", verified = TRUE),
    other = list(analyte = "aluminium", units = "fraction of ingested dose", specimen = "tissue", verified = TRUE),
    urine = list(analyte = "aluminium", units = "fraction of ingested dose", specimen = "urine", verified = TRUE)
  )

  # blood_cit, blood_mix and the soft-tissue states are paper-specific PBTK
  # states (not canonical popPK compartments); depot/liver/kidney/urine are
  # canonical.
  paper_specific_compartments <- c(
    "blood_cit",
    "blood_mix",
    "spleen",
    "muscle",
    "bone",
    "brain",
    "other"
  )
  # PBTK structural parameters specific to this aluminium model family (shared
  # with the Hartung 2025 extension); declared here so checkModelConventions()
  # accepts them without a register entry.
  paper_specific_parameters <- c(
    "lgut2blo",
    "lk_cit2_mix",
    "logitf_uptake_liver_spleen_kidney",
    "logitf_uptake_muscle",
    "logitf_uptake_bone",
    "logitf_uptake_brain",
    "lsf_gfr_rat",
    "lsf_gfr_human"
  )

  # Compartments that receive doses (set via the event-table cmt column):
  # blood_mix (i.v. Al chloride), blood_cit (i.v. Al citrate) and depot (oral
  # Al salts of either kind).
  dosing <- c("blood_mix", "blood_cit", "depot")

  covariateData <- list(
    SPECIES_RAT = list(
      description = "Species indicator: 1 = laboratory rat, 0 = human (reference)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (human)",
      notes = paste(
        "Selects the static reference physiology in model(): 0 = human (Huisinga",
        "2012 male/female by SEXF), 1 = Fischer-344 rat (Brown 1997 young 250 g /",
        "old 475 g by WT). The paper assigned each study the nearest of four",
        "reference individuals (Table 1)."
      ),
      source_name = "REGA"
    ),
    SEXF = list(
      description = "Sex indicator: 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Human only (selects the male vs female reference individual in Table 1).",
        "Rats are modelled as male; SEXF is ignored when SPECIES_RAT = 1."
      ),
      source_name = "REGA"
    ),
    WT = list(
      description = "Body weight (rat reference-individual selector)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Rat only. The paper assigned each rat study the nearer Hethey 2021",
        "reference rat of 0.25 kg (young) or 0.48 kg (old); in model() WT < 0.365",
        "kg selects the 250 g static organ-volume/blood-flow/GFR set and otherwise",
        "the 475 g one. Human physiology is taken from the reference individual,",
        "not from WT."
      ),
      source_name = "BW"
    )
  )

  population <- list(
    species = "human + rat (Fischer-344)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "adults (human); 250-480 g body weight (rat)",
    weight_range = "60-73 kg (human reference); 0.25 or 0.48 kg (rat)",
    sex_female_pct = NA_real_,
    disease_state = paste(
      "Toxicokinetic model for aluminium exposure in healthy rats and adult",
      "humans. Estimated on a curated 26Al tracer database (319 human and 620",
      "rat observations; Weisser 2017, Hethey 2021) of single-dose i.v. and oral",
      "aqueous Al citrate / Al chloride studies; validated against 27Al rat",
      "plasma, 26Al human plasma and whole-body-retention data."
    ),
    dose_range = "26Al/27Al tracer microdoses, 2e-8 to 3e-6 mol/kg (i.v.) and 5e-8 to 4e-1 mol/kg (oral)",
    regions = "literature studies from multiple regions",
    notes = paste(
      "Fit in Monolix 4.4 (mlxR simulation); al_pk_run613 final estimates.",
      "Residual error is additive on the natural log of each predicted fid",
      "amount (Monolix constant error model on log-transformed data), encoded",
      "here as log-normal (lnorm) error carrying the same log-scale SD. The nine",
      "outputs (plasma, whole blood, liver, spleen, muscle, bone, brain, kidney",
      "and cumulative urine) were fit simultaneously; plasma and blood share the",
      "same prediction because erythrocyte Al was assumed negligible",
      "(A_pla = A_blo). Shrinkage was high (35-91%), so the model is intended for",
      "population / typical-value predictions (the paper's own focus)."
    )
  )

  ini({
    # ===== Structural parameters (Hethey 2021 Table 3; Monolix al_pk_run613 =====
    # pop_parameters.txt; MLXTRAN al_pk_262.txt). Log-normal parameters are
    # entered on the log scale, logit-normal fractional parameters as the logit
    # of the typical value. Parameters held constant in the fit are wrapped in
    # fixed(); IIV variances below are omega^2 from the same file.

    lgut2blo <- log(2.43)
    label("Log first-order oral absorption rate constant gut2blo (1/h)")   # run613 gut2blo_pop = 2.43 (logNormal); Table 3
    lpc_liver_spleen_kidney <- fixed(log(52900))
    label("Log tissue:blood retention coefficient, liver/spleen/kidney Klsk (unitless)")   # run613 Klsk_pop = 5.29e4 (logNormal, no IIV); Table 3
    lpc_muscle <- fixed(log(116))
    label("Log tissue:blood retention coefficient, muscle Kmus (unitless)")   # run613 Kmus_pop = 116 (logNormal, no IIV); Table 3
    lpc_bone <- log(116000)
    label("Log tissue:blood retention coefficient, bone Kbon (unitless)")   # run613 Kbon_pop = 1.16e5 (logNormal); Table 3
    lk_cit2_mix <- fixed(log(0.19))
    label("Log citrate-to-mix conversion rate constant kCit2Mix (1/h)")   # run613 kCit2Mix_pop = 0.19 (logNormal, no IIV); Table 3

    # logit-normally distributed fractional parameters (entered as logit of the
    # typical value): oral bioavailability F and the tissue uptake (intrusion)
    # coefficients I* (each a fraction in (0,1)).
    logitfdepot <- log(0.00182 / (1 - 0.00182))
    label("Logit oral bioavailability F (fraction)")   # run613 F_pop = 0.00182 = 0.182% (logitNormal); Table 3
    logitf_uptake_liver_spleen_kidney <- log(0.000885 / (1 - 0.000885))
    label("Logit uptake coefficient, liver/spleen/kidney Ilsk (fraction)")   # run613 Ilsk_pop = 0.000885 (logitNormal); Table 3
    logitf_uptake_muscle <- fixed(log(0.00981 / (1 - 0.00981)))
    label("Logit uptake coefficient, muscle Imus (fraction)")   # run613 Imus_pop = 0.00981 (logitNormal, no IIV); Table 3
    logitf_uptake_bone <- log(0.019 / (1 - 0.019))
    label("Logit uptake coefficient, bone Ibon (fraction)")   # run613 Ibon_pop = 0.019 (logitNormal); Table 3
    logitf_uptake_brain <- fixed(log(2.14e-5 / (1 - 2.14e-5)))
    label("Logit uptake coefficient, brain Ibra (fraction)")   # run613 Ibra_pop = 2.14e-5 (logitNormal, no IIV); Table 3

    # GFR scaling factors (typical value 1, fixed): the species-/sex-specific
    # reference GFR (L/h) is multiplied by these in model(); each carries its
    # own log-normal IIV.
    lsf_gfr_rat <- fixed(log(1))
    label("Log rat GFR scaling factor GFRR (unitless)")   # run613 GFRR_pop = 1 FIXED (logNormal)
    lsf_gfr_human <- fixed(log(1))
    label("Log human GFR scaling factor GFRH (unitless)")   # run613 GFRH_pop = 1 FIXED (logNormal)

    # ===== Inter-individual / inter-study variability (variances = omega^2) =====
    etalgut2blo ~ 1.7956   # omega_gut2blo = 1.34 (SD, logNormal)
    etalpc_bone ~ 0.309136   # omega_Kbon = 0.556 (SD, logNormal)
    etalogitfdepot ~ 1.0609   # omega_F = 1.03 (SD on logit scale)
    etalogitf_uptake_liver_spleen_kidney ~ 1.9321   # omega_Ilsk = 1.39 (SD on logit scale)
    etalogitf_uptake_bone ~ 0.582169   # omega_Ibon = 0.763 (SD on logit scale)
    etalsf_gfr_rat ~ 0.799236   # omega_GFRR = 0.894 (SD, logNormal)
    etalsf_gfr_human ~ 0.145161   # omega_GFRH = 0.381 (SD, logNormal)

    # ===== Residual error: additive on log-predicted fid amount =====
    # run613 a1..a9; encoded as log-normal error on each derived fid amount
    # (same log-scale SD). Outputs = plasma, blood, liver, spleen, muscle, bone,
    # brain, kidney, urine.
    expSd_Apla <- 0.593
    label("Log-scale residual SD, plasma (unitless)")   # run613 a1
    expSd_Ablo <- 0.683
    label("Log-scale residual SD, whole blood (unitless)")   # run613 a2
    expSd_Aliv <- 0.901
    label("Log-scale residual SD, liver (unitless)")   # run613 a3
    expSd_Aspl <- 0.937
    label("Log-scale residual SD, spleen (unitless)")   # run613 a4
    expSd_Amus <- 2.18
    label("Log-scale residual SD, muscle (unitless)")   # run613 a5
    expSd_Abon <- 0.768
    label("Log-scale residual SD, bone (unitless)")   # run613 a6
    expSd_Abra <- 0.885
    label("Log-scale residual SD, brain (unitless)")   # run613 a7
    expSd_Akid <- 0.872
    label("Log-scale residual SD, kidney (unitless)")   # run613 a8
    expSd_Auri <- 0.442
    label("Log-scale residual SD, urine (unitless)")   # run613 a9
  })

  model({
    # ======================================================================
    # Static reference-individual physiology (Hethey 2021 Table 1; MLXTRAN
    # al_pk_262.txt REGA blocks). Organ volumes V in L, blood flows Q in L/h,
    # reference GFR in L/h. Al amounts are in fid, so densities / haematocrit
    # (needed only for the paper's unit conversions) do not enter the model.
    # ======================================================================
    # ---- Rat: young 250 g (WT < 0.365 kg) vs old 475 g (Brown 1997).
    rat250 <- (WT < 0.365)
    Vliv_r <- rat250 * 0.0092 + (1 - rat250) * 0.0174
    Vspl_r <- rat250 * 5.0e-4 + (1 - rat250) * 9.5e-4
    Vmus_r <- rat250 * 0.1011 + (1 - rat250) * 0.1920
    Vbon_r <- rat250 * 0.0140 + (1 - rat250) * 0.0267
    Vbra_r <- rat250 * 0.0014 + (1 - rat250) * 0.0027
    Vkid_r <- rat250 * 0.0018 + (1 - rat250) * 0.0035
    Vblo_r <- rat250 * 0.0160 + (1 - rat250) * 0.0304
    Vrob_r <- rat250 * 0.1042 + (1 - rat250) * 0.2003
    Qliv_r <- rat250 * 0.8674 + (1 - rat250) * 1.4037
    Qspl_r <- rat250 * 0.0997 + (1 - rat250) * 0.1614
    Qmus_r <- rat250 * 1.3859 + (1 - rat250) * 2.2428
    Qbon_r <- rat250 * 0.6082 + (1 - rat250) * 0.9842
    Qbra_r <- rat250 * 0.0997 + (1 - rat250) * 0.1614
    Qkid_r <- rat250 * 0.7029 + (1 - rat250) * 1.1375
    Qrob_r <- rat250 * 1.2214 + (1 - rat250) * 1.9765
    GFRref_r <- rat250 * 0.0786 + (1 - rat250) * 0.1272

    # ---- Human: male vs female reference individual (Huisinga 2012).
    Vliv_h <- (1 - SEXF) * 1.8 + SEXF * 1.4
    Vspl_h <- (1 - SEXF) * 0.15 + SEXF * 0.13
    Vmus_h <- (1 - SEXF) * 29 + SEXF * 17.5
    Vbon_h <- (1 - SEXF) * 8.0769 + SEXF * 6
    Vbra_h <- (1 - SEXF) * 1.45 + SEXF * 1.3
    Vkid_h <- (1 - SEXF) * 0.31 + SEXF * 0.275
    Vblo_h <- (1 - SEXF) * 5.3 + SEXF * 3.9
    Vrob_h <- (1 - SEXF) * 25.8197 + SEXF * 29.4374
    Qliv_h <- (1 - SEXF) * 99.45 + SEXF * 95.58
    Qspl_h <- (1 - SEXF) * 11.7 + SEXF * 10.62
    Qmus_h <- (1 - SEXF) * 66.3 + SEXF * 42.48
    Qbon_h <- (1 - SEXF) * 19.5 + SEXF * 17.7
    Qbra_h <- (1 - SEXF) * 46.8 + SEXF * 42.48
    Qkid_h <- (1 - SEXF) * 74.1 + SEXF * 60.18
    Qrob_h <- (1 - SEXF) * 72.15 + SEXF * 84.96
    GFRref_h <- (1 - SEXF) * 6.9191 + SEXF * 6.0451

    # ---- Select species physiology (SPECIES_RAT: 1 = rat, 0 = human).
    isRat <- SPECIES_RAT
    Vliv <- isRat * Vliv_r + (1 - isRat) * Vliv_h
    Vspl <- isRat * Vspl_r + (1 - isRat) * Vspl_h
    Vmus <- isRat * Vmus_r + (1 - isRat) * Vmus_h
    Vbon <- isRat * Vbon_r + (1 - isRat) * Vbon_h
    Vbra <- isRat * Vbra_r + (1 - isRat) * Vbra_h
    Vkid <- isRat * Vkid_r + (1 - isRat) * Vkid_h
    Vblo <- isRat * Vblo_r + (1 - isRat) * Vblo_h
    Vrob <- isRat * Vrob_r + (1 - isRat) * Vrob_h
    Qliv <- isRat * Qliv_r + (1 - isRat) * Qliv_h
    Qspl <- isRat * Qspl_r + (1 - isRat) * Qspl_h
    Qmus <- isRat * Qmus_r + (1 - isRat) * Qmus_h
    Qbon <- isRat * Qbon_r + (1 - isRat) * Qbon_h
    Qbra <- isRat * Qbra_r + (1 - isRat) * Qbra_h
    Qkid <- isRat * Qkid_r + (1 - isRat) * Qkid_h
    Qrob <- isRat * Qrob_r + (1 - isRat) * Qrob_h

    # ======================================================================
    # Individual structural parameters (back-transformed with IIV).
    # ======================================================================
    gut2blo <- exp(lgut2blo + etalgut2blo)
    Klsk <- exp(lpc_liver_spleen_kidney)
    Kmus <- exp(lpc_muscle)
    Kbon <- exp(lpc_bone + etalpc_bone)
    Krob <- 1   # run613 Krob_pop = 1 FIXED (rest of body, Table 3)
    kCit2Mix <- exp(lk_cit2_mix)
    Fbio <- expit(logitfdepot + etalogitfdepot)
    Ilsk <- expit(logitf_uptake_liver_spleen_kidney + etalogitf_uptake_liver_spleen_kidney)
    Imus <- expit(logitf_uptake_muscle)
    Ibon <- expit(logitf_uptake_bone + etalogitf_uptake_bone)
    Ibra <- expit(logitf_uptake_brain)
    Irob <- 1   # run613 Irob_pop = 1 FIXED (rest of body, Table 3)

    # GFR (L/h): reference value x estimated scaling factor, by species.
    GFR_r <- exp(lsf_gfr_rat + etalsf_gfr_rat) * GFRref_r
    GFR_h <- exp(lsf_gfr_human + etalsf_gfr_human) * GFRref_h
    GFR <- isRat * GFR_r + (1 - isRat) * GFR_h

    # ======================================================================
    # First-order uptake (blo2tis, Eq. 5) and release (tis2blo, Eq. 6) rate
    # constants. Brain is a sink (Kbra = Inf, so kbra2blo = 0).
    # ======================================================================
    kblo2liv <- Ilsk * Qliv / Vblo
    kblo2spl <- Ilsk * Qspl / Vblo
    kblo2mus <- Imus * Qmus / Vblo
    kblo2bon <- Ibon * Qbon / Vblo
    kblo2bra <- Ibra * Qbra / Vblo
    kblo2kid <- Ilsk * Qkid / Vblo
    kblo2oth <- Irob * Qrob / Vblo

    kliv2blo <- Qliv / Vliv / Klsk
    kspl2blo <- Qspl / Vspl / Klsk
    kmus2blo <- Qmus / Vmus / Kmus
    kbon2blo <- Qbon / Vbon / Kbon
    kbra2blo <- 0   # brain modelled as a sink (Kbra = Inf)
    kkid2blo <- Qkid / Vkid / Klsk
    koth2blo <- Qrob / Vrob / Krob
    kgut2blo <- gut2blo

    # ======================================================================
    # Renal clearance (Eq. 14): well-stirred, GFR x speciation-weighted
    # ultrafiltrable fraction. Al citrate is fully filtrable (fuCit = 1); the
    # mixed species only ~10% (fuMix = 0.1) (Eq. 13).
    # ======================================================================
    fuCit <- 1   # run613 fuCit_pop = 1 FIXED
    fuMix <- 0.1   # run613 fuMix_pop = 0.1 FIXED
    denomblo <- blood_cit + blood_mix
    fcit <- blood_cit / (denomblo + (denomblo <= 0))
    fmix <- 1 - fcit
    fu_eff <- fcit * fuCit + fmix * fuMix
    CL <- Qkid * fu_eff * GFR / (Qkid + fu_eff * GFR)

    # ======================================================================
    # ODE system (amounts in fid). MLXTRAN al_pk_262.txt; Eqs. (3)-(15).
    # Tissue-to-blood return is split between the citrate and mixed blood
    # species by their current blood fractions (fcit, fmix).
    # ======================================================================
    d/dt(blood_cit) <- kliv2blo * fcit * liver + kspl2blo * fcit * spleen +
      kmus2blo * fcit * muscle + kbon2blo * fcit * bone +
      kbra2blo * fcit * brain + kkid2blo * fcit * kidney +
      koth2blo * fcit * other -
      (kblo2liv + kblo2spl + kblo2mus + kblo2bon + kblo2bra + kblo2kid + kblo2oth) * blood_cit -
      kCit2Mix * blood_cit - CL / Vblo * blood_cit
    d/dt(blood_mix) <- kliv2blo * fmix * liver + kspl2blo * fmix * spleen +
      kmus2blo * fmix * muscle + kbon2blo * fmix * bone +
      kbra2blo * fmix * brain + kkid2blo * fmix * kidney +
      koth2blo * fmix * other -
      (kblo2liv + kblo2spl + kblo2mus + kblo2bon + kblo2bra + kblo2kid + kblo2oth) * blood_mix +
      kCit2Mix * blood_cit - CL / Vblo * blood_mix +
      kgut2blo * Fbio * depot
    d/dt(depot) <- -kgut2blo * depot
    d/dt(liver) <- kblo2liv * (blood_cit + blood_mix) - kliv2blo * liver
    d/dt(spleen) <- kblo2spl * (blood_cit + blood_mix) - kspl2blo * spleen
    d/dt(muscle) <- kblo2mus * (blood_cit + blood_mix) - kmus2blo * muscle
    d/dt(bone) <- kblo2bon * (blood_cit + blood_mix) - kbon2blo * bone
    d/dt(brain) <- kblo2bra * (blood_cit + blood_mix) - kbra2blo * brain
    d/dt(kidney) <- kblo2kid * (blood_cit + blood_mix) - kkid2blo * kidney
    d/dt(other) <- kblo2oth * (blood_cit + blood_mix) - koth2blo * other
    d/dt(urine) <- CL / Vblo * (blood_cit + blood_mix)

    # ======================================================================
    # Observations (fractions of ingested dose). Plasma equals whole blood
    # because erythrocyte Al was assumed negligible, i.e. A_pla = A_blo
    # (Eq. 16 with BP = 1 - Hct).
    # ======================================================================
    Blo <- blood_cit + blood_mix
    Apla <- Blo
    Ablo <- Blo
    Aliv <- liver
    Aspl <- spleen
    Amus <- muscle
    Abon <- bone
    Abra <- brain
    Akid <- kidney
    Auri <- urine

    Apla ~ lnorm(expSd_Apla)
    Ablo ~ lnorm(expSd_Ablo)
    Aliv ~ lnorm(expSd_Aliv)
    Aspl ~ lnorm(expSd_Aspl)
    Amus ~ lnorm(expSd_Amus)
    Abon ~ lnorm(expSd_Abon)
    Abra ~ lnorm(expSd_Abra)
    Akid ~ lnorm(expSd_Akid)
    Auri ~ lnorm(expSd_Auri)
  })
}
