GawronskaSzklarz_2012_pantoprazole <- function() {
  description <- "Two-compartment population PK model with first-order absorption and an absorption lag time for single-dose oral pantoprazole (40 mg) in 32 healthy Polish Caucasian adult volunteers selected by CYP2C19 genotype (Gawronska-Szklarz 2012). Apparent oral clearance carries multiplicative CYP2C19 genotype factors for *1/*2 (CL/F 8 L/h), *2/*2 (3.68 L/h) and *17/*17 (31.13 L/h) against the 12.5 L/h typical value shared by *1/*1, *1/*17 and *2/*17, which backward elimination pooled into the reference. Exponential inter-individual variability on CL/F, Vc/F, ka and the lag time; combined proportional plus additive residual error."
  reference <- paste(
    "Gawronska-Szklarz B, Adamiak-Giera U, Wyska E, Kurzawski M,",
    "Gornik W, Kaldonska M, Drozdzik M.",
    "CYP2C19 polymorphism affects single-dose pharmacokinetics of oral",
    "pantoprazole in healthy volunteers.",
    "Eur J Clin Pharmacol. 2012;68(9):1267-1274.",
    "doi:10.1007/s00228-012-1252-3.",
    sep = " "
  )
  vignette <- "GawronskaSzklarz_2012_pantoprazole"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    CYP2C19_IM = list(
      description = "CYP2C19 *1/*2 genotype indicator (intermediate metabolizer, restricted to *1/*2 in this model)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (*1/*1, *1/*17 and *2/*17 pooled at the 12.5 L/h reference; *2/*2 and *17/*17 carry their own indicators)",
      notes = paste(
        "Gawronska-Szklarz 2012 covariate G1 (genotype *1/*2) in the",
        "Methods equation TVCL/F = theta1 x theta2^G1 x ... x theta6^G5.",
        "In this model the indicator is 1 for *1/*2 ONLY. The *2/*17",
        "diplotype, which CPIC classifies as an intermediate metabolizer,",
        "had its own covariate G3 removed by backward elimination (Results",
        "and Table 3), so *2/*17 subjects take the reference clearance and",
        "must be coded CYP2C19_IM = 0. Cohort: 6 of 32 subjects were *1/*2",
        "(Table 1)."
      ),
      source_name = "G1 (CYP2C19 *1/*2)"
    ),
    CYP2C19_PM = list(
      description = "CYP2C19 *2/*2 genotype indicator (poor metabolizer)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (*1/*1, *1/*17 and *2/*17 pooled at the 12.5 L/h reference)",
      notes = paste(
        "Gawronska-Szklarz 2012 covariate G4 (genotype *2/*2). Only 2 of",
        "the 32 subjects (both male) were *2/*2 (Table 1); the *3 allele was",
        "not genotyped, so *2/*2 is the only poor-metabolizer diplotype the",
        "model resolves."
      ),
      source_name = "G4 (CYP2C19 *2/*2)"
    ),
    CYP2C19_UM = list(
      description = "CYP2C19 *17/*17 genotype indicator (ultrarapid metabolizer, restricted to *17/*17 in this model)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (*1/*1, *1/*17 and *2/*17 pooled at the 12.5 L/h reference)",
      notes = paste(
        "Gawronska-Szklarz 2012 covariate G5 (genotype *17/*17). The",
        "indicator is 1 for *17/*17 ONLY (the CPIC ultrarapid class). The",
        "*1/*17 rapid metabolizers had their own covariate G2 removed by",
        "backward elimination (Results and Table 3), so they take the",
        "reference clearance and must be coded CYP2C19_UM = 0; CYP2C19_RM",
        "is not used. Cohort: 6 of 32 subjects were *17/*17 (Table 1)."
      ),
      source_name = "G5 (CYP2C19 *17/*17)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; 'None of other covariates, such as age, gender, and body weight significantly influenced any of the pharmacokinetic parameters of pantoprazole (data not shown)' (Gawronska-Szklarz 2012 Results). Cohort 20-26 years (Table 1).",
      source_name = "age"
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened and not retained (Gawronska-Szklarz 2012 Results, data not shown).",
      source_name = "gender"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened and not retained (Gawronska-Szklarz 2012 Results, data not shown). Cohort 52-96 kg (Table 1).",
      source_name = "body weight"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "pantoprazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "pantoprazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "pantoprazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 32L,
    n_studies = 1L,
    age_range = "20-26 years (Table 1, per-genotype ranges)",
    weight_range = "52-96 kg (Table 1, per-genotype ranges)",
    sex_female_pct = 46.9,
    race_ethnicity = c(White = 100),
    disease_state = "Healthy volunteers",
    dose_range = "40 mg pantoprazole, single oral dose",
    regions = "Poland (Szczecin)",
    genotype_counts = c(
      "*1/*1" = 6L,
      "*1/*2" = 6L,
      "*1/*17" = 6L,
      "*2/*2" = 2L,
      "*2/*17" = 6L,
      "*17/*17" = 6L
    ),
    nonmem_method = "NONMEM V level 1.1, first-order (FO) estimation with post hoc individual estimates (ADVAN4 TRANS4)",
    notes = paste(
      "Subjects were recruited from 120 genotyped healthy unrelated",
      "Caucasian Polish volunteers (rs4244285 for *2, rs12248560 for *17;",
      "*3 and other alleles were not assayed). 15 of the 32 were female",
      "(Table 1: 3 per group except *2/*2, which was 2 males). Pantoprazole",
      "was assayed by HPLC-UV, LLOQ 0.025 mg/L. The formulation and the",
      "sampling times are not reported; Figure 1 shows sampling to 24 h."
    )
  )

  ini({
    # ===== Structural PK (Gawronska-Szklarz 2012 Table 4, final model) =====
    # Typical values for the reference genotypes *1/*1, *1/*17 and *2/*17.
    lcl <- log(12.5);  label("Apparent oral clearance CL/F, reference genotypes (L/h)")  # Table 4: CL/F = 12.5 L/h, RSE 8.88%
    lvc <- log(8.66);  label("Apparent central volume Vc/F (L)")                          # Table 4: Vc/F = 8.66 L, RSE 35.80%
    lka <- log(1.09);  label("First-order absorption rate constant ka (1/h)")             # Table 4: ka = 1.09 1/h, RSE 28.44%
    ltlag <- log(1.45); label("Absorption lag time tlag (h)")                             # Table 4: tlag = 1.45 h, RSE 0.99%
    lq <- log(3.34);   label("Apparent intercompartmental clearance Q/F (L/h)")           # Table 4: Q/F = 3.34 L/h, RSE 15.12%
    lvp <- log(18.3);  label("Apparent peripheral volume Vp/F (L)")                       # Table 4: Vp/F = 18.3 L, RSE 27.05%

    # ===== CYP2C19 genotype factors on CL/F =====
    # Methods equation: TVCL/F = theta1 x theta2^G1 x ... x theta6^G5.
    # Table 4 does not print the final-model genotype thetas; the Results
    # print the per-genotype typical CL/F, and each factor is that value
    # divided by the 12.5 L/h reference.
    cov_cyp2c19_im_cl <- 0.64;   label("Multiplicative factor on CL/F for CYP2C19 *1/*2 (unitless)")    # Results: '*1/*2 genotype was 8 L/h'; 8 / 12.5 = 0.64
    cov_cyp2c19_pm_cl <- 0.2944; label("Multiplicative factor on CL/F for CYP2C19 *2/*2 (unitless)")    # Results and Abstract: *2/*2 CL/F 3.68 L/h; 3.68 / 12.5 = 0.2944
    cov_cyp2c19_um_cl <- 2.4904; label("Multiplicative factor on CL/F for CYP2C19 *17/*17 (unitless)")  # Results and Abstract: *17/*17 CL/F 31.13 L/h; 31.13 / 12.5 = 2.4904

    # ===== Inter-individual variability (Table 4, %CV) =====
    # Exponential IIV; omega^2 = log(CV^2 + 1).
    etalcl ~ 0.12135     # Table 4 'etaCL/F' 35.92 %CV: log(1 + 0.3592^2)
    etalvc ~ 0.81537     # Table 4 'etaV/F' 112.25 %CV (on Vc/F per Results): log(1 + 1.1225^2)
    etalka ~ 0.0036295   # Table 4 'etaka' 6.03 %CV: log(1 + 0.0603^2)
    etaltlag ~ 0.00036857 # Table 4 'etatlag' 1.92 %CV: log(1 + 0.0192^2)

    # ===== Residual error (Table 4) =====
    propSd <- 0.4013; label("Proportional residual error (fraction)") # Table 4: sigma1 = 40.13 %CV
    addSd <- 0.07;    label("Additive residual error (mg/L)")         # Table 4: sigma2 = 0.07 mg/L
  })
  model({
    # ----- CYP2C19 genotype effect on CL/F -----
    # *1/*1, *1/*17 and *2/*17 are the reference (all indicators 0).
    cov_cl <- cov_cyp2c19_im_cl^CYP2C19_IM *
      cov_cyp2c19_pm_cl^CYP2C19_PM *
      cov_cyp2c19_um_cl^CYP2C19_UM

    # ----- Individual parameters -----
    cl <- exp(lcl + etalcl) * cov_cl
    vc <- exp(lvc + etalvc)
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag + etaltlag)
    q <- exp(lq)
    vp <- exp(lvp)

    # ----- Micro-constants -----
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ----- ODE system (ADVAN4 TRANS4) -----
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    # ----- Observation and error -----
    # Dose in mg and volumes in L give mg/L, the paper's assay units.
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
