Frymoyer_2017_infliximab <- function() {
  description <- "Two-compartment population PK model of intravenous infliximab in children and adults with Crohn's disease (Frymoyer 2017; structural model and parameter values from the Fasanmade et al. REACH + ACCENT I analysis reproduced in Frymoyer 2017 Methods)"
  reference <- paste(
    "Frymoyer A, Hoekman DR, Piester TL, de Meij TG, Hummel TZ, Benninga MA,",
    "Kindermann A, Park KT. Application of population pharmacokinetic modeling",
    "for individualized infliximab dosing strategies in Crohn disease.",
    "J Pediatr Gastroenterol Nutr. 2017;65(6):639-645.",
    "doi:10.1097/MPG.0000000000001620.",
    "Structural model and parameter values were originally developed by",
    "Fasanmade et al. from 112 children in the REACH pediatric Crohn's disease",
    "trial and 580 adults in the ACCENT I adult Crohn's disease trial",
    "(reference 3 of Frymoyer 2017); Frymoyer 2017 reproduces the equations",
    "and final parameter estimates verbatim in its Methods (Model Evaluation)",
    "section and externally validates the model in 34 Dutch children with",
    "Crohn's disease.",
    sep = " "
  )
  vignette <- "Frymoyer_2017_infliximab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. Derived mechanically; verified = FALSE means it has
  # NOT been checked against the source paper.
  compartmentData <- list(
    central = list(analyte = "infliximab", units = "mg", specimen = "plasma", verified = FALSE),
    peripheral1 = list(analyte = "infliximab", units = "mg", specimen = "plasma", verified = FALSE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL, Vc, and Vp; the source equations are written on per-kilogram CL/V values with reference 65 kg, with per-kg exponents of -0.313 (CL), -0.233 (Vc) and -0.588 (Vp) (Frymoyer 2017 p. 640). Multiplying by WT to obtain total CL (L/day) and total V (L) adds 1 to each, so cov_wt_cl = 1 + (-0.313) = 0.687, cov_wt_vc = 1 + (-0.233) = 0.767 and cov_wt_vp = 1 + (-0.588) = 0.412 are the exponents on the total parameters; Q is a constant per-kg value, giving a total-Q exponent of 1.0.",
      source_name = "WT"
    ),
    ALB = list(
      description = "Serum albumin (baseline; treated as static covariate in Frymoyer 2017)",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL; normalized as ALB/4.1 per Frymoyer 2017 Methods equation. Reference value 4.1 g/dL. Unit g/dL (US convention) -- distinct from g/L used by other infliximab popPK papers (Hanzel 2021).",
      source_name = "ALB"
    ),
    ADA_POS = list(
      description = "Anti-drug antibody positivity (antibodies to infliximab)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ADA-negative)",
      notes = "Power-of-coefficient effect on CL: CL_typ * 1.292^ADA_POS (i.e. +29.2% when ADA-positive). Source paper labels this covariate 'ATI' (antibodies to infliximab); renamed to canonical ADA_POS per data-raw/registers/covariates/.",
      source_name = "ATI"
    ),
    CONMED_IMMUNOMOD = list(
      description = "Concomitant immunomodulator therapy (any of: purine analogue (azathioprine, 6-mercaptopurine) or methotrexate)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant immunomodulator)",
      notes = "Power-of-coefficient effect on CL: CL_typ * 0.863^CONMED_IMMUNOMOD (i.e. -13.7% when on an immunomodulator). Composite of CONMED_AZA, CONMED_MP, and CONMED_MTX -- the source paper pools all three under the single 'IMM' indicator (Table 1 footnote: 'Concomitant immunomodulation refers to purine-analogue or methotrexate.'). Source paper labels this covariate 'IMM'; renamed to canonical CONMED_IMMUNOMOD per data-raw/registers/covariates/.",
      source_name = "IMM"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 692L,
    n_studies = 2L,
    age_range = "Pediatric (REACH, n = 112) and adult (ACCENT I, n = 580); REACH enrolled subjects 6-17 years and ACCENT I enrolled adults 18-65 years.",
    weight_range = "Not reported in Frymoyer 2017; reference value used by the model is 65 kg.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported in Frymoyer 2017 for the model-development cohort.",
    disease_state = "Moderate-to-severe Crohn's disease (pooled REACH pediatric and ACCENT I adult trials).",
    dose_range = "5-10 mg/kg IV infusion at induction (weeks 0, 2, 6) followed by maintenance every 8 weeks (ACCENT I and REACH design).",
    regions = "Multi-regional pivotal trials of infliximab in Crohn's disease.",
    notes = paste(
      "The structural PK model and parameter values were originally developed by",
      "Fasanmade et al. (reference 3 of Frymoyer 2017) by pooling 112 children",
      "from the REACH trial (Moderate-to-Severe Crohn's Disease in Pediatric",
      "Subjects) and 580 adults from the ACCENT I trial. Frymoyer 2017 reproduces",
      "the model's equations and final parameter estimates verbatim in its Methods",
      "(Model Evaluation) section. The validation cohort in Frymoyer 2017 itself",
      "(n = 34 Dutch children with Crohn's disease, median age 14.9 y, median",
      "weight 53 kg, 38% female, median albumin 4.3 g/dL, 12% ADA-positive,",
      "44% on concomitant immunomodulator) is used to assess the predictive",
      "performance of the model, not to develop or update its parameters.",
      "Reference covariate values for the typical subject: WT = 65 kg,",
      "ALB = 4.1 g/dL, ADA-negative (ATI = 0), no concomitant immunomodulator",
      "(IMM = 0).",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- typical total CL (L/day) and total volumes (L)
    # for the reference subject (WT = 65 kg, ALB = 4.1 g/dL, ADA-negative, no
    # concomitant immunomodulator). The source equations (Frymoyer 2017 p. 640,
    # Methods "Model Evaluation") are stated on a per-kilogram basis:
    #   CL (mL/kg/day) = 5.42 * (WT/65)^(-0.313) * (ALB/4.1)^(-0.855)
    #                       * 0.863^IMM * 1.292^ATI
    #   Vc (mL/kg)     = 52.4 * (WT/65)^(-0.233)
    #   Vp (mL/kg)     = 19.6 * (WT/65)^(-0.588)
    #   Q  (mL/kg/day) = 2.26  (constant per-kg)
    # The typical-value parameters here are the per-kg values multiplied by the
    # reference weight 65 kg, then converted to L (or L/day):
    #   lcl = log(5.42 * 65 / 1000) = log(0.3523 L/day)
    #   lvc = log(52.4 * 65 / 1000) = log(3.406 L)
    #   lvp = log(19.6 * 65 / 1000) = log(1.274 L)
    #   lq  = log(2.26 * 65 / 1000) = log(0.1469 L/day)
    lcl <- log(0.3523); label("Clearance for the reference subject (L/day)")          # Frymoyer 2017 Methods (CL equation): 5.42 mL/kg/day * 65 kg / 1000
    lvc <- log(3.406);  label("Central volume of distribution for the reference subject (L)")     # Frymoyer 2017 Methods (Vc equation): 52.4 mL/kg * 65 kg / 1000
    lvp <- log(1.274);  label("Peripheral volume of distribution for the reference subject (L)")  # Frymoyer 2017 Methods (Vp equation): 19.6 mL/kg * 65 kg / 1000
    lq  <- log(0.1469); label("Inter-compartmental clearance for the reference subject (L/day)")   # Frymoyer 2017 Methods: 2.26 mL/kg/day * 65 kg / 1000

    # Covariate effect parameters. Frymoyer 2017 prints the body-weight
    # exponents on the per-kg CL / Vc / Vp; multiplying by WT to obtain the
    # total parameter adds 1, so each cov_wt_* below is written as
    # 1 + (printed per-kg exponent) and is the exponent on the total parameter.
    #
    # Errata: the three per-kg exponents are NEGATIVE in the rendered equations
    # (p. 640: (WT/65 kg)^-0.313, ^-0.233, ^-0.588). The PDF's text layer does
    # not carry the equations, so a text extraction reads the exponents without
    # their signs. Kim 2025's NONMEM code for the same Fasanmade model
    # (Kim_2025_infliximab_fasanmade_combined) also has them negative.
    cov_wt_cl  <- 1 + (-0.313); label("Power exponent of body weight on CL, WT/65 scaling (unitless)")  # Frymoyer 2017 p. 640 CL equation: per-kg exponent -0.313; 1 + converts it to the exponent on total CL
    cov_wt_vc  <- 1 + (-0.233); label("Power exponent of body weight on Vc, WT/65 scaling (unitless)")  # Frymoyer 2017 p. 640 Vc equation: per-kg exponent -0.233; 1 + converts it to the exponent on total Vc
    cov_wt_vp  <- 1 + (-0.588); label("Power exponent of body weight on Vp, WT/65 scaling (unitless)")  # Frymoyer 2017 p. 640 Vp equation: per-kg exponent -0.588; 1 + converts it to the exponent on total Vp
    cov_alb_cl <- -0.855; label("Power exponent of serum albumin on CL, ALB/4.1 scaling (unitless)")                     # Frymoyer 2017 Methods (CL equation)
    cov_imm_cl <-  0.863; label("Concomitant-immunomodulator power-of-coefficient on CL, cov_imm_cl^IMM; -13.7% (unitless)")  # Frymoyer 2017 Methods (CL equation)
    cov_ada_cl <-  1.292; label("ATI power-of-coefficient on CL, cov_ada_cl^ADA_POS; +29.2% when ADA-positive (unitless)")    # Frymoyer 2017 Methods (CL equation)

    # Inter-individual variability (diagonal). Frymoyer 2017 Methods reports the
    # IIV as an exponential error model with %CV; the on-log-scale variance is
    # omega^2 = log(1 + CV^2). %CV values: 30.7% (CL), 12.6% (Vc), 55.3% (Vp).
    #   var_cl = log(1 + 0.307^2) = 0.09007
    #   var_vc = log(1 + 0.126^2) = 0.01575
    #   var_vp = log(1 + 0.553^2) = 0.26682
    etalcl ~ log(1 + 0.307^2)  # Frymoyer 2017 Methods: 30.7% CV on CL
    etalvc ~ 0.01575   # Frymoyer 2017 Methods: 12.6% CV on Vc
    etalvp ~ log(1 + 0.553^2)  # Frymoyer 2017 Methods: 55.3% CV on Vp

    # Residual error -- combined proportional (29.2% CV) + additive
    # (SD 0.371 ug/mL) per Frymoyer 2017 Methods.
    propSd <- 0.292;  label("Proportional residual error (fraction)")   # Frymoyer 2017 Methods
    addSd  <- 0.371;  label("Additive residual error (ug/mL)")          # Frymoyer 2017 Methods
  })
  model({
    # SI -> US-convention unit conversion (canonical ALB is in SI g/L per the
    # 2026-06-19 register standardization audit; the original calibration
    # used the g/dL reference value, so convert inline here).
    alb_gdL <- ALB * 0.1  # SI g/L -> US-convention g/dL (factor 0.1)

    # Individual PK parameters. Reference subject: WT = 65 kg, alb_gdL = 4.1 g/dL,
    # ADA-negative, no concomitant immunomodulator. Covariate forms per
    # Frymoyer 2017 Methods (Model Evaluation):
    #   CL (mL/kg/day) = 5.42 * (WT/65)^(-0.313) * (alb_gdL/4.1)^(-0.855)
    #                       * 0.863^IMM * 1.292^ATI
    #   Vc (mL/kg)     = 52.4 * (WT/65)^(-0.233)
    #   Vp (mL/kg)     = 19.6 * (WT/65)^(-0.588)
    #   Q  (mL/kg/day) = 2.26  (constant)
    # Multiplying the per-kg parameters by WT adds 1 to each weight exponent;
    # cov_wt_cl / cov_wt_vc / cov_wt_vp in ini() already include it, so they are the
    # exponents on the total parameters:
    #   CL (L/day) = CL_typ * (WT/65)^cov_wt_cl * (alb_gdL/4.1)^cov_alb_cl
    #                  * cov_imm_cl^IMM * cov_ada_cl^ADA_POS
    #   Vc (L)     = Vc_typ * (WT/65)^cov_wt_vc
    #   Vp (L)     = Vp_typ * (WT/65)^cov_wt_vp
    #   Q  (L/day) = Q_typ  * (WT/65)
    cl <- exp(lcl + etalcl) *
      (WT / 65)^cov_wt_cl *
      (alb_gdL / 4.1)^cov_alb_cl *
      cov_imm_cl^CONMED_IMMUNOMOD *
      cov_ada_cl^ADA_POS
    vc <- exp(lvc + etalvc) * (WT / 65)^cov_wt_vc
    vp <- exp(lvp + etalvp) * (WT / 65)^cov_wt_vp
    q  <- exp(lq)           * (WT / 65)

    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # Two-compartment model (IV infusion administered to the central compartment).
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                   k12 * central - k21 * peripheral1

    # Concentration: dose in mg, volume in L -> mg/L = ug/mL
    Cc <- central / vc

    Cc ~ add(addSd) + prop(propSd)
  })
}
