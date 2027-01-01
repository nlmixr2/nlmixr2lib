Nguyen_2026_bnt141_mouse <- function() {
  description <- "Preclinical (mouse). Single-species translational mechanistic PK model for BNT141, an intravenous lipid-nanoparticle (LNP) formulated mRNA encoding RiboMab01 (full IgG1, zolbetuximab sequence, anti-CLDN18.2). The dosed mRNA-LNP amount is eliminated first-order and drives first-order translation of RiboMab01 without being consumed; RiboMab01 follows two-compartment disposition. Parameters are per kg of the 0.025 kg reference mouse; the paper's fixed single-species allometric exponents project them to other body weights (WT = 70 reproduces the human prediction from mouse data)."
  reference <- paste(
    "Nguyen TNT, Chang PK-Y, Panorchan P, Sahin U, Tureci O, Wu S-P.",
    "Application of Allometric Scaling and Translational Modeling to Predict",
    "Human Pharmacokinetics of mRNA-Encoded Antibodies.",
    "Mol Pharm. 2026;23(6):3254-3264. doi:10.1021/acs.molpharmaceut.5c01615.",
    "Structure from Table 2 (eqs 2-4); mouse estimates from Supporting",
    "Information Table S3; projection exponents from Results, Interspecies",
    "Translational Mechanistic Modeling.",
    sep = " "
  )
  vignette <- "Nguyen_2026_mRNA_encoded_antibodies"

  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ug/mL"
  )

  # The mRNA-LNP (state M) is the dosed entity.
  dosing <- "lnp_mrna"

  # `lnp_mrna` is the paper's state M, the translationally active mRNA-LNP
  # amount; translation does not consume it, so it is not an absorption depot.
  paper_specific_compartments <- c("lnp_mrna")

  compartmentData <- list(
    lnp_mrna = list(
      analyte = "BNT141 mRNA-LNP (translationally active amount, M)",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    central = list(
      analyte = "translated RiboMab01 (A1)",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "translated RiboMab01 (A2)",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Set WT = 0.025 (the typical mouse weight of the Methods) to reproduce the fitted mouse model. Other weights apply the paper's single-species exponents to the 0.025 kg reference: -0.10 on the mRNA-LNP elimination rate, -0.51 on the translation rate, 0.80 on CL, 1 on V1 and V2, 0.65 on Q.",
      source_name = "W"
    )
  )

  population <- list(
    species = "mouse",
    n_subjects = "not reported",
    n_studies = 1L,
    weight_range = "Typical mouse weight 0.025 kg (Methods).",
    disease_state = "Healthy mice.",
    dose_range = "Single intravenous BNT141 0.04, 0.12, 0.4 or 1.2 mg/kg (Figure 4).",
    notes = "Fitted in NONMEM 7.4 (FOCE with interaction) to mouse data only; IIV and residual-error estimates are not reported, so the packaged model carries typical values only and a fixed zero residual error. The paper used this fit with the projection exponents to predict patient exposure (Figure 6A, Table 4)."
  )

  paper_specific_parameters <- c("lktranslation")

  ini({
    # Table S3, mouse column. Units are per kg: each value is multiplied by
    # the 0.025 kg reference weight to give the per-animal parameter.
    lkel_mrna <- log(1.36)
    label("mRNA-LNP first-order elimination rate constant per kg of reference mouse (1/h/kg)") # Table S3, mouse k elimination,mRNA = 1.36 (13% RSE)
    lktranslation <- log(36.9)
    label("RiboMab01 translation rate per amount of mRNA-LNP per kg of reference mouse (1/h/kg)") # Table S3, mouse k translate = 36.9 (11% RSE)
    lcl <- log(1.06)
    label("RiboMab01 clearance per kg (mL/h/kg)") # Table S3, mouse CL Ab = 1.06 (20% RSE)
    lvc <- fixed(log(44.2))
    label("RiboMab01 central volume per kg (mL/kg)") # Table S3, mouse V1 = 44.2 (fixed, recombinant RiboMab01 mouse value, Table S1)
    lvp <- fixed(log(41.8))
    label("RiboMab01 peripheral volume per kg (mL/kg)") # Table S3, mouse V2 = 41.8 (fixed, recombinant RiboMab01 mouse value, Table S1)
    lq <- log(0.072)
    label("RiboMab01 intercompartmental clearance per kg (mL/h/kg)") # Table S3, mouse Q Ab = 0.072 (22% RSE)

    # Single-species projection exponents (Results, Interspecies Translational
    # Mechanistic Modeling): averages of the Table 3 estimates, or standard
    # antibody values.
    cov_wt_kel_mrna <- fixed(-0.10)
    label("Single-species allometric exponent on the mRNA-LNP elimination rate constant (unitless)") # Results: -0.10, mean of Table 3 exponents
    cov_wt_ktranslation <- fixed(-0.51)
    label("Single-species allometric exponent on the translation rate, mouse-based projection (unitless)") # Results: -0.51, mean of Table 3 exponents
    cov_wt_cl <- fixed(0.80)
    label("Single-species allometric exponent on RiboMab01 clearance (unitless)") # Results: 0.80, mean of Table 3 exponents
    cov_wt_vc <- fixed(1)
    label("Single-species allometric exponent on RiboMab01 central volume (unitless)") # Results: 1 for V1 and V2
    cov_wt_vp <- fixed(1)
    label("Single-species allometric exponent on RiboMab01 peripheral volume (unitless)") # Results: 1 for V1 and V2
    cov_wt_q <- fixed(0.65)
    label("Single-species allometric exponent on RiboMab01 intercompartmental clearance (unitless)") # Results: 0.65 for Q

    propSd <- fixed(0)
    label("Proportional residual SD on RiboMab01; not reported in the source (fraction)") # not reported
  })

  model({
    # Typical mouse weight used in the fit (Methods, Simple Allometry of
    # Pharmacokinetic Parameters).
    wt_ref <- 0.025

    kel_mrna <- exp(lkel_mrna) * wt_ref * (WT / wt_ref)^cov_wt_kel_mrna
    ktranslation <- exp(lktranslation) * wt_ref * (WT / wt_ref)^cov_wt_ktranslation
    cl <- exp(lcl) * wt_ref * (WT / wt_ref)^cov_wt_cl
    vc <- exp(lvc) * wt_ref * (WT / wt_ref)^cov_wt_vc
    vp <- exp(lvp) * wt_ref * (WT / wt_ref)^cov_wt_vp
    q <- exp(lq) * wt_ref * (WT / wt_ref)^cov_wt_q

    # Table 2, eqs 2-4. The mRNA-LNP is not consumed by translation.
    d/dt(lnp_mrna) <- -kel_mrna * lnp_mrna
    d/dt(central) <- ktranslation * lnp_mrna - cl * central / vc -
      q * (central / vc - peripheral1 / vp)
    d/dt(peripheral1) <- q * (central / vc - peripheral1 / vp)

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
