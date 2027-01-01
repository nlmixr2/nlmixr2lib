Nguyen_2026_mrna1944_nhp <- function() {
  description <- "Preclinical (nonhuman primate). Single-species translational mechanistic PK model for mRNA-1944, an intravenous lipid-nanoparticle (LNP) formulated mRNA encoding CHKV-24 (a full IgG1 antibody against chikungunya virus). The dosed mRNA-LNP amount is eliminated first-order and drives first-order translation of CHKV-24 without being consumed; CHKV-24 follows two-compartment disposition. Parameters are per kg of the 2.5 kg reference NHP; the paper's fixed single-species allometric exponents project them to other body weights (WT = 70 reproduces the external-validation human prediction from NHP data)."
  reference <- paste(
    "Nguyen TNT, Chang PK-Y, Panorchan P, Sahin U, Tureci O, Wu S-P.",
    "Application of Allometric Scaling and Translational Modeling to Predict",
    "Human Pharmacokinetics of mRNA-Encoded Antibodies.",
    "Mol Pharm. 2026;23(6):3254-3264. doi:10.1021/acs.molpharmaceut.5c01615.",
    "Structure from Table 2 (eqs 2-4); NHP estimates from Supporting",
    "Information Table S5; projection exponents from Results, Interspecies",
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
      analyte = "mRNA-1944 mRNA-LNP (translationally active amount, M)",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    central = list(
      analyte = "translated CHKV-24 (A1)",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "translated CHKV-24 (A2)",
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
      notes = "Set WT = 2.5 (the typical NHP weight of the Methods) to reproduce the fitted NHP model. Other weights apply the paper's single-species exponents to the 2.5 kg reference: -0.10 on the mRNA-LNP elimination rate, 0 on the translation rate, 0.80 on CL, 1 on V1 and V2, 0.65 on Q.",
      source_name = "W"
    )
  )

  population <- list(
    species = "nonhuman primate (species not stated in the source)",
    n_subjects = "not reported",
    n_studies = 1L,
    weight_range = "Typical NHP weight 2.5 kg (Methods).",
    disease_state = "Healthy nonhuman primates (preclinical CHKV-24 data were available only in NHP).",
    dose_range = "Intravenous mRNA-1944 0.1, 0.3 (single or two doses) or 0.6 mg/kg (Figure 7); external validation dataset (NCT03829384).",
    notes = "Fitted in NONMEM 7.4 (FOCE with interaction) to NHP data only; IIV and residual-error estimates are not reported, so the packaged model carries typical values only and a fixed zero residual error. The paper used this external-validation fit with the projection exponents to predict human exposure (Figure 7, Table 4)."
  )

  paper_specific_parameters <- c("lktranslation")

  ini({
    # Table S5, NHP column. Units are per kg: each value is multiplied by
    # the 2.5 kg reference weight to give the per-animal parameter.
    lkel_mrna <- log(0.037)
    label("mRNA-LNP first-order elimination rate constant per kg of reference NHP (1/h/kg)") # Table S5, NHP k elimination,mRNA = 0.037 (15% RSE)
    lktranslation <- log(0.020)
    label("CHKV-24 translation rate per amount of mRNA-LNP per kg of reference NHP (1/h/kg)") # Table S5, NHP k translate = 0.020 (31% RSE)
    lcl <- log(0.079)
    label("CHKV-24 clearance per kg (mL/h/kg)") # Table S5, NHP CL Ab = 0.079 (21% RSE)
    lvc <- fixed(log(44.3))
    label("CHKV-24 central volume per kg (mL/kg)") # Table S5, NHP V1 = 44.3 (fixed, median monoclonal antibody value, footnote a)
    lvp <- fixed(log(40.0))
    label("CHKV-24 peripheral volume per kg (mL/kg)") # Table S5, NHP V2 = 40.0 (fixed, median monoclonal antibody value, footnote a)
    lq <- log(0.035)
    label("CHKV-24 intercompartmental clearance per kg (mL/h/kg)") # Table S5, NHP Q Ab = 0.035 (37% RSE)

    # Single-species projection exponents (Results, Interspecies Translational
    # Mechanistic Modeling): averages of the Table 3 estimates, or standard
    # antibody values.
    cov_wt_kel_mrna <- fixed(-0.10)
    label("Single-species allometric exponent on the mRNA-LNP elimination rate constant (unitless)") # Results: -0.10, mean of Table 3 exponents
    cov_wt_ktranslation <- fixed(0)
    label("Single-species allometric exponent on the translation rate, NHP-based projection (unitless)") # Results: no adjustment (exponent 0) for NHP-based projection
    cov_wt_cl <- fixed(0.80)
    label("Single-species allometric exponent on CHKV-24 clearance (unitless)") # Results: 0.80, mean of Table 3 exponents
    cov_wt_vc <- fixed(1)
    label("Single-species allometric exponent on CHKV-24 central volume (unitless)") # Results: 1 for V1 and V2
    cov_wt_vp <- fixed(1)
    label("Single-species allometric exponent on CHKV-24 peripheral volume (unitless)") # Results: 1 for V1 and V2
    cov_wt_q <- fixed(0.65)
    label("Single-species allometric exponent on CHKV-24 intercompartmental clearance (unitless)") # Results: 0.65 for Q

    propSd <- fixed(0)
    label("Proportional residual SD on CHKV-24; not reported in the source (fraction)") # not reported
  })

  model({
    # Typical NHP weight used in the fit (Methods, Simple Allometry of
    # Pharmacokinetic Parameters).
    wt_ref <- 2.5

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
