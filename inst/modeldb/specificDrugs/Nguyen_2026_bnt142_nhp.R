Nguyen_2026_bnt142_nhp <- function() {
  description <- "Preclinical (nonhuman primate). Single-species translational mechanistic PK model for BNT142, an intravenous lipid-nanoparticle (LNP) formulated mRNA encoding RiboMab02.1 (bispecific Fab-scFv CLDN6 x CD3 T-cell engager). The dosed mRNA-LNP amount is eliminated first-order and drives first-order translation of RiboMab02.1 without being consumed; RiboMab02.1 follows one-compartment disposition (only one elimination phase observed). Parameters are per kg of the 2.5 kg reference NHP; the paper's fixed single-species allometric exponents project them to other body weights (WT = 70 reproduces the human prediction from NHP data)."
  reference <- paste(
    "Nguyen TNT, Chang PK-Y, Panorchan P, Sahin U, Tureci O, Wu S-P.",
    "Application of Allometric Scaling and Translational Modeling to Predict",
    "Human Pharmacokinetics of mRNA-Encoded Antibodies.",
    "Mol Pharm. 2026;23(6):3254-3264. doi:10.1021/acs.molpharmaceut.5c01615.",
    "Structure from Table 2 (eqs 2-3, no peripheral compartment); NHP",
    "estimates from Supporting Information Table S4; projection exponents",
    "from Results, Interspecies Translational Mechanistic Modeling.",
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
      analyte = "BNT142 mRNA-LNP (translationally active amount, M)",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    central = list(
      analyte = "translated RiboMab02.1 (A1)",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Set WT = 2.5 (the typical NHP weight of the Methods) to reproduce the fitted NHP model. Other weights apply the paper's single-species exponents to the 2.5 kg reference: -0.10 on the mRNA-LNP elimination rate, 0 on the translation rate, 0.80 on CL, 1 on V1.",
      source_name = "W"
    )
  )

  population <- list(
    species = "nonhuman primate (species not stated in the source)",
    n_subjects = "not reported",
    n_studies = 1L,
    weight_range = "Typical NHP weight 2.5 kg (Methods).",
    disease_state = "Healthy nonhuman primates.",
    dose_range = "Single intravenous BNT142 15, 50 or 150 ug/kg (Figure 5).",
    notes = "Fitted in NONMEM 7.4 (FOCE with interaction) to NHP data only; IIV and residual-error estimates are not reported, so the packaged model carries typical values only and a fixed zero residual error. The paper used this fit with the projection exponents to predict patient exposure (Figure 6D, Table 4)."
  )

  paper_specific_parameters <- c("lktranslation")

  ini({
    # Table S4, NHP column. Units are per kg: each value is multiplied by
    # the 2.5 kg reference weight to give the per-animal parameter.
    lkel_mrna <- log(0.0086)
    label("mRNA-LNP first-order elimination rate constant per kg of reference NHP (1/h/kg)") # Table S4, NHP k elimination,mRNA = 0.0086 (7% RSE)
    lktranslation <- log(0.0037)
    label("RiboMab02.1 translation rate per amount of mRNA-LNP per kg of reference NHP (1/h/kg)") # Table S4, NHP k translate = 0.0037 (12% RSE)
    lcl <- log(13.0)
    label("RiboMab02.1 clearance per kg (mL/h/kg)") # Table S4, NHP CL Ab = 13.0 (12% RSE)
    lvc <- fixed(log(58.4))
    label("RiboMab02.1 central volume per kg (mL/kg)") # Table S4, NHP V1 = 58.4 (fixed, mean of approved bispecific antibodies, Table S2)

    # Single-species projection exponents (Results, Interspecies Translational
    # Mechanistic Modeling).
    cov_wt_kel_mrna <- fixed(-0.10)
    label("Single-species allometric exponent on the mRNA-LNP elimination rate constant (unitless)") # Results: -0.10, mean of Table 3 exponents
    cov_wt_ktranslation <- fixed(0)
    label("Single-species allometric exponent on the translation rate, NHP-based projection (unitless)") # Results: no adjustment (exponent 0) for NHP-based projection
    cov_wt_cl <- fixed(0.80)
    label("Single-species allometric exponent on RiboMab02.1 clearance (unitless)") # Results: 0.80, mean of Table 3 exponents
    cov_wt_vc <- fixed(1)
    label("Single-species allometric exponent on RiboMab02.1 central volume (unitless)") # Results: 1 for V1

    propSd <- fixed(0)
    label("Proportional residual SD on RiboMab02.1; not reported in the source (fraction)") # not reported
  })

  model({
    # Typical NHP weight used in the fit (Methods).
    wt_ref <- 2.5

    kel_mrna <- exp(lkel_mrna) * wt_ref * (WT / wt_ref)^cov_wt_kel_mrna
    ktranslation <- exp(lktranslation) * wt_ref * (WT / wt_ref)^cov_wt_ktranslation
    cl <- exp(lcl) * wt_ref * (WT / wt_ref)^cov_wt_cl
    vc <- exp(lvc) * wt_ref * (WT / wt_ref)^cov_wt_vc

    # Table 2, eqs 2-3 without the peripheral term.
    d/dt(lnp_mrna) <- -kel_mrna * lnp_mrna
    d/dt(central) <- ktranslation * lnp_mrna - cl * central / vc

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
