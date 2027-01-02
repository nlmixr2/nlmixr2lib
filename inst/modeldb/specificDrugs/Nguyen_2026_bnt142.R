Nguyen_2026_bnt142 <- function() {
  description <- "Multispecies (mouse, nonhuman primate, human). Translational mechanistic PK model for BNT142, an intravenous lipid-nanoparticle (LNP) formulated mRNA encoding RiboMab02.1 (a bispecific Fab-scFv CLDN6 x CD3 T-cell engager). The dosed mRNA-LNP amount is eliminated first-order and drives first-order translation of RiboMab02.1 without being consumed; the translated antibody follows one-compartment disposition with linear clearance, because only one elimination phase was observed. Every parameter is a simple allometric power function of body weight, P = P0 * WT^alpha, fitted jointly to mouse, NHP and patient data."
  reference <- paste(
    "Nguyen TNT, Chang PK-Y, Panorchan P, Sahin U, Tureci O, Wu S-P.",
    "Application of Allometric Scaling and Translational Modeling to Predict",
    "Human Pharmacokinetics of mRNA-Encoded Antibodies.",
    "Mol Pharm. 2026;23(6):3254-3264. doi:10.1021/acs.molpharmaceut.5c01615.",
    "Structure from Figure 3 and Table 2 (eqs 2-3, without the peripheral",
    "compartment); estimates from Table 3.",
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
      notes = "Every parameter is P0 * WT^alpha (Table 2), so the typical values are those of a 1 kg animal. The fit used typical species weights: 0.025 kg mouse, 2.5 kg NHP and 70 kg human (Methods, Simple Allometry of Pharmacokinetic Parameters).",
      source_name = "W"
    )
  )

  population <- list(
    species = "mouse + nonhuman primate + human",
    n_subjects = "not reported",
    n_studies = 3L,
    weight_range = "Typical species weights used in the fit: 0.025 kg (mouse), 2.5 kg (NHP), 70 kg (human).",
    disease_state = "Healthy mice and NHP; patients with CLDN6-positive advanced solid tumours after at least one line of standard-of-care therapy (BNT142-01, NCT05262530).",
    dose_range = "Intravenous BNT142 (Figure 5): single 1200 ug/kg in mice; single 15, 50 or 150 ug/kg in NHP; 5, 20, 50 or 100 ug/kg once weekly in patients.",
    regions = "BioNTech preclinical programme; BNT142-01 multicentre phase I/II trial.",
    notes = "Serum RiboMab02.1 in patients was sampled predose, at end of infusion and at 3, 6, 10 (optional), 24, 48 and 168 h. NONMEM 7.4, FOCE with interaction. The paper states log-normal random effects and a proportional residual error but reports neither the IIV variances nor the residual SD, so the packaged model carries typical values only and a fixed zero residual error."
  )

  paper_specific_parameters <- c("lktranslation")

  ini({
    # Table 3, RiboMab02.1 (BNT142) columns. Each parameter is P0 * WT^alpha
    # (Table 2); P0 is the value at WT = 1 kg.
    lkel_mrna <- log(0.0282)
    label("mRNA-LNP first-order elimination rate constant at 1 kg (1/h)") # Table 3, k elimination,mRNA = 0.0282 (2% RSE)
    lktranslation <- log(0.043)
    label("RiboMab02.1 translation rate per amount of mRNA-LNP at 1 kg (1/h)") # Table 3, k translate = 0.043 (19% RSE)
    lcl <- log(7.68)
    label("RiboMab02.1 clearance at 1 kg (mL/h)") # Table 3, CL Ab = 7.68 (21% RSE)
    lvc <- fixed(log(58.4))
    label("RiboMab02.1 central volume at 1 kg (mL)") # Table 3, V1 = 58.4 (fixed, mean of approved bispecific antibodies, Table S2)

    cov_wt_kel_mrna <- -0.042
    label("Allometric exponent on the mRNA-LNP elimination rate constant (unitless)") # Table 3, -0.042 (13% RSE)
    cov_wt_ktranslation <- -0.59
    label("Allometric exponent on the translation rate (unitless)") # Table 3, -0.59 (8% RSE)
    cov_wt_cl <- 0.80
    label("Allometric exponent on RiboMab02.1 clearance (unitless)") # Table 3, 0.80 (6% RSE)
    cov_wt_vc <- fixed(1)
    label("Allometric exponent on RiboMab02.1 central volume (unitless)") # Table 3, 1 (fixed)

    # Proportional residual error on RiboMab02.1 (Methods); its value is not
    # reported, so it is fixed to zero.
    propSd <- fixed(0)
    label("Proportional residual SD on RiboMab02.1; not reported in the source (fraction)") # not reported
  })

  model({
    kel_mrna <- exp(lkel_mrna) * WT^cov_wt_kel_mrna
    ktranslation <- exp(lktranslation) * WT^cov_wt_ktranslation
    cl <- exp(lcl) * WT^cov_wt_cl
    vc <- exp(lvc) * WT^cov_wt_vc

    # Table 2, eqs 2-3 without the peripheral term (Results: V2 and Q Ab not
    # included for RiboMab02.1).
    d/dt(lnp_mrna) <- -kel_mrna * lnp_mrna
    d/dt(central) <- ktranslation * lnp_mrna - cl * central / vc

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
