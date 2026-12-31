Nguyen_2026_bnt141 <- function() {
  description <- "Multispecies (mouse, rat, nonhuman primate, human). Translational mechanistic PK model for BNT141, an intravenous lipid-nanoparticle (LNP) formulated mRNA encoding RiboMab01 (a full IgG1 with the zolbetuximab sequence, anti-CLDN18.2). The dosed mRNA-LNP amount is eliminated first-order and drives first-order translation of RiboMab01 without being consumed; the translated antibody follows two-compartment disposition with linear clearance from the central compartment. Every parameter is a simple allometric power function of body weight, P = P0 * WT^alpha, fitted jointly to mouse, rat, NHP and patient data."
  reference <- paste(
    "Nguyen TNT, Chang PK-Y, Panorchan P, Sahin U, Tureci O, Wu S-P.",
    "Application of Allometric Scaling and Translational Modeling to Predict",
    "Human Pharmacokinetics of mRNA-Encoded Antibodies.",
    "Mol Pharm. 2026;23(6):3254-3264. doi:10.1021/acs.molpharmaceut.5c01615.",
    "Structure from Figure 3 and Table 2 (eqs 2-4); estimates from Table 3.",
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

  # `lnp_mrna` is the paper's state M: the amount of dosed mRNA-LNP that is
  # still translationally active. It is not an absorption depot -- the
  # antibody is synthesised from it without consuming it -- and no canonical
  # compartment holds a systemic, non-consumed translation template.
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
      notes = "Every parameter is P0 * WT^alpha (Table 2, eqs 2-4), so the typical values are those of a 1 kg animal. The fit used typical species weights, not individual weights: 0.025 kg mouse, 0.25 kg rat, 2.5 kg NHP and 70 kg human (Methods, Simple Allometry of Pharmacokinetic Parameters).",
      source_name = "W"
    )
  )

  population <- list(
    species = "mouse + rat + nonhuman primate + human",
    n_subjects = "not reported",
    n_studies = 4L,
    weight_range = "Typical species weights used in the fit: 0.025 kg (mouse), 0.25 kg (rat), 2.5 kg (NHP), 70 kg (human).",
    disease_state = "Healthy rodents and NHP; patients with advanced unresectable or metastatic CLDN18.2-positive solid tumours after at least one line of standard-of-care therapy (BNT141-01, NCT04683939).",
    dose_range = "Intravenous BNT141 (Figure 4): single 0.04, 0.12, 0.4 or 1.2 mg/kg in mice; single 0.04, 0.1, 0.4 or 1.2 mg/kg in rats; 0.1, 0.4 or 1.6 mg/kg once weekly for three doses in NHP; 0.15, 0.3, 0.45 or 0.6 mg/kg every 3 weeks in patients.",
    regions = "BioNTech preclinical programme; BNT141-01 multisite phase I/II trial.",
    notes = "Serum RiboMab01 in patients was sampled predose, at end of infusion and at 3, 6, 24, 48, 72, 168, 336 and 504 h. NONMEM 7.4, FOCE with interaction. The paper states log-normal random effects and a proportional residual error but reports neither the IIV variances nor the residual SD, so the packaged model carries typical values only and a fixed zero residual error."
  )

  paper_specific_parameters <- c("lktranslation")

  ini({
    # Table 3, RiboMab01 (BNT141) columns. Each parameter is P0 * WT^alpha
    # (Table 2); P0 is the value at WT = 1 kg.
    lkel_mrna <- log(0.041)
    label("mRNA-LNP first-order elimination rate constant at 1 kg (1/h)") # Table 3, k elimination,mRNA = 0.041 (13% RSE)
    lktranslation <- log(0.27)
    label("RiboMab01 translation rate per amount of mRNA-LNP at 1 kg (1/h)") # Table 3, k translate = 0.27 (12% RSE)
    lcl <- log(0.28)
    label("RiboMab01 clearance at 1 kg (mL/h)") # Table 3, CL Ab = 0.28 (10% RSE)
    lvc <- fixed(log(40.1))
    label("RiboMab01 central volume at 1 kg (mL)") # Table 3, V1 = 40.1 (fixed, from recombinant IMAB362 volumes, Table S1 and Figure S1)
    lvp <- fixed(log(45.6))
    label("RiboMab01 peripheral volume at 1 kg (mL)") # Table 3, V2 = 45.6 (fixed, from recombinant IMAB362 volumes, Table S1 and Figure S1)
    lq <- log(1.02)
    label("RiboMab01 intercompartmental clearance at 1 kg (mL/h)") # Table 3, Q Ab = 1.02 (17% RSE)

    cov_wt_kel_mrna <- -0.14
    label("Allometric exponent on the mRNA-LNP elimination rate constant (unitless)") # Table 3, -0.14 (42% RSE)
    cov_wt_ktranslation <- -0.43
    label("Allometric exponent on the translation rate (unitless)") # Table 3, -0.43 (8% RSE)
    cov_wt_cl <- 0.79
    label("Allometric exponent on RiboMab01 clearance (unitless)") # Table 3, 0.79 (5% RSE)
    cov_wt_vc <- fixed(1)
    label("Allometric exponent on RiboMab01 central volume (unitless)") # Table 3, 1 (fixed)
    cov_wt_vp <- fixed(1)
    label("Allometric exponent on RiboMab01 peripheral volume (unitless)") # Table 3, 1 (fixed)
    cov_wt_q <- 1.03
    label("Allometric exponent on RiboMab01 intercompartmental clearance (unitless)") # Table 3, 1.03 (21% RSE)

    # Proportional residual error on RiboMab01 (Methods); its value is not
    # reported, so it is fixed to zero.
    propSd <- fixed(0)
    label("Proportional residual SD on RiboMab01; not reported in the source (fraction)") # not reported
  })

  model({
    kel_mrna <- exp(lkel_mrna) * WT^cov_wt_kel_mrna
    ktranslation <- exp(lktranslation) * WT^cov_wt_ktranslation
    cl <- exp(lcl) * WT^cov_wt_cl
    vc <- exp(lvc) * WT^cov_wt_vc
    vp <- exp(lvp) * WT^cov_wt_vp
    q <- exp(lq) * WT^cov_wt_q

    # Table 2, eqs 2-4. The mRNA-LNP is not consumed by translation.
    d/dt(lnp_mrna) <- -kel_mrna * lnp_mrna
    d/dt(central) <- ktranslation * lnp_mrna - cl * central / vc -
      q * (central / vc - peripheral1 / vp)
    d/dt(peripheral1) <- q * (central / vc - peripheral1 / vp)

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
