Eigenmann_2021_cibisatamab_ceacam5tcb_mouse_pbpk <- function() {
  description <- paste(
    "Preclinical (mouse, humanised CD34+ NSG bearing subcutaneous MKN45",
    "gastric tumours). PBPK (reduced antibody PBPK + tumour uptake). Tumour",
    "uptake model for the CEA-targeting T-cell bispecific antibodies",
    "cibisatamab and CEACAM5-TCB after a single 2.5 mg/kg IV dose, fitted",
    "jointly to both drugs (shared system parameters; drug-specific plasma",
    "clearance and CEA binding affinity Kd). One lumped plasma compartment",
    "with linear clearance exchanges with the interstitial spaces of seven",
    "continuous-capillary tissues (parameters fixed from the Eigenmann 2017",
    "anti-IL-17 IgG PBPK model), an empirical rest-of-body compartment and",
    "the tumour interstitium, where the antibody binds a constant pool of",
    "cell-surface CEA (encoded at rapid binding equilibrium). Outputs plasma,",
    "total tumour, and free / bound / total tumour interstitial",
    "concentrations (Eigenmann 2021)."
  )
  reference <- paste(
    "Eigenmann MJ, Karlsen TV, Wagner M, Tenstad O, Weinzierl T, Fauti T,",
    "Grimm HP, Skogstrand T, Klein C, Sam J, Umana P, Bacac M, Wiig H,",
    "Walz AC. Pharmacokinetics and Pharmacodynamics of T-Cell Bispecifics in",
    "the Tumour Interstitial Fluid. Pharmaceutics. 2021;13(12):2105.",
    "doi:10.3390/pharmaceutics13122105.",
    "Tissue parameters inherited from: Eigenmann MJ, Karlsen TV,",
    "Krippendorff BF, Tenstad O, Fronton L, Otteneder MB, Wiig H.",
    "Interstitial IgG antibody pharmacokinetics assessed by combined in vivo-",
    "and physiologically-based pharmacokinetic modelling approaches.",
    "J Physiol. 2017;595(24):7311-7330. doi:10.1113/JP274819."
  )
  vignette <- "Eigenmann_2021_cibisatamab_ceacam5tcb_mouse_pbpk"
  paper_specific_parameters <- c(
    "r0_tumor",
    "fvint_tumor",
    "frespla_tumor",
    "fvint_adipose",
    "frespla_adipose",
    "fvint_bone",
    "frespla_bone",
    "fvint_gut",
    "frespla_gut",
    "fvint_heart",
    "frespla_heart",
    "fvint_lung",
    "frespla_lung",
    "fvint_muscle",
    "frespla_muscle",
    "fvint_skin",
    "frespla_skin",
    "faccess_skin",
    "faccess_muscle",
    "frespla_cent_skin",
    "frespla_cent_muscle"
  )

  units <- list(time = "h", dosing = "ug", concentration = "ug/mL")

  covariateData <- list(
    TRT_CIBISATAMAB = list(
      description = "Drug indicator: 1 = cibisatamab, 0 = CEACAM5-TCB",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Selects the drug-specific plasma clearance and CEA binding affinity",
        "(Kd) of the jointly fitted model (Eigenmann 2021 Section 2.8 and",
        "Table 1). Every other parameter is shared by the two drugs."
      ),
      source_name = "compound (cibisatamab / CEACAM5-TCB)"
    )
  )

  # All antibody states are amounts in ug (Eigenmann 2021 Supplementary
  # material S2 writes every equation as an amount balance; Figure 8 reports
  # concentrations in ug/mL). The tumour interstitial state holds the TOTAL
  # (free + CEA-bound) antibody amount: target binding is at rapid
  # equilibrium, so the free and bound amounts are recovered algebraically.
  compartmentData <- list(
    central = list(analyte = "cibisatamab or CEACAM5-TCB", units = "ug", specimen = "plasma", verified = TRUE),
    is_adipose = list(analyte = "cibisatamab or CEACAM5-TCB", units = "ug", specimen = "tissue", verified = TRUE),
    is_bone = list(analyte = "cibisatamab or CEACAM5-TCB", units = "ug", specimen = "tissue", verified = TRUE),
    is_gut = list(analyte = "cibisatamab or CEACAM5-TCB", units = "ug", specimen = "tissue", verified = TRUE),
    is_heart = list(analyte = "cibisatamab or CEACAM5-TCB", units = "ug", specimen = "tissue", verified = TRUE),
    is_lung = list(analyte = "cibisatamab or CEACAM5-TCB", units = "ug", specimen = "tissue", verified = TRUE),
    is_muscle = list(analyte = "cibisatamab or CEACAM5-TCB", units = "ug", specimen = "tissue", verified = TRUE),
    is_skin = list(analyte = "cibisatamab or CEACAM5-TCB", units = "ug", specimen = "tissue", verified = TRUE),
    other = list(analyte = "cibisatamab or CEACAM5-TCB", units = "ug", specimen = "tissue", verified = TRUE),
    is_tumor = list(
      analyte = "cibisatamab or CEACAM5-TCB (total: free + CEA-bound)",
      units = "ug",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (humanised CD34+ NSG, female, subcutaneous MKN45 gastric tumour)",
    n_subjects = 35L,
    n_studies = 1L,
    age_range = "34 weeks at tumour engraftment",
    weight_range = "17-24 g at tumour engraftment",
    sex_female_pct = 100,
    disease_state = paste(
      "Subcutaneous CEA-expressing MKN45 human gastric cancer xenograft",
      "(about 200-250 mm^3 at dosing) in mice engrafted with human CD34+",
      "haematopoietic stem cells (human T cells present)."
    ),
    dose_range = "Single 2.5 mg/kg IV bolus (tail vein) of cibisatamab or CEACAM5-TCB.",
    regions = "Norway (University of Bergen)",
    notes = paste(
      "Biodistribution study (Section 2.6 and 2.9): 45 humanised NSG mice",
      "randomised to vehicle (n = 9), cibisatamab (n = 18) or CEACAM5-TCB",
      "(n = 18, 17 after mortality); terminal sampling of plasma, total",
      "tumour and centrifuged tumour interstitial fluid by 125I gamma counting",
      "at 1, 8, 24, 48, 96 and 240 h, three mice per time point (earliest",
      "CEACAM5-TCB sample 8 h). The model was fitted to the mean profiles of",
      "the 35 treated mice in MATLAB / SimBiology (lsqnonlin). The seven",
      "tissue interstitial spaces carry parameters fixed from the Eigenmann",
      "2017 anti-IL-17 IgG PBPK model (FVB mice, organ volumes scaled to a",
      "25 g mouse)."
    )
  )

  ini({
    # Estimated system parameters, shared by both drugs (Table 1)
    lvc <- log(1.00); label("Lumped plasma volume Vpla (mL)") # Table 1 'Vpla (mL)' = 1.00 (%CI 0.01)
    lkin_other <- log(0.019); label("Uptake rate constant from plasma to rest of body kup RoB (1/h)") # Table 1 'kup RoB (1/h)' = 0.019 (%CI 0.46)
    lkout_other <- log(0.007); label("Return rate constant from rest of body to plasma kout RoB (1/h)") # Table 1 'kout RoB (1/h)' = 0.007 (%CI 19)
    lkin_tumor <- log(0.019); label("Uptake rate constant from plasma to tumour interstitium kup tumour (1/h)") # Table 1 'kup tumour (1/h)' = 0.019 (%CI 3.8)
    lkout_tumor <- log(0.539); label("Outflow rate constant of free antibody from tumour interstitium kout tumour (1/h)") # Table 1 'kout tumour (1/h)' = 0.539 (%CI 0.12)
    r0_tumor <- 270.1; label("Total CEA target concentration in the tumour interstitium targ (nM)") # Table 1 'Target (nM)' = 270.1 (%CI 0.12)

    # Estimated drug-specific parameters (Table 1); reference drug CEACAM5-TCB
    lcl <- log(0.016); label("Plasma clearance of CEACAM5-TCB (mL/h)") # Table 1 'CL CEACAM5-TCB (mL/h)' = 0.016 (%CI 24.2)
    lcl_cibisatamab <- log(0.042); label("Plasma clearance of cibisatamab (mL/h)") # Table 1 'CL cibisatamab (mL/h)' = 0.042 (%CI 33.7)
    kd <- 26.4; label("Equilibrium dissociation constant of CEACAM5-TCB for CEA, Kd (nM)") # Table 1 'Kd CEACAM5-TCB (nM)' = 26.4 (%CI 0.5)
    kd_cibisatamab <- 70.5; label("Equilibrium dissociation constant of cibisatamab for CEA, Kd (nM)") # Table 1 'Kd Cibisatamab (nM)' = 70.5 (%CI 6.0)

    # Tumour composition, fixed to the measured values (Table 1 footnote a; Section 2.8)
    v_tumor <- fixed(0.25); label("Total tumour volume TV (mL)") # Section 2.8: TV fixed to 250 uL
    fvint_tumor <- fixed(0.30); label("Interstitial volume fraction of the tumour fVint tumour (mL/g)") # Table 1 'fVint tumour' = 0.30 (fixed, measured)
    frespla_tumor <- fixed(0.0086); label("Residual plasma volume fraction of the harvested tumour fVpla tumour (mL/g)") # Table 1 'fVpla tumour' = 0.0086 (fixed, measured)
    mw <- fixed(194); label("Molecular weight of the T-cell bispecific antibodies (kDa)") # Section 1: molecular weight of 194 kDa

    # Tissue parameters fixed to the Eigenmann 2017 PBPK model (Eigenmann 2021
    # Section 2.8: 'All parameters and equations related to other tissues
    # (except tumour and rest of body) were kept according to the original
    # publication'). Inherited from Eigenmann 2017 J Physiol Table 2:
    # 'Tissue distribution (ml/h)' -> clin_<tissue>, 'Lymph flow (ml/h)' ->
    # clef_<tissue>, 'Organ volume (ml)' -> v_<tissue>, 'fVint (ml/g)' ->
    # fvint_<tissue>, 'fResPla (ml/g)' -> frespla_<tissue>.
    cl_influx_adipose <- fixed(0.001); label("Antibody distribution flow from plasma into adipose interstitium (mL/h)") # inherited from Eigenmann 2017 Table 2 'Adipose' tissue distribution = 0.001
    q_lymph_adipose <- fixed(0.005); label("Lymph flow from adipose interstitium to plasma (mL/h)") # inherited from Eigenmann 2017 Table 2 'Adipose' lymph flow = 0.005
    v_adipose <- fixed(1.775); label("Adipose organ volume (mL)") # inherited from Eigenmann 2017 Table 2 'Adipose' organ volume = 1.775
    fvint_adipose <- fixed(0.093); label("Adipose interstitial volume fraction (mL/g)") # inherited from Eigenmann 2017 Table 2 'Adipose' fVint = 0.093
    frespla_adipose <- fixed(0.006); label("Adipose residual plasma volume fraction (mL/g)") # inherited from Eigenmann 2017 Table 2 'Adipose' fResPla = 0.006

    cl_influx_bone <- fixed(0.007); label("Antibody distribution flow from plasma into bone interstitium (mL/h)") # inherited from Eigenmann 2017 Table 2 'Bone' tissue distribution = 0.007
    q_lymph_bone <- fixed(0.041); label("Lymph flow from bone interstitium to plasma (mL/h)") # inherited from Eigenmann 2017 Table 2 'Bone' lymph flow = 0.041
    v_bone <- fixed(2.525); label("Bone organ volume (mL)") # inherited from Eigenmann 2017 Table 2 'Bone' organ volume = 2.525
    fvint_bone <- fixed(0.133); label("Bone interstitial volume fraction (mL/g)") # inherited from Eigenmann 2017 Table 2 'Bone' fVint = 0.133
    frespla_bone <- fixed(0.024); label("Bone residual plasma volume fraction (mL/g)") # inherited from Eigenmann 2017 Table 2 'Bone' fResPla = 0.024

    cl_influx_gut <- fixed(0.031); label("Antibody distribution flow from plasma into gut interstitium (mL/h)") # inherited from Eigenmann 2017 Table 2 'Gut' tissue distribution = 0.031
    q_lymph_gut <- fixed(0.212); label("Lymph flow from gut interstitium to plasma (mL/h)") # inherited from Eigenmann 2017 Table 2 'Gut' lymph flow = 0.212
    v_gut <- fixed(1.050); label("Gut organ volume (mL)") # inherited from Eigenmann 2017 Table 2 'Gut' organ volume = 1.050
    fvint_gut <- fixed(0.175); label("Gut interstitial volume fraction (mL/g)") # inherited from Eigenmann 2017 Table 2 'Gut' fVint = 0.175
    frespla_gut <- fixed(0.023); label("Gut residual plasma volume fraction (mL/g)") # inherited from Eigenmann 2017 Table 2 'Gut' fResPla = 0.023

    cl_influx_heart <- fixed(0.004); label("Antibody distribution flow from plasma into heart interstitium (mL/h)") # inherited from Eigenmann 2017 Table 2 'Heart' tissue distribution = 0.004
    q_lymph_heart <- fixed(0.020); label("Lymph flow from heart interstitium to plasma (mL/h)") # inherited from Eigenmann 2017 Table 2 'Heart' lymph flow = 0.020
    v_heart <- fixed(0.135); label("Heart organ volume (mL)") # inherited from Eigenmann 2017 Table 2 'Heart' organ volume = 0.135
    fvint_heart <- fixed(0.123); label("Heart interstitial volume fraction (mL/g)") # inherited from Eigenmann 2017 Table 2 'Heart' fVint = 0.123
    frespla_heart <- fixed(0.070); label("Heart residual plasma volume fraction (mL/g)") # inherited from Eigenmann 2017 Table 2 'Heart' fResPla = 0.070

    cl_influx_lung <- fixed(0.002); label("Antibody distribution flow from plasma into lung interstitium (mL/h)") # inherited from Eigenmann 2017 Table 2 'Lung' tissue distribution = 0.002
    q_lymph_lung <- fixed(0.005); label("Lymph flow from lung interstitium to plasma (mL/h)") # inherited from Eigenmann 2017 Table 2 'Lung' lymph flow = 0.005
    v_lung <- fixed(0.183); label("Lung organ volume (mL)") # inherited from Eigenmann 2017 Table 2 'Lung' organ volume = 0.183
    fvint_lung <- fixed(0.227); label("Lung interstitial volume fraction (mL/g)") # inherited from Eigenmann 2017 Table 2 'Lung' fVint = 0.227
    frespla_lung <- fixed(0.118); label("Lung residual plasma volume fraction (mL/g)") # inherited from Eigenmann 2017 Table 2 'Lung' fResPla = 0.118

    cl_influx_muscle <- fixed(0.034); label("Antibody distribution flow from plasma into muscle interstitium (mL/h)") # inherited from Eigenmann 2017 Table 2 'Muscle' tissue distribution = 0.034
    q_lymph_muscle <- fixed(0.124); label("Lymph flow from muscle interstitium to plasma (mL/h)") # inherited from Eigenmann 2017 Table 2 'Muscle' lymph flow = 0.124
    v_muscle <- fixed(10.1); label("Muscle organ volume (mL)") # inherited from Eigenmann 2017 Table 2 'Muscle' organ volume = 10.1
    fvint_muscle <- fixed(0.130); label("Muscle interstitial volume fraction (mL/g)") # inherited from Eigenmann 2017 Table 2 'Muscle' fVint = 0.130
    frespla_muscle <- fixed(0.007); label("Muscle residual plasma volume fraction (mL/g)") # inherited from Eigenmann 2017 Table 2 'Muscle' fResPla = 0.007

    cl_influx_skin <- fixed(0.107); label("Antibody distribution flow from plasma into skin interstitium (mL/h)") # inherited from Eigenmann 2017 Table 2 'Skin' tissue distribution = 0.107
    q_lymph_skin <- fixed(0.467); label("Lymph flow from skin interstitium to plasma (mL/h)") # inherited from Eigenmann 2017 Table 2 'Skin' lymph flow = 0.467
    v_skin <- fixed(4.475); label("Skin organ volume (mL)") # inherited from Eigenmann 2017 Table 2 'Skin' organ volume = 4.475
    fvint_skin <- fixed(0.430); label("Skin interstitial volume fraction (mL/g)") # inherited from Eigenmann 2017 Table 2 'Skin' fVint = 0.430
    frespla_skin <- fixed(0.014); label("Skin residual plasma volume fraction (mL/g)") # inherited from Eigenmann 2017 Table 2 'Skin' fResPla = 0.014

    # Skin and muscle centrifugate read-out (Eigenmann 2017 Table 3)
    faccess_skin <- fixed(0.634); label("Antibody-accessible fraction of the skin interstitial volume (unitless)") # inherited from Eigenmann 2017 Table 3 'Frct. access. skin' = 0.634
    faccess_muscle <- fixed(0.748); label("Antibody-accessible fraction of the muscle interstitial volume (unitless)") # inherited from Eigenmann 2017 Table 3 'Frct. access. muscle' = 0.748
    frespla_cent_skin <- fixed(0.065); label("Residual plasma fraction in the skin centrifugate (unitless)") # inherited from Eigenmann 2017 Table 3 'fResPla skin cent.' = 0.065
    frespla_cent_muscle <- fixed(0.056); label("Residual plasma fraction in the muscle centrifugate (unitless)") # inherited from Eigenmann 2017 Table 3 'fResPla muscle cent.' = 0.056

    # Residual error: the model was fitted by unweighted least squares to mean
    # profiles (lsqnonlin, Section 2.8); no residual-error model is reported.
    propSd <- fixed(0); label("Proportional residual error, plasma; not reported (fraction)") # not reported; deterministic least-squares fit
    propSd_Ctumor <- fixed(0); label("Proportional residual error, total tumour concentration; not reported (fraction)") # not reported; deterministic least-squares fit
    propSd_Cisf_tumor <- fixed(0); label("Proportional residual error, free tumour interstitial concentration; not reported (fraction)") # not reported; deterministic least-squares fit
  })

  model({
    # Drug selection: TRT_CIBISATAMAB = 1 for cibisatamab, 0 for CEACAM5-TCB.
    cib <- TRT_CIBISATAMAB
    cl <- exp(lcl) * (1 - cib) + exp(lcl_cibisatamab) * cib
    kd_nm <- kd * (1 - cib) + kd_cibisatamab * cib

    vc <- exp(lvc)
    kin_other <- exp(lkin_other)
    kout_other <- exp(lkout_other)
    kin_tumor <- exp(lkin_tumor)
    kout_tumor <- exp(lkout_tumor)

    # nM -> ug/mL: 1 nM of a 194 kDa protein is 0.194 ug/mL.
    kd_ug <- kd_nm * mw / 1000
    r0_ug <- r0_tumor * mw / 1000

    # Interstitial volumes, Vi = organ volume x interstitial volume fraction
    # (Eigenmann 2017 SimBiology rules 'Vi<tis> = V<tis> * fVint_<tis>').
    vi_adipose <- v_adipose * fvint_adipose
    vi_bone <- v_bone * fvint_bone
    vi_gut <- v_gut * fvint_gut
    vi_heart <- v_heart * fvint_heart
    vi_lung <- v_lung * fvint_lung
    vi_muscle <- v_muscle * fvint_muscle
    vi_skin <- v_skin * fvint_skin
    vi_tumor <- v_tumor * fvint_tumor

    Cc <- central / vc

    # Tumour interstitium: the state holds the total (free + bound) amount.
    # Rapid-equilibrium solution of Supplementary S2 binding (kon * free *
    # free target = koff * bound, total target r0 constant): free
    # concentration is the positive root of the binding quadratic.
    Cisf_tumor_total <- is_tumor / vi_tumor
    # The two algebraically equal forms avoid cancellation for either sign of bq.
    bq <- Cisf_tumor_total - r0_ug - kd_ug
    disc <- sqrt(bq * bq + 4 * kd_ug * Cisf_tumor_total)
    if (bq >= 0) {
      Cisf_tumor <- 0.5 * (bq + disc)
    } else {
      Cisf_tumor <- 2 * kd_ug * Cisf_tumor_total / (disc - bq)
    }
    Cisf_tumor_bound <- Cisf_tumor_total - Cisf_tumor

    # Supplementary material S2, plasma: linear clearance (the tissue fCL
    # fractions of the parent PBPK sum to 1, so total elimination is CL * Cpla),
    # tissue exchange, rest of body and tumour.
    d/dt(central) <- -cl * Cc -
      (cl_influx_adipose + cl_influx_bone + cl_influx_gut + cl_influx_heart + cl_influx_lung + cl_influx_muscle + cl_influx_skin) * Cc +
      q_lymph_adipose * is_adipose / vi_adipose +
      q_lymph_bone * is_bone / vi_bone +
      q_lymph_gut * is_gut / vi_gut +
      q_lymph_heart * is_heart / vi_heart +
      q_lymph_lung * is_lung / vi_lung +
      q_lymph_muscle * is_muscle / vi_muscle +
      q_lymph_skin * is_skin / vi_skin -
      kin_other * central + kout_other * other -
      kin_tumor * central + kout_tumor * Cisf_tumor * vi_tumor
    d/dt(is_adipose) <- cl_influx_adipose * Cc - q_lymph_adipose * is_adipose / vi_adipose
    d/dt(is_bone) <- cl_influx_bone * Cc - q_lymph_bone * is_bone / vi_bone
    d/dt(is_gut) <- cl_influx_gut * Cc - q_lymph_gut * is_gut / vi_gut
    d/dt(is_heart) <- cl_influx_heart * Cc - q_lymph_heart * is_heart / vi_heart
    d/dt(is_lung) <- cl_influx_lung * Cc - q_lymph_lung * is_lung / vi_lung
    d/dt(is_muscle) <- cl_influx_muscle * Cc - q_lymph_muscle * is_muscle / vi_muscle
    d/dt(is_skin) <- cl_influx_skin * Cc - q_lymph_skin * is_skin / vi_skin
    d/dt(other) <- kin_other * central - kout_other * other
    d/dt(is_tumor) <- kin_tumor * central - kout_tumor * Cisf_tumor * vi_tumor

    # Eq. 4: total tumour concentration TTC (ug/g).
    Ctumor <- frespla_tumor * Cc + fvint_tumor * Cisf_tumor_total

    # Total tissue concentrations (ug/g), Eigenmann 2017 rule
    # 'Ctis = (Ai + Ap) / V' with the residual plasma amount Ap = V * fResPla * Cpla.
    Cadipose <- is_adipose / v_adipose + frespla_adipose * Cc
    Cbone <- is_bone / v_bone + frespla_bone * Cc
    Cgut <- is_gut / v_gut + frespla_gut * Cc
    Cheart <- is_heart / v_heart + frespla_heart * Cc
    Clung <- is_lung / v_lung + frespla_lung * Cc
    Cmuscle <- is_muscle / v_muscle + frespla_muscle * Cc
    Cskin <- is_skin / v_skin + frespla_skin * Cc

    # Skin and muscle interstitial-fluid (centrifugate) concentrations,
    # Supplementary S2 'Cint = (Ai + Apla / Vpla * fVpla * Vi) / (Vi * fexcl)'.
    Cisf_skin <- (is_skin / vi_skin + frespla_cent_skin * Cc) / faccess_skin
    Cisf_muscle <- (is_muscle / vi_muscle + frespla_cent_muscle * Cc) / faccess_muscle

    Cc ~ prop(propSd)
    Ctumor ~ prop(propSd_Ctumor)
    Cisf_tumor ~ prop(propSd_Cisf_tumor)
  })
}
