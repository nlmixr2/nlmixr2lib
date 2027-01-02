Bartelink_2017_veliparib_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, beige SCID, triple-negative breast cancer xenografts).",
    "Plasma and tumour PK of oral veliparib (ABT-888) in TNBC-xenograft-bearing",
    "mice (Bartelink 2017). Plasma is a two-compartment model with first-order",
    "absorption and saturable (Michaelis-Menten) elimination; drug penetration",
    "into the xenograft tumour is a concentration-driven effect compartment with",
    "an immediate plasma-tumour equilibrium (fixed transfer rate) and a",
    "plasma-to-tumour partition ratio (RPT) that differs by xenograft cell line",
    "(MDA-MB-231 reference, HCC70, MDA-MB-436). Between-animal variability is",
    "carried on bioavailability and tumour penetration, with an additional",
    "within-animal (between-lesion, left vs right bilateral xenograft) component",
    "on tumour penetration."
  )
  reference <- paste(
    "Bartelink IH, Prideaux B, Krings G, Wilmes L, Lee PRE, Bo P, Hwang B,",
    "Koch A, Zijp T, Jones L, van 't Veer L, Wolf D, Iagaru A, Dartois V,",
    "Glynne-Jones R, Joe BN, Esserman LJ, Benz CC, Hylton NM. Heterogeneous",
    "drug penetrance of veliparib and carboplatin measured in triple negative",
    "breast tumors. Breast Cancer Res. 2017;19(1):107.",
    "doi:10.1186/s13058-017-0896-4 (PMID 28893315; PMCID PMC5594551).",
    "Parameters from Additional file 1, Table S1a and the structural equation;",
    "cell-line RPT from Table S1a (the main-text Results prose differs slightly:",
    "35% / 74% / 46%)."
  )
  vignette <- "Bartelink_2017_veliparib_carboplatin"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )

  # RPT for HCC70 and MDA-MB-436 extend the registered lkp_<tissue> family with
  # the xenograft cell line; the MDA-MB-231 reference uses the bare lkp_tumor.
  paper_specific_parameters <- c(
    "lkp_tumor_hcc70",
    "lkp_tumor_mdamb436"
  )

  compartmentData <- list(
    depot = list(
      analyte = "veliparib",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    central = list(
      analyte = "veliparib",
      units = "mg/L",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "veliparib",
      units = "mg/L",
      specimen = "plasma",
      verified = TRUE
    ),
    tumor_tissue = list(
      analyte = "veliparib",
      units = "mg/L",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list(
    CELLLINE_HCC70 = list(
      description = "Xenograft cell-line indicator: 1 = HCC70 (human basal-A triple-negative breast carcinoma) tumour, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (with CELLLINE_MDAMB436 also 0 = MDA-MB-231 reference)",
      notes = paste(
        "Mutually exclusive with CELLLINE_MDAMB436; both 0 = the MDA-MB-231",
        "reference line (listed first in Table S1a). Selects the HCC70",
        "plasma-to-tumour partition ratio RPT = 75%. Single-paper column",
        "defined by this entry; not in the shared canonical register."
      ),
      source_name = "cellsource"
    ),
    CELLLINE_MDAMB436 = list(
      description = "Xenograft cell-line indicator: 1 = MDA-MB-436 (human claudin-low BRCA1-mutated triple-negative breast carcinoma) tumour, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (with CELLLINE_HCC70 also 0 = MDA-MB-231 reference)",
      notes = paste(
        "Mutually exclusive with CELLLINE_HCC70; both 0 = the MDA-MB-231",
        "reference line. Selects the MDA-MB-436 plasma-to-tumour partition",
        "ratio RPT = 46%. Single-paper column defined by this entry; not in",
        "the shared canonical register."
      ),
      source_name = "cellsource"
    ),
    LESION = list(
      description = "Lesion identifier distinguishing the left and right bilateral xenograft tumours of the same mouse",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Consumed by the ini() nesting syntax '~ ... | LESION', which gives",
        "every xenograft lesion its own within-animal deviation on tumour",
        "penetration (the 28% intra-animal component, Methods: 'one consistent",
        "difference common to all TNBC xenograft tissue samples from left and",
        "right mouse tumor and one mouse-specific difference (RRES)') on top of",
        "the between-animal eta. Not referenced in model(); rxode2 requires an",
        "event table to contain at least two distinct LESION values (also when",
        "the random effects are zeroed)."
      ),
      source_name = "LESION"
    )
  )

  population <- list(
    species = "mouse (beige DF SCID, human TNBC xenografts)",
    n_subjects = 15L,
    n_studies = 1L,
    disease_state = paste(
      "Bilateral mammary-fat-pad xenografts of MDA-MB-231 (N = 10), HCC70",
      "(N = 21) or MDA-MB-436 (N = 10) human triple-negative breast cancer",
      "cells, grown to at least 200 mm^3 before randomisation."
    ),
    dose_range = paste(
      "Veliparib 20 mg/kg (low) or 60 mg/kg (high) by oral gavage three times",
      "daily for 3 days; plasma sampled on day 2 at 0.6, 3 and 5 h after the",
      "dose in 15 mice, tumour sampled 3 h after the last dose."
    ),
    regions = "Preclinical (UCSF, USA)",
    notes = paste(
      "Veliparib quantified in plasma and tumour by LC-MS. NONMEM VII FOCEI.",
      "PK parameters fit to 15 plasma-sampled and 36 tumour-sampled animals."
    )
  )

  ini({
    lka <- log(2.11)
    label("First-order absorption rate constant (1/h)") # Table S1a: KA 2.11 /h (RSE 14%)
    lvc <- log(0.0101)
    label("Central volume of distribution (L)") # Table S1a: V 10.1 mL (RSE 80%); footnote '*' omitted in the supplement
    lvp <- log(0.0168)
    label("Peripheral volume of distribution (L)") # Table S1a: V2 0.0168 printed 'mL', modelled L (= 16.8 mL); only this reading reproduces Fig. 4a-b and Table 1 (RSE 44%)
    lq <- log(0.0694)
    label("Intercompartmental clearance (L/h)") # Table S1a: 'Q tumor' 0.0694 printed 'ml/h', modelled L/h (= 69.4 mL/h); it is the plasma peripheral Q in the Table S1 structural equation (RSE 39%)
    lvmax <- log(1.86)
    label("Maximum elimination rate (mg/h)") # Table S1a: Vmax 1.86 printed 'mL/h', modelled mg/h (RSE 46%)
    lkm <- log(26.2)
    label("Michaelis-Menten constant (mg/L)") # Table S1a: KM 26.2 printed 'mg/mL', main text 'KM of 26.2 mg/L' (RSE 57%)
    lke0 <- fixed(log(900))
    label("Plasma-to-tumour transfer rate KPT (1/h)") # Table S1a: KPT 900 printed 'ml/h', modelled 1/h (immediate plasma-tumour equilibrium; no RSE)
    lkp_tumor <- log(0.36)
    label("Plasma-to-tumour partition ratio RPT, MDA-MB-231 reference (fraction)") # Table S1a: MDA-MB-231 uptake RPT 36% (RSE 7%)
    lkp_tumor_hcc70 <- log(0.75)
    label("Plasma-to-tumour partition ratio RPT, HCC70 (fraction)") # Table S1a: HCC70 uptake RPT 75% (RSE 23%)
    lkp_tumor_mdamb436 <- log(0.46)
    label("Plasma-to-tumour partition ratio RPT, MDA-MB-436 (fraction)") # Table S1a: MDA-MB-436 uptake RPT 46% (RSE 40%)
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability (fraction)") # Fixed to 1; only the between-animal IIV on F is identifiable

    etalfdepot ~ 0.01677 # Table S1a: IIV on F plasma 13% CV (RSE 22%, shrinkage 23%); log(0.13^2+1)
    etalkp_tumor ~ 0.1284 # Table S1a: IIV on tumour penetration 37% CV (RSE 21%, shrinkage 24%); log(0.37^2+1)
    etalkp_tumor_lesion ~ 0.0752 | LESION # Table S1a: intra-animal (between-lesion) error tumour 28% CV (RSE 21%, shrinkage 19%); log(0.28^2+1)

    propSd <- 0.13
    label("Proportional residual error, plasma (fraction)") # Table S1a: proportional residual error plasma 13% (RSE 42%, shrinkage 8%)
    propSd_Ctumor <- 0.23
    label("Proportional residual error, tumour (fraction)") # Table S1a: proportional residual error tumour 23% (RSE 19%, shrinkage 7%)
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    vmax <- exp(lvmax)
    km <- exp(lkm)
    kpt <- exp(lke0)
    fdepot <- exp(lfdepot + etalfdepot)

    # Plasma-to-tumour partition ratio (RPT), selected by xenograft cell line
    # with MDA-MB-231 as the all-zero reference; the between-animal and the
    # within-animal (between-lesion) random effects act on the ratio.
    kp_tumor <-
      (exp(lkp_tumor) * (1 - CELLLINE_HCC70 - CELLLINE_MDAMB436) +
        exp(lkp_tumor_hcc70) * CELLLINE_HCC70 +
        exp(lkp_tumor_mdamb436) * CELLLINE_MDAMB436) *
      exp(etalkp_tumor + etalkp_tumor_lesion)

    Cc <- central / vc

    # Plasma two-compartment model with saturable elimination (Table S1a
    # structural equation: Dp/Dt = KA*Aabs - Vmax*Cp/(KM+Cp) - Q/Vc*Acentral +
    # Q/Vp*Aperipheral).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - vmax * Cc / (km + Cc) -
      q / vc * central + q / vp * peripheral1
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    # Tumour penetration (Main Text Eq. 1 / Fig. S11): immediate-equilibrium
    # effect compartment, dCtumor/dt = KPT*(RPT*Cplasma - Ctumor).
    d/dt(tumor_tissue) <- kpt * (kp_tumor * Cc - tumor_tissue)
    f(depot) <- fdepot

    Ctumor <- tumor_tissue
    Cc ~ prop(propSd)
    Ctumor ~ prop(propSd_Ctumor)
  })
}
