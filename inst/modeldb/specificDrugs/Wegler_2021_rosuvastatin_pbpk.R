Wegler_2021_rosuvastatin_pbpk <- function() {
  description <- paste(
    "Semi-mechanistic PBPK (bottom-up, proteomics-informed). Four-state",
    "rosuvastatin model (intestine, liver, gallbladder, blood) for adults",
    "with a wide range of body weight (47-171 kg) undergoing gastric bypass",
    "or cholecystectomy (Wegler 2021, final model 3). Hepatic active uptake",
    "is the sum of OATP1B1, OATP1B3, OATP2B1 and NTCP clearances measured",
    "in transfected HEK293 cells (Vmax / Km) and scaled to each patient by",
    "the ratio of the transporter's liver-biopsy to cell protein",
    "concentration (pmol/mg protein) times 88 mg homogenate protein per g",
    "liver and the patient's predicted liver weight. Passive diffusion",
    "between blood and liver, biliary clearance into a continuously",
    "emptying gallbladder (enterohepatic recirculation), hepatic metabolic",
    "clearance and renal clearance complete the model; liver volume and",
    "volume of distribution scale linearly with body weight. Carriers of",
    "the SLCO1B1 c.521T>C variant (heterozygous or homozygous) have OATP1B1",
    "activity reduced to 10 percent. Deterministic: the paper reports no",
    "between-subject or residual variability; individual predictions come",
    "from the individual covariates."
  )
  reference <- paste(
    "Wegler C, Prieto Garcia L, Klinting S, Robertsen I, Wisniewski JR,",
    "Hjelmesaeth J, Asberg A, Jansson-Lofmark R, Andersson TB, Artursson P.",
    "Proteomics-Informed Prediction of Rosuvastatin Plasma Profiles in",
    "Patients With a Wide Range of Body Weight.",
    "Clin Pharmacol Ther. 2021;109(3):762-771. doi:10.1002/cpt.2056.",
    "Equations 2-7 of the main text, Figure 3e (in vitro kinetics and cell",
    "transporter concentrations) and Supplementary Table S2 (physiological",
    "and literature parameters).",
    sep = " "
  )
  vignette <- "Wegler_2021_rosuvastatin_pbpk"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Oral doses go to the intestine (Eq. 4); the 4-h intravenous infusion the
  # paper simulates for its Martin 2003 comparison goes to central.
  dosing <- c("intestine", "central")

  paper_specific_parameters <- c(
    "lkm_ntcp",
    "lkm_oatp2b1"
  )

  compartmentData <- list(
    intestine = list(analyte = "rosuvastatin", units = "mg", specimen = "not applicable", verified = TRUE),
    liver = list(analyte = "rosuvastatin", units = "mg", specimen = "tissue", verified = TRUE),
    gallbladder = list(analyte = "rosuvastatin", units = "mg", specimen = "bile", verified = TRUE),
    central = list(analyte = "rosuvastatin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NA_character_,
      notes = paste(
        "Scales liver volume (0.021 L/kg), volume of distribution",
        "(0.227 L/kg) and, through the liver-weight regression, every",
        "per-gram-liver clearance (Table S2)."
      ),
      source_name = "bw / Bodyweight"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NA_character_,
      notes = "Enters the liver-weight regression only (Table S2, Wliver).",
      source_name = "Age"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Table S2 codes gender as M = 1, F = 0 in the liver-weight",
        "regression (+123.38 g for men); the model uses (1 - SEXF)."
      ),
      source_name = "gender (M=1, F=0)"
    ),
    LIVER_OATP1B1_ABUNDANCE = list(
      description = "OATP1B1 (SLCO1B1) protein concentration in the patient's liver biopsy",
      units = "pmol/mg total protein",
      type = "continuous",
      reference_category = NA_character_,
      notes = paste(
        "Global label-free proteomics with the Total Protein Approach",
        "(Methods). Per-patient values in Supplementary Data S1; range",
        "0.88-5.46, median 2.58."
      ),
      source_name = "OATP1B1 (pmol/mg protein)"
    ),
    LIVER_OATP1B3_ABUNDANCE = list(
      description = "OATP1B3 (SLCO1B3) protein concentration in the patient's liver biopsy",
      units = "pmol/mg total protein",
      type = "continuous",
      reference_category = NA_character_,
      notes = "Supplementary Data S1; range 0.28-2.58, median 1.15.",
      source_name = "OATP1B3 (pmol/mg protein)"
    ),
    LIVER_OATP2B1_ABUNDANCE = list(
      description = "OATP2B1 (SLCO2B1) protein concentration in the patient's liver biopsy",
      units = "pmol/mg total protein",
      type = "continuous",
      reference_category = NA_character_,
      notes = "Supplementary Data S1; range 0.49-1.22, median 0.81.",
      source_name = "OATP2B1 (pmol/mg protein)"
    ),
    LIVER_NTCP_ABUNDANCE = list(
      description = "NTCP (SLC10A1) protein concentration in the patient's liver biopsy",
      units = "pmol/mg total protein",
      type = "continuous",
      reference_category = NA_character_,
      notes = "Supplementary Data S1; range 0.044-2.51, median 0.31.",
      source_name = "NTCP (pmol/mg protein)"
    ),
    SNP_SLCO1B1_RS4149056_HET = list(
      description = "SLCO1B1 c.521T>C (rs4149056) heterozygous (521T/C) genotype; 1 = yes, 0 = no",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (wild type, c.521 TT)",
      notes = paste(
        "Model 3 multiplies the OATP1B1 uptake clearance of every 521C",
        "carrier (TC or CC; Figure 4e '521TC,CC 10% activity') by 0.1,",
        "the 521C activity in HeLa cells reported by Ho 2006."
      ),
      source_name = "OATP1B1 521TC"
    ),
    SNP_SLCO1B1_RS4149056_HOM = list(
      description = "SLCO1B1 c.521T>C (rs4149056) homozygous-variant (521C/C) genotype; 1 = yes, 0 = no",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (wild type, c.521 TT)",
      notes = "Same 10 percent OATP1B1 activity as the heterozygote (see SNP_SLCO1B1_RS4149056_HET).",
      source_name = "OATP1B1 521CC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 54,
    n_studies = 1,
    age_range = "19-63 years (median 47)",
    weight_range = "47.4-171.3 kg (median 113)",
    bmi_range = "18.3-64.5 kg/m^2 (median 39.6)",
    sex_female_pct = 74,
    race_ethnicity = "98 percent White, 2 percent Latin American",
    disease_state = paste(
      "36 patients with obesity before Roux-en-Y gastric bypass and 18",
      "patients before cholecystectomy; 20 percent with type 2 diabetes"
    ),
    dose_range = "20 mg rosuvastatin single oral tablet (fasted) the day before surgery, as part of a phenotyping cocktail",
    regions = "Norway (COCKTAIL study)",
    genotype = "18 of 54 carriers of SLCO1B1 c.521T>C (one 521C/C homozygote)",
    notes = paste(
      "Table 1 and Supplementary Methods. The model was not fitted: every",
      "parameter except the gallbladder emptying rate is from in vitro",
      "experiments or the literature, and predictions were compared with",
      "the same patients' plasma profiles (0-24 h)."
    )
  )

  ini({
    # Oral absorption (Table S2)
    lka <- fixed(log(0.244))
    label("Absorption rate constant from intestine to liver (1/h)") # Table S2 ka 0.244 h-1 (internal AZ popPK)
    fa <- fixed(0.5)
    label("Fraction of intestinal drug absorbed into the liver per pass (unitless)") # Table S2 F 0.5 (Martin 2003)

    # Enterohepatic recirculation: gallbladder emptying rate optimised in
    # model 2 and carried into model 3 (0.0013 1/min = 0.078 1/h)
    lkehc <- log(0.0013 * 60)
    label("Gallbladder emptying rate constant (1/h)") # Table S2 kb 0.0013 min-1, 'Based on [14] and optimized'

    # In vitro uptake kinetics in transfected HEK293 cells (Figure 3e);
    # CL_transporter = Vmax / Km (Eq. 2), in uL/min/mg cell protein
    lvmax_oatp1b1 <- fixed(log(24.5))
    label("OATP1B1 Vmax in HEK293 cells, per mg cell protein (pmol/min/mg)") # Figure 3e Vmax 24.5
    lkm_oatp1b1 <- fixed(log(9.54))
    label("OATP1B1 Km in HEK293 cells (uM)") # Figure 3e Km 9.54; Table S3
    lvmax_oatp1b3 <- fixed(log(22.1))
    label("OATP1B3 Vmax in HEK293 cells, per mg cell protein (pmol/min/mg)") # Figure 3e Vmax 22.1
    lkm_oatp1b3 <- fixed(log(17.2))
    label("OATP1B3 Km in HEK293 cells (uM)") # Figure 3e Km 17.2; Table S3
    lvmax_oatp2b1 <- fixed(log(6.83))
    label("OATP2B1 Vmax in HEK293 cells, per mg cell protein (pmol/min/mg)") # Figure 3e Vmax 6.83
    lkm_oatp2b1 <- fixed(log(14.7))
    label("OATP2B1 Km in HEK293 cells (uM)") # Figure 3e Km 14.7; Table S3
    lvmax_ntcp <- fixed(log(300))
    label("NTCP Vmax in HEK293 cells, per mg cell protein (pmol/min/mg)") # Figure 3e Vmax 300
    lkm_ntcp <- fixed(log(192))
    label("NTCP Km in HEK293 cells (uM)") # Figure 3e Km 192; Table S3

    # Transporter protein concentration in the transfected cells (E_cell, Eq. 3)
    e_cell_oatp1b1 <- fixed(1.3)
    label("OATP1B1 protein concentration in the transfected cells, per mg cell protein (pmol/mg)") # Figure 3e 1.3
    e_cell_oatp1b3 <- fixed(1.1)
    label("OATP1B3 protein concentration in the transfected cells, per mg cell protein (pmol/mg)") # Figure 3e 1.1
    e_cell_oatp2b1 <- fixed(6.2)
    label("OATP2B1 protein concentration in the transfected cells, per mg cell protein (pmol/mg)") # Figure 3e 6.2
    e_cell_ntcp <- fixed(0.9)
    label("NTCP protein concentration in the transfected cells, per mg cell protein (pmol/mg)") # Figure 3e 0.9

    ra_oatp1b1_mt <- fixed(0.1)
    label("OATP1B1 activity of the c.521C variant relative to wild type (unitless)") # Results: 521C uptake 10% of 521T (Ho 2006), applied in model 3

    # Passive diffusion and hepatic clearances (Table S2)
    clint_passive <- fixed(0.71)
    label("Passive uptake clearance in mock-transfected HEK293 cells, per mg cell protein (uL/min/mg)") # Table S2 CLpassive 0.71 (printed 'pmol/min/mg protein')
    clint_bile <- fixed(1.23)
    label("Biliary clearance per million hepatocytes (uL/min/10^6)") # Table S2 CLbile 1.23 uL/min/10^6 hepatocytes
    cl_efflux <- fixed(0)
    label("Active efflux clearance from liver to blood (L/h)") # Table S2 CLefflux 0
    lcl_hepatic_metabolism <- fixed(log(3.52))
    label("Hepatic metabolic clearance (L/h)") # Table S2 CLmet 3.52 L/h (Martin 2003)
    lcl_renal <- fixed(log(13.6))
    label("Renal clearance from blood (L/h)") # Table S2 CLrenal 13.6 L/h (Martin 2003)

    # Volumes per kg body weight (Table S2)
    lvc <- fixed(log(0.227))
    label("Volume of distribution (blood compartment) per kg body weight (L/kg)") # Table S2 Vblood 0.227 L/kg
    lv_liver <- fixed(log(0.021))
    label("Liver volume per kg body weight (L/kg)") # Table S2 Liver fraction 0.021 L/kg
  })
  model({
    # Physiological scaling constants (Table S2 and Eq. 3)
    homppgl <- 88 # mg homogenate protein per g liver (Table S2 'Liver protein'; Eq. 3 HomPPGL)
    hepatocellularity <- 120 # 10^6 hepatocytes per g liver (Table S2 'Liver cellcount')
    ul_min_to_l_h <- 60 / 1e6 # uL/min -> L/h

    # Liver weight in g (Table S2 Wliver; Mathuramon 2009), gender M = 1
    male <- 1 - SEXF
    wliver <- 704.06 + 8.52 * WT + 1.63 * AGE + 123.38 * male

    # Transporter-mediated uptake clearance, uL/min/g liver (Eqs. 2-3)
    carrier_521c <- SNP_SLCO1B1_RS4149056_HET + SNP_SLCO1B1_RS4149056_HOM
    act_oatp1b1 <- 1
    if (carrier_521c > 0) act_oatp1b1 <- ra_oatp1b1_mt
    cl_up_oatp1b1 <- exp(lvmax_oatp1b1) / exp(lkm_oatp1b1) * act_oatp1b1 * LIVER_OATP1B1_ABUNDANCE / e_cell_oatp1b1
    cl_up_oatp1b3 <- exp(lvmax_oatp1b3) / exp(lkm_oatp1b3) * LIVER_OATP1B3_ABUNDANCE / e_cell_oatp1b3
    cl_up_oatp2b1 <- exp(lvmax_oatp2b1) / exp(lkm_oatp2b1) * LIVER_OATP2B1_ABUNDANCE / e_cell_oatp2b1
    cl_up_ntcp <- exp(lvmax_ntcp) / exp(lkm_ntcp) * LIVER_NTCP_ABUNDANCE / e_cell_ntcp
    cl_uptake_g <- (cl_up_oatp1b1 + cl_up_oatp1b3 + cl_up_oatp2b1 + cl_up_ntcp) * homppgl

    # Whole-liver clearances, L/h
    cl_uptake <- cl_uptake_g * wliver * ul_min_to_l_h
    cl_passive <- clint_passive * homppgl * wliver * ul_min_to_l_h
    cl_bile <- clint_bile * hepatocellularity * wliver * ul_min_to_l_h
    cl_hepatic_metabolism <- exp(lcl_hepatic_metabolism)
    cl_renal <- exp(lcl_renal)

    ka <- exp(lka)
    kehc <- exp(lkehc)
    vc <- exp(lvc) * WT
    v_liver <- exp(lv_liver) * WT

    # Eqs. 4-7. Eq. 7 as printed subtracts CL_uptake * B / V_B twice; the
    # single term used here conserves mass with Eq. 5 and Figure 4a.
    d/dt(intestine) <- kehc * gallbladder - ka * intestine
    d/dt(liver) <- ka * intestine * fa + (cl_uptake + cl_passive) * central / vc -
      (cl_passive + cl_efflux + cl_bile + cl_hepatic_metabolism) * liver / v_liver
    d/dt(gallbladder) <- cl_bile * liver / v_liver - kehc * gallbladder
    d/dt(central) <- (cl_passive + cl_efflux) * liver / v_liver -
      (cl_passive + cl_uptake + cl_renal) * central / vc

    # mg/L -> ng/mL
    Cc <- 1000 * central / vc
  })
}
