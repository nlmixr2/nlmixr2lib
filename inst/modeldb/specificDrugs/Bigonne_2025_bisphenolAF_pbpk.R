Bigonne_2025_bisphenolAF_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, flow-limited; transcribed from the authors' deposited Python/odeint code).",
    "Human physiologically based kinetic (PBK) model for bisphenol AF (BPAF) and its glucuronide",
    "(BPAF-g) after oral exposure. Nineteen-compartment mass balance: a gastrointestinal uptake",
    "chain (stomach -> gut lumen -> gut tissue -> liver), perfusion-limited brain, fat, skin,",
    "rapidly- and slowly-perfused lumps, thyroid, and the sex-specific endocrine target organ",
    "(testes in males, breasts in females) around a single well-mixed blood pool; hepatic",
    "substrate-inhibition glucuronidation; a glucuronide submodel with biliary enterohepatic cycling",
    "(the biliary glucuronide reverts to parent in the gut lumen) and renal filtration plus",
    "active renal secretion; parent urinary and faecal excretion. Deterministic typical-value",
    "(no IIV, no residual error); the paper's uncertainty bands come from Monte-Carlo resampling",
    "of the physiological and kinetic parameters, demonstrated in the vignette. Reference physiology",
    "is the adult man (WT=73 kg, SEXF=0); the fv_*/fq_* fractions, co, sfg, gfrc, gest and the",
    "surface areas are overridden per physiological standard (man, woman, child, toddler).",
    "Companion models: the Bigonne_2025 bisphenolA/AF/B/E/F/M/S_pbpk set.",
    sep = " "
  )
  reference <- paste(
    "Bigonne H, Rolof A, Potapova I, Sturla SJ, Aichinger G. (2025).",
    "Human Internal Exposures of Bisphenol A and Six Data-Poor Analogs Predicted by",
    "Physiologically Based Kinetic Models with Multimodal Parametrization.",
    "Environmental Science & Technology 59(39):20919-20930.",
    "doi:10.1021/acs.est.5c00513. PMCID PMC12509328.",
    "Deposited code: https://gitlab.ethz.ch/eth_toxlab/pbk_model_bisphenol_analogs (commit 7c52c806).",
    sep = " "
  )
  vignette <- "Bigonne_2025_bisphenols_pbpk"

  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = "nmol/L",
    amount = "nmol",
    weight = "kg"
  )
  dosing <- c("stomach")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Reference adult man 73 kg (Table S2). Scales every tissue volume linearly",
        "(v = fv_* * WT), the hepatic glucuronidation vmax via liver mass, and the",
        "gastric-emptying rate constant by WT^-0.25. To simulate another physiological",
        "standard, override WT together with co and the fv_*/fq_* fractions from that",
        "column of Table S2 (man 73, woman 60, child 19, toddler 10 kg).",
        sep = " "
      ),
      source_name = "BW (kg)"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Selects the sex-specific endocrine target organ: SEXF = 0 (male) activates the",
        "testes compartment and inactivates the breast; SEXF = 1 (female) activates the",
        "breast and inactivates the testes, matching the deposited code's male/female",
        "branch. fv_testes and fv_breast must both stay > 0 (they are physiological",
        "standby volumes); the flow gating by SEXF, not a zero volume, is what makes one",
        "organ present. Reference physiology is the man (SEXF = 0).",
        sep = " "
      ),
      source_name = "sex (physiological standard)"
    )
  )

  paper_specific_parameters <- c(
    "f_enterohepatic",
    "height_m",
    "sa_large_intestine",
    "sa_small_intestine",
    "sf_ontogeny_ugt2b15",
    "ttransi"
  )

  compartmentData <- list(
    # --- Bisphenol AF (parent), amounts in nmol ---
    stomach = list(analyte = "Bisphenol AF", units = "nmol", specimen = "administration site", verified = TRUE),
    gut_lumen = list(analyte = "Bisphenol AF", units = "nmol", specimen = "not applicable", verified = TRUE),
    a_gut = list(analyte = "Bisphenol AF", units = "nmol", specimen = "tissue", verified = TRUE),
    a_liver = list(analyte = "Bisphenol AF", units = "nmol", specimen = "tissue", verified = TRUE),
    a_blood = list(analyte = "Bisphenol AF", units = "nmol", specimen = "whole blood", verified = TRUE),
    a_brain = list(analyte = "Bisphenol AF", units = "nmol", specimen = "tissue", verified = TRUE),
    a_slowly_perfused = list(analyte = "Bisphenol AF", units = "nmol", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused = list(analyte = "Bisphenol AF", units = "nmol", specimen = "tissue", verified = TRUE),
    a_fat = list(analyte = "Bisphenol AF", units = "nmol", specimen = "tissue", verified = TRUE),
    a_skin = list(analyte = "Bisphenol AF", units = "nmol", specimen = "tissue", verified = TRUE),
    testes = list(analyte = "Bisphenol AF", units = "nmol", specimen = "tissue", verified = TRUE),
    a_thyroid = list(analyte = "Bisphenol AF", units = "nmol", specimen = "tissue", verified = TRUE),
    a_breast = list(analyte = "Bisphenol AF", units = "nmol", specimen = "tissue", verified = TRUE),
    a_feces = list(analyte = "Bisphenol AF", units = "nmol", specimen = "faeces", verified = TRUE),
    urine = list(analyte = "Bisphenol AF", units = "nmol", specimen = "urine", verified = TRUE),
    # --- BPAF glucuronide, amounts in nmol ---
    a_liver_gluc = list(analyte = "BPAF glucuronide", units = "nmol", specimen = "tissue", verified = TRUE),
    a_bile_gluc = list(analyte = "BPAF glucuronide", units = "nmol", specimen = "bile", verified = TRUE),
    a_blood_gluc = list(analyte = "BPAF glucuronide", units = "nmol", specimen = "whole blood", verified = TRUE),
    urine_gluc = list(analyte = "BPAF glucuronide", units = "nmol", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = "adult (man/woman 30 y), child 5 y, toddler 1 y (Table S2)",
    weight_range = "10-73 kg across the four physiological standards (Table S2)",
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "healthy reference individual",
    dose_range = "environmentally relevant oral intake; single-dose 336 ng/kg bw (man, scenario 5)",
    regions = "ETH Zurich; physiology ICRP (2002) report 89",
    notes = paste(
      "Physiologically based forward model, not a population fit: n_subjects = 0.",
      "Parameters are entirely in-vivo-data-independent (QSAR partition coefficients,",
      "in-vitro glucuronidation, rat-to-human extrapolated enterohepatic rate EHCr).",
      "MW(BPAF) = 336.06 g/mol (Table S3) converts an external ng/kg dose to the nmol the",
      "model doses into the stomach; applied in the vignette, not the ODEs. EHCr is the",
      "man value 0.81 (Table S10); the woman value is 0.89, child and toddler reuse the",
      "man value. Hepatic glucuronidation is substrate-inhibition (microsome data, Karrer 2018).",
      sep = " "
    )
  )

  paper_specific_compartments <- c("a_thyroid", "a_breast")

  ini({
    # =====================================================================
    # Reference physiology -- adult man, 73 kg (Table S2 / deposited
    # physiology_parameters.csv). fv_* are fractions of body weight; fq_*
    # are fractions of cardiac output. co is absolute cardiac output
    # (L/min). To simulate woman/child/toddler, override these with that
    # column of Table S2 (see the vignette).
    # =====================================================================
    qc <- fixed(6.5); label("Table S2, man cardiac output (L/min)")
    height_m <- fixed(1.76); label("Table S2, man body height (m)")
    sa_small_intestine <- fixed(2917.5); label("Table S2, man small-intestine surface area (dm^2)")
    sa_large_intestine <- fixed(107.8); label("Table S2, man large-intestine surface area (dm^2)")
    ttransi <- fixed(40); label("Table S2, man intestinal transit time (h)")
    thalf_gastric_emptying <- fixed(11.8); label("Table S2, gastric emptying half-time, all human models (min)")
    gfr_bsa_normalized <- fixed(125); label("Table S2, glomerular filtration rate normalised to 1.73 m2, all human models (mL/min)")
    sf_ontogeny_ugt2b15 <- fixed(1); label("Table S2, UGT2B15 ontogeny scaling factor for glucuronidation; man = 1 (unitless)")

    fvol_liver <- fixed(0.032); label("physiology_parameters.csv, man liver volume; fraction of body weight (fraction)")
    fvol_rapidly_perfused <- fixed(0.027); label("man rapidly-perfused volume; fraction of body weight (fraction)")
    fvol_slowly_perfused <- fixed(0.556); label("man slowly-perfused volume; fraction of body weight (fraction)")
    fvol_fat <- fixed(0.204); label("man adipose volume; fraction of body weight (fraction)")
    fvol_skin <- fixed(0.047); label("man skin volume; fraction of body weight (fraction)")
    fvol_brain <- fixed(0.021); label("man brain volume; fraction of body weight (fraction)")
    fvol_testes <- fixed(0.0005); label("man testes volume; fraction of body weight; must stay > 0 (fraction)")
    fvol_breast <- fixed(0.008333333); label("woman breast volume held as female standby; must stay > 0 (fraction)")
    fvol_thyroid <- fixed(0.0003); label("man thyroid volume; fraction of body weight (fraction)")
    fvol_plasma <- fixed(0.07260274); label("man plasma volume; fraction of body weight (fraction)")
    fvol_gut_lumen <- fixed(0.00890411); label("man gut-lumen volume; fraction of body weight (fraction)")
    fvol_gut <- fixed(0.013972603); label("man gut-tissue volume; fraction of body weight (fraction)")
    fvol_kidney <- fixed(0.006); label("man kidney volume; fraction of body weight (fraction)")

    fq_liver <- fixed(0.065); label("physiology_parameters.csv, man liver blood flow; fraction of cardiac output (fraction)")
    fq_fat <- fixed(0.05); label("man adipose blood flow; fraction of cardiac output (fraction)")
    fq_rapidly_perfused <- fixed(1.23); label("man rapidly-perfused (incl. lung) blood flow; fraction of cardiac output (fraction)")
    fq_slowly_perfused <- fixed(0.22); label("man slowly-perfused blood flow; fraction of cardiac output (fraction)")
    fq_skin <- fixed(0.05); label("man skin blood flow; fraction of cardiac output (fraction)")
    fq_gut <- fixed(0.14); label("man gut-tissue blood flow; fraction of cardiac output (fraction)")
    fq_brain <- fixed(0.12); label("man brain blood flow; fraction of cardiac output (fraction)")
    fq_breast <- fixed(0.004); label("woman breast blood flow held as female standby; fraction of cardiac output (fraction)")
    fq_testes <- fixed(0.0005); label("man testes blood flow; fraction of cardiac output (fraction)")
    fq_thyroid <- fixed(0.015); label("man thyroid blood flow; fraction of cardiac output (fraction)")
    fq_kidney <- fixed(0.19); label("man kidney blood flow; fraction of cardiac output (fraction)")

    # =====================================================================
    # Bisphenol AF physicochemistry and partition coefficients
    # (molecule_parameters.csv; Table S3 and Table S5). Tissue:blood
    # partition coefficients are averaged QSAR predictions (Rodgers &
    # Rowland; Lobell & Sivarajah).
    # =====================================================================
    papp <- fixed(0.81); label("Table S5/molecule_parameters.csv, BPAF Caco-2 apparent permeability input to the ka QSAR (10^-6 cm/s)")
    pc_liver <- fixed(29.72); label("Table S5, BPAF liver:blood partition (unitless)")
    pc_fat <- fixed(199.61); label("Table S5, BPAF adipose:blood partition (unitless)")
    pc_rapidly_perfused <- fixed(31.81235); label("Table S5, BPAF rapidly-perfused:blood partition (unitless)")
    pc_slowly_perfused <- fixed(19.67748); label("Table S5, BPAF slowly-perfused:blood partition (unitless)")
    pc_brain <- fixed(57.27); label("Table S5, BPAF brain:blood partition (unitless)")
    pc_skin <- fixed(88.66); label("Table S5, BPAF skin:blood partition (unitless)")
    pc_gut <- fixed(59.39); label("Table S5, BPAF gut-tissue:blood partition (unitless)")
    pc_thyroid <- fixed(39.13); label("Table S5, BPAF thyroid:blood partition (unitless)")
    pc_testes <- fixed(11.42); label("Table S5, BPAF testes:blood partition (unitless)")
    pc_breast <- fixed(48.9); label("Table S5, BPAF breast:blood partition (unitless)")
    pc_liver_gluc <- fixed(0.09); label("Table S5, BPAF-glucuronide liver:blood partition (unitless)")
    fu_parent <- fixed(0.019); label("Table S5, BPAF fraction unbound in plasma (fraction)")
    fu_gluc <- fixed(0.03); label("Table S5, BPAF-glucuronide fraction unbound in plasma (fraction)")

    # =====================================================================
    # Hepatic glucuronidation -- substrate-inhibition. vmax is scaled to nmol/h in the
    # model block (liver mass, ontogeny factor sfg, and for the S9 condition
    # the 60 min/h and S9-content factors).
    # =====================================================================
    km_liver_gluc <- fixed(4210); label("microsome kinetics (Karrer 2018, deposited molecule_parameters.csv), BPAF hepatic glucuronidation Km (nM)")
    vmax_liver_gluc <- fixed(5660); label("microsome kinetics (Karrer 2018, deposited molecule_parameters.csv), BPAF hepatic glucuronidation Vmax; pre-scaled per gram liver (nmol/h/g)")
    k_substrateinh <- fixed(219000); label("microsome kinetics (Karrer 2018, deposited molecule_parameters.csv), BPAF hepatic glucuronidation substrate-inhibition constant Ksi (nM)")

    # =====================================================================
    # Enterohepatic circulation rate -- Table S10 (man). Fraction of hepatic
    # glucuronide routed to bile (and of renal secretion); child and toddler
    # reuse the man value, the woman value differs (see population notes).
    # =====================================================================
    f_enterohepatic <- fixed(0.81); label("Table S10, BPAF enterohepatic circulation rate, man (fraction)")
  })

  model({
    # -------------------------------------------------------------------
    # 1. Cardiac output (L/h) and regional blood flows (L/h). Flows are a
    #    fraction of cardiac output; the rapidly-perfused fraction exceeds
    #    1 because it lumps the lung (deposited physiology table).
    # -------------------------------------------------------------------
    co_lh <- qc * 60
    q_liver <- fq_liver * co_lh
    q_fat <- fq_fat * co_lh
    q_rapidly <- fq_rapidly_perfused * co_lh
    q_slowly <- fq_slowly_perfused * co_lh
    q_skin <- fq_skin * co_lh
    q_gut <- fq_gut * co_lh
    q_brain <- fq_brain * co_lh
    q_breast <- fq_breast * co_lh
    q_testes <- fq_testes * co_lh
    q_thyroid <- fq_thyroid * co_lh
    q_kidney <- fq_kidney * co_lh

    # -------------------------------------------------------------------
    # 2. Compartment volumes (L); tissue fractions of body weight.
    # -------------------------------------------------------------------
    v_liver <- fvol_liver * WT
    v_fat <- fvol_fat * WT
    v_rapidly <- fvol_rapidly_perfused * WT
    v_slowly <- fvol_slowly_perfused * WT
    v_skin <- fvol_skin * WT
    v_brain <- fvol_brain * WT
    v_testes <- fvol_testes * WT
    v_breast <- fvol_breast * WT
    v_thyroid <- fvol_thyroid * WT
    v_plasma <- fvol_plasma * WT
    v_gut_lumen <- fvol_gut_lumen * WT
    v_gut <- fvol_gut * WT
    v_kidney <- fvol_kidney * WT

    # -------------------------------------------------------------------
    # 3. Body surface area (m^2, Mosteller) and glomerular filtration (L/h,
    #    body-size adjusted). GFR enters urinary filtration of unbound drug.
    # -------------------------------------------------------------------
    bsa <- sqrt(height_m * 100 * WT / 3600)
    gfr <- gfr_bsa_normalized * (60 / 1000) * (bsa / 1.73)

    # -------------------------------------------------------------------
    # 4. Gastric emptying (1/h, allometric), intestinal transit (1/h), and
    #    intestinal uptake clearance ka (L/h) from the permeability QSAR.
    # -------------------------------------------------------------------
    kst <- -log(0.5) / (thalf_gastric_emptying / 60) / WT^0.25
    fecflow <- 1 / ttransi
    peff <- 10^(0.4926 * log10(papp) - 0.1454) * 1e-4
    peff_dmh <- peff / 10 * 3600
    ka <- peff_dmh * (sa_small_intestine + sa_large_intestine)

    # Hepatic glucuronidation Vmax scaled to nmol/h. Microsome condition: the
    # deposited Vmax is already per gram liver, so it is multiplied by liver
    # mass (g) and the ontogeny factor sfg only.
    vmax_total <- vmax_liver_gluc * (v_liver * 1000) * sf_ontogeny_ugt2b15

    # -------------------------------------------------------------------
    # 5. Concentrations (nmol/L). c_art arterial; cv_* venous-outflow
    #    (tissue concentration / partition coefficient).
    # -------------------------------------------------------------------
    c_art <- a_blood / v_plasma
    c_gut_lumen <- gut_lumen / v_gut_lumen
    cv_gut <- a_gut / v_gut / pc_gut
    cv_liver <- a_liver / v_liver / pc_liver
    cv_brain <- a_brain / v_brain / pc_brain
    cv_slowly <- a_slowly_perfused / v_slowly / pc_slowly_perfused
    cv_rapidly <- a_rapidly_perfused / v_rapidly / pc_rapidly_perfused
    cv_fat <- a_fat / v_fat / pc_fat
    cv_skin <- a_skin / v_skin / pc_skin
    cv_thyroid <- a_thyroid / v_thyroid / pc_thyroid
    cv_testes <- testes / v_testes / pc_testes
    cv_breast <- a_breast / v_breast / pc_breast
    cv_liver_gluc <- a_liver_gluc / v_liver / pc_liver_gluc
    c_blood_gluc <- a_blood_gluc / v_plasma

    # Sex gating: male (SEXF = 0) perfuses the testes, female (SEXF = 1) the
    # breast (deposited code's male/female branch). fv_testes and fv_breast
    # stay > 0, so the inactive organ's amount holds at 0 with a finite
    # concentration (no division by zero).
    sex_m <- 1 - SEXF

    # -------------------------------------------------------------------
    # 6. Flows (nmol/h).
    # -------------------------------------------------------------------
    st_intake <- kst * stomach
    gl_intake <- ka * c_gut_lumen
    gt_intake <- q_gut * cv_gut
    bile_to_gut <- a_bile_gluc
    fec <- fecflow * gut_lumen

    art_liver <- q_liver * c_art
    ven_liver <- q_liver * cv_liver
    art_brain <- q_brain * c_art
    ven_brain <- q_brain * cv_brain
    art_slowly <- q_slowly * c_art
    ven_slowly <- q_slowly * cv_slowly
    art_rapidly <- q_rapidly * c_art
    ven_rapidly <- q_rapidly * cv_rapidly
    art_fat <- q_fat * c_art
    ven_fat <- q_fat * cv_fat
    art_skin <- q_skin * c_art
    ven_skin <- q_skin * cv_skin
    art_thyroid <- q_thyroid * c_art
    ven_thyroid <- q_thyroid * cv_thyroid
    art_testes <- q_testes * c_art * sex_m
    ven_testes <- q_testes * cv_testes * sex_m
    art_breast <- q_breast * c_art * SEXF
    ven_breast <- q_breast * cv_breast * SEXF

    ur_parent <- gfr * (c_art * fu_parent)
    r_liver_gluc <- vmax_total * cv_liver / (km_liver_gluc + cv_liver * (1 + cv_liver / k_substrateinh))
    ven_liver_gluc <- (1 - f_enterohepatic) * q_liver * cv_liver_gluc
    biliary <- f_enterohepatic * q_liver * cv_liver_gluc
    ur_gluc_fil <- gfr * (c_blood_gluc * fu_gluc)
    ur_gluc_sec <- c_blood_gluc * q_kidney * f_enterohepatic * (v_kidney / v_liver)

    # -------------------------------------------------------------------
    # 7. Parent mass balance (nmol). Oral bolus enters the stomach; the
    #    biliary glucuronide returns to the gut lumen reverted to parent.
    # -------------------------------------------------------------------
    d/dt(stomach) <- -st_intake
    d/dt(gut_lumen) <- st_intake - gl_intake + bile_to_gut - fec
    d/dt(a_gut) <- gl_intake - gt_intake
    d/dt(a_liver) <- gt_intake + art_liver - ven_liver - r_liver_gluc
    d/dt(a_blood) <- ven_liver - art_liver +
      ven_slowly - art_slowly + ven_rapidly - art_rapidly +
      ven_fat - art_fat + ven_skin - art_skin + ven_brain - art_brain +
      ven_thyroid - art_thyroid + ven_testes - art_testes +
      ven_breast - art_breast - ur_parent
    d/dt(a_brain) <- art_brain - ven_brain
    d/dt(a_slowly_perfused) <- art_slowly - ven_slowly
    d/dt(a_rapidly_perfused) <- art_rapidly - ven_rapidly
    d/dt(a_fat) <- art_fat - ven_fat
    d/dt(a_skin) <- art_skin - ven_skin
    d/dt(testes) <- art_testes - ven_testes
    d/dt(a_thyroid) <- art_thyroid - ven_thyroid
    d/dt(a_breast) <- art_breast - ven_breast
    d/dt(a_feces) <- fec
    d/dt(urine) <- ur_parent

    # -------------------------------------------------------------------
    # 8. Glucuronide mass balance (nmol). Formed in liver; split to bile
    #    (EHCr, cycles to the gut) vs blood (1-EHCr); blood glucuronide is
    #    cleared renally by filtration and active secretion.
    # -------------------------------------------------------------------
    d/dt(a_liver_gluc) <- r_liver_gluc - ven_liver_gluc - biliary
    d/dt(a_bile_gluc) <- biliary - bile_to_gut
    d/dt(a_blood_gluc) <- ven_liver_gluc - ur_gluc_fil - ur_gluc_sec
    d/dt(urine_gluc) <- ur_gluc_fil + ur_gluc_sec

    # -------------------------------------------------------------------
    # 9. Observations (nmol/L = nM). Blood parent (Cc) and glucuronide, plus
    #    the toxicologically relevant organ concentrations.
    # -------------------------------------------------------------------
    Cc <- c_art
    Cblood_gluc <- c_blood_gluc
    Cthyroid <- a_thyroid / v_thyroid
    Ctestes <- testes / v_testes
    Cbreast <- a_breast / v_breast
  })
}
