Shivva_2016_ketoneMonoester_qsp <- function() {
  description <- paste(
    "QSP. Shivva 2016 human systems-pharmacology model for the",
    "gastrointestinal absorption and catabolism of a ketone monoester",
    "((R)-3-hydroxybutyl (R)-3-hydroxybutyrate). 40 states and 173",
    "parameters track the ester, its hydrolysis products butane-1,3-diol",
    "(butanediol) and D-beta-hydroxybutyrate (BHB), and the downstream",
    "ketones acetoacetate (AcAc) and acetone across four gut regions (upper",
    "and lower proximal gut, upper and lower distal gut) with apical",
    "(MCT1/SMCT1) and basolateral (MCT4) carrier-mediated BHB transport, a",
    "portal vein, the liver (site of metabolism and endogenous ketone",
    "production), the systemic circulation and a lumped other-tissues",
    "compartment, plus urinary/faecal/breath excretion. Endogenous AcAc",
    "production in the liver is suppressed by a saturable dual negative",
    "feedback from circulating ketones (BHB + AcAc) and from a lumped",
    "'Other' blood pool (glucose/insulin). First-order and Michaelis-Menten",
    "(including competitive) kinetics; all amounts in mmol, rates in mmol/h,",
    "time in hours. The observed output is blood BHB concentration (mmol/L).",
    "Deterministic: no IIV and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Shivva V, Cox PJ, Clarke K, Veech RL, Tucker IG, Duffull SB (2016).",
    "An In Silico Knockout Model for Gastrointestinal Absorption Using a",
    "Systems Pharmacology Approach - Development and Application for Ketones.",
    "PLoS One 11(9):e0163795. doi:10.1371/journal.pone.0163795.",
    "PMCID: PMC5042539. ODEs and the general rate laws from S1 Methods",
    "(supplement 3), parameter values from S2 Table (supplement 5), initial",
    "conditions from S1 Table (supplement 4), model schematic from Figure 1.",
    sep = " "
  )
  vignette <- "Shivva_2016_ketoneMonoester_qsp"
  dosing <- "ester_upg"

  # Every state is a species of the published reaction network (a compound in
  # a gut region, organ, blood pool or excretion sink); none maps onto a
  # canonical PK compartment role. Names are descriptive forms of the Figure 1
  # / S1 Table state numbers: suffixes upg/lpg/udg/ldg are upper-proximal,
  # lower-proximal, upper-distal and lower-distal gut; _ent is the enterocyte
  # (intracellular) BHB pool; bdiol is butane-1,3-diol; acac is acetoacetate.
  paper_specific_compartments <- c(
    "ester_upg", # state 1
    "bdiol_upg", # state 2
    "bhb_upg", # state 3
    "ester_lpg", # state 4
    "bdiol_lpg", # state 5
    "bhb_lpg", # state 6
    "bhb_lpg_ent", # state 7
    "ester_udg", # state 8
    "bdiol_udg", # state 9
    "bhb_udg", # state 10
    "bhb_udg_ent", # state 11
    "ester_ldg", # state 12
    "bdiol_ldg", # state 13
    "bhb_ldg", # state 14
    "bhb_ldg_ent", # state 15
    "bhb_portal", # state 16
    "ester_liver", # state 17
    "bdiol_liver", # state 18
    "bhb_liver", # state 19
    "acac_liver", # state 20
    "acetone_liver", # state 21
    "ester_blood", # state 22
    "bdiol_blood", # state 23
    "bhb_blood", # state 24 (observed as blood BHB concentration)
    "acac_blood", # state 25
    "acetone_blood", # state 26
    "ester_tissue", # state 27
    "bdiol_tissue", # state 28
    "bhb_tissue", # state 29
    "acac_tissue", # state 30
    "acetone_tissue", # state 31
    "ester_urine", # state 32
    "bdiol_urine", # state 33
    "bhb_urine", # state 34
    "acac_urine", # state 35
    "acetone_breath", # state 36
    "other_blood", # state 37 (lumped glucose/insulin feedback pool)
    "ester_faeces", # state 38
    "bdiol_faeces", # state 39
    "bhb_faeces" # state 40
  )

  # All 144 estimated/literature constants below belong to this systems model
  # alone (Shivva 2016 reaction network) and are reused by no other model, so
  # they are declared paper-specific rather than registered. J* are first-order
  # rate constants (1/h), f* fractional molar splits, Vmax_*/km_* carrier
  # kinetics, Imax_*/IC50_* the dual feedback, Rate*/kout* endogenous production.
  paper_specific_parameters <- c(
    "khydrolysis_ester_upg",
    "f_hydrolysis_ester_upg",
    "k_ester_upg_ester_liver",
    "f_ester_upg_ester_liver",
    "k_ester_upg_ester_lpg",
    "f_ester_upg_ester_lpg",
    "k_bdiol_upg_bdiol_liver",
    "f_bdiol_upg_bdiol_liver",
    "k_bdiol_upg_bdiol_lpg",
    "f_bdiol_upg_bdiol_lpg",
    "k_bhb_upg_bhb_portal",
    "f_bhb_upg_bhb_portal",
    "k_bhb_upg_bhb_lpg",
    "f_bhb_upg_bhb_lpg",
    "khydrolysis_ester_lpg",
    "f_hydrolysis_ester_lpg",
    "k_ester_lpg_ester_liver",
    "f_ester_lpg_ester_liver",
    "k_ester_lpg_ester_udg",
    "f_ester_lpg_ester_udg",
    "k_bdiol_lpg_bdiol_liver",
    "f_bdiol_lpg_bdiol_liver",
    "k_bdiol_lpg_bdiol_udg",
    "f_bdiol_lpg_bdiol_udg",
    "Vmax_MCT1_PSI",
    "Vmax_SMCT1_PSI",
    "f_bhb_lpg_bhb_lpg_ent",
    "k_bhb_lpg_bhb_portal",
    "f_bhb_lpg_bhb_portal",
    "k_bhb_lpg_bhb_udg",
    "f_bhb_lpg_bhb_udg",
    "Vmax_MCT4_PSI",
    "khydrolysis_ester_udg",
    "f_hydrolysis_ester_udg",
    "k_ester_udg_ester_liver",
    "f_ester_udg_ester_liver",
    "k_ester_udg_ester_ldg",
    "f_ester_udg_ester_ldg",
    "k_bdiol_udg_bdiol_liver",
    "f_bdiol_udg_bdiol_liver",
    "k_bdiol_udg_bdiol_ldg",
    "f_bdiol_udg_bdiol_ldg",
    "Vmax_MCT1_DSI",
    "Vmax_SMCT1_DSI",
    "sf_bhb_udg_bhb_udg_ent",
    "k_bhb_udg_bhb_portal",
    "f_bhb_udg_bhb_portal",
    "k_bhb_udg_bhb_ldg",
    "f_bhb_udg_bhb_ldg",
    "Vmax_MCT4_DSI",
    "khydrolysis_ester_ldg",
    "f_hydrolysis_ester_ldg",
    "k_ester_ldg_ester_liver",
    "f_ester_ldg_ester_liver",
    "k_ester_ldg_ester_faeces",
    "f_ester_ldg_ester_faeces",
    "k_bdiol_ldg_bdiol_liver",
    "f_bdiol_ldg_bdiol_liver",
    "k_bdiol_ldg_bdiol_faeces",
    "f_bdiol_ldg_bdiol_faeces",
    "Vmax_MCT1_Colon",
    "Vmax_SMCT1_Colon",
    "f_bhb_ldg_bhb_ldg_ent",
    "k_bhb_ldg_bhb_portal",
    "f_bhb_ldg_bhb_portal",
    "k_bhb_ldg_bhb_faeces",
    "f_bhb_ldg_bhb_faeces",
    "Vmax_MCT4_Colon",
    "Vmax_MCT1_Liver",
    "khydrolysis_ester_liver",
    "f_hydrolysis_ester_liver",
    "k_ester_liver_ester_blood",
    "f_ester_liver_ester_blood",
    "k_bdiol_liver_bdiol_blood",
    "f_bdiol_liver_bdiol_blood",
    "k_bdiol_liver_bhb_liver",
    "f_bdiol_liver_bhb_liver",
    "f_bhb_liver_bhb_blood",
    "k_bhb_liver_acac_liver",
    "f_bhb_liver_acac_liver",
    "k_acac_liver_bhb_liver",
    "f_acac_liver_bhb_liver",
    "k_acac_liver_acetone_liver",
    "f_acac_liver_acetone_liver",
    "f_acac_liver_acac_blood",
    "Vmax_MCT1_Liver_AcAc",
    "Imax_1",
    "IC50_1",
    "k_acetone_liver_acetone_blood",
    "khydrolysis_ester_blood",
    "f_ester_blood_ester_tissue",
    "k_ester_blood_ester_tissue",
    "f_ester_blood_ester_liver",
    "k_ester_blood_ester_liver",
    "f_hydrolysis_ester_blood",
    "k_bdiol_blood_bdiol_tissue",
    "f_bdiol_blood_bdiol_tissue",
    "k_bdiol_blood_bdiol_liver",
    "f_bdiol_blood_bdiol_liver",
    "k_bdiol_blood_bhb_blood",
    "f_bdiol_blood_bhb_blood",
    "f_bhb_blood_bhb_tissue",
    "f_bhb_blood_bhb_liver",
    "Vmax_MCT1_OT",
    "Vmax_MCT2_OT",
    "sf_acac_blood_acac_tissue",
    "f_acac_blood_acac_liver",
    "k_acac_blood_acetone_blood",
    "f_acac_blood_acetone_blood",
    "Vmax_MCT1_OT_AcAc",
    "Vmax_MCT2_OT_AcAc",
    "k_acetone_blood_acetone_tissue",
    "f_acetone_blood_acetone_tissue",
    "k_acetone_blood_acetone_liver",
    "f_acetone_blood_acetone_liver",
    "k_ester_tissue_ester_blood",
    "f_ester_tissue_ester_blood",
    "k_ester_tissue_ester_urine",
    "f_ester_tissue_ester_urine",
    "k_bdiol_tissue_bdiol_blood",
    "f_bdiol_tissue_bdiol_blood",
    "k_bdiol_tissue_bdiol_urine",
    "f_bdiol_tissue_bdiol_urine",
    "k_bhb_tissue_acac_tissue",
    "f_bhb_tissue_acac_tissue",
    "f_bhb_tissue_bhb_blood",
    "k_bhb_tissue_bhb_urine",
    "f_bhb_tissue_bhb_urine",
    "k_acac_tissue_bhb_tissue",
    "f_acac_tissue_bhb_tissue",
    "kutilization_acac_tissue",
    "f_utilization_acac_tissue",
    "sf_acac_tissue_acac_blood",
    "k_acac_tissue_acac_urine",
    "f_acac_tissue_acac_urine",
    "k_acetone_tissue_acetone_blood",
    "f_acetone_tissue_acetone_blood",
    "k_acetone_tissue_acetone_breath",
    "f_acetone_tissue_acetone_breath",
    "RateinG",
    "koutG",
    "Imax_2",
    "IC50_2",
    "Rate_in"
  )

  units <- list(
    time = "h",
    dosing = "mmol (an oral dose of the ketone monoester is a bolus of the ester amount into ester_upg; mg/kg doses convert with molar mass 176.21 g/mol and body weight)",
    concentration = "mmol/L (blood BHB)"
  )

  covariateData <- list()

  compartmentData <- list(
    ester_upg = list(
      analyte = "ketone monoester in the upper proximal gut lumen",
      units = "mmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    bdiol_upg = list(
      analyte = "butane-1,3-diol in the upper proximal gut lumen",
      units = "mmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    bhb_upg = list(
      analyte = "BHB in the upper proximal gut lumen",
      units = "mmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    ester_lpg = list(
      analyte = "ketone monoester in the lower proximal gut lumen",
      units = "mmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    bdiol_lpg = list(
      analyte = "butane-1,3-diol in the lower proximal gut lumen",
      units = "mmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    bhb_lpg = list(
      analyte = "BHB in the lower proximal gut lumen",
      units = "mmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    bhb_lpg_ent = list(
      analyte = "BHB in the lower proximal gut enterocyte",
      units = "mmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ester_udg = list(
      analyte = "ketone monoester in the upper distal gut lumen",
      units = "mmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    bdiol_udg = list(
      analyte = "butane-1,3-diol in the upper distal gut lumen",
      units = "mmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    bhb_udg = list(
      analyte = "BHB in the upper distal gut lumen",
      units = "mmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    bhb_udg_ent = list(
      analyte = "BHB in the upper distal gut enterocyte",
      units = "mmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ester_ldg = list(
      analyte = "ketone monoester in the lower distal gut (colon) lumen",
      units = "mmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    bdiol_ldg = list(
      analyte = "butane-1,3-diol in the lower distal gut (colon) lumen",
      units = "mmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    bhb_ldg = list(
      analyte = "BHB in the lower distal gut (colon) lumen",
      units = "mmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    bhb_ldg_ent = list(
      analyte = "BHB in the lower distal gut (colon) enterocyte",
      units = "mmol",
      specimen = "tissue",
      verified = TRUE
    ),
    bhb_portal = list(analyte = "BHB in the portal vein", units = "mmol", specimen = "plasma", verified = TRUE),
    ester_liver = list(analyte = "ketone monoester in the liver", units = "mmol", specimen = "tissue", verified = TRUE),
    bdiol_liver = list(analyte = "butane-1,3-diol in the liver", units = "mmol", specimen = "tissue", verified = TRUE),
    bhb_liver = list(analyte = "BHB in the liver", units = "mmol", specimen = "tissue", verified = TRUE),
    acac_liver = list(analyte = "acetoacetate in the liver", units = "mmol", specimen = "tissue", verified = TRUE),
    acetone_liver = list(analyte = "acetone in the liver", units = "mmol", specimen = "tissue", verified = TRUE),
    ester_blood = list(
      analyte = "ketone monoester in the systemic circulation",
      units = "mmol",
      specimen = "whole blood",
      verified = TRUE
    ),
    bdiol_blood = list(
      analyte = "butane-1,3-diol in the systemic circulation",
      units = "mmol",
      specimen = "whole blood",
      verified = TRUE
    ),
    bhb_blood = list(
      analyte = "BHB in the systemic circulation (observed)",
      units = "mmol",
      specimen = "whole blood",
      verified = TRUE
    ),
    acac_blood = list(
      analyte = "acetoacetate in the systemic circulation",
      units = "mmol",
      specimen = "whole blood",
      verified = TRUE
    ),
    acetone_blood = list(
      analyte = "acetone in the systemic circulation",
      units = "mmol",
      specimen = "whole blood",
      verified = TRUE
    ),
    ester_tissue = list(
      analyte = "ketone monoester in other tissues",
      units = "mmol",
      specimen = "tissue",
      verified = TRUE
    ),
    bdiol_tissue = list(
      analyte = "butane-1,3-diol in other tissues",
      units = "mmol",
      specimen = "tissue",
      verified = TRUE
    ),
    bhb_tissue = list(analyte = "BHB in other tissues", units = "mmol", specimen = "tissue", verified = TRUE),
    acac_tissue = list(analyte = "acetoacetate in other tissues", units = "mmol", specimen = "tissue", verified = TRUE),
    acetone_tissue = list(analyte = "acetone in other tissues", units = "mmol", specimen = "tissue", verified = TRUE),
    ester_urine = list(
      analyte = "ketone monoester excreted (kidney)",
      units = "mmol",
      specimen = "urine",
      verified = TRUE
    ),
    bdiol_urine = list(
      analyte = "butane-1,3-diol excreted (kidney)",
      units = "mmol",
      specimen = "urine",
      verified = TRUE
    ),
    bhb_urine = list(analyte = "BHB excreted (kidney)", units = "mmol", specimen = "urine", verified = TRUE),
    acac_urine = list(analyte = "acetoacetate excreted (kidney)", units = "mmol", specimen = "urine", verified = TRUE),
    acetone_breath = list(
      analyte = "acetone expelled in breath (lungs)",
      units = "mmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    other_blood = list(
      analyte = "lumped 'Other' blood pool (glucose/insulin) driving feedback on endogenous ketogenesis",
      units = "mmol",
      specimen = "whole blood",
      verified = TRUE
    ),
    ester_faeces = list(
      analyte = "ketone monoester lost to faeces",
      units = "mmol",
      specimen = "faeces",
      verified = TRUE
    ),
    bdiol_faeces = list(
      analyte = "butane-1,3-diol lost to faeces",
      units = "mmol",
      specimen = "faeces",
      verified = TRUE
    ),
    bhb_faeces = list(analyte = "BHB lost to faeces", units = "mmol", specimen = "faeces", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Healthy adults; a systems model calibrated to mean blood BHB from a clinical ketone-monoester study (Clarke 2012, reference 30).",
    dose_range = paste(
      "Calibration: single oral doses of 192 and 573 mg/kg of the ketone",
      "monoester (the extreme doses of the clinical study), compared against",
      "mean +/- SEM blood BHB (Figure 2).",
      sep = " "
    ),
    notes = paste(
      "Mechanistic (bottom-up) systems-pharmacology model. Physiological rate",
      "constants (gut transit, organ volumes) and transporter km values come",
      "from the literature; transporter Vmax values were scaled from in vitro",
      "/ preclinical data; a small number of sensitive parameters (see S3/S4",
      "Tables) were estimated by extended least squares (fmincon, MATLAB)",
      "against the mean clinical data. The authors state the full parameter",
      "set is generally not identifiable and fit-for-purpose for exploring",
      "gut absorption; no estimation uncertainty is reported.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # All values are fixed constants of the published systems model (Shivva
    # 2016). Amounts are in mmol, rate constants in 1/h, Vmax in mmol/h, km
    # and IC50 in mmol (the Michaelis-Menten laws act on AMOUNTS, not
    # concentrations: S1 Methods Eqs 1-3, km unit 'mmol' in S2 Table). 'J'
    # constants are first-order rate constants; 'f' are the fractional molar
    # splits of a state across its competing processes. Parameter numbers
    # (#N) are the S2 Table (supplement 5) row numbers. 'Estimated' marks a
    # value fitted to the clinical data; the rest are literature/imputed.
    # =====================================================================

    # --- Upper proximal gut: ester (state 1) hydrolysis (Jr1) + paracellular
    #     absorption (Jb1) + transit down (Jw1); its products butanediol (2)
    #     and BHB (3) absorb (Jb2/Jb3) or transit (Jw2/Jw3).
    khydrolysis_ester_upg <- fixed(6.11) ; label("Ester hydrolysis rate constant, upper proximal gut (1/h)")  # S2 Table #1, estimated
    f_hydrolysis_ester_upg <- fixed(0.075) ; label("Ester fraction hydrolysed, upper proximal gut (fraction)")  # S2 Table #2
    k_ester_upg_ester_liver <- fixed(49.99) ; label("Ester paracellular absorption rate constant, upper proximal gut (1/h)")  # S2 Table #3, estimated
    f_ester_upg_ester_liver <- fixed(0.075) ; label("Ester fraction absorbed, upper proximal gut (fraction)")  # S2 Table #4
    k_ester_upg_ester_lpg <- fixed(2.31) ; label("Gastric emptying / transit rate constant from upper proximal gut (1/h)")  # S2 Table #5, Madsen 1991
    f_ester_upg_ester_lpg <- fixed(0.85) ; label("Ester fraction transited from upper proximal gut (fraction)")  # S2 Table #6
    k_bdiol_upg_bdiol_liver <- fixed(10) ; label("Butanediol absorption rate constant, upper proximal gut (1/h)")  # S2 Table #7
    f_bdiol_upg_bdiol_liver <- fixed(0.5) ; label("Butanediol fraction absorbed, upper proximal gut (fraction)")  # S2 Table #8
    k_bdiol_upg_bdiol_lpg <- fixed(2.31) ; label("Butanediol transit rate constant from upper proximal gut (1/h)")  # S2 Table #9, Madsen 1991
    f_bdiol_upg_bdiol_lpg <- fixed(0.5) ; label("Butanediol fraction transited from upper proximal gut (fraction)")  # S2 Table #10
    k_bhb_upg_bhb_portal <- fixed(0.0445) ; label("BHB passive absorption rate constant, upper proximal gut (1/h)")  # S2 Table #11, estimated
    f_bhb_upg_bhb_portal <- fixed(0.2) ; label("BHB fraction passively absorbed, upper proximal gut (fraction)")  # S2 Table #12
    k_bhb_upg_bhb_lpg <- fixed(2.31) ; label("BHB transit rate constant from upper proximal gut (1/h)")  # S2 Table #13, Madsen 1991
    f_bhb_upg_bhb_lpg <- fixed(0.8) ; label("BHB fraction transited from upper proximal gut (fraction)")  # S2 Table #14

    # --- Lower proximal gut: ester (4) hydrolysis/absorption/transit; BHB (6)
    #     active apical uptake (Jw6a, saturable), passive absorption (Jb6) and
    #     transit (Jw6b); enterocyte BHB (7) basolateral exit (Jb7, saturable).
    khydrolysis_ester_lpg <- fixed(20.95) ; label("Ester hydrolysis rate constant, lower proximal gut (1/h)")  # S2 Table #15, estimated
    f_hydrolysis_ester_lpg <- fixed(0.3) ; label("Ester fraction hydrolysed, lower proximal gut (fraction)")  # S2 Table #16
    k_ester_lpg_ester_liver <- fixed(0.0345) ; label("Ester paracellular absorption rate constant, lower proximal gut (1/h)")  # S2 Table #17, estimated
    f_ester_lpg_ester_liver <- fixed(0.05) ; label("Ester fraction absorbed, lower proximal gut (fraction)")  # S2 Table #18
    k_ester_lpg_ester_udg <- fixed(2.85) ; label("Transit rate constant from lower proximal gut (1/h)")  # S2 Table #19, Madsen 1991
    f_ester_lpg_ester_udg <- fixed(0.65) ; label("Ester fraction transited from lower proximal gut (fraction)")  # S2 Table #20
    k_bdiol_lpg_bdiol_liver <- fixed(0.0217) ; label("Butanediol absorption rate constant, lower proximal gut (1/h)")  # S2 Table #21, estimated
    f_bdiol_lpg_bdiol_liver <- fixed(0.2) ; label("Butanediol fraction absorbed, lower proximal gut (fraction)")  # S2 Table #22
    k_bdiol_lpg_bdiol_udg <- fixed(2.85) ; label("Butanediol transit rate constant from lower proximal gut (1/h)")  # S2 Table #23, Madsen 1991
    f_bdiol_lpg_bdiol_udg <- fixed(0.8) ; label("Butanediol fraction transited from lower proximal gut (fraction)")  # S2 Table #24
    Vmax_MCT1_PSI <- fixed(14.75) ; label("MCT1 apical BHB Vmax, proximal small intestine (mmol/h)")  # S2 Table #25, estimated
    km_MCT1_PSI <- fixed(10.1) ; label("MCT1 BHB km, proximal small intestine (mmol)")  # S2 Table #26, Carpenter 1994
    Vmax_SMCT1_PSI <- fixed(5.7) ; label("SMCT1 apical BHB Vmax, proximal small intestine (mmol/h)")  # S2 Table #27
    km_SMCT1_PSI <- fixed(1.44) ; label("SMCT1 BHB km, proximal small intestine (mmol)")  # S2 Table #28, Martin 2006
    f_bhb_lpg_bhb_lpg_ent <- fixed(0.00164) ; label("BHB fraction actively (apical) absorbed, lower proximal gut (fraction)")  # S2 Table #29, estimated
    k_bhb_lpg_bhb_portal <- fixed(0.132) ; label("BHB passive absorption rate constant, lower proximal gut (1/h)")  # S2 Table #30, estimated
    f_bhb_lpg_bhb_portal <- fixed(0.05) ; label("BHB fraction passively absorbed, lower proximal gut (fraction)")  # S2 Table #31
    k_bhb_lpg_bhb_udg <- fixed(2.85) ; label("BHB transit rate constant from lower proximal gut (1/h)")  # S2 Table #32, Madsen 1991
    f_bhb_lpg_bhb_udg <- fixed(0.75) ; label("BHB fraction transited from lower proximal gut (fraction)")  # S2 Table #33
    Vmax_MCT4_PSI <- fixed(520) ; label("MCT4 basolateral BHB Vmax, proximal small intestine (mmol/h)")  # S2 Table #34
    km_MCT4_PSI <- fixed(130) ; label("MCT4 BHB km, proximal small intestine (mmol)")  # S2 Table #35, Manning Fox 2000

    # --- Upper distal gut: ester (8); BHB (10) active apical uptake (Jw10a),
    #     passive absorption (Jb10), transit (Jw10b); enterocyte BHB (11)
    #     basolateral exit (Jb11, saturable).
    khydrolysis_ester_udg <- fixed(0.0152) ; label("Ester hydrolysis rate constant, upper distal gut (1/h)")  # S2 Table #36, estimated
    f_hydrolysis_ester_udg <- fixed(0.5) ; label("Ester fraction hydrolysed, upper distal gut (fraction)")  # S2 Table #37
    k_ester_udg_ester_liver <- fixed(0.806) ; label("Ester paracellular absorption rate constant, upper distal gut (1/h)")  # S2 Table #38, estimated
    f_ester_udg_ester_liver <- fixed(0.005) ; label("Ester fraction absorbed, upper distal gut (fraction)")  # S2 Table #39
    k_ester_udg_ester_ldg <- fixed(2.5) ; label("Transit rate constant from upper distal gut (1/h)")  # S2 Table #40, Madsen 1991
    f_ester_udg_ester_ldg <- fixed(0.495) ; label("Ester fraction transited from upper distal gut (fraction)")  # S2 Table #41
    k_bdiol_udg_bdiol_liver <- fixed(14.74) ; label("Butanediol absorption rate constant, upper distal gut (1/h)")  # S2 Table #42, estimated
    f_bdiol_udg_bdiol_liver <- fixed(0.3) ; label("Butanediol fraction absorbed, upper distal gut (fraction)")  # S2 Table #43
    k_bdiol_udg_bdiol_ldg <- fixed(2.5) ; label("Butanediol transit rate constant from upper distal gut (1/h)")  # S2 Table #44, Madsen 1991
    f_bdiol_udg_bdiol_ldg <- fixed(0.7) ; label("Butanediol fraction transited from upper distal gut (fraction)")  # S2 Table #45
    Vmax_MCT1_DSI <- fixed(189.82) ; label("MCT1 apical BHB Vmax, distal small intestine (mmol/h)")  # S2 Table #46, estimated
    km_MCT1_DSI <- fixed(10.1) ; label("MCT1 BHB km, distal small intestine (mmol)")  # S2 Table #47, Carpenter 1994
    Vmax_SMCT1_DSI <- fixed(12) ; label("SMCT1 apical BHB Vmax, distal small intestine (mmol/h)")  # S2 Table #48
    km_SMCT1_DSI <- fixed(1.44) ; label("SMCT1 BHB km, distal small intestine (mmol)")  # S2 Table #49, Martin 2006
    sf_bhb_udg_bhb_udg_ent <- fixed(42.01) ; label("BHB active-absorption scaling fraction, upper distal gut (fraction)")  # S2 Table #50, estimated
    k_bhb_udg_bhb_portal <- fixed(2.5) ; label("BHB passive absorption rate constant, upper distal gut (1/h)")  # S2 Table #51
    f_bhb_udg_bhb_portal <- fixed(0.05) ; label("BHB fraction passively absorbed, upper distal gut (fraction)")  # S2 Table #52
    k_bhb_udg_bhb_ldg <- fixed(2.5) ; label("BHB transit rate constant from upper distal gut (1/h)")  # S2 Table #53, Madsen 1991
    f_bhb_udg_bhb_ldg <- fixed(0.45) ; label("BHB fraction transited from upper distal gut (fraction)")  # S2 Table #54
    Vmax_MCT4_DSI <- fixed(860) ; label("MCT4 basolateral BHB Vmax, distal small intestine (mmol/h)")  # S2 Table #55
    km_MCT4_DSI <- fixed(130) ; label("MCT4 BHB km, distal small intestine (mmol)")  # S2 Table #56, Manning Fox 2000

    # --- Lower distal gut (colon): ester (12); BHB (14) active apical uptake
    #     (Jw14), passive absorption (Jb14), transit out to faeces (Jo14);
    #     enterocyte BHB (15) basolateral exit (Jb15, saturable).
    khydrolysis_ester_ldg <- fixed(4.5) ; label("Ester hydrolysis rate constant, colon (1/h)")  # S2 Table #57
    f_hydrolysis_ester_ldg <- fixed(0.75) ; label("Ester fraction hydrolysed, colon (fraction)")  # S2 Table #58
    k_ester_ldg_ester_liver <- fixed(1) ; label("Ester absorption rate constant, colon (1/h)")  # S2 Table #59
    f_ester_ldg_ester_liver <- fixed(0.005) ; label("Ester fraction absorbed, colon (fraction)")  # S2 Table #60
    k_ester_ldg_ester_faeces <- fixed(0.17) ; label("Ester faecal-transit rate constant from colon (1/h)")  # S2 Table #61, Madsen 1991
    f_ester_ldg_ester_faeces <- fixed(0.245) ; label("Ester fraction lost to faeces from colon (fraction)")  # S2 Table #62
    k_bdiol_ldg_bdiol_liver <- fixed(16.89) ; label("Butanediol absorption rate constant, colon (1/h)")  # S2 Table #63, estimated
    f_bdiol_ldg_bdiol_liver <- fixed(0.05) ; label("Butanediol fraction absorbed, colon (fraction)")  # S2 Table #64
    k_bdiol_ldg_bdiol_faeces <- fixed(0.17) ; label("Butanediol faecal-transit rate constant from colon (1/h)")  # S2 Table #65, Madsen 1991
    f_bdiol_ldg_bdiol_faeces <- fixed(0.95) ; label("Butanediol fraction lost to faeces from colon (fraction)")  # S2 Table #66
    Vmax_MCT1_Colon <- fixed(4.16) ; label("MCT1 apical BHB Vmax, colon (mmol/h)")  # S2 Table #67, estimated
    km_MCT1_Colon <- fixed(10.1) ; label("MCT1 BHB km, colon (mmol)")  # S2 Table #68, Carpenter 1994
    Vmax_SMCT1_Colon <- fixed(2.8) ; label("SMCT1 apical BHB Vmax, colon (mmol/h)")  # S2 Table #69
    km_SMCT1_Colon <- fixed(1.44) ; label("SMCT1 BHB km, colon (mmol)")  # S2 Table #70, Martin 2006
    f_bhb_ldg_bhb_ldg_ent <- fixed(0.75) ; label("BHB fraction actively (apical) absorbed, colon (fraction)")  # S2 Table #71
    k_bhb_ldg_bhb_portal <- fixed(1) ; label("BHB passive absorption rate constant, colon (1/h)")  # S2 Table #72
    f_bhb_ldg_bhb_portal <- fixed(0.005) ; label("BHB fraction passively absorbed, colon (fraction)")  # S2 Table #73
    k_bhb_ldg_bhb_faeces <- fixed(0.17) ; label("BHB faecal-transit rate constant from colon (1/h)")  # S2 Table #74, Madsen 1991
    f_bhb_ldg_bhb_faeces <- fixed(0.245) ; label("BHB fraction lost to faeces from colon (fraction)")  # S2 Table #75
    Vmax_MCT4_Colon <- fixed(350) ; label("MCT4 basolateral BHB Vmax, colon (mmol/h)")  # S2 Table #76
    km_MCT4_Colon <- fixed(130) ; label("MCT4 BHB km, colon (mmol)")  # S2 Table #77, Manning Fox 2000

    # --- Portal vein -> liver BHB (Jb16, saturable MCT1).
    Vmax_MCT1_Liver <- fixed(999.7) ; label("MCT1 BHB Vmax, liver (mmol/h)")  # S2 Table #89, estimated
    km_MCT1_Liver <- fixed(10.1) ; label("MCT1 BHB km, liver (mmol)")  # S2 Table #90, Carpenter 1994

    # --- Liver: ester (17) hydrolysis (Jr17)/efflux to blood (Jb17);
    #     butanediol (18) efflux (Jb18)/hydrolysis to BHB (Jr18); BHB (19)
    #     efflux (Jb19, competitive)/interconversion to AcAc (Jr19).
    khydrolysis_ester_liver <- fixed(49.99) ; label("Ester hydrolysis rate constant, liver (1/h)")  # S2 Table #78, estimated
    f_hydrolysis_ester_liver <- fixed(0.7) ; label("Ester fraction hydrolysed, liver (fraction)")  # S2 Table #79
    k_ester_liver_ester_blood <- fixed(10) ; label("Ester efflux rate constant, liver to blood (1/h)")  # S2 Table #80
    f_ester_liver_ester_blood <- fixed(0.3) ; label("Ester fraction effluxed to blood, liver (fraction)")  # S2 Table #81
    k_bdiol_liver_bdiol_blood <- fixed(10) ; label("Butanediol efflux rate constant, liver to blood (1/h)")  # S2 Table #82
    f_bdiol_liver_bdiol_blood <- fixed(0.3) ; label("Butanediol fraction effluxed to blood, liver (fraction)")  # S2 Table #83
    k_bdiol_liver_bhb_liver <- fixed(6.5) ; label("Butanediol-to-BHB hydrolysis rate constant, liver (1/h)")  # S2 Table #84
    f_bdiol_liver_bhb_liver <- fixed(0.7) ; label("Butanediol fraction hydrolysed to BHB, liver (fraction)")  # S2 Table #85
    f_bhb_liver_bhb_blood <- fixed(0.23) ; label("Liver BHB fraction effluxed to blood (via MCT1) (fraction)")  # S2 Table #86, estimated
    k_bhb_liver_acac_liver <- fixed(2.5) ; label("Liver BHB-to-AcAc interconversion rate constant (1/h)")  # S2 Table #87
    f_bhb_liver_acac_liver <- fixed(0.15) ; label("Liver BHB fraction interconverted to AcAc (fraction)")  # S2 Table #88
    k_acac_liver_bhb_liver <- fixed(0.97) ; label("Liver AcAc-to-BHB reconversion rate constant (1/h)")  # S2 Table #91, estimated
    f_acac_liver_bhb_liver <- fixed(0.7) ; label("Liver AcAc fraction reconverted to BHB (fraction)")  # S2 Table #92
    k_acac_liver_acetone_liver <- fixed(3.5) ; label("Liver AcAc-to-acetone decarboxylation rate constant (1/h)")  # S2 Table #93
    f_acac_liver_acetone_liver <- fixed(0.05) ; label("Liver AcAc fraction decarboxylated to acetone (fraction)")  # S2 Table #94
    f_acac_liver_acac_blood <- fixed(0.25) ; label("Liver AcAc fraction effluxed to blood (via MCT1) (fraction)")  # S2 Table #95
    Vmax_MCT1_Liver_AcAc <- fixed(105) ; label("MCT1 AcAc Vmax, liver (mmol/h)")  # S2 Table #96, Meredith 2008
    km_MCT1_Liver_AcAc <- fixed(5.5) ; label("MCT1 AcAc km, liver (mmol)")  # S2 Table #97, Carpenter 1994
    Imax_1 <- fixed(0.45) ; label("Max suppression of endogenous ketogenesis by blood ketones (unitless)")  # S2 Table #98
    IC50_1 <- fixed(4.5) ; label("Blood ketone (BHB+AcAc) amount for half-max feedback (mmol)")  # S2 Table #99
    k_acetone_liver_acetone_blood <- fixed(3.5) ; label("Acetone efflux rate constant, liver to blood (1/h)")  # S2 Table #100

    # --- Systemic circulation: ester (22), butanediol (23), BHB (24, OBSERVED
    #     as blood concentration), AcAc (25), acetone (26); tissue exchange is
    #     competitive MCT1/MCT2 for BHB/AcAc.
    khydrolysis_ester_blood <- fixed(4.5) ; label("Ester-to-butanediol/BHB hydrolysis rate constant, blood (1/h)")  # S2 Table #101
    f_ester_blood_ester_tissue <- fixed(0.5) ; label("Blood ester fraction distributed to tissues (fraction)")  # S2 Table #102
    k_ester_blood_ester_tissue <- fixed(44.46) ; label("Ester distribution rate constant, blood to tissues (1/h)")  # S2 Table #103, estimated
    f_ester_blood_ester_liver <- fixed(0.05) ; label("Blood ester fraction distributed to liver (fraction)")  # S2 Table #104
    k_ester_blood_ester_liver <- fixed(1.07) ; label("Ester distribution rate constant, blood to liver (1/h)")  # S2 Table #105, estimated
    f_hydrolysis_ester_blood <- fixed(0.45) ; label("Blood ester fraction hydrolysed (fraction)")  # S2 Table #106
    k_bdiol_blood_bdiol_tissue <- fixed(49.96) ; label("Butanediol distribution rate constant, blood to tissues (1/h)")  # S2 Table #107, estimated
    f_bdiol_blood_bdiol_tissue <- fixed(0.3) ; label("Blood butanediol fraction distributed to tissues (fraction)")  # S2 Table #108
    k_bdiol_blood_bdiol_liver <- fixed(48.94) ; label("Butanediol distribution rate constant, blood to liver (1/h)")  # S2 Table #109, estimated
    f_bdiol_blood_bdiol_liver <- fixed(0.05) ; label("Blood butanediol fraction distributed to liver (fraction)")  # S2 Table #110
    k_bdiol_blood_bhb_blood <- fixed(6.5) ; label("Butanediol-to-BHB hydrolysis rate constant, blood (1/h)")  # S2 Table #111
    f_bdiol_blood_bhb_blood <- fixed(0.65) ; label("Blood butanediol fraction hydrolysed to BHB (fraction)")  # S2 Table #112
    f_bhb_blood_bhb_tissue <- fixed(0.415) ; label("Blood BHB fraction distributed to tissues (via MCT1/MCT2) (fraction)")  # S2 Table #113, estimated
    f_bhb_blood_bhb_liver <- fixed(0.32) ; label("Blood BHB fraction distributed to liver (via MCT1) (fraction)")  # S2 Table #114
    Vmax_MCT1_OT <- fixed(703.26) ; label("MCT1 BHB Vmax, other tissues (mmol/h)")  # S2 Table #115, estimated
    km_MCT1_OT <- fixed(10.1) ; label("MCT1 BHB km, other tissues (mmol)")  # S2 Table #116, Carpenter 1994
    Vmax_MCT2_OT <- fixed(12.2) ; label("MCT2 BHB Vmax, other tissues (mmol/h)")  # S2 Table #117, Meredith 2008
    km_MCT2_OT <- fixed(1.2) ; label("MCT2 BHB km, other tissues (mmol)")  # S2 Table #118, Broer 1999
    sf_acac_blood_acac_tissue <- fixed(49.73) ; label("Blood AcAc distribution scaling fraction to tissues (fraction)")  # S2 Table #119, estimated
    f_acac_blood_acac_liver <- fixed(0.05) ; label("Blood AcAc fraction distributed to liver (via MCT1) (fraction)")  # S2 Table #120
    k_acac_blood_acetone_blood <- fixed(4.5) ; label("Blood AcAc-to-acetone decarboxylation rate constant (1/h)")  # S2 Table #121
    f_acac_blood_acetone_blood <- fixed(0.3) ; label("Blood AcAc fraction decarboxylated to acetone (fraction)")  # S2 Table #122
    Vmax_MCT1_OT_AcAc <- fixed(165) ; label("MCT1 AcAc Vmax, other tissues (mmol/h)")  # S2 Table #123, Meredith 2008
    km_MCT1_OT_AcAc <- fixed(5.5) ; label("MCT1 AcAc km, other tissues (mmol)")  # S2 Table #124, Carpenter 1994
    Vmax_MCT2_OT_AcAc <- fixed(8.5) ; label("MCT2 AcAc Vmax, other tissues (mmol/h)")  # S2 Table #125, Meredith 2008
    km_MCT2_OT_AcAc <- fixed(0.8) ; label("MCT2 AcAc km, other tissues (mmol)")  # S2 Table #126, Broer 1999
    k_acetone_blood_acetone_tissue <- fixed(4.5) ; label("Acetone distribution rate constant, blood to tissues/lungs (1/h)")  # S2 Table #127
    f_acetone_blood_acetone_tissue <- fixed(0.8) ; label("Blood acetone fraction distributed to tissues/lungs (fraction)")  # S2 Table #128
    k_acetone_blood_acetone_liver <- fixed(3.5) ; label("Acetone distribution rate constant, blood to liver (1/h)")  # S2 Table #129
    f_acetone_blood_acetone_liver <- fixed(0.2) ; label("Blood acetone fraction distributed to liver (fraction)")  # S2 Table #130

    # --- Other tissues: ester (27)/butanediol (28) efflux and renal
    #     excretion; BHB (29) metabolism/efflux (Jb29, competitive)/renal
    #     excretion; AcAc (30) reconversion/Krebs use/efflux/excretion;
    #     acetone (31) efflux to blood/expulsion in breath.
    k_ester_tissue_ester_blood <- fixed(3.5) ; label("Ester efflux rate constant, tissues to blood (1/h)")  # S2 Table #131
    f_ester_tissue_ester_blood <- fixed(0.005) ; label("Tissue ester fraction effluxed to blood (fraction)")  # S2 Table #132
    k_ester_tissue_ester_urine <- fixed(2.75) ; label("Ester renal excretion rate constant, tissues (1/h)")  # S2 Table #133
    f_ester_tissue_ester_urine <- fixed(0.995) ; label("Tissue ester fraction renally excreted (fraction)")  # S2 Table #134
    k_bdiol_tissue_bdiol_blood <- fixed(2.5) ; label("Butanediol efflux rate constant, tissues to blood (1/h)")  # S2 Table #135
    f_bdiol_tissue_bdiol_blood <- fixed(0.005) ; label("Tissue butanediol fraction effluxed to blood (fraction)")  # S2 Table #136
    k_bdiol_tissue_bdiol_urine <- fixed(3.75) ; label("Butanediol renal excretion rate constant, tissues (1/h)")  # S2 Table #137
    f_bdiol_tissue_bdiol_urine <- fixed(0.995) ; label("Tissue butanediol fraction renally excreted (fraction)")  # S2 Table #138
    k_bhb_tissue_acac_tissue <- fixed(4.5) ; label("Tissue BHB-to-AcAc metabolism rate constant (1/h)")  # S2 Table #139, Robinson 1980
    f_bhb_tissue_acac_tissue <- fixed(0.6) ; label("Tissue BHB fraction converted to AcAc (energy) (fraction)")  # S2 Table #140
    f_bhb_tissue_bhb_blood <- fixed(0.00102) ; label("Tissue BHB fraction effluxed to blood (via MCT1/MCT2) (fraction)")  # S2 Table #141, estimated
    k_bhb_tissue_bhb_urine <- fixed(3.75) ; label("BHB renal excretion rate constant, tissues (1/h)")  # S2 Table #142
    f_bhb_tissue_bhb_urine <- fixed(0.2) ; label("Tissue BHB fraction renally excreted (fraction)")  # S2 Table #143
    k_acac_tissue_bhb_tissue <- fixed(4.5) ; label("Tissue AcAc-to-BHB reconversion rate constant (1/h)")  # S2 Table #144, Robinson 1980
    f_acac_tissue_bhb_tissue <- fixed(0.05) ; label("Tissue AcAc fraction reconverted to BHB (fraction)")  # S2 Table #145
    kutilization_acac_tissue <- fixed(4.5) ; label("Tissue AcAc utilisation (Krebs) rate constant (1/h)")  # S2 Table #146
    f_utilization_acac_tissue <- fixed(0.5) ; label("Tissue AcAc fraction used as energy (Krebs) (fraction)")  # S2 Table #147
    sf_acac_tissue_acac_blood <- fixed(22.41) ; label("Tissue AcAc efflux scaling fraction to blood (fraction)")  # S2 Table #148, estimated
    k_acac_tissue_acac_urine <- fixed(3.75) ; label("AcAc renal excretion rate constant, tissues (1/h)")  # S2 Table #149
    f_acac_tissue_acac_urine <- fixed(0.35) ; label("Tissue AcAc fraction renally excreted (fraction)")  # S2 Table #150
    k_acetone_tissue_acetone_blood <- fixed(2.5) ; label("Acetone efflux rate constant, tissues to blood (1/h)")  # S2 Table #151
    f_acetone_tissue_acetone_blood <- fixed(0.05) ; label("Tissue acetone fraction effluxed to blood (fraction)")  # S2 Table #152
    k_acetone_tissue_acetone_breath <- fixed(4.5) ; label("Acetone expulsion rate constant from lungs (1/h)")  # S2 Table #153
    f_acetone_tissue_acetone_breath <- fixed(0.95) ; label("Tissue acetone fraction expelled in breath (fraction)")  # S2 Table #154

    # --- Endogenous feedback pool 'Other' (state 37, glucose/insulin) and the
    #     glucose-arm feedback. Steady state = RateinG/koutG = 26.25 mmol.
    RateinG <- fixed(82.95) ; label("Zero-order production of the 'Other' (glucose) pool (mmol/h)")  # S2 Table #170, Aronoff 2004
    koutG <- fixed(3.16) ; label("First-order elimination of the 'Other' (glucose) pool (1/h)")  # S2 Table #171
    Imax_2 <- fixed(0.35) ; label("Max suppression of endogenous ketogenesis by the 'Other' pool (unitless)")  # S2 Table #172
    IC50_2 <- fixed(22.5) ; label("'Other' pool amount for half-max feedback (mmol)")  # S2 Table #173

    # --- Endogenous AcAc production baseline and the observation volume.
    Rate_in <- fixed(14) ; label("Baseline endogenous AcAc production rate (mmol/h)")  # S1 Methods ODE: Rate_in = 14 (constant, not in S2 Table)
    lvc <- fixed(log(5.2)) ; label("Blood volume for the BHB observation (L)")  # S2 Table #162 (V24), Davies 1993; only the blood volume enters the single observed output
  })

  model({
    # ===================================================================
    # Carrier-mediated (saturable) transport fluxes. The single-substrate
    # form (S1 Methods Eq 2) is Vmax/(km + A); the competitive form (Eq 3)
    # is Vmax*(1/km) / (1 + A_self/km_self + A_comp/km_comp). Each is a
    # per-amount RATE (1/h) multiplied by the state amount in the balance
    # equations below. Apical uptake sums the MCT1 and SMCT1 carriers.
    # ===================================================================
    Jw6a <- Vmax_MCT1_PSI / (km_MCT1_PSI + bhb_lpg) + Vmax_SMCT1_PSI / (km_SMCT1_PSI + bhb_lpg)
    Jb7 <- Vmax_MCT4_PSI / (km_MCT4_PSI + bhb_lpg_ent)
    Jw10a <- Vmax_MCT1_DSI / (km_MCT1_DSI + bhb_udg) + Vmax_SMCT1_DSI / (km_SMCT1_DSI + bhb_udg)
    Jb11 <- Vmax_MCT4_DSI / (km_MCT4_DSI + bhb_udg_ent)
    Jw14 <- Vmax_MCT1_Colon / (km_MCT1_Colon + bhb_ldg) + Vmax_SMCT1_Colon / (km_SMCT1_Colon + bhb_ldg)
    Jb15 <- Vmax_MCT4_Colon / (km_MCT4_Colon + bhb_ldg_ent)

    # Portal -> liver BHB (single substrate).
    Jb16 <- Vmax_MCT1_Liver / (km_MCT1_Liver + bhb_portal)

    # Liver BHB and AcAc compete for MCT1 (efflux to blood and uptake from
    # blood use the same carrier with the relevant pool in the numerator).
    Jb19 <- Vmax_MCT1_Liver * (1 / km_MCT1_Liver) /
      (1 + bhb_liver / km_MCT1_Liver + acac_liver / km_MCT1_Liver_AcAc)
    Jb20 <- Vmax_MCT1_Liver_AcAc * (1 / km_MCT1_Liver_AcAc) /
      (1 + bhb_liver / km_MCT1_Liver + acac_liver / km_MCT1_Liver_AcAc)
    Jb24b <- Vmax_MCT1_Liver * (1 / km_MCT1_Liver) /
      (1 + bhb_blood / km_MCT1_Liver + acac_blood / km_MCT1_Liver_AcAc)
    Jb25b <- Vmax_MCT1_Liver_AcAc * (1 / km_MCT1_Liver_AcAc) /
      (1 + bhb_blood / km_MCT1_Liver + acac_blood / km_MCT1_Liver_AcAc)

    # Blood <-> tissue BHB and AcAc via MCT1 + MCT2, competitive within each
    # carrier. Blood->tissue uses blood amounts in the denominator;
    # tissue->blood uses tissue amounts.
    Jb24a <- Vmax_MCT1_OT * (1 / km_MCT1_OT) /
      (1 + bhb_blood / km_MCT1_OT + acac_blood / km_MCT1_OT_AcAc) +
      Vmax_MCT2_OT * (1 / km_MCT2_OT) /
        (1 + bhb_blood / km_MCT2_OT + acac_blood / km_MCT2_OT_AcAc)
    Jb25a <- Vmax_MCT1_OT_AcAc * (1 / km_MCT1_OT_AcAc) /
      (1 + bhb_blood / km_MCT1_OT + acac_blood / km_MCT1_OT_AcAc) +
      Vmax_MCT2_OT_AcAc * (1 / km_MCT2_OT_AcAc) /
        (1 + bhb_blood / km_MCT2_OT + acac_blood / km_MCT2_OT_AcAc)
    Jb29 <- Vmax_MCT1_OT * (1 / km_MCT1_OT) /
      (1 + bhb_tissue / km_MCT1_OT + acac_tissue / km_MCT1_OT_AcAc) +
      Vmax_MCT2_OT * (1 / km_MCT2_OT) /
        (1 + bhb_tissue / km_MCT2_OT + acac_tissue / km_MCT2_OT_AcAc)
    Jb30 <- Vmax_MCT1_OT_AcAc * (1 / km_MCT1_OT_AcAc) /
      (1 + bhb_tissue / km_MCT1_OT + acac_tissue / km_MCT1_OT_AcAc) +
      Vmax_MCT2_OT_AcAc * (1 / km_MCT2_OT_AcAc) /
        (1 + bhb_tissue / km_MCT2_OT + acac_tissue / km_MCT2_OT_AcAc)

    # Saturable dual negative feedback on endogenous ketogenesis (S1 Methods):
    # circulating ketones (blood BHB + AcAc) and the 'Other' pool each
    # suppress production. Jp20 is the AcAc production flux into the liver.
    Feffect <- 1 - (Imax_1 * (bhb_blood + acac_blood) / (IC50_1 + (bhb_blood + acac_blood)) +
      Imax_2 * other_blood / (IC50_2 + other_blood))
    Jp20 <- Rate_in * Feffect

    # ===================================================================
    # Balance equations (S1 Methods). Ester hydrolysis feeds both butanediol
    # and BHB with the same flux. 'ent' states are the enterocyte BHB pools
    # that carry active apical uptake to the portal vein via basolateral MCT4.
    # ===================================================================
    d/dt(ester_upg) <- -ester_upg * (f_hydrolysis_ester_upg * khydrolysis_ester_upg + f_ester_upg_ester_liver * k_ester_upg_ester_liver + f_ester_upg_ester_lpg * k_ester_upg_ester_lpg)
    d/dt(bdiol_upg) <- ester_upg * f_hydrolysis_ester_upg * khydrolysis_ester_upg - bdiol_upg * (f_bdiol_upg_bdiol_liver * k_bdiol_upg_bdiol_liver + f_bdiol_upg_bdiol_lpg * k_bdiol_upg_bdiol_lpg)
    d/dt(bhb_upg) <- ester_upg * f_hydrolysis_ester_upg * khydrolysis_ester_upg - bhb_upg * (f_bhb_upg_bhb_portal * k_bhb_upg_bhb_portal + f_bhb_upg_bhb_lpg * k_bhb_upg_bhb_lpg)

    d/dt(ester_lpg) <- ester_upg * f_ester_upg_ester_lpg * k_ester_upg_ester_lpg - ester_lpg * (f_hydrolysis_ester_lpg * khydrolysis_ester_lpg + f_ester_lpg_ester_liver * k_ester_lpg_ester_liver + f_ester_lpg_ester_udg * k_ester_lpg_ester_udg)
    d/dt(bdiol_lpg) <- bdiol_upg * f_bdiol_upg_bdiol_lpg * k_bdiol_upg_bdiol_lpg + ester_lpg * f_hydrolysis_ester_lpg * khydrolysis_ester_lpg - bdiol_lpg * (f_bdiol_lpg_bdiol_liver * k_bdiol_lpg_bdiol_liver + f_bdiol_lpg_bdiol_udg * k_bdiol_lpg_bdiol_udg)
    d/dt(bhb_lpg) <- bhb_upg * f_bhb_upg_bhb_lpg * k_bhb_upg_bhb_lpg + ester_lpg * f_hydrolysis_ester_lpg * khydrolysis_ester_lpg - bhb_lpg * (f_bhb_lpg_bhb_lpg_ent * Jw6a + f_bhb_lpg_bhb_portal * k_bhb_lpg_bhb_portal + f_bhb_lpg_bhb_udg * k_bhb_lpg_bhb_udg)
    d/dt(bhb_lpg_ent) <- bhb_lpg * f_bhb_lpg_bhb_lpg_ent * Jw6a - bhb_lpg_ent * Jb7

    d/dt(ester_udg) <- ester_lpg * f_ester_lpg_ester_udg * k_ester_lpg_ester_udg - ester_udg * (f_hydrolysis_ester_udg * khydrolysis_ester_udg + f_ester_udg_ester_liver * k_ester_udg_ester_liver + f_ester_udg_ester_ldg * k_ester_udg_ester_ldg)
    d/dt(bdiol_udg) <- bdiol_lpg * f_bdiol_lpg_bdiol_udg * k_bdiol_lpg_bdiol_udg + ester_udg * f_hydrolysis_ester_udg * khydrolysis_ester_udg - bdiol_udg * (f_bdiol_udg_bdiol_liver * k_bdiol_udg_bdiol_liver + f_bdiol_udg_bdiol_ldg * k_bdiol_udg_bdiol_ldg)
    d/dt(bhb_udg) <- bhb_lpg * f_bhb_lpg_bhb_udg * k_bhb_lpg_bhb_udg + ester_udg * f_hydrolysis_ester_udg * khydrolysis_ester_udg - bhb_udg * (sf_bhb_udg_bhb_udg_ent * Jw10a + f_bhb_udg_bhb_portal * k_bhb_udg_bhb_portal + f_bhb_udg_bhb_ldg * k_bhb_udg_bhb_ldg)
    d/dt(bhb_udg_ent) <- bhb_udg * sf_bhb_udg_bhb_udg_ent * Jw10a - bhb_udg_ent * Jb11

    d/dt(ester_ldg) <- ester_udg * f_ester_udg_ester_ldg * k_ester_udg_ester_ldg - ester_ldg * (f_hydrolysis_ester_ldg * khydrolysis_ester_ldg + f_ester_ldg_ester_liver * k_ester_ldg_ester_liver + f_ester_ldg_ester_faeces * k_ester_ldg_ester_faeces)
    d/dt(bdiol_ldg) <- bdiol_udg * f_bdiol_udg_bdiol_ldg * k_bdiol_udg_bdiol_ldg + ester_ldg * f_hydrolysis_ester_ldg * khydrolysis_ester_ldg - bdiol_ldg * (f_bdiol_ldg_bdiol_liver * k_bdiol_ldg_bdiol_liver + f_bdiol_ldg_bdiol_faeces * k_bdiol_ldg_bdiol_faeces)
    d/dt(bhb_ldg) <- bhb_udg * f_bhb_udg_bhb_ldg * k_bhb_udg_bhb_ldg + ester_ldg * f_hydrolysis_ester_ldg * khydrolysis_ester_ldg - bhb_ldg * (f_bhb_ldg_bhb_ldg_ent * Jw14 + f_bhb_ldg_bhb_portal * k_bhb_ldg_bhb_portal + f_bhb_ldg_bhb_faeces * k_bhb_ldg_bhb_faeces)
    d/dt(bhb_ldg_ent) <- bhb_ldg * f_bhb_ldg_bhb_ldg_ent * Jw14 - bhb_ldg_ent * Jb15

    d/dt(bhb_portal) <- bhb_upg * f_bhb_upg_bhb_portal * k_bhb_upg_bhb_portal + bhb_lpg * f_bhb_lpg_bhb_portal * k_bhb_lpg_bhb_portal + bhb_lpg_ent * Jb7 +
      bhb_udg * f_bhb_udg_bhb_portal * k_bhb_udg_bhb_portal + bhb_udg_ent * Jb11 + bhb_ldg * f_bhb_ldg_bhb_portal * k_bhb_ldg_bhb_portal + bhb_ldg_ent * Jb15 -
      bhb_portal * Jb16

    d/dt(ester_liver) <- ester_upg * f_ester_upg_ester_liver * k_ester_upg_ester_liver + ester_lpg * f_ester_lpg_ester_liver * k_ester_lpg_ester_liver + ester_udg * f_ester_udg_ester_liver * k_ester_udg_ester_liver +
      ester_ldg * f_ester_ldg_ester_liver * k_ester_ldg_ester_liver - ester_liver * (f_hydrolysis_ester_liver * khydrolysis_ester_liver + f_ester_liver_ester_blood * k_ester_liver_ester_blood) + ester_blood * f_ester_blood_ester_liver * k_ester_blood_ester_liver
    d/dt(bdiol_liver) <- bdiol_upg * f_bdiol_upg_bdiol_liver * k_bdiol_upg_bdiol_liver + bdiol_lpg * f_bdiol_lpg_bdiol_liver * k_bdiol_lpg_bdiol_liver + bdiol_udg * f_bdiol_udg_bdiol_liver * k_bdiol_udg_bdiol_liver +
      bdiol_ldg * f_bdiol_ldg_bdiol_liver * k_bdiol_ldg_bdiol_liver + ester_liver * f_hydrolysis_ester_liver * khydrolysis_ester_liver - bdiol_liver * (f_bdiol_liver_bdiol_blood * k_bdiol_liver_bdiol_blood + f_bdiol_liver_bhb_liver * k_bdiol_liver_bhb_liver) +
      bdiol_blood * f_bdiol_blood_bdiol_liver * k_bdiol_blood_bdiol_liver
    d/dt(bhb_liver) <- bhb_portal * Jb16 + ester_liver * f_hydrolysis_ester_liver * khydrolysis_ester_liver + bdiol_liver * f_bdiol_liver_bhb_liver * k_bdiol_liver_bhb_liver -
      bhb_liver * (f_bhb_liver_bhb_blood * Jb19 + f_bhb_liver_acac_liver * k_bhb_liver_acac_liver) + acac_liver * f_acac_liver_bhb_liver * k_acac_liver_bhb_liver + bhb_blood * f_bhb_blood_bhb_liver * Jb24b
    d/dt(acac_liver) <- bhb_liver * f_bhb_liver_acac_liver * k_bhb_liver_acac_liver + Jp20 -
      acac_liver * (f_acac_liver_bhb_liver * k_acac_liver_bhb_liver + f_acac_liver_acetone_liver * k_acac_liver_acetone_liver + f_acac_liver_acac_blood * Jb20) + acac_blood * f_acac_blood_acac_liver * Jb25b
    d/dt(acetone_liver) <- acac_liver * f_acac_liver_acetone_liver * k_acac_liver_acetone_liver - acetone_liver * k_acetone_liver_acetone_blood + acetone_blood * f_acetone_blood_acetone_liver * k_acetone_blood_acetone_liver

    d/dt(ester_blood) <- ester_liver * f_ester_liver_ester_blood * k_ester_liver_ester_blood -
      ester_blood * (f_ester_blood_ester_tissue * k_ester_blood_ester_tissue + f_ester_blood_ester_liver * k_ester_blood_ester_liver + f_hydrolysis_ester_blood * khydrolysis_ester_blood) + ester_tissue * f_ester_tissue_ester_blood * k_ester_tissue_ester_blood
    d/dt(bdiol_blood) <- bdiol_liver * f_bdiol_liver_bdiol_blood * k_bdiol_liver_bdiol_blood + ester_blood * f_hydrolysis_ester_blood * khydrolysis_ester_blood -
      bdiol_blood * (f_bdiol_blood_bdiol_tissue * k_bdiol_blood_bdiol_tissue + f_bdiol_blood_bdiol_liver * k_bdiol_blood_bdiol_liver + f_bdiol_blood_bhb_blood * k_bdiol_blood_bhb_blood) + bdiol_tissue * f_bdiol_tissue_bdiol_blood * k_bdiol_tissue_bdiol_blood
    d/dt(bhb_blood) <- bhb_liver * f_bhb_liver_bhb_blood * Jb19 + ester_blood * f_hydrolysis_ester_blood * khydrolysis_ester_blood + bdiol_blood * f_bdiol_blood_bhb_blood * k_bdiol_blood_bhb_blood -
      bhb_blood * (f_bhb_blood_bhb_tissue * Jb24a + f_bhb_blood_bhb_liver * Jb24b) + bhb_tissue * f_bhb_tissue_bhb_blood * Jb29
    d/dt(acac_blood) <- acac_liver * f_acac_liver_acac_blood * Jb20 -
      acac_blood * (sf_acac_blood_acac_tissue * Jb25a + f_acac_blood_acac_liver * Jb25b + f_acac_blood_acetone_blood * k_acac_blood_acetone_blood) + acac_tissue * sf_acac_tissue_acac_blood * Jb30
    d/dt(acetone_blood) <- acetone_liver * k_acetone_liver_acetone_blood + acac_blood * f_acac_blood_acetone_blood * k_acac_blood_acetone_blood -
      acetone_blood * (f_acetone_blood_acetone_tissue * k_acetone_blood_acetone_tissue + f_acetone_blood_acetone_liver * k_acetone_blood_acetone_liver) + acetone_tissue * f_acetone_tissue_acetone_blood * k_acetone_tissue_acetone_blood

    d/dt(ester_tissue) <- ester_blood * f_ester_blood_ester_tissue * k_ester_blood_ester_tissue - ester_tissue * (f_ester_tissue_ester_blood * k_ester_tissue_ester_blood + f_ester_tissue_ester_urine * k_ester_tissue_ester_urine)
    d/dt(bdiol_tissue) <- bdiol_blood * f_bdiol_blood_bdiol_tissue * k_bdiol_blood_bdiol_tissue - bdiol_tissue * (f_bdiol_tissue_bdiol_blood * k_bdiol_tissue_bdiol_blood + f_bdiol_tissue_bdiol_urine * k_bdiol_tissue_bdiol_urine)
    d/dt(bhb_tissue) <- bhb_blood * f_bhb_blood_bhb_tissue * Jb24a -
      bhb_tissue * (f_bhb_tissue_acac_tissue * k_bhb_tissue_acac_tissue + f_bhb_tissue_bhb_blood * Jb29 + f_bhb_tissue_bhb_urine * k_bhb_tissue_bhb_urine) + acac_tissue * f_acac_tissue_bhb_tissue * k_acac_tissue_bhb_tissue
    d/dt(acac_tissue) <- acac_blood * sf_acac_blood_acac_tissue * Jb25a + bhb_tissue * f_bhb_tissue_acac_tissue * k_bhb_tissue_acac_tissue -
      acac_tissue * (f_acac_tissue_bhb_tissue * k_acac_tissue_bhb_tissue + f_utilization_acac_tissue * kutilization_acac_tissue + sf_acac_tissue_acac_blood * Jb30 + f_acac_tissue_acac_urine * k_acac_tissue_acac_urine)
    d/dt(acetone_tissue) <- acetone_blood * f_acetone_blood_acetone_tissue * k_acetone_blood_acetone_tissue - acetone_tissue * (f_acetone_tissue_acetone_blood * k_acetone_tissue_acetone_blood + f_acetone_tissue_acetone_breath * k_acetone_tissue_acetone_breath)

    d/dt(ester_urine) <- ester_tissue * f_ester_tissue_ester_urine * k_ester_tissue_ester_urine
    d/dt(bdiol_urine) <- bdiol_tissue * f_bdiol_tissue_bdiol_urine * k_bdiol_tissue_bdiol_urine
    d/dt(bhb_urine) <- bhb_tissue * f_bhb_tissue_bhb_urine * k_bhb_tissue_bhb_urine
    d/dt(acac_urine) <- acac_tissue * f_acac_tissue_acac_urine * k_acac_tissue_acac_urine
    d/dt(acetone_breath) <- acetone_tissue * f_acetone_tissue_acetone_breath * k_acetone_tissue_acetone_breath

    d/dt(other_blood) <- RateinG - koutG * other_blood

    d/dt(ester_faeces) <- ester_ldg * f_ester_ldg_ester_faeces * k_ester_ldg_ester_faeces
    d/dt(bdiol_faeces) <- bdiol_ldg * f_bdiol_ldg_bdiol_faeces * k_bdiol_ldg_bdiol_faeces
    d/dt(bhb_faeces) <- bhb_ldg * f_bhb_ldg_bhb_faeces * k_bhb_ldg_bhb_faeces

    # ===================================================================
    # Initial amounts (S1 Table). States not listed start at 0 (rxode2
    # default); the ester dose enters ester_upg as a bolus. The non-zero
    # ketone/glucose baselines were imputed by the authors to give baseline
    # blood BHB and AcAc near 0.1 mmol/L (Davies 2003); the 'Other' pool
    # starts at its steady state (RateinG/koutG = 26.25).
    # ===================================================================
    bhb_liver(0) <- 1.018
    acac_liver(0) <- 3.395
    acetone_liver(0) <- 0.261
    bhb_blood(0) <- 0.723
    acac_blood(0) <- 0.742
    acetone_blood(0) <- 0.456
    bhb_tissue(0) <- 1.832
    acac_tissue(0) <- 3.376
    acetone_tissue(0) <- 0.374
    other_blood(0) <- 26.25

    # Observed output: blood BHB concentration (mmol/L). The systems model is
    # in amounts; only the blood volume is needed to convert the observed
    # blood BHB amount to the measured concentration.
    vc <- exp(lvc)
    Cc <- bhb_blood / vc
  })
}
