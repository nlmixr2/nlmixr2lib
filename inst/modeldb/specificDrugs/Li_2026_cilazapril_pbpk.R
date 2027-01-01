Li_2026_cilazapril_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, perfusion-rate-limited; custom Phoenix NLME",
    "implementation). Joint cilazapril + cilazaprilat",
    "disposition. Cilazapril is an inactive ester",
    "prodrug hydrolysed in the liver by carboxylesterase 1 (CES1) to the",
    "pharmacologically active ACE inhibitor cilazaprilat, which is eliminated renally. Two parallel",
    "13-tissue whole-body circuits (prodrug and metabolite) are coupled at",
    "the hepatic compartment where CES1 bioactivation occurs. Each circuit",
    "carries arterial and venous blood, lung, heart, brain, muscle, adipose,",
    "skin, spleen, kidney, liver, a rest-of-body lump and a segmented gut",
    "(stomach, duodenum, jejunum, ileum, cecum, colon, each a lumen and a",
    "perfused wall; absorption only in duodenum/jejunum/ileum). Age effects",
    "enter through the paper's closed-form relationships: albumin ontogeny on",
    "the unbound fraction (Eq 4/5/10), hepatic CES1 ontogeny times the liver",
    "weight ratio on CLint,h (Eq 6/7) and glomerular filtration on renal",
    "clearance (Eq 8/9/11); the non-eliminating system volumes and blood",
    "flows are scaled allometrically with body weight from the 70.1 kg adult",
    "reference (see the vignette's Assumptions and deviations). Monte-Carlo",
    "population variability is a 20% CV on Peff, fub, CLint,CES1 and CLint,r",
    "(Section 2.2), encoded as fixed-omega random effects, not fitted BSV.",
    "Cilazapril Peff was fitted to adult PK (Table 2); the paper validated",
    "it in adult and geriatric cohorts only (a proof-of-concept extension,",
    "no pediatric data), so the pediatric age-scaling is carried structurally",
    "but was not clinically confirmed for this drug."
  )
  reference <- paste(
    "Li C, Zhou Y, Wen J, Zhang Y, Yang L, Liang Y, Zhang Y, Jiao Z (2026).",
    "PBPK Modeling of CES1-Activated Prodrugs Across Different Age Groups:",
    "Simultaneous Prodrug-Metabolite Prediction for Oseltamivir, Enalapril,",
    "and Cilazapril. Pharmaceutics 18(10):1211.",
    "doi:10.3390/pharmaceutics18101211.",
    "ODE system from Supplementary Information Eq S1-S14; adult physiology",
    "from Table 1; drug-specific parameters from Table 2; age-scaling from",
    "Eq 2-11 and Tables S1-S5; validation figures Figure 2H-K and 5F.",
    sep = " "
  )
  vignette <- "Li_2026_CES1_prodrugs_age"
  paper_specific_parameters <- c("lfu_plasma_met", "lfu_plasma_pro")
  units <- list(time = "min", dosing = "mg", concentration = "ug/mL")
  dosing <- "stomach"

  # Non-canonical, paper-mechanistic states: the six perfused gut-WALL
  # segments (the lumen segments use the canonical stomach / duodenum /
  # jejunum / ileum / cecum / colon names) and the rest-of-body lump, plus
  # their cilazaprilat (_cilazaprilat) counterparts.
  paper_specific_compartments <- c(
    "wall_stomach",
    "wall_duodenum",
    "wall_jejunum",
    "wall_ileum",
    "wall_cecum",
    "wall_colon",
    "rob",
    "wall_stomach_cilazaprilat",
    "wall_duodenum_cilazaprilat",
    "wall_jejunum_cilazaprilat",
    "wall_ileum_cilazaprilat",
    "wall_cecum_cilazaprilat",
    "wall_colon_cilazaprilat",
    "rob_cilazaprilat",
    "spleen_cilazaprilat",
    "liver_cilazaprilat",
    "kidney_cilazaprilat",
    "lung_cilazaprilat",
    "heart_cilazaprilat",
    "brain_cilazaprilat",
    "muscle_cilazaprilat",
    "adipose_cilazaprilat",
    "skin_cilazaprilat",
    "arterial_cilazaprilat",
    "venous_cilazaprilat"
  )

  covariateData <- list(
    AGE = list(
      description = "Age at the time of dosing",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Single system descriptor driving every age-dependent quantity.",
        "Pediatric range (< 19 y): plasma albumin Eq 5",
        "(ALBchild = 1.1287*ln(AGE) + 33.746), hepatic CES1 abundance Eq 7",
        "(RCES1 = 0.1491*ln(AGE) + 0.5704), liver weight (Tables S1/S2),",
        "body weight (Table S4) and glomerular filtration rate Eq 9.",
        "Adult reference (19-60 y): the 70.1 kg / 19-year physiology of",
        "Table 1 (the 2-20 y body-weight and liver-weight equations evaluate",
        "to 70.1 kg and 1.638 kg at AGE = 19, so they join smoothly).",
        "Geriatric range (>= 60 y): albumin Eq 10 (51.4 - 0.107*AGE), liver",
        "weight interpolated from Table S5, CES1 abundance held at the adult",
        "value and GFR declining 0.75 mL/min/year past 40 y (Eq 11 context).",
        "Set AGE in years; neonatal ages are fractional years (e.g. 15 days",
        "= 0.041). The logarithmic albumin / CES1 relationships are guarded",
        "at a 0.02 y floor so a term-neonate age stays finite."
      ),
      source_name = "age"
    )
  )

  compartmentData <- list(
    # ---- cilazapril (parent prodrug) ----
    stomach = list(analyte = "cilazapril", units = "mg", specimen = "administration site", verified = TRUE),
    duodenum = list(analyte = "cilazapril", units = "mg", specimen = "administration site", verified = TRUE),
    jejunum = list(analyte = "cilazapril", units = "mg", specimen = "administration site", verified = TRUE),
    ileum = list(analyte = "cilazapril", units = "mg", specimen = "administration site", verified = TRUE),
    cecum = list(analyte = "cilazapril", units = "mg", specimen = "administration site", verified = TRUE),
    colon = list(analyte = "cilazapril", units = "mg", specimen = "administration site", verified = TRUE),
    wall_stomach = list(analyte = "cilazapril", units = "mg", specimen = "tissue", verified = TRUE),
    wall_duodenum = list(analyte = "cilazapril", units = "mg", specimen = "tissue", verified = TRUE),
    wall_jejunum = list(analyte = "cilazapril", units = "mg", specimen = "tissue", verified = TRUE),
    wall_ileum = list(analyte = "cilazapril", units = "mg", specimen = "tissue", verified = TRUE),
    wall_cecum = list(analyte = "cilazapril", units = "mg", specimen = "tissue", verified = TRUE),
    wall_colon = list(analyte = "cilazapril", units = "mg", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "cilazapril", units = "mg", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "cilazapril", units = "mg", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "cilazapril", units = "mg", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "cilazapril", units = "mg", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "cilazapril", units = "mg", specimen = "tissue", verified = TRUE),
    brain = list(analyte = "cilazapril", units = "mg", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "cilazapril", units = "mg", specimen = "tissue", verified = TRUE),
    adipose = list(analyte = "cilazapril", units = "mg", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "cilazapril", units = "mg", specimen = "tissue", verified = TRUE),
    rob = list(analyte = "cilazapril", units = "mg", specimen = "tissue", verified = TRUE),
    arterial = list(analyte = "cilazapril", units = "mg", specimen = "whole blood", verified = TRUE),
    venous = list(analyte = "cilazapril", units = "mg", specimen = "whole blood", verified = TRUE),
    # ---- cilazaprilat (active metabolite) ----
    wall_stomach_cilazaprilat = list(analyte = "cilazaprilat", units = "mg", specimen = "tissue", verified = TRUE),
    wall_duodenum_cilazaprilat = list(analyte = "cilazaprilat", units = "mg", specimen = "tissue", verified = TRUE),
    wall_jejunum_cilazaprilat = list(analyte = "cilazaprilat", units = "mg", specimen = "tissue", verified = TRUE),
    wall_ileum_cilazaprilat = list(analyte = "cilazaprilat", units = "mg", specimen = "tissue", verified = TRUE),
    wall_cecum_cilazaprilat = list(analyte = "cilazaprilat", units = "mg", specimen = "tissue", verified = TRUE),
    wall_colon_cilazaprilat = list(analyte = "cilazaprilat", units = "mg", specimen = "tissue", verified = TRUE),
    spleen_cilazaprilat = list(analyte = "cilazaprilat", units = "mg", specimen = "tissue", verified = TRUE),
    liver_cilazaprilat = list(analyte = "cilazaprilat", units = "mg", specimen = "tissue", verified = TRUE),
    kidney_cilazaprilat = list(analyte = "cilazaprilat", units = "mg", specimen = "tissue", verified = TRUE),
    lung_cilazaprilat = list(analyte = "cilazaprilat", units = "mg", specimen = "tissue", verified = TRUE),
    heart_cilazaprilat = list(analyte = "cilazaprilat", units = "mg", specimen = "tissue", verified = TRUE),
    brain_cilazaprilat = list(analyte = "cilazaprilat", units = "mg", specimen = "tissue", verified = TRUE),
    muscle_cilazaprilat = list(analyte = "cilazaprilat", units = "mg", specimen = "tissue", verified = TRUE),
    adipose_cilazaprilat = list(analyte = "cilazaprilat", units = "mg", specimen = "tissue", verified = TRUE),
    skin_cilazaprilat = list(analyte = "cilazaprilat", units = "mg", specimen = "tissue", verified = TRUE),
    rob_cilazaprilat = list(analyte = "cilazaprilat", units = "mg", specimen = "tissue", verified = TRUE),
    arterial_cilazaprilat = list(analyte = "cilazaprilat", units = "mg", specimen = "whole blood", verified = TRUE),
    venous_cilazaprilat = list(analyte = "cilazaprilat", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 1000L,
    n_studies = 5L,
    age_range = "adult and ~70-year geriatric cohorts (no pediatric data)",
    disease_state = paste(
      "Healthy adults for development/validation and one geriatric cohort of",
      "~70 years. No pediatric cilazapril data were available. Subjects with",
      "severe hepatic/renal impairment, intestinal disease or heart failure",
      "were excluded."
    ),
    dose_range = paste(
      "Cilazapril 0.5-5 mg single oral doses (adults); 1 mg oral",
      "(geriatrics, ~70 years)."
    ),
    notes = paste(
      "Cilazapril was studied in five adult trials (oral 0.5-5 mg) plus one",
      "~70-year geriatric cohort (Table S6). The model was developed on the",
      "2.5 mg adult cohort of Williams et al. (1989) and validated by",
      "digitised concentration-time profiles (Figures 2H-K, 5F); cilazapril",
      "Peff was fitted to these adult data. The paper treats cilazapril as a",
      "proof-of-concept extension of the framework, not a comprehensive",
      "age-group validation. Each simulation drew 1000 virtual subjects with",
      "a 20% CV on the four Monte-Carlo parameters."
    )
  )

  ini({
    # ================= CILAZAPRIL (parent prodrug), Table 2 =================
    lmw_pro <- fixed(log(417.5))
    label("Cilazapril molecular weight (g/mol)") # Table 2, cilazapril MW
    lfu_plasma_pro <- fixed(log(0.7))
    label("Cilazapril adult fraction unbound in plasma (unitless)") # Table 2, cilazapril fup [36]
    bpr_pro <- fixed(1)
    label("Cilazapril blood:plasma concentration ratio Rb (unitless)") # Table 2, cilazapril Rb (assumed 1)
    lpeff_pro <- fixed(log(1.27))
    label("Cilazapril human effective permeability Peff (1e-4 cm/s)") # Table 2, cilazapril Peff 1.27e-4 cm/s (fitted to adult PK [21])
    lclint_h_pro <- fixed(log(0.1997))
    label("Cilazapril whole-liver CES1 intrinsic clearance (L/min)") # Table 2 CLint,h 199.7 mL/min [16]
    lclint_r_pro <- fixed(log(0.1183))
    label("Cilazapril renal intrinsic clearance (L/min)") # Table 2 CLint,r 118.3 mL/min (back-calc Eq S12) [42]
    # Rodgers-Rowland tissue:plasma partition coefficients, Table 2 (unitless)
    kp_adipose_pro <- fixed(0.114)
    label("Cilazapril adipose:plasma partition coefficient (unitless)") # Table 2
    kp_brain_pro <- fixed(0.301)
    label("Cilazapril brain:plasma partition coefficient (unitless)") # Table 2
    kp_muscle_pro <- fixed(0.277)
    label("Cilazapril muscle:plasma partition coefficient (unitless)") # Table 2
    kp_liver_pro <- fixed(0.298)
    label("Cilazapril liver:plasma partition coefficient (unitless)") # Table 2
    kp_lung_pro <- fixed(0.423)
    label("Cilazapril lung:plasma partition coefficient (unitless)") # Table 2
    kp_kidney_pro <- fixed(0.365)
    label("Cilazapril kidney:plasma partition coefficient (unitless)") # Table 2
    kp_spleen_pro <- fixed(0.335)
    label("Cilazapril spleen:plasma partition coefficient (unitless)") # Table 2
    kp_heart_pro <- fixed(0.398)
    label("Cilazapril heart:plasma partition coefficient (unitless)") # Table 2
    kp_skin_pro <- fixed(0.432)
    label("Cilazapril skin:plasma partition coefficient (unitless)") # Table 2
    kp_gut_pro <- fixed(0.377)
    label("Cilazapril intestine:plasma partition coefficient (unitless)") # Table 2, Intestines
    kp_stomach_pro <- fixed(0.377)
    label("Cilazapril stomach:plasma partition coefficient (unitless)") # Table 2, Stomach

    # ============== CILAZAPRILAT (active metabolite), Table 2 =====
    lmw_met <- fixed(log(389.45))
    label("Cilazaprilat molecular weight (g/mol)") # Table 2, cilazaprilat MW
    lfu_plasma_met <- fixed(log(0.76))
    label("Cilazaprilat adult fraction unbound in plasma (unitless)") # Table 2, cilazaprilat fup [21]
    bpr_met <- fixed(1)
    label("Cilazaprilat blood:plasma concentration ratio Rb (unitless)") # Table 2, cilazaprilat Rb (assumed 1)
    lclint_r_met <- fixed(log(0.1754))
    label("Cilazaprilat renal intrinsic clearance (L/min)") # Table 2 CLint,r 175.4 mL/min (back-calc Eq S12) [43]
    kp_adipose_met <- fixed(0.119)
    label("Cilazaprilat adipose:plasma partition coefficient (unitless)") # Table 2
    kp_brain_met <- fixed(0.322)
    label("Cilazaprilat brain:plasma partition coefficient (unitless)") # Table 2
    kp_muscle_met <- fixed(0.296)
    label("Cilazaprilat muscle:plasma partition coefficient (unitless)") # Table 2
    kp_liver_met <- fixed(0.316)
    label("Cilazaprilat liver:plasma partition coefficient (unitless)") # Table 2
    kp_lung_met <- fixed(0.441)
    label("Cilazaprilat lung:plasma partition coefficient (unitless)") # Table 2
    kp_kidney_met <- fixed(0.385)
    label("Cilazaprilat kidney:plasma partition coefficient (unitless)") # Table 2
    kp_spleen_met <- fixed(0.356)
    label("Cilazaprilat spleen:plasma partition coefficient (unitless)") # Table 2
    kp_heart_met <- fixed(0.419)
    label("Cilazaprilat heart:plasma partition coefficient (unitless)") # Table 2
    kp_skin_met <- fixed(0.445)
    label("Cilazaprilat skin:plasma partition coefficient (unitless)") # Table 2
    kp_gut_met <- fixed(0.396)
    label("Cilazaprilat intestine:plasma partition coefficient (unitless)") # Table 2, Intestines
    kp_stomach_met <- fixed(0.396)
    label("Cilazaprilat stomach:plasma partition coefficient (unitless)") # Table 2, Stomach

    # ================= Monte-Carlo population variability =================
    # Section 2.2: a 20% CV was assumed for Peff, fub, CLint,CES1 and CLint,r
    # in the absence of population estimates. Encoded as fixed-omega random
    # effects (variance = log(1 + 0.20^2) = 0.0392) applied multiplicatively;
    # these are an uncertainty distribution, NOT fitted between-subject BSV.
    etalpeff_pro ~ fixed(0.0392) # Section 2.2, 20% CV on Peff
    etalfu_plasma_pro ~ fixed(0.0392) # Section 2.2, 20% CV on prodrug fub
    etalfu_plasma_met ~ fixed(0.0392) # Section 2.2, 20% CV on metabolite fub
    etalclint_h_pro ~ fixed(0.0392) # Section 2.2, 20% CV on CLint,CES1
    etalclint_r_pro ~ fixed(0.0392) # Section 2.2, 20% CV on prodrug CLint,r
    etalclint_r_met ~ fixed(0.0392) # Section 2.2, 20% CV on metabolite CLint,r
  })

  model({
    # =====================================================================
    # AGE REGIME INDICATORS AND IN-DOMAIN CLAMPED AGES
    # Each rational age function is evaluated at an age clamped into its own
    # fitted domain so an inactive branch can never contribute a 0*Inf NaN.
    # =====================================================================
    age_s <- AGE * (AGE > 0.02) + 0.02 * (AGE <= 0.02) # ln() floor for neonates
    i_p02 <- (AGE < 2)
    i_p220 <- (AGE >= 2) * (AGE < 19)
    i_ad <- (AGE >= 19) * (AGE < 60)
    i_ger <- (AGE >= 60)
    a02 <- AGE * i_p02 + 1 * (1 - i_p02) # 0-2 y branch domain
    a220 <- AGE * i_p220 + 10 * (1 - i_p220) # 2-20 y branch domain
    ager <- AGE * (AGE <= 80) + 80 * (AGE > 80) # geriatric interpolation clamp (<= 80 y)

    # =====================================================================
    # BODY WEIGHT (kg) and LIVER WEIGHT (kg)
    # Pediatric: Table S4 (BW) and Tables S1/S2 (liver). The 2-20 y forms
    # evaluate to 70.1 kg and 1.638 kg at AGE = 19, matching Table 1.
    # Geriatric: Table S5 columns (60/70/80 y) linearly interpolated in age.
    # =====================================================================
    bw_p02 <- (3.41 + 20.1 * a02) / (1 + 1.46 * a02 - 0.107 * a02 * a02) # Table S4, 0-2 y
    bw_p220 <- (9.86 + 0.370 * a220) / (1 - 0.0789 * a220 + 0.00205 * a220 * a220) # Table S4, 2-20 y
    bw_ger <- 72 + (68.1 - 72) * (ager - 60) / 20 # Table S5, 72 -> 68.1 kg over 60-80 y
    bw <- i_p02 * bw_p02 + i_p220 * bw_p220 + i_ad * 70.1 + i_ger * bw_ger # Table 1 adult 70.1 kg

    wh_p02 <- (0.125 + 0.481 * a02) / (1 + 0.956 * a02 - 0.0694 * a02 * a02) # Table S1 liver, 0-2 y
    wh_p220 <- (0.315 + 0.0350 * a220) / (1 - 0.0272 * a220 + 0.000319 * a220 * a220) # Table S2 liver, 2-20 y
    wh_ger <- 2.0413 + (1.4173 - 2.0413) * (ager - 60) / 20 # Table S5 liver, 2041.3 -> 1417.3 g over 60-80 y
    wh <- i_p02 * wh_p02 + i_p220 * wh_p220 + i_ad * 1.638 + i_ger * wh_ger # Table 1 adult liver 1.638 kg
    sf <- bw / 70.1 # allometric body-size factor vs the 70.1 kg adult reference

    # =====================================================================
    # HEIGHT (cm), BODY SURFACE AREA (m^2) and GUT RADIUS (cm)
    # Height Table S4; BSA Eq 2; intestinal radius Eq 3 (0.016*BSA+0.01592 m,
    # converted to cm). Radius is shared by duodenum/jejunum/ileum.
    # =====================================================================
    ht_p02 <- (50.5 + 117 * a02) / (1 + 1.28 * a02 - 0.0696 * a02 * a02) # Table S4 height, 0-2 y
    ht_p220 <- (74.8 + 3.35 * a220) / (1 - 0.0354 * a220 + 0.00125 * a220 * a220) # Table S4 height, 2-20 y
    ht <- i_p02 * ht_p02 + i_p220 * ht_p220 + (AGE >= 19) * 177.8 # 2-20 y form gives 177.8 cm at 19 y
    bsa <- 0.0235 * ht^0.42246 * bw^0.51456 # Eq 2 (Mosteller-type), H in cm, BW in kg
    r_gut <- 10 * (0.016 * bsa + 0.01592) # Eq 3 radius read as dm (see vignette Errata); -> cm

    # =====================================================================
    # PLASMA ALBUMIN (g/L) and UNBOUND FRACTIONS
    # Pediatric Eq 5; adult reference 37.7 g/L (the Johnson 2006 adult value
    # underpinning Eq 5, so Eq 4 returns the Table 2 adult fup exactly at the
    # reference); geriatric Eq 10. fub = fup / Rb (Eq S8).
    # =====================================================================
    alb_ped <- 1.1287 * log(age_s) + 33.746 # Eq 5 pediatric albumin
    alb_ger <- 51.4 - 0.107 * AGE # Eq 10 geriatric albumin
    alb_adult <- 37.7 # adult reference albumin (Johnson 2006; shared with Eq 5 asymptote)
    alb <- (AGE < 19) * alb_ped + i_ad * alb_adult + i_ger * alb_ger
    fu_plasma_pro_a <- exp(lfu_plasma_pro)
    fu_plasma_met_a <- exp(lfu_plasma_met)
    # Eq 4: fup,age = 1 / (1 + ALB,age * (1 - fup,adult) / (ALB,adult * fup,adult))
    fu_plasma_pro <- 1 / (1 + alb * (1 - fu_plasma_pro_a) / (alb_adult * fu_plasma_pro_a))
    fu_plasma_met <- 1 / (1 + alb * (1 - fu_plasma_met_a) / (alb_adult * fu_plasma_met_a))
    fu_blood_pro <- fu_plasma_pro / bpr_pro * exp(etalfu_plasma_pro)
    fu_blood_met <- fu_plasma_met / bpr_met * exp(etalfu_plasma_met)

    # =====================================================================
    # HEPATIC CES1 INTRINSIC CLEARANCE (L/min)
    # Eq 6/7: CLint,h,age = CLint,h,adult * RCES1(age) * Wh(age)/Wh(adult).
    # RCES1 Eq 7 for pediatrics, 1 for adults and geriatrics.
    # =====================================================================
    rces1 <- (AGE < 19) * (0.1491 * log(age_s) + 0.5704) + (AGE >= 19) * 1 # Eq 7
    clint_h <- exp(lclint_h_pro) * rces1 * (wh / 1.638) * exp(etalclint_h_pro)

    # =====================================================================
    # GLOMERULAR FILTRATION RATE (mL/min) and RENAL CLEARANCE SCALING
    # Pediatric Eq 9 (BW-and-age); adult plateau 116.4 mL/min (Eq 9 at the
    # 70.1 kg, 19 y reference); geriatric decline 0.75 mL/min/year past 40 y.
    # Total renal clearance CLr scales as (GFR*fup) (Eq 8/11); CLint,r is then
    # back-calculated from CLr with the well-stirred kidney Eq S12.
    # =====================================================================
    bw066 <- bw^0.662
    gfr_ped <- bw066 * (2.6 * exp(-0.0822 * AGE) + 8.14 * (1 - exp(-0.0822 * AGE))) # Eq 9
    gfr_adult <- 116.4 # Eq 9 at 70.1 kg, 19 y
    gfr <- (AGE < 19) * gfr_ped + (AGE >= 19) * (gfr_adult - 0.75 * (AGE - 40) * (AGE > 40)) # Eq 11 decline > 40 y

    qr_adult <- 1.202 # Table 1 kidney blood flow, L/min
    qr <- qr_adult * sf
    # Adult plasma renal clearances from Table 2 CLint,r via well-stirred Eq S12.
    clr_pro_adult <- qr_adult * fu_plasma_pro_a * exp(lclint_r_pro) / (qr_adult + fu_plasma_pro_a * exp(lclint_r_pro))
    clr_met_adult <- qr_adult * fu_plasma_met_a * exp(lclint_r_met) / (qr_adult + fu_plasma_met_a * exp(lclint_r_met))
    # Age scaling of CLr by (GFR * fup), Eq 8/11, then back to CLint,r (Eq S12
    # inverse). fup,adult cancels in the ratio so only GFR*fup(age) is carried.
    clr_pro <- clr_pro_adult * (gfr * fu_plasma_pro) / (gfr_adult * fu_plasma_pro_a) * exp(etalclint_r_pro)
    clr_met <- clr_met_adult * (gfr * fu_plasma_met) / (gfr_adult * fu_plasma_met_a) * exp(etalclint_r_met)
    clint_r_pro <- qr * clr_pro / (fu_blood_pro * (qr - clr_pro))
    clint_r_met <- qr * clr_met / (fu_blood_met * (qr - clr_met))

    # =====================================================================
    # GUT LUMEN TRANSIT (1/min) and ABSORPTION RATE (1/min)
    # Adult transit constants Eq below Table 2 text; gastric emptying is
    # age-banded (Kaye 2011); ka = 2*Peff/r (Eq S4), Peff in 1e-4 cm/s.
    # =====================================================================
    kt0 <- (AGE < 0.0739) * (1 / 68) + # neonate (0-27 d), GE 68 min
      (AGE >= 0.0739) * (AGE < 2) * (1 / 41) + # infant (1-23 mo), GE 41 min
      (AGE >= 2) * (AGE < 12) * (1 / 41) + # children (2-11 y), GE 41 min
      (AGE >= 12) * (AGE < 19) * (1 / 75) + # adolescent (12-18 y), GE 75 min
      i_ad * 0.0462 + # adult gastric emptying rate [28]
      i_ger * 0.0231 # geriatric ~ half adult
    kt1 <- 0.07 # duodenum transit [29]
    kt2 <- 0.03 # jejunum transit [29]
    kt3 <- 0.04 # ileum transit [29]
    kt4 <- 0.003 # cecum transit [29]
    kt5 <- 0.001 # colon transit [29]
    peff <- exp(lpeff_pro) * exp(etalpeff_pro)
    ka <- 2 * (peff * 1e-4) / r_gut * 60 # Eq S4, cm/s -> 1/min

    # =====================================================================
    # SYSTEM VOLUMES (L) and BLOOD FLOWS (L/min)
    # Adult Table 1, scaled by the body-size factor sf; liver volume uses the
    # exact age liver weight wh. Rest-of-body partition is 1 (not reported;
    # see the vignette's Assumptions and deviations).
    # =====================================================================
    v_lung <- 0.935 * sf
    v_heart <- 0.318 * sf
    v_brain <- 1.416 * sf
    v_muscle <- 25.948 * sf
    v_adipose <- 10.280 * sf
    v_skin <- 2.777 * sf
    v_kidney <- 0.295 * sf
    v_spleen <- 0.169 * sf
    v_liver <- wh
    v_rob <- 19.865 * sf
    v_art <- 1.776 * sf
    v_ven <- 3.552 * sf
    v_wsto <- 0.146 * sf
    v_wduo <- 0.112 * sf
    v_wjej <- 0.333 * sf
    v_wile <- 0.222 * sf
    v_wcec <- 0.159 * sf
    v_wcol <- 0.159 * sf

    q_heart <- 0.251 * sf
    q_brain <- 0.771 * sf
    q_muscle <- 0.708 * sf
    q_adipose <- 0.247 * sf
    q_skin <- 0.330 * sf
    q_kidney <- qr
    q_spleen <- 0.166 * sf
    q_rob <- 0.740 * sf
    q_ha <- 0.476 * sf
    q_wsto <- 0.081 * sf
    q_wduo <- 0.096 * sf
    q_wjej <- 0.360 * sf
    q_wile <- 0.204 * sf
    q_wcec <- 0.034 * sf
    q_wcol <- 0.230 * sf
    q_gutwall <- q_wsto + q_wduo + q_wjej + q_wile + q_wcec + q_wcol
    q_liver <- q_ha + q_spleen + q_gutwall # S7 liver outflow = HA + spleen + gut walls
    q_total <- q_heart + q_brain + q_muscle + q_adipose + q_skin + q_kidney +
      q_spleen + q_rob + q_ha + q_gutwall # cardiac output (= lung flow)

    # =====================================================================
    # EFFLUENT (BLOOD-SIDE) CONCENTRATIONS leaving each tissue, Ct*Rb/Kt:p.
    # States hold amounts (mg); concentrations are amount/volume (mg/L).
    # =====================================================================
    c_art <- arterial / v_art
    c_ven <- venous / v_ven
    eff_lung <- (lung / v_lung) * bpr_pro / kp_lung_pro
    eff_heart <- (heart / v_heart) * bpr_pro / kp_heart_pro
    eff_brain <- (brain / v_brain) * bpr_pro / kp_brain_pro
    eff_muscle <- (muscle / v_muscle) * bpr_pro / kp_muscle_pro
    eff_adipose <- (adipose / v_adipose) * bpr_pro / kp_adipose_pro
    eff_skin <- (skin / v_skin) * bpr_pro / kp_skin_pro
    eff_kidney <- (kidney / v_kidney) * bpr_pro / kp_kidney_pro
    eff_spleen <- (spleen / v_spleen) * bpr_pro / kp_spleen_pro
    eff_liver <- (liver / v_liver) * bpr_pro / kp_liver_pro
    eff_rob <- (rob / v_rob) * bpr_pro / 1 # rest-of-body Kt:p assumed 1
    eff_wsto <- (wall_stomach / v_wsto) * bpr_pro / kp_stomach_pro
    eff_wduo <- (wall_duodenum / v_wduo) * bpr_pro / kp_gut_pro
    eff_wjej <- (wall_jejunum / v_wjej) * bpr_pro / kp_gut_pro
    eff_wile <- (wall_ileum / v_wile) * bpr_pro / kp_gut_pro
    eff_wcec <- (wall_cecum / v_wcec) * bpr_pro / kp_gut_pro
    eff_wcol <- (wall_colon / v_wcol) * bpr_pro / kp_gut_pro

    c_art_m <- arterial_cilazaprilat / v_art
    c_ven_m <- venous_cilazaprilat / v_ven
    eff_lung_m <- (lung_cilazaprilat / v_lung) * bpr_met / kp_lung_met
    eff_heart_m <- (heart_cilazaprilat / v_heart) * bpr_met / kp_heart_met
    eff_brain_m <- (brain_cilazaprilat / v_brain) * bpr_met / kp_brain_met
    eff_muscle_m <- (muscle_cilazaprilat / v_muscle) * bpr_met / kp_muscle_met
    eff_adipose_m <- (adipose_cilazaprilat / v_adipose) * bpr_met / kp_adipose_met
    eff_skin_m <- (skin_cilazaprilat / v_skin) * bpr_met / kp_skin_met
    eff_kidney_m <- (kidney_cilazaprilat / v_kidney) * bpr_met / kp_kidney_met
    eff_spleen_m <- (spleen_cilazaprilat / v_spleen) * bpr_met / kp_spleen_met
    eff_liver_m <- (liver_cilazaprilat / v_liver) * bpr_met / kp_liver_met
    eff_rob_m <- (rob_cilazaprilat / v_rob) * bpr_met / 1
    eff_wsto_m <- (wall_stomach_cilazaprilat / v_wsto) * bpr_met / kp_stomach_met
    eff_wduo_m <- (wall_duodenum_cilazaprilat / v_wduo) * bpr_met / kp_gut_met
    eff_wjej_m <- (wall_jejunum_cilazaprilat / v_wjej) * bpr_met / kp_gut_met
    eff_wile_m <- (wall_ileum_cilazaprilat / v_wile) * bpr_met / kp_gut_met
    eff_wcec_m <- (wall_cecum_cilazaprilat / v_wcec) * bpr_met / kp_gut_met
    eff_wcol_m <- (wall_colon_cilazaprilat / v_wcol) * bpr_met / kp_gut_met

    # Hepatic CES1 hydrolysis flux (mg/min), Eq S7 loss / Eq S8 gain. The
    # metabolite gain is mass-corrected by the molecular-weight ratio.
    hydrolysis <- clint_h * fu_blood_pro * eff_liver
    mw_ratio <- exp(lmw_met) / exp(lmw_pro)

    # =====================================================================
    # ODE SYSTEM (Supplementary Information Eq S1-S14), amounts in mg.
    # =====================================================================
    # ---- cilazapril gut lumen (Eq S2-S3): dose enters the stomach ----
    d/dt(stomach) <- -kt0 * stomach
    d/dt(duodenum) <- kt0 * stomach - kt1 * duodenum - ka * duodenum
    d/dt(jejunum) <- kt1 * duodenum - kt2 * jejunum - ka * jejunum
    d/dt(ileum) <- kt2 * jejunum - kt3 * ileum - ka * ileum
    d/dt(cecum) <- kt3 * ileum - kt4 * cecum
    d/dt(colon) <- kt4 * cecum - kt5 * colon

    # ---- cilazapril gut walls (Eq S6): absorption into duo/jej/ile only ----
    d/dt(wall_stomach) <- q_wsto * (c_art - eff_wsto)
    d/dt(wall_duodenum) <- q_wduo * (c_art - eff_wduo) + ka * duodenum
    d/dt(wall_jejunum) <- q_wjej * (c_art - eff_wjej) + ka * jejunum
    d/dt(wall_ileum) <- q_wile * (c_art - eff_wile) + ka * ileum
    d/dt(wall_cecum) <- q_wcec * (c_art - eff_wcec)
    d/dt(wall_colon) <- q_wcol * (c_art - eff_wcol)

    # ---- cilazapril perfused organs ----
    d/dt(spleen) <- q_spleen * (c_art - eff_spleen)
    d/dt(liver) <- q_ha * c_art + q_spleen * eff_spleen +
      q_wsto * eff_wsto + q_wduo * eff_wduo + q_wjej * eff_wjej +
      q_wile * eff_wile + q_wcec * eff_wcec + q_wcol * eff_wcol -
      q_liver * eff_liver - hydrolysis # Eq S7
    d/dt(kidney) <- q_kidney * c_art - (q_kidney + fu_blood_pro * clint_r_pro) * eff_kidney # Eq S11
    d/dt(heart) <- q_heart * (c_art - eff_heart)
    d/dt(brain) <- q_brain * (c_art - eff_brain)
    d/dt(muscle) <- q_muscle * (c_art - eff_muscle)
    d/dt(adipose) <- q_adipose * (c_art - eff_adipose)
    d/dt(skin) <- q_skin * (c_art - eff_skin)
    d/dt(rob) <- q_rob * (c_art - eff_rob)
    d/dt(lung) <- q_total * c_ven - q_total * eff_lung
    d/dt(arterial) <- q_total * eff_lung - q_total * c_art # Eq S13
    d/dt(venous) <- q_heart * eff_heart + q_brain * eff_brain + q_muscle * eff_muscle +
      q_adipose * eff_adipose + q_skin * eff_skin + q_kidney * eff_kidney +
      q_rob * eff_rob + q_liver * eff_liver - q_total * c_ven # Eq S14

    # ---- cilazapril carboxylate: formed in liver, no gut lumen ----
    d/dt(wall_stomach_cilazaprilat) <- q_wsto * (c_art_m - eff_wsto_m)
    d/dt(wall_duodenum_cilazaprilat) <- q_wduo * (c_art_m - eff_wduo_m)
    d/dt(wall_jejunum_cilazaprilat) <- q_wjej * (c_art_m - eff_wjej_m)
    d/dt(wall_ileum_cilazaprilat) <- q_wile * (c_art_m - eff_wile_m)
    d/dt(wall_cecum_cilazaprilat) <- q_wcec * (c_art_m - eff_wcec_m)
    d/dt(wall_colon_cilazaprilat) <- q_wcol * (c_art_m - eff_wcol_m)
    d/dt(spleen_cilazaprilat) <- q_spleen * (c_art_m - eff_spleen_m)
    d/dt(liver_cilazaprilat) <- q_ha * c_art_m + q_spleen * eff_spleen_m +
      q_wsto * eff_wsto_m + q_wduo * eff_wduo_m + q_wjej * eff_wjej_m +
      q_wile * eff_wile_m + q_wcec * eff_wcec_m + q_wcol * eff_wcol_m -
      q_liver * eff_liver_m + mw_ratio * hydrolysis # Eq S8
    d/dt(kidney_cilazaprilat) <- q_kidney * c_art_m - (q_kidney + fu_blood_met * clint_r_met) * eff_kidney_m
    d/dt(heart_cilazaprilat) <- q_heart * (c_art_m - eff_heart_m)
    d/dt(brain_cilazaprilat) <- q_brain * (c_art_m - eff_brain_m)
    d/dt(muscle_cilazaprilat) <- q_muscle * (c_art_m - eff_muscle_m)
    d/dt(adipose_cilazaprilat) <- q_adipose * (c_art_m - eff_adipose_m)
    d/dt(skin_cilazaprilat) <- q_skin * (c_art_m - eff_skin_m)
    d/dt(rob_cilazaprilat) <- q_rob * (c_art_m - eff_rob_m)
    d/dt(lung_cilazaprilat) <- q_total * c_ven_m - q_total * eff_lung_m
    d/dt(arterial_cilazaprilat) <- q_total * eff_lung_m - q_total * c_art_m
    d/dt(venous_cilazaprilat) <- q_heart * eff_heart_m + q_brain * eff_brain_m +
      q_muscle * eff_muscle_m + q_adipose * eff_adipose_m + q_skin * eff_skin_m +
      q_kidney * eff_kidney_m + q_rob * eff_rob_m + q_liver * eff_liver_m -
      q_total * c_ven_m

    # =====================================================================
    # OBSERVATIONS: venous PLASMA concentrations (blood / Rb), in mg/L = ug/mL.
    # Both analytes are plain prediction outputs (no fitted residual error:
    # Li 2026 is a forward predictor whose 5th-95th prediction bands come from
    # the Monte-Carlo parameter CVs above, Section 2.2 / 2.6). This two-output
    # convention mirrors Wang_2022_daidzein_equol_pbpk.R.
    # =====================================================================
    Cc <- c_ven / bpr_pro
    Cc_cilazaprilat <- c_ven_m / bpr_met
  })
}
