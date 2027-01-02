vanBeek_2021_primaquine <- function() {
  description <- "Semi-mechanistic population PK/PD model for a single low oral dose of primaquine and its induced hemolysis in sub-Saharan African children (G6PD-normal) and adult males (G6PD-deficient, African A- variant). The dose passes through a depot and two absorption transit compartments (ktr = 3/MAT) into a well-stirred liver compartment (volume from body surface area) that exchanges with a one-compartment primaquine plasma pool at the hepatic plasma flow. Hepatic intrinsic clearance splits into a non-CYP2D6 elimination pathway (lost from the system) and a CYP2D6 pathway proportional to the CYP2D6 activity score that forms a virtual metabolite in arbitrary molar units. That metabolite drives red-cell elimination in an erythrocyte-lifespan model of four transit compartments whose sum is the circulating hemoglobin; G6PD deficiency scales the concentration-slope hemolysis effect. Flows and clearances scale allometrically to 70 kg with exponent 0.75 and volumes with exponent 1. Amounts and concentrations are molar (umol), matching the authors' control stream."
  reference <- paste(
    "van Beek SW, ter Heine R, Keizer RJ, Magis N, Mahamar A, Bousema T,",
    "Goncalves BP, Drakeley C, Bastiaens GJH, Tiono AB, Dicko A, Burger DM,",
    "Svensson EM. Model-based assessment of the safety of community interventions",
    "with primaquine in sub-Saharan Africa. Parasit Vectors. 2021;14(1):524.",
    "doi:10.1186/s13071-021-05034-4.",
    "Structural model from Methods ('Pharmacokinetic/pharmacodynamic modeling')",
    "and Fig. 1; parameter values from Table 2; NONMEM control stream in",
    "Additional file 5. Well-stirred liver backbone and the pediatric PK",
    "estimates from Goncalves BP et al. Antimicrob Agents Chemother.",
    "2017;61(5):e02590-16. doi:10.1128/AAC.02590-16 (the paper's reference 18).",
    sep = " "
  )
  vignette <- "vanBeek_2021_primaquine"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline. Allometric scaling of every flow and clearance (exponent 0.75: hepatic plasma flow, both intrinsic clearances, metabolite clearance) and every volume (exponent 1: primaquine volume, metabolite volume) to a 70 kg reference (Methods 'Pharmacokinetic/pharmacodynamic modeling'). Also enters body surface area for the liver volume. Pediatric cohort median 23.3 kg (range 12.1-43.5), adult cohort median 55.4 kg (range 29.9-76.4), Table 1. Source column WT.",
      source_name = "WT"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline. Enters only the liver volume, through body surface area (BSA = 0.007184 * WT^0.425 * HT^0.725, DuBois; VL = 0.722 * BSA^1.176, Johnson 2005). The liver volume sets only the fast liver transit time (VL/QH, about 2 min) and leaves the plasma profiles essentially unchanged. Source column HT.",
      source_name = "HT"
    ),
    CYP2D6 = list(
      description = "CYP2D6 activity score (inferred from genotype)",
      units = "(unitless)",
      type = "continuous",
      reference_category = NULL,
      notes = "Genotype-derived activity score, one of 0, 0.5, 1, 1.5, 2 or 3 (Methods 'Pharmacokinetic/pharmacodynamic modeling', references 23-24). Multiplies the population CYP2D6 intrinsic hepatic clearance linearly: CLint,CYP2D6,i = AS * CLint,CYP2D6,pop * (WT/70)^0.75, so a poor metabolizer (AS = 0) forms no CYP2D6 metabolite and has no primaquine-induced hemolysis. Missing scores (11% pediatric, 7% adult) were imputed with the most prevalent value 1.5. No value transformation: the activity score is the column value. Source column AS.",
      source_name = "AS"
    ),
    HGB_BL = list(
      description = "Baseline (pre-treatment) hemoglobin concentration",
      units = "g/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Pre-dose hemoglobin. Sets the erythrocyte-lifespan baseline directly: the four lifespan compartments each start at HGB_BL/4 and the production rate is HGB_BL/lifespan, so without drug the circulating hemoglobin holds at HGB_BL. Pediatric median 11.7 g/dL (range 9.3-13.8), adult median 13.1 g/dL (range 12-15.4), Table 1. Source column HBBASE.",
      source_name = "HBBASE"
    ),
    DIS_G6PD_DEFICIENCY = list(
      description = "Glucose-6-phosphate dehydrogenase (G6PD) deficiency status (African A- variant)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (G6PD normal)",
      notes = "1 = G6PD deficient (African A- variant), 0 = G6PD normal. Determined by Beutler's fluorescence spot test (adult study) or the BinaxNOW rapid test (pediatric study). All 38 pediatric subjects were G6PD normal and all 16 adult males were G6PD deficient (Table 1). Scales the hemolysis concentration-slope effect by the fold-factor cov_dis_g6pd_deficiency_slope. Source column G6PD.",
      source_name = "G6PD"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "primaquine", units = "umol", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "primaquine", units = "umol", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "primaquine", units = "umol", specimen = "administration site", verified = TRUE),
    liver = list(analyte = "primaquine", units = "umol", specimen = "tissue", verified = TRUE),
    central = list(analyte = "primaquine", units = "umol", specimen = "plasma", verified = TRUE),
    central_metab = list(
      analyte = "virtual CYP2D6-mediated primaquine metabolite",
      units = "umol (arbitrary)",
      specimen = "plasma",
      verified = TRUE
    ),
    hb1 = list(
      analyte = "hemoglobin (youngest red-cell age bin)",
      units = "g/dL",
      specimen = "whole blood",
      verified = TRUE
    ),
    hb2 = list(analyte = "hemoglobin (red-cell age bin 2)", units = "g/dL", specimen = "whole blood", verified = TRUE),
    hb3 = list(analyte = "hemoglobin (red-cell age bin 3)", units = "g/dL", specimen = "whole blood", verified = TRUE),
    hb4 = list(
      analyte = "hemoglobin (oldest red-cell age bin)",
      units = "g/dL",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 54,
    n_studies = 2,
    age_range = "2-44 years",
    age_median = "9.5 years (pediatric), 24.5 years (adult)",
    weight_range = "12.1-76.4 kg",
    weight_median = "23.3 kg (pediatric), 55.4 kg (adult)",
    sex_female_pct = 29.6,
    disease_state = "Asymptomatic Plasmodium falciparum-infected or uninfected sub-Saharan Africans. Pediatric arm: 38 children (42.1% male), all G6PD normal. Adult arm: 16 adult males, all G6PD deficient (African A- variant). CYP2D6 activity scores spanned 0-3 (most prevalent 1.5).",
    dose_range = "Single oral primaquine dose of 0.25 mg/kg or 0.40 mg/kg, given with artemether-lumefantrine (pediatric; some adult) or dihydroartemisinin-piperaquine (some adult).",
    regions = "Burkina Faso and The Gambia",
    notes = "Pooled pharmacokinetic/hemoglobin data from a pediatric trial (Goncalves 2017, reference 11; 228 PK and 226 Hb samples from 38 children) and an adult G6PD-deficient-male trial (Bastiaens 2018, reference 12; 97 PK and 199 Hb samples from 16 men), Table 1. Primaquine LLOQ 4 ng/mL (pediatric) and 1.14 ng/mL (adult); BLQ data handled with the Beal M3 method. PK fitted with Laplacian estimation, PD fitted sequentially with the FOCE-I method using individual PK estimates as input."
  )

  ini({
    # ------------------------------------------------------------------
    # Pharmacokinetics -- final estimates, Table 2. Flows and clearances
    # are for a 70 kg individual (allometric exponent 0.75) and volumes
    # for 70 kg (exponent 1). Bioavailability was fixed to 1 (all
    # parameters are apparent oral values); MAT is the mean absorption
    # time of the two-transit absorption chain (KA = 3/MAT).
    # ------------------------------------------------------------------
    lmat <- log(0.915)
    label("Mean absorption time MAT (h)") # Table 2 'MAT, h' = 0.915 (RSE 11.2%)
    lvc <- log(130)
    label("Primaquine volume of distribution VPQ at 70 kg (L)") # Table 2 'VPQ, l (70 kg)' = 130 (RSE 6.05%)

    # Intrinsic hepatic clearances. Table 2 reports the DERIVED hepatic
    # clearances CLH1 (non-CYP2D6, 'out of the system') = 25.1 L/h and
    # CLH2 (CYP2D6-mediated) = 5.6 L/h at 70 kg; the well-stirred liver
    # (Fig. 1, Additional file 5) gives these from the intrinsic
    # clearances through CLH_i = QH * CLint_i / (QH + CLint). With
    # QH = 49.5 L/h and CLH = CLH1 + CLH2 = 30.7, the total intrinsic is
    # CLint = QH * CLH / (QH - CLH) = 80.83, split CLint1 = CLint * CLH1/CLH
    # = 66.09 and CLint2(AS=1.5) = CLint * CLH2/CLH = 14.75. CLint2 is
    # linear in the CYP2D6 activity score (Methods equation), so the
    # per-unit-score value registered here is 14.75 / 1.5 = 9.83 (the
    # table's CLH2 is reported for the typical/imputed score AS = 1.5).
    # model() re-derives CLH1 and CLH2 from these.
    lclint_hepatic_elim <- log(66.09)
    label("Non-CYP2D6 intrinsic hepatic clearance CLint,elim at 70 kg (L/h)") # Derived from Table 2 'CLH1, l/h (70 kg)' = 25.1 via the well-stirred liver (QH = 49.5)
    lclint_hepatic_cyp2d6 <- log(9.83)
    label("Population CYP2D6 intrinsic hepatic clearance per unit activity score CLint,CYP2D6,pop at 70 kg (L/h)") # Derived from Table 2 'CLH2, l/h (70 kg)' = 5.6 (at AS = 1.5) via the well-stirred liver

    # Liver plasma flow: adult liver blood flow 90 L/h times plasma
    # fraction 0.55 (hematocrit 45%), scaled allometrically like the
    # clearances (Methods).
    lq_liver <- fixed(log(49.5))
    label("Liver plasma flow QH at 70 kg (L/h)") # Methods 'A liver plasma flow of 49.5 l/h was assumed'

    # Allometric exponents, fixed a priori (Methods, reference 21).
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent on all flows and clearances (unitless)") # Methods 'exponents of respectively 1 and 0.75 for volume and clearance parameters'
    cov_wt_vc <- fixed(1)
    label("Allometric exponent on all volumes (unitless)") # Methods 'exponents of respectively 1 and 0.75 for volume and clearance parameters'

    # ------------------------------------------------------------------
    # Pharmacodynamics -- erythrocyte-lifespan hemolysis model, Table 2.
    # Lifespan is estimated (not fixed); KTR = 4/lifespan and the four
    # bins start at HGB_BL/4. Slope is the concentration-slope effect of
    # the CYP2D6 metabolite on red-cell elimination for G6PD-normal
    # subjects; no IIV was estimated on either (Additional file 5).
    # ------------------------------------------------------------------
    lmtt_rbc <- log(276)
    label("Erythrocyte lifespan RBCLS, split over four transit compartments (h)") # Table 2 'Lifespan, h' = 276 (RSE 50%); 95% CI 119-654 h
    lslope <- log(0.0012)
    label("Concentration-slope hemolysis effect Slope for G6PD-normal subjects (L/umol/h)") # Table 2 'Slope, CCYP2D6-1.h-1' = 0.0012 (RSE 49%)
    cov_dis_g6pd_deficiency_slope <- 2.46
    label("Fold-increase in the hemolysis slope for G6PD-deficient subjects FG6PDd (unitless)") # Table 2 'FG6PDd' = 2.46 (RSE 103%); 95% CI 1.16-8.17

    # ------------------------------------------------------------------
    # Inter-individual variability. Table 2 reports IIV as %CV; converted
    # with omega^2 = log(1 + CV^2). The clearance IIV is shared by the
    # two intrinsic clearances ('Both CLH1 and CLH2 share the same
    # inter-individual variability', Table 2 footnote). The baseline
    # hemoglobin IIV is the control stream's BASE = HBBASE * exp(ETA * 0.0695)
    # with OMEGA fixed to 1, i.e. an SD of 0.0695 (variance 0.0695^2);
    # the same 6.95% also drives the residual (below).
    # ------------------------------------------------------------------
    etalclint_hepatic_elim ~ 0.192054 # Table 2 'IIV CL, CV%' = 46 (shared by both intrinsic clearances); log(1 + 0.46^2)
    etalvc ~ 0.177027 # Table 2 'IIV VPQ, CV%' = 44; log(1 + 0.44^2)
    etalmat ~ 0.264317 # Table 2 'IIV MAT, CV%' = 55; log(1 + 0.55^2)
    etahgb_bl ~ 0.00483025 # Table 2 'Proportional error Hb' re-used as baseline Hb SD: BASE = HBBASE*exp(ETA*0.0695), OMEGA 1 FIX; 0.0695^2

    # ------------------------------------------------------------------
    # Residual error. Primaquine: proportional 25.3% plus a fixed
    # additive set to 50% of the largest LLOQ (4 ng/mL), i.e. 2 ng/mL,
    # for M3 BLQ handling; converted to the model's molar units with the
    # primaquine base molar mass 259.35 g/mol (2 ng/mL / 259.35 = 0.007712
    # umol/L). Hemoglobin: proportional 6.95%.
    # ------------------------------------------------------------------
    propSd <- 0.253
    label("Proportional residual error for primaquine (fraction)") # Table 2 'Proportional error, %' = 25.3
    addSd <- fixed(0.007712)
    label("Additive residual error for primaquine (umol/L)") # Table 2 'Additive error, ng/ml' = 2 (fixed); 2/259.35 = 0.007712 umol/L
    propSd_hb <- 0.0695
    label("Proportional residual error for hemoglobin (fraction)") # Table 2 'Proportional error Hb, V%' = 6.95 (RSE 4%)
  })

  model({
    # 1. Body surface area (DuBois) and liver volume (Johnson 2005),
    #    Additional file 5: BSA = 0.007184 * WT^0.425 * HT^0.725;
    #    VL = 0.722 * BSA^1.176.
    bsa <- 0.007184 * WT^0.425 * HT^0.725
    vliver <- 0.722 * bsa^1.176

    # 2. Individual PK parameters with allometric scaling to 70 kg.
    mat <- exp(lmat + etalmat)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    # Both intrinsic clearances carry the same (shared) IIV eta.
    clint_elim <- exp(lclint_hepatic_elim + etalclint_hepatic_elim) * (WT / 70)^cov_wt_cl
    clint_cyp2d6 <- CYP2D6 * exp(lclint_hepatic_cyp2d6 + etalclint_hepatic_elim) * (WT / 70)^cov_wt_cl
    q_liver <- exp(lq_liver) * (WT / 70)^cov_wt_cl
    # Virtual metabolite compartment: volume and clearance fixed to 1
    # (arbitrary molar units), allometrically scaled (Additional file 5:
    # VM = 1*(WT/70), CLM = 1*(WT/70)^0.75).
    vc_metab <- (WT / 70)^cov_wt_vc
    cl_metab <- (WT / 70)^cov_wt_cl

    # 3. Well-stirred liver: EH = CLint/(QH + CLint) with CLint the sum of
    #    the two pathway intrinsic clearances; the pathway hepatic
    #    clearances share CLint's extraction (Fig. 1).
    clint <- clint_elim + clint_cyp2d6
    eh <- clint / (q_liver + clint)
    clh_elim <- q_liver * clint_elim / (q_liver + clint)
    clh_cyp2d6 <- q_liver * clint_cyp2d6 / (q_liver + clint)

    # 4. Transit absorption, ktr = (n + 1)/MAT with n = 2 transit
    #    compartments (Fig. 1: k12 = k23 = k34 = 3/MAT).
    ktr <- 3 / mat

    # 5. PK ODEs (amounts in umol). Dose -> two transits -> liver; the
    #    liver returns primaquine to the central pool at QH(1-EH)/VL,
    #    loses it from the system at CLH1/VL, and forms the CYP2D6
    #    metabolite at CLH2/VL (Additional file 5 $DES).
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(liver) <- ktr * transit2 + q_liver * central / vc -
      q_liver * (1 - eh) * liver / vliver -
      clh_elim * liver / vliver -
      clh_cyp2d6 * liver / vliver
    d/dt(central) <- q_liver * (1 - eh) * liver / vliver - q_liver * central / vc
    d/dt(central_metab) <- clh_cyp2d6 * liver / vliver - cl_metab * central_metab / vc_metab

    # 6. Erythrocyte-lifespan PD (Fig. 1 lower half, Additional file 5).
    #    Baseline hemoglobin sets the four lifespan bins (each HGB_BL/4)
    #    and the production rate; the CYP2D6 metabolite concentration
    #    eliminates red cells at Kelim = Slope * Cmetab * FG6PDd, where
    #    FG6PDd = cov_dis_g6pd_deficiency_slope for deficient subjects and
    #    1 otherwise (DIS_G6PD_DEFICIENCY is 0/1).
    base_hb <- HGB_BL * exp(etahgb_bl)
    mtt_rbc <- exp(lmtt_rbc)
    ktr_hb <- 4 / mtt_rbc
    kin_hb <- base_hb / mtt_rbc
    Cc_metab <- central_metab / vc_metab
    kelim_hb <- exp(lslope) * Cc_metab * cov_dis_g6pd_deficiency_slope^DIS_G6PD_DEFICIENCY

    d/dt(hb1) <- kin_hb - ktr_hb * hb1 - kelim_hb * hb1
    d/dt(hb2) <- ktr_hb * hb1 - ktr_hb * hb2 - kelim_hb * hb2
    d/dt(hb3) <- ktr_hb * hb2 - ktr_hb * hb3 - kelim_hb * hb3
    d/dt(hb4) <- ktr_hb * hb3 - ktr_hb * hb4 - kelim_hb * hb4

    hb1(0) <- base_hb / 4
    hb2(0) <- base_hb / 4
    hb3(0) <- base_hb / 4
    hb4(0) <- base_hb / 4

    # 7. Observations. Primaquine plasma concentration in umol/L; total
    #    circulating hemoglobin is the sum of the four lifespan bins.
    Cc <- central / vc
    hb <- hb1 + hb2 + hb3 + hb4

    Cc ~ add(addSd) + prop(propSd)
    hb ~ prop(propSd_hb)
  })
}
