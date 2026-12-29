Connon_2024_azithromycin <- function() {
  description <- paste(
    "Two-compartment population PK model for oral dispersible azithromycin",
    "in Ugandan children aged 6 months to 12 years with severe malaria at",
    "high risk of bacterial co-infection (TABS-PKPD phase I/II trial; 10,",
    "15 or 20 mg/kg once daily for 5 days) (Connon 2024). Absorption",
    "through a dose compartment and a chain of four transit compartments",
    "(ktr = 5 / MAT), apparent (oral) clearances and volumes with fixed",
    "allometric scaling to 70 kg (exponent 0.75 on CL/F and Q/F, 1 on",
    "Vc/F and Vp/F, -0.25 on ktr), IIV on Vc/F and MAT, inter-occasion",
    "variability on relative bioavailability, and proportional residual",
    "error."
  )
  reference <- paste(
    "Connon R, Olupot-Olupot P, Pistorius AMA, Okiror W, Ssenyondo T,",
    "Muhindo R, Uyoga S, Mpoya A, Williams TN, Gibb DM, Walker AS,",
    "ter Heine R, George EC, Maitland K (2024). Azithromycin in severe",
    "malaria bacterial co-infection in African children (TABS-PKPD): a",
    "phase II randomised controlled trial. BMC Medicine 22:516.",
    "doi:10.1186/s12916-024-03712-5."
  )
  vignette <- "Connon_2024_azithromycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling fixed a priori to a 70 kg reference (Methods,",
        "'Pharmacokinetic analysis methods'; control stream ALLOCL =",
        "(WT/70)**0.75, ALLOV = WT/70, ALLOK = (WT/70)**(-0.25)). The paper",
        "does not tabulate body weight; the weight-band dosing table",
        "(Supplementary Table 1) spans 5.5-31.4 kg."
      ),
      source_name = "WT"
    ),
    OCC = list(
      description = "Dose occasion index for the inter-occasion variability on bioavailability",
      units = "(categorical)",
      type = "count",
      reference_category = NULL,
      notes = paste(
        "Consumed by the ini() nesting syntax 'etaiov_lfdepot ~ ... | OCC',",
        "not by a model() expression. The control stream (Supplementary",
        "Figure 9) carries four occasion levels (IF (OCC.EQ.1..4)",
        "IOV=ETA(4..7), $OMEGA BLOCK(1) SAME) but the paper does not define",
        "an occasion. The validation vignette assigns doses 1, 2 and 3 to",
        "occasions 1-3 and doses 4-5 to occasion 4. rxode2 draws the",
        "occasion effects only when at least one subject has two or more",
        "OCC levels.",
        "Units: integer."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Tested as a continuous covariate on bioavailability and clearance;",
        "no improvement in fit, not retained (supplement, 'Pharmacokinetic",
        "and pharmacodynamic analysis results')."
      )
    ),
    ROUTE_NG = list(
      description = "Administration through a nasogastric tube (vs oral intake)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Route of administration (oral vs nasogastric tube) tested as a",
        "binary covariate on bioavailability; not retained (Methods;",
        "supplement 'Pharmacokinetic and pharmacodynamic analysis",
        "results'). Name is descriptive only; no register entry is claimed."
      )
    ),
    IFABP_HIGH = list(
      description = "Intestinal fatty acid binding protein above 5.6 ng/mL",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "I-FABP > 5.6 ng/mL tested as a binary marker of malabsorption on",
        "bioavailability; not retained (Methods; supplement). Name is",
        "descriptive only; no register entry is claimed."
      )
    )
  )

  compartmentData <- list(
    depot = list(analyte = "azithromycin", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "azithromycin", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "azithromycin", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "azithromycin", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "azithromycin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "azithromycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "azithromycin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 105L,
    n_studies = 1L,
    age_range = "6 months to 12 years (inclusion criterion)",
    age_median = "66 months (IQR 38-94)",
    weight_range = "not tabulated; weight-band dosing table spans 5.5-31.4 kg",
    sex_female_pct = 48.6,
    disease_state = paste(
      "Severe malaria meeting the Teule criteria (impaired consciousness,",
      "respiratory distress, severe anaemia Hb < 5 g/dL, or HIV) with",
      "fever > 38 or < 36 degC; 74% impaired consciousness, 47% severe",
      "anaemia; all received parenteral artesunate then",
      "artemether-lumefantrine"
    ),
    dose_range = paste(
      "Azithromycin 10, 15 or 20 mg/kg once daily for 5 days as 100 mg",
      "dispersible tablets by weight band (Supplementary Table 1), orally",
      "or by nasogastric tube"
    ),
    regions = "Uganda (Mbale Regional Referral Hospital)",
    notes = paste(
      "Baseline characteristics in Table 1 and Supplementary Table 2 (105",
      "randomised cases, 35 per arm; 54 male). PK samples at about 1, 3",
      "and 8 h after the day-0 dose, before and 4 h and 18 h after the",
      "day-2 dose, and at the day-7 visit. The number of children and",
      "samples in the PK dataset is not reported separately."
    )
  )

  ini({
    # Structural parameters (typical values for a 70 kg individual).
    # Supplementary Table 4 'PK parameter estimates for the final model';
    # matching $THETA in the control stream of Supplementary Figure 9.
    lcl <- log(181); label("Apparent oral clearance CL/F at 70 kg (L/h)") # Supplementary Table 4: CL/F = 181 L/h (95% CI 146-206); $THETA(1) = 181
    lvc <- log(3140); label("Apparent central volume Vc/F at 70 kg (L)") # Supplementary Table 4: Vc/F = 3140 L (95% CI 2416-4085); $THETA(2) = 3140
    lmtt <- log(2.35); label("Mean absorption time MAT through dose + 4 transit compartments at 70 kg (h)") # Supplementary Table 4: MAT = 2.35 h (95% CI 2.06-2.67); $THETA(3) printed rounded as 2.4
    lq <- log(422); label("Apparent intercompartmental clearance Q/F at 70 kg (L/h)") # Supplementary Table 4: Q/F = 422 L/h (95% CI 346-536); $THETA(4) = 422
    lvp <- log(6280); label("Apparent peripheral volume Vp/F at 70 kg (L)") # Supplementary Table 4: Vp/F = 6280 L (95% CI 4209-9592); $THETA(5) = 6280
    lfdepot <- fixed(log(1)); label("Relative oral bioavailability, typical value (fraction)") # Supplementary Figure 9: F1 = 1.00*EXP(IOV), 'assumed bioavailability. parameters represent CL/F, V/F'

    # Fixed allometric exponents (Methods 'Pharmacokinetic analysis methods':
    # flow and volume parameters scaled a priori with 0.75 and 1).
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent of WT/70 on CL/F and Q/F (unitless)") # Methods; Supplementary Figure 9 ALLOCL = (WT/70)**0.75
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent of WT/70 on Vc/F and Vp/F (unitless)") # Methods; Supplementary Figure 9 ALLOV = WT/70
    cov_wt_ktr <- fixed(-0.25); label("Allometric exponent of WT/70 on the transit rate constant (unitless)") # Supplementary Figure 9 ALLOK = (WT/70)**(-0.25); KTR = TVKTR*ALLOK

    # Inter-individual variability (variances; Supplementary Figure 9 $OMEGA).
    # IIV on CL/F is '0 FIX' in the control stream and is omitted here.
    etalvc ~ 0.67 # Supplementary Figure 9 $OMEGA 'IIV Vc' = 0.67; Supplementary Table 4: 98 %CV = sqrt(exp(0.67) - 1)
    etalmtt ~ 0.27 # Supplementary Figure 9 $OMEGA 'IIV Mat' = 0.27; Supplementary Table 4: 56 %CV = sqrt(exp(0.27) - 1)

    # Inter-occasion variability on bioavailability (one shared variance for
    # all occasions, $OMEGA BLOCK(1) 0.41 followed by three BLOCK(1) SAME).
    etaiov_lfdepot ~ 0.41 | OCC # Supplementary Figure 9 $OMEGA BLOCK(1) 0.41 'IOV'; Supplementary Table 4: IOV on F 71 %CV = sqrt(exp(0.41) - 1)

    # Residual error: Y = IPRED*(1 + ERR(1)), $SIGMA 0.186 (variance).
    propSd <- 0.431277; label("Proportional residual error (fraction)") # Supplementary Figure 9 $SIGMA 'PROP ERR' = 0.186 -> sqrt(0.186); Supplementary Table 4 prints 46 %CV
  })

  model({
    # Individual parameters (Supplementary Figure 9 $PK)
    cl <- exp(lcl) * (WT / 70)^cov_wt_cl_q
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 70)^cov_wt_cl_q
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc_vp
    mtt <- exp(lmtt + etalmtt)

    # Dose compartment + 4 transit compartments = 5 transfers to central;
    # TVKTR = 5/MAT, KTR = TVKTR * (WT/70)^-0.25
    ktr <- 5 / mtt * (WT / 70)^cov_wt_ktr

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(depot) <- -ktr * depot
    d / dt(transit1) <- ktr * depot - ktr * transit1
    d / dt(transit2) <- ktr * transit1 - ktr * transit2
    d / dt(transit3) <- ktr * transit2 - ktr * transit3
    d / dt(transit4) <- ktr * transit3 - ktr * transit4
    d / dt(central) <- ktr * transit4 - kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    # F1 = 1.00 * EXP(IOV) on the dose compartment
    f(depot) <- exp(lfdepot + etaiov_lfdepot)

    # mg / L
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
