FDA_2018_fosaprepitant <- function() {
  description <- "Two-compartment population PK model of aprepitant with first-order absorption and capsule-only absorption lag time after oral aprepitant (capsule or suspension) or IV fosaprepitant (dosed as aprepitant-equivalent mg) in pediatric patients aged 6 months to 19 years with CINV or PONV (Merck sponsor's final model, accepted by the FDA reviewer without refitting; FDA Pediatric Clinical Pharmacology and Pharmacometrics Review for Emend for Injection NDA 022023 S-017, Table 44). Clearances scale allometrically with body weight (power 0.75, reference 70 kg) and volumes linearly; clearance decreases with the administered aprepitant-equivalent dose ((DOSE/80)^-0.253) and is 26% lower with the reduced-EDTA IV fosaprepitant formulation (Study P029); central volume decreases with age ((AGE/8)^-0.205); the absorption rate constant is higher for the oral suspensions of Studies P134 and P148 than for the capsule; residual error is additive on the log10 concentration scale (encoded as a natural-log SD via lnorm)."
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Emend for Injection (fosaprepitant dimeglumine) NDA 022023 Supplement 017, Merck:",
    "Pediatric Clinical Pharmacology Review (Written Request / BPCA), Section 4.3",
    "Pharmacometrics Review, Section 4.3.1.4.2 Final model, Table 44 'Typical Values for the",
    "Final Population PK Model of Aprepitant/Fosaprepitant' (sponsor's Population PK and",
    "Simulation Report Table I-5), review p. 90; Reference ID 4242452; approval / decision",
    "date 2018-04-03.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/261_22023S017-fosaprepitant-clinpharm-bpca.pdf ;",
    "the same review is reprinted in the NDA 022023 S-017 approval package,",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2018/022023Orig1s017.pdf",
    sep = " "
  )
  vignette <- "FDA_2018_fosaprepitant"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(
      analyte = "aprepitant",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "aprepitant",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "aprepitant",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling normalized to 70 kg: power 0.75 (fixed) on CL and Q, power 1 (fixed) on V2 and V3 (Section 4.3.1.3 p. 87; Table 44 p. 90).",
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on central volume normalized to 8 years: (AGE / 8)^-0.205 (Table 44 p. 90). Studied range 0.5-19 years (Table 40 p. 86).",
      source_name = "Age"
    ),
    DOSE = list(
      description = "Administered aprepitant-equivalent dose per administration",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL normalized to 80 mg: (DOSE / 80)^-0.253 (Table 44 p. 90). Oral doses are mg of aprepitant; IV fosaprepitant doses are converted to aprepitant-equivalent mg with the molecular-weight ratio 534.44 / 614.4 (Section 4.3.1.3 p. 87), as confirmed by the reviewer's worked example (150 mg IV fosaprepitant in a 29.7 kg 9-year-old gives CL 2.50 L/h, p. 46). Supply the value of the dose that opened the current dosing interval, carried forward (locf).",
      source_name = "Dose"
    ),
    FORM_APREPITANT_SUSPENSION = list(
      description = "Aprepitant oral suspension (Study P134) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oral capsule, Study P097 / P148 adolescents; or IV dosing)",
      notes = "1 = oral aprepitant suspension as used in Study P134: Ka multiplied by exp(0.369) and zero absorption lag time (Table 44 p. 90). Mutually exclusive with FORM_APREPITANT_SUSPENSION_EXCIPIENTS; both 0 for an oral dose selects the capsule (Ka reference, lag 0.938 h). Has no effect on IV doses into central.",
      source_name = "Form_Ka (suspension, study 134)"
    ),
    FORM_APREPITANT_SUSPENSION_EXCIPIENTS = list(
      description = "Aprepitant oral suspension for excipients (Study P148) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oral capsule, or another formulation)",
      notes = "1 = oral aprepitant 'suspension for excipients' as used in Study P148 (PONV, children 2-12 years): Ka multiplied by exp(0.821) and zero absorption lag time (Table 44 p. 90; Section 4.3.1.3 p. 88).",
      source_name = "Form_Ka (Excipients, study 148)"
    ),
    FORM_FOSAPREPITANT_REDUCED_EDTA = list(
      description = "Reduced-EDTA IV fosaprepitant formulation (Study P029) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (original high-EDTA IV fosaprepitant of Study P134, or oral aprepitant only)",
      notes = "1 = subject received the reduced-EDTA IV fosaprepitant formulation (5.4 mg edetate disodium per 150 mg vial, the to-be-marketed formulation; Study P029); CL multiplied by exp(-0.295) (Table 44 p. 90; p. 47). Estimated from Study P029, where each subject received one IV dose; the sponsor's three-day simulations (Table 3 p. 9) reproduce only when it is set during the IV dosing day and reset to 0 for later oral days.",
      source_name = "EDTA_CL (study 029)"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Figure 19 pp. 99-100) and not retained: sex has no clinically meaningful effect on aprepitant PK (p. 45; p. 25)."
    ),
    RACE = list(
      description = "Race category",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened (Figure 20 pp. 101-102) and not retained: race has no clinically meaningful effect on aprepitant PK (p. 45; p. 25)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 315L,
    n_studies = 4L,
    age_range = "0.5-19 years",
    age_median = "1.17 / 4.08 / 9.33 / 14.5 years in the <2 / 2-<6 / 6-<12 / 12-19 year groups",
    weight_range = "6.8-104 kg",
    weight_median = "9.95 / 15.4 / 29.7 / 54.4 kg in the <2 / 2-<6 / 6-<12 / 12-19 year groups",
    sex_female_pct = 47.5,
    race_ethnicity = c(White = 79.7, Black = 3.8, Asian = 5.7, AmericanIndian = 0.6, MultiOther = 10.1),
    disease_state = "Pediatric patients receiving emetogenic chemotherapy (CINV; Studies P097, P134, P029) or at risk of postoperative nausea and vomiting (PONV; Study P148)",
    dose_range = "Oral aprepitant capsule 125/80/80 mg (P097) or 40 mg single dose (P148 adolescents); oral suspension weight-based single or 3/2/2 mg/kg doses (P134, P148); single IV fosaprepitant 115 or 150 mg (adolescents) or 0.4-5 mg/kg (children) over 15-60 min (P134, P029)",
    regions = "Multinational",
    notes = "Pooled from Studies P097, P134, P148 and P029 (Section 4.3.1.2 p. 85): concentration-time data from 316 pediatric subjects; one P029 subject (8.3 years, female) was excluded from the final data set because the dose was not adequately captured (Table 40 note, p. 86), leaving 315. Demographics (Tables 40-41, p. 86) count all 316: <2 years N = 52, 2-<6 years N = 81, 6-<12 years N = 96, 12-19 years N = 87; 150 female (47.5%). Demographics used interim P029 data."
  )

  ini({
    # Structural PK parameters -- Table 44 (p. 90), sponsor's final model
    lcl <- log(5.38); label("Systemic clearance at 70 kg, 80 mg dose, reference formulation (L/h)") # Table 44 p. 90: CL = 5.38 L/h (SE 0.363, RSE 6.7%)
    lvc <- log(47.8); label("Central volume of distribution at 70 kg and 8 years (L)") # Table 44 p. 90: V2 = 47.8 L (SE 4.94, RSE 10.3%)
    lq <- log(35.6); label("Inter-compartmental clearance at 70 kg (L/h)") # Table 44 p. 90: Q = 35.6 L/h (SE 8.52, RSE 23.9%)
    lvp <- log(37.9); label("Peripheral volume of distribution at 70 kg (L)") # Table 44 p. 90: V3 = 37.9 L (SE 4.48, RSE 11.8%)
    lka <- log(0.319); label("First-order absorption rate constant, oral capsule (1/h)") # Table 44 p. 90: Ka = 0.319 1/h (SE 0.118, RSE 37.2%)
    ltlag <- log(0.938); label("Absorption lag time, oral capsule (h)") # Table 44 p. 90: Tlag - Capsule = 0.938 h (SE 0.0272, RSE 2.9%); Tlag - Suspension = 0 fix
    lfdepot <- log(0.918); label("Relative oral bioavailability (fraction)") # Table 44 p. 90: F1 = 0.918 (SE 0.0803, RSE 8.7%)

    # Fixed allometric exponents -- Section 4.3.1.3 p. 87; Table 44 p. 90
    cov_wt_cl_q <- fixed(0.75); label("Allometric body-weight exponent on CL and Q (unitless)") # Table 44 p. 90: (WT/70)^0.75
    cov_wt_vc_vp <- fixed(1); label("Allometric body-weight exponent on V2 and V3 (unitless)") # Table 44 p. 90: (WT/70)

    # Covariate effects -- Table 44 p. 90; Section 4.3.1.3 p. 88
    cov_dose_cl <- -0.253; label("Power exponent of aprepitant-equivalent dose on CL, reference 80 mg (unitless)") # Table 44 p. 90: Dose_CL = -0.253 (SE 0.0410, RSE 16.2%)
    cov_age_vc <- -0.205; label("Power exponent of age on V2, reference 8 years (unitless)") # Table 44 p. 90: AGE_V2 = -0.205 (SE 0.0424, RSE 20.7%)
    cov_form_aprepitant_suspension_ka <- 0.369; label("Log-scale shift in Ka for the Study P134 oral suspension vs capsule (unitless)") # Table 44 p. 90: Form_Ka (suspension, study 134) = 0.369 (SE 0.374, RSE 101.3%)
    cov_form_aprepitant_suspension_excipients_ka <- 0.821; label("Log-scale shift in Ka for the Study P148 suspension for excipients vs capsule (unitless)") # Table 44 p. 90: Form_Ka (Excipients, study 148) = 0.821 (SE 0.407, RSE 49.6%)
    cov_form_fosaprepitant_reduced_edta_cl <- -0.295; label("Log-scale shift in CL for the reduced-EDTA IV fosaprepitant formulation (unitless)") # Table 44 p. 90: EDTA_CL (study 029) = -0.295 (SE 0.0645, RSE 21.9%)

    # Inter-individual variability -- Table 44 p. 90; printed estimates are omega^2
    # (footnote: IIV CV% = 100% x (omega^2)^0.5). IIV Tlag = 0 fixed is omitted.
    etalcl ~ 0.369 # Table 44 p. 90: IIV CL = 0.369 (60.7%), SE 0.0564, shrinkage 11.0%
    etalvc ~ 0.346 # Table 44 p. 90: IIV V2 = 0.346 (58.8%), SE 0.0641, shrinkage 21.4%
    etalq ~ 0.521 # Table 44 p. 90: IIV Q = 0.521 (72.2%), SE 0.257, shrinkage 64.5%
    etalvp ~ 0.380 # Table 44 p. 90: IIV V3 = 0.380 (61.6%), SE 0.0934, shrinkage 34.1%
    etalka ~ 1.07 # Table 44 p. 90: IIV Ka = 1.07 (103.6%), SE 0.231, shrinkage 50.2%
    etalfdepot ~ 0.304 # Table 44 p. 90: IIV F1 = 0.304 (55.1%), SE 0.0969, shrinkage 51.3%

    # Residual error -- Table 44 p. 90: log10(Cobs) = log10(Cpred) + Log10ResErr, SD 0.159;
    # natural-log SD = 0.159 * log(10)
    expSd <- 0.366110; label("Natural-log residual SD, from log10 SD 0.159 (unitless)") # Table 44 p. 90: Log10ResErr = 0.159 (shrinkage 17.2%); 0.159 * log(10) = 0.366110
  })

  model({
    # Capsule (both suspension indicators 0) carries the absorption lag; suspensions have none
    form_capsule <- 1 - FORM_APREPITANT_SUSPENSION - FORM_APREPITANT_SUSPENSION_EXCIPIENTS

    ka <- exp(
      lka +
        cov_form_aprepitant_suspension_ka * FORM_APREPITANT_SUSPENSION +
        cov_form_aprepitant_suspension_excipients_ka * FORM_APREPITANT_SUSPENSION_EXCIPIENTS +
        etalka
    )
    cl <- exp(lcl + cov_form_fosaprepitant_reduced_edta_cl * FORM_FOSAPREPITANT_REDUCED_EDTA + etalcl) *
      (WT / 70)^cov_wt_cl_q * (DOSE / 80)^cov_dose_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp * (AGE / 8)^cov_age_vc
    q <- exp(lq + etalq) * (WT / 70)^cov_wt_cl_q
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vc_vp
    fdepot <- exp(lfdepot + etalfdepot)
    tlag <- form_capsule * exp(ltlag)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Amounts in mg of aprepitant (IV fosaprepitant doses x 534.44 / 614.4)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot
    alag(depot) <- tlag

    # mg / L = ug/mL; x 1000 for ng/mL
    Cc <- central / vc * 1000
    Cc ~ lnorm(expSd)
  })
}
