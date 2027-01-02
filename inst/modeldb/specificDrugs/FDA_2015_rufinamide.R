FDA_2015_rufinamide <- function() {
  description <- paste(
    "Steady-state apparent-clearance population PK model for oral rufinamide",
    "(Banzel tablets and oral suspension) in patients aged 1-35 years with",
    "Lennox-Gastaut syndrome, fitted in NONMEM 7.2 by the sponsor (Eisai",
    "report CPMS-E2080-002R-v1) to pooled sparse data from studies",
    "E2080-G000-303, E2080-J081-304 and CRUF331 0022 (n = 115) and printed in",
    "the FDA Clinical Pharmacology review of sNDA 201367 Supplement 003.",
    "'Constant rate infusion' model parameterized in CL/F only: Cav,ss =",
    "(daily dose / 24) / (CL/F), no volume or absorption term. CL/F = 2.19 *",
    "(WT/18.1)^0.831 - 0.496 * (valproic acid concentration / 96), the",
    "valproic acid term additive in L/h. Exponential IIV on CL/F; additive",
    "residual error in ug/mL."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER). NDA 201367 (Banzel, rufinamide oral suspension; Eisai",
    "Inc.), sNDA 201367 (0041) Supplement 003 (pediatric efficacy supplement,",
    "patients 1 to < 4 years; original approval NDA 201367 ORIG-1 dated",
    "2011-03-03 in Drugs@FDA). Clinical Pharmacology Review, reviewer Michael",
    "Bewernitz, team leaders Angela (Yuxin) Men and Kevin Krudys, signed",
    "2015-01-29 to 2015-02-03 (Reference ID 3694387): Table 8 (review p. 29),",
    "CL/F and Cavss equations (pp. 25 and 38), population table (p. 37).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/201367",
    "rufinamide clinpharm bpca.pdf. The same population PK analysis is",
    "summarised in: Arzimanoglou A, Ferreira JA, Satlin A, Mendes S, Williams",
    "B, Critchley D, Schuck E, Hussein Z, Kumar D, Dhadda S, Bibbiani F.",
    "Safety and pharmacokinetic profile of rufinamide in pediatric patients",
    "aged less than 4 years with Lennox-Gastaut syndrome: an interim analysis",
    "from a multicenter, randomized, active-controlled, open-label study.",
    "Eur J Paediatr Neurol. 2016;20(3):393-402. doi:10.1016/j.ejpn.2015.12.015."
  )
  vignette <- "FDA_2015_rufinamide"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    DOSE_RUFINAMIDE_MGD = list(
      description = "Total daily oral rufinamide dose (the drug whose concentration is modelled), given as two equal doses 12 h apart.",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Input rate of the constant-rate infusion model, R0 = DOSE_RUFINAMIDE_MGD / 24 (mg/h),",
        "so Cc = R0 / CL/F. The review prints Cavss = (Amt/12) / (CL/F) 'where 2 x Amt is",
        "equal to total daily dose' (pp. 25 and 38), which is the same quantity. Observed",
        "range 160-4400 mg/day, median 1000 (review p. 37). Total daily dose (DDOS) was",
        "tested on CL/F and removed at backward deletion (p. 29). Must be strictly positive."
      ),
      source_name = "2 x Amt (DDOS)"
    ),
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power function on the basal CL/F term, (WT/18.1)^0.831; 18.1 kg is the median weight of the analysis data set (Table 8 footnote; range 7-138.5 kg, p. 37).",
      source_name = "WGT"
    ),
    CONC_VALPROICACID_UGML = list(
      description = paste(
        "Plasma concentration of concomitant valproic acid, measured in the same",
        "patients and supplied as data; 0 for patients not taking valproic acid."
      ),
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Set to 0 for patients not taking valproic acid, which removes the term.",
        "Enters CL/F as an additive linear term in L/h, -0.496 * (CONC_VALPROICACID_UGML / 96);",
        "96 is the median valproic acid concentration (equation, pp. 25 and 38; Table 8",
        "footnote prints 96.1). The review labels these concentrations ng/mL (Table 8",
        "footnote; Section 2.4.1.1 medians 81 and maximum 160; Figure 9 axis), but its own",
        "valproic acid assay table (Table 4, p. 18: LLOQ 1 ug/mL, calibration 1-200 ug/mL,",
        "QC 3/78/156 ug/mL) and the clinical range of valproic acid (about 50-100 ug/mL)",
        "show the numbers are ug/mL; the ng/mL label is a misprint. Only the ratio to 96",
        "enters the model, so supply the column on the scale of the assay (ug/mL).",
        "Single-paper column defined by this entry; the maximum in study 303 was 160."
      ),
      source_name = "CVPAC"
    )
  )

  covariatesDataExcluded <- list(
    CONMED_CBZ = list(
      description = "Concomitant carbamazepine indicator; 1 = co-administered.",
      units = "(binary)",
      type = "binary",
      notes = "Significant in univariate forward addition, removed at backward deletion (p < 0.001) from the full model (review pp. 25 and 29); no estimate printed."
    ),
    CONMED_PHT = list(
      description = "Concomitant phenytoin indicator; 1 = co-administered.",
      units = "(binary)",
      type = "binary",
      notes = "Significant in univariate forward addition, removed at backward deletion from the full model (review pp. 25 and 29); no estimate printed."
    ),
    AGE = list(
      description = "Age.",
      units = "years",
      type = "continuous",
      notes = "Tested as continuous and categorical (1 to < 4 vs >= 4 years); not significant once body weight was in the model (review pp. 13 and 38)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 115L,
    n_studies = 3L,
    age_range = "1-35 years",
    age_median = "11 years (mean 12.6, SD 8.8)",
    weight_range = "7-138.5 kg",
    weight_median = "18.1 kg (mean 28.8, SD 23.2)",
    sex_female_pct = 40.9,
    race_ethnicity = c(Caucasian = 65.2, `Non-Caucasian` = 34.8),
    disease_state = "Lennox-Gastaut syndrome with inadequately controlled seizures, on 1-3 concomitant antiepileptic drugs.",
    dose_range = "Oral rufinamide twice daily; titrated to 45 mg/kg/day in children (study 303 ages 1 to < 4 years, suspension) and to weight-banded 1000-3200 mg/day in studies 304 and CRUF331 0022; observed 160-4400 mg/day, median 1000 mg/day.",
    regions = "Study 304 in Japan; study 303 and CRUF331 0022 multicentre.",
    age_groups = "1 to < 4 years: 24; >= 4 years: 91 (4-12 years: 40, 13-18 years: 21, 19-35 years: 30).",
    notes = "Review p. 37 population table and p. 8 (age-group counts). Sparse steady-state samples: study 303 n = 24 (weeks 2-24), study 304 n = 26 (days 28, 56, 84), CRUF331 0022 n = 65 (days 28 and 84)."
  )

  ini({
    lcl <- log(2.19); label("Basal CL/F at 18.1 kg without valproic acid (L/h)") # Table 8 'Basal CL/F in L/h' 2.19 (RSE 5.75%)
    cov_wt_cl <- 0.831; label("Power exponent on (WT/18.1) for basal CL/F (unitless)") # Table 8 'Exponent of weight effect on CL/F' 0.831 (RSE 7.77%)
    cov_valproicacid_cl <- -0.496; label("Additive change in CL/F per unit CONC_VALPROICACID_UGML/96 (L/h)") # Table 8 'Slope for effect of valproic acid on CL/F' -0.496 (RSE 21.4%)

    etalcl ~ log(1 + 0.333^2) # Table 8 'Inter-individual variability (%CV), CL/F' 33.3

    addSd <- 4.31; label("Additive residual error (ug/mL)") # Table 8 'Residual variability (ug/mL, SD), Additive (SD)' 4.31
  })

  model({
    # Review pp. 25, 29 and 38: CL/F = THETA_CL * (WGT/18.1)^THETA_WGT + THETA_CVPAC * (CVPAC/96).
    # The valproic acid term is additive in L/h, not a fractional change.
    tvcl <- exp(lcl) * (WT / 18.1)^cov_wt_cl +
      cov_valproicacid_cl * (CONC_VALPROICACID_UGML / 96)
    cl <- tvcl * exp(etalcl)

    # Constant-rate-infusion steady state: Cav,ss = (Amt/12) / (CL/F) with
    # 2 x Amt = total daily dose, i.e. (daily dose / 24) / CL/F; mg/L = ug/mL.
    Cc <- (DOSE_RUFINAMIDE_MGD / 24) / cl
    Cc ~ add(addSd)
  })
}
