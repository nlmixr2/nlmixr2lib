# Every compartment an article doses must be in its model's `dosing`.
#
# The articles are the only place most models are dosed, so a dose target
# they use but `dosing` leaves out is invisible to the solve probe and the
# dead-state check, and to anyone reading the registry. helper-articleDoses.R
# reads the dose records from each article's code.

# Doses that set or displace a state rather than give a drug, tracer or
# challenge: an endogenous state displaced to check a model's feedback or
# attractor, or an effect-site or exposure state set to a starting value.
# These are not dose targets, so they stay out of `dosing`.
articleStateDoses <- rbind(
  data.frame(
    model = "Bienert_2020_propofol_fentanyl",
    state = c("effect", "effect_fentanyl"),
    reason = "sets each effect-site concentration to its plasma target at the start of the clamped infusion"
  ),
  data.frame(
    model = "Dai_2021_covid19_qsp",
    state = c("dAT1", "dAT2"),
    reason = "a bolus that sets the damaged AT1 and AT2 cell counts to scenario U3's value at infection"
  ),
  data.frame(
    model = "Schirm_2020_erythropoiesis_iron",
    state = c(
      "CRET",
      "CERYrnd",
      paste0("CERYage", 1:10),
      "CFeRET",
      "CFeERYrnd",
      paste0("CFeERYage", 1:10)
    ),
    reason = paste(
      "signed boluses that remove ~10% of each circulating red-cell state (and the iron it carries)",
      "to model a blood donation / phlebotomy (Kiss; Figure 4)"
    )
  ),
  data.frame(
    model = "Decrane_2023_oxyfluorfen_rat",
    state = "t4_serum",
    reason = "a signed bolus that displaces serum T4 from its baseline"
  ),
  data.frame(
    model = "Fornari_2020_azd5153_rat_stable",
    state = "circ",
    reason = "a signed bolus that starts circulating platelets at 20% of baseline (Fornari 2020 Figure 2)"
  ),
  data.frame(
    model = "Ousey_2026_plozasiran",
    state = c("apoc3", "tg"),
    reason = "one baseline's worth added, to check the biomarker returns to baseline"
  ),
  data.frame(
    model = "Snelder_2013_cardiovascular_rat",
    state = "co",
    reason = "a signed bolus that displaces cardiac output from its baseline"
  ),
  data.frame(
    model = "Snelder_2014_cardiovascular_rat",
    state = c("hr", "svt", "tpr"),
    reason = "a bolus that displaces heart rate, stroke volume or total peripheral resistance from its baseline"
  ),
  data.frame(
    model = "Tetschke_2018_erythropoiesis",
    state = "thb",
    reason = "a negative bolus: the hemoglobin a blood donation removes"
  ),
  data.frame(
    model = "Thorsted_2019_endotoxin",
    state = c("il6", "tnf"),
    reason = "a bolus that doubles the cytokine at baseline"
  ),
  data.frame(
    model = c("Vogiatzi_2023_testosteroneEnanthate_im", "Vogiatzi_2023_testosteroneEnanthate_sc"),
    state = "central",
    reason = paste(
      "a bolus that starts central testosterone at the subject's predose value,",
      "as in the adult fits (Supplemental Figures 7-8)"
    )
  ),
  data.frame(
    model = "Wang_2023_zoledronicAcid_mbma",
    state = "BMD_LS",
    reason = "a signed bolus that displaces bone mineral density from its baseline"
  ),
  data.frame(
    model = "Watson_2019_fexinidazole",
    state = "auc_log_central",
    reason = "a bolus that sets the AUlogC exposure integral directly, to trace the exposure-response sigmoids"
  ),
  data.frame(
    model = "Yin_2024_soticlestat",
    state = "hc24",
    reason = "a signed bolus that displaces 24S-hydroxycholesterol from its baseline"
  ),
  data.frame(
    model = "Zhang_2025_epoetinAlfa_erythroferrone_cia_rat",
    state = "erythrocytes",
    reason = "a transfusion or phlebotomy analogue that displaces the red-cell pool"
  ),
  data.frame(
    model = "Qiu_2019_PF06751979",
    state = c("abeta40_csf", "abeta42_csf"),
    reason = paste(
      "a unit bolus (`amt = 1`) into each CSF amyloid-beta state with the drug",
      "concentration covariate held at zero, which probes the turnover of the",
      "biomarker rather than giving anything"
    )
  ),
  data.frame(
    model = "LamsfusCalle_2024_malaria_hrp2",
    state = "peripheral1",
    reason = paste(
      "the second `et()` seeds `peripheral1` at `c0 * k12_p / k21_p`, the",
      "pseudo-equilibrium amount for the central dose it follows, so the record",
      "sets an initial condition rather than administering a dose"
    )
  ),
  data.frame(
    model = "Yarnvitayalert_2025_andrographolide_adaptive_qsp",
    state = c("eclipse", "infected", "immune"),
    reason = paste(
      "the steady-state check seeds each state with its analytic equilibrium",
      "(`scale * c(I1_star, I2_star, F_star)`) at t = 0, because the model's own",
      "initial conditions set all three to zero; the boluses establish an initial",
      "condition rather than administering anything"
    )
  ),
  data.frame(
    model = "Albrecht_2022_dabrafenib_qsp",
    state = "cyp3a4_unbound",
    reason = paste(
      "the enzyme-feedback check displaces the endogenous free CYP3A4 pool at t = 0",
      "and follows its return to baseline; no drug is given"
    )
  ),
  data.frame(
    model = "Poels_2021_dacomitinib_osimertinib",
    state = c("central", "central_osimertinib"),
    reason = paste(
      "`constant_conc_growth()` sets each plasma amount to a chosen concentration with",
      "elimination switched off, to read the growth rate at that concentration;",
      "both drugs are oral"
    )
  ),
  data.frame(
    model = "Reeves_2021_hiv",
    state = "target",
    reason = paste(
      "the virus-free recovery check displaces the target-cell pool to 0.5 and 2 times",
      "its baseline"
    )
  )
)

# Doses the reader credits to a registry model that the article solves with
# another model. Each record is named so the entry can be checked by hand.
articleMiscreditedDoses <- rbind(
  data.frame(
    model = c("Ahlberg_2019_MAB04_mouse", "Ahlberg_2019_MAB04_mouse_mm"),
    state = "central",
    reason = paste(
      "`monkey_events` and `human_events` dose `central` of Ahlberg_2019_spesolimab_dedrick",
      "and Ahlberg_2019_spesolimab (`rxSolve(uis[[...]], ...)`); the reader credits them",
      "through `uis`, which holds every Ahlberg 2019 model. The mouse doses go into `depot`"
    )
  ),
  data.frame(
    model = "Aoki_2024_intratarget_microdosing_pbpk",
    state = "target",
    reason = paste(
      "`ev_auth` in the xcheck chunk doses state 9 (`cmt = 9L`, the free receptor",
      "X_FreeR) of the inline `authors` model, inside a loop that also solves the",
      "packaged model; the packaged model sets `target(0) <- rtot` instead"
    )
  ),
  data.frame(
    model = "Dolder_2017_lysergide",
    state = "central",
    reason = paste(
      "`make_events(\"central\")` in the iv-check chunk is solved only with",
      "`solve_model(\"Dolder_2017_lysergide_anydrugeffect\", ...)`; the reader credits it",
      "through `solve_model()`, which reads `mods`, the list of both Dolder 2017 models"
    )
  ),
  data.frame(
    model = "Galileya_2023_isoniazid",
    state = "depot",
    reason = paste(
      "`cmt = dose_cmt[[drug]]` in the steady-state and single-dose tables looks up",
      "`dose_cmt <- c(Rifampicin = \"depot\", Isoniazid = \"transit1\", Pyrazinamide = \"depot\")`;",
      "the reader credits every literal of the vector to each model in `models`.",
      "Isoniazid is dosed only into `transit1`; the `depot` doses go to the rifampicin",
      "and pyrazinamide models"
    )
  ),
  data.frame(
    model = "JimenezToro_2020_ampicillin_mouse",
    state = "central",
    reason = paste(
      "`human_ev()` in the human chunk doses `central` of the registry model",
      "Soto_2014_ampicillin_sulbactam (the paper's human simulation); the mouse",
      "model is dosed only into `depot`"
    )
  ),
  data.frame(
    model = "Maskawa_2025_vancomycin_mouse_firstorder",
    state = "cecum",
    reason = paste(
      "`ev_vpc1 <- make_vpc_events(\"cecum\", -2)` is solved with `mod1` (the",
      "zero-order model) and `ev_vpc2` (stomach) with `mod2`, but both solves are",
      "in one `vpc <- bind_rows(...)` statement, which refers to both models"
    )
  ),
  data.frame(
    model = c("Mo_2014_az968_mouse", "Mo_2014_az968_simeoni_mouse", "Mo_2014_azd1208_mouse"),
    state = "central",
    reason = paste(
      "`ev_pac` (Figure 7) and the pknca chunk's `rxode2::et(amt = 30, time = 0, cmt =",
      "\"central\")` are paclitaxel IV doses solved with `pac <- ui$Mo_2014_paclitaxel_mouse`;",
      "the reader credits them through `ui`, which holds every Mo 2014 model"
    )
  ),
  data.frame(
    model = c(
      "Arikci_2025_lysergide_base_solution",
      "Arikci_2025_lysergide_tartrate_solution",
      "Arikci_2025_lysergide_base_rdt"
    ),
    state = "central",
    reason = paste(
      "`make_events()` doses `central` only in its `i == 4` branch, which is the",
      "`Arikci_2025_lysergide_tartrate_iv` formulation; the three oral models take",
      "the `else` branch and are dosed into `depot`"
    )
  ),
  data.frame(
    model = "Camargo_2025_linalool_oral",
    state = "central",
    reason = paste(
      "`solve_typical(mod_iv, 50, \"central\", ...)` doses `Camargo_2025_linalool_iv`;",
      "the oral model is dosed by `solve_typical(mod_po, 100, \"depot\", ...)`"
    )
  ),
  data.frame(
    model = c(
      "Choi_2020_ck41016_rat_eyedrop_low",
      "Choi_2020_ck41016_rat_eyedrop_high",
      "Choi_2020_ck41016_rabbit_eyedrop"
    ),
    state = "central",
    reason = paste(
      "the dose compartment is `cmt0 <- if (row$route == \"IV\") \"central\" else",
      "\"depot\"`, so the eyedrop rows are dosed into `depot` and `central` carries",
      "only their observation grid"
    )
  ),
  data.frame(
    model = "Dean_2025_pfhxs_human",
    state = "central",
    reason = paste(
      "`sim_iv_one()` doses `central` for the three cyno models and",
      "`run_podhed_sim()` for the PFOS and PFOA human models; the PFHxS human model",
      "appears only in the NCA chunk, which doses `depot`. The reader credits the IV",
      "dose through `ui_list`, which holds every Dean 2025 model"
    )
  ),
  data.frame(
    model = "Diez_2024_menbutone_cattle_im",
    state = "central",
    reason = paste(
      "`ev_iv` doses `central` and is solved with `mod_iv`",
      "(`Diez_2024_menbutone_cattle_iv`); `ev_im` doses `depot` and carries",
      "`central` only as its observation grid"
    )
  ),
  data.frame(
    model = c(
      "Gutierrez_2012_doxycycline_dog_oral",
      "Gutierrez_2012_doxycycline_dog_sc"
    ),
    state = "central",
    reason = paste(
      "`sim_route(mod_iv, \"central\", \"IV\")` doses",
      "`Gutierrez_2012_doxycycline_dog_iv`; the oral and SC models are dosed by",
      "`sim_route(mod_po, \"depot\", \"PO\")` and `sim_route(mod_sc, \"depot\", \"SC\")`"
    )
  ),
  data.frame(
    model = "Lee_2020_cefquinome_foal_im",
    state = "central",
    reason = paste(
      "`iv_events` doses `central` and is solved with `iv_mod`",
      "(`Lee_2020_cefquinome_foal_iv`); `im_events` doses `depot` and observes",
      "`central`"
    )
  ),
  data.frame(
    model = "Rossouw_2026_pyrazinamide",
    state = "depot",
    reason = paste(
      "`depot` is only the `dose_cmt` default of `typical_last_interval()` and",
      "`solve_drug()`; every pyrazinamide call overrides it with",
      "`dose_cmt = \"transit1\"`, which the model declares"
    )
  ),
  data.frame(
    model = c(
      "Schertz_2018_fumonisinB1_pig_oral",
      "Schertz_2018_fumonisinB1_pig_oral_total"
    ),
    state = "central",
    reason = paste(
      "`ev_iv <- make_ev(dose_iv, \"central\", grid_iv, 1L)` is solved with the four",
      "`_iv` models; both oral models are solved with `ev_po`, which doses `depot`.",
      "The reader credits the IV dose through `mods`, which holds every Schertz 2018",
      "model"
    )
  ),
  data.frame(
    model = "Schneider_2019_bevacizumab_pemetrexed_cisplatin_mouse",
    state = c("central_bevacizumab", "central_cisplatin", "central_pemetrexed"),
    reason = paste(
      "the mouse and human PK loops build their dose row with the same",
      "`data.frame(..., cmt = d$cmt)` expression; the `central_<drug>` values come",
      "from `human_pk_specs` and are solved with `ui_human`, while the mouse loop",
      "doses the `depot_<drug>` states of `mouse_pk_specs`"
    )
  ),
  data.frame(
    model = "Stevens_2009_acetaminophen_rat_intranasal",
    state = "central",
    reason = paste(
      "`make_events(n, \"central\", 0.5 / 60)` builds `ev_iv1` and `ev_iv100`, both",
      "solved with `mod_iv`; the intranasal model is solved with `ev_in1` and",
      "`ev_in100`, which dose `depot`"
    )
  ),
  data.frame(
    model = c(
      "Zhao_2017_interferonAlfa_chicken_im",
      "Zhao_2017_interferonAlfa_chicken_sc"
    ),
    state = "central",
    reason = paste(
      "`ev_iv` doses `central` and is solved with `mod_iv`; `ev_im` and `ev_sc`",
      "dose `depot` and carry `central` only as their observation grid"
    )
  ),
  data.frame(
    model = "Burgert_2021_artefenomel",
    state = "central",
    reason = paste(
      "the generic `sim_typ(mod, dose, cmt, rate, drug)` helper (and `nca_sim`,",
      "`pk_arm`) dose `cmt = \"central\"` only on the `sim_typ(mmv, ...)` calls, the",
      "zero-order MMV390048 model; the reader credits the literal to the first model",
      "the article reads. Artefenomel is dosed only into `depot`"
    )
  ),
  data.frame(
    model = c(
      "Aulin_2022_ciprofloxacin_pbpk",
      "Aulin_2022_ciprofloxacin_qspr_pbpk",
      "Aulin_2022_grepafloxacin_pbpk",
      "Aulin_2022_grepafloxacin_qspr_pbpk"
    ),
    state = "blood",
    reason = paste(
      "`ev_levo` infuses into `blood` and is solved only with the levofloxacin models",
      "(`run_three_variants(\"Levofloxacin\", ...)`); `ev_cipro` and `ev_grepa` dose `depot`"
    )
  ),
  data.frame(
    model = "Goyal_2022_eCD4Ig_aav",
    state = "vaav",
    reason = paste(
      "`solve_typical()` doses state 1 only when given `doses`, which the calls for the",
      "`pkada` and `shiv` models pass and the `aav` call does not; the vector dose is the",
      "initial condition of `vaav`"
    )
  ),
  data.frame(
    model = "Lee_2022_IDP73152_human_pbpk",
    state = "venous",
    reason = paste(
      "the `arms` table doses `venous` for the rat, mouse and dog models only; both human",
      "arms dose `stomach`"
    )
  ),
  data.frame(
    model = "Noorlander_2022_tetrodotoxin_human_pbpk",
    state = "a_blood",
    reason = paste(
      "`ev_rat` holds the only `a_blood` dose and is solved with the rat model; `ev_human`",
      "doses `stomach`"
    )
  ),
  data.frame(
    model = "Usach_2022_nortriptyline_rat_transdermal",
    state = "central",
    reason = paste(
      "`ev_iv` doses `central` and is solved with `mod_iv`; `ev_td` doses the transdermal",
      "`depot` and observes `central`"
    )
  ),
  data.frame(
    model = "Zhou_2022_danofloxacin_piglet_im",
    state = "central",
    reason = paste(
      "`ev_iv` doses `central` and is solved with `ui_iv`; `ev_im` doses `depot` and",
      "observes `central`"
    )
  ),
  data.frame(
    model = c("Levitt_2007_isoflurane_pbpk", "Levitt_2007_sevoflurane_pbpk", "Levitt_2007_desflurane_pbpk"),
    state = "venous",
    reason = paste(
      "the 2-min `venous` infusion is given to `mods$cannabinol` and `mods$cannabidiol`",
      "only; the reader credits it through `mods`, which holds every Levitt 2007 model.",
      "The three inhaled anaesthetics take an inspired concentration and no dose"
    )
  ),
  data.frame(
    model = "Stein_2017_omalizumab_tmdd",
    state = "central",
    reason = paste(
      "the `central` doses are the `bevacizumab` and `siltuximab` members of the event",
      "lists, solved with `m[[x]]` by name; omalizumab is given subcutaneously into `depot`"
    )
  )
)

# Records whose dose rows the reader cannot tell from their observation rows,
# so an observed state of the article's model reads as dosed. Each record is
# named so the entry can be checked by hand.
articleUnpairedDoses <- rbind(
  data.frame(
    model = "Morris_2011_telapristone",
    state = c("central", "central_cdb4453"),
    reason = paste(
      "the steady-state events copy `one_subject$cmt` and `one_subject$evid` into a",
      "multi-subject table; only the `depot` rows of `one_subject` have evid 1, and",
      "`central` / `central_cdb4453` are its observation rows"
    )
  ),
  data.frame(
    model = "Fors_2020_rifampicin_isoniazid_pyrazinamide_ethambutol_qsp",
    state = c("central_rif", "central_inh", "central_pza", "central_emb"),
    reason = paste(
      "`build_sd_ev()` takes the dose and observation compartments as arguments",
      "(`a$cmt_d`, `a$cmt_o`); each dose goes into its `depot_*` and each `central_*` is",
      "the observation compartment"
    )
  )
)

# Models whose `vignette` names an article that does not exist, each with the
# reason. There are none: a model without an article has an NA `vignette` and
# is listed in models-without-article.csv.
articleMissingArticles <- data.frame(model = character(0), reason = character(0))

# Dose records whose compartment the reader misreads as a name that is no
# model's state: their dose rows cannot be told from their observation rows,
# or their `cmt` is an expression whose string literals are not compartments.
# Each article doses only model states.
articleUnpairedRecords <- data.frame(
  article = "Takita_2020_enterocyteTurnover_qsp",
  cmt = c("^cDR", "cR"),
  reason = paste(
    "`to_matlab_events()` builds evid-5 resets for the inline MATLAB-translation",
    "model `mod_matlab` with `sub(\"^cDR\", \"cR\", r_resets$cmt)`; the reader takes the",
    "pattern and the replacement as compartment names"
  )
)

# Writes R code into a one-chunk article and reads its doses.
.dosesOfCode <- function(code, models = "M") {
  rmd <- tempfile(fileext = ".Rmd")
  on.exit(unlink(rmd))
  writeLines(c("```{r}", code, "```"), rmd)
  d <- articleDoseCmts(rmd, models)
  d[order(d$model, d$cmt), c("model", "cmt", "owner")]
}

.doseCmtsOfCode <- function(code) {
  sort(unique(.dosesOfCode(code)$cmt))
}

test_that("a dose record is read from its evid and amt", {
  expect_identical(.doseCmtsOfCode('ev <- rxode2::et(amt = 100, cmt = "depot")'), "depot")
  expect_identical(.doseCmtsOfCode('ev <- rxode2::et(dose = 100, cmt = "central")'), "central")
  # Observations, zero or NA amounts and evid 5 resets are not doses.
  expect_identical(.doseCmtsOfCode('ev <- rxode2::et(time = 1:3, cmt = "central")'), character(0))
  expect_identical(.doseCmtsOfCode('ev <- rxode2::et(amt = 0, evid = 1, cmt = "depot2")'), character(0))
  expect_identical(.doseCmtsOfCode('ev <- data.frame(time = 1, amt = NA_real_, cmt = "Cc")'), character(0))
  expect_identical(.doseCmtsOfCode('ev <- data.frame(time = 1, evid = 5L, amt = 0, cmt = "cyp")'), character(0))
  expect_identical(.doseCmtsOfCode('ev <- data.frame(time = 1, evid = 4L, amt = 10, cmt = "depot")'), "depot")
  expect_identical(.doseCmtsOfCode("ev <- rxode2::et(amt = 10, cmt = 2L)"), "#2")
})

test_that("only the dose rows of a vector record count", {
  expect_identical(
    .doseCmtsOfCode(
      c(
        "ev <- data.frame(time = c(0, t), evid = c(1L, rep(0L, n)),",
        '  amt = c(d, rep(NA_real_, n)), cmt = c("depot", rep("central", n)))'
      )
    ),
    "depot"
  )
  expect_identical(
    .doseCmtsOfCode(
      c(
        "ev <- mutate(g, amt = ifelse(time == 0, 120, NA_real_), evid = ifelse(time == 0, 1L, 0L),",
        '  cmt = ifelse(time == 0, "depot", "central"))'
      )
    ),
    "depot"
  )
  expect_identical(
    .doseCmtsOfCode(
      c(
        "ev <- data.frame(amt = c(160, 160, 160, rep(NA_real_, n)), evid = c(1L, 1L, 1L, rep(0L, n)),",
        '  cmt = c(rep("depot", 3), rep("central", n)))'
      )
    ),
    "depot"
  )
  expect_identical(
    .doseCmtsOfCode(
      c(
        "ev <- data.frame(amt = rep(c(a, rep(NA_real_, n)), k), evid = rep(c(1L, rep(0L, n)), k),",
        '  cmt = rep(c("central", rep("Cc", n)), k))'
      )
    ),
    "central"
  )
  # Dose rows first, observation rows split differently between columns.
  expect_identical(
    .doseCmtsOfCode(
      c(
        "ev <- data.frame(amt = c(5, rep(NA_real_, 2 * n)), evid = c(1L, rep(0L, 2 * n)),",
        '  cmt = c("depot", rep(a, n), rep(b, n)))'
      )
    ),
    "depot"
  )
  # An optional element present in every column.
  expect_identical(
    .doseCmtsOfCode(
      c(
        "ev <- tibble(evid = c(if (gj) 5L else integer(0), 1L, rep(0L, n)),",
        "  amt = c(if (gj) 0 else numeric(0), 50, rep(NA_real_, n)),",
        '  cmt = c(if (gj) "cyp3a4" else character(0), "depot", rep("central", n)))'
      )
    ),
    "depot"
  )
  expect_identical(
    .doseCmtsOfCode('ev <- tibble::tribble(~time, ~amt, ~evid, ~cmt, 0, 0.5, 1L, "depot", 12, NA, 0L, "central")'),
    "depot"
  )
})

test_that("a compartment is read through pipes, variables and helper functions", {
  expect_identical(
    .doseCmtsOfCode('ev <- tidyr::crossing(cmt = c("depot", "depot2")) |> dplyr::mutate(time = 0, amt = d, evid = 1L)'),
    c("depot", "depot2")
  )
  expect_identical(.doseCmtsOfCode('ev <- d %>% dplyr::mutate(amt = d, evid = 1L, cmt = "depot")'), "depot")
  # An event table's own `cmt` without `amt` is an observation, not the
  # compartment of an `amt` added downstream.
  expect_identical(
    .doseCmtsOfCode(
      c(
        'ev <- as.data.frame(rxode2::et(rxode2::et(amt = 1, cmt = "stomach"), 1:2, cmt = "venous")) |>',
        "  dplyr::mutate(amt = amt * d)"
      )
    ),
    "stomach"
  )
  expect_identical(
    .doseCmtsOfCode(c('route_cmt <- if (iv) "venous" else "stomach"', "ev <- rxode2::et(amt = 1, cmt = route_cmt)")),
    c("stomach", "venous")
  )
  expect_identical(
    .doseCmtsOfCode(c("slot <- ifelse(iv == 1, 6L, 1L)", "ev <- data.frame(amt = 1, evid = 1L, cmt = slot)")),
    c("#1", "#6")
  )
  expect_identical(
    .doseCmtsOfCode(c(
      'arms <- tibble::tribble(~arm, ~cmt, "iv", "central", "im", "depot")',
      "row <- arms[i, ]",
      "ev <- data.frame(amt = 1, evid = 1L, cmt = row$cmt)"
    )),
    # Every string of the table; those that are not states of the model are
    # dropped when the doses are checked.
    c("central", "depot", "im", "iv")
  )
  expect_identical(.doseCmtsOfCode('ev <- data.frame(time = 0, amt = 5); ev$cmt <- "depot2"'), "depot2")
  # A subscript names no compartment; the vector it subsets does.
  expect_identical(.doseCmtsOfCode('ev <- rxode2::et(amt = 1, cmt = d["cmt"])'), character(0))
  expect_identical(
    .doseCmtsOfCode('ev <- rxode2::et(amt = 1, cmt = c("depot", "central")[[k]])'),
    c("central", "depot")
  )
  expect_identical(
    .doseCmtsOfCode(c(
      "run <- function(mod, amt, cmt) rxode2::rxSolve(mod, rxode2::et(amt = amt, cmt = cmt))",
      'a <- run(m, 1, cmt = "depot_ip")',
      'b <- run(m, 1, "central")'
    )),
    c("central", "depot_ip")
  )
})

test_that("every call is visited, through a `:::` prefix, a default argument and an invoked function", {
  expect_identical(.doseCmtsOfCode('ev <- rxode2:::et(dose = 1, cmt = "central")'), "central")
  expect_identical(.doseCmtsOfCode('mk <- function(ev = rxode2::et(amt = 1, cmt = "depot")) ev'), "depot")
  expect_identical(.doseCmtsOfCode('ev <- (function() rxode2::et(amt = 1, cmt = "depot2"))()'), "depot2")
  # A `{` block inside a call is assembled column by column at any depth.
  expect_identical(
    .doseCmtsOfCode("ev <- lapply(1:2, function(i) { d <- data.frame(time = i, amt = 1); d$cmt <- 'depot'; d })"),
    "depot"
  )
})

test_that("an article is read as knitr runs it: R chunks that are evaluated, in order", {
  rmd <- tempfile(fileext = ".Rmd")
  on.exit(unlink(rmd))
  writeLines(
    c(
      "```{r, eval = FALSE}",
      'a <- rxode2::et(amt = 1, cmt = "off_header")',
      "```",
      "```{r}",
      "#| eval: false",
      'b <- rxode2::et(amt = 1, cmt = "off_option")',
      "```",
      "```{python}",
      'c = et(amt = 1, cmt = "python")',
      "```",
      "````markdown",
      "```{r}",
      'd <- rxode2::et(amt = 1, cmt = "shown_not_run")',
      "```",
      "````",
      "```{r}",
      'route <- "depot"',
      "```",
      "```{r}",
      "e <- rxode2::et(amt = 1, cmt = route)",
      "```"
    ),
    rmd
  )
  d <- articleDoseCmts(rmd, "M")
  # A variable assigned in one chunk names the compartment in a later one.
  expect_identical(d$cmt, "depot")
  expect_identical(d$via, "variable")
  expect_length(attr(d, "unreadable"), 0L)
})

test_that("a chunk the reader cannot take at face value is reported with the doses it does read", {
  rmd <- tempfile(fileext = ".Rmd")
  on.exit(unlink(rmd))
  writeLines(
    c(
      "```{r}",
      'a <- rxode2::et(amt = 1, cmt = "depot")',
      "```",
      "",
      "```{r}",
      "b <- (",
      "```"
    ),
    rmd
  )
  d <- articleDoseCmts(rmd, "M")
  expect_identical(d$cmt, "depot")
  expect_identical(attr(d, "unreadable"), c("does not parse" = 5L))

  articleDir <- file.path(tempfile(), "articles")
  dir.create(articleDir, recursive = TRUE)
  on.exit(unlink(dirname(articleDir), recursive = TRUE), add = TRUE)
  writeLines(c("```{r}", "x <- 1", "```", "", "```{r}", "b <- (", "```"), file.path(articleDir, "Broken.Rmd"))
  writeLines(c("```{r}", "x <- 1", "```"), file.path(articleDir, "Fine.Rmd"))
  db <- data.frame(name = c("A", "B"), vignette = c("Broken", "Fine"), dosing = NA_character_)
  res <- articleDoseGaps(articleDir, db, data.frame(model = character(0), state = character(0)))
  expect_identical(res$unreadable$article, "Broken")
  expect_identical(res$unreadable$line, 5L)
  expect_identical(res$unreadable$reason, "does not parse")
})

test_that("each dose is credited to the model it is solved with", {
  d <- .dosesOfCode(
    c(
      'm1 <- readModelDb("A")',
      'm2 <- readModelDb("B")',
      'ev <- rxode2::et(amt = 1, cmt = "depot")',
      "s <- rxode2::rxSolve(m2, ev)",
      's1 <- rxode2::rxSolve(m1, rxode2::et(amt = 1, cmt = "central"))',
      'ev2 <- rxode2::et(amt = 1, cmt = "depot2")'
    ),
    models = c("A", "B")
  )
  expect_identical(d$model, c("A", "A", "B"))
  expect_identical(d$cmt, c("central", "depot2", "depot"))
  expect_identical(d$owner, c("referenced", "recent", "used"))
  # Before any model is named, a dose is credited to every model.
  d <- .dosesOfCode('ev <- rxode2::et(amt = 1, cmt = "depot")', models = c("A", "B"))
  expect_identical(d$model, c("A", "B"))
  expect_identical(d$owner, c("all", "all"))
  # A dose solved with a model the article defines itself is credited to none,
  # even when its parameters come from a registry model.
  d <- .dosesOfCode(
    c(
      'm1 <- readModelDb("A")',
      "th <- m1$theta",
      "ref <- rxode2::rxode2({ ntr <- 1; d/dt(depot_brain) <- -depot_brain })",
      'ev <- rxode2::et(amt = 1, cmt = "depot_brain")',
      "r <- rxode2::rxSolve(ref, params = th, events = ev)"
    ),
    models = "A"
  )
  expect_identical(nrow(d), 0L)
})

test_that("a model referred to in the head of a call, `readModelDb(\"A\")()`, is a reference", {
  d <- .dosesOfCode(
    c(
      'mB <- readModelDb("B")()',
      'mA <- readModelDb("A")()',
      's <- rxode2::rxSolve(mA, rxode2::et(amt = 1, cmt = "depot"))'
    ),
    models = c("A", "B")
  )
  expect_identical(d$model, "A")
  expect_identical(d$owner, "referenced")
})

test_that("`pkg::f` reads no article variable, wherever it is written", {
  expect_identical(.symbolsRead(quote(tibble::tibble(a = x, b = y$z))), c("x", "$", "y"))
  expect_identical(.symbolsRead(quote(lapply(l, pkg:::f))), c("lapply", "l"))
})

test_that("a model whose article is missing is an error, not a skip", {
  articleDir <- file.path(tempfile(), "articles")
  dir.create(articleDir, recursive = TRUE)
  on.exit(unlink(dirname(articleDir), recursive = TRUE))
  writeLines(c("```{r}", "x <- 1", "```"), file.path(articleDir, "Here.Rmd"))
  db <- data.frame(name = c("A", "B", "C"), vignette = c("Here", "Gone", NA), dosing = NA_character_)
  noExempt <- data.frame(model = character(0), state = character(0))
  expect_error(articleDoseGaps(articleDir, db, noExempt), "names no article.*: B$")
  expect_identical(nrow(articleDoseGaps(articleDir, db, noExempt, noArticle = "B")$gaps), 0L)
  # A model listed as having no article must still lack one.
  expect_error(articleDoseGaps(articleDir, db, noExempt, noArticle = c("A", "B")), "whose article exists: A$")
  # An article in the vignettes directory above the articles counts.
  writeLines(c("```{r}", "x <- 1", "```"), file.path(dirname(articleDir), "Gone.Rmd"))
  expect_identical(nrow(articleDoseGaps(articleDir, db, noExempt)$gaps), 0L)
})

test_that("a dosed name that is a state of no registry model is reported", {
  skip_on_cran()
  articleDir <- file.path(tempfile(), "articles")
  dir.create(articleDir, recursive = TRUE)
  on.exit(unlink(dirname(articleDir), recursive = TRUE))
  writeLines(
    c(
      "```{r}",
      'm <- readModelDb("PK_1cmt")',
      's1 <- rxode2::rxSolve(m, rxode2::et(amt = 1, cmt = "Cc"))',
      's2 <- rxode2::rxSolve(m, rxode2::et(amt = 1, cmt = "centrl"))',
      's3 <- rxode2::rxSolve(m, rxode2::et(amt = 1, cmt = "central"))',
      "```"
    ),
    file.path(articleDir, "Typo.Rmd")
  )
  db <- data.frame(name = "PK_1cmt", vignette = "Typo", dosing = "depot,central")
  res <- articleDoseGaps(articleDir, db, data.frame(model = character(0), state = character(0)))
  expect_identical(nrow(res$gaps), 0L)
  expect_identical(sort(res$unknown$cmt), c("Cc", "centrl"))
})

test_that("every compartment an article doses is in its model's `dosing`", {
  skip_on_cran()
  articleDir <- file.path(.sourceTreeRoot(), "vignettes", "articles")
  .skipIfNoSourceTree(articleDir, "vignettes/articles")
  exempt <- rbind(articleStateDoses, articleMiscreditedDoses, articleUnpairedDoses)
  res <- articleDoseGaps(articleDir, nlmixr2lib::modeldb, exempt, noArticle = articleMissingArticles$model)
  expect_identical(
    nrow(res$gaps),
    0L,
    info = paste(
      sprintf(
        "%s: %s doses %s (%s)",
        res$gaps$article,
        res$gaps$model,
        res$gaps$state,
        substr(res$gaps$record, 1, 120)
      ),
      collapse = "\n"
    )
  )
  # An exemption the articles no longer need, or whose state `dosing` now
  # lists, is stale.
  stale <- exempt[!paste(exempt$model, exempt$state) %in% paste(res$exempted$model, res$exempted$state), ]
  expect_identical(nrow(stale), 0L, info = paste(stale$model, stale$state, collapse = "\n"))
  # A dosed name that is a state of no registry model is a typo or an
  # observable, unless the reader is known to misread that record.
  found <- paste(res$unknown$article, res$unknown$cmt)
  listed <- paste(articleUnpairedRecords$article, articleUnpairedRecords$cmt)
  unknown <- res$unknown[!found %in% listed, ]
  expect_identical(
    nrow(unknown),
    0L,
    info = paste(
      sprintf("%s doses %s (%s)", unknown$article, unknown$cmt, substr(unknown$record, 1, 120)),
      collapse = "\n"
    )
  )
  expect_identical(setdiff(listed, found), character(0))
  # A chunk the reader cannot take at face value may hide doses.
  expect_identical(
    nrow(res$unreadable),
    0L,
    info = paste(
      sprintf("%s.Rmd line %d %s", res$unreadable$article, res$unreadable$line, res$unreadable$reason),
      collapse = "\n"
    )
  )
})
