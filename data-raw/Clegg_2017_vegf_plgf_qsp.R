# Generates inst/modeldb/endogenous/Clegg_2017_vegf_plgf_qsp.R.
#
# Clegg and Mac Gabhann 2017 (PLoS Comput Biol 13:e1005445) print the tissue
# equations once for a generic tissue j, give one example of the VEGFR2
# phosphorylation equations and state the rule for the rest, and do not print
# the equations of the free ligands inside endosomes (their trafficking is in
# S8 Table). This script encodes the reaction network those sources define and
# expands it by mass action into the 559 ODEs of the packaged model, so that
# every reaction appears with matching signs in all the states it connects.
#
# Run from the package root:
#   Rscript data-raw/Clegg_2017_vegf_plgf_qsp.R
# then format the output with `air format`.

out_file <- "inst/modeldb/endogenous/Clegg_2017_vegf_plgf_qsp.R"

tissues <- c("body", "calf")
ligands <- c("v165", "v121", "v189", "p1", "p2")
matrices <- c("ecm", "ebm", "pbm")
sites <- c("y951", "y1175", "y1214")
# The eight VEGFR2 phosphorylation patterns ('' = unphosphorylated)
patterns <- c("", "y951", "y1175", "y1214", "y951y1175", "y951y1214", "y1175y1214", "y951y1175y1214")

# ---------------------------------------------------------------------------
# Reaction list: a + b <-> c. `tab` is the row label of Tables 1-3 (and S4-S6);
# `conv` is "kav" for a reaction with a soluble partner (Table 2 kon in
# M^-1 s^-1) or "esav" for a coupling of two membrane species (Table 2 kon in
# (mol/cm^2)^-1 s^-1); `ffac` marks reactions between EBM-bound and
# cell-surface species, whose kon is scaled by the accessible EBM fraction;
# `where` is "ext" for reactions only in the interstitium / at the cell
# surface and "all" for reactions that also run in both endosome pools.
# ---------------------------------------------------------------------------
rxn <- function(a, b, c, kon, koff, tab, conv = "kav", ffac = FALSE, where = "all") {
  data.frame(
    a = a,
    b = b,
    c = c,
    kon = kon,
    koff = koff,
    tab = tab,
    conv = conv,
    ffac = ffac,
    where = where,
    stringsAsFactors = FALSE
  )
}
rx <- rbind(
  rxn(ligands, "r1", paste0(ligands, "_r1"), paste0("kon_", ligands, "_r1"), paste0("koff_", ligands, "_r1"), "L-R1"),
  rxn(
    c("v165", "v121", "v189"),
    "r2",
    paste0(c("v165", "v121", "v189"), "_r2"),
    paste0("kon_", c("v165", "v121", "v189"), "_r2"),
    paste0("koff_", c("v165", "v121", "v189"), "_r2"),
    "L-R2"
  ),
  rxn(
    c("v165", "v189", "p2"),
    "n1",
    paste0(c("v165", "v189", "p2"), "_n1"),
    paste0("kon_", c("v165", "v189", "p2"), "_n1"),
    paste0("koff_", c("v165", "v189", "p2"), "_n1"),
    "L-N1"
  ),
  rxn(
    ligands,
    "sr1",
    paste0(ligands, "_sr1"),
    paste0("kon_", ligands, "_sr1"),
    paste0("koff_", ligands, "_sr1"),
    "L-sR1"
  )
)
mlig <- c("v165", "v189", "p2")
for (m in matrices) {
  rx <- rbind(
    rx,
    rxn(
      mlig,
      m,
      paste0(mlig, "_", m),
      paste0("kon_", mlig, "_matrix"),
      paste0("koff_", mlig, "_matrix"),
      "L-M",
      where = "ext"
    ),
    rxn(
      paste0(mlig, "_", m),
      "sr1",
      paste0(mlig, "_sr1_", m),
      paste0("kon_", mlig, "_matrix_sr1"),
      paste0("koff_", mlig, "_matrix_sr1"),
      "(M-L)-sR1",
      where = "ext"
    ),
    rxn(
      m,
      paste0(mlig, "_sr1"),
      paste0(mlig, "_sr1_", m),
      paste0("kon_matrix_", mlig, "_sr1"),
      paste0("koff_matrix_", mlig, "_sr1"),
      "M-(L-sR1)",
      where = "ext"
    ),
    rxn(
      paste0(c("v121", "p1"), "_sr1"),
      m,
      paste0(c("v121", "p1"), "_sr1_", m),
      paste0("kon_", c("v121", "p1"), "_sr1_matrix"),
      paste0("koff_", c("v121", "p1"), "_sr1_matrix"),
      "(L-sR1)-M",
      where = "ext"
    ),
    rxn(
      paste0("sr1_", m),
      c("v121", "p1"),
      paste0(c("v121", "p1"), "_sr1_", m),
      paste0("kon_", c("v121", "p1"), "_sr1matrix"),
      paste0("koff_", c("v121", "p1"), "_sr1matrix"),
      "(M-sR1)-L",
      where = "ext"
    ),
    rxn("sr1", m, paste0("sr1_", m), "kon_sr1_matrix", "koff_sr1_matrix", "sR1-M", where = "ext")
  )
}
rx <- rbind(
  rx,
  rxn(
    paste0(mlig, "_ebm"),
    "r1",
    paste0(mlig, "_r1_ebm"),
    paste0("kon_", mlig, "_matrix_r1"),
    paste0("koff_", mlig, "_matrix_r1"),
    "(M-L)-R1",
    ffac = TRUE,
    where = "ext"
  ),
  rxn(
    paste0(c("v165", "v189"), "_ebm"),
    "r2",
    paste0(c("v165", "v189"), "_r2_ebm"),
    paste0("kon_", c("v165", "v189"), "_matrix_r2"),
    paste0("koff_", c("v165", "v189"), "_matrix_r2"),
    "(M-L)-R2",
    ffac = TRUE,
    where = "ext"
  ),
  rxn(
    "ebm",
    paste0(mlig, "_r1"),
    paste0(mlig, "_r1_ebm"),
    paste0("kon_matrix_", mlig, "_r1"),
    paste0("koff_matrix_", mlig, "_r1"),
    "M-(L-R1)",
    ffac = TRUE,
    where = "ext"
  ),
  rxn(
    "ebm",
    paste0(c("v165", "v189"), "_r2"),
    paste0(c("v165", "v189"), "_r2_ebm"),
    paste0("kon_matrix_", c("v165", "v189"), "_r2"),
    paste0("koff_matrix_", c("v165", "v189"), "_r2"),
    "M-(L-R2)",
    ffac = TRUE,
    where = "ext"
  ),
  rxn(
    paste0(c("v165", "v189"), "_n1"),
    "r2",
    paste0(c("v165", "v189"), "_n1_r2"),
    paste0("kon_", c("v165", "v189"), "_n1_r2"),
    paste0("koff_", c("v165", "v189"), "_n1_r2"),
    "(N1-L)-R2",
    conv = "esav"
  ),
  rxn(
    "n1",
    paste0(c("v165", "v189"), "_r2"),
    paste0(c("v165", "v189"), "_n1_r2"),
    paste0("kon_n1_", c("v165", "v189"), "_r2"),
    paste0("koff_n1_", c("v165", "v189"), "_r2"),
    "N1-(L-R2)",
    conv = "esav"
  ),
  rxn(
    paste0(c("v121", "p1"), "_r1"),
    "n1",
    paste0(c("v121", "p1"), "_r1_n1"),
    paste0("kon_", c("v121", "p1"), "_r1_n1"),
    paste0("koff_", c("v121", "p1"), "_r1_n1"),
    "(L-R1)-N1",
    conv = "esav"
  ),
  rxn(
    paste0(c("v121", "p1"), "_sr1"),
    "n1",
    paste0(c("v121", "p1"), "_sr1_n1"),
    paste0("kon_", c("v121", "p1"), "_sr1_n1"),
    paste0("koff_", c("v121", "p1"), "_sr1_n1"),
    "(L-sR1)-N1"
  ),
  rxn(
    "r1_n1",
    c("v121", "p1"),
    paste0(c("v121", "p1"), "_r1_n1"),
    paste0("kon_", c("v121", "p1"), "_r1n1"),
    paste0("koff_", c("v121", "p1"), "_r1n1"),
    "(N1-R1)-L"
  ),
  rxn(
    "sr1_n1",
    c("v121", "p1"),
    paste0(c("v121", "p1"), "_sr1_n1"),
    paste0("kon_", c("v121", "p1"), "_sr1n1"),
    paste0("koff_", c("v121", "p1"), "_sr1n1"),
    "(N1-sR1)-L"
  ),
  rxn("r1", "n1", "r1_n1", "kon_r1_n1", "koff_r1_n1", "N1-R1", conv = "esav"),
  rxn("sr1", "n1", "sr1_n1", "kon_sr1_n1", "koff_sr1_n1", "sR1-N1")
)

# Table 2 (kon) and Table 3 (koff), by table row and ligand column
kon_tab <- list(
  "L-R1" = c(v165 = 3e7, v121 = 3e7, v189 = 3e7, p1 = 1.5e6, p2 = 1.5e6),
  "L-R2" = c(v165 = 1e7, v121 = 1e7, v189 = 1e7),
  "L-N1" = c(v165 = 5e5, v189 = 1.4e6, p2 = 1e4),
  "L-sR1" = c(v165 = 3e7, v121 = 3e7, v189 = 3e7, p1 = 1.5e6, p2 = 1.5e6),
  "L-M" = c(v165 = 1.6e5, v189 = 1.6e5, p2 = 2.2e5),
  "(M-L)-R1" = c(v165 = 3e7, v189 = 3e7, p2 = 1.5e6),
  "(M-L)-R2" = c(v165 = 1e7, v189 = 1e7),
  "(M-L)-sR1" = c(v165 = 3e7, v189 = 3e7, p2 = 1.5e6),
  "M-(L-R1)" = c(v165 = 1.6e5, v189 = 1.6e5, p2 = 2.2e5),
  "M-(L-R2)" = c(v165 = 1.6e5, v189 = 1.6e5),
  "M-(L-sR1)" = c(v165 = 1.6e5, v189 = 1.6e5, p2 = 2.2e5),
  "(L-sR1)-M" = c(v121 = 4.2e5, p1 = 4.2e5),
  "(M-sR1)-L" = c(v121 = 3e7, p1 = 1.5e6),
  "(N1-L)-R2" = c(v165 = 1e14, v189 = 1e14),
  "N1-(L-R2)" = c(v165 = 3.1e13, v189 = 3.1e13),
  "(L-R1)-N1" = c(v121 = 1e14, p1 = 1e14),
  "(L-sR1)-N1" = c(v121 = 5.6e6, p1 = 5.6e6),
  "(N1-R1)-L" = c(v121 = 3e7, p1 = 1.5e6),
  "(N1-sR1)-L" = c(v121 = 3e7, p1 = 1.5e6),
  "N1-R1" = c(x = 1e14),
  "sR1-N1" = c(x = 5.6e6),
  "sR1-M" = c(x = 4.2e5)
)
koff_tab <- list(
  "L-R1" = c(v165 = 1e-3, v121 = 1e-3, v189 = 1e-3, p1 = 3.5e-4, p2 = 3.5e-4),
  "L-R2" = c(v165 = 1e-3, v121 = 1e-3, v189 = 1e-3),
  "L-N1" = c(v165 = 6e-4, v189 = 1.7e-4, p2 = 1e-3),
  "L-sR1" = c(v165 = 1e-3, v121 = 1e-3, v189 = 1e-3, p1 = 3.5e-4, p2 = 3.5e-4),
  "L-M" = c(v165 = 1e-2, v189 = 1e-3, p2 = 1e-3),
  "(M-L)-R1" = c(v165 = 1e-3, v189 = 1e-3, p2 = 3.5e-4),
  "(M-L)-R2" = c(v165 = 1e-3, v189 = 1e-3),
  "(M-L)-sR1" = c(v165 = 1e-3, v189 = 1e-3, p2 = 3.5e-4),
  "M-(L-R1)" = c(v165 = 1e-2, v189 = 1e-3, p2 = 1e-3),
  "M-(L-R2)" = c(v165 = 1e-2, v189 = 1e-3),
  "M-(L-sR1)" = c(v165 = 1e-2, v189 = 1e-3, p2 = 1e-3),
  "(L-sR1)-M" = c(v121 = 1e-2, p1 = 1e-2),
  "(M-sR1)-L" = c(v121 = 1e-3, p1 = 3.5e-4),
  "(N1-L)-R2" = c(v165 = 1e-3, v189 = 1e-3),
  "N1-(L-R2)" = c(v165 = 1e-3, v189 = 1e-3),
  "(L-R1)-N1" = c(v121 = 1e-2, p1 = 1e-3),
  "(L-sR1)-N1" = c(v121 = 1e-2, p1 = 1e-3),
  "(N1-R1)-L" = c(v121 = 1e-3, p1 = 3.5e-4),
  "(N1-sR1)-L" = c(v121 = 1e-3, p1 = 3.5e-4),
  "N1-R1" = c(x = 1e-2),
  "sR1-N1" = c(x = 1e-2),
  "sR1-M" = c(x = 1e-2)
)
lig_label <- c(v165 = "VEGF165", v121 = "VEGF121", v189 = "VEGF189", p1 = "PlGF1", p2 = "PlGF2")

# S8 Table: kint, krec4, krec11, k4to11, kdegr (1/s) by species class
trafficking <- list(
  r2 = c("R2", 2.6e-3, 3.8e-3, 1.4e-4, 1.0e-5, 8.6e-6),
  v_r2 = c("V-R2", 3.12e-2, 3.8e-3, 1.4e-4, 1.0e-5, 8.6e-5),
  n1 = c("N1", 2.6e-3, 3.8e-5, 1.4e-2, 1.9e-2, 3.8e-4),
  v_n1 = c("V-N1", 2.6e-3, 3.8e-5, 1.4e-2, 1.9e-2, 3.8e-4),
  v_n1_r2 = c("V-N1-R2", 3.12e-2, 3.8e-5, 1.4e-2, 1.9e-2, 6.8e-4),
  r1 = c("R1", 2.6e-3, 3.8e-3, 1.4e-4, 1.0e-5, 8.6e-5),
  n1_r1 = c("N1-R1", 2.6e-3, 3.8e-5, 1.4e-2, 1.9e-2, 3.8e-4),
  l_r1 = c("L-R1", 3.12e-2, 3.8e-3, 1.4e-4, 1.0e-5, 8.6e-5),
  l_n1_r1 = c("L-N1-R1", 3.12e-2, 3.8e-5, 1.4e-2, 1.9e-2, 3.8e-4),
  sr1_n1 = c("sR1-N1", 2.6e-3, 3.8e-5, 1.4e-2, 1.9e-2, 3.8e-4),
  l_sr1_n1 = c("L-sR1-N1", 2.6e-3, 3.8e-5, 1.4e-2, 1.9e-2, 3.8e-4)
)

has_r2 <- function(x) grepl("(^|_)r2(_|$)", x)
set_pattern <- function(x, p) sub("(^|_)r2(_|$)", paste0("\\1r2", p, "\\2"), x)
is_ligated <- function(x) grepl("(^|_)(v165|v121|v189|p1|p2)(_|$)", x)
strip_pattern <- function(x) gsub("r2y[0-9y]+", "r2", x)

# Expand every reaction that involves VEGFR2 over the eight phosphorylation
# patterns: phosphorylation changes neither binding nor trafficking.
expand_patterns <- function(d) {
  rows <- lapply(seq_len(nrow(d)), function(i) {
    r <- d[i, ]
    if (!(has_r2(r$a) || has_r2(r$b) || has_r2(r$c))) {
      return(r)
    }
    do.call(
      rbind,
      lapply(patterns, function(p) {
        r$a <- if (has_r2(r$a)) set_pattern(r$a, p) else r$a
        r$b <- if (has_r2(r$b)) set_pattern(r$b, p) else r$b
        r$c <- set_pattern(r$c, p)
        r
      })
    )
  })
  do.call(rbind, rows)
}
rxp <- expand_patterns(rx)

traffic_class <- function(b) {
  b0 <- strip_pattern(b)
  if (grepl("(^|_)(ecm|ebm|pbm)$", b0)) {
    return("none")
  }
  if (b0 %in% c("r2", "r1", "n1")) {
    return(b0)
  }
  if (b0 == "r1_n1") {
    return("n1_r1")
  }
  if (b0 == "sr1_n1") {
    return("sr1_n1")
  }
  if (grepl("^(v165|v121|v189)_r2$", b0)) {
    return("v_r2")
  }
  if (grepl("^(v165|v189)_n1_r2$", b0)) {
    return("v_n1_r2")
  }
  if (grepl("^(v165|v189|p2)_n1$", b0)) {
    return("v_n1")
  }
  if (grepl("^(v165|v121|v189|p1|p2)_r1$", b0)) {
    return("l_r1")
  }
  if (grepl("^(v121|p1)_r1_n1$", b0)) {
    return("l_n1_r1")
  }
  if (grepl("^(v121|p1)_sr1_n1$", b0)) {
    return("l_sr1_n1")
  }
  if (grepl("^(v165|v121|v189|p1|p2)_sr1$", b0)) {
    return("l_sr1")
  }
  if (b0 %in% c(ligands, "sr1")) {
    return("l")
  }
  stop("no trafficking class for ", b)
}

ext_species <- unique(c(rxp$a, rxp$b, rxp$c))
endo_rx <- rxp[rxp$where == "all", ]
endo_species <- unique(c(endo_rx$a, endo_rx$b, endo_rx$c))
soluble_species <- c(ligands, "sr1", paste0(ligands, "_sr1"))
state_name <- function(b, loc, t) if (loc == "") paste0(b, "_", t) else paste0(b, "_", loc, "_", t)

# Association rate in tissue units, 1/(pM s). Interstitium: Table 2 kon x
# 1000 / KAV (S1 Equations 'Tissue Equations'); 2-D couplings: kon / ESAV
# (Table 1 note 3). Endosomes: Table 1 note 3 defers the context-specific
# conversion to ref [20] (Clegg and Mac Gabhann 2015), which converts
# solution-phase kon with the endosome volume per unit cell surface area and
# keeps 2-D couplings unchanged.
kon_expr <- function(r, t, loc) {
  base <- if (r$conv == "esav") {
    sprintf("%s * 1e-15 / esav_%s", r$kon, t)
  } else if (loc == "") {
    sprintf("%s * 1e-12 / kav_%s", r$kon, t)
  } else {
    sprintf("%s * 1e-12 * ecsa / (esav_%s * v_endosome_%s * 1e-4)", r$kon, t, loc)
  }
  if (r$ffac) {
    base <- sprintf("%s * f_ebm_%s", base, t)
  }
  base
}

# --- accumulate ODE terms --------------------------------------------------
acc <- new.env(parent = emptyenv())
acc$terms <- list()
acc$order <- character()
acc$flux <- character()
add_term <- function(state, s) {
  if (!(state %in% acc$order)) {
    acc$order <- c(acc$order, state)
  }
  acc$terms[[state]] <- c(acc$terms[[state]], s)
}
add_flux <- function(...) acc$flux <- c(acc$flux, ...)

for (t in tissues) {
  for (loc in c("", "rab45", "rab11")) {
    d <- if (loc == "") rxp else endo_rx
    add_flux(
      "",
      sprintf(
        "# %s, %s: binding and unbinding",
        t,
        if (loc == "") "interstitium and abluminal endothelial surface" else paste(loc, "endosomes")
      )
    )
    for (i in seq_len(nrow(d))) {
      r <- d[i, ]
      A <- state_name(r$a, loc, t)
      B <- state_name(r$b, loc, t)
      C <- state_name(r$c, loc, t)
      fn <- paste0("j_", r$a, "_x_", r$b, if (loc != "") paste0("_", loc), "_", t)
      add_flux(sprintf("%s <- %s * %s * %s - %s * %s", fn, kon_expr(r, t, loc), A, B, r$koff, C))
      add_term(A, paste0("-", fn))
      add_term(B, paste0("-", fn))
      add_term(C, paste0("+", fn))
    }
  }
}

# Trafficking (S8 Table). Matrix-bound complexes are not internalized (kint =
# 0). Free ligand, free sVEGFR1 and ligand-sVEGFR1 complexes are not
# internalized from the interstitium and leave Rab4/5 endosomes only by
# degradation (rows 'L' and 'L-sR1': kint = krec4 = krec11 = k4to11 = 0).
for (t in tissues) {
  add_flux("", sprintf("# %s: endothelial trafficking", t))
  for (b in ext_species) {
    cl <- traffic_class(b)
    if (cl %in% c("none", "l", "l_sr1")) {
      next
    }
    S <- state_name(b, "", t)
    E4 <- state_name(b, "rab45", t)
    E11 <- state_name(b, "rab11", t)
    f <- paste0(c("jt_int_", "jt_rec4_", "jt_4to11_", "jt_degr_", "jt_rec11_"), b, "_", t)
    add_flux(
      sprintf("%s <- kint_%s * %s", f[1], cl, S),
      sprintf("%s <- krec4_%s * %s", f[2], cl, E4),
      sprintf("%s <- k4to11_%s * %s", f[3], cl, E4),
      sprintf("%s <- kdegr_%s * %s", f[4], cl, E4),
      sprintf("%s <- krec11_%s * %s", f[5], cl, E11)
    )
    add_term(S, c(paste0("-", f[1]), paste0("+", f[2]), paste0("+", f[5])))
    add_term(E4, c(paste0("+", f[1]), paste0("-", f[2]), paste0("-", f[3]), paste0("-", f[4])))
    add_term(E11, c(paste0("+", f[3]), paste0("-", f[5])))
  }
  for (b in endo_species) {
    cl <- traffic_class(b)
    if (!(cl %in% c("l", "l_sr1"))) {
      next
    }
    E4 <- state_name(b, "rab45", t)
    fd <- paste0("jt_degr_", b, "_", t)
    add_flux(sprintf("%s <- kdegr_%s * %s", fd, cl, E4))
    add_term(E4, paste0("-", fd))
  }
}

# VEGFR2 phosphorylation (S1 Equations 'Detailed VEGFR2 Phosphorylation
# Reactions'; S9 Table): first order and independent on each tyrosine, in
# every VEGFR2-containing species and location.
for (t in tissues) {
  for (loc in c("", "rab45", "rab11")) {
    loc_name <- if (loc == "") "surface" else loc
    pool <- unique(strip_pattern(if (loc == "") ext_species else endo_species))
    bases <- pool[has_r2(pool)]
    add_flux("", sprintf("# %s, %s: VEGFR2 phosphorylation and dephosphorylation", t, loc_name))
    for (b in bases) {
      lig <- is_ligated(b)
      for (p in patterns) {
        have <- sites[vapply(sites, grepl, logical(1), x = p, fixed = TRUE)]
        for (s in setdiff(sites, have)) {
          np <- paste(sites[sites %in% c(have, s)], collapse = "")
          from <- state_name(set_pattern(b, p), loc, t)
          to <- state_name(set_pattern(b, np), loc, t)
          fn <- paste0("jp_", set_pattern(b, p), "_", s, if (loc != "") paste0("_", loc), "_", t)
          add_flux(sprintf(
            "%s <- %s * %s - kdp_%s_%s_%s * %s",
            fn,
            if (lig) "kp_ligated" else "kp_free",
            from,
            s,
            if (lig) "ligated" else "free",
            loc_name,
            to
          ))
          add_term(from, paste0("-", fn))
          add_term(to, paste0("+", fn))
        }
      }
    }
  }
}

# Transport and clearance (S1 Equations 'Interstitial Fluid' and 'Blood
# Equations'; S10 Table). S_jB = ESAV_j * U_j.
perm_class <- function(b) {
  if (b %in% c("v165", "v121", "v189")) {
    "vegf"
  } else if (b %in% c("p1", "p2")) {
    "plgf"
  } else if (b == "sr1") {
    "sr1"
  } else if (grepl("^v", b)) {
    "vegf_sr1"
  } else {
    "plgf_sr1"
  }
}
add_flux("", "# Lymphatic drainage and vascular permeability between each tissue and blood")
for (t in tissues) {
  for (b in soluble_species) {
    X <- state_name(b, "", t)
    XB <- state_name(b, "", "blood")
    fl <- paste0("jl_", b, "_", t)
    fp <- paste0("jv_", b, "_", t)
    add_flux(
      sprintf("%s <- q_lymph_%s / v_%s * %s / kav_%s", fl, t, t, X, t),
      sprintf("%s <- gamma_%s * esav_%s * kperm_%s * (%s / kav_blood - %s / kav_%s)", fp, t, t, perm_class(b), XB, X, t)
    )
    add_term(X, c(paste0("-", fl), paste0("+", fp)))
    add_term(XB, c(sprintf("+%s * v_%s / v_blood", fl, t), sprintf("-%s * v_%s / v_blood", fp, t)))
  }
}
add_flux("", "# Blood: ligand-sVEGFR1 binding")
for (L in ligands) {
  A <- state_name(L, "", "blood")
  C <- state_name(paste0(L, "_sr1"), "", "blood")
  fn <- paste0("j_", L, "_x_sr1_blood")
  add_flux(sprintf("%s <- kon_%s_sr1 * 1e-12 / kav_blood * %s * sr1_blood - koff_%s_sr1 * %s", fn, L, A, L, C))
  add_term(A, paste0("-", fn))
  add_term("sr1_blood", paste0("-", fn))
  add_term(C, paste0("+", fn))
}
for (b in soluble_species) {
  add_term(state_name(b, "", "blood"), sprintf("-kcl_%s * %s", perm_class(b), state_name(b, "", "blood")))
}

# Secretion and receptor production (Table 4; S7 Table)
prod <- "# Secretion and receptor production (Table 4), converted to pM/s of tissue with S7 Table geometry"
for (t in tissues) {
  prod <- c(
    prod,
    sprintf("md_density_%s <- fiber_density_%s * myonuclear_density_%s * 1000", t, t, t),
    sprintf("ec_density_%s <- esav_%s / (ecsa * 1e-8)", t, t),
    sprintf("molec_md_to_pm_%s <- md_density_%s / nav * 1e15", t, t),
    sprintf("molec_ec_to_pm_%s <- ec_density_%s / nav * 1e15", t, t)
  )
  for (L in c("v165", "v121", "v189")) {
    prod <- c(prod, sprintf("secr_%s_%s <- secr_vegf * frac_%s * molec_md_to_pm_%s", L, t, L, t))
    add_term(state_name(L, "", t), sprintf("+secr_%s_%s", L, t))
  }
  for (L in c("p1", "p2")) {
    prod <- c(prod, sprintf("secr_%s_%s <- secr_plgf * frac_%s * molec_md_to_pm_%s", L, t, L, t))
    add_term(state_name(L, "", t), sprintf("+secr_%s_%s", L, t))
  }
  prod <- c(prod, sprintf("secr_sr1_%s <- secr_sr1 * molec_ec_to_pm_%s", t, t))
  add_term(state_name("sr1", "", t), sprintf("+secr_sr1_%s", t))
  for (R in c("r1", "r2", "n1")) {
    prod <- c(
      prod,
      sprintf(
        "prod_%s_%s <- mult_prod_%s_%s * target_%s * kint_%s * kdegr_%s / (krec4_%s + k4to11_%s + kdegr_%s) * molec_ec_to_pm_%s",
        R,
        t,
        R,
        t,
        R,
        R,
        R,
        R,
        R,
        R,
        t
      )
    )
    add_term(state_name(R, "", t), sprintf("+prod_%s_%s", R, t))
  }
}

states <- acc$order
stopifnot(length(states) == 559)

# ---------------------------------------------------------------------------
# ini() block
# ---------------------------------------------------------------------------
fmt <- function(x) {
  s <- format(x, scientific = TRUE, digits = 6)
  s <- sub("e\\+0*", "e", s)
  s <- sub("e-0*", "e-", s)
  s <- sub("\\.?0+e", "e", s)
  if (x != 0 && abs(log10(abs(x))) < 4) {
    s <- format(x, scientific = FALSE, digits = 6)
  }
  s
}
ini_env <- new.env(parent = emptyenv())
ini_env$lines <- character()
P <- function(name, value, label, src) {
  ini_env$lines <- c(ini_env$lines, sprintf('%s <- fixed(%s); label("%s") # %s', name, value, label, src))
}
H <- function(txt) ini_env$lines <- c(ini_env$lines, "", paste("#", txt))

H("Geometry of a healthy 70 kg human (S7 Table, carried unchanged from Wu 2009)")
P(
  "v_body",
  60453,
  "Volume of the main-body-mass tissue compartment (cm^3)",
  "S7 Table 'Compartment Volume' Main Body Mass = 60,453 cm3"
)
P(
  "v_calf",
  868,
  "Volume of the calf-muscle tissue compartment (cm^3)",
  "S7 Table 'Compartment Volume' Calf Muscle = 868 cm3"
)
P("v_blood", 5000, "Blood volume (cm^3)", "S7 Table 'Blood Compartment Total Volume' = 5 L")
P(
  "kav_body",
  0.03,
  "Available interstitial-fluid volume fraction, main body mass (fraction)",
  "S7 Table 'Available IF volume fraction' Main Body Mass = 3%"
)
P(
  "kav_calf",
  0.11,
  "Available interstitial-fluid volume fraction, calf muscle (fraction)",
  "S7 Table 'Available IF volume fraction' Calf Muscle = 11%"
)
P("kav_blood", 0.6, "Plasma volume fraction of blood (fraction)", "S7 Table 'Plasma Fraction' = 60%")
P(
  "esav_body",
  73,
  "Abluminal endothelial surface area per tissue volume, main body mass (cm^2/cm^3)",
  "S7 Table 'ESAV (abluminal)' Main Body Mass = 73 cm2/cm3 tissue"
)
P(
  "esav_calf",
  44,
  "Abluminal endothelial surface area per tissue volume, calf muscle (cm^2/cm^3)",
  "S7 Table 'ESAV (abluminal)' Calf Muscle = 44 cm2/cm3 tissue"
)
P(
  "ecsa",
  1000,
  "Abluminal surface area of one endothelial cell (um^2/cell)",
  "S7 Table 'ECSA (abluminal)' = 1000 um2/EC (both tissues)"
)
P(
  "fiber_density_body",
  242,
  "Muscle fibres per tissue cross-section, main body mass (1/mm^2)",
  "S7 Table 'Muscle fiber density' Main Body Mass = 242 fibers/mm2 tissue"
)
P(
  "fiber_density_calf",
  199,
  "Muscle fibres per tissue cross-section, calf muscle (1/mm^2)",
  "S7 Table 'Muscle fiber density' Calf Muscle = 199 fibers/mm2 tissue"
)
P(
  "myonuclear_density_body",
  120,
  "Myonuclei per length of muscle fibre, main body mass (1/mm)",
  "S7 Table 'Myonuclear density' Main Body Mass = 120 mm-1"
)
P(
  "myonuclear_density_calf",
  150,
  "Myonuclei per length of muscle fibre, calf muscle (1/mm)",
  "S7 Table 'Myonuclear density' Calf Muscle = 150 mm-1"
)
P(
  "f_ebm_body",
  0.286,
  "Fraction of the endothelial basement membrane within reach of EC receptors, main body mass (fraction)",
  "S7 Table 'Fraction EBM accessible to EC receptors' Main Body Mass = 28.6%"
)
P(
  "f_ebm_calf",
  0.0984,
  "Fraction of the endothelial basement membrane within reach of EC receptors, calf muscle (fraction)",
  "S7 Table 'Fraction EBM accessible to EC receptors' Calf Muscle = 9.84%"
)
P(
  "v_endosome_rab45",
  2.5,
  "Volume of Rab4/5 early endosomes per endothelial cell (um^3/cell)",
  "Clegg 2015 (ref [20], cited for endosomal kon conversion in Table 1 note 3) S2 Table 'Total Rab 4/5 Volume per Cell' = 2.5 um3"
)
P(
  "v_endosome_rab11",
  2.5,
  "Volume of Rab11 recycling endosomes per endothelial cell (um^3/cell)",
  "Clegg 2015 (ref [20]) S2 Table 'Total Rab 11 Volume per Cell' = 2.5 um3"
)
P(
  "nav",
  "6.023e23",
  "Avogadro number (molecules/mol)",
  "S1 Equations 'Unit Conversions': NAv = 6.023x10^23 molecules/mole"
)
P(
  "gamma_body",
  1,
  "Endothelial surface recruitment factor, main body mass (unitless)",
  "S1 Equations 'Interstitial Fluid': gamma is always one in this study"
)
P(
  "gamma_calf",
  1,
  "Endothelial surface recruitment factor, calf muscle (unitless)",
  "S1 Equations 'Interstitial Fluid': gamma is always one in this study"
)

H("Heparan-sulfate binding-site densities (S11 Table), mol/cm^3 tissue x 1e15 = pM")
site_tot <- list(
  ecm = c(body = 2.15e-11, calf = 8.24e-11),
  ebm = c(body = 2.0e-12, calf = 4.0e-12),
  pbm = c(body = 2.0e-11, calf = 4.8e-11)
)
site_lab <- c(
  ecm = "extracellular matrix",
  ebm = "endothelial basement membrane",
  pbm = "parenchymal basement membrane"
)
tis_lab <- c(body = "main body mass", calf = "calf muscle")
tis_col <- c(body = "Main Body Mass", calf = "Calf Muscle")
for (m in matrices) {
  for (t in tissues) {
    P(
      sprintf("site_total_%s_%s", m, t),
      sprintf("%s * 1e15", fmt(site_tot[[m]][[t]])),
      sprintf("Total binding sites per tissue volume, %s, %s (pM)", site_lab[[m]], tis_lab[[t]]),
      sprintf("S11 Table %s %s = %s moles/cm3 tissue", toupper(m), tis_col[[t]], fmt(site_tot[[m]][[t]]))
    )
  }
}

H(
  "Binding kinetics: Table 2 kon (M^-1 s^-1, or (mol/cm^2)^-1 s^-1 for 2-D couplings) and Table 3 koff (1/s); unit conversion is in model()"
)
seen <- character()
for (i in seq_len(nrow(rx))) {
  r <- rx[i, ]
  if (r$kon %in% seen) {
    next
  }
  seen <- c(seen, r$kon)
  L <- regmatches(r$kon, regexpr("(v165|v121|v189|p1|p2)", r$kon))
  if (!length(L)) {
    L <- "x"
  }
  kv <- kon_tab[[r$tab]][[L]]
  kf <- koff_tab[[r$tab]][[L]]
  col <- if (L == "x") "" else paste0(" column ", lig_label[[L]])
  who <- if (L == "x") "" else paste0(" ", lig_label[[L]])
  src_on <- sprintf(
    "Table 2 row '%s'%s = %s %s",
    r$tab,
    col,
    fmt(kv),
    if (r$conv == "esav") "(moles/cm2)-1 s-1" else "M-1 s-1"
  )
  if (r$tab == "(L-sR1)-N1") {
    src_on <- "Table 2 row 'sR1-N1' = 5.6e6 M-1 s-1; row '(L-sR1)-N1' prints 1.0e14, but S4/S5 Tables give 1.9e11/5.1e10 = 5.6e6 x 1000 / KAV"
  }
  P(
    r$kon,
    fmt(kv),
    sprintf("Association rate, reaction %s%s (%s)", r$tab, who, if (r$conv == "esav") "cm^2/(mol*s)" else "1/(M*s)"),
    src_on
  )
  P(
    r$koff,
    fmt(kf),
    sprintf("Dissociation rate, reaction %s%s (1/s)", r$tab, who),
    sprintf("Table 3 row '%s'%s = %s s-1", r$tab, col, fmt(kf))
  )
}

H("Receptor trafficking (S8 Table)")
traf_names <- c("kint", "krec4", "krec11", "k4to11", "kdegr")
traf_desc <- c(
  "Internalization from the cell surface",
  "Recycling from Rab4/5 endosomes to the surface",
  "Recycling from Rab11 endosomes to the surface",
  "Transfer from Rab4/5 to Rab11 endosomes",
  "Degradation from Rab4/5 endosomes"
)
traf_col <- c(
  "kint (from surface)",
  "krec4 (from Rab4/5)",
  "krec11 (from Rab11)",
  "k4to11 (from Rab4/5)",
  "kdegr (from Rab4/5)"
)
for (cl in names(trafficking)) {
  v <- trafficking[[cl]]
  for (k in 1:5) {
    val <- as.numeric(v[k + 1])
    P(
      sprintf("%s_%s", traf_names[k], cl),
      fmt(val),
      sprintf("%s, %s (1/s)", traf_desc[k], v[1]),
      sprintf("S8 Table row '%s' column '%s' = %s s-1", v[1], traf_col[k], fmt(val))
    )
  }
}
P(
  "kdegr_l",
  "1.2e-2",
  "Degradation of free ligand and free sVEGFR1 from Rab4/5 endosomes (1/s)",
  "S8 Table row 'L' kdegr = 1.2e-2 s-1 (kint, krec4, krec11, k4to11 = 0); footnote 'Free sR1 trafficked with same rates as L-sR1'"
)
P(
  "kdegr_l_sr1",
  "1.2e-2",
  "Degradation of ligand-sVEGFR1 complexes from Rab4/5 endosomes (1/s)",
  "S8 Table row 'L-sR1' kdegr = 1.2e-2 s-1 (kint, krec4, krec11, k4to11 = 0)"
)

H("VEGFR2 phosphorylation (S9 Table)")
P(
  "kp_free",
  0,
  "Phosphorylation rate of unligated VEGFR2, each tyrosine (1/s)",
  "S9 Table 'kp' Free R2 = 0 (surface, Rab4/5, Rab11)"
)
P(
  "kp_ligated",
  1,
  "Phosphorylation rate of ligated VEGFR2, each tyrosine (1/s)",
  "S9 Table 'kp' V-R2 = 1 (surface, Rab4/5, Rab11)"
)
kdp_val <- list(
  free = list(surface = c(30, 30, 30), rab45 = c(30, 30, 30), rab11 = c(30, 30, 30)),
  ligated = list(surface = c(0.043, 4.98, 1.06), rab45 = c(75, 0.00972, 0.0307), rab11 = c(30, 30, 30))
)
loc_col <- c(surface = "Cell Surface", rab45 = "Rab4/5 Endosomes", rab11 = "Rab11 Endosomes")
loc_lab <- c(surface = "cell surface", rab45 = "Rab4/5 endosomes", rab11 = "Rab11 endosomes")
site_col <- c(y951 = "Y951", y1175 = "Y1175", y1214 = "Y1214")
for (st in c("free", "ligated")) {
  for (loc in names(loc_col)) {
    for (k in 1:3) {
      s <- sites[k]
      P(
        sprintf("kdp_%s_%s_%s", s, st, loc),
        fmt(kdp_val[[st]][[loc]][k]),
        sprintf("Dephosphorylation of %s on %s VEGFR2, %s (1/s)", site_col[[s]], st, loc_lab[[loc]]),
        sprintf(
          "S9 Table 'kdp,%s' %s %s = %s s-1%s",
          site_col[[s]],
          if (st == "free") "Free R2" else "V-R2",
          loc_col[[loc]],
          fmt(kdp_val[[st]][[loc]][k]),
          if (s == "y1175") " (row printed 'kdp,Y1775')" else ""
        )
      )
    }
  }
}

H("Transport (S10 Table)")
P("kperm_vegf", "4.39e-8", "Vascular permeability of free VEGF (cm/s)", "S10 Table VEGF permeability = 4.39e-8 cm/s")
P("kperm_plgf", "4.39e-8", "Vascular permeability of free PlGF (cm/s)", "S10 Table PlGF permeability = 4.39e-8 cm/s")
P("kperm_sr1", "1.86e-8", "Vascular permeability of free sVEGFR1 (cm/s)", "S10 Table sFlt1 permeability = 1.86e-8 cm/s")
P(
  "kperm_vegf_sr1",
  "1.86e-8",
  "Vascular permeability of VEGF-sVEGFR1 complexes (cm/s)",
  "S10 Table VEGF-sFlt1 permeability = 1.86e-8 cm/s"
)
P(
  "kperm_plgf_sr1",
  "1.86e-8",
  "Vascular permeability of PlGF-sVEGFR1 complexes (cm/s)",
  "S10 Table PlGF-sFlt1 permeability = 1.86e-8 cm/s"
)
P(
  "q_lymph_body",
  0.1418,
  "Lymph flow from the main body mass (cm^3/s)",
  "S10 Table 'Lymphatic Drainage (main body mass to blood)' = 0.1418 cm3/s"
)
P(
  "q_lymph_calf",
  0.0026,
  "Lymph flow from the calf muscle (cm^3/s)",
  "S10 Table 'Lymphatic Drainage (calf muscle to blood)' = 0.0026 cm3/s"
)
P(
  "kcl_vegf",
  "1.08e-3",
  "Clearance of free VEGF from blood (1/s)",
  "S10 Table VEGF 'Clearance from Blood' = 1.08e-3 s-1"
)
P(
  "kcl_plgf",
  "1.08e-3",
  "Clearance of free PlGF from blood (1/s)",
  "S10 Table PlGF 'Clearance from Blood' = 1.08e-3 s-1"
)
P(
  "kcl_sr1",
  "5e-6",
  "Clearance of free sVEGFR1 from blood (1/s)",
  "S10 Table sFlt1 'Clearance from Blood' = 5.0e-6 s-1"
)
P(
  "kcl_vegf_sr1",
  "5e-6",
  "Clearance of VEGF-sVEGFR1 complexes from blood (1/s)",
  "S10 Table VEGF-sFlt1 'Clearance from Blood' = 5.0e-6 s-1"
)
P(
  "kcl_plgf_sr1",
  "5e-6",
  "Clearance of PlGF-sVEGFR1 complexes from blood (1/s)",
  "S10 Table PlGF-sFlt1 'Clearance from Blood' = 5.0e-6 s-1"
)

H("Secretion and receptor production (Table 4), fitted by the authors to the plasma and surface-receptor targets")
P(
  "secr_vegf",
  0.2830,
  "Total VEGF secretion by myocytes, per myonuclear domain (molecules/s)",
  "Table 4 VEGF 'Fit Production/Secretion Rates' = 0.2830 molec/MD/s"
)
P("frac_v165", 0.77, "Fraction of VEGF secretion that is VEGF165 (fraction)", "Table 4 VEGF165 = 77% of production")
P("frac_v121", 0.08, "Fraction of VEGF secretion that is VEGF121 (fraction)", "Table 4 VEGF121 = 8% of production")
P("frac_v189", 0.15, "Fraction of VEGF secretion that is VEGF189 (fraction)", "Table 4 VEGF189 = 15% of production")
P(
  "secr_plgf",
  0.0146,
  "Total PlGF secretion by myocytes, per myonuclear domain (molecules/s)",
  "Table 4 PlGF 'Fit Production/Secretion Rates' = 0.0146 molec/MD/s"
)
P("frac_p1", 0.15, "Fraction of PlGF secretion that is PlGF1 (fraction)", "Table 4 PlGF1 = 15% of production")
P("frac_p2", 0.85, "Fraction of PlGF secretion that is PlGF2 (fraction)", "Table 4 PlGF2 = 85% of production")
P(
  "secr_sr1",
  0.0893,
  "sVEGFR1 secretion by endothelial cells (molecules/cell/s)",
  "Table 4 sR1 'Fit Production/Secretion Rates' = 0.0893 molec/EC/s"
)
P(
  "target_r1",
  1800,
  "Surface VEGFR1 density defining the no-VEGF production baseline (receptors/cell)",
  "Table 4 VEGFR1 'Target Value' = 1800 surface receptors/EC (both tissues)"
)
P(
  "target_r2",
  5800,
  "Surface VEGFR2 density defining the no-VEGF production baseline (receptors/cell)",
  "Table 4 VEGFR2 'Target Value' = 5800 surface receptors/EC (both tissues)"
)
P(
  "target_n1",
  70000,
  "Surface NRP1 density defining the no-VEGF production baseline (receptors/cell)",
  "Table 4 NRP1 'Target Value' = 70,000 surface receptors/EC (both tissues)"
)
mult <- list(r1 = c(body = 1.162, calf = 1.32), r2 = c(body = 32.09, calf = 53.95), n1 = c(body = 1.295, calf = 1.502))
rec_lab <- c(r1 = "VEGFR1", r2 = "VEGFR2", n1 = "NRP1")
for (R in names(mult)) {
  for (t in tissues) {
    P(
      sprintf("mult_prod_%s_%s", R, t),
      fmt(mult[[R]][[t]]),
      sprintf(
        "%s production relative to the no-VEGF steady-state production, %s (unitless)",
        rec_lab[[R]],
        tis_lab[[t]]
      ),
      sprintf(
        "Table 4 %s %s = %s 'Change from No VEGF SS'",
        rec_lab[[R]],
        if (t == "body") "Main Body Mass" else "Calf",
        fmt(mult[[R]][[t]])
      )
    )
  }
}

# ---------------------------------------------------------------------------
# model() block
# ---------------------------------------------------------------------------
wrap_terms <- function(lhs, terms, width = 95) {
  pieces <- vapply(
    seq_along(terms),
    function(i) {
      sg <- substr(terms[i], 1, 1)
      body <- substr(terms[i], 2, nchar(terms[i]))
      if (i == 1) (if (sg == "-") paste0("-", body) else body) else paste(sg, body)
    },
    character(1)
  )
  lines <- character()
  cur <- paste0(lhs, " <- ", pieces[1])
  for (pc in pieces[-1]) {
    if (nchar(cur) + nchar(pc) + 1 > width) {
      op <- substr(pc, 1, 1)
      lines <- c(lines, paste(cur, op))
      cur <- paste0("  ", substr(pc, 3, nchar(pc)))
    } else {
      cur <- paste(cur, pc)
    }
  }
  c(lines, cur)
}

surface_sum <- function(t, R) {
  surf <- states[grepl(paste0("_", t, "$"), states) & !grepl("_rab(45|11)_", states)]
  core <- sub(paste0("_", t, "$"), "", surf)
  surf[grepl(paste0("(^|_)", R, "(y[0-9y]+)?(_|$)"), core)]
}

body <- c(prod, acc$flux, "", "# ODEs (pM of tissue or blood)")
for (s in states) {
  body <- c(body, wrap_terms(paste0("d/dt(", s, ")"), acc$terms[[s]]))
}
body <- c(body, "", "# Every matrix binding site starts free; all other species start at zero")
for (m in matrices) {
  for (t in tissues) {
    body <- c(body, sprintf("%s_%s(0) <- site_total_%s_%s", m, t, m, t))
  }
}
body <- c(
  body,
  "",
  "# Outputs: free concentrations in plasma and available interstitial fluid (pM),",
  "# and surface receptor densities (receptors per EC; all free and bound forms)",
  "vegf_plasma <- (v165_blood + v121_blood + v189_blood) / kav_blood",
  "plgf_plasma <- (p1_blood + p2_blood) / kav_blood",
  "sr1_plasma <- sr1_blood / kav_blood"
)
for (t in tissues) {
  body <- c(
    body,
    sprintf("vegf_isf_%s <- (v165_%s + v121_%s + v189_%s) / kav_%s", t, t, t, t, t),
    sprintf("plgf_isf_%s <- (p1_%s + p2_%s) / kav_%s", t, t, t, t),
    sprintf("sr1_isf_%s <- sr1_%s / kav_%s", t, t, t),
    sprintf("pm_to_per_ec_%s <- nav / ec_density_%s / 1e15", t, t)
  )
  for (R in c("r1", "r2", "n1")) {
    body <- c(body, wrap_terms(sprintf("total_%s_surface_%s", R, t), paste0("+", surface_sum(t, R))))
    body <- c(body, sprintf("%s_surface_%s <- total_%s_surface_%s * pm_to_per_ec_%s", R, t, R, t, t))
  }
}

# ---------------------------------------------------------------------------
# compartmentData: analyte description for each state
# ---------------------------------------------------------------------------
token_lab <- c(
  v165 = "VEGF165",
  v121 = "VEGF121",
  v189 = "VEGF189",
  p1 = "PlGF1",
  p2 = "PlGF2",
  sr1 = "sVEGFR1",
  r1 = "VEGFR1",
  n1 = "NRP1",
  ecm = "ECM site",
  ebm = "EBM site",
  pbm = "PBM site"
)
describe <- function(s) {
  parts <- strsplit(s, "_")[[1]]
  where <- parts[length(parts)]
  parts <- parts[-length(parts)]
  loc <- ""
  if (parts[length(parts)] %in% c("rab45", "rab11")) {
    loc <- parts[length(parts)]
    parts <- parts[-length(parts)]
  }
  labs <- vapply(
    parts,
    function(p) {
      if (grepl("^r2", p)) {
        ph <- regmatches(p, gregexpr("y[0-9]+", p))[[1]]
        if (length(ph)) paste0("VEGFR2 (p", paste(toupper(ph), collapse = ", p"), ")") else "VEGFR2"
      } else {
        token_lab[[p]]
      }
    },
    character(1)
  )
  what <- if (length(labs) == 1) paste("free", labs) else paste(paste(labs, collapse = "-"), "complex")
  place <- switch(where, blood = "blood", body = "main body mass", calf = "calf muscle")
  if (loc == "rab45") {
    place <- paste(place, "Rab4/5 early endosomes")
  }
  if (loc == "rab11") {
    place <- paste(place, "Rab11 recycling endosomes")
  }
  paste0(what, ", ", place)
}
cd_lines <- vapply(states, function(s) sprintf('    %s = "%s"', s, describe(s)), character(1))
cd_lines[-length(cd_lines)] <- paste0(cd_lines[-length(cd_lines)], ",")

# ---------------------------------------------------------------------------
# Write the model file
# ---------------------------------------------------------------------------
header <- readLines("data-raw/Clegg_2017_vegf_plgf_qsp_header.R.in")
txt <- c(
  header,
  "  compartmentData <- local({",
  "    analyte <- c(",
  cd_lines,
  "    )",
  "    Map(",
  "      list,",
  "      analyte = analyte,",
  '      units = ifelse(grepl("_blood$", names(analyte)), "pM (per L of whole blood)", "pM (per L of whole tissue)"),',
  '      specimen = ifelse(grepl("_blood$", names(analyte)), "plasma", "tissue"),',
  "      verified = TRUE",
  "    )",
  "  })",
  "",
  "  ini({",
  paste0("    ", ini_env$lines),
  "  })",
  "  model({",
  ifelse(body == "", "", paste0("    ", body)),
  "  })",
  "}"
)
writeLines(txt, out_file)
cat("Wrote", out_file, ":", length(states), "states\n")
