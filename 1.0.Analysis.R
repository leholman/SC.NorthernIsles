#### Metagenome analysis ####
#### Nov 2026 ####
## Starts from the clean dataset written by 0.1.DataPrep.R: real samples only,
## contaminant rows already removed. Each section lists what it reads (In) and
## what it writes (Out); file names start with the section number.

# 0. Setup ---------------------------------------------------------------------

## 0.1 Packages ----
suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(RColorBrewer)
})

## 0.2 Paths ----
PATH_CLEAN <- "cleandata"
LOAD_FROM  <- "tsv"      # "tsv" = the three MTG_euk_master_*.tsv.gz files; "rds" = MTG_euk_master.rds
dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

## 0.3 Analysis params ----
RANKS          <- c("domain", "kingdom", "phylum", "class", "order", "family",
                    "genus", "species")
SUBSETS        <- c(metazoa = 33208L, eukaryota = 2759L)
MATRIX_RANK    <- "genus"    # the ONE rank community matrices are built at
DAMAGE_THRESHOLD <- 0.10     # line drawn on the damage plots (is_ancient cut-off in prep)
AGE_BIN        <- 100        # years per bar in the barplots
MIN_ABUNDANCE  <- 0.01       # groups below 1% of a sample are lumped into "Others"
MAX_GROUPS     <- 16         # most groups shown in one barplot
RARE_DEPTH     <- 5000       # rarefaction depth -- set it from the scan printed in 6.2
N_RAREFY_DRAWS <- 100
RARE_SEED      <- 12345

## 0.4 Age-damage model params ----
## Holman et al. 2025 values in brackets
AD_REF_TAXID      <- 3193    # Embryophyta = land plants; leaves out green algae (paper: Viridiplantae)
AD_REF_EXCLUDE    <- c("Zostera", "Ruppia", "Posidonia", "Cymodocea", "Halophila",  # seagrasses: marine
                       "Zea", "Glycine", "Musa", "Cannabis")   # crop plants found in the blanks
AD_RANK           <- "genus"  # (genus)
AD_METRIC         <- "A"      # damage column used (A = metaDMG amplitude)
AD_REF_MIN_READS  <- 500      # reference plants need more reads than this (> 500)
AD_MIN_ZFIT       <- 2        # reference plants need Zfit of at least this (>= 2)
AD_REQUIRE_GOOD_FIT <- TRUE  # TRUE = reference plants must also pass the CCC fit check (not in paper)
AD_TEST_MIN_READS <- 100      # observations tested need at least this many reads (>= 100)
AD_BIN            <- 500      # years per envelope bin; 1 = each sample age on its own, as in the paper
AD_MIN_PER_BIN    <- 3        # bins with fewer reference observations are not used
AD_PI_LEVEL       <- 0.95     # prediction interval for the linear-model alternative
AD_RULE           <- "lm"   # "envelope" (paper: damage >= plant minimum) or "lm" (>= lower PI)

## 0.5 Core data ----
CORES_BOTTOM_TO_TOP <- c("GC017", "PC012", "PC014")
CORE_ORDER_PLOT     <- rev(CORES_BOTTOM_TO_TOP)
CORE_COLS <- c(GC017 = "#D55E00", PC012 = "#0072B2", PC014 = "#009E73")

## 0.6 Taxa of interest ----
TAXA_FOCUS <- c("Clupea", "Gadus", "Phoca", "Patella", "Mytilus", "Pecten",
                "Amphiura", "Asterias", "Strongylocentrotus", "Clytia",
                "Halichondria", "Balaenoptera")
TOP_GENERA <- 200            # rows in the metazoan genus table

## 0.7 Helping functions ----
say <- function(...) cat("\n>>> ", sprintf(...), "\n", sep = "")

add.alpha <- function(col, alpha = 1){
  apply(sapply(col, col2rgb) / 255, 2,
        function(x) rgb(x[1], x[2], x[3], alpha = alpha))
}

## point size from read count on a log scale. `lims` fixes the scale, so sizes
## match across panels and the legend (pass the same lims everywhere)
cex_reads <- function(x, lims, to = c(0.3, 3)){
  lx <- log10(pmax(x, 1)); ll <- log10(pmax(lims, 1))
  if (diff(ll) == 0) return(rep(mean(to), length(x)))
  to[1] + (pmin(pmax(lx, ll[1]), ll[2]) - ll[1]) / diff(ll) * diff(to)
}

## TRUE only where the value is really TRUE; NA counts as FALSE
is_true <- function(x) !is.na(x) & x

rho <- function(a, b) suppressWarnings(cor(a, b, method = "spearman", use = "complete.obs"))


# 1. Data in --------------------------------------------------------------------
## In:  cleandata/MTG_euk_master_{obs,samples,taxa}.tsv.gz  (or MTG_euk_master.rds)
## Out: `dat` (one row per sample x taxon) and `samp` (one row per sample)

## 1.1 Read ----
if (LOAD_FROM == "rds") {
  dat <- readRDS(file.path(PATH_CLEAN, "MTG_euk_master.rds"))
} else {
  ## guess_max = Inf: columns that are NA for thousands of rows (e.g. damage)
  ## would otherwise be guessed as the wrong type and silently lose values
  read_clean <- function(f){
    x <- read_tsv(file.path(PATH_CLEAN, f), guess_max = Inf,
                  show_col_types = FALSE, progress = FALSE)
    if (nrow(problems(x))) { print(problems(x)); stop("Parsing problems in ", f) }
    say("Read %s: %s rows x %d cols", f, format(nrow(x), big.mark = ","), ncol(x))
    x
  }
  obs      <- read_clean("MTG_euk_master_obs.tsv.gz")
  samp_tbl <- read_clean("MTG_euk_master_samples.tsv.gz")
  tax_tbl  <- read_clean("MTG_euk_master_taxa.tsv.gz")
  
  dat <- obs |>
    left_join(samp_tbl, by = "label") |>
    left_join(tax_tbl, by = "taxid")
  stopifnot(nrow(dat) == nrow(obs))          # a join must never multiply rows
  rm(obs, samp_tbl, tax_tbl)
}
dat <- dat |> mutate(batch = factor(batch))

## 1.2 Checks ----
stopifnot(!anyDuplicated(paste(dat$label, dat$taxid)))    # one row per sample x taxon
if (any(str_detect(dat$label, "NTC|PTC")))
  stop("Control libraries are in the data -- this should be the clean dataset.")
stopifnot(is.numeric(dat$n_reads), is.numeric(dat$A), is.numeric(dat$damage),
          is.logical(dat$is_ancient), all(str_c("in_", names(SUBSETS)) %in% names(dat)))
say("Checks passed: one row per sample x taxon, no controls, column types as expected.")

## 1.3 Samples ----
samp <- dat |>
  distinct(label, core, site_name, batch, depth_cm, age_yrBP, reads_premap) |>
  arrange(core, age_yrBP)
stopifnot(!anyDuplicated(samp$label))

say("DATA: %s rows, %d samples, %s taxa", format(nrow(dat), big.mark = ","),
    nrow(samp), format(n_distinct(dat$taxid), big.mark = ","))
print(samp |> summarise(samples = n(), min_age = min(age_yrBP, na.rm = TRUE),
                        max_age = max(age_yrBP, na.rm = TRUE),
                        no_age = sum(is.na(age_yrBP)), .by = core))
say("Rows per subset: %s", str_c(names(SUBSETS), " ",
                                 format(sapply(names(SUBSETS), \(s) sum(dat[[str_c("in_", s)]])), big.mark = ","),
                                 collapse = " | "))


# 2. Community matrices ---------------------------------------------------------
## The tree is cumulative (a genus row contains all its species rows), so a
## matrix uses rows of ONE rank (MATRIX_RANK) and higher groups are made by
## summing those rows, never from metaDMG's own higher rows -- decontamination
## removed some of those rows sample by sample, so they are no longer complete.
## In:  dat
## Out: MATS (matrix, lineage, sample info per subset, used by 5-7)
##      results/02_matrix_<subset>_<rank>.tsv.gz, results/02_reconciliation_<subset>.tsv

## 2.1 Helpers ----
## analysis set for one subset: dated samples, taxa inside the subtree
analysis_set <- function(d, subset_name){
  d |> filter(!is.na(core), !is.na(age_yrBP), .data[[str_c("in_", subset_name)]])
}

## rows of one rank. A node of that rank nested inside another node of the same
## rank (e.g. genus "Ogataea/Candida clade" inside genus Ogataea) is dropped:
## its reads are already in the outer node, so keeping both double-counts.
rank_rows <- function(d, rank_col = MATRIX_RANK){
  d |> filter(rank == rank_col,
              str_count(taxa_path, str_c(":", rank_col, "(;|$)")) == 1)
}

## taxon x sample read matrix. Rows are keyed by taxid (names can repeat
## across kingdoms); rownames are taxids, names live in the lineage table.
reads_matrix <- function(d, rank_col = MATRIX_RANK){
  w <- rank_rows(d, rank_col) |>
    select(taxid, label, n_reads) |>
    pivot_wider(names_from = label, values_from = n_reads, values_fill = 0)
  m <- as.matrix(w[, -1, drop = FALSE])
  rownames(m) <- w$taxid
  m
}

## 2.2 Build per subset ----
MATS <- list()
for (sub in names(SUBSETS)) {
  
  d02 <- analysis_set(dat, sub)
  n_nested <- sum(d02$rank == MATRIX_RANK) - nrow(rank_rows(d02))
  M <- reads_matrix(d02)
  if (!nrow(M)) { say("%s: no rows at rank '%s'", sub, MATRIX_RANK); next }
  
  lineage <- rank_rows(d02) |>
    distinct(taxid, name, kingdom, phylum, class, order, family, genus)
  lineage <- lineage[match(rownames(M), as.character(lineage$taxid)), ]
  stopifnot(identical(as.character(lineage$taxid), rownames(M)))
  
  MATS[[sub]] <- list(M = M, lineage = lineage,
                      meta = samp |> filter(label %in% colnames(M)))
  
  ## coverage: share of the subset's reads that sit in the matrix. The subset's
  ## own root row (e.g. Metazoa) can have been removed by decontamination in a
  ## sample; those samples are left out of this figure.
  root <- dat |> filter(taxid == SUBSETS[[sub]]) |> select(label, root_reads = n_reads)
  cover <- tibble(label = colnames(M), in_matrix = colSums(M)) |>
    inner_join(root, by = "label") |>
    mutate(pct = 100 * in_matrix / root_reads)
  
  say("%s: %d %s x %d samples | %.1f%% zeros | median %s reads per sample",
      sub, nrow(M), MATRIX_RANK, ncol(M), 100 * mean(M == 0),
      format(median(colSums(M)), big.mark = ","))
  say("   %d nested '%s' rows dropped | matrix holds a median %.1f%% of the %s reads (%d samples with a root row)",
      n_nested, MATRIX_RANK, median(cover$pct), sub, nrow(cover))
  print(lineage |> count(kingdom, sort = TRUE))
  
  ## reconciliation: matrix rows summed to phylum vs metaDMG's own phylum row.
  ## Below 1 = reads that stop between the two ranks, or genus rows removed by
  ## decontamination; above 1 = the phylum row was removed in some samples.
  recon <- inner_join(
    rank_rows(d02) |> filter(!is.na(phylum)) |> summarise(summed_up = sum(n_reads), .by = phylum),
    d02 |> filter(rank == "phylum") |> summarise(metadmg_row = sum(n_reads), .by = name) |>
      rename(phylum = name),
    by = "phylum") |>
    mutate(ratio = round(summed_up / metadmg_row, 3)) |>
    arrange(desc(metadmg_row))
  say("%s: summed '%s' rows vs metaDMG's own phylum row:", sub, MATRIX_RANK)
  print(head(recon, 8))
  
  write_tsv(recon, sprintf("results/02_reconciliation_%s.tsv", sub))
  write_tsv(bind_cols(lineage, as_tibble(M)),
            sprintf("results/02_matrix_%s_%s.tsv.gz", sub, MATRIX_RANK))
}


# 3. Damage by age --------------------------------------------------------------
## Older sediment should carry more damage. Uses MATRIX_RANK rows only, so each
## read is counted once. `damage` = A_b where the CCC fit is good (prep, 2.4).
## In:  dat
## Out: figures/03_damage_by_age_<subset>.pdf, figures/03_sample_damage_<subset>.pdf
##      results/03_sample_damage_<subset>.tsv

for (sub in names(SUBSETS)) {
  
  d03 <- rank_rows(analysis_set(dat, sub))
  fitted <- d03 |> filter(!is.na(damage))
  if (!nrow(fitted)) { say("%s: no fitted taxa", sub); next }
  lims <- range(fitted$n_reads)                     # one size scale for all panels
  
  ## 3.1 per taxon, one panel per core ----
  pdf(sprintf("figures/03_damage_by_age_%s.pdf", sub), width = 11, height = 5.5)
  par(mfrow = c(1, 3), mar = c(4.6, 4.6, 3.1, 1.1), las = 1)
  for (cc in CORE_ORDER_PLOT) {
    dd <- fitted |> filter(core == cc)
    if (!nrow(dd)) { plot.new(); title(main = str_c(cc, " -- no fits")); next }
    plot(dd$damage, dd$age_yrBP,
         ylim = rev(range(d03$age_yrBP, na.rm = TRUE)), xlim = range(fitted$damage),
         pch = 16, cex = cex_reads(dd$n_reads, lims),
         col = add.alpha(CORE_COLS[[cc]], 0.55),
         xlab = expression("Damage  (" * A[b] * ")"), ylab = "Age (cal. yr BP)",
         main = str_c(cc, "  --  ", first(dd$site_name)), bty = "n")
    abline(v = DAMAGE_THRESHOLD, lty = 2, col = "grey40")
    med <- dd |> summarise(md = median(damage), .by = age_yrBP) |> arrange(age_yrBP)
    if (nrow(med) > 2) lines(med$md, med$age_yrBP, lwd = 2)
  }
  leg_reads <- c(1e2, 1e3, 1e4, 1e5)
  legend("bottomright", legend = format(leg_reads, big.mark = ",", scientific = FALSE),
         pch = 16, col = "grey40", bty = "n", cex = 0.8, y.intersp = 1.6,
         pt.cex = cex_reads(leg_reads, lims), title = "reads")
  invisible(dev.off())
  
  ## 3.2 per sample ----
  samp_dmg <- d03 |>
    summarise(n_taxa        = n(),
              n_tested      = sum(!is.na(fit)),
              prop_good     = mean(is_true(fit == "good")),
              n_ancient     = sum(is_ancient),
              prop_ancient  = mean(is_ancient),
              median_damage = median(damage, na.rm = TRUE),
              mean_rlen     = weighted.mean(mean_rlen, n_reads, na.rm = TRUE),
              .by = c(core, label, age_yrBP, depth_cm, reads_premap))
  write_tsv(samp_dmg, sprintf("results/03_sample_damage_%s.tsv", sub))
  
  pdf(sprintf("figures/03_sample_damage_%s.pdf", sub), width = 10, height = 8)
  par(mfrow = c(2, 2), mar = c(4.6, 4.6, 2.6, 1.1), las = 1)
  xy <- function(x, xlab, main){
    plot(x, samp_dmg$age_yrBP, ylim = rev(range(samp_dmg$age_yrBP, na.rm = TRUE)),
         pch = 21, bg = CORE_COLS[samp_dmg$core], cex = 1.4,
         xlab = xlab, ylab = "Age (cal. yr BP)", main = main, bty = "n")
  }
  xy(samp_dmg$median_damage, "Median damage of fitted taxa", "(a) Damage vs age")
  legend("bottomleft", names(CORE_COLS), pt.bg = CORE_COLS, pch = 21, bty = "n")
  xy(samp_dmg$prop_ancient, "Proportion of taxa 'ancient'", "(b) Authenticated fraction")
  xy(samp_dmg$mean_rlen, "Mean read length (bp, read-weighted)", "(c) Fragment length vs age")
  plot(samp_dmg$reads_premap / 1e6, samp_dmg$prop_ancient,
       pch = 21, bg = CORE_COLS[samp_dmg$core], cex = 1.4,
       xlab = "Pre-mapping reads (millions)", ylab = "Proportion 'ancient'",
       main = "(d) Does sequencing depth drive it?", bty = "n")
  invisible(dev.off())
  
  ## 3.3 correlations ----
  say("%s -- Spearman rho: median damage ~ age %.3f | read length ~ age %.3f | prop ancient ~ depth %.3f",
      sub, rho(samp_dmg$median_damage, samp_dmg$age_yrBP),
      rho(samp_dmg$mean_rlen, samp_dmg$age_yrBP),
      rho(samp_dmg$prop_ancient, samp_dmg$reads_premap))
}


# 4. Age-damage model -----------------------------------------------------------
## Following Holman et al. 2025, Navigating Past Oceans (Mol Ecol Resour 25:e14086).
## Land-plant DNA has to be carried into marine sediment, so its damage is a
## conservative benchmark for genuinely old DNA of a given age. Genus-level
## land-plant observations give a damage envelope (min / median / max) through
## time; any other observation is authenticated if its damage reaches the plant
## minimum for its age. A linear model with a prediction interval is fitted
## alongside as a smoother alternative (AD_RULE picks which one decides).
## In:  dat
## Out: `ad_status` / `ad_pass` columns on dat (used in 8)
##      figures/04_age_damage_model.pdf
##      results/04_reference.tsv, 04_envelope.tsv, 04_tests.tsv, 04_genus_summary.tsv

## 4.1 Reference observations ----
ad_dat <- dat |>
  filter(rank == AD_RANK, !is.na(age_yrBP), !is.na(core)) |>
  mutate(ad_value = .data[[AD_METRIC]],
         is_ref   = str_detect(taxa_path, str_c("(^|;)", AD_REF_TAXID, ":")) &
           !name %in% AD_REF_EXCLUDE)

ref <- ad_dat |>
  filter(is_ref, n_reads > AD_REF_MIN_READS, is_true(Zfit >= AD_MIN_ZFIT),
         !AD_REQUIRE_GOOD_FIT | is_true(fit == "good"), !is.na(ad_value))

say("REFERENCE: %d observations of %d land-plant genera in %d samples (%s)",
    nrow(ref), n_distinct(ref$name), n_distinct(ref$label),
    str_c(names(table(ref$core)), " ", table(ref$core), collapse = ", "))
say("Land-plant %s observations before the read and Zfit filters: %d", AD_RANK, sum(ad_dat$is_ref))
say("Excluded genera present in the data: %s",
    str_c(intersect(AD_REF_EXCLUDE, ad_dat$name), collapse = ", "))
say("Reference genera (observations):")
print(ref |> count(name, sort = TRUE), n = 30)
if (nrow(ref) < 10) warning("Fewer than 10 reference observations -- the model will not be meaningful.")

## 4.2 Envelope by age bin (paper method) ----
env <- ref |>
  mutate(age_bin = round(age_yrBP / AD_BIN) * AD_BIN) |>
  summarise(n_ref = n(), n_genera = n_distinct(name),
            dmg_min = min(ad_value), dmg_median = median(ad_value), dmg_max = max(ad_value),
            .by = age_bin) |>
  arrange(age_bin) |>
  mutate(used = n_ref >= AD_MIN_PER_BIN)
env_used <- env |> filter(used)

say("ENVELOPE: %d bins of %d yr, %d with >= %d reference observations (used)",
    nrow(env), AD_BIN, nrow(env_used), AD_MIN_PER_BIN)
print(env, n = Inf)

## envelope value at any age: linear between bin centres, flat for half a bin
## beyond the first and last, NA further out (no reference there)
env_at <- function(age, col){
  if (nrow(env_used) < 2) return(rep(NA_real_, length(age)))
  y <- approx(env_used$age_bin, env_used[[col]], xout = age, rule = 2)$y
  y[age < min(env_used$age_bin) - AD_BIN / 2 | age > max(env_used$age_bin) + AD_BIN / 2] <- NA
  y
}

## 4.3 Linear model alternative ----
## damage ~ age over the reference observations; the lower prediction bound is
## the minimum expected damage. Observations in one sample share a history, so
## they are not independent and the interval is somewhat too narrow.
ad_lm <- lm(ad_value ~ age_yrBP, data = ref)
ref_age_range <- range(ref$age_yrBP)
lm_at <- function(age, which){
  y <- predict(ad_lm, newdata = data.frame(age_yrBP = age),
               interval = "prediction", level = AD_PI_LEVEL)[, which]
  y[age < ref_age_range[1] | age > ref_age_range[2]] <- NA     # no extrapolation
  y
}
s <- summary(ad_lm)
say("LINEAR MODEL: %s = %.4f + %.5f per 1,000 yr | R2 = %.3f | p = %.2g | n = %d",
    AD_METRIC, coef(ad_lm)[1], 1000 * coef(ad_lm)[2], s$r.squared,
    coef(s)[2, 4], nrow(ref))

## 4.4 Test every other observation ----
tests <- ad_dat |>
  filter(!is_ref, n_reads >= AD_TEST_MIN_READS, !is.na(ad_value)) |>
  mutate(env_min = env_at(age_yrBP, "dmg_min"),
         env_med = env_at(age_yrBP, "dmg_median"),
         env_max = env_at(age_yrBP, "dmg_max"),
         lm_lwr  = lm_at(age_yrBP, "lwr"),
         status_env = case_when(is.na(env_min)     ~ "no_reference",
                                ad_value < env_min ~ "below_min",
                                ad_value > env_max ~ "above_max",
                                TRUE               ~ "within"),
         status_lm  = case_when(is.na(lm_lwr)      ~ "no_reference",
                                ad_value < lm_lwr  ~ "below_min",
                                TRUE               ~ "pass"),
         ad_status  = if (AD_RULE == "envelope") status_env else status_lm,
         ad_pass    = case_when(ad_status == "no_reference" ~ NA,
                                ad_status == "below_min"    ~ FALSE,
                                TRUE                        ~ TRUE))

say("TESTED: %s %s observations with >= %d reads (rule = '%s')",
    format(nrow(tests), big.mark = ","), AD_RANK, AD_TEST_MIN_READS, AD_RULE)
say("Envelope (rows) vs linear model (columns):")
print(table(envelope = tests$status_env, lm = tests$status_lm))

say("Outcome by kingdom (pass = damage reaches the minimum expected for its age):")
print(tests |>
        summarise(tested = n(), pass = sum(is_true(ad_pass)),
                  fail = sum(ad_pass %in% FALSE), no_reference = sum(is.na(ad_pass)),
                  .by = kingdom) |>
        mutate(pct_pass = round(100 * pass / (pass + fail), 1)) |>
        arrange(desc(tested)), n = 15)

## does passing just track read count? (the same depth question as 3.3)
say("Pass rate by read count:")
print(tests |>
        filter(!is.na(ad_pass)) |>
        mutate(reads = cut(n_reads, c(100, 300, 1e3, 1e4, Inf), include.lowest = TRUE,
                           dig.lab = 6)) |>
        summarise(n = n(), pct_pass = round(100 * mean(ad_pass), 1), .by = reads) |>
        arrange(reads))

genus_sum <- tests |>
  summarise(n_tested = n(), n_pass = sum(is_true(ad_pass)),
            n_fail = sum(ad_pass %in% FALSE), n_noref = sum(is.na(ad_pass)),
            oldest_pass = suppressWarnings(max(age_yrBP[is_true(ad_pass)])),
            total_reads = sum(n_reads), .by = c(kingdom, phylum, name, in_metazoa)) |>
  mutate(oldest_pass = if_else(is.finite(oldest_pass), oldest_pass, NA_real_)) |>
  arrange(desc(n_pass), desc(total_reads))
say("Metazoan genera authenticated in at least one sample: %d of %d tested",
    sum(genus_sum$in_metazoa & genus_sum$n_pass > 0), sum(genus_sum$in_metazoa))
print(genus_sum |> filter(in_metazoa) |> select(-in_metazoa) |> head(20), n = 20)

## 4.5 Add to dat ----
## ad_status: "reference" for the plants used, the test outcome for tested rows,
## NA for everything else (other ranks, or too few reads)
dat <- dat |>
  left_join(bind_rows(tests |> select(label, taxid, ad_status, ad_pass),
                      ref   |> transmute(label, taxid, ad_status = "reference", ad_pass = NA)),
            by = c("label", "taxid"))
stopifnot(!anyDuplicated(paste(dat$label, dat$taxid)))

## 4.6 Figure ----
draw_model <- function(){
  if (nrow(env_used) >= 2) {
    lines(env_used$age_bin, env_used$dmg_max,    col = "#C0392B", lwd = 2)
    lines(env_used$age_bin, env_used$dmg_median, col = "#E6B800", lwd = 2)
    lines(env_used$age_bin, env_used$dmg_min,    col = "#2E8B57", lwd = 2)
  }
  a <- seq(ref_age_range[1], ref_age_range[2], length.out = 100)
  lines(a, lm_at(a, "fit"), col = "grey30", lwd = 1.5, lty = 2)
  lines(a, lm_at(a, "lwr"), col = "grey30", lwd = 1, lty = 3)
}
model_legend <- function(){
  legend("topleft", bty = "n", cex = 0.75,
         legend = c("plant max", "plant median", "plant min", "linear model",
                    sprintf("lower %d%% PI", round(100 * AD_PI_LEVEL))),
         col = c("#C0392B", "#E6B800", "#2E8B57", "grey30", "grey30"),
         lwd = c(2, 2, 2, 1.5, 1), lty = c(1, 1, 1, 2, 3))
}
lims <- range(c(ref$n_reads, tests$n_reads))
ylim <- range(c(0, ref$ad_value, tests$ad_value[is_true(tests$in_metazoa)]), na.rm = TRUE)

pdf("figures/04_age_damage_model.pdf", width = 10, height = 6.5)
par(mar = c(4.6, 4.6, 3.1, 1.1), las = 1)

## page 1: the reference plants and the model
plot(ref$age_yrBP, ref$ad_value, pch = 16, cex = cex_reads(ref$n_reads, lims),
     col = add.alpha(CORE_COLS[ref$core], 0.6), ylim = ylim, bty = "n",
     xlab = "Age (cal. yr BP)", ylab = sprintf("Damage (%s)", AD_METRIC),
     main = sprintf("Reference: land-plant %s observations (> %d reads, Zfit >= %g)",
                    AD_RANK, AD_REF_MIN_READS, AD_MIN_ZFIT))
draw_model(); model_legend()
legend("topright", names(CORE_COLS), col = CORE_COLS, pch = 16, bty = "n", cex = 0.75)

## page 2: metazoan observations tested against it, labelled when outside the envelope
mz <- tests |> filter(in_metazoa)
plot(mz$age_yrBP, mz$ad_value, pch = 16, cex = cex_reads(mz$n_reads, lims),
     col = ifelse(is_true(mz$ad_pass), add.alpha("grey20", 0.6), add.alpha("grey70", 0.6)),
     ylim = ylim, bty = "n", xlab = "Age (cal. yr BP)", ylab = sprintf("Damage (%s)", AD_METRIC),
     main = sprintf("Metazoan %s observations (>= %d reads): dark = authenticated (rule '%s')",
                    AD_RANK, AD_TEST_MIN_READS, AD_RULE))
draw_model(); model_legend()
out <- mz |> filter(status_env %in% c("below_min", "above_max")) |>
  slice_max(n_reads, n = 60, with_ties = FALSE)       # label at most 60
if (nrow(out)) text(out$age_yrBP, out$ad_value, out$name, cex = 0.45, pos = 4, font = 3)
invisible(dev.off())

## 4.7 Write ----
write_tsv(ref |> select(label, core, age_yrBP, taxid, name, family, n_reads, Zfit, fit, ad_value),
          "results/04_reference.tsv")
write_tsv(env, "results/04_envelope.tsv")
write_tsv(tests |> select(label, core, age_yrBP, taxid, name, kingdom, phylum, in_metazoa,
                          n_reads, Zfit, fit, ad_value, env_min, env_med, env_max, lm_lwr,
                          status_env, status_lm, ad_status, ad_pass),
          "results/04_tests.tsv")
write_tsv(genus_sum, "results/04_genus_summary.tsv")


# 5. Taxonomy barplots ----------------------------------------------------------
## Three stacked-proportion panels (PC014 top, PC012, GC017 bottom) on one
## binned-age axis, ribbons bridging unsampled bins; one figure per rank per
## subset. Stacks RAW READS: there is no reference length, so large genomes are
## over-represented.
## In:  MATS (from 2)
## Out: figures/05_taxonomy_<subset>_<rank>.pdf, results/05_composition_<subset>_<rank>.rds

## 5.1 Helpers ----
## one rowsum() per rank (equivalent to CountTable(..., output = "Abundance"))
CountTableFast <- function(in.taxonomy, in.data){
  in.taxonomy[is.na(in.taxonomy)] <- ""
  as.data.frame(rowsum(as.matrix(in.data), group = in.taxonomy, reorder = TRUE))
}

## lumps anything under minAbun of its sample into "Others" (per-sample threshold)
minAbundance <- function(inputtable, minAbun = 0.01){
  others <- rep(0, ncol(inputtable))
  for (col in seq_len(ncol(inputtable))) {
    below <- inputtable[, col] < sum(inputtable[, col]) * minAbun
    others[col] <- sum(inputtable[below, col])
    inputtable[below, col] <- 0
  }
  inputtable <- rbind(inputtable, Others = others)
  inputtable[rowSums(inputtable) != 0, , drop = FALSE]
}

## translucent ribbons linking adjacent non-empty bars
connect_observed <- function(M, bp, cols, alpha = 0.35, minval = 0){
  M[is.na(M)] <- 0
  obs <- which(colSums(M) > 0)
  if (length(obs) < 2) return(invisible(NULL))
  cs <- apply(M, 2, cumsum)
  bt <- rbind(0, cs[-nrow(M), , drop = FALSE])
  for (r in seq_len(nrow(M))) {
    for (k in seq_len(length(obs) - 1)) {
      i <- obs[k]; j <- obs[k + 1]
      if (M[r, i] <= minval && M[r, j] <= minval) next
      polygon(x = c(bp[i], bp[i], bp[j], bp[j]),
              y = c(bt[r, i], cs[r, i], cs[r, j], bt[r, j]),
              col = adjustcolor(cols[r], alpha.f = alpha), border = NA)
    }
  }
  invisible(NULL)
}

## one column per age bin for a core; samples sharing a bin are averaged
make_core_agegrid <- function(core_id, M, map, bins){
  out <- sapply(bins, function(b){
    smps <- map$label[map$core == core_id & map$age_bin == b]
    smps <- smps[smps %in% colnames(M)]
    if (!length(smps)) rep(0, nrow(M)) else rowMeans(M[, smps, drop = FALSE])
  })
  rownames(out) <- rownames(M); colnames(out) <- bins
  out
}

getPalette <- colorRampPalette(brewer.pal(9, "Set1"))
XPAD       <- 60                       # right-hand padding, in bar-width units
RANKS_BAR  <- c("phylum", "class", "order", "family", "genus")

## 5.2 Shared age axis ----
age_map  <- samp |> filter(!is.na(age_yrBP)) |>
  mutate(age_bin = round(age_yrBP / AGE_BIN) * AGE_BIN)
all_bins <- seq(min(age_map$age_bin), max(age_map$age_bin), by = AGE_BIN)
say("Age axis: %d bins of %d yr (%d to %d yr BP), %d occupied",
    length(all_bins), AGE_BIN, min(all_bins), max(all_bins), n_distinct(age_map$age_bin))
collide <- age_map |> count(core, age_bin) |> filter(n > 1)
if (nrow(collide)) {
  say("%d bins hold >1 sample of one core and are averaged (reduce AGE_BIN to avoid):", nrow(collide))
  print(collide)
}

## 5.3 Barplots ----
for (sub in names(MATS)) {
  
  M <- MATS[[sub]]$M
  lineage <- MATS[[sub]]$lineage
  
  for (rk in RANKS_BAR) {
    
    taxvec <- as.character(lineage[[rk]])
    taxvec[is.na(taxvec) | taxvec == ""] <- "Unresolved"
    
    ## aggregate -> lump rare -> cap the number of groups -> proportions
    A <- minAbundance(CountTableFast(taxvec, M), minAbun = MIN_ABUNDANCE)
    if (nrow(A) > MAX_GROUPS + 1) {
      ## rank by mean RELATIVE abundance so deep libraries don't decide the ranking
      score <- rowMeans(prop.table(as.matrix(A), margin = 2), na.rm = TRUE)
      score["Others"] <- -Inf
      keep  <- names(sort(score, decreasing = TRUE))[seq_len(MAX_GROUPS)]
      A <- rbind(A[rownames(A) %in% keep, , drop = FALSE],
                 Others = colSums(A[!rownames(A) %in% keep, , drop = FALSE]))
    }
    A2  <- prop.table(as.matrix(A[, sort(colnames(A))]), margin = 2)
    A2r <- A2[nrow(A2):1, , drop = FALSE]
    pal <- getPalette(nrow(A2r))
    say("%s / %-7s -> %d groups", sub, rk, nrow(A2))
    
    core_mats <- setNames(lapply(CORE_ORDER_PLOT, make_core_agegrid,
                                 M = A2r, map = age_map, bins = all_bins), CORE_ORDER_PLOT)
    
    pdf(sprintf("figures/05_taxonomy_%s_%s.pdf", sub, rk), width = 10, height = 6.5)
    par(mfrow = c(length(CORE_ORDER_PLOT), 1), mar = c(0.2, 4.1, 0.5, 4.1),
        oma = c(6, 0, 2, 0), xpd = NA, las = 1)
    for (idx in seq_along(CORE_ORDER_PLOT)) {
      cc  <- CORE_ORDER_PLOT[idx]
      mat <- core_mats[[cc]]
      mat[, colSums(mat, na.rm = TRUE) == 0] <- NA            # blank unsampled bins
      bp <- barplot(mat, col = pal, space = 0, width = 30, ylim = c(0, 1),
                    xlim = c(0, ncol(mat) * 30 + XPAD), border = NA, xaxt = "n", yaxt = "n")
      connect_observed(M = mat, bp = bp, cols = pal, alpha = 0.70)
      barplot(mat, col = pal, space = 0, width = 30, ylim = c(0, 1),
              border = NA, xaxt = "n", yaxt = "n", add = TRUE)
      axis(4, at = c(0, 0.5, 1), pos = ncol(mat) * 30 + 6, las = 1,
           tcl = -0.25, mgp = c(3, 0.4, 0), cex.axis = 0.8)
      mtext(cc, side = 4, line = 1.4, las = 0, cex = 0.9)
      if (idx == length(CORE_ORDER_PLOT)) {
        tick_bins <- seq(0, max(all_bins), by = 2000)
        tick_pos  <- bp[match(tick_bins, all_bins)]
        axis(1, at = tick_pos[!is.na(tick_pos)], labels = tick_bins[!is.na(tick_pos)], cex.axis = 1.1)
        mtext("Age (cal. yr BP)", side = 1, line = 3.2, cex = 0.95)
      }
      if (idx == 1) mtext(sprintf("%s -- composition by %s (reads)", sub, rk), side = 3, line = 0.5)
    }
    ## legend on its own page
    par(mfrow = c(1, 1), mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0))
    plot.new()
    nleg <- nrow(A2r)
    legend("center", legend = rev(rownames(A2r)), fill = rev(pal), border = NA,
           bty = "n", y.intersp = 0.9, title = paste("Rank:", rk),
           ncol = if (nleg > 40) 4 else if (nleg > 20) 3 else 2,
           cex  = if (nleg > 40) 0.5 else if (nleg > 20) 0.65 else 0.85)
    invisible(dev.off())
    
    saveRDS(A2, sprintf("results/05_composition_%s_%s.rds", sub, rk))
  }
}


# 6. Alpha diversity ------------------------------------------------------------
## Observed richness, then Hill numbers rarefied to RARE_DEPTH. Observed
## richness is not comparable across library sizes; 6.2 shows how much depth matters.
## In:  MATS (from 2)
## Out: figures/06_alpha_<subset>.pdf
##      results/06_richness_observed_<subset>.tsv, 06_hill_rarefied_<subset>.tsv

## 6.1 Hill numbers ----
## q0 richness, q1 exp(Shannon), q2 inverse Simpson
hill_3 <- function(v){
  v <- v[v > 0]
  if (!length(v)) return(c(q0 = NA, q1 = NA, q2 = NA))
  p <- v / sum(v)
  c(q0 = length(v), q1 = exp(-sum(p * log(p))), q2 = 1 / sum(p^2))
}

## 6.2 Per subset ----
for (sub in names(MATS)) {
  
  M    <- MATS[[sub]]$M
  meta <- MATS[[sub]]$meta
  lib  <- colSums(M)
  
  ## observed richness and the depth question
  rich <- tibble(label = colnames(M), rich_obs = colSums(M > 0), lib_reads = lib) |>
    left_join(meta, by = "label")
  write_tsv(rich, sprintf("results/06_richness_observed_%s.tsv", sub))
  
  say("%s -- Spearman rho: richness ~ pre-mapping reads %.3f | richness ~ age %.3f",
      sub, rho(rich$rich_obs, rich$reads_premap), rho(rich$rich_obs, rich$age_yrBP))
  if (sum(complete.cases(rich$rich_obs, rich$age_yrBP, rich$reads_premap)) > 5) {
    r1 <- resid(lm(rich_obs ~ log10(reads_premap), data = rich, na.action = na.exclude))
    r2 <- resid(lm(age_yrBP ~ log10(reads_premap), data = rich, na.action = na.exclude))
    say("%s -- richness ~ age with log10(depth) removed from both: %.3f", sub, rho(r1, r2))
  }
  
  ## rarefaction depth scan
  scan <- tibble(depth = c(1e3, 5e3, 1e4, 2.5e4, 5e4, 1e5)) |>
    mutate(samples_kept = map_int(depth, ~ sum(lib >= .x)),
           pct_samples  = round(100 * samples_kept / length(lib), 1))
  say("%s -- rarefaction depth scan (reads per sample at rank '%s'):", sub, MATRIX_RANK)
  print(scan)
  say("   RARE_DEPTH = %s keeps %d of %d samples; %s would keep 90%%.",
      format(RARE_DEPTH, big.mark = ","), sum(lib >= RARE_DEPTH), length(lib),
      format(round(quantile(lib, 0.10)), big.mark = ","))
  
  ## rarefied Hill numbers, averaged over N_RAREFY_DRAWS draws
  M_r  <- M[, lib >= RARE_DEPTH, drop = FALSE]
  hill <- NULL
  if (ncol(M_r) >= 3) {
    set.seed(RARE_SEED)
    hill <- map(seq_len(N_RAREFY_DRAWS), function(i){
      r <- t(suppressWarnings(rrarefy(t(M_r), sample = RARE_DEPTH)))
      as_tibble(t(apply(r, 2, hill_3)), rownames = "label")
    }) |>
      list_rbind() |>
      summarise(across(c(q0, q1, q2), mean), .by = label) |>
      left_join(meta, by = "label")
    write_tsv(hill, sprintf("results/06_hill_rarefied_%s.tsv", sub))
  } else say("%s -- only %d samples reach RARE_DEPTH; rarefied panels skipped.", sub, ncol(M_r))
  
  ## plots: (a)-(d) downcore, (e) depth, (f) batch
  pdf(sprintf("figures/06_alpha_%s.pdf", sub), width = 11, height = 7)
  par(mfrow = c(2, 3), mar = c(4.6, 4.6, 2.8, 1.1), las = 1)
  downcore <- function(x, xlab, main, df){
    plot(x, df$age_yrBP, ylim = rev(range(df$age_yrBP, na.rm = TRUE)),
         pch = 21, bg = CORE_COLS[df$core], cex = 1.3,
         xlab = xlab, ylab = "Age (cal. yr BP)", main = main, bty = "n")
  }
  downcore(rich$rich_obs, "taxa detected", "(a) Observed richness", rich)
  legend("bottomright", names(CORE_COLS), pt.bg = CORE_COLS, pch = 21, bty = "n")
  if (is.null(hill)) {
    for (i in 1:3) { plot.new(); title(main = "(rarefaction skipped)") }
  } else {
    downcore(hill$q0, "q0", sprintf("(b) Richness at %s reads", format(RARE_DEPTH, big.mark = ",")), hill)
    downcore(hill$q1, "q1 = exp(Shannon)", "(c) Rarefied q1", hill)
    downcore(hill$q2, "q2 = inv. Simpson", "(d) Rarefied q2", hill)
  }
  plot(rich$reads_premap / 1e6, rich$rich_obs, pch = 21, bg = CORE_COLS[rich$core], cex = 1.3,
       xlab = "Pre-mapping reads (millions)", ylab = "taxa detected",
       main = "(e) Richness vs sequencing depth", bty = "n")
  boxplot(rich_obs ~ batch, data = rich, col = "grey90", border = "grey30",
          xlab = "Sequencing batch", ylab = "taxa detected", main = "(f) Batch effect?")
  invisible(dev.off())
}


# 7. Beta diversity -------------------------------------------------------------
## nMDS and PERMANOVA per subset. Watch the stress (> 0.2 is unreliable), the
## sequencing-depth term in the PERMANOVA, and betadisper (unequal spread
## between cores can look like a core effect).
## In:  MATS (from 2)
## Out: figures/07_nmds_<subset>.pdf, results/07_ordinations.rds

run_nmds <- function(X, method, binary, tag, sub){
  X <- t(X)
  X <- X[rowSums(X) > 0, , drop = FALSE]
  if (nrow(X) < 4) return(NULL)
  d <- vegdist(X, method = method, binary = binary)
  set.seed(RARE_SEED)
  ord <- metaMDS(d, k = 2, trymax = 200, trace = FALSE)
  say("%-10s %-34s stress = %.3f (%d samples)", sub, tag, ord$stress, nrow(X))
  list(ord = ord, dist = d, tag = tag, samples = rownames(X))
}

plot_ord <- function(o, meta, colour_by){
  sc <- as_tibble(scores(o$ord, display = "sites"), rownames = "label") |>
    left_join(meta, by = "label")
  bg <- if (colour_by == "core") CORE_COLS[sc$core] else {
    pal <- colorRampPalette(c("#FFE9B0", "#B04035", "#3B0D0C"))(100)
    replace_na(pal[cut(sc$age_yrBP, breaks = 100, labels = FALSE)], "grey70")
  }
  plot(sc$NMDS1, sc$NMDS2, type = "n", bty = "n", xlab = "nMDS1", ylab = "nMDS2",
       main = sprintf("%s\nstress = %.3f, coloured by %s", o$tag, o$ord$stress, colour_by))
  for (cc in unique(na.omit(sc$core))) {
    s <- sc |> filter(core == cc) |> arrange(age_yrBP)       # each core joined in age order
    lines(s$NMDS1, s$NMDS2, col = add.alpha(CORE_COLS[[cc]], 0.35), lwd = 1.5)
  }
  points(sc$NMDS1, sc$NMDS2, pch = 21, bg = bg, cex = 1.4)
}

ORDS <- list()
for (sub in names(MATS)) {
  
  M    <- MATS[[sub]]$M
  meta <- MATS[[sub]]$meta
  if (ncol(M) < 4) { say("%s: too few samples for an ordination", sub); next }
  
  ## 7.1 inputs: proportions (depth removed) and a rarefied matrix ----
  P   <- prop.table(M, margin = 2)
  M_r <- M[, colSums(M) >= RARE_DEPTH, drop = FALSE]
  set.seed(RARE_SEED)
  R <- if (ncol(M_r) >= 4) t(suppressWarnings(rrarefy(t(M_r), sample = RARE_DEPTH))) else NULL
  
  ## 7.2 nMDS ----
  ords <- compact(list(
    bray = run_nmds(P, "bray",    FALSE, "Bray-Curtis, proportions", sub),
    jacc = run_nmds(P, "jaccard", TRUE,  "Jaccard, NOT depth-controlled", sub),
    rare = if (!is.null(R)) run_nmds(R, "jaccard", TRUE, "Jaccard, rarefied", sub)
  ))
  ORDS[[sub]] <- ords
  if (!length(ords)) next
  
  pdf(sprintf("figures/07_nmds_%s.pdf", sub), width = 4 * length(ords), height = 8)
  par(mfrow = c(2, length(ords)), mar = c(4.6, 4.6, 4.1, 1.1), las = 1)
  for (o in ords) plot_ord(o, meta, "core")
  for (o in ords) plot_ord(o, meta, "age")
  invisible(dev.off())
  
  ## 7.3 PERMANOVA, with sequencing depth as a competing term ----
  for (o in ords) {
    md <- meta[match(o$samples, meta$label), ]
    ok <- complete.cases(md$core, md$age_yrBP, md$reads_premap)
    if (sum(ok) < 6 || n_distinct(md$core[ok]) < 2) next
    set.seed(RARE_SEED)
    a <- adonis2(as.dist(as.matrix(o$dist)[ok, ok]) ~ core + age_yrBP + log10(reads_premap),
                 data = md[ok, ], permutations = 999, by = "margin")
    say("PERMANOVA -- %s / %s", sub, o$tag)
    print(a)
  }
  
  ## 7.4 dispersion between cores (first ordination) ----
  o  <- ords[[1]]
  md <- meta[match(o$samples, meta$label), ]
  if (n_distinct(md$core) > 1 && all(table(md$core) > 1)) {
    say("BETADISPER -- %s / %s", sub, o$tag)
    print(anova(betadisper(o$dist, group = md$core)))
  }
}
saveRDS(ORDS, "results/07_ordinations.rds")


# 8. Taxa of interest -----------------------------------------------------------
## Relative abundance = reads per million pre-mapping reads, on a full
## sample x genus grid so non-detections are real zeros.
## Symbols: filled = authenticated by the age-damage model (4), open = detected
## but not authenticated (failed, or too few reads to test), x = not detected.
## In:  dat (with ad_pass from 4)
## Out: figures/08_genus_<name>.pdf (one per TAXA_FOCUS), 08_taxa_stack.pdf,
##      08_taxa_stack_log10.pdf, results/08_metazoan_genera.tsv

## 8.1 Grid ----
gen <- rank_rows(dat, "genus")
hits <- gen |>
  filter(in_metazoa, name %in% TAXA_FOCUS) |>
  select(label, name, n_reads, ad_pass, is_ancient)
say("Focus genera found: %s", str_c(intersect(TAXA_FOCUS, hits$name), collapse = ", "))
if (length(setdiff(TAXA_FOCUS, hits$name)))
  say("NOT found: %s", str_c(setdiff(TAXA_FOCUS, hits$name), collapse = ", "))

grid <- expand_grid(label = samp$label, name = TAXA_FOCUS) |>
  left_join(samp |> select(label, core, age_yrBP, reads_premap), by = "label") |>
  left_join(hits, by = c("label", "name")) |>
  filter(!is.na(age_yrBP)) |>
  mutate(n_reads  = replace_na(n_reads, 0),
         detected = n_reads > 0,
         ppm      = 1e6 * n_reads / reads_premap,
         pch      = case_when(!detected ~ 4, is_true(ad_pass) ~ 16, TRUE ~ 1)) |>
  arrange(age_yrBP)

FLOOR <- min(grid$ppm[grid$ppm > 0]) / 2        # zeros sit here on log axes
grid  <- grid |> mutate(lg = log10(pmax(ppm, FLOOR)))
say("Grid: %d samples x %d genera; %d detections, %d authenticated",
    n_distinct(grid$label), length(TAXA_FOCUS), sum(grid$detected), sum(grid$pch == 16))

pch_legend <- function(pos = "topright")
  legend(pos, c("authenticated", "detected", "not detected", names(CORE_COLS)),
         pch = c(16, 1, 4, rep(15, length(CORE_COLS))),
         col = c("grey30", "grey30", "grey30", CORE_COLS), bty = "n", cex = 0.75)

## 8.2 One figure per genus ----
for (g in intersect(TAXA_FOCUS, hits$name)) {
  s <- grid |> filter(name == g)
  pdf(sprintf("figures/08_genus_%s.pdf", g), width = 10, height = 8)
  par(mfrow = c(2, 1), mar = c(4, 4.5, 2, 1), mgp = c(2.6, 0.8, 0), las = 1)
  plot(s$age_yrBP, s$ppm, col = CORE_COLS[s$core], pch = s$pch, cex = 1.6, bty = "n",
       xlab = "Age (cal. yr BP)", ylab = "Reads per million", main = g, font.main = 3)
  pch_legend()
  plot(s$age_yrBP, s$lg, col = CORE_COLS[s$core], pch = s$pch, cex = 1.6, bty = "n",
       xlab = "Age (cal. yr BP)", ylab = "log10 reads per million")
  abline(h = log10(FLOOR), col = "grey85", lty = 3)
  invisible(dev.off())
}

## 8.3 Stacked panels ----
stack_plot <- function(file, ycol, ylab, shared_y){
  pdf(file, width = 6.5, height = 10)
  par(mfrow = c(length(TAXA_FOCUS), 1), mar = c(0, 4, 0, 1), oma = c(4, 1, 1, 1),
      mgp = c(2.2, 0.6, 0), las = 1, tcl = -0.3, cex.axis = 0.7)
  for (i in seq_along(TAXA_FOCUS)) {
    s <- grid |> filter(name == TAXA_FOCUS[i])
    ylim <- if (shared_y) range(grid[[ycol]]) else c(0, max(s[[ycol]], 1e-9))
    plot(s$age_yrBP, s[[ycol]], type = "n", xaxt = "n", xlab = "", ylab = "",
         xlim = rev(range(grid$age_yrBP)), ylim = ylim, frame.plot = FALSE)
    if (ycol == "lg") abline(h = log10(FLOOR), col = "grey85", lty = 3)
    for (cc in names(CORE_COLS)) {
      z <- s |> filter(core == cc)
      lines(z$age_yrBP, z[[ycol]], col = CORE_COLS[cc])
      points(z$age_yrBP, z[[ycol]], col = CORE_COLS[cc], pch = z$pch, cex = 0.6)
    }
    mtext(TAXA_FOCUS[i], side = 3, line = -1.3, adj = 0.02, cex = 0.6, font = 3)
    if (i == length(TAXA_FOCUS)) axis(1)
  }
  mtext("Age (cal. yr BP)", side = 1, line = 2.4, outer = TRUE, cex = 0.9)
  mtext(ylab, side = 2, line = -0.5, outer = TRUE, cex = 0.9, las = 0)
  invisible(dev.off())
}
stack_plot("figures/08_taxa_stack.pdf", "ppm", "Reads per million pre-mapping", shared_y = FALSE)
stack_plot("figures/08_taxa_stack_log10.pdf", "lg", "log10 reads per million pre-mapping", shared_y = TRUE)

## 8.4 Metazoan genus table ----
mz_tab <- gen |>
  filter(in_metazoa, !is.na(core), !is.na(age_yrBP)) |>
  mutate(ppm = 1e6 * n_reads / reads_premap) |>
  summarise(phylum = first(phylum), class = first(class),
            total_reads = sum(n_reads), max_ppm = signif(max(ppm), 3),
            n_samples = n_distinct(label), n_cores = n_distinct(core),
            n_tested = sum(!is.na(ad_pass)), n_authenticated = sum(is_true(ad_pass)),
            n_is_ancient = sum(is_ancient),
            oldest_authenticated = suppressWarnings(max(age_yrBP[is_true(ad_pass)])),
            .by = c(taxid, name)) |>
  mutate(oldest_authenticated = if_else(is.finite(oldest_authenticated), oldest_authenticated, NA_real_)) |>
  arrange(desc(total_reads))
write_tsv(mz_tab, "results/08_metazoan_genera.tsv")
say("Metazoan genera: %d (%d authenticated in at least one sample). Top %d by reads:",
    nrow(mz_tab), sum(mz_tab$n_authenticated > 0), min(TOP_GENERA, nrow(mz_tab)))
print(head(mz_tab, TOP_GENERA), n = 30)


# 9. Done -----------------------------------------------------------------------
say("Figures written: %s", str_c(list.files("figures", pattern = "^0[2-8]_"), collapse = ", "))
say("Results written: %s", str_c(list.files("results", pattern = "^0[2-8]_"), collapse = ", "))
sessionInfo()