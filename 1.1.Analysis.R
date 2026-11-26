#### WP2 eukaryote sedaDNA: main analysis ####
#### Nov 2026 ####
## Starts from the clean dataset written by 0.1.DataPrep.R (real samples only,
## blank contaminants already removed)
## Two datasets run through every analysis:
##   stringent  = only observations that pass the age-damage test
##   permissive = every observation of a genus that usually passes it
## each split into three subsets:
##   vegetation = land plants, eukaryote = NON-PLANT eukaryotes, metazoa = animals
## Each section lists what it reads (In) and writes (Out). Output file names
## start with the section number and go to figures/main and results/main
##
##  0 Setup                      5 Datasets                 10 Marine life
##  1 Data in                    6 Taxonomic overview       11 Single-sample bursts
##  2 Storegga tsunami           7 Alpha diversity          12 Climate and sea level
##  3 Age-damage model           8 Beta diversity           13 The last 2,000 years
##  4 False-signal screen        9 Vegetation               14 Write out

# 0. Setup ---------------------------------------------------------------------

## 0.1 Packages ----
suppressPackageStartupMessages(library(vegan,rioja))

## 0.2 Paths ----
PATH_CLEAN <- "cleandata"
PATH_CLIM  <- "cleandata/Climate"      # <core>_SST.csv, <core>_SAT.csv, coral_eNd_curve.csv
FIG <- "figures/main"
RES <- "results/main"
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
dir.create(RES, showWarnings = FALSE, recursive = TRUE)

## 0.3 Samples and cores ----
CORES     <- c("PC014", "PC012", "GC017")            # plotting order, always
CORE_COLS <- c(GC017 = "#D55E00", PC012 = "#0072B2", PC014 = "#009E73")
MODERN_AGE    <- -73                                 # age given to the core tops
EVENT_SAMPLES <- c("WP2.010", "WP2.021")             # Storegga tsunami layer (section 2)
DROP_EVENTS   <- TRUE     # TRUE = leave the event samples out of everything after section 2
N_NEIGH       <- 8        # neighbours each side of an event sample, by depth
POOR_LIBS     <- c("WP2.064", "WP2.065", "WP2.066", "WP2.067")   # near-empty GC017 libraries: flagged, not dropped
PERIODS <- data.frame(name = c("Mesolithic", "Neolithic", "Bronze Age", "Iron Age", "Norse & later"),
                      from = c(11700, 5650, 4150, 2750, 1150),   # approximate, cal yr BP
                      to   = c(5650, 4150, 2750, 1150, MODERN_AGE))

## 0.4 Taxonomy ----
MATRIX_RANK <- "genus"       # the ONE rank community matrices are built at
EUK_TAXID   <- 2759
PLANT_TAXID <- 3193          # Embryophyta = land plants
SEAGRASS <- c("Zostera", "Ruppia", "Posidonia", "Cymodocea", "Halophila")     # marine plants
CROPS    <- c("Zea", "Glycine", "Musa", "Cannabis",                           # found in the blanks
              "Triticum", "Vigna", "Arachis", "Cucumis", "Nicotiana")         # added Nov 2026
DROP_CROPS <- TRUE           # TRUE = crops are left out of the vegetation subset altogether

## 0.5 Age-damage model ----
AD_METRIC         <- "A"     # damage column (A = metaDMG amplitude)
AD_REF_MIN_READS  <- 500     # reference plants need MORE reads than this
AD_REQUIRE_GOOD_FIT <- TRUE  # ... and a good CCC fit (not in the paper)
AD_TEST_MIN_READS <- 100     # an observation is tested only with at least this many reads
AD_BIN            <- 500     # years per envelope bin
AD_MIN_PER_BIN    <- 3       # bins with fewer reference observations are not used
AD_PI_LEVEL       <- 0.95    # prediction interval for the "lm" rule

## 0.6 Datasets ----
PERM_MIN_TESTS <- 6          # permissive: a genus needs at least this many ancient tests
PERM_MIN_FRAC  <- 0.5        # ... and MORE than this fraction of them passing

## 0.7 False-signal screen (section 4) ----
## Section 4 always runs and always writes its list of flagged genera. This
## switch only decides whether section 5 then drops them from the six matrices.
## To see what it changes, run once with FALSE and once with TRUE and compare
## results/main/05_dataset_summary.tsv and 08_change_points.tsv.
SCREEN_FALSE_SIGNAL <- FALSE # FALSE = flag only; TRUE = also remove flagged genera in section 5
BG_MIN_READS  <- 300         # background: genus total reads at least this
BG_MIN_PREV   <- 90          # ... present in at least this many libraries
BG_MAX_RANGE  <- 0.8         # ... and log10(90th / 10th percentile of reads per million) below this
GHOST_MARKER  <- "Myosotis"  # genus whose reads switch on and off between libraries
GHOST_ON_RPM  <- 0.4         # library is "on" when the marker exceeds this many reads per million
GHOST_MIN_READS <- 100       # ghost: genus total reads at least this
GHOST_MIN_LR  <- c(median = 1.5, mean = 1.0)   # ... and log2(on / off) above these, for median and mean

## 0.8 Plots and diversity ----
AGE_BIN       <- 100         # years per bar in the barplots
MIN_ABUNDANCE <- 0.01        # groups below 1% of a sample are lumped into "Others"
MAX_GROUPS    <- 16          # most groups shown in one barplot
RANKS_BAR     <- c("group", "class", "family", "genus")
CASCADE_BIN   <- 500         # years per column in the cascade heatmap
STRAT_MIN_PCT <- 5           # rioja: a genus is drawn if it reaches this % in at least 2 samples
RARE_DEPTH    <- c(vegetation = 1000, eukaryote = 1000, metazoa = 300)   # set from the scan printed in 7.1
N_RAREFY_DRAWS <- 50
SEED          <- 12345
MIN_SHARE_READS <- 1000      # a % share is only plotted when the sample has this many reads in the subset (9, 10)
HEATH_ONSET_PCT <- 10        # heather "arrives" when it stays at or above this % of plant reads (9.2)
BURST_MIN_READS <- 1000      # a burst genus has at least this many reads ...
BURST_TOP_SHARE <- 0.5       # ... and more than this share of them in ONE sample (11)
YOUNG <- c(0, 2000)          # the two periods compared in 13.2, cal yr BP
OLD   <- c(2000, 4000)

## 0.9 Helping functions ----
say <- function(...) cat("\n>>> ", sprintf(...), "\n", sep = "")
big <- function(x) format(round(x), big.mark = ",")
print_table <- function(d) print(d, row.names = FALSE)   # a data frame without its row names

add.alpha <- function(col, alpha = 1){
  apply(sapply(col, col2rgb) / 255, 2, function(x) rgb(x[1], x[2], x[3], alpha = alpha))
}

## TRUE only where the value is really TRUE; NA counts as FALSE
is_true <- function(x) !is.na(x) & x

rho <- function(a, b) suppressWarnings(cor(a, b, method = "spearman", use = "complete.obs"))

## column proportions; an all-zero column stays zero instead of becoming NaN
props <- function(M){
  tot <- colSums(M)
  sweep(M, 2, ifelse(tot > 0, tot, 1), "/")
}

## shaded bands for the cultural periods, behind a plot with age on the x axis
draw_periods <- function(labels = FALSE){
  u <- par("usr")
  for (i in seq(2, nrow(PERIODS), by = 2))
    rect(PERIODS$from[i], u[3], PERIODS$to[i], u[4], col = "grey93", border = NA)
  if (labels) text((PERIODS$from + pmax(PERIODS$to, 0)) / 2, u[4], PERIODS$name,
                   cex = 0.6, pos = 1, col = "grey40")
}


# 1. Data in --------------------------------------------------------------------
## In:  cleandata/MTG_euk_master_{obs,samples,taxa}.tsv.gz
## Out: samp (one row per sample), gtax (one row per eukaryote genus),
##      g (one row per sample x genus), GEN (genus x sample reads), RPM (reads
##      per million library reads)

## 1.1 Read ----
read_clean <- function(f){
  x <- read.delim(gzfile(file.path(PATH_CLEAN, f)), quote = "", comment.char = "",
                  na.strings = c("", "NA"), stringsAsFactors = FALSE)
  say("Read %s: %s rows x %d cols", f, big(nrow(x)), ncol(x))
  x
}
obs  <- read_clean("MTG_euk_master_obs.tsv.gz")
samp <- read_clean("MTG_euk_master_samples.tsv.gz")
tax  <- read_clean("MTG_euk_master_taxa.tsv.gz")
obs  <- obs[, c("label", "taxid", "n_reads", "mean_rlen", AD_METRIC, "Zfit", "fit")]
names(obs)[names(obs) == AD_METRIC] <- "dmg"       # the damage value used everywhere below

stopifnot(!anyDuplicated(paste(obs$label, obs$taxid)),       # one row per sample x taxon
          !any(grepl("NTC|PTC", obs$label)),                 # no controls: this is the clean dataset
          all(obs$label %in% samp$label), all(obs$taxid %in% tax$taxid))

## 1.2 Samples ----
## sorted by core (plotting order) then age; row names = label, so that
## samp[lab, "age_yrBP"] looks a sample up directly
samp <- samp[!is.na(samp$core) & !is.na(samp$age_yrBP),
             c("label", "core", "site_name", "batch", "depth_cm", "age_yrBP", "reads_premap")]
samp <- samp[order(match(samp$core, CORES), samp$age_yrBP), ]
rownames(samp) <- samp$label
stopifnot(all(samp$core %in% CORES), all(samp$reads_premap > 0), all(EVENT_SAMPLES %in% samp$label))
samp$pm     <- samp$reads_premap / 1e6               # library size in millions
samp$modern <- samp$age_yrBP <= 0                    # core tops
samp$event  <- samp$label %in% EVENT_SAMPLES
samp$poor   <- samp$label %in% POOR_LIBS

say("SAMPLES: %d (%s)", nrow(samp), paste(CORES, table(samp$core)[CORES], collapse = ", "))
print_table(aggregate(age_yrBP ~ core, samp, function(a) round(range(a))))

## 1.3 Genus table ----
## The tree is cumulative (a genus row already contains its species), so every
## matrix is built from rows of ONE rank. A genus nested inside another genus
## (e.g. "Ogataea/Candida clade" inside Ogataea) is dropped: its reads are
## already counted in the outer one.
n_genus_in_path <- lengths(regmatches(tax$taxa_path, gregexpr(":genus(;|$)", tax$taxa_path)))
is_plant_path   <- grepl(paste0("(^|;)", PLANT_TAXID, ":"), tax$taxa_path)
keep <- tax$rank == MATRIX_RANK & n_genus_in_path == 1 & is_true(tax$in_eukaryota)
gtax <- tax[keep, c("taxid", "name", "kingdom", "phylum", "class", "order", "family")]
gtax$is_plant   <- is_plant_path[keep]
gtax$is_metazoa <- is_true(tax$in_metazoa[keep])
rownames(gtax)  <- gtax$taxid
stopifnot(!any(gtax$is_plant & gtax$is_metazoa))
say("GENERA: %s eukaryote genera = %d land plants + %s non-plants (of which %s metazoa)",
    big(nrow(gtax)), sum(gtax$is_plant), big(sum(!gtax$is_plant)), big(sum(gtax$is_metazoa)))

## 1.4 Genus observations ----
## g = long table, one row per sample x genus, with the sample and genus
## columns the later sections filter on
euk_root <- obs[obs$taxid == EUK_TAXID, ]                    # kept for the coverage check in 1.6
g <- obs[obs$taxid %in% gtax$taxid & obs$label %in% samp$label, ]
rm(obs)
i <- match(g$taxid, gtax$taxid)
g$name       <- gtax$name[i]
g$is_plant   <- gtax$is_plant[i]
g$is_metazoa <- gtax$is_metazoa[i]
j <- match(g$label, samp$label)
g$core  <- samp$core[j]
g$age   <- samp$age_yrBP[j]
g$event <- samp$event[j]

## 1.5 Matrices ----
## rows = genus taxid (names can repeat across kingdoms), columns = samples in
## samp order. Filled by (row, column) index pairs; absent = 0.
to_matrix <- function(rows){
  M <- matrix(0, nrow(gtax), nrow(samp), dimnames = list(gtax$taxid, samp$label))
  M[cbind(match(rows$taxid, gtax$taxid), match(rows$label, samp$label))] <- rows$n_reads
  M
}
GEN <- to_matrix(g)
RPM <- sweep(GEN, 2, samp$pm, "/")                   # reads per million library reads

## 1.6 Checks ----
## share of each sample's eukaryote reads that sit in a genus row
cover <- 100 * colSums(GEN) / euk_root$n_reads[match(samp$label, euk_root$label)]
say("MATRIX: %s genera x %d samples, %s reads | %.1f%% zeros | genus rows hold a median %.1f%% of eukaryote reads (range %.1f-%.1f)",
    big(nrow(GEN)), ncol(GEN), big(sum(GEN)), 100 * mean(GEN == 0),
    median(cover, na.rm = TRUE), min(cover, na.rm = TRUE), max(cover, na.rm = TRUE))


# 2. Storegga tsunami -----------------------------------------------------------
## WP2.010 (PC012, 225 cm) was taken inside the tsunami layer on purpose;
## WP2.021 (PC014, 165 cm) is dated out of sequence. Each is compared with its
## N_NEIGH nearest samples above and below, by depth. If the two samples are
## unlike their neighbours they describe the event, not the background, and
## DROP_EVENTS (0.3) leaves them out of everything after this section.
## In:  samp, gtax, g, GEN, RPM
## Out: figures/main/02_storegga.pdf, results/main/02_storegga_*.tsv
##      `use` (labels analysed from section 3 on)

## 2.1 Neighbours ----
neighbours <- function(ev){
  s  <- samp[samp$core == samp[ev, "core"] & !samp$event & !samp$modern, ]
  dz <- s$depth_cm - samp[ev, "depth_cm"]                    # negative = shallower
  above <- s$label[dz < 0][order(-dz[dz < 0])]               # nearest first
  below <- s$label[dz > 0][order(dz[dz > 0])]
  c(head(above, N_NEIGH), head(below, N_NEIGH))
}
NB <- setNames(lapply(EVENT_SAMPLES, neighbours), EVENT_SAMPLES)
for (ev in EVENT_SAMPLES)
  say("%s (%s, %g cm, %s BP) vs %s", ev, samp[ev, "core"], samp[ev, "depth_cm"],
      big(samp[ev, "age_yrBP"]), paste0(NB[[ev]], " (", samp[NB[[ev]], "depth_cm"], " cm)", collapse = ", "))

## 2.2 How much DNA ----
## reads per million, plants and non-plants: event sample against the mean of
## its neighbours. A tsunami should raise the land signal and leave the sea alone.
plant_rpm <- colSums(RPM[gtax$is_plant, ])
other_rpm <- colSums(RPM[!gtax$is_plant, ])
st_yield <- do.call(rbind, lapply(EVENT_SAMPLES, function(ev) data.frame(
  event = ev, core = samp[ev, "core"],
  plant_rpm = plant_rpm[ev], plant_neigh = mean(plant_rpm[NB[[ev]]]),
  other_rpm = other_rpm[ev], other_neigh = mean(other_rpm[NB[[ev]]]),
  plant_share = sum(GEN[gtax$is_plant, ev]) / sum(GEN[, ev]))))
st_yield$plant_fold <- st_yield$plant_rpm / st_yield$plant_neigh
st_yield$other_fold <- st_yield$other_rpm / st_yield$other_neigh
say("Event vs neighbours, reads per million (fold = event / neighbour mean):")
print_table(format(st_yield, digits = 3))

## 2.3 What is in the layer ----
## the 15 biggest genera of each event sample, with the fold change against the neighbours
st_taxa <- do.call(rbind, lapply(EVENT_SAMPLES, function(ev){
  top <- order(GEN[, ev], decreasing = TRUE)[1:15]
  data.frame(event = ev, name = gtax$name[top], plant = gtax$is_plant[top],
             reads = GEN[top, ev], rpm = round(RPM[top, ev], 1),
             neigh_rpm = round(rowMeans(RPM[top, NB[[ev]], drop = FALSE]), 1))
}))
st_taxa$fold <- round(st_taxa$rpm / pmax(st_taxa$neigh_rpm, 0.1), 1)
say("Largest genera in each event sample:")
print_table(st_taxa)

## 2.4 Plant damage ----
## Well-measured plant observations (the same filter the age-damage reference
## uses in 3.1). For genera found in the event AND a neighbour: is the event
## more damaged? More damage = older, reworked material; the same = vegetation
## that was alive when the wave came.
plant_ok <- g[g$is_plant & g$n_reads > AD_REF_MIN_READS &
                (!AD_REQUIRE_GOOD_FIT | is_true(g$fit == "good")) & !is.na(g$dmg), ]
st_dmg <- do.call(rbind, lapply(EVENT_SAMPLES, function(ev){
  e  <- plant_ok[plant_ok$label == ev, ]
  nb <- plant_ok[plant_ok$label %in% NB[[ev]], ]
  nb_med <- tapply(nb$dmg, nb$name, median)                  # one value per genus
  both   <- intersect(e$name, names(nb_med))
  d <- e$dmg[match(both, e$name)] - nb_med[both]
  data.frame(event = ev, n_genera = length(both), median_diff = median(d),
             p_paired = if (length(both) >= 3)
               wilcox.test(e$dmg[match(both, e$name)], nb_med[both], paired = TRUE, exact = FALSE)$p.value else NA)
}))
say("Plant damage, same genera, event minus neighbours (positive = event looks older):")
print_table(format(st_dmg, digits = 3))

## 2.5 How unusual is the step ----
## Bray-Curtis between each pair of depth-adjacent samples in a core. If the
## steps into and out of the event sample are the largest in the core, the
## sample is not part of the background sequence.
step_table <- function(cc, rows){
  s <- samp[samp$core == cc & !samp$modern, ]
  s <- s$label[order(s$depth_cm)]
  P <- props(GEN[rows, s])
  bc <- sapply(seq_len(length(s) - 1), function(k) vegdist(t(P[, k:(k + 1)]), "bray"))
  data.frame(core = cc, upper = s[-length(s)], lower = s[-1], bray = bc,
             has_event = s[-length(s)] %in% EVENT_SAMPLES | s[-1] %in% EVENT_SAMPLES)
}
st_step <- rbind(cbind(set = "plants",     do.call(rbind, lapply(CORES, step_table, rows = gtax$is_plant))),
                 cbind(set = "non-plants", do.call(rbind, lapply(CORES, step_table, rows = !gtax$is_plant))))
st_step$rank_in_core <- ave(-st_step$bray, st_step$set, st_step$core, FUN = rank)   # 1 = largest step
say("Steps that touch an event sample (rank 1 = the largest step in that core):")
print_table(format(st_step[st_step$has_event, ], digits = 3))
say("Median step elsewhere: plants %.2f, non-plants %.2f",
    median(st_step$bray[st_step$set == "plants" & !st_step$has_event]),
    median(st_step$bray[st_step$set == "non-plants" & !st_step$has_event]))

## 2.6 Figure ----
## one row per event: left = yield by depth (log scale), right = plant genera
pdf(file.path(FIG, "02_storegga.pdf"), width = 11, height = 4.2 * length(EVENT_SAMPLES))
par(mfrow = c(length(EVENT_SAMPLES), 2), mar = c(5.6, 4.6, 3.1, 1.1), las = 1)
for (ev in EVENT_SAMPLES[order(match(samp[EVENT_SAMPLES, "core"], CORES))]) {
  s <- c(ev, NB[[ev]])
  s <- s[order(-samp[s, "depth_cm"])]                        # deepest on the left
  xlab <- paste0(samp[s, "depth_cm"], " cm\n", round(samp[s, "age_yrBP"] / 1000, 1), " ka")
  plot(seq_along(s), plant_rpm[s], log = "y", type = "b", pch = 16, col = "#1B7837", lwd = 2,
       ylim = range(c(plant_rpm[s], other_rpm[s])), xaxt = "n", bty = "n", xlab = "",
       ylab = "Reads per million library reads",
       main = sprintf("%s: %s is the tsunami sample", samp[ev, "core"], ev))
  lines(seq_along(s), other_rpm[s], type = "b", pch = 16, col = "#2166AC", lwd = 2)
  abline(v = match(ev, s), lty = 3)
  axis(1, at = seq_along(s), labels = xlab, padj = 0.5, cex.axis = 0.8)
  legend("topleft", c("land plants", "non-plant eukaryotes"), col = c("#1B7837", "#2166AC"),
         pch = 16, lwd = 2, bty = "n", cex = 0.8)
  ## right: the event sample's 8 biggest plant genera, as a share of plant reads
  P   <- props(GEN[gtax$is_plant, s])
  top <- order(P[, ev], decreasing = TRUE)[1:8]
  B   <- rbind(P[top, ], Others = 1 - colSums(P[top, ]))
  rownames(B)[1:8] <- gtax$name[gtax$is_plant][top]
  pal <- c(hcl.colors(8, "Dark 3"), "grey85")
  barplot(B, col = pal, border = NA, names.arg = paste0(samp[s, "depth_cm"], " cm"), cex.names = 0.8,
          ylab = "Share of plant reads", main = "Plant genera", xlim = c(0, length(s) * 1.2 + 3.2),
          legend.text = TRUE, args.legend = list(x = "right", bty = "n", cex = 0.7, border = NA))
}
invisible(dev.off())

## 2.7 Decision and write ----
## `use` = the samples every later section works on
use <- samp$label[!(DROP_EVENTS & samp$event)]
say("DROP_EVENTS = %s: %d samples carried forward (%s)", DROP_EVENTS, length(use),
    if (DROP_EVENTS) paste("without", paste(EVENT_SAMPLES, collapse = ", ")) else "event samples kept")
write.table(st_yield, file.path(RES, "02_storegga_yield.tsv"),  sep = "\t", quote = FALSE, row.names = FALSE)
write.table(st_taxa,  file.path(RES, "02_storegga_taxa.tsv"),   sep = "\t", quote = FALSE, row.names = FALSE)
write.table(st_dmg,   file.path(RES, "02_storegga_damage.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(st_step,  file.path(RES, "02_storegga_steps.tsv"),  sep = "\t", quote = FALSE, row.names = FALSE)

# 3. Age-damage model -----------------------------------------------------------
## Land plants cannot be marine contaminants of the reference database, and
## their DNA has been in the sediment as long as the sediment is old. So the
## damage of well-measured plants at each age sets the minimum damage any
## authentic observation of that age should show.

## 3.1 Reference observations ----
## plant_ok = plants with > AD_REF_MIN_READS reads and a
## good fit. Seagrasses (marine) and crops (in the blanks) are left out, and so
## are the event samples when DROP_EVENTS is TRUE.
ref <- plant_ok[plant_ok$label %in% use & !plant_ok$name %in% c(SEAGRASS, CROPS), ]
say("REFERENCE: %d observations of %d land-plant genera in %d samples (%s)",
    nrow(ref), length(unique(ref$name)), length(unique(ref$label)),
    paste(CORES, table(factor(ref$core, CORES)), collapse = ", "))
say("Most frequent reference genera: %s",
    paste(names(head(sort(table(ref$name), decreasing = TRUE), 12)), collapse = ", "))

## 3.2 Linear age-damage model ----
## damage ~ age over all reference observations, pooled across cores. The
## minimum at any age is the lower prediction bound, never below zero. Older
## than the oldest reference observation the minimum is held flat rather than
## extrapolated.
## Alternatives checked and not used: separate lines per core did not improve
## the fit (F = 1.59, p = 0.18), and a per-core GAM was linear or near-linear
## (edf 1.0, 1.0, 2.5). Observations from one sample share a history, so the
## interval is somewhat too narrow; in practice the bound is conservative (3.4).
ad_lm       <- lm(dmg ~ age, data = ref)
ref_age_max <- max(ref$age)
ad_min_at   <- function(age) pmax(0, predict(ad_lm, data.frame(age = pmin(age, ref_age_max)),
                                             interval = "prediction", level = AD_PI_LEVEL)[, "lwr"])
say("LINEAR MODEL: %s = %.4f + %.5f per 1,000 yr | R2 = %.3f | residual SD = %.3f | n = %d", AD_METRIC,
    coef(ad_lm)[1], 1000 * coef(ad_lm)[2], summary(ad_lm)$r.squared, summary(ad_lm)$sigma, nrow(ref))
say("Minimum held flat beyond the oldest reference observation (%s BP): %d samples older",
    big(ref_age_max), length(unique(g$label[g$label %in% use & g$age > ref_age_max])))

## 3.3 Test every observation ----
## Every genus observation with enough reads gets a pass or fail, plants
## included. Plant results are only used for the stringent vegetation set (5.2).
g$is_ref  <- paste(g$label, g$taxid) %in% paste(ref$label, ref$taxid)
g$tested  <- g$n_reads >= AD_TEST_MIN_READS & !is.na(g$dmg) & g$label %in% use
g$ad_min  <- NA
g$ad_min[g$tested] <- ad_min_at(g$age[g$tested])
g$ad_pass <- ifelse(g$tested, g$dmg >= g$ad_min, NA)

t_np <- g[g$tested & !g$is_plant, ]                 # non-plant tests
t_pl <- g[g$tested & g$is_plant & !g$is_ref, ]      # plant tests outside the reference
say("TESTED: %s non-plant observations, %s pass (%.1f%%), from %d genera",
    big(nrow(t_np)), big(sum(t_np$ad_pass)), 100 * mean(t_np$ad_pass),
    length(unique(t_np$taxid[t_np$ad_pass])))
say("Plants outside the reference: %s tested, %s pass (%.1f%%)",
    big(nrow(t_pl)), big(sum(t_pl$ad_pass)), 100 * mean(t_pl$ad_pass))

## 3.4 Checks ----
## how conservative is the bound? the reference should fall below it at about
## the nominal one-sided rate
ref_below <- ref$dmg < ad_min_at(ref$age)
say("Reference observations below the minimum: %d of %d (%.1f%%; %.1f%% nominal)",
    sum(ref_below), nrow(ref), 100 * mean(ref_below), 100 * (1 - AD_PI_LEVEL) / 2)

say("Non-plant outcome by kingdom:")
k <- gtax[as.character(t_np$taxid), "kingdom"]
k[is.na(k)] <- "(no kingdom)"
print_table(data.frame(kingdom  = names(table(k)), tested = as.vector(table(k)),
                       pct_pass = round(100 * as.vector(tapply(t_np$ad_pass, k, mean)), 1)))

## does passing just track read count?
say("Non-plant pass rate by read count:")
rb <- cut(t_np$n_reads, c(100, 300, 1e3, 1e4, Inf), include.lowest = TRUE, dig.lab = 6)
print_table(data.frame(reads = levels(rb), n = as.vector(table(rb)),
                       pct_pass = round(100 * as.vector(tapply(t_np$ad_pass, rb, mean)), 1)))

## 3.5 Figures ----
## one file per figure
ad_pdf <- function(name){
  pdf(file.path(FIG, name), width = 10, height = 6.5)
  par(mar = c(4.6, 4.6, 3.1, 1.1), las = 1)
}
age_grid <- seq(MODERN_AGE, max(samp$age_yrBP), length.out = 200)

draw_lm <- function(){
  lines(age_grid, predict(ad_lm, data.frame(age = pmin(age_grid, ref_age_max))), col = "grey20", lwd = 2)
  lines(age_grid, ad_min_at(age_grid), col = "#2E8B57", lwd = 2, lty = 2)
  legend("topleft", bty = "n", cex = 0.75, lwd = 2, lty = c(1, 2), col = c("grey20", "#2E8B57"),
         legend = c("reference mean (lm)",
                    sprintf("minimum: lower %g%% prediction bound", 100 * AD_PI_LEVEL)))
}
ad_plot <- function(d, col, main, draw = draw_lm){
  plot(d$age, d$dmg, pch = 16, cex = 0.3 + 0.35 * log10(d$n_reads / 100), col = col,
       ylim = c(0, 0.6), xlim = range(samp$age_yrBP), bty = "n",
       xlab = "Age (cal. yr BP)", ylab = sprintf("Damage (%s)", AD_METRIC), main = main)
  draw()
}

ad_pdf("03a_age_damage_reference.pdf")
ad_plot(ref, add.alpha(CORE_COLS[ref$core], 0.6),
        sprintf("Reference: land-plant genera (> %d reads)", AD_REF_MIN_READS))
legend("topright", CORES, col = CORE_COLS[CORES], pch = 16, bty = "n", cex = 0.75)
invisible(dev.off())

ad_pdf("03b_age_damage_nonplants.pdf")
ad_plot(t_np, ifelse(t_np$ad_pass, add.alpha("grey15", 0.5), add.alpha("grey70", 0.5)),
        sprintf("Non-plant observations (>= %d reads): dark = pass", AD_TEST_MIN_READS))
invisible(dev.off())

ad_pdf("03c_age_damage_plants.pdf")
ad_plot(t_pl, ifelse(t_pl$ad_pass, add.alpha("#1B7837", 0.5), add.alpha("grey70", 0.5)),
        "Plants outside the reference: green = pass (used by the stringent vegetation set)")
invisible(dev.off())

## 3.6 Legacy: envelope by age bin ----
## The earlier rule: minimum damage of the reference in AD_BIN-year bins,
## joined by straight lines and falling to zero at the core tops. Kept only
## for comparison with the linear model; it is not used for testing.
ref$age_bin <- round(ref$age / AD_BIN) * AD_BIN
env <- data.frame(age_bin    = sort(unique(ref$age_bin)),
                  n_ref      = as.vector(table(ref$age_bin)),
                  n_genera   = as.vector(tapply(ref$name, ref$age_bin, function(x) length(unique(x)))),
                  dmg_min    = as.vector(tapply(ref$dmg, ref$age_bin, min)),
                  dmg_median = as.vector(tapply(ref$dmg, ref$age_bin, median)),
                  dmg_max    = as.vector(tapply(ref$dmg, ref$age_bin, max)))
env$used <- env$n_ref >= AD_MIN_PER_BIN            # thin bins are not trusted
eu <- env[env$used, ]
env_min_at <- function(age) approx(c(MODERN_AGE, eu$age_bin), c(0, eu$dmg_min), xout = age, rule = 2)$y

env_pass <- t_np$dmg >= env_min_at(t_np$age)
say("LEGACY ENVELOPE: %d bins of %d yr, %d used | non-plant pass rate %.1f%% (lm %.1f%%), %d observations differ",
    nrow(env), AD_BIN, nrow(eu), 100 * mean(env_pass), 100 * mean(t_np$ad_pass),
    sum(env_pass != t_np$ad_pass))

draw_envelope <- function(){
  lines(eu$age_bin, eu$dmg_max,    col = "#C0392B", lwd = 2)
  lines(eu$age_bin, eu$dmg_median, col = "#E6B800", lwd = 2)
  lines(age_grid, env_min_at(age_grid), col = "#7F7F7F", lwd = 2)
  lines(age_grid, ad_min_at(age_grid),  col = "#2E8B57", lwd = 2, lty = 2)
  legend("topleft", bty = "n", cex = 0.75, lwd = 2, lty = c(1, 1, 1, 2),
         col = c("#C0392B", "#E6B800", "#7F7F7F", "#2E8B57"),
         legend = c("bin max", "bin median", "bin min (legacy envelope rule)",
                    "lm minimum (rule used)"))
}
ad_pdf("03d_age_damage_envelope_legacy.pdf")
ad_plot(ref, add.alpha(CORE_COLS[ref$core], 0.6),
        sprintf("Legacy envelope: reference in %d-yr bins (>= %d observations per bin)",
                AD_BIN, AD_MIN_PER_BIN), draw = draw_envelope)
legend("topright", CORES, col = CORE_COLS[CORES], pch = 16, bty = "n", cex = 0.75)
invisible(dev.off())

## 3.7 Write ----
out_cols <- c("label", "core", "age", "taxid", "name", "is_plant", "is_metazoa", "n_reads",
              "Zfit", "fit", "dmg", "is_ref", "ad_min", "ad_pass")
write.table(ref[, c("label", "core", "age", "taxid", "name", "n_reads", "Zfit", "dmg")],
            file.path(RES, "03_reference.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(g[g$tested, out_cols], file.path(RES, "03_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(env, file.path(RES, "03_envelope_legacy.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 4. False-signal screen --------------------------------------------------------
## WHAT THIS IS FOR
## Some genera in the table are not in the sediment at all. Section 0.1 removed
## what shows up in the blanks, but a blank is a tiny library, and the two
## problems below grow with library size: a blank with a few thousand reads
## gets none of it, a sample with 100 million reads gets hundreds. So they pass
## the blank filter untouched.
##
## Everything here is counted as READS PER MILLION library reads (RPM, from
## 1.5). That puts a 6-million-read library and a 235-million-read library on
## the same footing: a real taxon's RPM follows how much of it is in the mud, a
## false one's follows nothing in the mud.
##
## PATTERN 1: BACKGROUND = everywhere, and always about the same
##   Drosophila (fruit fly) is in all 100 libraries. In 80% of them it sits
##   between 1.5 and 4.6 reads per million: a 3-fold range, from the Storegga
##   layer to the core tops. Ornithorhynchus (platypus) is in 99 libraries
##   within a 4-fold range. Compare real taxa over the same samples: Clupea
##   170-fold, Calluna 860-fold. Nothing living in or around Shetland keeps the
##   same abundance for 11,000 years in three cores, so "everywhere and flat"
##   means the reads come from the method (a contaminated or badly placed
##   reference sequence that a steady trickle of reads lands on), not the mud.
##
## PATTERN 2: LANE GHOST = a group of genera that switch on and off together
##   Myosotis (forget-me-not) is at 0-0.24 reads per million in 45 libraries
##   and 0.65-5.1 in the other 55, with nothing in between. Which libraries are
##   "on" does not follow core, age or batch (15 are off in EACH core, which
##   looks like a lab or sequencing design, not ecology). In the "on" libraries
##   a whole set of other genera is also high: Alligator (median 2.2 per
##   million on, 0.0 off), Phasianus (pheasant: 18 on, 1.3 off), Oryx, penguin,
##   gorilla. A real taxon does not care which libraries Myosotis is in:
##   Clupea is 25 on and 31 off, Emiliania 25 and 25.
##   The likely cause is index hopping: reads from other people's libraries on
##   the same sequencing lane picking up our sample barcodes. That is an
##   inference; the pool sheet for the sequencing runs would confirm it.
##
## HOW TO CHECK IT IS NOT AN ARTEFACT OF THIS SCREEN
##   4.4 uses information the screen never looked at: DNA damage. Real ancient
##   taxa have a median damage of about 0.21 in samples older than 3,000 BP.
##   Ghost genera have 0.02 (modern DNA). Background genera have 0.10: partly
##   modern, partly real ancient reads placed on the wrong relative.
##
## WHAT THE SCREEN DOES
##   It only FLAGS genera here (gtax$false_class). Nothing is removed unless
##   SCREEN_FALSE_SIGNAL (0.7) is TRUE, and then section 5 drops the flagged
##   genera from all six matrices. It works per GENUS, not per observation: a
##   flagged genus goes everywhere, including any sample where it might be real.
##   That is the cost, and 4.5 lists the flagged genera that do pass the
##   age-damage test somewhere so you can judge them one by one.
##
## In:  GEN, RPM, gtax, samp, g
## Out: gtax$background, gtax$ghost, gtax$false_class, samp$ghost_on,
##      samp$false_share, false_ids
##      figures/main/04_false_signal.pdf, results/main/04_false_signal_genera.tsv

## 4.1 Per-genus summaries ----
## The core tops are left out of the summaries: they are living plankton with
## several times more DNA of everything, so they would stretch every range.
anc <- samp$label[!samp$modern]
gtax$reads <- rowSums(GEN)
gtax$prev  <- rowSums(GEN > 0)                     # number of libraries the genus is in (0-100)

## How much a genus varies: the 90th percentile of its RPM divided by the 10th.
## Percentiles, not max / min, so one odd library cannot decide the answer.
## The + 0.001 stops a division by zero for genera absent from 10% of
## libraries (those come out with a huge range, which is right: absent in
## places = not "everywhere and flat").
## log10 of the ratio: 0.5 = 3-fold, 0.8 = 6-fold, 1 = 10-fold, 2 = 100-fold.
q10 <- apply(RPM[, anc], 1, quantile, 0.10)
q90 <- apply(RPM[, anc], 1, quantile, 0.90)
gtax$range10 <- log10((q90 + 0.001) / (q10 + 0.001))

## 4.2 Lane ghosts ----
## Step 1: split the libraries with the marker genus. `marker` is its RPM in
## every library; the gap in its values (figure, panel a) is where
## GHOST_ON_RPM cuts. If panel (a) ever shows a smooth ramp instead of a step,
## there is no switch and this whole subsection should be ignored.
marker <- RPM[which(gtax$name == GHOST_MARKER)[1], ]
samp$ghost_on <- marker > GHOST_ON_RPM
on  <- intersect(anc, samp$label[samp$ghost_on])   # ancient libraries where the marker is on
off <- intersect(anc, samp$label[!samp$ghost_on])  # ... and off

## Step 2: for every genus, how many times higher is it in the "on" libraries?
## log2 of the ratio: 0 = the same, 1 = double, 1.5 = 2.8 times, 3 = 8 times.
## Done twice, with the median and with the mean, and a ghost must pass both:
##   median alone is fooled by a genus that is zero in most libraries
##     (0 against 0 says nothing),
##   mean alone is fooled by one enormous sample that happens to be "on"
##     (the Storegga samples, a carcass).
## The + 0.01 is again only there so that zeros can be divided and logged.
lr_median <- log2((apply(RPM[, on], 1, median) + 0.01) / (apply(RPM[, off], 1, median) + 0.01))
lr_mean   <- log2((rowMeans(RPM[, on]) + 0.01) / (rowMeans(RPM[, off]) + 0.01))
gtax$ghost <- gtax$reads >= GHOST_MIN_READS &                  # too few reads = ratio is noise
  lr_median > GHOST_MIN_LR["median"] & lr_mean > GHOST_MIN_LR["mean"]

say("GHOST SWITCH: '%s' is on in %d libraries, off in %d", GHOST_MARKER, sum(samp$ghost_on), sum(!samp$ghost_on))
say("Is the switch tied to core or batch? (rows = core or batch, columns = off / on)")
print(table(core = factor(samp$core, CORES), on = samp$ghost_on))
print(table(batch = samp$batch, on = samp$ghost_on))
say("Median age of the 'on' libraries %s BP, of the 'off' libraries %s BP",
    big(median(samp$age_yrBP[samp$ghost_on])), big(median(samp$age_yrBP[!samp$ghost_on])))

## 4.3 Background ----
## All three conditions together:
##   enough reads to judge (BG_MIN_READS),
##   in nearly every library (BG_MIN_PREV of 100),
##   and varying less than BG_MAX_RANGE (0.8 = 6-fold) between the 10th and
##     90th percentile.
## A genus already called a ghost is not also called background.
gtax$background <- gtax$reads >= BG_MIN_READS & gtax$prev >= BG_MIN_PREV &
  gtax$range10 < BG_MAX_RANGE & !gtax$ghost
gtax$false_class <- ifelse(gtax$ghost, "ghost", ifelse(gtax$background, "background", "other"))
false_ids <- gtax$taxid[gtax$false_class != "other"]         # what section 5 drops if the screen is on

say("FLAGGED: %d background genera (%s reads) and %d lane-ghost genera (%s reads) = %.1f%% of genus reads",
    sum(gtax$background), big(sum(gtax$reads[gtax$background])),
    sum(gtax$ghost), big(sum(gtax$reads[gtax$ghost])),
    100 * sum(gtax$reads[gtax$false_class != "other"]) / sum(gtax$reads))
for (cl in c("ghost", "background")) {
  x <- gtax[gtax$false_class == cl, ]
  say("Largest %s genera: %s", cl, paste(head(x$name[order(-x$reads)], 15), collapse = ", "))
}

## Worked examples: the numbers behind the two rules for a few named genera.
## Read across a row: prev and fold_range decide "background"; on / off decide
## "ghost". The last three rows are real taxa for comparison. Change the
## names to look at any genus you are unsure about.
EXAMPLES <- c("Drosophila", "Ornithorhynchus", "Phasianus", "Alligator", GHOST_MARKER, "Clupea", "Emiliania", "Calluna")
e <- match(EXAMPLES, gtax$name)
say("Worked examples (rpm = reads per million library reads):")
print_table(data.frame(genus = EXAMPLES, reads = gtax$reads[e], prev = gtax$prev[e],
                       rpm_p10 = round(q10[e], 2), rpm_p90 = round(q90[e], 2),
                       fold_range = round(10^gtax$range10[e], 1),          # p90 / p10; background needs < 6.3
                       median_on  = round(apply(RPM[e, on], 1, median), 2),
                       median_off = round(apply(RPM[e, off], 1, median), 2),
                       times_higher_on = round(2^lr_median[e], 1),         # ghost needs > 2.8 (and > 2 by mean)
                       class = gtax$false_class[e]))

## 4.4 Do they carry ancient damage? ----
## The independent check. Damage played no part in 4.2 or 4.3, so if the
## flagged genera were real ancient taxa they would look like the "other" row.
## Only observations with enough reads for a damage estimate, and older than
## 3,000 BP, where real DNA is clearly damaged.
old <- g[g$n_reads >= AD_TEST_MIN_READS & g$age > 3000 & !is.na(g$dmg), ]
old$false_class <- gtax[as.character(old$taxid), "false_class"]
say("Median damage in samples older than 3,000 BP, by class:")
print_table(data.frame(class = names(table(old$false_class)), n_obs = as.vector(table(old$false_class)),
                       median_damage = round(as.vector(tapply(old$dmg, old$false_class, median)), 3)))

## 4.5 How much of each sample, and what would be lost ----
## Flagged reads as a share of each sample's genus reads. The share is highest
## where real DNA is scarcest (the youngest samples), because the false reads
## arrive at a steady rate while the real ones fall away.
samp$false_share <- colSums(GEN[gtax$false_class != "other", ]) / colSums(GEN)
say("Flagged share of genus reads, by age:")
ab <- cut(samp$age_yrBP, c(-100, 0, 1000, 2000, 4000, 8000, 12000))
print_table(data.frame(age = levels(ab), samples = as.vector(table(ab)),
                       median_pct = round(100 * as.vector(tapply(samp$false_share, ab, median)), 1),
                       max_pct    = round(100 * as.vector(tapply(samp$false_share, ab, max)), 1)))

## The cost of switching the screen on: flagged genera with at least one
## observation that PASSES the age-damage test. Some are real ancient reads
## under the wrong name (Salmo, Penaeus: a relative is in the mud), which is
## an argument for family level rather than for keeping the genus.
hit <- gtax[gtax$false_class != "other" & gtax$taxid %in% g$taxid[is_true(g$ad_pass)], ]
say("%d flagged genera have at least one observation that passes the age-damage test, e.g. %s",
    nrow(hit), paste(head(hit$name[order(-hit$reads)], 12), collapse = ", "))

## 4.6 Figure ----
## (a) the switch: marker RPM in every library, sorted. A step = two kinds of library.
## (b) which libraries are on: if "on" clustered in one core, one age range or
##     one batch it could be ecology or a batch effect. It does not.
## (c) every genus with enough reads: x = how many libraries it is in, y = how
##     much it varies. Background is the bottom-right corner (the dotted lines
##     are the two thresholds). Ghosts sit high because on / off makes them
##     vary a lot, which is why they need their own rule.
## (d) the flagged share of each sample against age.
pdf(file.path(FIG, "04_false_signal.pdf"), width = 11, height = 7.5)
par(mfrow = c(2, 2), mar = c(4.6, 4.6, 3.1, 1.1), las = 1)
o <- order(marker)
barplot(marker[o], col = ifelse(samp$ghost_on[o], "#D55E00", "grey70"), border = NA, names.arg = NA,
        ylab = "Reads per million", xlab = "Libraries, sorted",
        main = sprintf("(a) %s: off in %d libraries, on in %d", GHOST_MARKER, sum(!samp$ghost_on), sum(samp$ghost_on)))
plot(samp$age_yrBP, jitter(match(samp$core, rev(CORES)), 0.6), pch = ifelse(samp$batch == 1, 21, 24),
     bg = ifelse(samp$ghost_on, "#D55E00", "grey85"), yaxt = "n", bty = "n",
     xlab = "Age (cal. yr BP)", ylab = "", main = "(b) On (orange) and off libraries by core and age")
axis(2, at = seq_along(CORES), labels = rev(CORES))
legend("topright", c("batch 1", "batch 2"), pch = c(21, 24), bty = "n", cex = 0.8)
big_g <- gtax$reads >= BG_MIN_READS
plot(gtax$prev[big_g], gtax$range10[big_g], pch = 16, cex = 0.5, bty = "n",
     col = c(other = adjustcolor("grey40", 0.4), background = "#0072B2", ghost = "#D55E00")[gtax$false_class[big_g]],
     xlab = "Libraries the genus appears in", ylab = "log10 (90th / 10th percentile, reads per million)",
     main = "(c) Background = everywhere and flat")
abline(v = BG_MIN_PREV, h = BG_MAX_RANGE, lty = 3)
legend("topleft", c("background", "ghost", "other"), col = c("#0072B2", "#D55E00", "grey40"), pch = 16, bty = "n", cex = 0.8)
plot(samp$age_yrBP, 100 * samp$false_share, pch = 21, bg = CORE_COLS[samp$core], cex = 1.2, bty = "n",
     xlab = "Age (cal. yr BP)", ylab = "% of genus reads flagged", main = "(d) Flagged share of each sample")
legend("topright", CORES, pt.bg = CORE_COLS[CORES], pch = 21, bty = "n", cex = 0.8)
invisible(dev.off())

## 4.7 Write ----
## the full flagged list, to read through before switching the screen on
x <- gtax[gtax$false_class != "other", c("taxid", "name", "kingdom", "phylum", "class", "family",
                                         "is_plant", "reads", "prev", "range10", "false_class")]
x$times_higher_on <- round(2^lr_median[match(x$taxid, gtax$taxid)], 1)
write.table(x[order(x$false_class, -x$reads), ], file.path(RES, "04_false_signal_genera.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)


# 5. Datasets -------------------------------------------------------------------
## Builds the six matrices everything else uses.
##                 vegetation (land plants)              eukaryote / metazoa (non-plants)
##   stringent     reference plants, plus plants          observations that pass
##                 below 500 reads that pass
##   permissive    every plant observation (untested)     every observation of a validated genus
## The stringent plant rule is circular (plants are tested against an envelope
## made from plants) and is here to see what it does, not as a claim.
## In:  g (with is_ref, tested, ad_pass), gtax, use, false_ids
## Out: DS[[dataset]][[subset]] = list(M = genus x sample reads, lin = genus table)
##      results/main/05_dataset_summary.tsv, 05_permissive_genera.tsv, 05_sensitivity.tsv

## 5.1 Validated non-plant genera (permissive rule) ----
## An "ancient test" is a tested observation old enough for the envelope to
## mean something (not younger than half a bin below the first used bin).
## A genus is validated when it has enough ancient tests and most of them pass;
## then ALL its observations are kept, at any read count, core tops included.
a <- g[g$tested & !g$is_plant & g$age >= min(eu$age_bin) - AD_BIN / 2, ]
n_tests <- table(a$taxid)
n_pass  <- tapply(a$ad_pass, a$taxid, sum)[names(n_tests)]
gtax$n_tests <- 0
gtax$n_pass  <- 0
gtax[names(n_tests), "n_tests"] <- as.vector(n_tests)
gtax[names(n_tests), "n_pass"]  <- as.vector(n_pass)
gtax$validated <- gtax$n_tests >= PERM_MIN_TESTS & gtax$n_pass / pmax(gtax$n_tests, 1) > PERM_MIN_FRAC
say("PERMISSIVE: %d of %d tested non-plant genera validated (>= %d ancient tests, > %g passing)",
    sum(gtax$validated), sum(gtax$n_tests > 0), PERM_MIN_TESTS, PERM_MIN_FRAC)

## 5.2 Which observations go where ----
## one TRUE/FALSE vector per cell of the table above, over the rows of g
ok <- g$label %in% use &
  !(DROP_CROPS & g$name %in% CROPS) &                       # crops: contaminants, not vegetation
  !(SCREEN_FALSE_SIGNAL & g$taxid %in% false_ids)           # section 4, off by default
rows_stringent_plant  <- ok & g$is_plant  & (g$is_ref | is_true(g$ad_pass))
rows_permissive_plant <- ok & g$is_plant
rows_stringent_other  <- ok & !g$is_plant & is_true(g$ad_pass)
rows_permissive_other <- ok & !g$is_plant & gtax[as.character(g$taxid), "validated"]

## 5.3 Build ----
## rows of g -> genus x sample matrix, kept to one subset's genera and to
## genera with any reads left
make_set <- function(rows, in_subset){
  M <- to_matrix(g[rows, ])[, use, drop = FALSE]
  M <- M[in_subset & rowSums(M) > 0, , drop = FALSE]
  list(M = M, lin = gtax[rownames(M), ])
}
DS <- list(
  stringent  = list(vegetation = make_set(rows_stringent_plant,  gtax$is_plant),
                    eukaryote  = make_set(rows_stringent_other,  !gtax$is_plant),
                    metazoa    = make_set(rows_stringent_other,  gtax$is_metazoa)),
  permissive = list(vegetation = make_set(rows_permissive_plant, gtax$is_plant),
                    eukaryote  = make_set(rows_permissive_other, !gtax$is_plant),
                    metazoa    = make_set(rows_permissive_other, gtax$is_metazoa)))
SETS    <- names(DS)                               # looped over by every later section
SUBSETS <- names(DS[[1]])
sm <- samp[use, ]                                  # sample table matching the matrix columns

## 5.4 Summary ----
ds_sum <- do.call(rbind, lapply(SETS, function(ds) do.call(rbind, lapply(SUBSETS, function(sb){
  M <- DS[[ds]][[sb]]$M
  data.frame(dataset = ds, subset = sb, genera = nrow(M), reads = sum(M),
             samples_with_reads = sum(colSums(M) > 0), median_reads = median(colSums(M)),
             min_reads = min(colSums(M)))
}))))
say("DATASETS (screen %s, crops %s, events %s):", if (SCREEN_FALSE_SIGNAL) "ON" else "off",
    if (DROP_CROPS) "dropped" else "kept", if (DROP_EVENTS) "dropped" else "kept")
print_table(ds_sum)
say("Stringent plants keep %.1f%% of permissive plant reads; stringent non-plants keep %.1f%% of permissive",
    100 * sum(DS$stringent$vegetation$M) / sum(DS$permissive$vegetation$M),
    100 * sum(DS$stringent$eukaryote$M) / sum(DS$permissive$eukaryote$M))

## 5.5 Sensitivity of the permissive rule ----
## the same rule at other settings: how many genera and what share of the
## non-plant reads would be kept
np_reads <- rowSums(GEN[, use])
sens <- expand.grid(min_tests = c(1, 2, 3, 5), min_frac = c(0.25, 0.5, 0.75))
for (r in seq_len(nrow(sens))) {
  v <- gtax$n_tests >= sens$min_tests[r] & gtax$n_pass / pmax(gtax$n_tests, 1) > sens$min_frac[r]
  sens$genera[r]    <- sum(v)
  sens$pct_reads[r] <- round(100 * sum(np_reads[v]) / sum(np_reads[!gtax$is_plant]), 1)
  sens$flagged_in[r] <- sum(v & gtax$false_class != "other")   # validated genera that section 4 flags
}
say("Permissive rule at other settings:")
print_table(sens)

x <- gtax[gtax$validated, c("taxid", "name", "kingdom", "phylum", "class", "family", "is_metazoa",
                            "reads", "n_tests", "n_pass", "false_class")]
write.table(x[order(-x$reads), ], file.path(RES, "05_permissive_genera.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(ds_sum, file.path(RES, "05_dataset_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sens,   file.path(RES, "05_sensitivity.tsv"),     sep = "\t", quote = FALSE, row.names = FALSE)


# 6. Taxonomic overview ---------------------------------------------------------
## Four views of the same six matrices: stacked barplots, horizon plots (land
## above, sea below), rioja stratigraphic diagrams and a cascade heatmap.
## All stack RAW READS: there is no reference length, so large genomes are
## over-represented.
## In:  DS, sm, gtax
## Out: figures/main/06_bars_<dataset>_<subset>.pdf, 06_horizon_<dataset>.pdf,
##      06_strat_<dataset>_<subset>.pdf, 06_cascade_<dataset>.pdf

## 6.1 Functional groups ----
## Plants by growth form, non-plants by what they are. Rules run from general
## to specific, so a later line overrides an earlier one (family first, then
## named genera).
G_TREE_FAM <- c("Betulaceae", "Fagaceae", "Pinaceae", "Cupressaceae", "Taxaceae", "Salicaceae",
                "Ulmaceae", "Oleaceae", "Sapindaceae", "Aquifoliaceae")
G_WET_FAM  <- c("Haloragaceae", "Potamogetonaceae", "Menyanthaceae", "Lentibulariaceae",
                "Nymphaeaceae", "Typhaceae", "Juncaginaceae", "Isoetaceae", "Alismataceae")
G_TREES    <- c("Malus", "Pyrus", "Prunus", "Sorbus", "Crataegus", "Rosa", "Salix", "Populus", "Juniperus",
                "Hippophae", "Sambucus", "Viburnum", "Ilex", "Hedera", "Fraxinus", "Acer", "Tilia", "Ulmus")
G_WETLAND  <- c("Filipendula", "Caltha", "Comarum", "Menyanthes", "Myriophyllum", "Potamogeton",
                "Utricularia", "Triglochin", "Isoetes", "Nymphaea", "Nuphar", "Typha", "Sparganium",
                "Hippuris", "Callitriche", "Ranunculus", "Equisetum")
G_COASTAL  <- c("Armeria", "Honckenya", "Cakile", "Crambe", "Atriplex", "Salicornia", "Ammophila",
                "Eryngium", "Glaux", "Cochlearia")
G_FOOD     <- c(CROPS, "Solanum", "Oryza", "Lactuca", "Brassica", "Allium", "Coffea", "Theobroma",
                "Citrus", "Capsicum", "Helianthus", "Sesamum", "Beta")
SEED_CLASSES <- c("Magnoliopsida", "Pinopsida", "Gnetopsida", "Cycadopsida", "Ginkgoopsida")

plant_group <- function(lin){
  grp <- rep("Other herbs", nrow(lin))
  grp[!lin$class %in% SEED_CLASSES]                              <- "Mosses & liverworts"
  grp[lin$class %in% c("Polypodiopsida", "Lycopodiopsida")]      <- "Ferns & allies"
  grp[lin$family %in% G_WET_FAM]                                 <- "Wetland & aquatic"
  grp[lin$family %in% c("Poaceae", "Cyperaceae", "Juncaceae")]   <- "Grasses & sedges"
  grp[lin$family %in% "Ericaceae"]                               <- "Heath"
  grp[lin$family %in% G_TREE_FAM]                                <- "Trees & shrubs"
  grp[lin$name %in% G_COASTAL]                                   <- "Coastal"
  grp[lin$name %in% G_WETLAND]                                   <- "Wetland & aquatic"
  grp[lin$name %in% G_TREES]                                     <- "Trees & shrubs"
  grp[lin$name %in% G_FOOD]                                      <- "Crops & food plants"
  grp[lin$name %in% SEAGRASS]                                    <- "Seagrass"
  grp
}
other_group <- function(lin){
  grp <- rep("Other protists", nrow(lin))
  grp[lin$kingdom %in% "Fungi"]                                  <- "Fungi"
  grp[lin$class %in% "Dinophyceae"]                              <- "Dinoflagellates"
  grp[lin$phylum %in% "Rhodophyta"]                              <- "Red algae"
  grp[lin$class %in% "Phaeophyceae"]                             <- "Brown algae"
  grp[lin$phylum %in% c("Chlorophyta", "Prasinodermophyta", "Streptophyta")] <- "Green algae"
  grp[lin$phylum %in% "Haptophyta"]                              <- "Haptophytes"
  grp[lin$phylum %in% "Bacillariophyta"]                         <- "Diatoms"
  grp[lin$kingdom %in% "Metazoa"]                                <- "Other invertebrates"
  grp[lin$phylum %in% "Arthropoda"]                              <- "Arthropods"
  grp[lin$phylum %in% c("Cnidaria", "Ctenophora")]               <- "Cnidarians"
  grp[lin$phylum %in% "Echinodermata"]                           <- "Echinoderms"
  grp[lin$phylum %in% "Mollusca"]                                <- "Molluscs"
  grp[lin$phylum %in% "Chordata"]                                <- "Other chordates"
  grp[lin$class %in% "Aves"]                                     <- "Birds"
  grp[lin$class %in% "Mammalia"]                                 <- "Mammals"
  grp[lin$class %in% c("Actinopteri", "Chondrichthyes", "Myxini", "Hyperoartia")] <- "Fish"
  grp
}
gtax$group <- ifelse(gtax$is_plant, plant_group(gtax), other_group(gtax))
for (ds in SETS) for (sb in SUBSETS) DS[[ds]][[sb]]$lin$group <- gtax[rownames(DS[[ds]][[sb]]$M), "group"]

say("Reads by group, permissive dataset:")
for (sb in c("vegetation", "eukaryote")) {
  x <- rowsum(rowSums(DS$permissive[[sb]]$M), DS$permissive[[sb]]$lin$group)[, 1]
  print(round(100 * sort(x, decreasing = TRUE) / sum(x), 1))
}

## 6.2 Barplot helpers ----
## reads summed by a taxonomy vector (one rowsum per rank)
CountTableFast <- function(in.taxonomy, in.data){
  in.taxonomy[is.na(in.taxonomy) | in.taxonomy == ""] <- "Unresolved"
  rowsum(in.data, group = in.taxonomy, reorder = TRUE)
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
      polygon(x = c(bp[i], bp[i], bp[j], bp[j]), y = c(bt[r, i], cs[r, i], cs[r, j], bt[r, j]),
              col = adjustcolor(cols[r], alpha.f = alpha), border = NA)
    }
  }
  invisible(NULL)
}

## one column per age bin for a core; samples sharing a bin are averaged
sm$age_bin <- round(sm$age_yrBP / AGE_BIN) * AGE_BIN
all_bins   <- seq(min(sm$age_bin), max(sm$age_bin), by = AGE_BIN)
make_core_agegrid <- function(core_id, M){
  out <- sapply(all_bins, function(b){
    smps <- sm$label[sm$core == core_id & sm$age_bin == b]
    if (!length(smps)) rep(0, nrow(M)) else rowMeans(M[, smps, drop = FALSE])
  })
  rownames(out) <- rownames(M); colnames(out) <- all_bins
  out
}
getPalette <- colorRampPalette(c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00",
                                 "#FFFF33", "#A65628", "#F781BF", "#999999"))   # = Set1
XPAD <- 60

## one plot page (three cores on a shared age axis) and one legend page
bar_pages <- function(M, taxvec, main){
  ## aggregate -> lump rare -> cap the number of groups -> proportions
  A <- minAbundance(CountTableFast(taxvec, M), MIN_ABUNDANCE)
  if (nrow(A) > MAX_GROUPS + 1) {
    score <- rowMeans(props(A))                    # mean SHARE, so deep libraries don't decide
    score["Others"] <- -Inf
    keep <- names(sort(score, decreasing = TRUE))[seq_len(MAX_GROUPS)]
    A <- rbind(A[rownames(A) %in% keep, , drop = FALSE],
               Others = colSums(A[!rownames(A) %in% keep, , drop = FALSE]))
  }
  A2r <- props(A)[nrow(A):1, , drop = FALSE]
  pal <- getPalette(nrow(A2r))
  par(mfrow = c(length(CORES), 1), mar = c(0.2, 4.1, 0.5, 4.1), oma = c(6, 0, 2, 0), xpd = NA, las = 1)
  for (idx in seq_along(CORES)) {
    mat <- make_core_agegrid(CORES[idx], A2r)
    mat[, colSums(mat) == 0] <- NA                 # blank the unsampled bins
    bp <- barplot(mat, col = pal, space = 0, width = 30, ylim = c(0, 1),
                  xlim = c(0, ncol(mat) * 30 + XPAD), border = NA, xaxt = "n", yaxt = "n")
    connect_observed(M = mat, bp = bp, cols = pal, alpha = 0.70)
    barplot(mat, col = pal, space = 0, width = 30, ylim = c(0, 1), border = NA, xaxt = "n", yaxt = "n", add = TRUE)
    axis(4, at = c(0, 0.5, 1), pos = ncol(mat) * 30 + 6, tcl = -0.25, mgp = c(3, 0.4, 0), cex.axis = 0.8)
    mtext(CORES[idx], side = 4, line = 1.4, las = 0, cex = 0.9)
    if (idx == 1) mtext(main, side = 3, line = 0.5)
    if (idx == length(CORES)) {
      tick_bins <- seq(0, max(all_bins), by = 2000)
      axis(1, at = bp[match(tick_bins, all_bins)], labels = tick_bins, cex.axis = 1.1)
      mtext("Age (cal. yr BP)", side = 1, line = 3.2, cex = 0.95)
    }
  }
  par(mfrow = c(1, 1), mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0))
  plot.new()
  legend("center", legend = rev(rownames(A2r)), fill = rev(pal), border = NA, bty = "n",
         title = main, ncol = 2, cex = 0.85)
}

## 6.3 Barplots ----
for (ds in SETS) for (sb in SUBSETS) {
  M <- DS[[ds]][[sb]]$M; lin <- DS[[ds]][[sb]]$lin
  pdf(file.path(FIG, sprintf("06_bars_%s_%s.pdf", ds, sb)), width = 10, height = 6.5)
  for (rk in RANKS_BAR)
    bar_pages(M, if (rk == MATRIX_RANK) lin$name else lin[[rk]], sprintf("%s %s, by %s (reads)", ds, sb, rk))
  invisible(dev.off())
}

## 6.4 Horizon plots ----
## Each core is a shoreline: plant groups stacked upwards, non-plant themes
## hanging below, age on the x axis. "share" = each side sums to 1; "amount" =
## each side's height is the cube root of its reads per million, so thin = little DNA.
LAND_ORDER <- c("Trees & shrubs", "Heath", "Grasses & sedges", "Other herbs", "Ferns & allies",
                "Wetland & aquatic", "Coastal")
LAND_COLS  <- c("#1B7837", "#C2569B", "#E6B800", "#7FBF7B", "#D95F02", "#2C7FB8", "#756BB1")
SEA_THEME <- c(Fish = "Fish", Mammals = "Seals, whales & birds", Birds = "Seals, whales & birds",
               Molluscs = "Seabed animals", Echinoderms = "Seabed animals", Cnidarians = "Seabed animals",
               Arthropods = "Seabed animals", "Other invertebrates" = "Seabed animals",
               "Other chordates" = "Seabed animals", "Brown algae" = "Seaweeds", "Red algae" = "Seaweeds",
               Haptophytes = "Coccolithophores & kin", "Green algae" = "Pico-green algae", Diatoms = "Diatoms",
               Dinoflagellates = "Other plankton", "Other protists" = "Other plankton", Fungi = "Other plankton")
SEA_ORDER <- c("Fish", "Seals, whales & birds", "Seabed animals", "Seaweeds", "Coccolithophores & kin",
               "Pico-green algae", "Diatoms", "Other plankton")
SEA_COLS  <- c("#2166AC", "#B2182B", "#35978F", "#BF812D", "#F4A582", "#A6D96A", "#8073AC", "#BABABA")

## group x sample reads, rows in a fixed order (absent groups = 0); groups not
## in `ord` (mosses, seagrass, crops) are added to "Other herbs" for plants
group_matrix <- function(set, ord, relabel = NULL){
  grp <- set$lin$group
  if (!is.null(relabel)) grp <- relabel[grp]
  grp[!grp %in% ord] <- "Other herbs"
  G <- rowsum(set$M, grp)
  out <- matrix(0, length(ord), ncol(G), dimnames = list(ord, colnames(G)))
  out[rownames(G), ] <- G
  out
}
## heights of the stacked groups in each sample
side_heights <- function(G, mode){
  if (mode == "share") return(props(G))
  sweep(props(G), 2, (colSums(G) / sm[colnames(G), "pm"])^(1 / 3), "*")
}
## smooth curve through the points that never overshoots them. The slope at
## each sample is zero at a peak or trough (neighbours on the same side),
## otherwise the harmonic mean of the slopes either side, which keeps every
## segment between its two end values.
smooth_through <- function(x, y, xout){
  d <- diff(y) / diff(x)                           # slope of each segment
  a <- d[-length(d)]; b <- d[-1]                   # the segments before and after each inner point
  m <- c(d[1], ifelse(a * b > 0, 2 * a * b / (a + b), 0), d[length(d)])
  splinefunH(x, y, m)(xout)
}
## stacked polygons for one side of one core: each group's height is smoothed
## between samples, then the smoothed heights are stacked
draw_side <- function(H, ages, cols, sign){
  grid <- sort(unique(c(ages, seq(min(ages), max(ages), by = 20))))
  S <- apply(H, 1, function(h) smooth_through(ages, h, grid))   # grid x groups
  cum <- cbind(0, t(apply(S, 1, cumsum)))
  for (j in seq_len(ncol(S)))
    polygon(c(grid, rev(grid)), sign * c(cum[, j], rev(cum[, j + 1])), col = cols[j], border = "white", lwd = 0.3)
}
horizon_page <- function(ds, mode){
  Lg <- group_matrix(DS[[ds]]$vegetation, LAND_ORDER)
  Sg <- group_matrix(DS[[ds]]$eukaryote, SEA_ORDER, relabel = SEA_THEME)
  Hl <- side_heights(Lg, mode); Hs <- side_heights(Sg, mode)
  ymax <- max(colSums(Hl), colSums(Hs))
  par(mfrow = c(length(CORES), 1), mar = c(0.6, 4.6, 1.6, 9), oma = c(4.5, 0, 2.5, 0), las = 1, xpd = NA)
  for (cc in CORES) {
    s <- sm$label[sm$core == cc & !sm$modern]
    s <- s[order(sm[s, "age_yrBP"])]
    ages <- sm[s, "age_yrBP"] + cumsum(duplicated(sm[s, "age_yrBP"]))    # the spline needs distinct ages
    plot(NA, xlim = c(-700, max(sm$age_yrBP)), ylim = c(-ymax, ymax), xaxt = "n", yaxt = "n", bty = "n",
         xlab = "", ylab = "")
    draw_side(Hl[, s], ages, LAND_COLS,  1)
    draw_side(Hs[, s], ages, SEA_COLS,  -1)
    ## the modern top is living plankton: drawn as a separate bar, not joined to the record
    top <- sm$label[sm$core == cc & sm$modern]
    if (length(top)) {
      rect(-600, c(0, cumsum(Hl[, top]))[-(nrow(Hl) + 1)], -300, cumsum(Hl[, top]), col = LAND_COLS, border = NA)
      rect(-600, -c(0, cumsum(Hs[, top]))[-(nrow(Hs) + 1)], -300, -cumsum(Hs[, top]), col = SEA_COLS, border = NA)
    }
    segments(-700, 0, max(sm$age_yrBP), 0)
    segments(ages, -ymax * 0.02, ages, ymax * 0.02)                      # one tick per sample
    mtext(cc, side = 2, line = 2.6, las = 0, font = 2)
    mtext(c("land", "sea"), side = 2, line = 0.3, at = c(ymax, -ymax) * 0.5, las = 0, cex = 0.7, col = "grey40")
    if (cc == CORES[1]) {
      legend(max(sm$age_yrBP) * 1.03,  ymax, LAND_ORDER, fill = LAND_COLS, border = NA, bty = "n", cex = 0.8, title = "Land")
      mtext(sprintf("%s dataset: land above, sea below (%s)", ds,
                    if (mode == "share") "share of reads" else "height = cube root of reads per million"),
            side = 3, line = 1.2)
    }
    if (cc == CORES[2])
      legend(max(sm$age_yrBP) * 1.03, ymax, SEA_ORDER, fill = SEA_COLS, border = NA, bty = "n", cex = 0.8, title = "Sea")
  }
  axis(1, at = c(-450, seq(0, 11000, 1000)), labels = c("top", seq(0, 11000, 1000)))
  mtext("Age (cal. yr BP)", side = 1, line = 3, cex = 0.9)
}
for (ds in SETS) {
  pdf(file.path(FIG, sprintf("06_horizon_%s.pdf", ds)), width = 11, height = 8)
  horizon_page(ds, "amount")
  horizon_page(ds, "share")
  invisible(dev.off())
}

## 6.5 rioja stratigraphic diagrams ----
## One page per core: genera that reach STRAT_MIN_PCT in at least two samples,
## as % of the subset's reads, with CONISS zones. The number of zones is the
## broken-stick suggestion: zones are added while each split explains more
## than a random split would.
## NOT RUN when this script was written (rioja could not be installed there):
## each page is wrapped in try() so a failure here does not stop the script.
k_from_bstick <- function(con){
  n <- length(con$order)
  if (n < 4) return(1)
  bs    <- rioja::bstick(con, ng = min(10, n - 1), plot = FALSE)
  above <- bs$dispersion > bs$bstick
  if (!above[1]) return(1)
  if (all(above)) return(max(bs$nGroups))
  bs$nGroups[which(!above)[1] - 1]
}
strat_page <- function(M, lin, cc, main){
  s <- sm$label[sm$core == cc & colSums(M) > 0]             # samples with reads, tops included
  s <- s[order(sm[s, "age_yrBP"])]
  P <- 100 * props(M[, s, drop = FALSE])
  show_g <- rowSums(P >= STRAT_MIN_PCT) >= 2
  if (length(s) < 4 || sum(show_g) < 2) return(invisible(NULL))
  d <- as.data.frame(t(P[show_g, , drop = FALSE]))          # rioja wants samples in rows
  names(d) <- lin$name[show_g]
  d <- d[, order(-colMeans(d))[seq_len(min(ncol(d), 25))], drop = FALSE]
  con <- rioja::chclust(vegdist(t(P) / 100, "bray"), method = "coniss")   # zones use ALL genera
  k   <- k_from_bstick(con)
  x <- rioja::strat.plot(d, yvar = sm[s, "age_yrBP"], y.rev = TRUE, scale.percent = TRUE,
                         plot.poly = TRUE, plot.bar = TRUE, plot.line = FALSE,
                         col.poly = add.alpha(CORE_COLS[[cc]], 0.6), col.bar = "grey30",
                         ylabel = "Age (cal. yr BP)", srt.xlabel = 45, cex.xlabel = 0.8,
                         title = sprintf("%s, %s (%d CONISS zones)", main, cc, k), clust = con)
  if (k > 1) rioja::addClustZone(x, con, nZone = k, lwd = 1.5, lty = 2, col = "grey25")
}
if (HAVE_RIOJA) {
  for (ds in SETS) for (sb in SUBSETS) {
    pdf(file.path(FIG, sprintf("06_strat_%s_%s.pdf", ds, sb)), width = 13, height = 8)
    for (cc in CORES) try(strat_page(DS[[ds]][[sb]]$M, DS[[ds]][[sb]]$lin, cc, paste(ds, sb)))
    invisible(dev.off())
  }
} else say("rioja is not installed: 6.5 skipped (install.packages('rioja'))")

## 6.6 Cascade heatmap ----
## One row per genus, one column per CASCADE_BIN years, cores pooled. A cell is
## the genus's mean share in that bin, scaled to the genus's own maximum, and
## rows are ordered by the age at which the genus was most abundant (the
## weighted mean age). Shows the order in which taxa come and go.
cascade_panel <- function(set, main, n_top = 60){
  M <- set$M
  M <- M[rowSums(M >= 200) >= 2, , drop = FALSE]            # genera seen properly at least twice
  M <- M[order(-rowSums(M))[seq_len(min(nrow(M), n_top))], , drop = FALSE]
  P <- sweep(M, 2, pmax(colSums(set$M), 1), "/")            # share of ALL the subset's reads
  breaks <- seq(-CASCADE_BIN, ceiling(max(sm$age_yrBP) / CASCADE_BIN) * CASCADE_BIN, by = CASCADE_BIN)
  bin <- cut(sm$age_yrBP, breaks)
  B <- t(apply(P, 1, function(p) tapply(p, bin, mean)))     # genus x bin; NA where a bin has no sample
  B <- B / apply(B, 1, max, na.rm = TRUE)
  mid <- breaks[-1] - CASCADE_BIN / 2
  cg  <- apply(B, 1, function(b) weighted.mean(mid, ifelse(is.na(b), 0, b)))
  B <- B[order(cg), , drop = FALSE]                         # youngest-peaking genera first = bottom row
  image(x = mid, y = seq_len(nrow(B)), z = t(B), col = hcl.colors(20, "YlGnBu", rev = TRUE),
        xlab = "Age (cal. yr BP)", ylab = "", yaxt = "n", main = main)
  axis(2, at = seq_len(nrow(B)), labels = set$lin[rownames(B), "name"], las = 1, cex.axis = 0.5, font = 3, tick = FALSE)
}
for (ds in SETS) {
  pdf(file.path(FIG, sprintf("06_cascade_%s.pdf", ds)), width = 12, height = 9)
  par(mfrow = c(1, 2), mar = c(4.6, 6.5, 3.1, 1.1))
  cascade_panel(DS[[ds]]$vegetation, sprintf("%s vegetation", ds))
  cascade_panel(DS[[ds]]$eukaryote,  sprintf("%s non-plant eukaryotes", ds))
  invisible(dev.off())
}


# 7. Alpha diversity ------------------------------------------------------------
## Observed richness, then Hill numbers rarefied to RARE_DEPTH (one depth per
## subset). Observed richness tracks library size, and stringent richness rises
## with age because older samples have more DNA and so more observations with
## enough reads to be tested: read 7.3 before interpreting any trend.
## rrarefy() warns that the stringent matrices have no counts below 100 (true:
## observations under AD_TEST_MIN_READS were never tested). The warning is
## silenced, but it means stringent rarefied richness is not a real richness.
## In:  DS, sm
## Out: figures/main/07_alpha_<dataset>.pdf, results/main/07_alpha.tsv

## 7.1 Depth scan ----
## how many samples survive each rarefaction depth, per matrix
scan_depths <- c(100, 300, 1000, 3000, 10000)
say("Samples kept at each rarefaction depth (of %d):", nrow(sm))
print_table(do.call(rbind, lapply(SETS, function(ds) do.call(rbind, lapply(SUBSETS, function(sb){
  lib <- colSums(DS[[ds]][[sb]]$M)
  data.frame(dataset = ds, subset = sb, t(setNames(sapply(scan_depths, function(d) sum(lib >= d)), scan_depths)),
             RARE_DEPTH = RARE_DEPTH[[sb]], kept = sum(lib >= RARE_DEPTH[[sb]]), check.names = FALSE)
})))))

## 7.2 Hill numbers ----
## q0 richness, q1 exp(Shannon), q2 inverse Simpson
hill_3 <- function(v){
  v <- v[v > 0]
  if (!length(v)) return(c(q0 = NA, q1 = NA, q2 = NA))
  p <- v / sum(v)
  c(q0 = length(v), q1 = exp(-sum(p * log(p))), q2 = 1 / sum(p^2))
}
alpha <- NULL
for (ds in SETS) for (sb in SUBSETS) {
  M   <- DS[[ds]][[sb]]$M
  lib <- colSums(M)
  a <- data.frame(dataset = ds, subset = sb, sm[, c("label", "core", "age_yrBP", "batch", "reads_premap")],
                  lib_reads = lib, rich_obs = colSums(M > 0), q0 = NA, q1 = NA, q2 = NA)
  ## rarefy the samples deep enough, N_RAREFY_DRAWS times, and average
  deep <- lib >= RARE_DEPTH[[sb]]
  if (sum(deep) >= 3) {
    set.seed(SEED)
    acc <- 0
    for (i in seq_len(N_RAREFY_DRAWS))
      acc <- acc + apply(t(suppressWarnings(rrarefy(t(M[, deep]), RARE_DEPTH[[sb]]))), 2, hill_3)
    a[deep, c("q0", "q1", "q2")] <- t(acc / N_RAREFY_DRAWS)
  }
  alpha <- rbind(alpha, a)
}
write.table(alpha, file.path(RES, "07_alpha.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## 7.3 Is richness depth or ecology? ----
## Spearman correlations. The last column takes log10(library size) out of
## both richness and age first: what is left is the trend depth cannot explain.
say("Richness against sequencing depth and age:")
print_table(do.call(rbind, lapply(split(alpha, paste(alpha$dataset, alpha$subset)), function(a){
  r1 <- resid(lm(rich_obs ~ log10(reads_premap), a))
  r2 <- resid(lm(age_yrBP ~ log10(reads_premap), a))
  data.frame(dataset = a$dataset[1], subset = a$subset[1],
             rich_vs_depth = round(rho(a$rich_obs, a$reads_premap), 2),
             rich_vs_age   = round(rho(a$rich_obs, a$age_yrBP), 2),
             rich_vs_age_depth_removed = round(rho(r1, r2), 2),
             rarefied_q0_vs_age = round(rho(a$q0, a$age_yrBP), 2))
})))

## 7.4 Figure ----
## one page per subset: (a)-(d) downcore, (e) depth, (f) batch
downcore <- function(x, a, xlab, main){
  plot(x, a$age_yrBP, ylim = rev(range(sm$age_yrBP)), pch = 21, bg = CORE_COLS[a$core], cex = 1.3,
       xlab = xlab, ylab = "Age (cal. yr BP)", main = main, bty = "n")
}
for (ds in SETS) {
  pdf(file.path(FIG, sprintf("07_alpha_%s.pdf", ds)), width = 11, height = 7)
  par(mfrow = c(2, 3), mar = c(4.6, 4.6, 2.8, 1.1), oma = c(0, 0, 2, 0), las = 1)
  for (sb in SUBSETS) {
    a <- alpha[alpha$dataset == ds & alpha$subset == sb, ]
    downcore(a$rich_obs, a, "genera detected", "(a) Observed richness")
    legend("bottomright", CORES, pt.bg = CORE_COLS[CORES], pch = 21, bty = "n")
    downcore(a$q0, a, "q0", sprintf("(b) Richness at %s reads", big(RARE_DEPTH[[sb]])))
    downcore(a$q1, a, "q1 = exp(Shannon)", "(c) Rarefied q1")
    downcore(a$q2, a, "q2 = inverse Simpson", "(d) Rarefied q2")
    plot(a$reads_premap / 1e6, a$rich_obs, pch = 21, bg = CORE_COLS[a$core], cex = 1.3, bty = "n",
         xlab = "Pre-mapping reads (millions)", ylab = "genera detected", main = "(e) Richness vs sequencing depth")
    boxplot(rich_obs ~ batch, data = a, col = "grey90", border = "grey30",
            xlab = "Sequencing batch", ylab = "genera detected", main = "(f) Batch effect?")
    mtext(sprintf("%s %s", ds, sb), outer = TRUE, font = 2)
  }
  invisible(dev.off())
}


# 8. Beta diversity -------------------------------------------------------------
## nMDS and PERMANOVA per matrix, then the main axis of change through time.
## Watch the stress (> 0.2 is unreliable), the sequencing-depth term in the
## PERMANOVA, and betadisper (unequal spread can look like a core effect).
## In:  DS, sm
## Out: figures/main/08_nmds_<dataset>.pdf, 08_main_axis.pdf, 08_turnover.pdf
##      results/main/08_permanova.tsv, 08_main_axis.tsv, 08_change_points.tsv
##      AXIS (PC1 score of every sample, per matrix; used by 12)

## 8.1 nMDS ----
## Bray-Curtis on proportions (depth removed by the proportion) and Jaccard on
## rarefied presence/absence (depth removed by the rarefaction)
run_nmds <- function(X, method, binary){
  d <- vegdist(t(X), method = method, binary = binary)
  set.seed(SEED)
  list(ord = metaMDS(d, k = 2, trymax = 50, trace = FALSE), dist = d)
}
plot_ord <- function(o, colour_by, main){
  sc <- scores(o$ord, display = "sites")
  s  <- sm[rownames(sc), ]
  bg <- if (colour_by == "core") CORE_COLS[s$core] else
    colorRampPalette(c("#FFE9B0", "#B04035", "#3B0D0C"))(100)[cut(s$age_yrBP, 100, labels = FALSE)]
  plot(sc, type = "n", bty = "n", xlab = "nMDS1", ylab = "nMDS2",
       main = sprintf("%s\nstress = %.3f, coloured by %s", main, o$ord$stress, colour_by))
  for (cc in CORES) {                                       # each core joined in age order
    k <- which(s$core == cc); k <- k[order(s$age_yrBP[k])]
    lines(sc[k, 1], sc[k, 2], col = add.alpha(CORE_COLS[[cc]], 0.35), lwd = 1.5)
  }
  points(sc, pch = ifelse(s$modern, 24, 21), bg = bg, cex = 1.4)   # triangles = core tops
}
perm <- NULL
for (ds in SETS) {
  pdf(file.path(FIG, sprintf("08_nmds_%s.pdf", ds)), width = 12, height = 8)
  par(mfrow = c(2, 3), mar = c(4.6, 4.6, 4.1, 1.1), las = 1)
  for (sb in SUBSETS) {
    M <- DS[[ds]][[sb]]$M
    M <- M[, colSums(M) >= RARE_DEPTH[[sb]], drop = FALSE]  # same samples for both distances
    set.seed(SEED)
    R <- t(suppressWarnings(rrarefy(t(M), RARE_DEPTH[[sb]])))
    ob <- run_nmds(props(M), "bray", FALSE)
    oj <- run_nmds(R, "jaccard", TRUE)
    plot_ord(ob, "core", sprintf("%s %s: Bray-Curtis, proportions", ds, sb))
    plot_ord(ob, "age",  sprintf("%s %s: Bray-Curtis, proportions", ds, sb))
    plot_ord(oj, "core", sprintf("%s %s: Jaccard, rarefied", ds, sb))
    ## PERMANOVA: each term tested after the other two ("margin")
    md <- sm[colnames(M), ]
    set.seed(SEED)
    ad <- adonis2(ob$dist ~ core + age_yrBP + log10(reads_premap), data = md, permutations = 999, by = "margin")
    bd <- anova(betadisper(ob$dist, md$core))
    perm <- rbind(perm, data.frame(dataset = ds, subset = sb, samples = ncol(M), stress_bray = ob$ord$stress,
                                   stress_jaccard = oj$ord$stress,
                                   R2_core = ad$R2[1], R2_age = ad$R2[2], R2_depth = ad$R2[3],
                                   p_core = ad$`Pr(>F)`[1], p_age = ad$`Pr(>F)`[2], p_depth = ad$`Pr(>F)`[3],
                                   p_dispersion = bd$`Pr(>F)`[1]))
  }
  invisible(dev.off())
}
say("nMDS stress, PERMANOVA (Bray-Curtis; marginal R2 and p) and betadisper:")
print_table(format(perm, digits = 2))
write.table(perm, file.path(RES, "08_permanova.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## 8.2 Main axis of change ----
## PCA of Hellinger-transformed data (square root of proportions) on the
## ancient samples; the core tops are living plankton, so they are projected
## onto the axis afterwards instead of helping to define it. The axis is
## flipped if needed so that it rises towards the present.
AXIS <- NULL
for (ds in SETS) for (sb in SUBSETS) {
  M <- DS[[ds]][[sb]]$M
  M <- M[, colSums(M) >= RARE_DEPTH[[sb]], drop = FALSE]
  H <- t(sqrt(props(M)))                                    # samples x genera
  old <- !sm[rownames(H), "modern"]
  pc  <- prcomp(H[old, ], center = TRUE, scale. = FALSE)
  sc  <- predict(pc, H)[, 1]                                # PC1 for every sample, tops included
  if (cor(sc[old], sm[names(sc)[old], "age_yrBP"]) > 0) { sc <- -sc; pc$rotation[, 1] <- -pc$rotation[, 1] }
  load1 <- sort(pc$rotation[, 1])
  say("%s %s PC1 = %.0f%% of variance | early: %s | late: %s", ds, sb, 100 * summary(pc)$importance[2, 1],
      paste(gtax[names(head(load1, 5)), "name"], collapse = ", "),
      paste(gtax[names(tail(load1, 5)), "name"], collapse = ", "))
  AXIS <- rbind(AXIS, data.frame(dataset = ds, subset = sb, sm[names(sc), c("label", "core", "age_yrBP", "modern")],
                                 pc1 = sc / sd(sc[old])))  # in SD units, comparable across matrices
}

## 8.3 Change-points and synchrony ----
## Change-point = the single split in time that best divides a core's PC1 into
## two levels (least squares), with at least 3 samples each side. Its
## uncertainty comes from resampling the samples 1,000 times. step_r2 near
## line_r2 means the change is as well described by a gradual trend as by a step.
best_step <- function(age, y){
  o <- order(age); age <- age[o]; y <- y[o]
  if (length(y) < 7) return(c(at = NA, r2 = NA))
  sse <- sapply(3:(length(y) - 3), function(i) sum((y[1:i] - mean(y[1:i]))^2) + sum((y[-(1:i)] - mean(y[-(1:i)]))^2))
  i <- which.min(sse) + 2
  c(at = (age[i] + age[i + 1]) / 2, r2 = 1 - min(sse) / sum((y - mean(y))^2))
}
grid_age <- seq(750, 10750, by = 250)                       # common ages for comparing cores
cp <- NULL; sync <- NULL
for (ds in SETS) for (sb in SUBSETS) {
  a <- AXIS[AXIS$dataset == ds & AXIS$subset == sb & !AXIS$modern, ]
  curves <- list()
  for (cc in CORES) {
    k <- a[a$core == cc, ]
    k <- k[order(k$age_yrBP), ]
    st <- best_step(k$age_yrBP, k$pc1)
    set.seed(SEED)
    boot <- replicate(1000, { i <- sample(nrow(k), replace = TRUE); best_step(k$age_yrBP[i], k$pc1[i])["at"] })
    cp <- rbind(cp, data.frame(dataset = ds, subset = sb, core = cc, n = nrow(k), step_at = st["at"],
                               boot_10 = quantile(boot, 0.1, na.rm = TRUE), boot_90 = quantile(boot, 0.9, na.rm = TRUE),
                               step_r2 = st["r2"], line_r2 = cor(k$age_yrBP, k$pc1)^2))
    ## 3-sample running mean, then read off at the common ages
    curves[[cc]] <- approx(k$age_yrBP, stats::filter(k$pc1, rep(1 / 3, 3)), xout = grid_age, ties = mean)$y
  }
  pairs <- combn(CORES, 2)
  sync <- rbind(sync, data.frame(dataset = ds, subset = sb, t(setNames(
    apply(pairs, 2, function(p) cor(curves[[p[1]]], curves[[p[2]]], use = "complete.obs")),
    apply(pairs, 2, paste, collapse = "_")))))
}
rownames(cp) <- NULL
say("Change-points of the main axis (ages in cal. yr BP):")
print_table(format(cp, digits = 2))
say("Correlation of the smoothed main axis between cores (1 = the cores move together):")
print_table(format(sync, digits = 2))
write.table(AXIS, file.path(RES, "08_main_axis.tsv"),     sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cp,   file.path(RES, "08_change_points.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

pdf(file.path(FIG, "08_main_axis.pdf"), width = 11, height = 9)
for (ds in SETS) {
  par(mfrow = c(length(SUBSETS), 1), mar = c(2.6, 4.6, 2.6, 1.1), oma = c(2.5, 0, 0, 0), las = 1)
  for (sb in SUBSETS) {
    a <- AXIS[AXIS$dataset == ds & AXIS$subset == sb, ]
    plot(a$age_yrBP, a$pc1, type = "n", bty = "n", xlab = "", ylab = "PC1 (SD units)",
         main = sprintf("%s %s: main axis of change (up = late Holocene type)", ds, sb))
    draw_periods(labels = TRUE)
    for (cc in CORES) {
      k <- a[a$core == cc, ]; k <- k[order(k$age_yrBP), ]
      lines(k$age_yrBP[!k$modern], k$pc1[!k$modern], col = add.alpha(CORE_COLS[[cc]], 0.6), lwd = 1.5)
      points(k$age_yrBP, k$pc1, pch = ifelse(k$modern, 24, 21), bg = CORE_COLS[[cc]])
      abline(v = cp$step_at[cp$dataset == ds & cp$subset == sb & cp$core == cc], col = CORE_COLS[[cc]], lty = 2)
    }
    legend("bottomright", c(CORES, "core top", "change-point"), pt.bg = c(CORE_COLS[CORES], "grey", NA),
           pch = c(21, 21, 21, 24, NA), lty = c(NA, NA, NA, NA, 2), bty = "n", cex = 0.8, ncol = 5)
  }
  mtext("Age (cal. yr BP)", side = 1, outer = TRUE, line = 1)
}
invisible(dev.off())

## 8.4 Turnover between neighbours ----
## Bray-Curtis between each sample and the next older one in the same core,
## plotted at the age half-way between them. Peaks = fast change, but also
## noisy samples, so compare with the yields in section 13.
pdf(file.path(FIG, "08_turnover.pdf"), width = 11, height = 7.5)
par(mfrow = c(length(SETS), length(SUBSETS)), mar = c(4.6, 4.6, 2.8, 1.1), las = 1)
for (ds in SETS) for (sb in SUBSETS) {
  M <- DS[[ds]][[sb]]$M
  M <- M[, colSums(M) >= RARE_DEPTH[[sb]] & !sm$modern, drop = FALSE]
  plot(NA, xlim = range(sm$age_yrBP), ylim = c(0, 1), bty = "n", xlab = "Age (cal. yr BP)",
       ylab = "Bray-Curtis to the next older sample", main = paste(ds, sb))
  draw_periods()
  for (cc in CORES) {
    s <- colnames(M)[sm[colnames(M), "core"] == cc]
    s <- s[order(sm[s, "age_yrBP"])]
    bc <- sapply(seq_len(length(s) - 1), function(k) vegdist(t(props(M[, s[k:(k + 1)]])), "bray"))
    lines((sm[s[-1], "age_yrBP"] + sm[s[-length(s)], "age_yrBP"]) / 2, bc, type = "b", pch = 16,
          col = CORE_COLS[[cc]], cex = 0.7)
  }
  if (ds == SETS[1] && sb == SUBSETS[1]) legend("topright", CORES, col = CORE_COLS[CORES], pch = 16, lty = 1, bty = "n", cex = 0.8)
}
invisible(dev.off())


# 9. Vegetation -----------------------------------------------------------------
## Growth forms through time, then the switch from trees to heath and when
## heather arrives at each core.
## In:  DS, sm, group_matrix() and LAND_ORDER / LAND_COLS (6.4)
## Out: figures/main/09_vegetation_<dataset>.pdf, results/main/09_heather_onset.tsv

## 9.1 Helpers ----
## % share of each group per sample; NA where the sample has too few reads for
## a share to mean anything
share_table <- function(set, ord, relabel = NULL){
  G <- group_matrix(set, ord, relabel)
  P <- 100 * props(G)
  P[, colSums(G) < MIN_SHARE_READS] <- NA
  P
}
## one panel per core, one line per group, age on the x axis
share_lines <- function(P, cols, main, ylab){
  par(mfrow = c(length(CORES), 1), mar = c(1.6, 4.6, 2.1, 9), oma = c(3.5, 0, 2, 0), las = 1, xpd = FALSE)
  for (cc in CORES) {
    s <- sm$label[sm$core == cc]
    s <- s[order(sm[s, "age_yrBP"])]
    s <- s[!is.na(P[1, s])]                                 # samples with enough reads
    plot(NA, xlim = range(sm$age_yrBP), ylim = c(0, max(P, na.rm = TRUE)), bty = "n", xlab = "", ylab = ylab)
    draw_periods(labels = cc == CORES[1])
    for (j in seq_len(nrow(P))) lines(sm[s, "age_yrBP"], P[j, s], col = cols[j], lwd = 2, type = "o", pch = 16, cex = 0.5)
    mtext(cc, side = 3, adj = 0, font = 2, cex = 0.8)
    if (cc == CORES[1]) {
      par(xpd = NA)
      legend(max(sm$age_yrBP) * 1.05, max(P, na.rm = TRUE), rownames(P), col = cols, lwd = 2, bty = "n", cex = 0.8)
      par(xpd = FALSE)
    }
  }
  mtext(main, outer = TRUE, font = 2)
  mtext("Age (cal. yr BP)", side = 1, outer = TRUE, line = 2)
}
## reads of one genus in every sample of a matrix (zeros if the genus is absent)
genus_reads <- function(set, name){
  i <- which(set$lin$name == name)
  if (!length(i)) return(setNames(rep(0, ncol(set$M)), colnames(set$M)))
  colSums(set$M[i, , drop = FALSE])
}

## 9.2 Trees, heath and the arrival of heather ----
## Onset = going forward in time, the first sample where heather is at or above
## HEATH_ONSET_PCT and stays there in at least 3 of that sample and the next 3.
## One high sample is not an arrival.
onset_age <- function(age, pct){
  o <- order(-age); age <- age[o]; pct <- pct[o]            # oldest first
  for (i in seq_len(max(0, length(pct) - 3)))
    if (pct[i] >= HEATH_ONSET_PCT && sum(pct[i:(i + 3)] >= HEATH_ONSET_PCT) >= 3) return(age[i])
  NA
}
period_of <- function(age) if (is.na(age)) NA else PERIODS$name[age <= PERIODS$from & age > PERIODS$to]

onset <- NULL
for (ds in SETS) {
  set <- DS[[ds]]$vegetation
  P   <- share_table(set, LAND_ORDER)
  tot <- colSums(set$M)
  cal <- ifelse(tot >= MIN_SHARE_READS, 100 * genus_reads(set, "Calluna") / tot, NA)

  pdf(file.path(FIG, sprintf("09_vegetation_%s.pdf", ds)), width = 11, height = 8)
  share_lines(P, LAND_COLS, sprintf("%s vegetation: growth forms", ds), "% of plant reads")

  ## heather (filled) against trees and shrubs (line), with the onset marked
  par(mfrow = c(length(CORES), 1), mar = c(1.6, 4.6, 2.1, 1.1), oma = c(3.5, 0, 2, 0), las = 1)
  for (cc in CORES) {
    s <- sm$label[sm$core == cc & !sm$modern & !is.na(cal)]
    s <- s[order(sm[s, "age_yrBP"])]
    a <- sm[s, "age_yrBP"]
    on <- onset_age(a, cal[s])
    onset <- rbind(onset, data.frame(dataset = ds, core = cc, samples = length(s), onset_BP = on, period = period_of(on),
                                     pct_before = round(median(cal[s][a > on]), 1), pct_after = round(median(cal[s][a <= on]), 1)))
    plot(NA, xlim = range(sm$age_yrBP), ylim = c(0, 100), bty = "n", xlab = "", ylab = "% of plant reads")
    draw_periods(labels = cc == CORES[1])
    polygon(c(a, rev(a)), c(cal[s], rep(0, length(s))), col = add.alpha("#C2569B", 0.7), border = NA)
    lines(a, P["Trees & shrubs", s], col = "#1B7837", lwd = 2)
    abline(v = on, lty = 2)
    mtext(sprintf("%s: heather stays above %g%% from %s BP", cc, HEATH_ONSET_PCT, big(on)), side = 3, adj = 0, font = 2, cex = 0.8)
    if (cc == CORES[1]) legend("topright", c("heather (Calluna)", "trees & shrubs"), fill = c(add.alpha("#C2569B", 0.7), NA),
                               border = NA, lty = c(NA, 1), lwd = c(NA, 2), col = c(NA, "#1B7837"), bty = "n", cex = 0.8)
  }
  mtext(sprintf("%s vegetation: heather against trees", ds), outer = TRUE, font = 2)
  mtext("Age (cal. yr BP)", side = 1, outer = TRUE, line = 2)
  invisible(dev.off())
}
say("Arrival of heather (first sustained presence at >= %g%% of plant reads):", HEATH_ONSET_PCT)
print_table(onset)
write.table(onset, file.path(RES, "09_heather_onset.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)


# 10. Marine life ---------------------------------------------------------------
## The non-plant eukaryotes by theme, the leading genus inside two themes, and
## a family-level table (several genus names are stand-ins for a relative that
## is missing from the reference database; the family is the safer level).
## In:  DS, sm, SEA_THEME / SEA_ORDER / SEA_COLS (6.4)
## Out: figures/main/10_marine_<dataset>.pdf, results/main/10_family_<dataset>.tsv, 10_leaders.tsv

## 10.1 Themes through time ----
for (ds in SETS) {
  pdf(file.path(FIG, sprintf("10_marine_%s.pdf", ds)), width = 11, height = 8)
  share_lines(share_table(DS[[ds]]$eukaryote, SEA_ORDER, SEA_THEME), SEA_COLS,
              sprintf("%s non-plant eukaryotes: themes", ds), "% of non-plant reads")
  invisible(dev.off())
}

## 10.2 Leaders ----
## herring as a share of fish reads, Emiliania as a share of phytoplankton
## reads, by 2,000-year block and core
PHYTO <- c("Haptophytes", "Green algae", "Diatoms", "Dinoflagellates")
blocks <- cut(sm$age_yrBP, c(-100, 0, 2000, 4000, 6000, 8000, 10000, 12000))
leaders <- NULL
for (ds in SETS) {
  set <- DS[[ds]]$eukaryote
  fish  <- colSums(set$M[set$lin$group == "Fish", , drop = FALSE])
  phyto <- colSums(set$M[set$lin$group %in% PHYTO, , drop = FALSE])
  x <- data.frame(dataset = ds, core = sm$core, block = blocks,
                  clupea = genus_reads(set, "Clupea"), fish = fish,
                  emiliania = genus_reads(set, "Emiliania"), phyto = phyto)
  ## pool the reads of each block before dividing, so small samples do not dominate
  agg <- aggregate(cbind(clupea, fish, emiliania, phyto) ~ dataset + core + block, x, sum)
  agg$clupea_pct_of_fish     <- round(100 * agg$clupea / agg$fish, 1)
  agg$emiliania_pct_of_phyto <- round(100 * agg$emiliania / agg$phyto, 1)
  leaders <- rbind(leaders, agg)
}
leaders <- leaders[order(leaders$dataset, match(leaders$core, CORES), leaders$block), ]
say("Herring share of fish reads and Emiliania share of phytoplankton reads (permissive):")
print_table(leaders[leaders$dataset == "permissive", c("core", "block", "fish", "clupea_pct_of_fish", "phyto", "emiliania_pct_of_phyto")])
write.table(leaders, file.path(RES, "10_leaders.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## 10.3 Family roll-up ----
for (ds in SETS) {
  set <- DS[[ds]]$eukaryote
  fam <- set$lin$family
  fam[is.na(fam)] <- paste0("(no family) ", set$lin$name[is.na(fam)])
  FM <- rowsum(set$M, fam)
  n_gen <- table(fam)[rownames(FM)]
  out <- data.frame(family = rownames(FM), genera = as.vector(n_gen), reads = rowSums(FM),
                    genus_names = as.vector(tapply(set$lin$name, fam, paste, collapse = ", ")[rownames(FM)]),
                    FM, check.names = FALSE)
  write.table(out[order(-out$reads), ], file.path(RES, sprintf("10_family_%s.tsv", ds)), sep = "\t", quote = FALSE, row.names = FALSE)
  multi <- out[out$genera > 1, ]
  say("%s: %d families from %d genera; families holding several genera (largest first):", ds, nrow(FM), nrow(set$M))
  print_table(head(multi[order(-multi$reads), c("family", "genera", "reads", "genus_names")], 12))
}


# 11. Single-sample bursts ------------------------------------------------------
## A genus with most of its reads in one sample is an event, not a community
## member: a carcass or colony if the DNA is damaged, modern contamination if
## it is not. Uses the unfiltered genus matrix, so contaminants show up too.
## In:  GEN, g, gtax, samp, use
## Out: figures/main/11_bursts.pdf, results/main/11_bursts.tsv

tot_u <- rowSums(GEN[, use])
top_s <- use[apply(GEN[, use], 1, which.max)]               # each genus's biggest sample
top_n <- apply(GEN[, use], 1, max)
is_b  <- tot_u >= BURST_MIN_READS & top_n / pmax(tot_u, 1) > BURST_TOP_SHARE
bursts <- data.frame(name = gtax$name[is_b], group = gtax$group[is_b], plant = gtax$is_plant[is_b],
                     label = top_s[is_b], reads = top_n[is_b], share = round(top_n[is_b] / tot_u[is_b], 2),
                     false_class = gtax$false_class[is_b], taxid = gtax$taxid[is_b])
bursts$core <- samp[bursts$label, "core"]
bursts$age  <- samp[bursts$label, "age_yrBP"]
k <- match(paste(bursts$label, bursts$taxid), paste(g$label, g$taxid))   # the burst observation itself
bursts$dmg     <- round(g$dmg[k], 3)
bursts$ad_min  <- round(g$ad_min[k], 3)
bursts$ancient <- g$ad_pass[k]                              # TRUE = damaged enough for its age
bursts <- bursts[order(-bursts$reads), ]
say("BURSTS: %d genera with > %g of their reads in one sample; %d damaged (ancient), %d not",
    nrow(bursts), BURST_TOP_SHARE, sum(is_true(bursts$ancient)), sum(bursts$ancient %in% FALSE))
print_table(head(bursts[, c("name", "group", "label", "core", "age", "reads", "share", "dmg", "ad_min", "ancient", "false_class")], 40))
say("Samples holding the most bursts: %s",
    paste(names(head(sort(table(bursts$label), decreasing = TRUE), 8)),
          head(sort(table(bursts$label), decreasing = TRUE), 8), collapse = ", "))
write.table(bursts, file.path(RES, "11_bursts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## one lane per core; point size = reads; filled = ancient, open = no damage
pdf(file.path(FIG, "11_bursts.pdf"), width = 12, height = 6.5)
par(mar = c(4.6, 5.1, 2.6, 1.1), las = 1)
b <- bursts[!bursts$plant & !is.na(bursts$ancient), ]
y <- match(b$core, rev(CORES)) + ifelse(b$ancient, 0.15, -0.2)
plot(b$age, y, xlim = range(samp$age_yrBP), ylim = c(0.5, length(CORES) + 0.7), yaxt = "n", bty = "n",
     pch = ifelse(b$ancient, 21, 4), bg = CORE_COLS[b$core], cex = 0.6 + 0.5 * log10(b$reads / 1000),
     xlab = "Age (cal. yr BP)", ylab = "", main = "Non-plant bursts: filled = ancient damage, x = no damage")
axis(2, at = seq_along(CORES), labels = rev(CORES), tick = FALSE)
abline(h = seq_along(CORES), col = "grey85")
lab <- head(b[order(-b$reads), ], 25)                       # name the 25 biggest
nth <- ave(seq_len(nrow(lab)), lab$label, lab$ancient, FUN = seq_along)   # 1, 2, 3 ... within one sample
text(lab$age, match(lab$core, rev(CORES)) + ifelse(lab$ancient, 0.15 + 0.09 * nth, -0.2 - 0.09 * nth), lab$name,
     adj = c(0.5, 0.5), cex = 0.6, font = 3)                # names stacked away from the lane
invisible(dev.off())


# 12. Climate and sea level -----------------------------------------------------
## Every driver is read off at each sample's age. All of them, and both
## community axes, trend across the Holocene, so a correlation here shows that
## two things changed over the same millennia, not that one drove the other.
## In:  cleandata/Climate/<core>_SAT.csv and _SST.csv (LGMR), coral_eNd_curve.csv,
##      rawdata/Climate/Paltide_RSL_<cell>.csv (year = thousand years BP), AXIS (8.2), DS
## Out: sm$sat, sm$sst, sm$eNd, sm$rsl, sm$rsl_rate
##      figures/main/12_climate.pdf, results/main/12_driver_correlations.tsv

## 12.1 Join ----
## straight-line interpolation of each curve to the sample ages
at_age <- function(x, y, age) approx(x, y, xout = age, rule = 2, ties = mean)$y
eNd <- read.csv(file.path(PATH_CLIM, "coral_eNd_curve.csv"))
sm$eNd <- at_age(eNd$age_ka_BP * 1000, eNd$median, sm$age_yrBP)
for (cc in CORES) {
  k   <- sm$core == cc
  sat <- read.csv(file.path(PATH_CLIM, paste0(cc, "_SAT.csv")))
  sst <- read.csv(file.path(PATH_CLIM, paste0(cc, "_SST.csv")))
  rsl <- read.csv(file.path(PATH_RSL, paste0("Paltide_RSL_", RSL_FILE[[cc]], ".csv")))
  sm$sat[k] <- at_age(sat$age, sat$sat, sm$age_yrBP[k])
  sm$sst[k] <- at_age(sst$age, sst$sst, sm$age_yrBP[k])
  sm$rsl[k] <- at_age(rsl$year * 1000, rsl$rsl, sm$age_yrBP[k])
  ## rate of sea-level rise: change over the 500 years centred on the sample, in m per 1,000 yr
  sm$rsl_rate[k] <- (at_age(rsl$year * 1000, rsl$rsl, sm$age_yrBP[k] - 250) -
                       at_age(rsl$year * 1000, rsl$rsl, sm$age_yrBP[k] + 250)) / 0.5
}
DRIVERS <- c(sat = "Air temperature (C)", sst = "Sea surface temperature (C)",
             eNd = "eNd (Rockall corals)", rsl = "Relative sea level (m)")

## 12.2 Community axes against the drivers ----
drv <- NULL
for (ds in SETS) for (sb in SUBSETS) {
  a <- AXIS[AXIS$dataset == ds & AXIS$subset == sb & !AXIS$modern, ]
  drv <- rbind(drv, data.frame(dataset = ds, subset = sb, n = nrow(a),
                               t(sapply(names(DRIVERS), function(v) round(rho(a$pc1, sm[a$label, v]), 2))),
                               age = round(rho(a$pc1, a$age_yrBP), 2)))
}
say("Spearman correlation of each main axis (PC1) with each driver, and with age itself:")
print_table(drv)
write.table(drv, file.path(RES, "12_driver_correlations.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## 12.3 Wetland and coastal plants against sea-level rise ----
## early Holocene flooding of low ground should show as wetland and coastal
## plants when the sea is rising fastest
wet <- NULL
for (ds in SETS) {
  P <- share_table(DS[[ds]]$vegetation, LAND_ORDER)
  w <- P["Wetland & aquatic", ] + P["Coastal", ]
  ok12 <- !sm$modern & !is.na(w)
  wet <- rbind(wet, data.frame(dataset = ds, sm[ok12, c("label", "core", "age_yrBP", "rsl_rate")], wet_pct = w[ok12]))
  say("%s: wetland + coastal %% vs rate of sea-level rise, Spearman %.2f (n = %d); by core: %s", ds,
      rho(w[ok12], sm$rsl_rate[ok12]), sum(ok12),
      paste(CORES, sapply(CORES, function(cc) sprintf("%.2f", rho(w[ok12 & sm$core == cc], sm$rsl_rate[ok12 & sm$core == cc]))), collapse = ", "))
}

## 12.4 Figure ----
pdf(file.path(FIG, "12_climate.pdf"), width = 11, height = 8)
par(mfrow = c(2, 3), mar = c(4.6, 4.6, 2.8, 1.1), las = 1)
for (v in names(DRIVERS)) {
  plot(sm$age_yrBP, sm[[v]], type = "n", bty = "n", xlab = "Age (cal. yr BP)", ylab = DRIVERS[[v]], main = DRIVERS[[v]])
  for (cc in CORES) { k <- which(sm$core == cc); k <- k[order(sm$age_yrBP[k])]
    lines(sm$age_yrBP[k], sm[[v]][k], col = CORE_COLS[[cc]], lwd = 2, type = "o", pch = 16, cex = 0.5) }
}
legend("bottomright", CORES, col = CORE_COLS[CORES], lwd = 2, bty = "n", cex = 0.8)
w <- wet[wet$dataset == "permissive", ]
plot(w$age_yrBP, w$wet_pct, pch = 21, bg = CORE_COLS[w$core], bty = "n", xlab = "Age (cal. yr BP)",
     ylab = "% of plant reads", main = "Wetland + coastal plants (permissive)")
plot(w$rsl_rate, w$wet_pct, pch = 21, bg = CORE_COLS[w$core], bty = "n", xlab = "Sea-level rise (m per 1,000 yr)",
     ylab = "% of plant reads", main = "... against the rate of sea-level rise")
invisible(dev.off())


# 13. The last 2,000 years ------------------------------------------------------
## The youngest sediment is where a human signal in the sea would be, and also
## where the data are weakest: less DNA, less damage to test, more false
## signal. 13.1 shows that; 13.2 asks whether a difference between YOUNG and
## OLD (0.8) survives once yield and damage are in the model.
## In:  GEN, RPM, g, sm, DS, group_matrix()
## Out: figures/main/13_last_2000.pdf, results/main/13_sample_quality.tsv, 13_period_tests.tsv

## 13.1 Sample quality by age ----
q <- data.frame(sm[, c("label", "core", "age_yrBP", "modern", "false_share")],
                plant_rpm = colSums(RPM[gtax$is_plant, use]),
                other_rpm = colSums(RPM[!gtax$is_plant, use]))
tested <- g[g$tested, ]                                     # every observation with a damage estimate
q$n_tested   <- as.vector(table(factor(tested$label, levels = q$label)))
q$dmg_median <- as.vector(tapply(tested$dmg, factor(tested$label, levels = q$label), median))   # NA if none tested
q$rlen_mean  <- as.vector(tapply(g$mean_rlen * g$n_reads, factor(g$label, levels = q$label), sum) /
                            tapply(g$n_reads, factor(g$label, levels = q$label), sum))          # read-weighted
ab <- cut(q$age_yrBP, c(-100, 0, 1000, 2000, 4000, 8000, 12000))
say("Sample quality by age (medians):")
print_table(data.frame(age = levels(ab), samples = as.vector(table(ab)),
                plant_rpm = round(as.vector(tapply(q$plant_rpm, ab, median))),
                other_rpm = round(as.vector(tapply(q$other_rpm, ab, median))),
                n_tested  = round(as.vector(tapply(q$n_tested, ab, median))),
                damage    = round(as.vector(tapply(q$dmg_median, ab, median, na.rm = TRUE)), 3),
                read_len  = round(as.vector(tapply(q$rlen_mean, ab, median)), 1),
                false_pct = round(100 * as.vector(tapply(q$false_share, ab, median)), 1)))
write.table(q, file.path(RES, "13_sample_quality.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

pdf(file.path(FIG, "13_last_2000.pdf"), width = 11, height = 7.5)
par(mfrow = c(2, 3), mar = c(4.6, 4.6, 2.8, 1.1), las = 1)
qplot <- function(y, ylab, main, log = ""){
  plot(q$age_yrBP, y, log = log, pch = ifelse(q$modern, 24, 21), bg = CORE_COLS[q$core], bty = "n",
       xlab = "Age (cal. yr BP)", ylab = ylab, main = main)
  abline(v = c(YOUNG[2], OLD[2]), lty = 3)
}
qplot(q$plant_rpm, "reads per million", "(a) Plant DNA yield", "y")
legend("bottomright", CORES, pt.bg = CORE_COLS[CORES], pch = 21, bty = "n", cex = 0.8)
qplot(q$other_rpm, "reads per million", "(b) Non-plant DNA yield", "y")
qplot(q$dmg_median, "median damage of tested observations", "(c) Damage")
qplot(q$n_tested, "observations with >= 100 reads", "(d) How much can be tested", "y")
qplot(q$rlen_mean, "mean read length (bp)", "(e) Read length")
qplot(100 * q$false_share, "% of genus reads flagged in section 4", "(f) False-signal share")
invisible(dev.off())

## 13.2 YOUNG against OLD ----
## Each group's abundance as a centred log-ratio (log of its reads relative to
## the geometric mean of all groups in that sample; 0.5 added so zeros can be
## logged). Three tests per group:
##   p_wilcox     = YOUNG vs OLD, nothing else considered
##   p_period     = the period term in  clr ~ period + core
##   p_controlled = the same term after adding damage and log10(yield)
## If a difference is real it should survive the third test.
clr <- function(G) { L <- log(G + 0.5); sweep(L, 2, colMeans(L)) }
in_young <- q$age_yrBP > YOUNG[1] & q$age_yrBP <= YOUNG[2]
in_old   <- q$age_yrBP > OLD[1]   & q$age_yrBP <= OLD[2]
period_tests <- NULL
for (ds in SETS) for (sb in c("vegetation", "eukaryote")) {
  G <- if (sb == "vegetation") group_matrix(DS[[ds]][[sb]], LAND_ORDER) else
    group_matrix(DS[[ds]][[sb]], SEA_ORDER, SEA_THEME)
  keep13 <- (in_young | in_old) & colSums(G) >= MIN_SHARE_READS
  C <- clr(G[, keep13])
  d <- data.frame(period = factor(ifelse(in_young[keep13], "young", "old"), levels = c("old", "young")),
                  core = q$core[keep13], damage = q$dmg_median[keep13],
                  yield = log10(if (sb == "vegetation") q$plant_rpm[keep13] else q$other_rpm[keep13]))
  for (grp in rownames(C)) {
    d$y <- C[grp, ]
    m1 <- summary(lm(y ~ period + core, d))$coefficients
    m2 <- summary(lm(y ~ period + core + damage + yield, d))$coefficients   # drops samples with no damage estimate
    period_tests <- rbind(period_tests, data.frame(
      dataset = ds, subset = sb, group = grp, n_young = sum(d$period == "young"), n_old = sum(d$period == "old"),
      n_controlled = sum(!is.na(d$damage)), young_minus_old = round(m1["periodyoung", 1], 2),
      p_wilcox = wilcox.test(y ~ period, d, exact = FALSE)$p.value,
      p_period = m1["periodyoung", 4], p_controlled = m2["periodyoung", 4]))
  }
}
say("YOUNG (%d-%d BP) against OLD (%d-%d BP), centred log-ratio of each group:", YOUNG[1], YOUNG[2], OLD[1], OLD[2])
print_table(format(period_tests, digits = 2))
say("Groups with p < 0.05: %d by Wilcoxon, %d with core in the model, %d after damage and yield are added",
    sum(period_tests$p_wilcox < 0.05), sum(period_tests$p_period < 0.05), sum(period_tests$p_controlled < 0.05))
write.table(period_tests, file.path(RES, "13_period_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)


# 14. Write out -----------------------------------------------------------------
## The six matrices as text (genus table + one column per sample), the whole
## DS list as .rds for later scripts, the sample table with every column added
## above, and the R session.
## Out: results/main/14_matrix_<dataset>_<subset>.tsv.gz, 14_datasets.rds,
##      14_samples.tsv, 14_session_info.txt

for (ds in SETS) for (sb in SUBSETS) {
  set <- DS[[ds]][[sb]]
  out <- data.frame(set$lin[, c("taxid", "name", "kingdom", "phylum", "class", "order", "family", "group")],
                    set$M, check.names = FALSE)
  gz <- gzfile(file.path(RES, sprintf("14_matrix_%s_%s.tsv.gz", ds, sb)), "w")
  write.table(out, gz, sep = "\t", quote = FALSE, row.names = FALSE)
  close(gz)
}
saveRDS(DS, file.path(RES, "14_datasets.rds"))
write.table(sm, file.path(RES, "14_samples.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(RES, "14_session_info.txt"))
say("DONE. Figures in %s, tables in %s.", FIG, RES)
