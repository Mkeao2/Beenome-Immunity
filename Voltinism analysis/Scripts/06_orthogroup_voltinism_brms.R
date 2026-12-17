# Run from the project root. Sourcing this script prepares the data.
library(brms)

voltinism_data <- read.csv(
  "Voltinism analysis/Source data files/Published_voltinism.csv"
)
orthogroup_counts <- data.table::fread(
  "Immune analyses/Source data/Orthogroups.GeneCountbyTaxa.tsv"
)
tree <- ape::read.tree(
  "Voltinism analysis/Source data files/Beenome100_330t_BUSCO_Dated_FinalTree_7Aug2026.tre"
)

voltinism_data$Species <- gsub(" ", "_", trimws(voltinism_data$Species), fixed = TRUE)
stopifnot(!anyDuplicated(voltinism_data$Species), !anyDuplicated(orthogroup_counts$Orthogroup))

species <- intersect(names(orthogroup_counts)[-1], tree$tip.label)
voltinism_data <- subset(
  voltinism_data,
  Species %in% species & Voltinism %in% c("Univoltine", "Bivoltine", "Multivoltine")
)
voltinism_data$Bivariate <- ifelse(
  voltinism_data$Voltinism %in% c("Bivoltine", "Multivoltine"), 1L,
  ifelse(voltinism_data$Voltinism == "Univoltine", 0L, NA_integer_)
)
voltinism_data$MultipleGenerations <- voltinism_data$Bivariate
A <- ape::vcv.phylo(tree, corr = TRUE)

orthogroup_model_data <- function(orthogroup) {
  stopifnot(is.character(orthogroup), length(orthogroup) == 1L)
  row <- match(orthogroup, orthogroup_counts$Orthogroup)
  if (is.na(row)) stop("Unknown orthogroup: ", orthogroup)

  dat <- voltinism_data
  dat$CopyNumber <- vapply(
    dat$Species, function(species) orthogroup_counts[[species]][row], numeric(1)
  )
  dat <- subset(dat, !is.na(CopyNumber))
  if (length(unique(dat$CopyNumber)) < 2L ||
      length(unique(dat$MultipleGenerations)) < 2L) {
    stop("Both copy number and voltinism must vary for ", orthogroup)
  }
  dat$LogCopyNumber <- as.numeric(scale(log1p(dat$CopyNumber)))
  dat
}

orthogroup_formula <- bf(
  MultipleGenerations ~ LogCopyNumber + (1 | gr(Species, cov = A))
)

fit_orthogroup <- function(orthogroup) {
  dat <- orthogroup_model_data(orthogroup)
  brm(
    orthogroup_formula,
    data = dat,
    data2 = list(A = A[dat$Species, dat$Species]),
    family = bernoulli(),
    prior = c(
      prior(normal(0, 1), class = "b"),
      prior(normal(0, 1.5), class = "Intercept"),
      prior(exponential(1), class = "sd")
    ),
    chains = 4, cores = 4, seed = 2026,
    control = list(adapt_delta = 0.95)
  )
}

joint_orthogroup_formula <- bf(
  MultipleGenerations ~ CopyNumbers + (1 | gr(Species, cov = A))
)

joint_orthogroup_data <- function() {
  dat <- voltinism_data
  counts <- t(as.matrix(orthogroup_counts[, dat$Species, with = FALSE]))
  colnames(counts) <- orthogroup_counts$Orthogroup
  if (anyNA(counts) || any(counts < 0)) {
    stop("Joint modeling requires observed, nonnegative copy numbers for every species.")
  }
  varies <- apply(counts, 2, function(x) any(x != x[1]))
  dat$CopyNumbers <- scale(log1p(counts[, varies, drop = FALSE]))
  dat
}

joint_orthogroup_priors <- function(n_groups, expected_signals) {
  stopifnot(length(expected_signals) == 1L, is.finite(expected_signals),
            expected_signals > 0, expected_signals < n_groups)
  shrinkage <- sprintf(
    "horseshoe(df = 3, par_ratio = %.16g)",
    expected_signals / (n_groups - expected_signals)
  )
  c(
    set_prior(shrinkage, class = "b"),
    prior(normal(0, 1.5), class = "Intercept"),
    prior(exponential(1), class = "sd")
  )
}

fit_all_orthogroups <- function(expected_signals = 10, chains = 4, cores = chains, ...) {
  dat <- joint_orthogroup_data()
  brm(
    joint_orthogroup_formula,
    data = dat,
    data2 = list(A = A[dat$Species, dat$Species]),
    family = bernoulli(),
    prior = joint_orthogroup_priors(ncol(dat$CopyNumbers), expected_signals),
    chains = chains, cores = cores, seed = 2026,
    control = list(adapt_delta = 0.99),
    ...
  )
}

summarize_orthogroups <- function(fit) {
  effects <- fixef(fit)
  is_group <- startsWith(rownames(effects), "CopyNumbers")
  groups <- sub("^CopyNumbers", "", rownames(effects)[is_group])
  results <- data.frame(Orthogroup = orthogroup_counts$Orthogroup)
  row <- match(results$Orthogroup, groups)
  results$Estimated <- !is.na(row)
  results$LogOdds <- effects[is_group, "Estimate"][row]
  results$Lower95 <- effects[is_group, "Q2.5"][row]
  results$Upper95 <- effects[is_group, "Q97.5"][row]
  results
}
