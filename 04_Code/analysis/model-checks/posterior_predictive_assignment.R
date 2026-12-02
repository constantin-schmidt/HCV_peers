##  Posterior predictive checks for the intervention assignment model  ##
##########################################################################
##  Statistics are computed on the starts and on cumulative starts
##  (ODN exposed once its first peer has started), for both the
##  observed and the replicated data.
##
##  Output: table with posterior predictive p-values, printed and
##          saved as LaTeX.
##########################################################################
library(rstan); library(dplyr); library(tidyr)
set.seed(2026)

load("./03_Data/HEPana.RData")
fit_full_bayes <- readRDS("./03_Data/ZZ_Temp/fit_full_bayes.rds")

# --- Inputs ------------------------------------------------------------------
first_month <- "2018-01"  # first month in peers could start working
last_month  <- NULL       # last month in the Stan data (NULL = all)
odn_order   <- NULL       # ODN row order in the Stan data (NULL = alphabetical)
n_draws     <- 20000      # number of posterior draws used
out_dir     <- "./05_ResultsAndDiagnostics/graphs_appendix"

###########################################
##  Observed peers working, ODN x Month  ##
###########################################

HEP.peers <- HEP.ana |>
  filter(ODN != "Prison/Detention centre", Month < "2021-06") |>
  mutate(
    ODN           = as.character(ODN),
    Month         = as.character(Month),
    NumberOfPeers = as.numeric(as.character(NumberOfPeers))
  )

if (anyDuplicated(HEP.peers[, c("ODN", "Month")])) stop("Duplicate ODN-month rows found.")

peers_wide <- HEP.peers |>
  select(ODN, Month, NumberOfPeers) |>
  pivot_wider(names_from = Month, values_from = NumberOfPeers)

W_all <- as.matrix(peers_wide[, -1])                 # all months, peers working
rownames(W_all) <- peers_wide$ODN
if (is.null(odn_order)) odn_order <- sort(rownames(W_all))
W_all <- W_all[odn_order, sort(colnames(W_all)), drop = FALSE]

# Restrict to the Stan time window
months_all <- colnames(W_all)
in_window  <- rep(TRUE, length(months_all))
if (!is.null(first_month)) in_window <- in_window & months_all >= first_month
if (!is.null(last_month))  in_window <- in_window & months_all <= last_month
first_idx <- which(in_window)[1]

W_obs <- W_all[, in_window, drop = FALSE]
if (anyNA(W_obs)) warning("Some ODN-months are missing (NA) in the observed data.")

# Peers working in the month before the window (0 if no earlier month)
W_before <- if (first_idx > 1) W_all[, first_idx - 1] else rep(0, nrow(W_all))
if (any(W_before > 0)) {
  warning(sum(W_before > 0), " ODN(s) already have peers working before the window; ",
          "those peers are not counted as starts.")
}

#############################
##  Observed peer starts   ##
#############################
Starts_obs <- pmax(W_obs - cbind(W_before, W_obs[, -ncol(W_obs), drop = FALSE]), 0)
dimnames(Starts_obs) <- dimnames(W_obs)

##################################
##  Replicated peer starts      ##
##################################

Mu_assgn <- rstan::extract(fit_full_bayes, pars = "Mu_assgn")[[1]]  # S x ODN x Month
if (!all(dim(Mu_assgn)[2:3] == dim(Starts_obs))) {
  stop(sprintf(
    "Observed data are %d x %d but Mu_assgn is %d x %d (ODN x Month). Set first_month/last_month to the Stan time window.",
    nrow(Starts_obs), ncol(Starts_obs), dim(Mu_assgn)[2], dim(Mu_assgn)[3]))
}

keep <- sort(sample(dim(Mu_assgn)[1], min(n_draws, dim(Mu_assgn)[1])))
Mu   <- Mu_assgn[keep, , , drop = FALSE]
S <- dim(Mu)[1]; N <- dim(Mu)[2]; Tn <- dim(Mu)[3]

Starts_rep <- array(rpois(length(Mu), as.vector(Mu)), dim = dim(Mu))

##########################
##  Summary statistics  ##
##########################
Exposed_obs <- t(apply(Starts_obs, 1, cumsum)) > 0     # ODN x Month

Exposed_rep <- Starts_rep > 0                           # S x ODN x Month
for (t in 2:Tn) Exposed_rep[, , t] <- Exposed_rep[, , t - 1] | Exposed_rep[, , t]

# Month of first start (index, 1 = first month); NA = no start
onset_obs <- apply(Starts_obs > 0, 1, function(x) match(TRUE, x))

S_flat    <- matrix(Starts_rep > 0, nrow = S * N, ncol = Tn)  # rows = (draw, ODN)
onset_rep <- max.col(S_flat, ties.method = "first")
onset_rep[rowSums(S_flat) == 0] <- NA
onset_rep <- matrix(onset_rep, nrow = S, ncol = N)             # S x ODN

T_obs <- c(
  n_starts        = sum(Starts_obs),
  n_ever_exposed  = sum(Exposed_obs[, Tn]),
  mean_onset      = mean(onset_obs, na.rm = TRUE),
  sd_onset        = sd(onset_obs, na.rm = TRUE),
  exposed_cells   = sum(Exposed_obs),
  n_multi_start   = sum(rowSums(Starts_obs) >= 2),
  start_cells     = sum(Starts_obs > 0),
  max_starts      = max(Starts_obs)
)

T_rep <- cbind(
  n_starts        = rowSums(Starts_rep),
  n_ever_exposed  = rowSums(Exposed_rep[, , Tn]),
  mean_onset      = rowMeans(onset_rep, na.rm = TRUE),
  sd_onset        = apply(onset_rep, 1, sd, na.rm = TRUE),
  exposed_cells   = rowSums(Exposed_rep),
  n_multi_start   = rowSums(rowSums(Starts_rep, dims = 2) >= 2),
  start_cells     = rowSums(Starts_rep > 0),
  max_starts      = apply(Starts_rep, 1, max)
)

#############
##  Table  ##
#############

labels <- c(
  n_starts       = "Total peer starts",
  n_ever_exposed = "Networks ever exposed",
  mean_onset     = "Mean month of first start",
  sd_onset       = "SD month of first start",
  exposed_cells  = "Exposed network-months",
  n_multi_start  = "Networks with $\\geq$ 2 starts",
  start_cells    = "Network-months with a start",
  max_starts     = "Maximum starts in a network-month"
)

ppc_table <- data.frame(
  Statistic = labels[names(T_obs)],
  Observed  = T_obs,
  Median    = apply(T_rep, 2, median,   na.rm = TRUE),
  Lower95   = apply(T_rep, 2, quantile, 0.025, na.rm = TRUE),
  Upper95   = apply(T_rep, 2, quantile, 0.975, na.rm = TRUE),
  ppp       = colMeans(sweep(T_rep, 2, T_obs, ">="), na.rm = TRUE),  # P(T_rep >= T_obs)
  row.names = NULL
)

print(ppc_table, digits = 3)

# LaTeX
digits <- c(mean_onset = 1, sd_onset = 1)
fmt <- function(x) {
  d <- ifelse(names(T_obs) %in% names(digits), digits[names(T_obs)], 0)
  sprintf("%.*f", as.integer(d), x)
}

rows <- sprintf("    %s & %s & %s & [%s, %s] & %.3f \\\\",
                ppc_table$Statistic,
                fmt(ppc_table$Observed), fmt(ppc_table$Median),
                fmt(ppc_table$Lower95),  fmt(ppc_table$Upper95),
                ppc_table$ppp)

caption <- sprintf(paste0(
  "Posterior predictive checks for the intervention assignment model, ",
  "based on %d replicated datasets of monthly peer starts. ",
  "Observed starts are month-on-month increases in the number of peers working. ",
  "A network is exposed from the month of its first start. ",
  "Months are indexed from 1 = %s. ",
  "$p$ is the posterior predictive p-value $P(T(y^{rep}) \\geq T(y^{obs}))$; ",
  "values close to 0 or 1 indicate misfit."),
  S, format(as.Date(paste0(colnames(Starts_obs)[1], "-01")), "%B %Y"))

tex <- c(
  "\\begin{table}",
  "  \\centering",
  "  \\begin{tabular}{lrrcr}",
  "    \\hline",
  "    Statistic & Observed & Replicated median & 95\\% interval & $p$ \\\\",
  "    \\hline",
  rows,
  "    \\hline",
  "  \\end{tabular}",
  paste0("  \\caption{", caption, "}"),
  "  \\label{tab:ppc_assignment}",
  "\\end{table}"
)

writeLines(tex, file.path(out_dir, "ppc_assignment_table.tex"))
