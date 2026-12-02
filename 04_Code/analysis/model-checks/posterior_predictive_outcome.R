##################################################################
##  Posterior predictive checks for the paper
##
##    Table 1   A. Test statistics
##              B. Coverage of central posterior predictive intervals
##    Table 2   By ODN: observed vs replicated mean and standard
##              deviation, coverage and p-values
##    Figure    Total over all ODNs: observed vs posterior predictive
##              mean with 50% and 95% intervals
##################################################################
library(dplyr)
library(ggplot2)

##----------------------------

# User input ##
out_dir   = "./05_ResultsAndDiagnostics/appendix_graphs/" 
levels_ci = c(0.50, 0.80, 0.95)    # nominal levels of the predictive intervals

##----------------------------
##  0) Data

load('./03_Data/ZZ_Temp/posterior_predictions_full_bayes.RData')   # PosteriorPredictions [draws x ODN x month]
load('./03_Data/ZZ_Temp/panel_het_blue.RData')                     # panel_list (Y, G)
load("./03_Data/ZZ_Temp/HEP_dta_short.RData")                      # HEP.dta.short (labels)

PP = PosteriorPredictions
S  = dim(PP)[1]

odn_levels   = as.character(unique(HEP.dta.short$ODN))
month_levels = as.character(unique(HEP.dta.short$Month))
n = length(odn_levels); m = length(month_levels)
stopifnot(dim(PP)[2] == n, dim(PP)[3] == m)

y_var = panel_list$Outcome_var
Y     = matrix(as.numeric(as.matrix(panel_list$Y)), n, m)

## Draws are indexed by position: check the label order against the outcome
Y_hep = matrix(NA_real_, n, m)
Y_hep[cbind(match(as.character(HEP.dta.short$ODN),   odn_levels),
            match(as.character(HEP.dta.short$Month), month_levels))] = HEP.dta.short[[y_var]]
if (!isTRUE(all.equal(Y_hep, Y, check.attributes = FALSE)))
  stop("panel_list$Y does not match ", y_var, " in HEP.dta.short in unique(ODN) x unique(Month) order.")

## Pre/post split: the same rule that chooses phi_0 / phi_a in the predictions (t < G[i] is pre)
G = as.vector(panel_list$G)
if (any(G < 1, na.rm = TRUE))
  warning("Some G < 1 (never-treated coded as 0?): the prediction code then uses phi_a in all their months.")
post = outer(G, seq_len(m), function(g, t) t >= g)          # ODN x month
post[is.na(post)] = FALSE
obs_ok = !is.na(Y)

cat(sprintf("%d draws, %d ODNs, %d months; %d pre- and %d post-intervention ODN-months observed\n",
            S, n, m, sum(obs_ok & !post), sum(obs_ok & post)))

##----------------------------
##  1) Test statistics

stat_labels = c(
  mean_all  = "Mean",
  mean_pre  = "Mean, pre-intervention",
  mean_post = "Mean, post-intervention",
  sd_all    = "Standard deviation",
  max_all   = "Maximum",
  zeros     = "Proportion of zeros")

test_stats = function(y) {
  c(mean_all  = mean(y[obs_ok]),
    mean_pre  = mean(y[obs_ok & !post]),
    mean_post = mean(y[obs_ok &  post]),
    sd_all    = sd(y[obs_ok]),
    max_all   = max(y[obs_ok]),
    zeros     = mean(y[obs_ok] == 0))
}

## Posterior predictive p-value, ties counted half (the outcome is discrete)
ppp = function(t_rep, t_obs) mean(t_rep > t_obs) + 0.5 * mean(t_rep == t_obs)

T_obs = test_stats(Y)
T_rep = t(vapply(seq_len(S), function(b) test_stats(matrix(PP[b, , ], n, m)),
                 numeric(length(T_obs))))
colnames(T_rep) = names(T_obs)

tab_stats = data.frame(
  key        = names(T_obs),
  statistic  = unname(stat_labels[names(T_obs)]),
  observed   = unname(T_obs),
  rep_median = apply(T_rep, 2, median),
  rep_lo     = apply(T_rep, 2, quantile, 0.025),
  rep_hi     = apply(T_rep, 2, quantile, 0.975),
  p_value    = sapply(names(T_obs), function(k) ppp(T_rep[, k], T_obs[[k]])),
  row.names  = NULL)

## Drop statistics that are undefined (e.g. no pre-intervention months) or
## uninformative (no zeros in the data or in the typical replicate)
drop = !is.finite(tab_stats$observed)
if (T_obs[["zeros"]] == 0 && median(T_rep[, "zeros"]) == 0) drop = drop | tab_stats$key == "zeros"
tab_stats = tab_stats[!drop, ]

##----------------------------
##  2) Coverage of central posterior predictive intervals
##
##  Intervals are inclusive and the outcome is a count, so coverage
##  can lie a little above the nominal level, more so for small counts.

K    = length(levels_ci)
p_lo = (1 - levels_ci) / 2
Q    = apply(PP, c(2, 3), quantile, probs = c(p_lo, 1 - p_lo), names = FALSE)   # [2K x ODN x month]
inside = lapply(seq_len(K), function(k) Y >= Q[k, , ] & Y <= Q[K + k, , ])
names(inside) = sprintf("%g%%", 100 * levels_ci)

groups = list("All ODN-months"    = obs_ok,
              "Pre-intervention"  = obs_ok & !post,
              "Post-intervention" = obs_ok &  post)
tab_cov = do.call(rbind, lapply(names(groups), function(g) {
  sel = groups[[g]]
  data.frame(period = g, n = sum(sel),
             as.list(sapply(inside, function(x) mean(x[sel]))), check.names = FALSE)
}))
tab_cov = tab_cov[tab_cov$n > 0, ]

##----------------------------
##  3) By ODN

tab_odn = do.call(rbind, lapply(seq_len(n), function(i) {
  ok = obs_ok[i, ]
  Yr = matrix(PP[, i, ], S, m)[, ok, drop = FALSE]                # draws x observed months
  yi = Y[i, ok]
  mean_rep = rowMeans(Yr)
  sd_rep   = apply(Yr, 1, sd)
  data.frame(ODN            = odn_levels[i],
             months         = sum(ok),
             observed_mean  = mean(yi),
             predicted_mean = mean(mean_rep),
             observed_sd    = sd(yi),
             predicted_sd   = mean(sd_rep),
             predicted_sd_lo = unname(quantile(sd_rep, 0.025)),
             predicted_sd_hi = unname(quantile(sd_rep, 0.975)),
             as.list(sapply(inside, function(x) mean(x[i, ok]))),
             p_mean         = ppp(mean_rep, mean(yi)),
             p_sd           = ppp(sd_rep, sd(yi)),
             check.names = FALSE)
}))
tab_odn$flag = with(tab_odn, pmin(p_mean, 1 - p_mean, p_sd, 1 - p_sd) < 0.05)

##----------------------------
##  Console summary

k_hi = which.max(levels_ci)
cov_hi_odn = tab_odn[[names(inside)[k_hi]]]

cat("\n== Table 1A: test statistics ==\n")
print(transform(tab_stats[, -1],
                observed = round(observed, 3), rep_median = round(rep_median, 3),
                rep_lo = round(rep_lo, 3), rep_hi = round(rep_hi, 3), p_value = round(p_value, 3)),
      row.names = FALSE)

cat("\n== Table 1B: coverage of posterior predictive intervals ==\n")
tab_cov_print = tab_cov
for (nm in names(inside)) tab_cov_print[[nm]] = sprintf("%.1f%%", 100 * tab_cov[[nm]])
print(tab_cov_print, row.names = FALSE)

cat("\n== Table S1: by ODN ==\n")
tab_odn_print = tab_odn
num_cols = sapply(tab_odn_print, is.numeric) & names(tab_odn_print) != "months"
tab_odn_print[num_cols] = lapply(tab_odn_print[num_cols], round, 2)
print(tab_odn_print, row.names = FALSE)

cat(sprintf(paste0("\nOf %d observed ODN-months, %.1f%% fell inside the %s posterior predictive interval ",
                   "(pre-intervention %.1f%%, post-intervention %.1f%%); by ODN, coverage ranged from %.1f%% to %.1f%%.\n"),
            tab_cov$n[1], 100 * tab_cov[[names(inside)[k_hi]]][1], names(inside)[k_hi],
            100 * tab_cov[[names(inside)[k_hi]]][tab_cov$period == "Pre-intervention"][1],
            100 * tab_cov[[names(inside)[k_hi]]][tab_cov$period == "Post-intervention"][1],
            100 * min(cov_hi_odn), 100 * max(cov_hi_odn)))
cat(sprintf("%d of %d ODNs have a p-value below 0.05 or above 0.95 for the mean or the SD%s\n",
            sum(tab_odn$flag), n,
            if (any(tab_odn$flag)) paste0(": ", paste(tab_odn$ODN[tab_odn$flag], collapse = ", ")) else "."))

##----------------------------
##  4) Save tables (CSV and LaTeX)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(tab_stats, file.path(out_dir, "ppc_test_statistics.csv"), row.names = FALSE)
write.csv(tab_cov,   file.path(out_dir, "ppc_coverage.csv"),        row.names = FALSE)
write.csv(tab_odn,   file.path(out_dir, "ppc_by_odn.csv"),          row.names = FALSE)

tex_esc = function(x) gsub("([&%_#$])", "\\\\\\1", x)
f       = function(x, d) formatC(x, format = "f", digits = d)
pct     = function(x) paste0(f(100 * x, 1), "\\%")
tex_row = function(x, nc) paste0(paste(c(x, rep("", nc - length(x))), collapse = " & "), " \\\\")

## Table 1: panels A and B as two tabulars in one table
dig = ifelse(tab_stats$key == "zeros", 3, ifelse(tab_stats$key == "max_all", 0, 1))
tex_main = c(
  "\\begin{table}[!t]",
  "\\centering",
  "\\small",
  sprintf(paste0("\\caption{Posterior predictive checks of the outcome model, based on %d posterior draws. ",
                 "(A)~Test statistics of the observed data, $T(y)$, and of data replicated from the ",
                 "posterior predictive distribution, $T(y^{\\mathrm{rep}})$, computed over all ODN-months, ",
                 "with posterior predictive $p$-values $P(T(y^{\\mathrm{rep}}) \\geq T(y) \\mid y)$. ",
                 "(B)~Share of observed counts inside central posterior predictive intervals.}"), S),
  "\\label{tab:ppc}",
  "\\begin{tabular}{lrrr}",
  "\\multicolumn{4}{l}{\\textit{A. Test statistics}} \\\\",
  "\\toprule",
  tex_row(c("Statistic", "$T(y)$", "$T(y^{\\mathrm{rep}})$, median [95\\% interval]", "$p$"), 4),
  "\\midrule",
  sapply(seq_len(nrow(tab_stats)), function(r) with(tab_stats[r, ], tex_row(c(
    tex_esc(statistic), f(observed, dig[r]),
    sprintf("%s [%s, %s]", f(rep_median, dig[r]), f(rep_lo, dig[r]), f(rep_hi, dig[r])),
    f(p_value, 2)), 4))),
  "\\bottomrule",
  "\\end{tabular}",
  "",
  "\\bigskip",
  sprintf("\\begin{tabular}{lr%s}", strrep("r", K)),
  sprintf("\\multicolumn{%d}{l}{\\textit{B. Coverage of posterior predictive intervals}} \\\\", K + 2),
  "\\toprule",
  sprintf("& & \\multicolumn{%d}{c}{Nominal level} \\\\", K),
  sprintf("\\cmidrule(lr){3-%d}", K + 2),
  tex_row(c("Observations", "$n$", tex_esc(names(inside))), K + 2),
  "\\midrule",
  sapply(seq_len(nrow(tab_cov)), function(r) tex_row(c(
    tab_cov$period[r], tab_cov$n[r],
    sapply(names(inside), function(nm) pct(tab_cov[[nm]][r]))), K + 2)),
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}")
writeLines(tex_main, file.path(out_dir, "ppc_table.tex"))

## Table S1: by ODN
nc_odn = 6 + K + 2
tex_odn = c(
  "\\begin{table}[!t]",
  "\\centering",
  "\\small",
  paste0("\\caption{Posterior predictive checks by ODN. Mean and standard deviation (SD) of the ",
         "monthly counts, observed ($y$) and averaged over replicated data sets ($y^{\\mathrm{rep}}$), ",
         "share of months inside central posterior predictive intervals, and posterior predictive ",
         "$p$-values for the ODN mean and SD.}"),
  "\\label{tab:ppc_odn}",
  sprintf("\\begin{tabular}{l%s}", strrep("r", nc_odn - 1)),
  "\\toprule",
  sprintf("& & \\multicolumn{2}{c}{Mean} & \\multicolumn{2}{c}{SD} & \\multicolumn{%d}{c}{Coverage} & \\multicolumn{2}{c}{$p$-value} \\\\", K),
  sprintf("\\cmidrule(lr){3-4} \\cmidrule(lr){5-6} \\cmidrule(lr){7-%d} \\cmidrule(lr){%d-%d}", 6 + K, 7 + K, 8 + K),
  tex_row(c("ODN", "Months", "$y$", "$y^{\\mathrm{rep}}$", "$y$", "$y^{\\mathrm{rep}}$",
            tex_esc(names(inside)), "Mean", "SD"), nc_odn),
  "\\midrule",
  sapply(seq_len(n), function(r) with(tab_odn[r, ], tex_row(c(
    tex_esc(ODN), months, f(observed_mean, 1), f(predicted_mean, 1),
    f(observed_sd, 1), f(predicted_sd, 1),
    sapply(names(inside), function(nm) pct(tab_odn[[nm]][r])),
    f(p_mean, 2), f(p_sd, 2)), nc_odn))),
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}")
writeLines(tex_odn, file.path(out_dir, "ppc_table_by_odn.tex"))

##################################################################
##  5) Figure: total over all ODNs
##################################################################

W       = obs_ok * 1
tot_obs = colSums(Y * W, na.rm = TRUE)
tot_obs[colSums(W) == 0] = NA
tot_rep = sapply(seq_len(m), function(t) as.vector(matrix(PP[, , t], S, n) %*% W[, t]))   # draws x month

fig_dta = data.frame(
  date     = as.Date(paste0(month_levels, "-01"), format = "%Y-%m-%d"),
  observed = tot_obs,
  pp_mean  = colMeans(tot_rep),
  lo95     = apply(tot_rep, 2, quantile, 0.025),
  hi95     = apply(tot_rep, 2, quantile, 0.975),
  lo50     = apply(tot_rep, 2, quantile, 0.25),
  hi50     = apply(tot_rep, 2, quantile, 0.75))
stopifnot(!anyNA(fig_dta$date))

start_month = month_levels[replace(G, G < 1 | G > m, NA)]
starts_dta  = data.frame(start = as.Date(paste0(start_month[!is.na(start_month)], "-01"), format = "%Y-%m-%d"))

cat(sprintf("\nTotal over all ODNs: %d of %d months inside the 95%% interval, %d inside the 50%% interval.\n",
            sum(with(fig_dta, observed >= lo95 & observed <= hi95), na.rm = TRUE), sum(!is.na(tot_obs)),
            sum(with(fig_dta, observed >= lo50 & observed <= hi50), na.rm = TRUE)))

ink = "#191919"; ink2 = "#666666"; grid_col = "#e7e7e7"; axis_col = "#c2c2c2"
col_obs = "#f47230"; col_mean = "#1757ac"; col_50 = "#8dbdf3"; col_95 = "#d0e4fb"

theme_ppc = theme_minimal(base_size = 11) +
  theme(axis.title       = element_text(colour = ink2, size = 10),
        axis.text        = element_text(colour = ink2, size = 9),
        axis.line.x      = element_line(colour = axis_col, linewidth = 0.4),
        panel.grid.major = element_line(colour = grid_col, linewidth = 0.35),
        panel.grid.minor = element_blank(),
        legend.position  = "bottom",
        legend.box       = "vertical",
        legend.spacing.y = unit(0, "pt"),
        legend.margin    = margin(0, 0, 0, 0),
        legend.title     = element_blank(),
        legend.text      = element_text(colour = ink, size = 9.5))

lab_obs  = "Observed"
lab_mean = "Posterior predictive mean"
lab_50   = "50% posterior predictive interval"
lab_95   = "95% posterior predictive interval"
lab_rug  = "Intervention start in an ODN"

fig = ggplot(fig_dta, aes(date)) +
  geom_ribbon(aes(ymin = lo95, ymax = hi95, fill = lab_95)) +
  geom_ribbon(aes(ymin = lo50, ymax = hi50, fill = lab_50)) +
  geom_line(aes(y = pp_mean, colour = lab_mean), linewidth = 0.7) +
  geom_point(aes(y = observed, colour = lab_obs), size = 1.6) +
  geom_rug(data = starts_dta, aes(x = start, linetype = lab_rug), inherit.aes = FALSE,
           sides = "b", colour = ink2, linewidth = 0.5, length = unit(0.035, "npc")) +
  scale_colour_manual(values = setNames(c(col_obs, col_mean), c(lab_obs, lab_mean)),
                      breaks = c(lab_obs, lab_mean)) +
  scale_fill_manual(values = setNames(c(col_50, col_95), c(lab_50, lab_95)),
                    breaks = c(lab_50, lab_95)) +
  scale_linetype_manual(values = setNames("solid", lab_rug)) +
  guides(colour   = guide_legend(order = 1, override.aes = list(linetype = c("blank", "solid"),
                                                                shape    = c(16, NA))),
         fill     = guide_legend(order = 2),
         linetype = guide_legend(order = 3, override.aes = list(colour = ink2))) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y", expand = expansion(mult = 0.01)) +
  labs(x = "Month", y = "Patients identified, all ODNs") +
  theme_ppc

print(fig)

ggsave(filename = file.path(out_dir, "posterior_preditice_outcomes_trajectory_all_odns.pdf"),
       plot = fig, width = 7, height = 4.5, units = "in")
