##################################################################
##  Prior predictive checks at the level of the linear predictor
##    Part 1: outcome model                lin_pred = log(Mu)        (panels A-C)
##    Part 2: intervention assignment model lin_pred_assgn = log(Mu_assgn) (panels D-E)
##  Both parts are combined into one figure at the end.
##################################################################
library(ggplot2)

##----------------------------

# Use input ##
k <- 1
S          = 2000    # prior draws
n_keep     = 25      # units (panel A) and p = p_now cells (panel B) kept per draw
p_now      = 1       # panel B: number of peers currently working
n_cp       = 15      # panel B: number of cumulative exposure values shown
band_fact  = 10      # plausible range factor: outcome [min(y)/10, 10*max(y)];
# assignment [min positive unit rate of delta_p / 10, 10*max(delta_p)]
set.seed(20261127)

##  0) Data
load('./03_Data/ZZ_Temp/panel_het_blue.RData')

print(paste("The outcome variable is:", panel_list$Outcome_var))

## set up the list of data for stan call ##
dat <- list(k = k, ## k is user-specified number of factors ##
            m = ncol(panel_list$D),       # m corresponds to T in our notation (number of time points) ##
            n = nrow(panel_list$D),       # n is number of counties ##
            p = panel_list$Peers, ## p is the current exposure matrix ##
            cp = panel_list$cum_Peers, ## cp is the cumulative peer-month exposure matrix ##
            cps = panel_list$spline_base, ## base for spline of cumulative peer month ##
            v = dim(panel_list$spline_base)[3], ## number of spline parameters ##
            g = as.vector(panel_list$G), ## G is a vector with first time periods units are treated ##
            tt = panel_list$TreatTime, ## Time in treatment
            d = panel_list$D, ## Treatment indicator matrix
            ld = panel_list$LDtreat, ## Treatment/ Lockdown interaction
            y = panel_list$Y, ##  Outcome ##
            atp = panel_list$avail_tp ##  First time period peers could be employed ##
)


n = dat$n; m = dat$m; k = dat$k; v = dat$v
y   = matrix(dat$y,  n, m)
ld  = matrix(dat$ld, n, m)
cps = array(dat$cps, c(n, m, v))
pm  = matrix(as.numeric(as.matrix(dat$p)),  n, m)   # current exposure
cpm = matrix(as.numeric(as.matrix(dat$cp)), n, m)   # cumulative exposure (peer-months)

## Panel B: cells with p_now peers currently working
cells_p1 = which(pm == p_now)
if (length(cells_p1) == 0) stop("No cells with p = ", p_now)

## Cumulative exposure grid
cp_all  = sort(unique(cpm[!is.na(cpm)]))
cp_rng  = range(cpm[cells_p1], na.rm = TRUE)
cp_grid = unique(sapply(seq(cp_rng[1], cp_rng[2], length.out = n_cp),
                        function(x) cp_all[which.min(abs(cp_all - x))]))
basis_grid = matrix(t(sapply(cp_grid, function(x) {
  i = which(cpm == x)[1]
  cps[(i - 1) %% n + 1, (i - 1) %/% n + 1, ]
})), ncol = v)                                       # length(cp_grid) x v

cat(sprintf("Panel B: %d cells with p = %d; cumulative exposure grid:\n", length(cells_p1), p_now))
print(cp_grid)

##################################################################
##  PART 1: OUTCOME MODEL
##################################################################

##----------------------------
##  1) Settings

prior_sets = list(
  "Current priors" = list(d0 = 50, c0 = 10, FS = 10, L = 50,
                          theta1 = 10, theta2 = 10,
                          gamma0 = 10, gamma1 = 10, gamma2 = 10)
)

y_pos   = y[y > 0 & !is.na(y)]
mu_lo   = max(min(y_pos), 0.5) / band_fact
mu_hi   = max(y, na.rm = TRUE) * band_fact
lp_max  = log(.Machine$double.xmax)

##----------------------------
##  2) Analytic prior SD of lin_pred, by component

cps_mat  = matrix(cps, n * m, v)        # cell (i,j) -> row i + (j-1)*n
cps_ss   = rowSums(cps_mat^2)           # sum_l cps[i,j,l]^2
ld_sq    = as.vector(ld)^2
c0_on    = rep(c(0, rep(1, m - 1)), each = n)
var_decomp = do.call(rbind, lapply(names(prior_sets), function(nm) {
  pr = prior_sets[[nm]]
  ## Names are plotmath strings (parsed into expressions in panel C)
  comp = c("kappa[i]~'(unit effects)'"              = pr$d0^2,
           "beta[t]~'(time effects)'"               = mean(c0_on) * pr$c0^2,
           "lambda[i]*V[t]~'(interactive effects)'" = k * pr$L^2 * pr$FS^2,
           "theta[x]~'(effect modifier)'"     = pr$theta2^2 * mean(ld_sq),
           "w[b]~'(spline coefficients)'"           = pr$theta1^2 * mean(cps_ss))
  data.frame(set = nm, component = names(comp), var = comp,
             sd = sqrt(comp), share = comp / sum(comp),
             total_sd = sqrt(sum(comp)), row.names = NULL)
}))

cat("\n== Prior SD of lin_pred (log Mu), averaged over cells ==\n")
print(transform(var_decomp[, c("set", "component", "sd", "share")],
                sd = round(sd, 2), share = sprintf("%.1f%%", 100 * share)),
      row.names = FALSE)
cat(sprintf("\nTotal prior SD of lin_pred: %s\n",
            paste(sprintf("%s = %.1f", unique(var_decomp$set), unique(var_decomp$total_sd)),
                  collapse = "; ")))
cat(sprintf("Observed log(y): min (y > 0) = %.2f, median = %.2f, max = %.2f\n\n",
            log(min(y_pos)), log(max(median(y, na.rm = TRUE), 0.5)), log(max(y, na.rm = TRUE))))

##----------------------------
##  3) Simulate from the priors

sim_prior = function(pr) {
  cell_stats = matrix(NA_real_, S, 4,
                      dimnames = list(NULL, c("below", "inside", "above", "overflow")))
  lp_q    = matrix(NA_real_, S, 5)
  keep    = vector("list", S)
  keep_cp = vector("list", S)
  
  for (s in seq_len(S)) {
    d0     = rnorm(n, 0, pr$d0)
    c0     = c(0, rnorm(m - 1, 0, pr$c0))
    L      = matrix(rnorm(n * k, 0, pr$L),  n, k)
    FS     = matrix(rnorm(m * k, 0, pr$FS), m, k)
    theta1 = rnorm(v, 0, pr$theta1)
    theta2 = rnorm(1, 0, pr$theta2)
    
    lp = outer(d0, c0, "+") + L %*% t(FS) + theta2 * ld +
      matrix(cps_mat %*% theta1, n, m)
    
    mu = exp(lp)
    cell_stats[s, ] = c(mean(mu < mu_lo),
                        mean(mu >= mu_lo & mu <= mu_hi),
                        mean(mu > mu_hi & lp <= lp_max),
                        mean(lp > lp_max))
    lp_q[s, ] = quantile(lp, c(0.025, 0.25, 0.5, 0.75, 0.975))
    
    ## A random subset of units for the time profile
    idx = sample.int(n, min(n_keep, n))
    keep[[s]] = data.frame(time = rep(seq_len(m), each = length(idx)),
                           lin_pred = as.vector(lp[idx, ]))
    
    ## p = p_now cells: keep all other terms as drawn and swap the spline term
    ## for its value at each cumulative exposure in cp_grid
    cc   = if (length(cells_p1) > n_keep) cells_p1[sample.int(length(cells_p1), n_keep)] else cells_p1
    base = lp[cc] - as.vector(cps_mat[cc, , drop = FALSE] %*% theta1)
    spl  = as.vector(basis_grid %*% theta1)
    keep_cp[[s]] = data.frame(cum = rep(cp_grid, each = length(cc)),
                              lin_pred = rep(base, times = length(cp_grid)) +
                                rep(spl, each = length(cc)))
  }
  
  list(cells = colMeans(cell_stats),
       lp_q  = colMeans(lp_q),
       keep  = do.call(rbind, keep),
       keep_cp = do.call(rbind, keep_cp))
}

sims = lapply(prior_sets, sim_prior)

summ = do.call(rbind, lapply(names(sims), function(nm) {
  x = sims[[nm]]
  data.frame(set = nm,
             `lin_pred 2.5%`  = x$lp_q[1],
             `lin_pred 50%`   = x$lp_q[3],
             `lin_pred 97.5%` = x$lp_q[5],
             `below band`     = x$cells["below"],
             `in band`        = x$cells["inside"],
             `above band`     = x$cells["above"],
             `exp() = Inf`    = x$cells["overflow"],
             check.names = FALSE, row.names = NULL)
}))

cat(sprintf("== Simulated prior for lin_pred (%d draws); plausible band = [%.2f, %.2f] ==\n",
            S, log(mu_lo), log(mu_hi)))
summ_print = summ
for (cc in 2:4) summ_print[[cc]] = round(summ[[cc]], 1)
for (cc in 5:8) summ_print[[cc]] = sprintf("%.1f%%", 100 * summ[[cc]])
print(summ_print, row.names = FALSE)

cat("\n")

##################################################################
##  4) Figure
##################################################################

ink = "#191919"; ink2 = "#666666"; grid_col = "#e7e7e7"; axis_col = "#c2c2c2"
col_prior = "#257de0"; col_obs = "#f47230"

theme_chk = theme_minimal(base_size = 11) +
  theme(plot.title       = element_text(colour = ink, size = 11.5, face = "bold"),
        plot.subtitle    = element_text(colour = ink2, size = 9.5),
        axis.title       = element_text(colour = ink2, size = 10),
        axis.text        = element_text(colour = ink2, size = 9),
        axis.line.x      = element_line(colour = axis_col, linewidth = 0.4),
        panel.grid.major = element_line(colour = grid_col, linewidth = 0.35),
        panel.grid.minor = element_blank(),
        strip.text       = element_text(colour = ink, face = "bold", hjust = 0),
        legend.position  = "bottom",
        legend.title     = element_blank(),
        legend.text      = element_text(colour = ink, size = 10),
        plot.tag         = element_text(colour = ink, face = "bold"))

## Facet labels only when several prior sets are compared
if (length(prior_sets) == 1) theme_chk = theme_chk + theme(strip.text = element_blank())

## Pooled prior draws of lin_pred
pooled = do.call(rbind, lapply(names(sims), function(nm)
  cbind(set = nm, sims[[nm]]$keep)))
pooled$set = factor(pooled$set, levels = names(prior_sets))

## Overflow lines only where the prior reaches them (keeps the x-axis readable)
of_lines = do.call(rbind, lapply(levels(pooled$set), function(nm) {
  r = quantile(pooled$lin_pred[pooled$set == nm], c(0.001, 0.999))
  x = c(-lp_max, lp_max)
  if (any(x > r[1] & x < r[2])) data.frame(set = nm, x = x) else NULL
}))
if (is.null(of_lines)) of_lines = data.frame(set = character(0), x = numeric(0))
of_lines$set = factor(of_lines$set, levels = levels(pooled$set))
lab_lp = "lin_pred (= log Mu)"

## A: prior density of lin_pred vs observed range
p_dens = ggplot(pooled, aes(lin_pred)) +
  annotate("rect", xmin = log(mu_lo), xmax = log(mu_hi), ymin = -Inf, ymax = Inf,
           fill = col_obs, alpha = 0.25) +
  geom_vline(data = of_lines, aes(xintercept = x), colour = ink2, linetype = "dotted", linewidth = 0.4) +
  geom_density(colour = col_prior, linewidth = 0.8) +
  facet_wrap(~ set, ncol = 1, scales = "free") +
  labs(title    = expression("Prior on " * log(q[it]^0)),
       subtitle = "Orange: plausible range; dotted: exp() = Inf / 0",
       x = expression(log(q[it]^0)), y = "Density") +
  theme_chk

## B: prior of lin_pred with p = p_now, by cumulative exposure
pooled_cp = do.call(rbind, lapply(names(sims), function(nm)
  cbind(set = nm, sims[[nm]]$keep_cp)))
pooled_cp$set = factor(pooled_cp$set, levels = names(prior_sets))

band = do.call(rbind, lapply(split(pooled_cp, list(pooled_cp$set, pooled_cp$cum), drop = TRUE),
                             function(d) data.frame(set = d$set[1], cum = d$cum[1],
                                                    q05 = quantile(d$lin_pred, 0.05), q25 = quantile(d$lin_pred, 0.25),
                                                    q50 = median(d$lin_pred),
                                                    q75 = quantile(d$lin_pred, 0.75), q95 = quantile(d$lin_pred, 0.95))))

## Observed log mean y in cells with p = p_now at each grid value
obs_cp = do.call(rbind, lapply(cp_grid, function(x) {
  cc = cells_p1[cpm[cells_p1] == x]
  data.frame(cum = x, lin_pred = log(max(mean(y[cc], na.rm = TRUE), 0.5)), n_cells = length(cc))
}))
obs_cp = subset(obs_cp, n_cells > 0)   # only where p = p_now cells exist at that value
obs_cp = merge(obs_cp, data.frame(set = factor(names(prior_sets), levels = names(prior_sets))))

## Prior SD of the spline term alone at each grid value
spl_sd = data.frame(cum_exposure = cp_grid,
                    sd_spline    = round(prior_sets[[1]]$theta1 * sqrt(rowSums(basis_grid^2)), 2))
cat("\nPanel B: prior SD of theta1 * cps (spline term) by cumulative exposure\n")
print(spl_sd, row.names = FALSE)

p_cum = ggplot(band, aes(cum)) +
  geom_linerange(aes(ymin = q05, ymax = q95, colour = "Prior 90% interval"), linewidth = 0.8) +
  geom_linerange(aes(ymin = q25, ymax = q75, colour = "Prior 50% interval"), linewidth = 2.6) +
  geom_point(aes(y = q50, colour = "Prior median"), size = 2.2) +
  geom_point(data = obs_cp, aes(y = lin_pred, colour = "Observed log mean y"),
             shape = 18, size = 3.4) +
  scale_colour_manual(values = c("Prior 90% interval"  = "#9dc8f7",
                                 "Prior 50% interval"  = "#519ced",
                                 "Prior median"        = "#1757ac",
                                 "Observed log mean y" = col_obs),
                      breaks = c("Prior median", "Prior 50% interval",
                                 "Prior 90% interval", "Observed log mean y")) +
  facet_wrap(~ set, ncol = 1, scales = "free_y") +
  labs(title    = bquote("Prior of" ~ log(q[it]^1) ~ "with" ~ .(p_now) ~
                           .(if (p_now == 1) "peer" else "peers") ~ "working"),
       subtitle = "By cumulative exposure",
       x = "Cumulative exposure (peer-months)", y = expression(log(q[it]^1))) +
  guides(colour = guide_legend(override.aes = list(
    linetype  = c("blank", "solid", "solid", "blank"),
    shape     = c(16, NA, NA, 18),
    linewidth = c(0, 2.6, 0.8, 0)))) +
  theme_chk

## C: which priors drive the spread
var_decomp$set = factor(var_decomp$set, levels = names(prior_sets))
var_decomp$component = factor(var_decomp$component, levels = rev(unique(var_decomp$component)))
p_var = ggplot(var_decomp, aes(share, component)) +
  geom_col(fill = col_prior, width = 0.6) +
  geom_text(aes(label = sprintf("SD %.1f", sd)), hjust = -0.1, colour = ink, size = 3.2) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1.18),
                     breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  scale_y_discrete(labels = function(x) parse(text = x)) +
  facet_wrap(~ set, ncol = 1) +
  labs(title    = expression("Prior variance of " * log(q[it]) * " by component"),
       subtitle = "Share of total prior variance; label = prior SD",
       x = "Share of variance", y = NULL) +
  theme_chk + theme(panel.grid.major.y = element_blank())


##################################################################
##  PART 2: INTERVENTION ASSIGNMENT MODEL
##    delta_p[i,j] ~ poisson(Mu_assgn[i])          (j = atp, ..., m)
##    lin_pred_assgn[i] = gamma0 + gamma1 * d0[i] + L[i,] gamma2
##  d0 and L are shared with the outcome model, so their priors enter here.
##################################################################

atp = dat$atp

## delta_p as in the Stan transformed data block
if (atp < 2) stop("atp must be >= 2 (delta_p uses p[, atp - 1]).")
delta_p = pm[, atp:m, drop = FALSE] - pm[, (atp - 1):(m - 1), drop = FALSE]

if (any(delta_p < 0, na.rm = TRUE))
  cat(sprintf("Note: %d of %d delta_p values are negative (not allowed by poisson())\n",
              sum(delta_p < 0, na.rm = TRUE), length(delta_p)))

## Observed rates: Mu_assgn is constant over time, so the unit mean of delta_p
## is its observed counterpart
rate_obs = rowMeans(delta_p, na.rm = TRUE)
rate_pos = rate_obs[rate_obs > 0]
if (length(rate_pos) == 0) stop("No unit has a positive mean delta_p.")

##----------------------------
##  1) Settings

prior_sets_a = list(
  "Current priors" = list(d0 = 50, L = 50,
                          gamma0 = 10, gamma1 = 10, gamma2 = 10)
)

nu_lo   = min(rate_pos) / band_fact
nu_hi   = max(delta_p, na.rm = TRUE) * band_fact
lp_max  = log(.Machine$double.xmax)

##----------------------------
##  2) Analytic prior SD of lin_pred_assgn, by component
##     Var(gamma1 * d0) = sd_g1^2 * sd_d0^2, Var(L gamma2) = k * sd_L^2 * sd_g2^2

var_decomp_a = do.call(rbind, lapply(names(prior_sets_a), function(nm) {
  pr = prior_sets_a[[nm]]
  ## Names are plotmath strings (parsed into expressions in panel C)
  comp = c("gamma[0]~'(intercept)'"                     = pr$gamma0^2,
           "gamma[1]*kappa[i]~'(unit effects)'"         = pr$gamma1^2 * pr$d0^2,
           "lambda[i]*gamma[2]~'(factor loadings)'"     = k * pr$L^2 * pr$gamma2^2)
  data.frame(set = nm, component = names(comp), var = comp,
             sd = sqrt(comp), share = comp / sum(comp),
             total_sd = sqrt(sum(comp)), row.names = NULL)
}))

cat("\n== Prior SD of lin_pred_assgn (log Mu_assgn) ==\n")
print(transform(var_decomp_a[, c("set", "component", "sd", "share")],
                sd = round(sd, 2), share = sprintf("%.1f%%", 100 * share)),
      row.names = FALSE)
cat(sprintf("\nTotal prior SD of lin_pred_assgn: %s\n",
            paste(sprintf("%s = %.1f", unique(var_decomp_a$set), unique(var_decomp_a$total_sd)),
                  collapse = "; ")))
cat(sprintf("Observed log unit rate of delta_p: min (> 0) = %.2f, median = %.2f, max = %.2f\n\n",
            log(min(rate_pos)), log(max(median(rate_obs), 1e-3)), log(max(rate_obs))))

##----------------------------
##  3) Simulate from the priors

sim_prior_a = function(pr) {
  cell_stats = matrix(NA_real_, S, 4,
                      dimnames = list(NULL, c("below", "inside", "above", "overflow")))
  lp_q = matrix(NA_real_, S, 5)
  keep = vector("list", S)
  
  for (s in seq_len(S)) {
    d0     = rnorm(n, 0, pr$d0)
    L      = matrix(rnorm(n * k, 0, pr$L), n, k)
    gamma0 = rnorm(1, 0, pr$gamma0)
    gamma1 = rnorm(1, 0, pr$gamma1)
    gamma2 = rnorm(k, 0, pr$gamma2)
    
    lpa = as.vector(gamma0 + gamma1 * d0 + L %*% gamma2)
    
    nu = exp(lpa)
    cell_stats[s, ] = c(mean(nu < nu_lo),
                        mean(nu >= nu_lo & nu <= nu_hi),
                        mean(nu > nu_hi & lpa <= lp_max),
                        mean(lpa > lp_max))
    lp_q[s, ] = quantile(lpa, c(0.025, 0.25, 0.5, 0.75, 0.975))
    keep[[s]] = data.frame(lin_pred = lpa)
  }
  
  list(cells = colMeans(cell_stats),
       lp_q  = colMeans(lp_q),
       keep  = do.call(rbind, keep))
}

sims_a = lapply(prior_sets_a, sim_prior_a)

summ_a = do.call(rbind, lapply(names(sims_a), function(nm) {
  x = sims_a[[nm]]
  data.frame(set = nm,
             `lin_pred 2.5%`  = x$lp_q[1],
             `lin_pred 50%`   = x$lp_q[3],
             `lin_pred 97.5%` = x$lp_q[5],
             `below band`     = x$cells["below"],
             `in band`        = x$cells["inside"],
             `above band`     = x$cells["above"],
             `exp() = Inf`    = x$cells["overflow"],
             check.names = FALSE, row.names = NULL)
}))

cat(sprintf("== Simulated prior for lin_pred_assgn (%d draws); plausible band = [%.2f, %.2f] ==\n",
            S, log(nu_lo), log(nu_hi)))
summ_print_a = summ_a
for (cc in 2:4) summ_print_a[[cc]] = round(summ_a[[cc]], 1)
for (cc in 5:8) summ_print_a[[cc]] = sprintf("%.1f%%", 100 * summ_a[[cc]])
print(summ_print_a, row.names = FALSE)
cat("\n")

## Pooled prior draws of lin_pred_assgn
pooled_a = do.call(rbind, lapply(names(sims_a), function(nm)
  cbind(set = nm, sims_a[[nm]]$keep)))
pooled_a$set = factor(pooled_a$set, levels = names(prior_sets_a))

## Overflow lines only where the prior reaches them (keeps the x-axis readable)
of_lines_a = do.call(rbind, lapply(levels(pooled_a$set), function(nm) {
  r = quantile(pooled_a$lin_pred[pooled_a$set == nm], c(0.001, 0.999))
  x = c(-lp_max, lp_max)
  if (any(x > r[1] & x < r[2])) data.frame(set = nm, x = x) else NULL
}))
if (is.null(of_lines_a)) of_lines_a = data.frame(set = character(0), x = numeric(0))
of_lines_a$set = factor(of_lines_a$set, levels = levels(pooled_a$set))

## A: prior density of lin_pred_assgn vs observed range
p_dens_a = ggplot(pooled_a, aes(lin_pred)) +
  annotate("rect", xmin = log(nu_lo), xmax = log(nu_hi), ymin = -Inf, ymax = Inf,
           fill = col_obs, alpha = 0.25) +
  geom_vline(data = of_lines_a, aes(xintercept = x), colour = ink2, linetype = "dotted", linewidth = 0.4) +
  geom_density(colour = col_prior, linewidth = 0.8) +
  facet_wrap(~ set, ncol = 1, scales = "free") +
  labs(title    = expression("Prior on " * log(nu[i])),
       subtitle = "Shaded: plausible range; dotted: numerical overflow",
       x = expression(log(nu[i])), y = "Density") +
  theme_chk

## C: which priors drive the spread
var_decomp_a$set = factor(var_decomp_a$set, levels = names(prior_sets_a))
var_decomp_a$component = factor(var_decomp_a$component, levels = rev(unique(var_decomp_a$component)))
p_var_a = ggplot(var_decomp_a, aes(share, component)) +
  geom_col(fill = col_prior, width = 0.6) +
  geom_text(aes(label = sprintf("SD %.1f", sd)), hjust = -0.1, colour = ink, size = 3.2) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1.18),
                     breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  scale_y_discrete(labels = function(x) parse(text = x)) +
  facet_wrap(~ set, ncol = 1) +
  labs(title    = expression("Prior variance of " * log(nu[i]) * " by component"),
       subtitle = "Share of total prior variance; label = prior SD",
       x = "Share of variance", y = NULL) +
  theme_chk + theme(panel.grid.major.y = element_blank())

##################################################################
##  COMBINED FIGURE
##################################################################
## Row 1: potential outcomes model (A-C). Row 2: assignment model (D-E), aligned under A and C.

if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  
  ## Row headings (not tagged)
  row_title = function(txt) wrap_elements(
    full = grid::textGrob(txt, x = 0, hjust = 0, vjust = 0.5,
                          gp = grid::gpar(col = ink, fontsize = 14, fontface = "bold")),
    ignore_tag = TRUE)
  
  design = "
  HHH
  ABC
  III
  D#E
  "
  fig = wrap_plots(H = row_title("Potential outcomes model"),
                   A = p_dens, B = p_cum, C = p_var,
                   I = row_title("Intervention assignment model"),
                   D = p_dens_a, E = p_var_a,
                   design = design) +
    plot_layout(widths = c(1, 1.1, 1), heights = c(0.06, 1, 0.06, 1)) +
    plot_annotation(tag_levels = "A")
  print(fig)
} else {
  stop("The combined figure needs the patchwork package.")
}

# Save
ggsave(
  filename = "./05_ResultsAndDiagnostics/results_section_graphs_org/prior_checks_mean.pdf",
  plot = fig,
  width = 12,
  height = 10.5,
  units = "in"
)
