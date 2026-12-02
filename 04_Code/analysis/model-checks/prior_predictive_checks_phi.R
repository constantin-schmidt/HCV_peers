##################################################################
##  Calibrating the priors on the NB dispersion parameters
##  phi_0 (unexposed, Dit == 0) and phi_1 (exposed, Dit == 1)
##################################################################
library(ggplot2)

load('./03_Data/HEP_dta.RData')
load('./03_Data/ZZ_Temp/panel_het_blue.RData')

##----------------------------
##  Settings

target    = 0.05   # tail probability
threshold = 3      # threshold on the dispersion index
offset    = 1      # 1: P(1 + mu/phi > 3)
digits    = 4      # decimals of the half-normal scale

##----------------------------
##  Functions

## Exact P(offset + mu/phi > threshold) when 1/sqrt(phi) ~ Half-Normal(0, s)
p_exceed = function(s, mu, threshold = 3, offset = 1) {
  2 * pnorm(-sqrt((threshold - offset) / mu) / s)
}

## Digit-by-digit search on a monotone increasing prob_fun(s).
search_scale = function(prob_fun, target = 0.05, digits = 4, s_max = 100) {
  s = 0
  for (d in 0:digits) {
    step = 10^(-d)
    while (prob_fun(round(s + step, digits)) <= target) {
      s = round(s + step, digits)
      if (s > s_max) stop("No scale below ", s_max, " reaches the target.")
    }
  }
  s_up = round(s + 10^(-digits), digits)
  if (abs(prob_fun(s_up) - target) < abs(prob_fun(s) - target)) s = s_up
  s
}

## Wrapper: calibrate the scale for one group mean
calibrate_scale = function(mu, target = 0.05, threshold = 3, offset = 1, digits = 4) {
  if (!is.finite(mu) || mu <= 0) stop("mu must be a positive number.")
  if (threshold <= offset)       stop("threshold must be larger than offset.")
  s = search_scale(function(s) p_exceed(s, mu, threshold, offset),
                   target = target, digits = digits)
  s_closed = sqrt((threshold - offset) / mu) / qnorm(1 - target / 2)
  data.frame(mu          = mu,
             scale       = s,
             prob        = p_exceed(s, mu, threshold, offset),
             scale_exact = s_closed)
}



##----------------------------
##  Calibrate phi_0 and phi_1

y   = HEP.dta[[panel_list$Outcome_var]]
mu0 = mean(y[which(HEP.dta$Dit == 0)], na.rm = TRUE)
mua = mean(y[which(HEP.dta$Dit == 1)], na.rm = TRUE)

calib = rbind(
  cbind(param = "phi_0", group = "Unexposed (Dit = 0)",
        calibrate_scale(mu0, target, threshold, offset, digits)),
  cbind(param = "phi_1", group = "Exposed (Dit = 1)",
        calibrate_scale(mua, target, threshold, offset, digits))
)

## Cross-check: the search agrees with the closed form at 4 decimals
stopifnot(all(abs(calib$scale - calib$scale_exact) <= 10^(-digits)))

## Monte Carlo check, same as the prior predictive check
set.seed(20261127)
n_mc = 1e6
calib$prob_mc = sapply(seq_len(nrow(calib)), function(i) {
  sqrt_disp = abs(rnorm(n_mc, 0, calib$scale[i]))
  phi       = 1 / sqrt_disp^2
  mean(offset + calib$mu[i] / phi > threshold)
})
calib$prob_mc_se = sqrt(calib$prob_mc * (1 - calib$prob_mc) / n_mc)

print(transform(calib,
                mu         = round(mu, 3),
                scale      = sprintf(paste0("%.", digits, "f"), scale),
                prob       = round(prob, 5),
                scale_exact = round(scale_exact, 6),
                prob_mc    = round(prob_mc, 5),
                prob_mc_se = round(prob_mc_se, 5)),
      row.names = FALSE)

## Final scales, for use in the model
prior_scale = setNames(calib$scale, calib$param)
cat(sprintf("\nsqrt_disp_0 ~ half-normal(0, %.4f)   # phi_0 = 1/sqrt_disp_0^2\n", prior_scale["phi_0"]))
cat(sprintf(  "sqrt_disp_a ~ half-normal(0, %.4f)   # phi_1 = 1/sqrt_disp_a^2\n\n", prior_scale["phi_1"]))


##----------------------------
##  Determine phi_0 and phi_1 analytically
round(sqrt((threshold - offset) / c(mu0, mua)) / qnorm(1 - target / 2), digits)
print(mua)

##################################################################
##  Visualisation of the final priors
##################################################################

cols = c("phi_0" = "lightgreen", "phi_1" = "darkblue")
ltys = c("phi_0" = "solid",   "phi_1" = "longdash")

## Expression for the dispersion index, e.g. 1 + mu/phi
disp_expr = if (offset == 0) quote(mu/phi) else bquote(.(offset) + mu/phi)

## Legend labels carry group, scale, group mean and achieved tail probability
leg_lab = function(i) {
  sym = if (calib$param[i] == "phi_0") quote(phi[0]) else quote(phi[1])
  grp = sub(" \\(.*", "", calib$group[i])
  bquote(.(grp) ~ (.(sym)) * ":" ~~ sigma == .(sprintf("%.4f", calib$scale[i])) *
           "," ~~ bar(y) == .(sprintf("%.1f", calib$mu[i])) *
           "," ~~ 'P>3' == .(sprintf("%.4f", calib$prob[i])))
}
leg_labels = as.expression(lapply(seq_len(nrow(calib)), leg_lab))

## Curves (exact densities, no sampling noise)
s_max  = max(calib$scale)
dens_s = do.call(rbind, lapply(seq_len(nrow(calib)), function(i) {
  s      = calib$scale[i]
  x      = seq(0, qnorm(0.9995) * s_max, length.out = 600)
  data.frame(param = calib$param[i], x = x, dens = 2 * dnorm(x, 0, s))
}))
crit_s = data.frame(param = calib$param,
                    x     = sqrt((threshold - offset) / calib$mu))  # 1/sqrt(phi) above which the index > threshold
crit_s$dens = 2 * dnorm(crit_s$x, 0, calib$scale)

phi_lim = c(min(1 / (calib$scale^2 * qchisq(0.998, 1))),
            max(1 / (calib$scale^2 * qchisq(0.02,  1))))
dens_phi = do.call(rbind, lapply(seq_len(nrow(calib)), function(i) {
  s      = calib$scale[i]
  phi    = 10^seq(log10(phi_lim[1]), log10(phi_lim[2]), length.out = 600)
  x      = 1 / sqrt(phi)
  data.frame(param = calib$param[i], phi = phi,
             dens = log(10) * x * dnorm(x, 0, s))  # density of log10(phi)
}))
crit_phi = data.frame(param = calib$param,
                      phi   = calib$mu / (threshold - offset))  # phi below which the index > threshold
crit_phi$dens = log(10) / sqrt(crit_phi$phi) * dnorm(1 / sqrt(crit_phi$phi), 0, calib$scale)

r_grid = seq(offset, offset + 3 * (threshold - offset), length.out = 600)[-1]
exc = do.call(rbind, lapply(seq_len(nrow(calib)), function(i) {
  data.frame(param = calib$param[i], r = r_grid,
             p = p_exceed(calib$scale[i], calib$mu[i], r_grid, offset))
}))

## Shared look
ink  = "#191919"; ink2 = "#666666"; grid_col = "#e7e7e7"; axis_col = "#c2c2c2"
theme_prior = theme_minimal(base_size = 11) +
  theme(plot.title        = element_text(colour = ink, size = 11.5, face = "bold"),
        plot.subtitle     = element_text(colour = ink2, size = 9.5),
        axis.title        = element_text(colour = ink2, size = 10),
        axis.text         = element_text(colour = ink2, size = 9),
        axis.line.x       = element_line(colour = axis_col, linewidth = 0.4),
        panel.grid.major  = element_line(colour = grid_col, linewidth = 0.35),
        panel.grid.minor  = element_blank(),
        legend.position   = "bottom",
        legend.direction  = "vertical",
        legend.title      = element_blank(),
        legend.text       = element_text(colour = ink, size = 10, hjust = 0),
        legend.key.width  = unit(2.2, "lines"),
        plot.tag          = element_text(colour = ink, face = "bold"))

scales_common = list(
  scale_colour_manual(values = cols, labels = leg_labels),
  scale_linetype_manual(values = ltys, labels = leg_labels)
)

## A: half-normal prior on 1/sqrt(phi)
p_s = ggplot(dens_s, aes(x, dens, colour = param, linetype = param)) +
  geom_line(linewidth = 0.8) +
  geom_segment(data = crit_s, aes(x = x, xend = x, y = 0, yend = dens),
               linewidth = 0.5, linetype = "solid", show.legend = FALSE) +
  geom_point(data = crit_s, size = 2.2, show.legend = FALSE) +
  scales_common +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(title    = expression("Prior on " * 1/sqrt(phi)),
       subtitle = "Half-normal; markers: start of the upper 5% tail",
       x = expression(1/sqrt(phi)), y = "Density") +
  theme_prior

## B: implied prior on phi (log axis)
p_phi = ggplot(dens_phi, aes(phi, dens, colour = param, linetype = param)) +
  geom_line(linewidth = 0.8) +
  geom_segment(data = crit_phi, aes(x = phi, xend = phi, y = 0, yend = dens),
               linewidth = 0.5, linetype = "solid", show.legend = FALSE) +
  geom_point(data = crit_phi, size = 2.2, show.legend = FALSE) +
  scales_common +
  scale_x_log10(labels = scales::label_comma(accuracy = 1)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(title    = expression("Implied prior on " * phi),
       subtitle = bquote("Log scale; markers: " * phi == bar(y) / .(threshold - offset) * " (lower 5% tail)"),
       x = expression(phi), y = expression("Density of " * log[10](phi))) +
  theme_prior

## C: prior predictive exceedance of the dispersion index
p_exc = ggplot(exc, aes(r, p, colour = param, linetype = param)) +
  annotate("segment", x = threshold, xend = threshold, y = 1e-3, yend = target,
           colour = ink2, linewidth = 0.4, linetype = "dotted") +
  annotate("segment", x = offset, xend = threshold, y = target, yend = target,
           colour = ink2, linewidth = 0.4, linetype = "dotted") +
  geom_line(linewidth = 0.8) +
  annotate("point", x = threshold, y = target, size = 2.6, colour = ink) +
  annotate("text", x = threshold, y = target, hjust = -0.15, vjust = -0.6,
           label = sprintf("P = %.2f at %g", target, threshold), colour = ink, size = 3.4) +
  scales_common +
  scale_y_log10(breaks = c(0.001, 0.01, 0.05, 0.1, 0.5, 1),
                labels = c("0.001", "0.01", "0.05", "0.1", "0.5", "1")) +
  coord_cartesian(ylim = c(1e-3, 1)) +
  labs(title    = bquote("Prior predictive " * P(.(disp_expr) > r)),
       subtitle = "Curves coincide once calibrated",
       x = "Threshold", y = "Exceedance probability") +
  theme_prior

## Combine
  fig = patchwork::wrap_plots(p_s, p_phi, p_exc, nrow = 1, guides = "collect") +
    patchwork::plot_annotation(
      title    = NULL,
      subtitle = NULL,
      tag_levels = "A",
      theme = theme(plot.title    = element_text(colour = ink, size = 13.5, face = "bold"),
                    plot.subtitle = element_text(colour = ink2, size = 10.5),
                    legend.position = "bottom")) &
    theme(legend.position = "bottom")
  print(fig)

  
# Save
ggsave(
    filename = "./05_ResultsAndDiagnostics/appendix_graphs/prior_checks_phi.pdf", 
    plot = fig, 
    width = 12, 
    height = 5, 
    units = "in"
  )

