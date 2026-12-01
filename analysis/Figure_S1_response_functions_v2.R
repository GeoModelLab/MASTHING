# ═══════════════════════════════════════════════════════════════════════════════
# Figure S1.1 (v2) — response functions of MASTHING (Supplementary Material S1, Equations SE1.10–SE1.15,
# SE1.26–SE1.27), drawn from the equations as implemented in source/utils.cs, for the values of the main
# parameter used in the simulations (solid) and for the limits explored in the sensitivity analysis (dashed).
# Output: figures/Figure_S1_1_response_functions_v2.png
# ═══════════════════════════════════════════════════════════════════════════════
source("00_settings_v2.R")
TMIN <- 3.5; TOPT <- 18; TMAX <- 33       # growth temperatures (photothermalRequirements.csv)
fT <- function(t, tmin = TMIN, topt = TOPT, tmax = TMAX) {
  a <- (topt - tmin) / (tmax - topt)
  ifelse(t <= tmin | t >= tmax, 0, ((tmax - t) / (tmax - topt)) * ((t - tmin) / (topt - tmin))^a)
}
fheat <- function(tx, theat) { m <- (TMAX + theat) / 2; w <- abs(theat - TMAX)
  ifelse(tx < TMAX, 1, ifelse(tx >= theat, 0, 1 / (1 + exp(10 / w * (tx - m))))) }
fcold <- function(tn, tcold) { m <- (TMIN + tcold) / 2; w <- abs(TMIN - tcold)
  ifelse(tn <= tcold, 0, ifelse(tn > TMIN, 1, 1 / (1 + exp(10 / -w * (tn - m))))) }
fwater <- function(wa, thr) pmin(1, pmax(0, ifelse(wa >= thr, 1, 0.5 * (wa - thr) + 1)))
fpoll <- function(p, polp) { k <- polp * (1 - polp / 50); 1 / (1 + exp(k * (p - polp / 2))) }
frip <- function(gd, kr = 0.09) 1 / (1 + exp(-kr * (gd - 50)))

lab <- function(x) factor(x, levels = unique(x))
mk <- function(x, f, vals, name, sim) bind_rows(lapply(vals, \(v) tibble(x = x, y = f(x, v), par = paste0(name, " = ", v), used = v == sim)))
d <- bind_rows(
  tibble(x = seq(-5, 40, 0.1), y = fT(seq(-5, 40, 0.1)), par = "fixed", used = TRUE,
         panel = "A. Temperature response of GPP, f[T]", xl = "Mean temperature (°C)"),
  mk(seq(28, 42, 0.05), fheat, c(35, 36, 40), "T[heat]", 36) |> mutate(panel = "B. Heat stress, f[heat]", xl = "Max. temperature (°C)"),
  mk(seq(-4, 8, 0.02), fcold, c(-2, 0), "T[cold]", 0) |> mutate(panel = "C. Cold stress, f[cold]", xl = "Min. temperature (°C)"),
  mk(seq(0, 1, 0.005), fwater, c(0.5, 0.55, 0.6), "WS[thr]", 0.55) |> mutate(panel = "D. Water stress, f[water]", xl = "Water availability (–)"),
  mk(seq(0, 20, 0.05), fpoll, c(5, 10, 15), "POL[p]", 10) |> mutate(panel = "E. Pollination efficiency, f[poll]", xl = "Daily rain, flowering (mm)"),
  tibble(x = seq(0, 100, 0.5), y = frip(seq(0, 100, 0.5)), par = "fixed", used = TRUE,
         panel = "F. Seed ripening, f[rip]", xl = "Greendown completion (%)"))
panels <- split(d, d$panel)
pl <- lapply(names(panels), function(nm) {
  x <- panels[[nm]]
  p <- ggplot(x, aes(x, y, group = par)) +
    geom_line(aes(linetype = used, colour = par), linewidth = 0.8) +
    scale_linetype_manual(values = c(`TRUE` = "solid", `FALSE` = "dashed"), guide = "none") +
    scale_colour_manual(values = setNames(c("grey15", "#2a78d6", "#d55e00")[seq_along(unique(x$par))], unique(x$par)),
                        breaks = unique(x$par), labels = \(l) parse(text = sub(" = ", "==", l)), name = NULL,
                        guide = if (all(x$par == "fixed")) "none" else "legend") +
    scale_y_continuous(limits = c(0, 1.02), breaks = c(0, 0.5, 1)) +
    labs(title = sub("^([A-F]\\. [^,]+), (.*)$", "\\1", nm), x = unique(x$xl), y = "Response (0–1)") +
    theme_v2(10) + theme(legend.position = c(0.02, 0.02), legend.justification = c(0, 0),
                        legend.background = element_blank(), plot.title = element_text(size = 10, face = "bold"),
                        legend.key.height = unit(0.35, "cm"))
  if (grepl("^B|^E|^F", nm)) p <- p + theme(legend.position = c(0.98, 0.98), legend.justification = c(1, 1))
  if (grepl("^C", nm)) p <- p + theme(legend.position = c(0.98, 0.02), legend.justification = c(1, 0))
  p
})
fig <- wrap_plots(pl, ncol = 3)
ggsave(file.path(FIG_DIR, "Figure_S1_1_response_functions_v2.png"), fig, width = 6.7, height = 4.6, dpi = 500)   # saved at printed size (fonts at their true size)
message("done")
