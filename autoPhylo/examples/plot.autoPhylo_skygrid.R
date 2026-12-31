# Plot reconstructed viral Skygrid Ne(t) trajectory with 95% confidence ribbon
Ne_wave <- function(t) 5.0 + 45.0 * exp(-((t - 2.2)^2) / 1.0)
sim <- sim_skygrid_tree(n_tips = 120L, Ne_fun = Ne_wave, sampling_span = 3.0, seed = 42L)
fit <- phylo_skygrid(sim$tree, n_grid = 25L, order = 1L)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  # Default log-scale Ne(t) trajectory with 95% Fisher confidence ribbon
  p <- plot(fit)

  # Overlay true simulated epidemic wave to illustrate ggplot2 extensibility
  truth_df <- data.frame(Time = fit$grid_mid, TrueNe = Ne_wave(fit$grid_mid))
  p <- p + ggplot2::geom_line(
    data = truth_df,
    ggplot2::aes(x = Time, y = TrueNe),
    colour = "#c84b31", linetype = "dashed", linewidth = 0.9
  )
  print(p)
}
