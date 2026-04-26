library(deSolve)
library(R0)
library(ggplot2)
library(rstudioapi)

graphics.off()

sir_model <- function(time, state, parameters) {
  with(as.list(c(state, parameters)), {
    N  <- S + I + R
    Nm <- Sm + Im
    
    dSm <- mu*Nm - as*bm*Sm*(I/N) - mu*Sm
    dIm <- as*bm*Sm*(I/N) - mu*Im
    
    dS  <- -ai*bh*Im*(S/N) + Xi*R
    dI  <-  ai*bh*Im*(S/N) - sigma*I
    dR  <-  sigma*I - Xi*R
    
    list(c(dSm, dIm, dS, dI, dR))
  })
}

# ---- automatic "early exponential" window chooser (before peak) ----
# Fixed-length window version (reduces kinkiness by avoiding variable-length jumps)
choose_early_exp_window_fixedL <- function(incidence,
                                           max_days = 35,
                                           L = 10,
                                           peak_buffer = 3,
                                           min_pos = 5,
                                           eps = 1e-8) {
  inc <- pmax(0, incidence)
  Tn <- min(length(inc), max_days)
  inc <- inc[1:Tn]
  
  if (sum(inc > 0) < min_pos) return(NULL)
  
  peak_idx <- which.max(inc)
  last_end <- peak_idx - peak_buffer
  if (last_end < L) return(NULL)
  
  first_pos <- which(inc > 0)[1]
  s_min <- first_pos
  s_max <- last_end - L + 1
  if (s_max < s_min) return(NULL)
  
  best <- list(r2 = -Inf, start = NA_integer_, end = NA_integer_)
  
  for (s in s_min:s_max) {
    e <- s + L - 1
    y <- inc[s:e]
    if (sum(y > 0) < min_pos) next
    
    t <- seq_len(length(y))
    fit <- lm(log(y + eps) ~ t)
    r2 <- summary(fit)$r.squared
    
    if (is.finite(r2) && r2 > best$r2) {
      best <- list(r2 = r2, start = s, end = e)
    }
  }
  
  if (!is.finite(best$r2) || best$r2 < 0) return(NULL)
  best
}
# -------------------------------------------------------------------

initial <- c(Sm = 1000000, Im = 10, S = 100000, I = 1, R = 0)
times <- seq(0, 530, by = 1)

ai_values <- seq(0.2, 0.5, by = 0.01)

mean_si <- 7
std_si  <- 1
GT <- generation.time("gamma", c(mean_si, std_si))

# controls for the auto window selection (dengue-ish)
max_days     <- 55   # only look at first n days
win_len_L    <- 10   # fixed window length (days)
peak_buffer  <- 3    # window must end at least 3 days before peak
min_pos      <- 5    # require at least 5 positive points in the window

R0_values <- rep(NA_real_, length(ai_values))
win_start <- rep(NA_integer_, length(ai_values))
win_end   <- rep(NA_integer_, length(ai_values))
win_r2    <- rep(NA_real_, length(ai_values))

for (i in seq_along(ai_values)) {
  
  parameters <- c(mu = 0.05, as = 0.25, bm = 0.5,
                  ai = ai_values[i], bh = 0.5, sigma = 0.2, Xi = 0)
  
  out <- ode(y = initial, times = times, func = sir_model, parms = parameters)
  out <- as.data.frame(out)
  
  N <- out$S + out$I + out$R
  
  # Human incidence: flow S -> I
  incidence <- parameters["ai"] * parameters["bh"] * out$Im * (out$S / N)
  incidence <- pmax(0, incidence)
  
  w <- choose_early_exp_window_fixedL(
    incidence,
    max_days    = max_days,
    L           = win_len_L,
    peak_buffer = peak_buffer,
    min_pos     = min_pos
  )
  
  if (is.null(w)) {
    R0_values[i] <- NA_real_
    next
  }
  
  inc_win <- incidence[w$start:w$end]
  
  res_EG <- est.R0.EG(
    epid  = inc_win,
    GT    = GT,
    begin = 1L,
    end   = as.integer(length(inc_win))
  )
  
  R0_values[i] <- as.numeric(res_EG$R)
  win_start[i] <- w$start
  win_end[i]   <- w$end
  win_r2[i]    <- w$r2
}

df <- data.frame(
  ai = ai_values,
  R0_EG_autoWindow = R0_values,
  win_start_idx = win_start,
  win_end_idx   = win_end,
  win_length    = win_end - win_start + 1,
  win_r2        = win_r2
)

df$ai_round <- round(df$ai, 2)

print(df)

ai_target <- c(0.38, 0.44)
ai_base   <- 0.25

R0_target <- df[df$ai_round %in% ai_target,
                c("ai_round", "R0_EG_autoWindow", "win_start_idx", "win_end_idx", "win_r2")]
R0_base   <- df[df$ai_round == ai_base,
                c("ai_round", "R0_EG_autoWindow", "win_start_idx", "win_end_idx", "win_r2")]

R0_target$R0_ratio_to_0.25 <- R0_target$R0_EG_autoWindow / R0_base$R0_EG_autoWindow

print(R0_target)
print(R0_base)

p <- ggplot(df, aes(x = ai_round, y = R0_EG_autoWindow, group = 1)) +
  geom_line(color = "black") +
  geom_point(
    data = df[df$ai_round %in% ai_target, ],
    aes(x = ai_round, y = R0_EG_autoWindow),
    color = "red",
    size = 3
  ) +
  theme_minimal() +
  labs(
    x = "Infectious mosquito biting rate (ai)",
    y = sprintf("R0 (EG method, fixed %d-day window, ≤ peak-%d, first %d days)", win_len_L, peak_buffer, max_days),
    title = "Dengue (EG method R0)"
  )

print(p)


ggsave(
  filename = file.path(
    dirname(rstudioapi::getActiveDocumentContext()$path),
    "dengue_R0_plot.pdf"
  ),
  plot = p,
  device = "pdf",
  width = 8,
  height = 6
)



# ---- Second plot: human incidence + highlight the window used for R0 ----
ai_to_plot <- 0.25
max_days_plot <- max_days

idx <- which(df$ai_round == round(ai_to_plot, 2))[1]
if (is.na(idx)) stop("ai_to_plot not found in df. Check ai_to_plot value.")

parameters_plot <- c(mu = 0.05, as = 0.25, bm = 0.5,
                     ai = ai_to_plot, bh = 0.5, sigma = 0.2, Xi = 0)

out_plot <- ode(y = initial, times = times, func = sir_model, parms = parameters_plot)
out_plot <- as.data.frame(out_plot)

N_plot <- out_plot$S + out_plot$I + out_plot$R
incidence_plot <- parameters_plot["ai"] * parameters_plot["bh"] * out_plot$Im * (out_plot$S / N_plot)
incidence_plot <- pmax(0, incidence_plot)

plot_df <- data.frame(time = out_plot$time, incidence = incidence_plot)
plot_df <- plot_df[plot_df$time <= (max_days_plot - 1), ]

w_start <- df$win_start_idx[idx]
w_end   <- df$win_end_idx[idx]

if (is.na(w_start) || is.na(w_end)) stop("No valid early exponential window detected for this ai.")

t0 <- plot_df$time[1]
window_tmin <- t0 + (w_start - 1)
window_tmax <- t0 + (w_end   - 1)

p_inc <- ggplot(plot_df, aes(x = time, y = incidence)) +
  annotate("rect",
           xmin = window_tmin, xmax = window_tmax,
           ymin = -Inf, ymax = Inf,
           alpha = 0.2) +
  geom_line(color = "black") +
  theme_minimal() +
  labs(
    x = "Time (days)",
    y = "Human incidence (flow S -> I)",
    title = sprintf(
      "Human incidence with R0 window highlighted (ai = %.2f; window days %d–%d; R0 = %.3f)",
      df$ai_round[idx],
      as.integer(window_tmin),
      as.integer(window_tmax),
      df$R0_EG_autoWindow[idx]
    )
  )

print(p_inc)
