Simulations
================

``` r
set.seed(1)
T_len <- 6000

a1 <- 0.4      
a2 <- 0.6      
alpha <- 0.3  
w0 <- 15
k <- 0.12 # controls how widely the reservation wages are spread
psi_max <- 0.8
nu <- 20
t0 <- nu + 1
w_min <- 11.8
gamma <- 0.5
tau <- 5
lambda <- 0.2
mu <- 0.5
dep <- 0.1 # capital depreciation
eps <- rnorm(1, mean = 0, sd = .02)
sigm <- 0.6
#rn <- 0.3
K <- 30000
zeta <- 0.01
eps1 <- 0.01
eps2 <- 0.01
om <- 15 # lag between the capital destruction and the death it causes.
dbase <- 0.01
xi_C <- 0.1
xi_A <- 0.1
s <- 0.4 # surplus incorporated into the capital
H <- 50 # length of a cycle

phi <- cnt <- v <- rep(NA, T_len)
phi[1] <- 0;  cnt[1] <- 1;  v[1] <- 0 # phase indicator (expansion = 0), counter, latch
```

``` r
N <- C <- A <- w <- w_sol <- R1 <- rep(NA, T_len)

# initial condition
N[1:t0] <- 5000
C[1:t0] <- 3000
A[t0] <- 50
R1[1:t0] <- 0

# exogenous path, should be filled before the loop
t_start <- 300
theta_end <- 0.6
theta <- rep(1, length.out = T_len)   # automation (declining)
theta[t_start+1:T_len] <- seq(1, theta_end, length.out = T_len - t_start +1)[-1]
```

    ## Warning in theta[t_start + 1:T_len] <- seq(1, theta_end, length.out = T_len - :
    ## number of items to replace is not a multiple of replacement length

``` r
rn <- seq(0.2, 0.3, length.out = T_len)
W <- seq(2000, 4000, length.out = T_len)
#kappa <- seq(0.4, by = 0.1, length.out = T_len )
#W <- 2500
kappa <- 0.15
#theta <- rep(1, T_len)
Z <- rep(7, length.out = T_len)
```

$$
L^d(t) = \Big[\frac{(1-\alpha) \cdot \theta(t)\cdot Z(t) \cdot C^{\alpha}}{w(t)} \Big]^{1/\alpha} \cdot \Big[ \frac{1}{a_1 + \theta(t) \cdot a_2} \Big]
$$

$$
L^s(w, t)  = \psi(w) \cdot N(t-\nu)
$$

``` r
func_labor_supply <- function(w, w0, k, psi_max, N_lag) {
  share <- psi_max / ( 1 + exp(-k*(w - w0)) )
  share * N_lag
}

func_labor_demand <- function(alpha, theta, Z, C_prev, w) {
  ld1 <- (((1-alpha)*theta*Z*C_prev^alpha)/w)^(1/alpha)
  ld2 <- 1/(a1+theta*a2)
  ld1 * ld2
}

solver <- function(w, w0, k, psi_max, N_lag, nu, alpha, theta, Z, C_prev) {
  func_labor_demand(alpha, theta, Z, C_prev, w) - func_labor_supply(w, w0, k, psi_max, N_lag)
}
```

**exit expansion**

$$
v(t) =  \max \Big(v(t-1) \ , \mathbb{1}\big[\Delta^2 N(t-1) > \epsilon_2 \cdot K \ \text{and} \ \Delta^2 N(t) > \epsilon_2 \cdot K\big]\Big)
$$

$$
v(t) = 1 \ , \Delta^2 N(t-1) <  -\epsilon_2 \cdot K \ \text{and} \ \Delta^2 N(t) < -\epsilon_2 \cdot K  \ , \Delta N(t) > \epsilon_1 \cdot K , N(t) < (1-\delta)K
$$

``` r
exp_phase <- function(N1, N2, N3, N4, v_prev, K, eps1, eps2, delta) {
  d2_a <- N1 - 2*N2 + N3
  d2_b <- N2 - 2*N3 + N4
  
  v_new <- max(v_prev, as.numeric(d2_a > eps2*K && d2_b > eps2*K)) # convexity has been observed
  exit_flag <- (v_new == 1) && (d2_a < -eps2*K && d2_b < -eps2*K) && (N1-N2 > eps1*K) && (N1 < (1-delta)*K) 
  
  list(v = v_new, exit = exit_flag)
}
```

``` r
exp_phase(N4 = 10, N3 = 11, N2 = 14, N1 = 19, v_prev = 0, eps1 = 0.01, eps2 = 0.01, K = 100)
```

    ## $v
    ## [1] 1
    ## 
    ## $exit
    ## [1] FALSE

``` r
exp_phase(N4 = 40, N3 = 50, N2 = 58, N1 = 64, v_prev = 1, eps1 = 0.01, eps2 = 0.01, delta = 0.1, K = 100 )
```

    ## $v
    ## [1] 1
    ## 
    ## $exit
    ## [1] TRUE

**exit stagflation**

$$
v(t) = \max \Big(v(t-1) , \mathbb{1}\big[|\Delta N(t-1)| < \epsilon_1 \cdot K \ \text{and} \ |\Delta N(t)| < \epsilon_1 \cdot K \ \ \text{and} \ N(t) \geq (1-\delta)K\big] \Big)
$$

$$
v(t) = 1 \ , \ \Delta N(t-1) < -\epsilon_1 \cdot K \ , \ \Delta N(t) < -\epsilon_1 \cdot K \ , \ N(t) \geq (1-\delta)K
$$

``` r
stag_phase <- function(N1, N2, N3, v_prev, K, eps1, delta) {
  d1_a <- N1 - N2
  d1_b <- N2 - N3
  
  v_new <- max(v_prev, abs(d1_a) < eps1*K && abs(d1_b) < eps1*K && N1 >= (1-delta)*K) # plateau has been observed
  exit_flag <- (v_new == 1) && (d1_a < -eps1*K) && (d1_b < -eps1*K) && N1 >= (1-delta)*K
  
  list(v = v_new, exit = exit_flag)
}
```

``` r
stag_phase(N3 = 95, N2 = 95.3, N1 = 95.2, v_prev = 0, K = 100, eps1 = 0.01, delta = 0.1) 
```

    ## $v
    ## [1] 1
    ## 
    ## $exit
    ## [1] FALSE

``` r
stag_phase(N3 = 97, N2 = 95, N1 = 93, v_prev = 1, K = 100, eps1 = 0.01, delta = 0.1)
```

    ## $v
    ## [1] 1
    ## 
    ## $exit
    ## [1] TRUE

**exit crisis**

$$
v(t) = \max \Big( v(t-1) , \mathbb{1} \big[ N(t-1) < (1-\zeta)N_{entry} \ \text{and} \ N(t) < (1-\zeta)N_{entry} \big] \Big) 
$$

$$
v(t) = 1 \ , \ \Delta^2 N(t-1) > \epsilon_2 \cdot K \ , \ \Delta^2 N(t) > \epsilon_2 \cdot K \ , \ \Delta N(t) <  \epsilon_1 \cdot K \ , \ N(t) < (1-\delta)K
$$

``` r
crisis_phase <- function(N1, N2, N3, N4, v_prev, K, eps1, eps2, delta, zeta, N_entry) {
  d2_a <- N1 - 2*N2 + N3
  d2_b <- N2 - 2*N3 + N4
  d1 <- N1 - N2
  
  v_new <- max(v_prev, as.numeric(N1 < (1-zeta)*N_entry && N2 < (1-zeta)*N_entry)) 
  exit_flag <- (v_new == 1) && (d2_a > eps2*K) && (d2_b > eps2*K) && (d1 < eps1*K) && N1 < (1-delta)*K
  
  list(v = v_new, exit = exit_flag)
}
```

``` r
crisis_phase(N4 = 80, N3 = 76, N2 = 68, N1 = 58, v_prev = 0, K = 100, eps1 = 0.01, eps2 = 0.01, delta = 0.1, zeta = 0.2, N_entry = 80)
```

    ## $v
    ## [1] 0
    ## 
    ## $exit
    ## [1] FALSE

``` r
crisis_phase(N4 = 70, N3 = 62, N2 = 57, N1 = 54, v_prev = 1, K = 100, eps1 = 0.01, eps2 = 0.01, delta = 0.1, zeta = 0.2, N_entry = 80) # N is already below (1-zeta)N_entry so v_prev = 1
```

    ## $v
    ## [1] 1
    ## 
    ## $exit
    ## [1] TRUE

$$
d_{N, \phi(t)} = \kappa_{\phi(t)} \big[1 - \frac{C(t-\omega)}{C_{ref}(t)} \big]_+
$$

$$
C_{ref}(t) = max_{c(t) - window} C(s)
$$

$$
\psi(w) = \frac{\bar{\psi}_{max}}{1+e^{-k(w-w_0)}}
$$

``` r
for (t in (t0+1):T_len) {
  
  N_lag <- N[t-nu] # labor supply input
  N_prev <- N[t-1] # for population update
  C_prev <- C[t-1]
  A_prev <- A[t-1]
  theta_t <- theta[t]
  Z_t <- Z[t]
  W_t <- W[t]
  rn_t <- rn[t]
  
  #Ld <- func_labor_demand(alpha, theta_t, Z_t, C_prev, w[t])
  #Ls <- func_labor_supply(w[t], w0, k, psi_max, N_lag)
  
  # excess demand at the minimum wage
  Ld_floor <- func_labor_demand(alpha, theta_t, Z_t, C_prev, w_min)
  Ls_floor <- func_labor_supply(w_min, w0, k, psi_max, N_lag)
  
  if (Ld_floor - Ls_floor <= 0 ) {
    w[t] <- w_min
    Ld <- Ld_floor
    Ls <-  Ls_floor
    R1[t] <- Ls - Ld
  } else {
    w[t] <- uniroot(solver, lower = w_min , upper = 1000, 
                      w0 = w0, k = k, psi_max = psi_max, N_lag = N_lag,
                      nu = nu, alpha = alpha, theta = theta_t, Z = Z_t, C_prev = C_prev)$root
    #w[t] <- max(w_sol[t], w_min)
    Ld <- func_labor_demand(alpha, theta_t, Z_t, C_prev, w[t])
    Ls <- func_labor_supply(w[t], w0, k, psi_max, N_lag)
    R1[t] <- 0 
  } 
  
  #R1[t] <- max(Ls-Ld, 0)
  
  #Y <- Z_t*C_prev^(alpha)*Ld^(1-alpha) 
  Y <- Z_t*C_prev^(alpha)*(Ld/(a1+theta_t*a2))^(1-alpha) 
  rho <- Y-w[t]*Ld 

  excess <- max(A_prev-W_t, 0) / W
  sp <- mu*(rho/w[t])
  C[t] <- C_prev + s*rho - dep*C_prev + eps - min(xi_C*excess, 0.05)*C_prev
  A[t] <- max(0, A_prev + sp + lambda*(R1[t-tau]) - gamma*W_t - min(xi_A*excess, 0.05)*A_prev)
  
  #loss <- max(1-C[t]/C[t-om], 0) # flow shortfall
  C_ref <- max(C[max(t0, t-H):t]) # rolling peak
  loss <- max(1-C[t-om]/C_ref, 0) # stock shortfall
  #d <- min(dbase + kappa*loss, 0.9)
  d <- dbase + kappa*loss + 0.5*excess
  N[t] <- max(N_prev + rn_t*N_prev*(1-N_prev/K) - d*N_prev, 1)
}
```

``` r
find_swings <- function(x, thr) {
  idx <- integer(0); type <- character(0)
  dir <- 0 # dir: 0 = undecided, 1 = going up, -1 = going down
  hi <- 1; lo <- 1   # position of the highest  and lowest values seen    
  for (t in 2:length(x)) {
    if (dir == 0) {                                 
      if (x[t] > x[hi]) hi <- t
      if (x[t] < x[lo]) lo <- t
      if (x[t] - x[lo] >= thr) {
        if (lo > 1) { idx <- c(idx, lo); type <- c(type, "t") }
        dir <- 1; hi <- t
      } else if (x[hi] - x[t] >= thr) {
        if (hi > 1) { idx <- c(idx, hi); type <- c(type, "p") }
        dir <- -1; lo <- t
      }
    } else if (dir == 1) {                           
      if (x[t] > x[hi]) hi <- t
      if (x[hi] - x[t] >= thr) {                     
        idx <- c(idx, hi); type <- c(type, "p"); dir <- -1; lo <- t
      }
    } else {                                         
      if (x[t] < x[lo]) lo <- t
      if (x[t] - x[lo] >= thr) {                    
        idx <- c(idx, lo); type <- c(type, "t"); dir <- 1; hi <- t
      }
    }
  }
  data.frame(idx = idx, type = type)
}
```

``` r
stats_cycle <- function(x, burn = 200){
  
  x <- x[(burn+1):length(x)] # drop the first 200 periods
  x <- x[!is.na(x)]
  t <- seq_along(x) 
  xd <- residuals(lm(x~t)) # detrend 

  p <- spec.pgram(xd, plot = FALSE)
  best_freq <- p$freq[which.max(p$spec)] # find dominant frequency 
  period <- 1/best_freq # number of observations per cycle

  fit <- lm(xd ~ sin(2*pi*t/period) + cos(2*pi*t/period)) # harmonic regression model
  b1 <- unname(coef(fit)[2])
  b2 <- unname(coef(fit)[3])
  amplitude <- sqrt(b1^2+b2^2)
  
  dx <- diff(x) # changes from period to period
  rate_ratio <- max(dx)/-min(dx)
  frac_rising <- mean(dx > 0)
  skew_dx <- mean(((dx-mean(dx))/sd(dx))^3) 
  
  # find peak and trough
  #pk <- which(dx[-length(dx)]>0 & dx[-1]<=0) +1
  #tr <- which(dx[-length(dx)]<0 & dx[-1]>=0) +1
  #ev <- data.frame(idx = c(pk, tr), 
                   #type = c(rep("p", length(pk)), rep("t", length(tr))))

  #ev <- ev[order(ev$idx),]
  #rownames(ev) <- NULL

  ev <- find_swings(x, 0.6 * (max(x) - min(x)))
  
  swing <- data.frame()
  for (a in 1:(nrow(ev)-1) ) {
    i <- ev$idx[a];  j <- ev$idx[a + 1];  dur <- j - i # duration, one period
  if (ev$type[a] == 'p') {
    total <- (x[i] - x[j]) / x[i]
    kind <- "fall"
  } else {
    total <- (x[j] - x[i]) / x[i]
    kind <- "rise"
  }
    swing <- rbind(swing, data.frame(kind, from=i, to=j, dur, total))
  }

  n_fall <- sum(swing$kind == "fall")

  mean_fall <- mean(swing$total[swing$kind == "fall"])
  mean_rise <- mean(swing$total[swing$kind == "rise"])
  
  out <- c(period = period, amplitude = amplitude, rate_ratio = rate_ratio,
           frac_rising = frac_rising, skew_dx = skew_dx,
           avg_fall = mean_fall, avg_rise = mean_rise, 
           n_fall = n_fall)
  
  return(round(out, 3))
}
```

``` r
t <- 1:500
sine <- 5000 + 1000 * sin(2 * pi * t / 100) # p = 100, A = 1000, mean = 5000
```

``` r
start <- 5000
Nfin  <- N[start:T_len]
Cfin  <- C[start:T_len]
R1fin <- R1[start:T_len]
Afin  <- A[start:T_len]
```

``` r
par(mfrow = c(2, 1), mar = c(3, 4, 2, 1))
plot(Cfin, type = "s", col = "#378ADD", lwd = 2,
     ylim = range(Cfin, na.rm = TRUE, finite = TRUE), 
     ylab = "Values", xlab = "Years")

#lines(A, type = "s", col = "red", lwd = 2)
#lines(N, type = "s", col = "#D97706", lwd = 2)
#lines(R1, type = "s", col = "#000000", lwd = 2)
legend("topleft", 
       legend = c("Capital"), 
       col = c("#378ADD"), 
       lty = 1, 
       lwd = 2,
       cex = 0.6,        # Shrinks text & box size (default is 1)
       y.intersp = 0.8,  # Tightens vertical spacing between lines
       seg.len = 1.2)    # Shortens the colored sample lines

plot(R1fin, type = "s", col = "#000000", lwd = 2,
     ylim = range(c(R1fin, Afin, Nfin), na.rm = TRUE, finite = TRUE), 
     ylab = "Values", xlab = "Years")
lines(Nfin, type = "s", col = "#D97706", lwd = 2)
lines(Afin, type = "s", col = "red", lwd = 2)
legend("topleft", 
       legend = c("Population", "Reserve Army", "Aspirants"), 
       col = c( "#D97706", "#000000" ,"red"), 
       lty = 1, 
       lwd = 2,
       cex = 0.6,        # Shrinks text & box size (default is 1)
       y.intersp = 0.8,  # Tightens vertical spacing between lines
       seg.len = 1.2)    # Shortens the colored sample lines
```

![](project_files/figure-gfm/unnamed-chunk-18-1.png)<!-- -->

- rate_ratio ≈ 1 : rise and fall are equally steep; rate_ratio \< 1 :
  falls are steeper; rate_ratio \> 1 : rises are steeper

- frac_rising ≈ 0.5 : ups are as often as downs; frac_rising \> 0.5 :
  more ups, slow building; frac_rising \< 0.5 : more downs, slow fall

- skew_dx ≈ 0 : ups and downs are symmetric (sine); skew_dx \< 0 : small
  gains, large losses; skew_dx \> 0 : small losses,large gains

``` r
cor(R1fin, Cfin, method = "pearson")
```

    ## [1] 0.1355054

``` r
stats_cycle(Cfin) ; summary(Cfin) ; stats_cycle(Nfin) ; summary(Nfin)
```

    ##      period   amplitude  rate_ratio frac_rising     skew_dx    avg_fall 
    ##     115.714    4445.851       0.307       0.744      -1.698       0.482 
    ##    avg_rise      n_fall 
    ##       0.792       1.000

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##   19623   25381   29565   31329   35707   57457

    ##      period   amplitude  rate_ratio frac_rising     skew_dx    avg_fall 
    ##     115.714    3808.966       0.773       0.752      -1.035       0.521 
    ##    avg_rise      n_fall 
    ##       1.255       4.000

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##    8377   20819   24989   23306   27562   28792

``` r
stats_cycle(Afin) ; summary(Afin) ; stats_cycle(R1fin) ; summary(R1fin)
```

    ##      period   amplitude  rate_ratio frac_rising     skew_dx    avg_fall 
    ##     115.714    1866.075       0.395       0.358      -2.101       1.000 
    ##    avg_rise      n_fall 
    ##         Inf       6.000

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##     0.0     0.0   616.5  1821.8  4142.2  5493.9

    ##      period   amplitude  rate_ratio frac_rising     skew_dx    avg_fall 
    ##     115.714    1253.650       0.782       0.652      -1.016       0.543 
    ##    avg_rise      n_fall 
    ##       1.406       4.000

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##    2185    6232    7665    7080    8424    9051
