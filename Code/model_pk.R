########################################
# PK model definitions
########################################

# One compartment, first order absorption with a lag time,
# first order elimination, combined residual error.
one.compartment <- function(){
  ini({ # initial population parameters, written in log scale
    tka <- log(0.5)
    tV <- log(105/15)     # dose / peak concentration = 7 L
    tCL <- log(0.01*7)    # ke * V, with ke read from the half-life
    tlag <- log(0.5)      # delay before absorption starts
    # variance of the random effect of each individual parameter
    eta.ka ~ 0.3
    eta.CL ~ 0.3
    eta.V ~ 0.3
    eta.lag ~ 0.3
    # combined residual error
    add.sd <- 0.2
    prop.sd <- 0.1
  })
  model({
    # lognormal distribution of the individual parameters
    ka <- exp(tka + eta.ka)
    CL <- exp(tCL + eta.CL)
    V <- exp(tV + eta.V)
    lag <- exp(tlag + eta.lag)
    alag(dgut) <- lag
    d/dt(dgut) <- -ka * dgut            # dgut = drug amount in the gut
    d/dt(dblood) <- ka * dgut - CL * dblood/V
    C <- dblood/V                       # plasma concentration
    C ~ add(add.sd) + prop(prop.sd)
  })
}

# Same model with body weight on V and CL.
# The exponents are fixed to the allometric values (1 on a volume,
# 0.75 on a clearance) instead of being estimated: only 32 subjects,
# and the estimated value on CL was 0.6 with a CI that includes 0.75.
one.compartment.wtVCL <- function(){
  ini({
    tka <- log(0.5)
    tV <- log(105/15)
    tCL <- log(0.01*7)
    tlag <- log(0.5)
    beta.V <- fix(1)      # covariate exponent, not estimated
    beta.CL <- fix(0.75)
    eta.ka ~ 0.3
    eta.CL ~ 0.3
    eta.V ~ 0.3
    eta.lag ~ 0.3
    add.sd <- 0.2
    prop.sd <- 0.1
  })
  model({
    ka <- exp(tka + eta.ka)
    CL <- exp(tCL + eta.CL + beta.CL*log(wt/70))
    V <- exp(tV + eta.V + beta.V*log(wt/70))   # 70 kg reference weight
    lag <- exp(tlag + eta.lag)
    alag(dgut) <- lag
    d/dt(dgut) <- -ka * dgut
    d/dt(dblood) <- ka * dgut - CL * dblood/V
    C <- dblood/V
    C ~ add(add.sd) + prop(prop.sd)
  })
}
