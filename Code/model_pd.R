################
# PD model definitions
################
# The PK part is the same in all of them, but the parameters are not
# estimated again: they come from the PK fit, as data columns
# (ka_i, CL_i, V_i, lag_i), one value per subject.

## Direct model: the effect follows the concentration with no delay
pd.direct <- function(){
  ini({
    Imax <- fix(1)        # complete inhibition of synthesis is possible
    tE0 <- log(100)       # PCA without drug (%)
    tIC50 <- log(1.5)     # mg/L, as reported by Holford (1986)
    eta.E0 ~ 0.1
    eta.IC50 ~ 0.3
    pca.sd <- 5           # additive residual error on PCA (%)
  })
  model({
    # individual PK parameters, taken from the PK model
    ka <- ka_i
    CL <- CL_i
    V <- V_i
    alag(dgut) <- lag_i
    d/dt(dgut) <- -ka * dgut
    d/dt(dblood) <- ka * dgut - CL * dblood/V
    C <- dblood/V
    # PD: inhibitory Emax, no differential equation
    E0 <- exp(tE0 + eta.E0)
    IC50 <- exp(tIC50 + eta.IC50)
    PCA <- E0 * (1 - Imax * C / (IC50 + C))
    PCA ~ add(pca.sd)
  })
}

## Indirect model (turnover): the drug blocks the production of PCA,
## the delay comes from the degradation rate kout
pd.indirect <- function(){
  ini({
    tkout <- log(0.05)
    Imax <- fix(1)
    tE0 <- log(100)
    tIC50 <- log(1.5)
    eta.E0 ~ 0.1
    eta.IC50 ~ 0.3
    eta.kout ~ 0.3
    pca.sd <- 5
  })
  model({
    ka <- ka_i
    CL <- CL_i
    V <- V_i
    alag(dgut) <- lag_i
    d/dt(dgut) <- -ka * dgut
    d/dt(dblood) <- ka * dgut - CL * dblood/V
    C <- dblood/V
    # PD
    E0 <- exp(tE0 + eta.E0)
    IC50 <- exp(tIC50 + eta.IC50)
    kout <- exp(tkout + eta.kout)
    PCA(0) <- E0
    kin <- E0 * kout        # keeps the baseline at E0 without drug
    d/dt(PCA) <- kin * (1 - Imax * C / (IC50 + C)) - kout * PCA
    PCA ~ add(pca.sd)
  })
}

## Same model, with the correlation between eta.IC50 and eta.kout
## estimated instead of being forced to zero
pd.indirect.corr <- function(){
  ini({
    tkout <- log(0.05)
    Imax <- fix(1)
    tE0 <- log(100)
    tIC50 <- log(1.5)
    eta.E0 ~ 0.1
    # lower triangle of the 2x2 variance matrix: var, cov, var
    eta.IC50 + eta.kout ~ c(0.2,
                            0.01, 0.015)
    pca.sd <- 5
  })
  model({
    ka <- ka_i
    CL <- CL_i
    V <- V_i
    alag(dgut) <- lag_i
    d/dt(dgut) <- -ka * dgut
    d/dt(dblood) <- ka * dgut - CL * dblood/V
    C <- dblood/V
    # PD
    E0 <- exp(tE0 + eta.E0)
    IC50 <- exp(tIC50 + eta.IC50)
    kout <- exp(tkout + eta.kout)
    PCA(0) <- E0
    kin <- E0 * kout
    d/dt(PCA) <- kin * (1 - Imax * C / (IC50 + C)) - kout * PCA
    PCA ~ add(pca.sd)
  })
}
