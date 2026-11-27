#### alpha-functions.R -- pooling test at an arbitrary significance level ####
# What:    Upper tail of the studentised range (df = Inf) by quadrature, valid far below the range of
#          qtukey()/ptukey(); critical value of the Nemenyi test at any alpha (cached in critCache);
#          level alpha' of the plain test equivalent to a long-run variance factor f; the pool at a
#          given critical value exactly as greybox::rmcb() (groups[,1]); RMSSE and SAME of a list of
#          combined forecasts.
#          P(R > q) = p int phi(z) Phi(z)^(p-1) {1 - (1 - Phi(z-q)/Phi(z))^(p-1)} dz.
# Usage:   source("R/alpha-functions.R"); used by experiments/04-significance-level/01-alpha-path.R
#          and 02-alpha-path-logit.R.

#### Studentised range (df = Inf): critical value and upper tail ####
tailTukey <- function(q, p){
    f <- function(z){
        la <- pnorm(z, log.p=TRUE)
        lb <- pnorm(z-q, log.p=TRUE)
        dnorm(z) * exp((p-1)*la) * (-expm1((p-1)*log1p(-exp(lb-la))))
    }
    p * integrate(f, -12, q+12, subdivisions=1000L, rel.tol=1e-12, abs.tol=0)$value
}
critCache <- new.env()
# As rmcb(): qtukey(1-alpha, p, Inf); below 1e-6 (beyond qtukey's accuracy) by inverting tailTukey()
critValue <- function(alpha, p){
    key <- paste(format(alpha, digits=17), p)
    if(!is.null(critCache[[key]])) return(critCache[[key]])
    q <- if(alpha >= 1e-6) qtukey(1-alpha, p, Inf) else
        uniroot(function(q) log(tailTukey(q, p)) - log(alpha),
                c(qtukey(1-1e-6, p, Inf), 40), tol=1e-12)$root
    critCache[[key]] <- q
    q
}
# Level alpha' of the plain test equivalent to the factor f at nominal level alpha
impliedAlpha <- function(f, p, alpha=0.05){
    tailTukey(sqrt(f) * qtukey(1-alpha, p, Inf), p)
}

#### Pool at a given critical value, as greybox::rmcb() (groups[,1]) ####
# means: mean ranks sorted increasingly (rmcb()$mean), obs: number of blocks T
poolAt <- function(means, obs, q){
    p <- length(means)
    qStat <- q * sqrt((p*(p+1))/(12*obs/1))/2
    lower <- means - qStat
    upper <- means + qStat
    hit <- which(!(upper < lower[1] | lower > upper[1]))
    names(means)[min(hit):max(hit)]
}

# RMSSE and SAME as in experiments/01-accuracy/02-metrics.R: series x methods x experiments x alphas
metricsOf <- function(fcList, holdout, inSample){
    rmsseScale <- sapply(inSample, function(y) sqrt(mean(diff(y)^2)))
    sameScale <- sapply(inSample, function(y) mean(abs(diff(y))))
    errors <- simplify2array(lapply(seq_along(fcList), function(i) holdout[[i]] - fcList[[i]]))
    errors <- aperm(errors, c(5,1,2,3,4))
    list(RMSSE=sqrt(apply(errors^2, c(1,3,4,5), mean)) / rmsseScale,
         SAME=abs(apply(errors, c(1,3,4,5), mean)) / sameScale)
}
