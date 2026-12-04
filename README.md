# Time-varying-propensity-scores-in-SCMMs
<p>Author: Osman Mahic<br>Date: 15-02-2025</p>

This repository presents a mathematical formulation of the **Sequential Conditional Mean Model (SCMM)** with **Time-Varying Propensity Scores**, a Generalized Estimating Equations (GEE)-based approach to modeling time-varying treatment effects, as applied in my study (https://pubmed.ncbi.nlm.nih.gov/41034675/).

This method was first described by:

Keogh, R. H., et al. (2018). Analysis of longitudinal studies with repeated outcome measures: Adjusting for time-dependent confounding using conventional methods. American Journal of Epidemiology, 187(5), 1085–1092. https://doi.org/10.1093/aje/kwx311

## Notation
Let $X$ denote the exposure and $Y$ the outcome, both measured repeatedly at times $t = 1, \dots, T$ for individuals $i = 1, \dots, n$. We define the notation $X_t$ to denote the time-varying exposure at time $t$, and $Y_t$ the outcome at time $t$. Similarly, let $`\boldsymbol{L}_t`$ denote a vector of (time-varying) covariates at time $t$, and $`\bar{\boldsymbol{L}}_t = (\boldsymbol{L}_1, \dots, \boldsymbol{L}_t)`$ the history up to time $t$.

## Estimator for the conditional expectation
We aim to estimate the following conditional expectation at a given time:

```math
\text{E} [Y_t \mid \bar{X}_t, \bar{Y}_{t-1}, \bar{\boldsymbol{L}}_t] = \theta_0 + \theta_1 X_t + \theta_2 X_{t-1} + \theta_3 Y_{t-1} + \boldsymbol{\theta}_4^{\top} \bar{\boldsymbol{L}}_t
```

The parameter of interest is $\theta_1$, the **short-term effect** of $X_t$ on $Y_t$: the change in the expected outcome when $X_t$ changes, with the history held fixed.

## Time-varying propensity scores

A SCMM is a doubly-robust estimator when a time-varying propensity score is included as a covariate. Given that $`X \in \lbrace 1, \dots, K \rbrace`$, we computed the following generalized propensity scores using multinomial logistic regression:

```math
\text{GPS}_{t,k} = \text{Pr}[X_t = k \mid \bar{X}_{t-1}, \bar{Y}_{t-1}, \bar{\boldsymbol{L}}_t], \qquad k = 1, \dots, K.
```

Where the class probabilities were estimated using the softmax function:

```math
\text{Pr}[X_t = k \mid \boldsymbol{V}_t] = \frac{e^{\boldsymbol{\alpha}_k^{\top} \boldsymbol{V}_t}}{\sum_{j=1}^{K} e^{\boldsymbol{\alpha}_j^{\top} \boldsymbol{V}_t}}, \qquad \boldsymbol{\alpha}_1 = \boldsymbol{0},
```

With $`\boldsymbol{V}_t`$ representing the covariate vector $`(1, \bar{X}_{t-1}, \bar{Y}_{t-1}, \bar{\boldsymbol{L}}_t)`$. Setting $`\boldsymbol{\alpha}_1 = \boldsymbol{0}`$ makes category $1$ the reference, which is needed for the coefficients to be identifiable.

Given that $`\sum_{k=1}^{K} \Pr(X_t = k \mid \boldsymbol{V}_t) = 1`$ holds, it is sufficient to condition on $K-1$ of the $`\widehat{\text{GPS}}_{t,k}`$ in the SCMM (including all $K$ would make them collinear with the intercept). We use $`\widehat{\text{GPS}}_{t,2}, \dots, \widehat{\text{GPS}}_{t,K}`$.

## SCMM with the propensity score

The estimated propensity scores are then added to the SCMM:

```math
\text{E} [Y_t \mid \bar{X}_t, \bar{Y}_{t-1}, \bar{\boldsymbol{L}}_t] = \theta_0 + \theta_1 X_t + \theta_2 X_{t-1} + \theta_3 Y_{t-1} + \boldsymbol{\theta}_4^{\top} \bar{\boldsymbol{L}}_t + \sum_{k=2}^{K} \theta_{5k}\, \widehat{\text{GPS}}_{t,k}
```

The estimate of $\theta_1$ is doubly robust: it is consistent if **either** the SCMM without the propensity scores **or** the propensity score model is correctly specified (assuming the effect of $X_t$ does not vary across levels of the propensity score).

## Estimation with GEE

Because adjustment is made for $`\bar{Y}_{t-1}`$, the parameters of such SCMM can be estimated using a GEE with an identity (independence) working correlation matrix:

```math
\boldsymbol{R}_i^{\text{work}} = \boldsymbol{I}_T ,
```

i.e. the outcomes of the same individual are *treated* as uncorrelated when fitting. This is a working assumption, not a claim about the data: the repeated outcomes $Y_{i1}, \dots, Y_{iT}$ are of course correlated, which is why the standard errors are made robust to this choice (see below).

With all regressors of individual $i$ at time $t$ collected in $`\boldsymbol{Z}_{it}`$ and all coefficients in $\boldsymbol{\theta}$, the GEE then reduces to the estimating equation

```math
\sum_{i=1}^{n}\sum_{t=1}^{T} \boldsymbol{Z}_{it}\big(Y_{it} - \boldsymbol{Z}_{it}^{\top}\boldsymbol{\theta}\big) = \boldsymbol{0},
```

and standard errors are obtained with the robust (sandwich) variance estimator, clustered on individuals.

## Software
R version 4.1.3 or higher with the following packages:
- `nnet`: Feed-Forward Neural Networks and Multinomial Log-Linear Models (`multinom()` for the generalized propensity scores)
- `geepack`: Generalized Estimating Equation Package (`geeglm(..., corstr = "independence")` for the SCMM)
