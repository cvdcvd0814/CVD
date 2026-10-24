# Methods

## Data

Deaths and disability-adjusted life years (DALYs) attributable to low physical activity were
extracted from GBD 2023 for cardiovascular diseases (CVDs), ischemic heart disease, ischemic
stroke, and lower extremity peripheral arterial disease (LEAD) in China, Japan, and the Republic
of Korea, 1990–2023. The analysis covers adults aged 25 years and older, the age range for which
GBD defines low physical activity attribution, in fifteen five-year age groups (25–29 to ≥95 years).
GBD does not estimate LEAD below age 40 years; these age groups were set to zero.

## Age standardization

Overall rates were age-standardized by the direct method:

ASR = Σₐ wₐ rₐ

where rₐ is the age-specific rate per 100,000 in age group a and wₐ is the GBD world standard
population weight for that group, re-normalised to sum to one across the fifteen groups aged
25 years and older. The same weights were used for every country, sex, and year.

Because GBD draws were not available, 95% uncertainty intervals (UIs) for age-standardized rates
were approximated by applying the same weights to the age-specific lower and upper bounds. This
assumes perfect correlation across age groups and is therefore conservative.

## Decomposition analysis

Changes in the number of deaths and DALYs between 1990 and 2023 were decomposed into population
ageing, population growth, and epidemiological change. For each country, burden was written as

B = N × Σₐ sₐ rₐ / 100,000

where N is that country's total population aged 25 years and older, sₐ the proportion of that
population in age group a, and rₐ the age-specific rate. Each factor was switched from its 1990 to
its 2023 value in all six possible orders, and the contributions were averaged across orders, so
that the three components sum exactly to the observed change. Populations and age structures are
country- and year-specific; populations are not pooled across countries.

## Joinpoint regression

Temporal trends in age-standardized death and DALY rates were analysed with log-linear segmented
regression, log(ASR) = β₀ + β₁·year + Σⱼ δⱼ (year − τⱼ)₊, fitted with the R package `segmented`.
Zero to five joinpoints were allowed, and the number of joinpoints was selected by the Bayesian
information criterion. The annual percentage change (APC) of each segment is 100 × (exp(slope) − 1),
with 95% CIs from the segment-specific standard errors. The average annual percentage change (AAPC)
is the segment-length-weighted mean of the APCs, with its standard error combined across segments.

## Bayesian age–period–cohort (BAPC) forecasting

Age-specific counts were modelled as Poisson with log link and population offset, with age (RW2),
period (RW1), and cohort (RW2) effects and an iid overdispersion term. Precision parameters had
log-Gamma priors (param = c(1, 0.00005) for age, period, and cohort; c(1, 0.005) for overdispersion),
and models were fitted by INLA through the `BAPC` package with a grid factor of 5. GBD point
estimates were rounded to integers before fitting. Age-standardized rates for 2024–2035 were
obtained with the 25+ standard weights. For these projections, historical exposures were the
populations implied by the GBD 2023 estimates (number divided by rate); they were extrapolated to
2035 with the age-specific growth of the IHME reference-scenario population projections.

## Temporal validation

For each country, cause, and measure, observations for 2019–2023 were masked, models were fitted to
1990–2018, and the held-out years were predicted with the same specification. Performance was
evaluated at the age-year level with the mean absolute error, root mean square error, mean absolute
percentage error (excluding zero observations), weighted absolute percentage error, aggregate
percentage bias, and the empirical coverage of central 80% and 95% posterior predictive intervals
(mean ± 1.2816 or 1.96 SD, truncated at zero). LEAD deaths were too sparse after rounding for a
valid fit and are reported as not estimable.
