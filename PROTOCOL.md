# Protocol: accuracy of NCA choices under different designs and noise levels

Write this down, date it, and post it (for example on OSF) **before** running the full simulation. Do not change the primary outcomes afterwards; record any later change as a dated deviation.

## Aim
To measure how the choice of terminal-slope method, AUC rule and time-0 handling affects the error of AUC0-inf and terminal half-life in intravenous-bolus NCA, and to test two common rules of thumb: that results are reliable when AUC extrapolated is below 20%, and when the adjusted R-squared of the terminal fit is high.

## Data-generating mechanisms (48 scenarios)
- **True curve (3):** one exponential, two exponentials, three exponentials. All have terminal rate 0.1 per hour (half-life 6.93 h) and C0 = 9.
- **Sampling design (4):** dense with a time-0 sample; dense without; sparse (5 samples, to 24 h); short (8 samples, to 12 h).
- **Measurement error (4):** lognormal with CV of 5%, 10%, 20% and 30%.
- **Replicates:** 1000 per scenario, with a fixed seed. Every replicate is analysed with all methods, so the comparisons are paired.

## Methods compared (12 variants)
- **Terminal slope (3):** best adjusted R-squared (ties go to more points); last 3 points; last 4 points.
- **AUC rule (2):** linear-up / log-down; linear throughout.
- **C0 when there is no time-0 sample (2):** back-extrapolated from the first two samples; assumed equal to the first sample.

## Outcomes
- **Primary:** root-mean-square error (RMSE, in %) of AUC0-inf and of half-life against the true values.
- **Secondary:** bias (mean % error) with its Monte Carlo standard error; percentage of replicates where no result could be produced; error by bins of % extrapolated (<10, 10-20, 20-30, 30 or more) and by bins of adjusted R-squared.

## Analysis plan
Summarise by scenario and method; report tables, plus one overview figure. State which method has the lowest RMSE in each design, and whether error rises past the 20% extrapolation threshold. No hypothesis tests; differences are described with Monte Carlo errors.

## What would count as a finding
A condition under which a commonly used choice gives clearly worse error than an alternative (for example, fixed last-3 points in short designs), or a rule of thumb that does not separate good from bad results. If differences are small everywhere, report that honestly as reassurance for the current defaults.

## Known limits (state in the paper)
Intravenous bolus only; known curve shapes with a shared terminal rate; independent lognormal error; no below-limit-of-quantification values; no between-subject variability.

## Reporting
Follow the ADEMP structure (aims, data-generating mechanisms, estimands, methods, performance measures) described by Morris, White and Crowther (Statistics in Medicine, 2019); check the exact reference before citing. Before writing, search the literature for existing studies of terminal-slope selection and cite them.
