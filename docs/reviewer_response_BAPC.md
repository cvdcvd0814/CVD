# Response to the reviewer: complete specification and validation of the BAPC forecasting model

## Reviewer comment

> “Complete specification and validation of the BAPC forecasting model, including likelihood, priors, hyperparameters, population projections, INLA settings, forecast uncertainty, and temporal validation.”

## 建议给审稿人的点对点回复（英文，可直接用于 Response letter）

**Response:** We thank the reviewer for identifying the need for a complete and reproducible description of the Bayesian age–period–cohort (BAPC) forecasting analysis. We have revised the Methods, Results, Discussion, figure legend, and Supplementary Methods, and have added a five-year temporal holdout validation. The changes are detailed point by point below.

### 1. Likelihood and model equation

**Response:** We now explicitly state that age-specific death or DALY point estimates were rounded to integers and modelled using a Poisson likelihood with a log link and age–year population as the exposure. For age group (a), calendar year (t), and the corresponding birth-cohort index (c(a,t)), the fitted model was

\[
Y_{a,t}\mid \lambda_{a,t},E_{a,t}\sim\operatorname{Poisson}(E_{a,t}\lambda_{a,t}),
\]

\[
\log(\lambda_{a,t})=\mu+\alpha_a+\beta_t+\gamma_{c(a,t)}+\varepsilon_{a,t},
\]

where (Y_{a,t}) is the rounded GBD point estimate, (E_{a,t}) is the corresponding population exposure, (lambda_{a,t}) is the underlying rate, (mu) is the intercept, (alpha_a), (eta_t), and (gamma_{c(a,t)}) are the age, period, and cohort effects, respectively, and (arepsilon_{a,t}) is an unstructured age–period overdispersion term. Five-year age groups and annual periods were supplied to `APCList` with `gf = 5`; BAPC derived the cohort index from this Lexis structure.

### 2. Priors and hyperparameters

**Response:** We have added the complete latent-effect and precision-prior specification. The age and cohort effects followed second-order random walks (RW2), the period effect followed a first-order random walk (RW1), and the unstructured effect was independent and identically distributed (iid):

\[
\Delta^2\alpha_a\sim N(0,\tau_{\alpha}^{-1}),\qquad
\Delta\beta_t\sim N(0,\tau_{\beta}^{-1}),
\]

\[
\Delta^2\gamma_c\sim N(0,\tau_{\gamma}^{-1}),\qquad
\varepsilon_{a,t}\sim N(0,\tau_{\varepsilon}^{-1}).
\]

On INLA's internal log-precision scale, log-Gamma priors were specified as `prior = "loggamma"`. In the equivalent shape–rate parameterisation on the precision scale,

\[
\tau_{\alpha},\tau_{\beta},\tau_{\gamma}\sim
\operatorname{Gamma}(1,0.00005),\qquad
\tau_{\varepsilon}\sim\operatorname{Gamma}(1,0.005).
\]

The numerical initial value of each log-precision was 4. This value is an optimiser starting value rather than an additional prior hyperparameter. `scale.model = FALSE` was used for the RW components, and `secondDiff = FALSE` was used in the BAPC call.

### 3. Population exposure and population projections

**Response:** We have clarified how population data entered the model. China-specific, both-sex, age-specific annual populations were matched to the outcome data by year and age group. Historical population exposures were used for 1990–2023 and the reference population trajectory stored in the Shiny application object `GBDpop1990_2100` was used for 2024–2035. Cardiovascular disease, ischaemic heart disease, and stroke models contained ages 25–29 through 95+ years; lower-extremity peripheral arterial disease (LEPAD) models contained ages 40–44 through 95+ years. Age groups absent from the cause-specific extract were excluded rather than imputed as structural zeroes.

Population values were treated as fixed exposures. Therefore, the forecast intervals are conditional on the selected population trajectory and do not include population-projection uncertainty.

**Mandatory author check before submission:** the R object contains no source URL, release number, scenario field, or download date. Its China total for 2100 (731,890,913) is consistent with the IHME reference scenario reported by Vollset et al. (2020), but this is not sufficient provenance by itself. Please verify the original `GBDpop1990_2100.Rdata` source and replace the bracketed text below with the exact IHME dataset/release, reference scenario, and access date. Do not submit the response with this check unresolved.

### 4. INLA implementation and software settings

**Response:** We now report that the model was fitted with BAPC using integrated nested Laplace approximation (INLA), with `family = "Poisson"`, the population supplied through `E`, and `control.predictor = list(compute = TRUE, link = 1)`. BAPC requested the posterior configuration, DIC, conditional predictive ordinates, and predictor marginals using `control.compute = list(config = TRUE, dic = TRUE, cpo = TRUE, return.marginals.predictor = TRUE)`. No custom INLA `strategy` or numerical integration strategy was passed; consequently, the defaults of the installed INLA version were used. DIC and CPO were computed by the package but were not used to select among alternative models.

The temporal validation was rerun under R 4.5.0, BAPC 0.0.36, and INLA 24.12.11. The complete script and `sessionInfo()` output are supplied as supplementary reproducibility files. If the principal 2024–2035 forecasts are not rerun in this same environment, the exact original R/BAPC/INLA versions must instead be retrieved and reported; the manuscript should not mix the original R version with the validation package versions.

### 5. Forecast horizon and uncertainty

**Response:** We have clarified that 12 annual periods (2024–2035) were forecast from data observed during 1990–2023 using `predict = list(npredict = 12, retro = TRUE)`. BAPC returned posterior predictive means and standard deviations. The package adds the Poisson observation variance to uncertainty in the latent rate when constructing the count prediction variance. Central intervals were calculated as posterior predictive mean ± the corresponding standard-normal quantile × posterior predictive SD and truncated at zero; the 80% and 95% multipliers were 1.2816 and 1.9600, respectively.

We have replaced “confidence interval” with “posterior predictive interval” throughout the forecasting section. These intervals represent uncertainty conditional on the BAPC structure, hyperpriors, the GBD point estimates used as responses, and the fixed population trajectory. They do not propagate uncertainty from the GBD input estimates (`lower` and `upper`) or from alternative population scenarios, which is now acknowledged as a limitation.

### 6. Temporal validation

**Response:** We added a prespecified five-year temporal holdout validation. For each of the eight cause–outcome combinations (four causes × deaths/DALYs), observations from 2019–2023 were masked, the model was fitted to 1990–2018, and the held-out years were predicted with the same age groups, population exposures, likelihood, priors, and INLA implementation. Performance was evaluated over 570 held-out age–year cells using mean absolute error (MAE), root mean square error (RMSE), mean absolute percentage error (MAPE; excluding cells with observed zero), weighted absolute percentage error (WAPE), aggregate percentage bias, and empirical coverage of the central 80% and 95% posterior predictive intervals.

Across the eight models, WAPE ranged from 7.15% to 19.01% (median 8.83%), MAPE ranged from 6.69% to 20.49% (median 9.33%), and aggregate bias ranged from −15.13% to 7.91% (median 2.93%). The sparse LEPAD death series, which contained 10 held-out zero cells, had the largest WAPE (19.01%). The other seven models had WAPE values of 7.15%–9.51%. Empirical 95% posterior predictive coverage ranged from 68.0% to 100% (median 80.0%; 80.7% across all 570 cells), below the nominal level for most models. We therefore revised the Discussion to distinguish the generally moderate point-prediction error from undercoverage of forecast uncertainty and to caution against interpreting the 2024–2035 projections as precise estimates.

### 7. Reproducibility and consistency of the implementation

**Response:** We removed/disabled the silent fallback to the BAPC package defaults. In the previous extracted code, failure of the specified RW2/RW1/RW2 model triggered a second fit using BAPC defaults, which would change the period component from RW1 to RW2 without recording that change. All models in the new validation completed using the prespecified model. The revised analysis script now fails with an explicit error if the prespecified fit fails, preventing undocumented model changes.

We also checked the construction of all-age totals. `BAPC::agestd.proj()` is a standardised projection derived from a weighted rate multiplied by the aggregate population; it is not the crude sum of age-specific predicted counts. Therefore, an inset labelled “Number of cases” must not be constructed from `agestd.proj()`. Crude all-age point forecasts should be obtained by summing the age-specific posterior predictive means. If a predictive interval for the crude total is displayed, it should be calculated from the joint posterior predictive distribution rather than by summing marginal interval limits. Until that recalculation is implemented, the current all-age inset in Figure 5 should be removed or relabelled accurately.

---

## 手稿中应如何修改

### A. Methods：替换/新增 “Bayesian age–period–cohort forecasting” 小节

建议直接加入以下英文文本：

> **Bayesian age–period–cohort forecasting**  
> We modelled annual age-specific deaths and disability-adjusted life years (DALYs) using the BAPC package. GBD point estimates were rounded to integers before fitting. Let (Y_{a,t}) denote the rounded outcome for age group (a) and year (t), and let (E_{a,t}) denote the corresponding population exposure. We assumed (Y_{a,t}\sim\mathrm{Poisson}(E_{a,t}\lambda_{a,t})) and used the log-linear predictor (\log(\lambda_{a,t})=\mu+\alpha_a+\beta_t+\gamma_{c(a,t)}+\varepsilon_{a,t}), where (\alpha_a), (\beta_t), (\gamma_{c(a,t)}), and (\varepsilon_{a,t}) represent age, period, cohort, and unstructured age–period effects, respectively. Five-year age groups and annual observations were organised using `APCList(..., gf = 5)`. Age and cohort effects were assigned second-order random-walk priors (RW2), the period effect a first-order random-walk prior (RW1), and the unstructured effect an iid Gaussian prior. On the precision scale, (\tau_{\alpha},\tau_{\beta},\tau_{\gamma}\sim\mathrm{Gamma}(1,0.00005)) and (\tau_{\varepsilon}\sim\mathrm{Gamma}(1,0.005)), using the shape–rate parameterisation. The numerical initial value of each log-precision was 4, `scale.model = FALSE`, and `secondDiff = FALSE`.
>
> China-specific, both-sex, age-specific populations were matched by age group and year and entered as fixed exposures. Historical exposures covered 1990–2023 and the [**AUTHOR TO INSERT: exact IHME dataset/release, reference scenario, URL and access date**] population projection was used for 2024–2035. Models for cardiovascular diseases, ischaemic heart disease, and stroke included ages 25–29 to 95+ years; LEPAD models included ages 40–44 to 95+ years. Missing younger age groups for LEPAD were excluded rather than assigned zero values. Population-projection uncertainty was not propagated.
>
> Models were fitted using integrated nested Laplace approximations through BAPC and INLA. The implementation used a Poisson likelihood, log link, population exposure (`E`), posterior predictor marginals, and posterior configuration; DIC and conditional predictive ordinates were computed but were not used for model selection. No non-default INLA approximation or integration strategy was specified. The final models used data from 1990–2023 and forecast 12 annual periods (2024–2035). Posterior predictive means and standard deviations included both latent-rate uncertainty and Poisson sampling variation. Central 80% and 95% posterior predictive intervals were calculated using the corresponding normal quantiles and truncated at zero. Forecasts were conditional on the GBD point estimates and the selected population trajectory. Analyses were conducted using [**insert the exact locked R, BAPC, and INLA versions for the final forecast run**].

### B. Methods：新增 “Temporal validation” 小节

> **Temporal validation**  
> We assessed temporal transportability by a five-year holdout analysis. For each cause–outcome model, observations for 2019–2023 were masked and the model was fitted using 1990–2018 data; the held-out observations were then forecast using the same population exposures, age groups, likelihood, priors, hyperparameters, and INLA implementation as the principal analysis. Validation was performed at the age–year level. We calculated MAE, RMSE, MAPE (excluding observations equal to zero), WAPE, aggregate percentage bias, and empirical coverage of the central 80% and 95% posterior predictive intervals. Observed and predicted all-age totals in the validation figure were obtained by summing the modelled age groups.

### C. Results：新增验证结果段落

> In the five-year temporal holdout analysis, 570 age–year cells were evaluated across eight cause–outcome models. WAPE ranged from 7.15% to 19.01% (median, 8.83%), while MAPE ranged from 6.69% to 20.49% (median, 9.33%). The LEPAD death model, which contained 10 held-out cells with zero observed deaths, had the largest WAPE (19.01%); WAPE for the remaining seven models ranged from 7.15% to 9.51%. Aggregate percentage bias ranged from −15.13% to 7.91% (median, 2.93%). Empirical coverage of the nominal 95% posterior predictive intervals ranged from 68.0% to 100% (median, 80.0%) and was 80.7% over all held-out cells (Supplementary Table Sx and Supplementary Figure Sx).

### D. Discussion：新增解释和限制

> The temporal holdout analysis showed moderate point-prediction error for most models, but empirical coverage was below the nominal 95% level for most cause–outcome combinations. Accordingly, the projected trajectories should be interpreted as conditional model-based scenarios rather than precise future values, particularly where abrupt trend changes occur. The comparatively poorer relative accuracy of LEPAD death forecasts reflects the very small and occasionally zero age-specific counts.
>
> Forecast uncertainty was conditional on the BAPC structure, selected hyperpriors, GBD point estimates, and a single fixed population trajectory. We did not propagate uncertainty in the GBD input estimates or population forecasts, and alternative population scenarios were not evaluated. In addition, the Poisson likelihood was applied to rounded DALY estimates; although the iid term allowed extra-Poisson heterogeneity, DALYs are modelled summary quantities rather than literal event counts. These limitations may contribute to the observed undercoverage and should be considered when interpreting projections through 2035.

### E. Figure 5 及图注

必须做以下修改：

1. 将所有 “95% CI/confidence interval” 改为 “95% posterior predictive interval”。
2. 年龄别预测曲线建议至少显示 95% posterior predictive ribbon；如版面过密，可将完整年龄别区间放入补充材料。
3. 当前代码用 `agestd.proj()` 生成 “Number of cases” 插图，统计含义不匹配。应删除该插图，或用年龄别预测的联合后验预测分布重新计算 crude all-age total 及区间。
4. 不能把各年龄组的 marginal lower/upper 直接相加作为总体区间。

建议图注：

> **Figure 5. Age-specific BAPC projections of deaths and DALYs for cardiovascular diseases in China, 1990–2035.** Blue points/lines indicate fitted values for 1990–2023 and red points/lines indicate posterior predictive means for 2024–2035. Shaded regions indicate 95% posterior predictive intervals, conditional on the selected population trajectory. Models used a Poisson likelihood with population exposure and RW2, RW1, RW2, and iid effects for age, period, cohort, and overdispersion, respectively.

### F. 新增补充表和补充图

建议将以下文件纳入补充材料：

- Supplementary Table Sx：`Table_BAPC_temporal_validation.csv`
- Supplementary Figure Sx：`Figure_BAPC_temporal_validation.pdf`
- Supplementary Methods/Table Sy：`Table_BAPC_model_specification.csv`
- Reproducibility code：`validate_bapc_model.R`
- Software record：`BAPC_validation_sessionInfo.txt`

补充图图注：

> **Supplementary Figure Sx. Five-year temporal validation of the BAPC forecasts.** Models were fitted after masking 2019–2023 and using 1990–2018 as the training period. Points and lines compare observed and predicted all-age totals, each calculated as the sum of the modelled age groups. Numerical performance and posterior predictive interval coverage were evaluated at the age–year level and are reported in Supplementary Table Sx.

补充表脚注：

> MAE, mean absolute error; RMSE, root mean square error; MAPE, mean absolute percentage error; WAPE, weighted absolute percentage error; LEPAD, lower-extremity peripheral arterial disease. MAPE excluded held-out cells with observed value equal to zero. Coverage was the percentage of held-out age–year observations within the stated central posterior predictive interval.

---

## 时间外验证结果（便于核对）

| Cause | Outcome | Cells | Zero cells | MAPE, % | WAPE, % | Bias, % | 80% coverage, % | 95% coverage, % |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Cardiovascular diseases | Deaths | 75 | 0 | 9.1 | 8.8 | 1.7 | 65.3 | 82.7 |
| Cardiovascular diseases | DALYs | 75 | 0 | 6.9 | 7.2 | 2.0 | 68.0 | 84.0 |
| Ischaemic heart disease | Deaths | 75 | 0 | 11.5 | 9.5 | 4.6 | 60.0 | 80.0 |
| Ischaemic heart disease | DALYs | 75 | 0 | 11.7 | 8.8 | 3.9 | 49.3 | 68.0 |
| Stroke | Deaths | 75 | 0 | 9.5 | 9.1 | 7.9 | 60.0 | 77.3 |
| Stroke | DALYs | 75 | 0 | 6.8 | 7.1 | 6.0 | 58.7 | 77.3 |
| LEPAD | Deaths | 60 | 10 | 20.5 | 19.0 | −15.1 | 100.0 | 100.0 |
| LEPAD | DALYs | 60 | 0 | 6.7 | 7.4 | −6.2 | 76.7 | 80.0 |

说明：MAE 和 RMSE 的量纲随 deaths/DALYs 而异，应查看 CSV 原表，不建议跨结局直接平均或横向比较。

---

## 提交前必须完成的五项检查

1. **核实人口预测来源。** 补全 IHME 数据集名称、release、reference scenario、URL、下载日期；当前 R 对象自身不能证明来源。
2. **锁定最终运行环境。** 用同一组 R/BAPC/INLA 版本重跑主预测和验证，并用该次 `sessionInfo()` 更新手稿。
3. **删除代码的 silent fallback。** 不允许模型失败后从 period RW1 未记录地切换为默认 period RW2。
4. **更正 Figure 5 总数插图。** `agestd.proj()` 不是 crude total；如果不做联合后验聚合，就删除插图。
5. **统一不确定性术语。** BAPC 预测部分使用 “posterior predictive interval”，不要使用 frequentist “confidence interval”。

## 方法参考文献（建议加入手稿）

1. Riebler A, Held L. Projecting the future burden of cancer: Bayesian age–period–cohort analysis with integrated nested Laplace approximations. *Biometrical Journal*. 2017;59(3):531–549. doi:10.1002/bimj.201500263.
2. Rue H, Martino S, Chopin N. Approximate Bayesian inference for latent Gaussian models by using integrated nested Laplace approximations. *Journal of the Royal Statistical Society: Series B*. 2009;71(2):319–392. doi:10.1111/j.1467-9868.2008.00700.x.
3. INLA documentation. Gamma and log-Gamma prior: `https://inla.r-inla-download.org/r-inla.org/doc/prior/prior-loggamma.pdf`.
4. **Population citation pending author verification:** Vollset SE, Goren E, Yuan C-W, et al. Fertility, mortality, migration, and population scenarios for 195 countries and territories from 2017 to 2100: a forecasting analysis for the Global Burden of Disease Study. *Lancet*. 2020;396:1285–1306. doi:10.1016/S0140-6736(20)30677-2.

## 本次生成的文件

- `reviewer_response_BAPC.md`：本回复和逐段修改建议。
- `validate_bapc_model.R`：完整时间外验证脚本；不含静默模型回退。
- `bapc_temporal_validation_predictions.csv`：570 个年龄–年份留出单元的观测值、预测均值、SD、80%/95%区间及误差。
- `bapc_temporal_validation_year_totals.csv`：用于验证图的逐年总体观测/预测总和。
- `Table_BAPC_temporal_validation.csv`：按病因和结局汇总的验证指标。
- `Table_BAPC_model_specification.csv`：模型、先验、人口、INLA 与软件设定清单。
- `Figure_BAPC_temporal_validation.png/.pdf`：时间外验证图。
- `BAPC_validation_sessionInfo.txt`：复现环境记录。
