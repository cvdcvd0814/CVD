# Reviewer response and manuscript revisions: decomposition analysis

## Reviewer comment

> “Recalculation and clearer documentation of the decomposition analysis, including the equations, component definitions, sign interpretation, and consistency between the Results and Discussion.”

## Point-by-point response to the reviewer

**Response:** We thank the reviewer for this important comment. We have comprehensively recalculated and redocumented the decomposition analysis. The revisions are summarized point by point below.

1. **Recalculation and quality control.** We recalculated all eight cause–outcome combinations using the GBD 2023 age-specific rates and the corresponding China population estimates for 1990 and 2023. During this audit, we identified that the original implementation did not explicitly align the age-specific vectors by age identifier before cross-year vector operations. Because the source-file row order differed between 1990 and 2023 for several cause–outcome combinations, this affected the decomposition estimates for cardiovascular disease DALYs, ischemic heart disease deaths, and stroke deaths. We corrected the analysis by matching records on location, sex, year, and `age_id`, confirming identical age sets across years, and sorting by `age_id` before calculation. We also added an additivity check. After correction, reconstructed counts agreed with the downloaded all-age GBD estimates to within one death or DALY (maximum absolute difference, 0.63), and the sum of the aging, population-growth, and epidemiological-change components equaled the observed change for every analysis (maximum absolute residual, $3.5\times10^{-10}$). The corrected estimates are reported in the revised Results, Figure 4, and a new supplementary table.

2. **Equations and analytical framework.** We have added the full three-factor symmetric decomposition equations to the Statistical Analysis subsection. The total change in burden is expressed as the additive sum of contributions from population aging, population growth, and epidemiological change. The symmetric formulation averages the marginal contribution of each factor across all six possible orders in which the three factors can change, thereby avoiding dependence on an arbitrary decomposition order.

3. **Component definitions and sign interpretation.** We now define population aging as the contribution from changes in the age distribution while holding total population size and age-specific rates constant; population growth as the contribution from changes in total population size while holding the age distribution and age-specific rates constant; and epidemiological change as the contribution from changes in age-specific death or DALY rates after accounting for both demographic components. A positive component increases the 2023 burden relative to 1990, whereas a negative component offsets or reduces the burden. Percentage contributions were calculated as the absolute component divided by the net 1990–2023 change. Therefore, when components act in opposite directions, an individual percentage may exceed 100% or be negative; the three percentages sum to 100% apart from rounding.

4. **Consistency between Results and Discussion.** We have replaced the previous decomposition Results and the corresponding Discussion paragraphs. The corrected analysis shows a consistent pattern across all eight analyses: population aging and population growth increased the absolute burden, whereas favorable epidemiological change reduced it. For overall cardiovascular diseases, aging contributed 53,318 additional deaths and 853,738 additional DALYs, population growth contributed 37,033 deaths and 752,986 DALYs, and epidemiological change offset 41,594 deaths and 902,907 DALYs. We removed the previous statements that population aging was protective for ischemic heart disease deaths or that epidemiological change drove an increase in ischemic heart disease deaths. The revised Discussion now interprets demographic pressure and epidemiological improvement consistently with the recalculated estimates.

The relevant changes have been made in the **Methods—Statistical Analysis**, **Results—Demographic and Epidemiological Drivers**, **Discussion—The Dual Burden**, **Figure 4**, and **Figure 4 legend**, with the complete numerical results provided in a new supplementary table.

---

## Corrected decomposition results

Absolute contributions are expressed as numbers of deaths or DALYs. Percentages are the component divided by the net change, not the component divided by the 1990 burden.

| Cause | Measure | Net change | Aging, n (%) | Population growth, n (%) | Epidemiological change, n (%) |
|---|---:|---:|---:|---:|---:|
| Cardiovascular diseases | Deaths | 48,757.15 | 53,317.88 (109.35%) | 37,033.26 (75.95%) | −41,593.99 (−85.31%) |
| Cardiovascular diseases | DALYs | 703,816.95 | 853,738.03 (121.30%) | 752,986.15 (106.99%) | −902,907.22 (−128.29%) |
| Ischemic heart disease | Deaths | 43,561.68 | 31,237.44 (71.71%) | 18,650.59 (42.81%) | −6,326.36 (−14.52%) |
| Ischemic heart disease | DALYs | 556,178.59 | 412,634.51 (74.19%) | 300,340.22 (54.00%) | −156,796.15 (−28.19%) |
| Stroke | Deaths | 5,164.29 | 22,054.14 (427.05%) | 18,366.05 (355.64%) | −35,255.90 (−682.69%) |
| Stroke | DALYs | 143,583.73 | 438,401.07 (305.33%) | 450,607.14 (313.83%) | −745,424.48 (−519.16%) |
| Lower extremity peripheral arterial disease | Deaths | 31.18 | 17.50 (56.13%) | 25.48 (81.71%) | −11.80 (−37.84%) |
| Lower extremity peripheral arterial disease | DALYs | 4,054.63 | 1,598.35 (39.42%) | 3,146.75 (77.61%) | −690.46 (−17.03%) |

### Interpretation of percentages exceeding 100%

For stroke deaths, for example, aging (+22,054) and population growth (+18,366) together would have increased deaths by approximately 40,420, but epidemiological change reduced deaths by approximately 35,256. The observed net increase was consequently only 5,164. Dividing the opposing components by this comparatively small net change produces positive percentages above 100% and a large negative percentage. These values are mathematically valid and should not be interpreted as mutually exclusive shares of the 2023 burden.

---

## Exact manuscript modifications

### 1. Methods—replace or expand the decomposition paragraph in “Statistical Analysis”

Use the following text after the Joinpoint paragraph and before the BAPC paragraph.

> **Decomposition analysis**
>
> We used a symmetric three-factor decomposition to quantify the contributions of population aging, population growth, and epidemiological change to changes in low physical activity-attributable deaths and DALYs between 1990 and 2023. Separate decompositions were performed for cardiovascular diseases, ischemic heart disease, stroke, and lower extremity peripheral arterial disease. Analyses used both sexes combined and age-specific rates rather than all-age or age-standardized rates. Records were matched by location, sex, year, and age group and were explicitly ordered by age identifier before calculation. The included ages were 25–29 years through 95+ years for cardiovascular diseases, ischemic heart disease, and stroke, and 40–44 years through 95+ years for lower extremity peripheral arterial disease because no attributable burden was reported for younger age groups.
>
> Let $s_{a,t}$ denote the proportion of the included population in age group $a$ in year $t$, $N_t$ the total population across the included age groups, and $r_{a,t}$ the age-specific death or DALY rate per 100,000 population. The reconstructed burden count under a specified combination of age structure, population size, and age-specific rates was
>
> \[
> B(\mathbf{s},N,\mathbf{r})=\sum_{a=1}^{A}\frac{s_aNr_a}{100{,}000}.
> \tag{4}
> \]
>
> With $t=0$ representing 1990 and $t=1$ representing 2023, the observed change was
>
> \[
> \Delta B=B(\mathbf{s}_1,N_1,\mathbf{r}_1)-B(\mathbf{s}_0,N_0,\mathbf{r}_0)
> =C_A+C_P+C_E,
> \tag{5}
> \]
>
> where $C_A$, $C_P$, and $C_E$ denote the contributions of population aging, population growth, and epidemiological change, respectively. We used the symmetric Das Gupta/Shapley formulation, which averages each factor's marginal contribution over all six possible orders of the three factors. Defining $F_{ijk}=B(\mathbf{s}_i,N_j,\mathbf{r}_k)$, the components were calculated as
>
> \[
> C_A=\frac{(F_{100}-F_{000})+(F_{111}-F_{011})}{3}
> +\frac{(F_{101}-F_{001})+(F_{110}-F_{010})}{6},
> \tag{6}
> \]
>
> \[
> C_P=\frac{(F_{010}-F_{000})+(F_{111}-F_{101})}{3}
> +\frac{(F_{011}-F_{001})+(F_{110}-F_{100})}{6},
> \tag{7}
> \]
>
> \[
> C_E=\frac{(F_{001}-F_{000})+(F_{111}-F_{110})}{3}
> +\frac{(F_{011}-F_{010})+(F_{101}-F_{100})}{6}.
> \tag{8}
> \]
>
> Population aging therefore represents the effect of changing age composition while averaging over the population-size and age-specific-rate conditions; population growth represents the effect of changing total population size; and epidemiological change represents the effect of changing age-specific rates after accounting for demographic change. Percentage contributions were calculated as $100\times C_j/\Delta B$. A positive component indicates an increase in burden between 1990 and 2023, and a negative component indicates an offsetting reduction. When components act in opposite directions, percentages may exceed 100% or be negative, although the three components sum to the observed change and their percentages sum to 100% apart from rounding. We verified identical age sets across years, unique year–age records, complete population matching, and numerical additivity for every decomposition.

### 2. Results—replace the entire current subsection “3. Demographic and Epidemiological Drivers of the Observed Trends”

> **3. Demographic and Epidemiological Drivers of the Observed Trends**
>
> The recalculated decomposition analysis showed that demographic forces increased the absolute burden, whereas favorable epidemiological change partially offset these increases (Figure 4 and eTable X). Between 1990 and 2023, deaths from cardiovascular diseases attributable to low physical activity increased by 48,757. Population aging contributed 53,318 deaths (109.35% of the net change), and population growth contributed 37,033 deaths (75.95%), whereas epidemiological change offset 41,594 deaths (−85.31%). Cardiovascular disease DALYs increased by 703,817; population aging contributed 853,738 DALYs (121.30%), population growth contributed 752,986 DALYs (106.99%), and epidemiological change offset 902,907 DALYs (−128.29%).
>
> For ischemic heart disease, deaths increased by 43,562. Population aging contributed 31,237 deaths (71.71%), population growth contributed 18,651 deaths (42.81%), and epidemiological change offset 6,326 deaths (−14.52%). Ischemic heart disease DALYs increased by 556,179, with contributions of 412,635 from aging (74.19%), 300,340 from population growth (54.00%), and −156,796 from epidemiological change (−28.19%).
>
> Stroke showed the strongest offset from epidemiological improvement. Stroke deaths increased by only 5,164 because the increases associated with population aging (22,054; 427.05%) and population growth (18,366; 355.64%) were largely counterbalanced by epidemiological change (−35,256; −682.69%). Similarly, stroke DALYs increased by 143,584 despite positive contributions from aging (438,401; 305.33%) and population growth (450,607; 313.83%), because epidemiological change offset 745,424 DALYs (−519.16%). The percentages exceeded 100% in magnitude because large components acting in opposite directions produced comparatively small net changes.
>
> The absolute changes in lower extremity peripheral arterial disease were small. Deaths increased by 31, with contributions of 18 from aging, 25 from population growth, and −12 from epidemiological change. DALYs increased by 4,055, with corresponding contributions of 1,598, 3,147, and −690. Across all causes and both outcomes, aging and population growth increased the absolute burden, whereas epidemiological change reduced it.

### 3. Discussion—replace the first two paragraphs of “1. The Dual Burden: Demographic Forces and Epidemiological Progress”

> The most striking finding was the simultaneous increase in absolute deaths and DALYs and decline in age-standardized mortality and DALY rates. The recalculated decomposition clarifies this apparent paradox. For overall cardiovascular diseases, both population aging and population growth exerted substantial upward pressure on deaths and DALYs, whereas favorable changes in age-specific rates exerted a large offsetting effect. Thus, the rising absolute burden does not indicate deterioration in all underlying age-specific risks; rather, demographic expansion outweighed considerable epidemiological improvement.
>
> This pattern was consistent across the disease-specific analyses. For ischemic heart disease, population aging was the largest contributor to the increases in both deaths and DALYs, followed by population growth, while epidemiological change reduced rather than increased the burden. For stroke, reductions in age-specific rates produced an especially large protective contribution and offset most of the demographic increase, explaining why the net rise in stroke deaths was modest despite strong aging and population-growth effects. Lower extremity peripheral arterial disease showed the same directional pattern but much smaller absolute changes. Contribution percentages greater than 100% or below zero reflect opposing components relative to a smaller net change and should not be interpreted as proportions of the total burden. Collectively, these findings indicate that improvements in prevention and care have reduced age-specific burden, but the growing and aging population has more than offset these gains in absolute terms.

### 4. Discussion—delete the following interpretations from the current version

Remove or rewrite any statements asserting that:

- epidemiological change was a positive driver of the increase in ischemic heart disease deaths;
- population aging prevented ischemic heart disease deaths or had a protective effect;
- population aging reduced overall cardiovascular disease DALYs; or
- the sign of a percentage directly indicates the quality of the statistical model.

These statements arose from the age-ordering problem and are not supported by the corrected analysis.

### 5. Figure 4—replace the figure and legend

Use `Figure4_revised.png` or the vector `Figure4_revised.pdf` supplied with this response.

Recommended legend:

> **Figure 4. Decomposition of changes in deaths and DALYs attributable to low physical activity in China, 1990–2023.** Panels A–D show changes in deaths and panels a–d show changes in DALYs for cardiovascular diseases, ischemic heart disease, stroke, and lower extremity peripheral arterial disease, respectively. Bars show the additive contributions of population aging, population growth, and epidemiological change; black points show the observed net change between 1990 and 2023. Positive contributions indicate an increase in burden, whereas negative contributions indicate an offsetting reduction. The sum of the three components equals the observed net change. Analyses used both sexes combined and age-specific rates matched and ordered by age group. DALYs, disability-adjusted life years.

### 6. Add a supplementary table

Add the supplied recalculated table as **eTable X. Three-factor decomposition of changes in low physical activity-attributable cardiovascular burden in China, 1990–2023**. Include the following footnote:

> Values are absolute contributions, with percentages of the net 1990–2023 change in parentheses. Positive values indicate increases in burden and negative values indicate offsetting reductions. Because the components may operate in opposite directions, individual percentages may exceed 100% or be negative; the three percentages sum to 100% apart from rounding.

### 7. Abstract and Conclusion

The overall direction of the current Abstract and Conclusion is compatible with the corrected decomposition, but use **“favorable epidemiological changes”** rather than **“positive epidemiological changes”** to avoid confusing a beneficial change with a numerically positive decomposition component. A suitable sentence is:

> The increasing absolute burden was driven by population aging and population growth, which outweighed favorable epidemiological changes that reduced age-specific burden.

---

## Recalculation safeguards to retain in the final analysis code

1. Filter `location_name == "China"`, `sex_name == "Both"`, and `year %in% c(1990, 2023)`.
2. Use `metric_name == "Rate"` and exclude `All ages` and `Age-standardized` records.
3. Analyze one cause and one measure at a time.
4. Join population records using `location_id`, `sex_id`, `year`, and `age_id`.
5. Confirm one record per year–age combination and identical age sets in both years.
6. Explicitly sort each year by `age_id` before any vector multiplication.
7. Confirm that `aging + population growth + epidemiological change = 2023 count − 1990 count` within numerical tolerance.
8. Preserve the original raw CSV unchanged and save the processed results separately.

## Methodological references recommended for the manuscript

1. Das Gupta P. *Standardization and Decomposition of Rates: A User's Manual*. US Bureau of the Census; 1993. Report P23-186. https://www.census.gov/library/publications/1993/demo/p23-186.html
2. Cheng X, Yang Y, Schwebel DC, et al. Population ageing and mortality during 1990–2017: a global decomposition analysis. *PLoS Med*. 2020;17(6):e1003138. https://doi.org/10.1371/journal.pmed.1003138
3. Zhang J, Pan L, Guo Q, et al. The impact of global, regional, and national population ageing on disability-adjusted life years and deaths associated with diabetes during 1990–2019: a global decomposition analysis. *Diabetes Metab Syndr*. 2023;17(6):102791. https://doi.org/10.1016/j.dsx.2023.102791

## Generated files

- `decomposition_recalculated.csv`: full-precision recalculated values and validation fields.
- `Table_decomposition_recalculated.csv`: publication-oriented summary table.
- `Figure4_revised.png`: high-resolution raster figure.
- `Figure4_revised.pdf`: vector figure.
- `recalculate_decomposition.R`: reproducible filtering, decomposition, quality-control, and plotting code.
