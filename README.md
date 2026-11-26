# Medical Cost Modeling in R

This project compares ordinary least squares (OLS) and a Gamma generalized linear model (GLM) for medical insurance charges. We fitted both models to the same 1,127 observations after screening. The Gamma model had lower AIC (20,947.42 vs. 21,267.11) and BIC (20,997.70 vs. 21,317.39).

## Data and screening

The [Medical Cost Personal Datasets](https://www.kaggle.com/datasets/mirichoi0218/insurance) dataset contains 1,338 complete records. The response is medical charges in USD. The predictors are age, BMI, number of children, sex, smoking status, and region. The reference levels are female, non-smoker, and southeast.

We calculated both screening rules on the complete sample and excluded observations flagged by either rule from the cleaned sample.

| Rule applied | Records retained |
| --- | ---: |
| Complete sample | 1,338 |
| Charge boxplot rule alone | 1,199 |
| OLS Cook’s distance rule alone | 1,251 |
| Both rules together | 1,127 |

- **Boxplot rule.** The whiskers extend to observed values within the fences $Q_1-1.5\,\mathrm{IQR}$ and $Q_3+1.5\,\mathrm{IQR}$, where $\mathrm{IQR}=Q_3-Q_1$.
- **Cook’s distance.** For OLS, $D_i=\frac{e_i^2}{p\hat{\sigma}^2}\frac{h_{ii}}{(1-h_{ii})^2}$, where $e_i$ is the residual, $h_{ii}$ is leverage, and $p$ counts fitted regression coefficients. The screening cutoff is $4/n$. It is a diagnostic heuristic.

The adjusted $R^2$ rose from **0.7494** to **0.7880** and the residual standard error fell from **$6,062.10** to **$3,015.36** after screening. Removing 211 records changes the sample and can remove valid high-cost cases. These in-sample changes cannot establish an improvement on new data.

## Multiple linear regression

OLS models the conditional mean with a linear predictor and estimates coefficients by minimizing the residual sum of squares.

$$
y=X\beta+\varepsilon,\qquad
\hat{\beta}=\arg\min_{\beta}\lVert y-X\beta\rVert^2=(X^\top X)^{-1}X^\top y
$$

The closed form assumes full column rank. The usual model assumes zero conditional mean errors and independent observations. Classical standard errors and reference tests use constant error variance, and Gaussian errors give exact finite-sample reference distributions. The fitted response is on the original USD scale, so a coefficient is an additive change in estimated mean charges, holding the other predictors fixed.

### Coefficients and significance

| Predictor | OLS coefficient or contrast | p-value |
| --- | ---: | ---: |
| Age, per year | +$243.57 | < 2 × 10⁻¹⁶ |
| BMI, per unit | +$84.03 | 2.97 × 10⁻⁷ |
| Children, per child | +$367.73 | 9.95 × 10⁻⁷ |
| Smoker vs. non-smoker | +$16,263.71 | < 2 × 10⁻¹⁶ |
| Male vs. female | −$341.27 | 0.0581 |
| Northeast vs. southeast | +$1,002.65 | 0.000146 |
| Northwest vs. southeast | +$404.39 | 0.1208 |
| Southwest vs. southeast | −$14.21 | 0.9559 |

The usual coefficient test uses $t_j=\hat{\beta}_j/\operatorname{SE}(\hat{\beta}_j)$ under $H_0:\beta_j=0$. The adjusted $R^2$ is $1-(1-R^2)(n-1)/(n-p)$, where $R^2=1-\mathrm{RSS}/\mathrm{TSS}$. Interpret the reported OLS p-values alongside the residual diagnostics below.

### Selection, collinearity, and nested ANOVA

- **Forward selection** adds variables to an intercept-only model. **Bidirectional stepwise selection** can add or remove terms. Both used AIC and retained the same six predictors (AIC **21,267.11**). AIC balances fit and complexity, so it can retain a term whose individual p-value exceeds 0.05.
- **Collinearity.** For a single predictor, $\mathrm{VIF}_j=1/(1-R_j^2)$, where $R_j^2$ comes from regressing that predictor on the remaining predictors. The script uses the generalized VIF (GVIF) for multi-column factors and reports $\mathrm{GVIF}^{1/(2\,df)}$. The adjusted values ranged from **1.002 to 1.073**.
- **Standardized coefficients.** Rescaling each coefficient by $s_{x_j}/s_y$ puts changes on a common standard-deviation scale. Smoking (**0.752**) and age (**0.523**) had the largest absolute standardized coefficients.
- **Nested ANOVA.** For reduced model $R$ and full model $F$, the statistic is $F=\frac{(\mathrm{RSS}_R-\mathrm{RSS}_F)/(p_F-p_R)}{\mathrm{RSS}_F/(n-p_F)}$. The global test of all eight slope coefficients gave $F(8,1118)=524.19$, p < 2.2 × 10⁻¹⁶. In the separate sequential analysis, smoking improved fit (F = 1,088.81, p < 2 × 10⁻¹⁶). Adding sex after smoking gave F = 2.51 and p = 0.1133. This is a different comparison from the sex coefficient test in the full OLS model.

### Residual diagnostics and log transformation

| Diagnostic | Result | Interpretation |
| --- | --- | --- |
| Shapiro–Wilk on OLS residuals | W = 0.5347, p < 2.2 × 10⁻¹⁶ | Residuals depart from normality |
| Shapiro–Wilk after fitting log(charges) | W = 0.7577, p < 2.2 × 10⁻¹⁶ | The statistic moves closer to 1, but the test still rejects normality |
| Studentized Breusch–Pagan on OLS residuals | χ²(8) = 80.36, p = 4.14 × 10⁻¹⁴ | Evidence of nonconstant error variance |

Residual-versus-fitted plots help inspect mean and variance patterns, while Q–Q plots show departures from normality. The studentized Breusch–Pagan statistic is $nR^2_{\mathrm{aux}}$, where the auxiliary regression models squared OLS residuals using the original predictors.

## Gamma GLM with a log link

The Gamma model uses positive charges as the response and allows variance to grow with the mean. With $\mu_i=\mathbb{E}[Y_i\mid x_i]$ and dispersion $\phi$,

$$
\log(\mu_i)=x_i^\top\beta,\qquad
\mu_i=\exp(x_i^\top\beta),\qquad
\operatorname{Var}(Y_i\mid x_i)=\phi\mu_i^2.
$$

The log link acts on the conditional mean. Exponentiating a coefficient gives a ratio of expected charges, holding the other predictors fixed. A ratio of 1.036 corresponds to an estimated 3.6% increase per unit.

| Predictor | Expected charge ratio | Estimated association | p-value |
| --- | ---: | --- | ---: |
| Smoking, yes vs. no | 4.580 | 4.58 times the expected charge | < 2 × 10⁻¹⁶ |
| Age, per year | 1.036 | +3.63% | < 2 × 10⁻¹⁶ |
| BMI, per unit | 1.012 | +1.25% | 4.32 × 10⁻⁶ |
| Children, per child | 1.098 | +9.77% | 7.97 × 10⁻¹⁴ |
| Male vs. female | 0.931 | −6.85% | 0.0169 |
| Northeast vs. southeast | 1.204 | +20.39% | 2.05 × 10⁻⁵ |
| Northwest vs. southeast | 1.072 | +7.19% | 0.1064 |
| Southwest vs. southeast | 1.016 | +1.58% | 0.7110 |

The fit converged in seven Fisher scoring iterations. Null deviance was **598.08** and residual deviance was **152.98**, giving $1-D_{\mathrm{residual}}/D_{\mathrm{null}}=\mathbf{0.7442}$. This is the proportion of null deviance explained. The deviance-residual plots inspect the distribution and its relationship with fitted charges. **49 observations** exceeded the Gamma Cook’s distance cutoff of $4/1127$ (4.35%), and they were retained in the Gamma fit.

Nested likelihood-ratio comparisons use $\Lambda=2(\ell_{\mathrm{full}}-\ell_{\mathrm{reduced}})$ with an asymptotic chi-square reference distribution. The R output also shows the change in residual deviance.

| Term tested in the Gamma GLM | Reduced-model deviance | Full-model deviance | p-value |
| --- | ---: | ---: | ---: |
| Region, all levels jointly | 158.75 | 152.98 | 3.371 × 10⁻⁵ |
| Sex | 154.38 | 152.98 | 0.01699 |

Region contributed jointly even though its individual northwest and southwest contrasts were not significant at 5%.

## Model comparison

For maximized log-likelihood $\ell$ and $k$ estimated parameters, $\mathrm{AIC}=-2\ell+2k$ and $\mathrm{BIC}=-2\ell+k\log(n)$. Compare these criteria using the same observations on the same response scale. The log-transformed OLS fit above serves as a diagnostic and is excluded from this table.

| Model on the 1,127 retained records | Mean structure | AIC ↓ | BIC ↓ |
| --- | --- | ---: | ---: |
| Multiple linear regression | Additive on the USD scale | 21,267.11 | 21,317.39 |
| Gamma GLM with log link | Multiplicative on the USD scale | **20,947.42** | **20,997.70** |

The Gamma GLM reduced both criteria by **319.69**. It is the preferred fit under these criteria on the screened sample. The analysis estimates associations and reports in-sample fit. It does not estimate causal effects or held-out prediction error.

### Reproduced values and presentation differences

This README uses the results printed by the verified R script. The Gamma BIC recalculates to **20,997.70** (presentation: 20,987.70). The script’s OLS heteroscedasticity p-value comes from the studentized Breusch–Pagan calculation shown above (presentation: 3.14 × 10⁻⁷). The Gamma coefficient table uses southeast as the regional reference and reports the estimates from that fit.

## Run the analysis

Download **insurance.csv** from [Kaggle](https://www.kaggle.com/datasets/mirichoi0218/insurance) and place it alongside [medical_cost_modeling.R](medical_cost_modeling.R). Run this command from the repository root.

~~~bash
Rscript medical_cost_modeling.R
~~~

Alternatively, open a Kaggle notebook with language set to R, attach the dataset as an input, and run the contents of the script in a cell. The script locates the attached CSV automatically if it is the only file named **insurance.csv** under the Kaggle input directory. The analysis uses base R functions and requires no additional packages.
