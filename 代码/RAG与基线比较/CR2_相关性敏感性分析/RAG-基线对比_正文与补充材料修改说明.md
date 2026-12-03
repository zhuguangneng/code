# RAG–基线对比：CR2与相关性敏感性分析修改说明

本次新生成的两张修改图均已按600 dpi输出：ρ敏感性图为4800×3600像素，CR2留一法图为5400×3600像素。R代码中的导出参数也已固定为600 dpi，后续重跑不会恢复为300 dpi。

## 一、这次重分析解决了什么问题

最新的“轨道D.xlsx”共包含7项研究、45个RAG–基线比较。多个比较来自同一研究，且经常使用相同病例、相同基础模型或共享基础模型计数，因此45个效应量不能被视为45项相互独立的研究。

本次分析作出四项修正：

1. 每一行被赋予唯一的`comparison_id`，避免旧代码以`Study + Model`构造ID时，将Song 2025中同一基础模型对应的不同RAG方案错误地识别成同一个比较。
2. 保留三水平随机效应模型，但主要统计推断改为按研究聚类的CR2稳健方差，并使用Satterthwaite小样本自由度。
3. 在研究内分别假定ρ=0、0.25、0.50、0.75，构造`Cov(y_i,y_j)=ρ√(v_i v_j)`的抽样协方差矩阵，重新运行总体、污染风险亚组和亚组差异模型。
4. 留一法也改为每次删除整项研究及其全部比较后重新拟合，并使用研究层面的CR2推断。

由于原始研究没有报告病例级配对一致性数据（RAG和基线均正确、仅RAG正确、仅基线正确、均错误），本分析仍然只能根据边际总数重建边际OR，不能计算基于不一致病例数的配对OR。ρ敏感性分析用于评估同一研究内多个效应量之间的相关性，不能恢复缺失的单个RAG–基线比较内部的病例级配对协方差。

## 二、更新后的主要结果

### 1. 总体RAG–基线比较

- 普通三水平模型：OR=2.268，95% CI 0.929–5.540，p=0.0722。
- 研究层面CR2：OR=2.268，95% CI 0.730–7.051，t=1.79，Satterthwaite df=5.72，p=0.1264。
- 异质性：Q=414.24，df=44，p<0.001；总I²=96.4%。

因此，点估计方向仍然有利于RAG，但没有证据证明RAG显著优于基线模型。

### 2. ρ相关性敏感性分析

| ρ | 总体OR（CR2 95% CI） | p值 |
|---:|---:|---:|
| 0 | 2.268（0.730–7.051） | 0.1264 |
| 0.25 | 2.104（0.766–5.780） | 0.1199 |
| 0.50 | 1.924（0.810–4.571） | 0.1101 |
| 0.75 | 1.721（0.843–3.516） | 0.1025 |

四种ρ假设下的置信区间均跨越1，统计结论没有改变。随着假定相关性增加，点估计逐渐接近1，但并未达到统计学显著性。

### 3. 污染风险亚组

- 低风险：4项研究、24个比较；CR2 OR=3.292，95% CI 0.347–31.194，p=0.1894。
- 高风险：5项研究、21个比较；CR2 OR=1.599，95% CI 0.522–4.896，p=0.2961。
- 联合调节变量模型中的亚组差异：CR2 p=0.2435。

旧分析中的亚组差异检验非常显著，但该结果未考虑一个研究内多个效应量的相关性。普通模型中的亚组差异仍显著（p=0.00018），而研究层面CR2校正后变为p=0.2435。因此不能再写“亚组间存在极显著差异，不建议合并全部数据”，也不能根据污染风险亚组差异作确定性解释。亚组结果只能作为探索性结果。

### 4. 留一法

CR2留一法的合并OR范围为1.645–2.714。排除任一研究后，95% CI均跨越1，p值均大于0.10：

- 排除Hewitt 2024：OR=1.645，95% CI 0.695–3.898，p=0.1725。
- 排除Song 2025：OR=2.053，95% CI 0.560–7.525，p=0.2135。
- 排除Young 2025：OR=2.679，95% CI 0.753–9.532，p=0.1016。

因此，应删除“排除Hewitt后95% CI不再跨1”以及“总体结果由Hewitt单项研究驱动至显著”的表述。Hewitt包含极端单项效应，确实影响点估计大小，但在CR2框架下没有改变“不显著”的总体结论。

### 5. 小样本效应/发表偏倚

旧Egger检验将45个相关比较近似当作独立效应，得到p<0.001。重新使用研究聚类CR2后，标准误回归斜率检验p=0.1164，Satterthwaite df仅为2.00。由于只有7个独立研究，少于通常建议进行漏斗图不对称检验的10项研究，因此不应再声称“存在显著发表偏倚”。最稳妥做法是删除确定性发表偏倚结论，并写明研究数量不足，无法可靠评估小样本效应。

## 三、正文逐处修改

以下位置依据当前`Manuscript.docx`中的现有文字定位。

### 位置1：Abstract—Results，最后一句

原文：

> In exploratory analysis, RAG-enhanced models did not significantly outperform base models; estimates were limited by substantial heterogeneity and publication bias.

建议替换为：

> In the exploratory RAG–baseline analysis, the point estimate favored RAG, but the study-level CR2 result was not statistically significant (OR = 2.268; CR2 95% CI, 0.730–7.051; p = 0.1264). This conclusion was unchanged across assumed within-study correlations of ρ = 0–0.75.

修改原因：更新合并效应与CR2置信区间；删除未经稳健分析支持的“publication bias”结论；在摘要中直接回应相关性敏感性分析。

### 位置2：正文前部“Process and Key Results”段落

原文相关句：

> No significant RAG–baseline difference (p = 0.051); heterogeneity extreme (I² = 94.6%, p < 0.001), publication bias significant (p < 0.001).

建议替换为：

> In the exploratory RAG–baseline comparison, the conventional three-level estimate was not statistically significant (OR = 2.268; 95% CI, 0.929–5.540; p = 0.0722). Study-level CR2 inference was more conservative (OR = 2.268; 95% CI, 0.730–7.051; p = 0.1264), and the conclusion remained unchanged across ρ = 0–0.75. Heterogeneity was substantial (total I² = 96.4%). Because only seven independent studies were available, small-study effects could not be assessed reliably.

修改原因：p=0.051、I²=94.6%及发表偏倚p<0.001均来自旧模型；新结果应以CR2为主要推断。

### 位置3：Methods—Statistical Analysis中的“Exploratory analysis”段落

建议将当前RAG方法段整体替换为：

> Exploratory RAG–baseline analysis: For each RAG-enhanced model and its corresponding baseline model, we extracted the numbers of correct Top-1 diagnoses and the total number of evaluated cases. The RAG-enhanced and baseline models were generally evaluated on the same cases; however, case-level concordance data identifying cases correctly diagnosed by both, either, or neither model were unavailable. Paired odds ratios based on discordant outcomes could therefore not be calculated. We reconstructed marginal odds ratios from the reported marginal totals, defining ORs greater than 1 as favoring RAG and ORs less than 1 as favoring the baseline model. A continuity correction of 0.5 was applied to all four cells before calculating the log OR and its sampling variance. Each RAG–baseline comparison was assigned a unique comparison identifier, and marginal log ORs were synthesized using a three-level random-effects model with random intercepts at the study and comparison levels and REML estimation. Because multiple comparisons within the same study frequently involved the same cases or shared a baseline arm, statistical inference was based primarily on CR2 cluster-robust variance estimation at the study level with Satterthwaite small-sample degrees of freedom. Conventional model-based estimates were retained for comparison. To assess sensitivity to unobserved within-study sampling dependence, we assumed equicorrelations of ρ = 0, 0.25, 0.50, and 0.75 among effect sizes within each study, using Cov(y_i,y_j) = ρ√(v_i v_j), and refitted the overall, contamination-risk subgroup, and subgroup-moderator models at each value of ρ. Leave-one-study-out analyses removed each study and all of its comparisons before refitting the CR2 model. Because fewer than 10 independent studies contributed to this analysis, tests of funnel-plot asymmetry were considered unreliable and were not used to infer publication bias.

修改原因：明确回答审稿人提出的四个问题：是否为病例级配对结局、为何只能使用边际OR、如何处理共享病例/共享基线产生的依赖、如何检验不同相关性假设。

### 位置4：Results—Exploratory analysis，RAG总体结果段

原文起始：

> Seven studies (45 RAG-versus-baseline comparison pairs)... The pooled OR was 2.172... p = 0.051... I² = 94.6%... Egger's regression... p < 0.001.

建议整段替换为：

> Seven studies contributed 45 RAG–baseline comparison pairs. The conventional three-level random-effects model yielded an OR of 2.268 (95% CI, 0.929–5.540; z = 1.80; p = 0.0722). Study-level CR2 inference yielded the same point estimate but a wider confidence interval (OR = 2.268; CR2 95% CI, 0.730–7.051; t = 1.79; df = 5.72; p = 0.1264). Thus, although the point estimate favored RAG, no statistically significant improvement over baseline models was detected. Heterogeneity was substantial (Q = 414.24; df = 44; p < 0.001; total I² = 96.4%). Across assumed within-study correlations of ρ = 0, 0.25, 0.50, and 0.75, the pooled OR ranged from 1.721 to 2.268, and all CR2 confidence intervals included 1. The low-risk subgroup included four studies and 24 comparisons (CR2 OR = 3.292; 95% CI, 0.347–31.194; p = 0.1894), whereas the high-risk subgroup included five studies and 21 comparisons (CR2 OR = 1.599; 95% CI, 0.522–4.896; p = 0.2961). The CR2 subgroup-difference test was not statistically significant (p = 0.2435); therefore, the apparent difference by contamination-risk category should be considered exploratory.

修改原因：统一报告普通模型和CR2，但以CR2决定显著性；纠正低风险/高风险的研究数和比较数；删除旧的极显著亚组差异结论。

### 位置5：Results—RAG留一法段落

原文起始：

> Leave-one-out sensitivity analysis showed that... pooled OR ranged from 1.634... to 2.580... exclusion of Hewitt... 95% CI: 1.008–2.649...

建议整段替换为：

> In the study-level CR2 leave-one-study-out analysis, pooled ORs ranged from 1.645 to 2.714. All 95% confidence intervals included 1, and none of the refitted models was statistically significant. Excluding Hewitt et al. yielded an OR of 1.645 (95% CI, 0.695–3.898; p = 0.1725), whereas excluding Song et al. yielded an OR of 2.053 (95% CI, 0.560–7.525; p = 0.2135). Although the extreme model-specific effect in Hewitt et al. influenced the magnitude of the pooled estimate, exclusion of that study did not change the inference after accounting for study-level dependence.

修改原因：旧留一法使用普通模型置信区间；稳健留一法表明所有置信区间均跨1。

### 位置6：Limitations—异质性段落

原文相关句：

> The overall I² was 95.0% for the LLM–clinician comparison and 94.6% for the RAG exploratory analysis.

建议将RAG数值改为：

> The overall I² was 95.0% for the LLM–clinician comparison and 96.4% for the RAG exploratory analysis.

并在该段末尾增加：

> For the RAG–baseline comparisons, paired case-level concordance data were unavailable, so the analysis relied on marginal odds ratios reconstructed from marginal totals. Study-level CR2 inference and sensitivity analyses across plausible within-study correlations addressed dependence among multiple effect sizes but could not recover the unreported covariance within each paired RAG–baseline comparison. Moreover, only seven independent studies contributed to this exploratory analysis, resulting in limited Satterthwaite degrees of freedom and wide confidence intervals.

修改原因：更新I²，并明确ρ敏感性分析不能替代缺失的病例级配对数据。

### 位置7：Limitations—“Presence of Publication Bias”段落

原文：

> Egger's test for the RAG comparison also indicated significant publication bias (P < 0.001)...

建议删除整段，或替换为：

> Small-study effects could not be assessed reliably for the RAG analysis because only seven independent studies were available. Although a conventional effect-size-level regression suggested funnel-plot asymmetry, this result did not remain statistically significant after study-level CR2 correction (p = 0.1164; df = 2.00) and was not used as evidence of publication bias.

修改原因：45个相关效应量不是45项独立研究；普通Egger检验严重低估标准误。

### 位置8：Discussion—“A Cautious Re-evaluation of the RAG Effect”段落

该段中以下内容必须删除或改写：

- “overall pooled effect... P = 0.051”；
- “excluding Hewitt... 1.008–2.649”；
- “Egger's regression... P < 0.001”；
- “largest numerical effect observed in the low-risk subgroup”作为确定性亚组解释；
- “effect sizes... dominated by a single study”作为统计推断。

建议用以下段落替换该段的前半部分：

> In this exploratory analysis, the pooled point estimate favored RAG-enhanced models, but the association was not statistically significant after accounting for dependence among multiple comparisons from the same study (CR2 OR = 2.268; 95% CI, 0.730–7.051; p = 0.1264). The conclusion was unchanged under assumed within-study correlations ranging from ρ = 0 to 0.75. Neither contamination-risk subgroup showed a statistically significant RAG advantage, and the CR2 test did not support a difference between the low- and high-risk subgroups. Study-level leave-one-out analyses also produced confidence intervals that included the null after every exclusion. These results indicate that the direction of the available evidence is compatible with a potential RAG benefit, but the magnitude is highly uncertain because only seven studies were available, heterogeneity was substantial, and paired case-level outcome data were not reported.

随后可以保留与Liu等人总体医学RAG Meta分析的比较，但把本研究点估计更新为2.27，并避免写成“真实优势”或“被单项研究驱动”。段落结尾可保留“no definitive conclusion”“clinical application should remain experimental”等谨慎结论。

## 四、补充材料修改

### 1. Supplementary Table 9：原始RAG与基线计数

应以最新“轨道D.xlsx”为准至少修改以下三处：

| 研究/模型 | 当前补充表 | 最新数据，应改为 |
|---|---:|---:|
| Zelin 2024, GPT-3.5基线 | 9/30 | 11/30 |
| Zelin 2024, RareDxGPT/RAG | 30/30 | 12/30 |
| Wang 2026, Llama 3.3–70B-Instruct第一组RAG | 179/845 | 197/845 |

同时检查Wang 2026第三个数据集总例数：RAG明细表使用868，而研究特征表中出现848，两个位置必须与原始研究及最终分析文件统一。

### 2. Supplementary Table 15：RAG Meta分析结果表

旧表中的`Main analysis OR=2.172`、风险亚组计数、`Publication bias: p<0.001`以及`QM=82.31`均应删除。建议表头改为：

`Analysis | Studies | Comparisons | Conventional OR (95% CI) | Conventional p | CR2 OR (95% CI) | CR2 t | Satterthwaite df | CR2 p`

建议填入：

| Analysis | Studies | Comparisons | Conventional estimate | p | CR2 estimate | t | df | p |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Overall RAG vs baseline | 7 | 45 | 2.268 (0.929–5.540) | 0.0722 | 2.268 (0.730–7.051) | 1.79 | 5.72 | 0.1264 |
| Low-risk subgroup | 4 | 24 | 3.292 (0.851–12.742) | 0.0844 | 3.292 (0.347–31.194) | 1.70 | 2.97 | 0.1894 |
| High-risk subgroup | 5 | 21 | 1.599 (0.775–3.300) | 0.2040 | 1.599 (0.522–4.896) | 1.22 | 3.57 | 0.2961 |
| High-risk vs low-risk moderator contrast | 7 | 45 | Ratio of ORs 2.072 (1.416–3.032) | 0.00018 | Ratio of ORs 2.072 (0.073–58.496) | 2.32 | 1.08 | 0.2435 |

说明：亚组差异的比值来自包含风险调节变量的联合模型，不应通过两个分别拟合的亚组合并OR直接相除。该行最重要的信息是CR2 p=0.2435，表明稳健分析不支持亚组差异。

### 3. 新增ρ敏感性分析表

可在Supplementary Table 15下增加Panel B，直接使用`rag_reporting_table.csv`中的16行结果。至少应报告总体四行结果；若篇幅允许，同时报告低风险、高风险和风险亚组差异。

表下注释建议写为：

> Within each study, off-diagonal sampling covariances were specified as Cov(y_i,y_j)=ρ√(v_i v_j), with between-study covariances fixed at zero. All confidence intervals and p values were based on study-level CR2 variance estimation with Satterthwaite small-sample degrees of freedom. These analyses assess sensitivity to assumed dependence among effect sizes and do not estimate the unreported case-level pairing correlation within individual RAG–baseline comparisons.

### 4. Supplementary Figure 14：留一法

用新生成的`rag_leave_one_study_out_CR2.png`替换旧图。

新图注建议为：

> Supplementary Figure 14. Study-level CR2 leave-one-study-out analysis of RAG-enhanced versus baseline LLMs. Each analysis excluded one study and all RAG–baseline comparisons contributed by that study before refitting the three-level random-effects model. Confidence intervals were calculated using CR2 variance estimation clustered by study with Satterthwaite small-sample degrees of freedom. All confidence intervals included the null value of 1.

### 5. 新增ρ敏感性分析图

可将`rag_rho_sensitivity_plot.png`作为新增补充图。图注建议为：

> Correlation sensitivity analysis for RAG-enhanced versus baseline LLMs. Points show pooled odds ratios and bars show study-level CR2 95% confidence intervals under assumed within-study correlations of ρ=0, 0.25, 0.50, and 0.75. The dashed horizontal line indicates OR=1. All overall and subgroup confidence intervals included the null value.

## 五、给Reviewer 1第3条的回复稿

> Thank you for highlighting that study-level random effects alone do not account for correlated sampling errors when multiple models are evaluated on the same cases or share a comparator. For the RAG–baseline analysis, the enhanced and baseline models were generally evaluated on the same cases, but the included reports did not provide case-level concordance counts identifying cases correctly diagnosed by both, either, or neither model. We therefore could not calculate paired odds ratios based on discordant outcomes and instead reconstructed marginal odds ratios from the reported marginal totals. We now state this explicitly in the Methods and acknowledge the resulting limitation.
>
> We revised the analysis in three ways. First, each RAG–baseline comparison was assigned a unique comparison identifier within study. Second, inference from the three-level random-effects model is now based primarily on CR2 cluster-robust variance estimation at the study level with Satterthwaite small-sample degrees of freedom. Third, because the true within-study sampling correlations were unavailable, we repeated the analysis assuming equicorrelations of ρ=0, 0.25, 0.50, and 0.75 among effect sizes within each study. The conventional model yielded an OR of 2.268 (95% CI, 0.929–5.540; p=0.0722), whereas study-level CR2 inference yielded an OR of 2.268 (95% CI, 0.730–7.051; p=0.1264). Across the four correlation assumptions, pooled ORs ranged from 1.721 to 2.268 and all CR2 confidence intervals included 1. We also repeated the leave-one-study-out analysis using CR2 inference; all confidence intervals included 1 after every exclusion. Accordingly, we revised the Abstract, Methods, Results, Discussion, and Supplementary Materials and no longer claim a statistically significant contamination-risk subgroup difference or significant publication bias in the RAG analysis.

## 六、最终应保留的结论

建议全文统一为：RAG的点估计方向有利，但现有7项研究不足以证明RAG显著提高罕见病Top-1诊断准确率；在不同研究内相关性假设下结论一致。由于异质性极高、研究聚类数少、病例级配对数据缺失，当前效应量大小高度不确定，RAG分析应明确标注为探索性分析。
