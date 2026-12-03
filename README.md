# **Receptor-Occupancy Calibration, Shared-Matrix Concordance, and Ancestry-Specific HDL-TWAS Variation in Antipsychotic Metabolic-Risk Ranking**

Ngo Cheung, Hoi Ki Cheung, Yee Wah Yu, Yuen Ching Yolanda Tsang

## **Abstract**

**Antipsychotic-associated metabolic abnormalities vary between drugs, but the extent to which receptor priors and ancestry-specific transcriptome-wide association study (TWAS) results influence pharmacological rankings is unclear. We evaluated 51 human-use N05A antipsychotics using a bounded receptor-occupancy proxy based on binding affinity and estimated unbound peak concentration. Binding affinities, exposure inputs, and receptor weights were held constant within each scoring specification across five HDL cholesterol (HDL-C) TWAS strata based on Global Lipids Genetics Consortium data. We combined tissue-level p values within each stratum, compared drug scores with a coded clinical benchmark attributed to Pillinger et al., and tested sensitivity to receptor weighting, affinity aggregation, gene ablation, and TWAS scaling.**

**In the European HDL-C analysis, Spearman correlations with coded HDL-C reduction were 0.827 for weighted occupancy, 0.875 for median-affinity weighted occupancy, and 0.478 for the legacy affinity–dose model. Discrepancies between the coded values and published network meta-analysis estimates preclude interpreting these correlations as external validation. The partial weighted–uniform rank correlation after conditioning on occupancy-only ranks was −0.0147. Top-10 sets were identical across strata at the tested TWAS scaling values of 0, 0.045, and 0.100. At 0.250, mean Jaccard overlap fell to 0.867 and HDL-C concordance to 0.777. HRH1 and HTR2A exceeded the random-perturbation benchmark in single-gene ablations (empirical p \= 0.001 and 0.026, respectively). In the exploratory cross-ancestry TWAS screen, HTR2B had a positive selected Z score in all five strata (combined Z \= 3.612; BH q \= 0.00303; I² \= 0.0%), whereas ADRB1 showed substantial dispersion (I² \= 96.1%).**

**The shared occupancy matrix largely accounted for agreement between scoring modes. Receptor ablations and TWAS screens identified model sensitivities and candidates for follow-up, not causal mechanisms or validated clinical risk rankings.**

**Keywords:** antipsychotic metabolic risk; **receptor occupancy; receptor priors; HDL cholesterol; transcriptome-wide association study; ancestry-specific analysis; clinical concordance**

## **1\. Introduction**

Antipsychotic medications are essential treatments for schizophrenia and other severe psychiatric disorders, but their use is associated with clinically important metabolic complications. These include weight gain, increased adiposity, dyslipidemia, impaired glucose regulation, obesity, metabolic syndrome, and elevated cardiovascular risk. The clinical importance of these adverse effects is amplified by the fact that people with severe mental illness already experience increased cardiometabolic morbidity and mortality \[1–3\].

The magnitude of metabolic liability is not uniform across the antipsychotic class. **Clozapine and olanzapine are generally placed toward the less favourable end of the metabolic spectrum, whereas ziprasidone, aripiprazole, and lurasidone tend to show smaller average changes for several outcomes. These comparisons depend on the endpoint, treatment duration, population, and uncertainty surrounding the drug-specific estimates \[1,2\]. A computational ranking can therefore be compared with clinical evidence, but concordance for one endpoint does not establish a general hierarchy of metabolic risk.**

Clinical heterogeneity is accompanied by mechanistic heterogeneity. Antipsychotic drugs interact with multiple receptor systems, including histamine, serotonin, dopamine, muscarinic, and adrenergic receptors. Receptor-binding studies have linked H1-histamine affinity to short-term weight gain, while other receptor systems have been implicated in appetite, glucose regulation, and lipid metabolism \[3–6\]. **A drug may have high affinity for several receptors without engaging them to the same extent at therapeutic exposure. A bounded occupancy term makes this distinction explicit, while leaving open how estimated target engagement should be weighted in a metabolic score.**

**Cheung et al. previously used an integrated Ki–defined daily dose (DDD)–TWAS framework to examine how removal of literature-derived weights changed receptor contributions and drug rankings across lipid traits \[7\]. The present study addresses a different question: how much agreement between weighted and uniform rankings remains once their shared pharmacological input is taken into account, and how much does ancestry-specific HDL-C TWAS evidence change those rankings? The analysis replaces the inverse-affinity–dose term in the primary score with a bounded occupancy proxy, applies route and receptor deduplication, and queries ChEMBL to supplement sparse affinity profiles. It separates within-ancestry tissue-level p-value aggregation from an exploratory signed cross-ancestry synthesis. It also compares scores against continuous drug-level benchmark values, examines minimum versus median Ki, and uses explicit reference distributions for receptor ablation and weight shuffling.**

Transcriptome-wide association studies provide a complementary source of information to receptor pharmacology. **Summary-statistic methods such as S-PrediXcan associate genetically predicted expression with a trait using GWAS results \[8\]. These associations can reflect linkage disequilibrium, correlated expression-prediction models, pleiotropy, or tissue mismatch; they do not establish that pharmacological modulation of the implicated receptor will change HDL-C \[9\]. The 2021 Global Lipids Genetics Consortium analysis provides a basis for examining lipid associations across ancestry strata \[10\]. Differences in sample size, linkage disequilibrium, and expression-prediction performance can nevertheless produce differences in TWAS statistics even when underlying biological effects are similar \[10,11\].**

**The analysis had three objectives: to quantify the concordance of occupancy-based scores with drug-level metabolic benchmarks; to distinguish the contribution of the shared occupancy matrix from that of receptor priors; and to assess how strongly ancestry-specific HDL-C TWAS inputs alter drug rankings and receptor prioritisation. Binding affinities, exposure inputs, and receptor weights were held constant across ancestry strata within each model. The ancestry comparison therefore concerns variation in TWAS inputs, not population differences in antipsychotic exposure, metabolism, receptor occupancy, or treatment response.**

## **2\. Methods**

### **2.1. Drug selection and affinity-data assembly**

**The workflow linked the supplied WHO Anatomical Therapeutic Chemical (ATC) N05A list and DDD data \[12\] to the supplied Ki Database (KiDB) export \[13\], mapped receptor labels to genes, and calculated drug scores using precomputed HDL-C TWAS inputs. ATC records were deduplicated by normalised drug name after restricting to records with a positive, numeric DDD. When more than one route was available, a valid oral record was preferred. DDD was expressed in milligrams and was treated as a dose proxy, not a measure of individual exposure. Veterinary-only agents were excluded from the human-use analysis.**

**Normalised drug names were matched to KiDB ligand names using a fuzzy-similarity threshold of 80 on a 100-point scale. Ki values were interpreted as nanomolar, and receptor labels were mapped to gene symbols. Generic alpha-1, alpha-2, and muscarinic labels were mapped operationally to ADRA1A, ADRA2A, and CHRM1, respectively. A generic row was excluded when the same drug also had a subtype-specific row mapping to the same gene. This prevented, for example, a generic alpha-1 measurement and an alpha-1A measurement from both contributing to the ADRA1A score. Generic labels without a corresponding subtype-specific row could still enter through the representative mapping. The cohort inventory was exported as `Supp_Table_S1_Analyzed_Antipsychotics.csv`.**

### **2.2. Receptor priors and ChEMBL backfill**

**The mapping dictionary covered 39 potential targets, including receptors, monoamine transporters, and sigma receptor 1\. The weighted model assigned fixed values between 0 and 1 based on the antipsychotic metabolic literature. The highest weights included HRH1 (1.00), HTR2C (0.92), CHRM3 (0.85), and HTR2A (0.55). The CHRM3 prior, for example, reflects evidence implicating muscarinic M3 signalling in glucose regulation \[14\], whereas the HRH1 prior reflects the association of H1 affinity with weight gain \[4\]. The numerical weights were modelling choices, not effect sizes estimated from those studies. Genes without a predefined weight, including HTR2B and DRD1, contributed zero in the weighted model. HTR1A and ADRB1 each had a weight of 0.08. All mapped targets represented in the affinity matrix remained eligible for uniform scoring and the genetic screen. Target coverage, weights, and their rationale were exported as `Supp_Table_S2_Receptor_Weights_and_Coverage.csv`.**

**For drugs with fewer than 10 mapped KiDB targets, ChEMBL was queried for human-target activities with pChEMBL values of at least 5.0 \[15\]. Paliperidone was eligible irrespective of target count, with 9-hydroxyrisperidone as an alternative search name. The pipeline added activities only for genes not already represented for that drug in KiDB. ChEMBL values were converted to nanomolar activity equivalents and aggregated by minimum or median in the corresponding analysis branch. The query was not restricted to assays reporting Ki; backfilled values were therefore treated as affinity proxies rather than as interchangeable Ki measurements.**

### **2.3. Bounded occupancy score and Ki sensitivity**

**For each drug–gene pair, the occupancy proxy was calculated as `Cfree / (Cfree + Ki)`, with both concentrations expressed in nanomolar and the Hill coefficient fixed at 1\. Drug-specific unbound therapeutic peak concentrations were taken from the fixed lookup in the analysis script. Where an estimate was unavailable, the script used `3 × ln(1 + DDD in mg)` as a concentration proxy. The resulting fraction was multiplied by an efficacy factor of 0.5 for the coded partial-agonist pairs involving aripiprazole, brexpiprazole, or cariprazine at DRD2, DRD3, or HTR1A, and by 1 otherwise. This factor scaled the modelled contribution; it did not change physical occupancy.**

**The primary specification used the minimum Ki within each drug–receptor group. The parallel sensitivity branch used the median, with the same receptor mapping, exposure inputs, weights, and TWAS transformation. The median reduces reliance on the strongest recorded affinity, although it does not correct for systematic assay differences. The legacy comparator used `ln[1 + ln(1 + DDD) / Ki]` and applied a secondary multiplier of `1 + 0.02 × maximum absolute TWAS Z` among targets with Ki below 10 nM. It also used mean imputation for missing TWAS evidence. This comparison therefore contrasts complete scoring specifications and does not isolate the effect of replacing the affinity–dose term.**

**In the primary occupancy model, the drug score was the sum of efficacy-adjusted occupancy multiplied by the receptor weight and the TWAS scaling factor. Uniform scoring assigned a weight of 1 to every represented gene. The signed sensitivity specification retained the literature weights but reversed and halved the TWAS multiplier’s exponent for negative dominant-tissue Z scores. No secondary Z-score boost was applied to the primary occupancy models. Scores were scaled to chlorpromazine \= 100 when its score was positive, and instead to the highest score otherwise. They are relative indices, not event probabilities or clinical relative risks.**

### **2.4. Tissue-level TWAS aggregation and cross-ancestry screening**

**The workflow read precomputed gene-level TWAS statistics from five HDL-C input directories labelled HDL\_AFR, HDL\_EAS, HDL\_EUR, HDL\_HIS, and HDL\_SAS. No GWAS or expression-prediction models were fitted in this analysis. Within each ancestry stratum, available tissue-level p values were combined using the equal-weight Cauchy combination test (ACAT) \[16\]. The primary TWAS multiplier was the exponential of β times the negative base-10 logarithm of the ACAT p value, capped at 25 before multiplication by β. The primary β was 0.045. Under neutral missingness handling, a missing p value produced a multiplier of 1\. The sensitivity analysis replaced the missing negative log p values with the mean or median of the observed values across drug–gene rows in the corresponding stratum. Missing mapped genes and affected rows were exported as `Supp_Table_S3_TWAS_Missingness_Audit.csv`.**

**ACAT supplied the p value used for scoring but did not supply a signed statistic. For the exploratory cross-ancestry screen, each stratum contributed the signed Z score from the available record with the smallest p value for that gene. These selected Z scores were summed and divided by the square root of the number of contributing strata. The script also calculated a Q statistic from the sum of squared deviations of the selected Z scores from their mean, and calculated I² from Q using the conventional formula \[17\]. Because the selected tissues could differ and the Z scores were chosen after screening across tissues, the resulting Q and I² describe dispersion in selected statistics, not heterogeneity of a common tissue-specific effect. Nor does the usual Stouffer reference distribution account for selection of the smallest p value within a stratum.**

**For prioritisation, the script applied Benjamini–Hochberg adjustment to finite combined-Z p values \[18\] and a Bonferroni cutoff based on the size of the mapped target set under screening. The run’s Bonferroni cutoff was approximately \|Z\| \= 3.22. These adjustments address the gene-level comparisons as implemented, not the preceding dominant-tissue selection. A candidate grid crossed \|Z\| cutoffs of 3.00, 3.22, and 4.00 with maximum literature weights of 0.10, 0.20, and 0.30. The resulting p and q values were treated as screening quantities rather than confirmatory evidence.**

### **2.5. Clinical benchmark and paired comparisons**

**The European HDL-C scores were compared with a fixed drug-level lookup in the script attributed to the short-term randomised-trial network meta-analysis of Pillinger et al. \[1\]. The lookup contained weight change in kilograms and HDL-C, triglyceride, and glucose changes in mmol/L. HDL-C change was sign-reversed so that a reduction pointed in the same direction as an increase in the model score. Spearman correlations used the available entries for each endpoint. One-sided permutation p values for positive concordance with HDL-C reduction and weight gain were calculated from 2,000 permutations. The code also calculated absolute rank discordance after reranking the matched drugs against a separate ordinal column in the lookup. This ordinal column was not derived anew from the continuous effect sizes.**

**Models were compared using two-sided paired Wilcoxon signed-rank tests for absolute rank discordance. A paired bootstrap with 2,000 drug-level resamples gave percentile 95% confidence intervals for differences in mean absolute rank discordance and in the Spearman correlations with HDL-C reduction and weight gain. These analyses were conditional on the coded comparator; they did not propagate the uncertainty or covariance of the trial network estimates. Because values in the lookup do not consistently match the published NMA, the resulting estimates are reported as concordance with the coded benchmark rather than with a verified extraction of the published network.**

### **2.6. Shared-matrix concordance, ablation, and TWAS scaling**

**Weighted and uniform scores were compared with an occupancy-only model, which set receptor weights to 1 and β to 0, and with a TWAS-only model, which set the affinity term and receptor weights to 1 on observed drug–gene rows. Spearman correlations were calculated across drugs. Partial Spearman correlation was used to assess weighted–uniform agreement conditional on the occupancy-only ranks. A separate 1,000-iteration reference distribution was obtained by shuffling the observed literature weights across genes while retaining the occupancy and TWAS inputs.**

**Leave-one-gene-out (LOGO) sensitivity was assessed in HDL\_EUR by setting the weight of each selected gene to zero without deleting rows or drugs. Joint ablations paired HRH1 with HTR2C, HTR2A, or CHRM3. The single-gene reference distribution was generated by independently drawing and subtracting one receptor-row contribution per drug in each of 2,000 iterations. This benchmark compares the observed rank movement with a generic perturbation; it does not reproduce deletion of the same gene across all drugs. No pairwise-ablation reference distribution was calculated.**

**The TWAS scaling sweep tested β values of 0, 0.045, 0.100, and 0.250. At each value, the weighted model was evaluated by mean pairwise cross-ancestry top-10 Jaccard overlap, mean pairwise Spearman rank correlation, and concordance with the coded European HDL-C benchmark.**

### **2.7. Spontaneous-reporting audit**

**The openFDA drug adverse event endpoint was queried for 10 selected N05A drugs \[19\]. The metabolic report definition included hyperlipidaemia, dyslipidaemia, diabetes mellitus, or weight increased. For each named drug, a reporting odds ratio (ROR) and 95% confidence interval contrasted the odds of a metabolic report with those obtained by pooling counts for the other nine drugs. Queries were based on mentions of the medicinal product, not on a restriction to a primary suspect drug. A report could contribute to more than one drug-specific count. The analysis had no exposure denominator and was used to examine the reporting mix, not to estimate incidence or validate the model.**

## **3\. Results**

### **3.1. Cohort, bounded occupancy, and clinical benchmark concordance**

**The run included 51 human-use antipsychotics. Acepromazine was the sole veterinary exclusion. The KiDB deduplication step returned 940 drug–gene pairs before any ChEMBL additions. Twelve generic receptor rows were dropped because the same drug had a subtype-specific row mapping to the same gene. The count of 940 therefore describes the deduplicated KiDB matrix, not a verified count of the final combined-source matrix.**

**Seventeen drugs matched the coded clinical lookup. In HDL\_EUR, the primary weighted occupancy score correlated with coded HDL-C reduction at ρ \= 0.827 (permutation p \= 0.0005) and with weight gain at ρ \= 0.721 (p \= 0.0015). The legacy comparator had lower point correlations for both endpoints (ρ \= 0.478 and 0.495, respectively). The median-Ki weighted model had the highest observed correlations with all four continuous endpoints: 0.875 for HDL-C reduction, 0.775 for weight, 0.824 for triglycerides, and 0.794 for glucose (Table 1 and Figure 1).**

**Table 1\. Concordance of European HDL-C models with the coded clinical benchmark**

| Scoring specification | Mean absolute rank discordance | Weight ρ | Weight p | HDL-C reduction ρ | HDL-C p | Triglycerides ρ | Glucose ρ |
| ----- | ----- | ----- | ----- | ----- | ----- | ----- | ----- |
| **Weighted occupancy, minimum Ki** | **2.235** | **0.721** | **0.0015** | **0.827** | **0.0005** | **0.765** | **0.746** |
| **Signed weighted occupancy, minimum Ki** | **2.235** | **0.699** | **0.0005** | **0.808** | **0.0005** | **0.744** | **0.724** |
| **Uniform occupancy, minimum Ki** | **2.706** | **0.664** | **0.0040** | **0.795** | **0.0010** | **0.738** | **0.681** |
| **Weighted occupancy, median Ki** | **2.235** | **0.775** | **0.0005** | **0.875** | **0.0005** | **0.824** | **0.794** |
| **Legacy affinity–dose with strong-binder boost** | **3.882** | **0.495** | **0.0270** | **0.478** | **0.0335** | **0.435** | **0.563** |

**The lookup matched 17 drug names and contained 16 nonmissing values each for HDL-C and triglycerides. Permutation p values are one-sided and unadjusted; 0.0005 is the rounded minimum attainable with 2,000 permutations. Rank discordance uses the lookup’s ordinal column.**

**Across the 51 drugs, minimum- and median-Ki weighted ranks were strongly correlated (ρ \= 0.9424), but their top-10 sets had a Jaccard index of 0.6667 and the mean absolute rank shift was 3.7647 positions. The two specifications had the same mean absolute discordance against the coded ordinal comparator. The paired confidence intervals for differences in HDL-C and weight correlations both included zero (Table 2). Thus, the median-Ki branch had the strongest point correlations without establishing its superiority.**

**Compared with the legacy score, the primary occupancy model showed a paired gain of 0.350 in the HDL-C correlation (95% CI, 0.004 to 0.775) and 1.647 fewer positions of mean absolute discordance (95% CI, 0.176 to 3.237 fewer). The HDL-C interval only narrowly excluded zero, and the Wilcoxon test for the separate discordance endpoint gave p \= 0.0588. Compared with uniform occupancy, the weighted model was directionally closer to the coded comparator, but the mean discordance difference was small and uncertain (−0.471 positions; 95% CI, −1.118 to 0.118; Wilcoxon p \= 0.163).**

**Table 2\. Paired comparisons with primary minimum-Ki weighted occupancy**

| Comparator | Δ mean absolute rank discordance (95% CI) | Wilcoxon p | Δ HDL-C reduction ρ (95% CI) | Δ weight ρ (95% CI) |
| ----- | ----- | ----- | ----- | ----- |
| **Uniform occupancy** | **−0.471 (−1.118 to 0.118)** | **0.163** | **0.032 (−0.080 to 0.169)** | **0.056 (−0.074 to 0.227)** |
| **Legacy affinity–dose with strong-binder boost** | **−1.647 (−3.237 to −0.176)** | **0.0588** | **0.350 (0.004 to 0.775)** | **0.225 (−0.090 to 0.607)** |
| **Median-Ki weighted occupancy** | **0.000 (−0.588 to 0.647)** | **0.710** | **−0.047 (−0.296 to 0.144)** | **−0.054 (−0.295 to 0.171)** |

**Differences are primary weighted occupancy minus comparator. Negative differences in absolute rank discordance and positive differences in correlation favour the primary specification. The paired analysis included 17 matched drugs; correlations used the available values for each endpoint. Intervals and tests were not adjusted for multiple comparisons.**

**The provenance of the clinical lookup limits all of these comparisons. For example, it lists haloperidol weight change as \+0.54 kg and lurasidone glucose change as −0.02 mmol/L, whereas Pillinger et al. report placebo-relative estimates of −0.23 kg and −0.29 mmol/L, respectively \[1\]. The observed correlations describe how the models order the coded values. They do not establish the correlations that would be obtained with the published endpoint estimates and treatment groupings.**

### **3.2. Shared-matrix concordance**

**The weighted and uniform occupancy rankings had a Spearman correlation of 0.890. The uniform ranking correlated almost perfectly with the occupancy-only ranking (ρ \= 0.9992), whereas the weighted ranking correlated with occupancy alone at ρ \= 0.891 and with the TWAS-only score at ρ \= 0.633. After conditioning on the occupancy-only ranks, the weighted–uniform partial Spearman correlation was −0.0147.**

**Shuffling the literature weights produced a mean correlation of 0.8745 with the uniform score (SD, 0.0472; 95th percentile, 0.940). The observed correlation of 0.890 was therefore not unusual relative to the shuffled-weight reference. Together, these comparisons indicate that the shared occupancy matrix accounts for much of the agreement. The partial correlation is descriptive, particularly because the uniform and occupancy-only ranks were nearly identical.**

### **3.3. Cross-ancestry HDL-C TWAS screening**

**ADRB1, ADRA2A, and HTR2B crossed both the run’s Bonferroni and BH screening cutoffs. SLC6A4 crossed the BH cutoff but not the Bonferroni cutoff (Table 3A and Figure 2). ADRB1 had the largest combined Z (10.168), with positive selected Z scores in all five strata but substantial dispersion (I² \= 96.1%). ADRA2A likewise showed substantial dispersion (I² \= 83.0%) and positive signs in four strata. HTR2B had a positive selected Z in all five strata, a combined Z of 3.612, and an I² estimate of 0.0%. It was the most directionally consistent candidate among the signals that crossed both screening thresholds without substantial observed dispersion.**

**At the rounded Bonferroni threshold of \|Z\| \= 3.22, ADRB1 and HTR2B were retained at each of the three maximum literature weights (Table 3B). ADRA2A did not enter this candidate grid because its weight of 0.32 exceeded the highest permitted value. SLC6A4 entered only at the 3.00 Z cutoff, and ADRB1 was the only gene retained at 4.00.**

**Table 3\. Exploratory cross-ancestry HDL-C TWAS screen and threshold sensitivity**

**Panel A. Genes with reported BH q below 0.05**

| Gene | Literature weight | Combined Z | Screening p | BH q | I², % | Sign concordance | Bonferroni flag |
| ----- | ----- | ----- | ----- | ----- | ----- | ----- | ----- |
| **ADRB1** | **0.08** | **10.168** | **2.77 × 10⁻²⁴** | **8.30 × 10⁻²³** | **96.115** | **5/5 positive** | **Yes** |
| **ADRA2A** | **0.32** | **3.622** | **2.92 × 10⁻⁴** | **3.03 × 10⁻³** | **83.004** | **4/5 positive** | **Yes** |
| **HTR2B** | **0.00** | **3.612** | **3.03 × 10⁻⁴** | **3.03 × 10⁻³** | **0.000** | **5/5 positive** | **Yes** |
| **SLC6A4** | **0.06** | **−3.196** | **1.39 × 10⁻³** | **0.0105** | **75.739** | **4/5 negative** | **No** |

**Panel B. Candidate genes by combined-Z and literature-weight cutoffs**

| Minimum \|Z\| | Maximum weight 0.10 | Maximum weight 0.20 | Maximum weight 0.30 |
| ----- | ----- | ----- | ----- |
| **3.00** | **ADRB1, HTR2B, SLC6A4** | **ADRB1, HTR2B, SLC6A4** | **ADRB1, HTR2B, SLC6A4** |
| **3.22** | **ADRB1, HTR2B** | **ADRB1, HTR2B** | **ADRB1, HTR2B** |
| **4.00** | **ADRB1** | **ADRB1** | **ADRB1** |

**All four genes in Panel A contributed selected Z scores from all five strata. The reported p and q values do not account for selection of the lowest-p tissue record within each stratum. I² describes dispersion of the selected Z scores; a value of zero is not evidence that underlying effects are identical.**

### **3.4. Single-gene and paired ablations**

**The 2,000 random single-row perturbations produced a mean absolute rank shift of 1.502 positions (SD, 0.417; 95th percentile, 2.275). HRH1 and HTR2A were the only individual ablations to exceed that 95th percentile (Table 4 and Figure 3). Removing HRH1 shifted ranks by 3.255 positions on average and by as many as 23 positions (empirical p \= 0.001). Removing HTR2A shifted ranks by 2.510 positions on average (empirical p \= 0.026). These p values are unadjusted comparisons with the perturbation benchmark.**

**Removing HTR2C alone shifted ranks by 1.255 positions on average, below the random-perturbation mean. Removing it jointly with HRH1 produced the largest mean shift among the tested pairs (4.196 positions; maximum, 23). This pattern indicates that HTR2C contributes to ranking sensitivity in the absence of HRH1, even though its single-gene ablation produced a modest average shift. It does not establish statistical interaction or biological cooperation. Ablation of HTR2B or ADRB1 did not change ranks in the weighted specification; HTR2B already had zero weight.**

**Table 4\. Rank sensitivity to single-gene and paired ablations in HDL\_EUR**

| Targets assigned zero weight | Mean absolute rank shift | Maximum absolute rank shift | Standardised distance from null mean | Empirical p |
| ----- | ----- | ----- | ----- | ----- |
| **HRH1** | **3.255** | **23** | **4.202** | **0.001** |
| **HTR2A** | **2.510** | **10** | **2.415** | **0.026** |
| **ADRA1A** | **2.039** | **10** | **1.287** | **0.117** |
| **HTR2C** | **1.255** | **13** | **−0.593** | **0.723** |
| **DRD4** | **0.824** | **3** | **−1.627** | **0.982** |
| **DRD3** | **0.784** | **3** | **−1.721** | **0.990** |
| **DRD2** | **0.549** | **3** | **−2.285** | **1.000** |
| **CHRM3** | **0.078** | **1** | **−3.413** | **1.000** |
| **HTR2B** | **0.000** | **0** | **−3.601** | **1.000** |
| **ADRB1** | **0.000** | **0** | **−3.601** | **1.000** |
| **HRH1 and HTR2C** | **4.196** | **23** | **—** | **—** |
| **HRH1 and HTR2A** | **3.922** | **19** | **—** | **—** |
| **HRH1 and CHRM3** | **3.373** | **23** | **—** | **—** |

**All 51 drugs were retained in each ablation. Empirical p values compare the observed single-gene shifts with independently sampled, one-row-per-drug perturbations. No null comparison was made for paired ablations.**

### **3.5. TWAS scaling and missingness sensitivity**

**At β \= 0.045, the mean cross-ancestry top-10 Jaccard index was 1.000 for both the weighted and uniform models. This result does not indicate that weighting made the top-10 set more stable than uniform scoring. In the weighted sweep, the top-10 set was identical across strata at the tested values of β \= 0, 0.045, and 0.100, with mean pairwise Spearman correlations of at least 0.999 at the reported precision (Table 5 and Figure 4). At β \= 0, all ancestry strata used the same pharmacological score by construction. The coded HDL-C correlation was 0.827 both with no TWAS contribution and at the primary value of β \= 0.045.**

**At β \= 0.250, mean Jaccard overlap fell to 0.867, although mean pairwise Spearman correlation remained high at 0.995. The correlation with coded HDL-C reduction fell to 0.777, and mean absolute discordance increased from 2.235 to 2.706. Neutral, mean, and median handling of missing TWAS values produced the same reported European HDL-C correlation (ρ \= 0.827; permutation p \= 0.0005) and mean absolute discordance (2.235). Weight correlations were also unchanged at the reported precision, although their permutation p values varied between runs of the permutation test.**

**Table 5\. Sensitivity of the weighted occupancy model to TWAS scaling**

| β | Mean top-10 Jaccard index | Mean cross-ancestry Spearman ρ | European coded HDL-C reduction ρ | European mean absolute rank discordance |
| ----- | ----- | ----- | ----- | ----- |
| **0.000** | **1.000** | **1.000** | **0.827** | **2.235** |
| **0.045** | **1.000** | **1.000** | **0.827** | **2.235** |
| **0.100** | **1.000** | **0.999** | **0.826** | **2.235** |
| **0.250** | **0.867** | **0.995** | **0.777** | **2.706** |

### **3.6. OpenFDA reporting audit**

**Clozapine had the lowest metabolic ROR in the 10-drug audit (0.351; 95% CI, 0.335 to 0.368), with 1,857 metabolic reports among 82,471 reports mentioning the drug. Ziprasidone had the highest ROR (1.916; 95% CI, 1.768 to 2.077), with 678 metabolic reports among 6,958 reports. This ordering contrasts with the broader metabolic pattern reported in randomised trials \[1\]. It illustrates how the mix of all reports in the denominator can affect a disproportionality result. The queries did not identify which categories of nonmetabolic reports accounted for the contrast.**

## **4\. Discussion**

### **4.1. Occupancy-based scoring and clinical interpretation**

**Replacing the inverse-affinity–dose term with a bounded occupancy proxy provides a pharmacologically interpretable way to limit the influence of very small Ki values. The occupancy models showed stronger point concordance with the coded clinical benchmark than the legacy specification, and the median-Ki branch had the highest point correlations for all four continuous endpoints. The median result is consistent with the concern that a minimum may give undue weight to an unusually strong assay measurement. It does not identify which observations were outliers or show that median Ki is universally preferable. The difference in top-10 membership also shows why a high whole-ranking correlation is insufficient when the intended use is shortlisting.**

**The apparent improvement over the legacy specification cannot be assigned solely to the occupancy formula because the models also differed in missingness handling and use of the secondary boost. The weighted–uniform differences were smaller, and the paired results did not establish that literature weighting improves clinical concordance. More importantly, discrepancies in the benchmark lookup prevent a direct claim of agreement with the published network meta-analysis. A comparison against the NMA should use documented endpoint-specific estimates and treatment groupings, with the uncertainty in those estimates carried into the model comparison where possible. Even such a comparison would measure concordance across drugs, not calibration of patient-level risk.**

### **4.2. What the receptor priors change**

**The strongest explanation for the high weighted–uniform concordance was the shared occupancy matrix. Uniform and occupancy-only ranks were nearly identical, the partial correlation conditional on occupancy was close to zero, and randomly reassigned weights often produced correlations similar to the observed value. These results do not partition the sources of variation formally, but they argue against treating the weighted and uniform rankings as independent lines of evidence. The literature priors chiefly determine how much each receptor contributes to the score rather than providing a separate ranking axis.**

**Single-gene ablation added information that was not apparent from the overall rank correlations. HRH1 had the largest individual effect in the weighted model, consistent with its high prior weight and the documented relationship between H1 affinity and weight gain \[4\]. HTR2A also exceeded the random-perturbation benchmark, although the comparison was unadjusted. The larger shift after joint HRH1 and HTR2C ablation indicates that a modest single-gene shift need not imply that a receptor contributes little when another highly weighted term is absent. Because ranks depend on changes to every drug’s score, a larger joint shift does not by itself establish buffering or synergy at the receptor level.**

### **4.3. Ancestry-specific TWAS variation and candidate prioritisation**

**At modest TWAS scaling, the same drugs entered the top-10 sets across all five strata. This stability is best interpreted in light of the unchanged pharmacological matrix and the equally stable ranking at β \= 0\. The primary TWAS multiplier did not improve coded HDL-C concordance over the occupancy score without TWAS. Stronger scaling at β \= 0.250 made top-10 membership more sensitive to ancestry-specific TWAS inputs and weakened agreement with the coded benchmark. This is a trade-off observed at four settings, not evidence of a universal ceiling at β \= 0.100. It also does not rule out population-level differences in pharmacokinetics or treatment response. CYP-mediated metabolism, active-metabolite exposure, and ancestry-specific unbound concentrations were not modelled.**

**HTR2B is a useful candidate for follow-up because its selected Z scores were positive in all five strata, its observed dispersion was low, and it had zero weight in the primary score. The lack of a weighted ablation effect is therefore expected and does not contradict the genetic result. ADRB1 had a much larger combined statistic and the same direction in all five strata, but the large spread in Z scores argues against describing it as a uniformly strong finding. These signals address gene expression and HDL-C, not whether an antipsychotic engages either target at therapeutic concentrations or causes a lipid change through it. HTR2B should not be assigned a positive metabolic-risk weight on the basis of this screen alone.**

### **4.4. What the spontaneous reports show**

**The contrast between clozapine and ziprasidone illustrates why spontaneous reporting and randomised-trial estimates answer different questions. A large number of reports for competing events can lower the fraction attributed to any one event category without implying lower incidence. Clozapine’s former US risk evaluation and mitigation strategy required absolute neutrophil count reporting to the REMS programme; the FDA removed the programme effective June 13, 2025 \[20\]. That requirement provides context for differences in monitoring, but REMS submissions are not equivalent to FAERS reports. The analyses here did not count haematologic reports separately, restrict the period relative to the REMS removal, or establish that the programme caused the low metabolic ROR. Trial-derived estimates are the more appropriate clinical comparator for this question once their values and provenance have been verified.**

### **4.5. Strengths and limitations**

**The principal strength of the analysis is its separation of three questions that can otherwise be conflated: whether drug rankings agree, whether they depend on the same receptors, and whether a gene has a TWAS signal worth pursuing. Using the same drug cohort in each ablation avoided artificial rank changes from dropping drugs. The median-Ki branch, occupancy-only comparator, and β \= 0 analysis provided direct checks on how much the more elaborate specifications added.**

**Several limitations affect pharmacological interpretation. The score uses a one-site equilibrium proxy, not measured receptor occupancy in brain or peripheral tissues. The unbound peak-concentration lookup did not capture between-patient variability, and for some drugs the DDD-based substitute was not a pharmacokinetic estimate. Fixed efficacy scaling does not capture receptor- or tissue-specific signalling. Binding measurements can differ across experimental systems, and a ChEMBL activity equivalent need not measure the same quantity as Ki. Fuzzy ligand matching, representative mappings for generic receptor labels, and unequal assay coverage can also affect drug scores. In particular, uniform weighting does not remove coverage bias: targets without measurements cannot contribute.**

**The cross-ancestry analysis combined Z scores selected from the lowest-p tissue records, not comparable effect estimates and standard errors for a common tissue or expression model. Its p and q values do not incorporate that selection, and differences in Z can reflect differences in precision, tissue coverage, or prediction quality. An I² estimate of zero across five strata does not exclude heterogeneity. Replication with harmonised tissue models, colocalisation, and trans-ancestry fine-mapping would be needed before making stronger claims about these loci \[9,21\]. Mendelian randomisation may provide a complementary analysis where its assumptions can be assessed \[22\].**

**The clinical benchmark included at most 17 drugs, and fewer for some endpoints. The small number limits paired precision, and the tests treated the coded values as fixed. The discrepancy with the source NMA is a separate limitation that cannot be corrected by resampling. Finally, the FAERS analysis used name-based counts for a selected 10-drug background without exposure data, suspect-role restriction, or adjustment for differences in reporting practice. Its estimates should not be used to compare clinical event rates.**

## **5\. Conclusion**

**Weighted and uniform antipsychotic rankings agreed largely because they used the same occupancy matrix. Literature weighting remains useful for showing how established pharmacological assumptions influence the score, while uniform weighting and gene ablation make that dependence visible. Neither weighting scheme was shown to be clinically superior. Median Ki produced the strongest correlations with the coded benchmark, but the benefit of that specification remains uncertain and must be reassessed against verified clinical estimates.**

**Adding modest ancestry-specific HDL-C TWAS weights did not change the cross-ancestry top-10 sets or improve concordance over the score without TWAS. Stronger weighting increased differences in top-10 membership and reduced concordance with the coded benchmark. HTR2B had the most consistent selected HDL-C TWAS signal among the low-weight candidates that crossed both screening cutoffs, whereas ADRB1 showed much greater dispersion. These findings support reporting pharmacological rankings separately from exploratory receptor and genetic findings. They do not justify changing clinical metabolic-risk hierarchies or inferring causal receptor effects.**

## **Declarations**

### **Author contributions**

Ngo Cheung: Conceptualization, Methodology, Software, Formal analysis, Investigation, Data curation, Writing – original draft, Supervision, Project administration.

Hoi Ki Cheung: Investigation, Writing – review & editing, Validation.

Yee Wah Yu: Investigation, Writing – review & editing, Validation.

Yuen Ching Yolanda Tsang: Investigation, Writing – review & editing, Validation.

All authors contributed to interpretation of the findings and critically reviewed the manuscript for important intellectual content.

### **Generative AI disclosure**

**Generative AI assisted with drafting and editing the manuscript from materials supplied by the authors. The analytical figures were generated programmatically with Matplotlib. The authors are responsible for the study design, code execution, verification of the analyses, interpretation, and final content.**

### **Declaration of competing interest**

The authors declare that they have no known competing financial interests or personal relationships that could have appeared to influence the work reported in this paper.

### **Funding**

This research did not receive any specific grant from funding agencies in the public, commercial, or not-for-profit sectors.

### **Data availability**

**The study used public ATC/DDD, KiDB, ChEMBL, GLGC, and openFDA resources, together with precomputed HDL-C TWAS files. The analysis script defines the model inputs and generates drug–gene, benchmark, genetic-screening, and audit outputs. The script and intermediate analysis outputs are available from the corresponding author upon reasonable request.**

### **Ethics approval**

**Not applicable. This was a secondary computational analysis of summary-level genetic, pharmacological, and clinical data and aggregate adverse-event report counts. No participants were recruited and no individual-level data were analysed.**

## **References**

1. Pillinger T, McCutcheon RA, Vano L, Mizuno Y, Arumuham A, Hindley G, et al. Comparative effects of 18 antipsychotics on metabolic function in patients with schizophrenia, predictors of metabolic dysregulation, and association with psychopathology: a systematic review and network meta-analysis. *Lancet Psychiatry*. 2020;7(1):64–77. [doi:10.1016/S2215-0366(19)30416-X](https://doi.org/10.1016/S2215-0366\(19\)30416-X)  
2. Burschinski A, Schneider-Thoma J, Chiocchia V, Schestag K, Wang D, Siafis S, et al. Metabolic side effects in persons with schizophrenia during mid- to long-term treatment with antipsychotics: a network meta-analysis of randomized controlled trials. *World Psychiatry*. 2023;22(1):116–128. [doi:10.1002/wps.21036](https://doi.org/10.1002/wps.21036)  
3. Reynolds GP, McGowan OO. Mechanisms underlying metabolic disturbances associated with psychosis and antipsychotic drug treatment. *J Psychopharmacol*. 2017;31(11):1430–1436. [doi:10.1177/0269881117722987](https://doi.org/10.1177/0269881117722987)  
4. Kroeze WK, Hufeisen SJ, Popadak BA, Renock SM, Steinberg S, Ernsberger P, et al. H1-histamine receptor affinity predicts short-term weight gain for typical and atypical antipsychotic drugs. *Neuropsychopharmacology*. 2003;28(3):519–526. [doi:10.1038/sj.npp.1300027](https://doi.org/10.1038/sj.npp.1300027)  
5. Reynolds GP, Kirk SL. Metabolic side effects of antipsychotic drug treatment—pharmacological mechanisms. *Pharmacol Ther*. 2010;125(1):169–179. [doi:10.1016/j.pharmthera.2009.10.010](https://doi.org/10.1016/j.pharmthera.2009.10.010)  
6. Siafis S, Tzachanis D, Samara M, Papazisis G. Antipsychotic drugs: from receptor-binding profiles to metabolic side effects. *Curr Neuropharmacol*. 2018;16(8):1210–1223. [doi:10.2174/1570159X15666170630163616](https://doi.org/10.2174/1570159X15666170630163616)  
7. **Cheung N, et al. Receptor contribution reallocation after removal of literature-derived weights: a secondary sensitivity analysis of the integrated Ki-DDD-TWAS pipeline for antipsychotic lipid-trait prioritization. *Cureus*. 2026;18:e113701. [Full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13426296/)**  
8. **Barbeira AN, Dickinson SP, Bonazzola R, Zheng J, Wheeler HE, Torres JM, et al. Exploring the phenotypic consequences of tissue specific gene expression variation inferred from GWAS summary statistics. *Nat Commun*. 2018;9:1825. [doi:10.1038/s41467-018-03621-1](https://doi.org/10.1038/s41467-018-03621-1)**  
9. Wainberg M, Sinnott-Armstrong N, Mancuso N, Barbeira AN, Knowles DA, Golan D, et al. Opportunities and challenges for transcriptome-wide association studies. *Nat Genet*. 2019;51(4):592–599. [doi:10.1038/s41588-019-0385-z](https://doi.org/10.1038/s41588-019-0385-z)  
10. Graham SE, Clarke SL, Wu K-HH, Kanoni S, Zajac GJM, Ramdas S, et al. The power of genetic diversity in genome-wide association studies of lipids. *Nature*. 2021;600(7890):675–679. [doi:10.1038/s41586-021-04064-3](https://doi.org/10.1038/s41586-021-04064-3)  
11. Araujo DS, Nguyen C, Hu X, Mikhaylova AV, Gignoux CR, Ardlie KG, et al. Multivariate adaptive shrinkage improves cross-population transcriptome prediction and association studies in underrepresented populations. *HGG Adv*. 2023;4(4):100216. [doi:10.1016/j.xhgg.2023.100216](https://doi.org/10.1016/j.xhgg.2023.100216)  
12. **WHO Collaborating Centre for Drug Statistics Methodology. [ATC/DDD Index](https://atcddd.fhi.no/atc_ddd_index/).**  
13. **National Institute of Mental Health Psychoactive Drug Screening Program. [Ki Database](https://pdsp.unc.edu/databases/kidb.php).**  
14. **Weston-Green K, Huang X-F, Deng C. Second generation antipsychotic-induced type 2 diabetes: a role for the muscarinic M3 receptor. *CNS Drugs*. 2013;27:1069–1080. [doi:10.1007/s40263-013-0115-5](https://doi.org/10.1007/s40263-013-0115-5)**  
15. **European Molecular Biology Laboratory–European Bioinformatics Institute. [ChEMBL database](https://www.ebi.ac.uk/chembl/).**  
16. **Liu Y, Xie J. Cauchy combination test: a powerful test with analytic p-value calculation under arbitrary dependency structures. *J Am Stat Assoc*. 2020;115(529):393–402. [doi:10.1080/01621459.2018.1554485](https://doi.org/10.1080/01621459.2018.1554485)**  
17. **Higgins JPT, Thompson SG, Deeks JJ, Altman DG. Measuring inconsistency in meta-analyses. *BMJ*. 2003;327(7414):557–560. [doi:10.1136/bmj.327.7414.557](https://doi.org/10.1136/bmj.327.7414.557)**  
18. **Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J R Stat Soc Series B*. 1995;57(1):289–300. [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)**  
19. **US Food and Drug Administration. [openFDA: Drug Adverse Events](https://open.fda.gov/apis/drug/event/).**  
20. **US Food and Drug Administration. [FDA removes risk evaluation and mitigation strategy (REMS) program for the antipsychotic drug clozapine](https://www.fda.gov/drugs/drug-safety-communications/fda-removes-risk-evaluation-and-mitigation-strategy-rems-program-antipsychotic-drug-clozapine).**  
21. Lu Z, Gopalan S, Yuan D, Conti DV, Pasaniuc B, Gusev A, Mancuso N. Multi-ancestry fine-mapping improves precision to identify causal genes in transcriptome-wide association studies. *Am J Hum Genet*. 2022;109(8):1388–1404. [doi:10.1016/j.ajhg.2022.07.002](https://doi.org/10.1016/j.ajhg.2022.07.002)  
22. Zhou D, Jiang Y, Zhong X, Cox NJ, Liu C, Gamazon ER. A unified framework for joint-tissue transcriptome-wide association and Mendelian randomization analysis. *Nat Genet*. 2020;52(11):1239–1246. [doi:10.1038/s41588-020-0706-2](https://doi.org/10.1038/s41588-020-0706-2)

