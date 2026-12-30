# Step 14C — Scientific interpretation and comparative figures

This post-evaluation summary uses only versioned aggregate reports. It neither fits models nor accesses per-model predictions, labels or profiles. The primary model remains the previously locked expression-only ridge.

## 1. Transcriptomic prediction beyond lineage

![Development and holdout RMSE by feature set](../figures/final_model_rmse.png)

The primary model achieved holdout RMSE 0.1506, predictive R² 0.4218 and Spearman 0.6342; relative RMSE reduction against lineage was 18.1%. Development nested-CV RMSE was 0.1558. Similar internal holdout and development estimates are encouraging, but not external validation. Lineage itself predicts some response variability; expression-only models can encode tissue context. The lineage-adjusted expression comparison is secondary and also improves on lineage in the fixed holdout.

## 2. Compact pathway modules and incremental mutation information

![Paired improvement intervals](../figures/final_paired_improvements.png)

Expression beats lineage in all three prespecified curve-fit subsets. The narrower subsets are smaller and contain different outcome distributions; do not interpret cross-subset error changes as evidence of improved generalizability. Positive paired differences favor the model with the added feature block. Lineage plus modules yields a modest positive difference in the primary cohort, but the strict subset interval spans zero. Expression + mutations gives a tiny primary improvement with an interval spanning zero; it is not promoted after observing holdout outcomes.

## 3. Biological interpretation of mutation coverage

![Targeted mutation prevalence and missing-category coverage](../figures/final_mutation_panel.png)

The curated core MAPK and PI3K–AKT–mTOR panel contains heterogeneous mutation coverage. For example, the development cohort has 73 KRAS hotspot calls, 50 PIK3CA hotspot calls and 45 PTEN damaging-category calls (counts of models, not distinct variants). A zero in a mapped category is distinct from an absent matrix column. Counts are descriptive; neither mutation frequency nor a pathway component's abundance measures activation or establishes a drug-response mechanism.

## 4. Conclusions and limitations

- Broad basal gene expression gives useful predictive information relative to tissue lineage in this fixed internal cell-line study. The wider gene-expression model outperforms the five hand-defined module scores; those scores compress information and are not validated pathway-activity signatures.
- The sparse targeted binary panel adds little to the already informative expression block under this regularization design. This does not rule out effects of specific mutations, variants outside the panel, copy number or alternative modeling designs.
- The development fitted AUC distribution is concentrated at its upper endpoint: 128/354 values equal 1, and AUC vs curve-fit R² Spearman is -0.637. Curve-quality sensitivity analysis matters because filtering changes the endpoint distribution.
- The primary endpoint is fitted in-vitro viability AUC, not clinical response. The release documentation does not establish exact AUC normalization; lower AUC is interpreted as greater in-vitro sensitivity over the tested range.
- The holdout contains 88 models across 17 lineages and 87 shared-tissue-sample groups; four development lineages are absent. One primary prediction falls outside the observed range and is retained by the no-clipping protocol. Aggregate QC was observed before splitting, and paired fixed-prediction intervals do not capture training/refitting uncertainty.
- No external validation, independent donor verification, causal biomarker validation or nonlinear model comparison was performed. Further model selection requires an independent validation set; do not retune against this holdout.

## Reproduce figures

```bash
python3 src/summarize_final_results.py
```

Source checksums and plotting version are in [interpretation_v1.json](interpretation_v1.json). All plots use versioned aggregate counts or metrics; no individual cell-line records are exported.
