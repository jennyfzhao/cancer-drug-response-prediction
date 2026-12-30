"""Step 14C: summary figures and interpretation from saved aggregate reports only.

No row-level inputs, feature data, holdout labels, model fitting or tuning.
"""
import hashlib
import json
import os

from audit_inputs import ROOT

SOURCES = {
    "baseline":"results/baselines/e01_baselines.json",
    "expression":"results/expression/e02a_expression.json",
    "pathway":"results/pathways/e03a_modules.json",
    "mutation":"results/mutations/e03b_mutations.json",
    "holdout":"results/final/holdout_v1.json",
    "eda":"results/eda/development_response.json",
}
MODEL_LIST = [
    ("mean","Global mean","baseline"),
    ("lineage","Lineage mean","baseline"),
    ("modules","Core modules","pathway"),
    ("lineage_plus_modules","Lineage + modules","pathway"),
    ("mutation","Targeted mutations","mutation"),
    ("lineage_plus_mutation","Lineage + mutations","mutation"),
    ("expression","Expression (locked primary)","expression"),
    ("lineage_plus_expression","Lineage + expression","expression"),
    ("expression_plus_mutation","Expression + mutations","mutation"),
    ("lineage_plus_expression_plus_mutation","Lineage + expression + mutations","mutation"),
]
COHORTS = [("primary","All eligible curves"),("curve_r2_ge_0","Curve-fit R² ≥ 0"),("curve_r2_ge_0.5","Curve-fit R² ≥ 0.5")]
COMPARISONS = [
    ("lineage_plus_modules_vs_lineage","Lineage + modules vs lineage"),
    ("expression_plus_mutation_vs_expression","Expression + mutations vs expression"),
    ("lineage_plus_expression_plus_mutation_vs_lineage_plus_expression","Lineage + expression + mutations\nvs lineage + expression"),
]


def build_summary(data):
    hold=data["holdout"]
    if not hold["holdout_outcomes_read"]:
        raise ValueError("Holdout report is not a completed evaluation")
    if hold["protocol"]["primary_model"]!="expression" or hold["protocol"]["primary_comparator"]!="lineage":
        raise ValueError("Unexpected locked primary comparison")
    assignment=hold["assignment_sha256"]
    for source in ("baseline","expression","pathway","mutation","eda"):
        if data[source]["assignment_sha256"]!=assignment:
            raise ValueError("Aggregate reports refer to different split assignments")
    hp=hold["results"]["primary"]
    if hp["n"]!=88 or hp["mutation_complete_n"]!=hp["n"]:
        raise ValueError("Expected complete matched holdout; adapt the figure for coverage changes")
    model_rows=[]
    for key,label,source in MODEL_LIST:
        dev=data[source]["experiments"]["primary"]["pooled_metrics"][key]
        val=hp["metrics"][key]
        if dev["n"]!=354 or val["n"]!=hp["n"]:
            raise ValueError("Models are not compared on the same rosters")
        model_rows.append({"key":key,"label":label,"development":dev,"holdout":val})
    def comparison(r,key,label):
        d=r["comparisons"][key]
        boot=d["conditional_paired_bootstrap"]
        return {"label":label,"n":d["n"],"rmse_improvement":d["rmse_improvement"],
                "interval":boot["rmse_improvement_95pct_percentile_interval"]}
    sensitivity=[comparison(hold["results"][k],"primary_expression_vs_lineage",label)
                 for k,label in COHORTS]
    secondary=[comparison(hp,k,label) for k,label in COMPARISONS]
    counts=data["mutation"]["panel_feature_presence_counts"]
    panel=data["pathway"]["config"]["modules"]
    # Convert exact mapped header keys to gene symbols without losing the distinction
    # between a present column with zero calls and a column absent from the matrix.
    symbol_counts={}
    for key,v in counts.items():
        category,header=key.split(":",1)
        symbol=header.rsplit(" (",1)[0]
        if (category,symbol) in symbol_counts:
            raise ValueError("Ambiguous mutation panel symbol")
        symbol_counts[category,symbol]=v
    mutation_rows=[{"module":module,"gene":gene,
                    **{category:symbol_counts.get((category,gene)) for category in ("hotspot","damaging")}}
                   for module,genes in panel.items() for gene in genes]
    if len(mutation_rows)!=28 or data["mutation"]["coverage"]["matched_models"]!=354:
        raise ValueError("Unexpected panel coverage")
    return {"assignment_sha256":assignment,"models":model_rows,
            "primary_sensitivity":sensitivity,"secondary_comparisons":secondary,
            "mutation_panel":mutation_rows,"mutation_development_n":354,
            "development_eda":{"auc":data["eda"]["auc"],"exactly_one":data["eda"]["auc_exactly_one"],
                               "curve_r2_auc_spearman":data["eda"]["curve_r2_auc_spearman"]},
            "holdout_coverage":{"models":hp["n"],"groups":hp["groups"],"lineages":hp["lineages"],
                                "mutation_complete":hp["mutation_complete_n"],
                                "primary_outside_range":hp["predictions_outside_0_1"]["expression"]}}


def render(summary,out):
    os.environ.setdefault("MPLCONFIGDIR",str(ROOT/"data/processed/.matplotlib"))
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False,
                         "axes.titleweight":"bold","figure.facecolor":"white",
                         "axes.labelcolor":"#263648","text.color":"#263648",
                         "axes.edgecolor":"#9aa8b5","xtick.color":"#263648","ytick.color":"#263648"})
    blue,teal,gray="#316b95","#137e80","#708193"
    out.mkdir(parents=True,exist_ok=True)
    def save(fig,name):
        fig.savefig(out/name,dpi=200,bbox_inches="tight",facecolor="white")
        plt.close(fig)

    rows=summary["models"]
    fig,ax=plt.subplots(figsize=(10.2,6.5),layout="constrained")
    for i,r in enumerate(rows):
        a,b=r["development"]["rmse"],r["holdout"]["rmse"]
        if r["key"]=="expression":
            ax.axhspan(i-.42,i+.42,color="#e8f3f0",zorder=0)
        ax.plot([a,b],[i,i],color="#b2bcc3",linewidth=2,zorder=1)
        ax.scatter(a,i,facecolors="white",edgecolors=blue,linewidths=1.8,s=62,zorder=3,
                   label="Development OOF (n=354)" if i==0 else None)
        ax.scatter(b,i,c=teal if r["key"]=="expression" else gray,marker="D",s=48,zorder=4,
                   label="Locked holdout (n=88)" if i==0 else None)
        ax.text(.215,i,f"{b:.4f}",ha="right",va="center",fontsize=10,
                fontweight="bold" if r["key"]=="expression" else "normal")
    ax.set_yticks(range(len(rows)),[r["label"] for r in rows])
    ax.invert_yaxis()
    ax.set(xlim=(.133,.22),xlabel="RMSE (lower is better)",
           title="Transcriptomic models reduce prediction error")
    ax.set_xticks([.14,.15,.16,.17,.18,.19,.20])
    ax.axvline(.205,color="#d4dade",linewidth=1)
    ax.text(.215,-.63,"Holdout\nRMSE",ha="right",va="bottom",fontsize=9,weight="bold")
    ax.grid(axis="x",alpha=.18)
    ax.set_axisbelow(True)
    ax.legend(frameon=False,loc="lower center",bbox_to_anchor=(.45,-.24),ncol=2,fontsize=9)
    save(fig,"final_model_rmse.png")

    fig,(ax1,ax2)=plt.subplots(2,1,figsize=(10,7.4),layout="constrained",gridspec_kw={"height_ratios":[1,1]})
    def forest(ax,items,title,color,lim):
        for i,item in enumerate(items):
            v=item["rmse_improvement"]
            lo,hi=item["interval"]
            ax.hlines(i,lo,hi,color=color,linewidth=3)
            ax.scatter(v,i,c=color,s=65,edgecolors="white",zorder=3)
        ax.axvline(0,color="#b75436",linestyle="--",linewidth=1.5)
        ax.set_yticks(range(len(items)),[f"{d['label']} (n={d['n']})" for d in items])
        ax.invert_yaxis()
        ax.set(xlim=lim,xlabel="Absolute RMSE reduction (comparator − model)",title=title)
        ax.grid(axis="x",alpha=.18)
        ax.set_axisbelow(True)
    forest(ax1,summary["primary_sensitivity"],"A. Primary expression model vs lineage across curve-quality subsets",teal,(-.008,.09))
    forest(ax2,summary["secondary_comparisons"],"B. Secondary paired feature comparisons in the full holdout",blue,(-.003,.020))
    fig.suptitle("Incremental predictive value of molecular features",fontsize=15,fontweight="bold")
    fig.text(.5,-.025,"Intervals: conditional paired patient/sample-group bootstrap, 2,000 replicates. Different x-axis scales.",
             ha="center",fontsize=9)
    save(fig,"final_paired_improvements.png")

    data=summary["mutation_panel"]
    values=np.array([[np.nan if r[c] is None else r[c] for c in ("hotspot","damaging")] for r in data],dtype=float)
    cmap=LinearSegmentedColormap.from_list("presence",["#f7fbfc","#9ac7cc","#137e80","#10495e"])
    cmap.set_bad("#e6e9ec")
    fig,ax=plt.subplots(figsize=(6.9,10.3),layout="constrained")
    im=ax.imshow(np.ma.masked_invalid(values),cmap=cmap,vmin=0,vmax=75,aspect="auto")
    for i,r in enumerate(data):
        for j,c in enumerate(("hotspot","damaging")):
            v=r[c]
            ax.text(j,i,"—" if v is None else str(v),ha="center",va="center",
                    fontsize=10,color="white" if v is not None and v>=37 else "#263648",
                    weight="normal")
        if i>0 and data[i-1]["module"]!=r["module"]:
            ax.axhline(i-.5,color="white",linewidth=2.6)
    ax.set_xticks([0,1],["Hotspot","Damaging"])
    ax.xaxis.tick_top()
    ax.tick_params(axis="both",length=0)
    ax.set_yticks(range(len(data)),[r["gene"] for r in data])
    ax.set_title("Observed targeted mutation calls\nDevelopment cohort (354 models)",pad=38)
    for spine in ax.spines.values():
        spine.set_visible(False)
    cb=fig.colorbar(im,ax=ax,shrink=.77,pad=.08)
    cb.set_label("Models with a called mutation in category")
    fig.text(.5,-.015,"—  Gene column absent (not equivalent to zero calls). Categories may overlap.",
             ha="center",fontsize=9)
    save(fig,"final_mutation_panel.png")
    return matplotlib.__version__


def main():
    data={k:json.loads((ROOT/p).read_text()) for k,p in SOURCES.items()}
    summary=build_summary(data)
    summary["source_sha256"]={k:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for k,p in SOURCES.items()}
    summary["matplotlib_version"]=render(summary,ROOT/"results/figures")
    out=ROOT/"results/final"
    (out/"interpretation_v1.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    primary=next(r for r in summary["models"] if r["key"]=="expression")
    lineage=next(r for r in summary["models"] if r["key"]=="lineage")
    rmse=primary["holdout"]["rmse"]
    improvement=100*(lineage["holdout"]["rmse"]-rmse)/lineage["holdout"]["rmse"]
    lines=["# Step 14C — Scientific interpretation and comparative figures","",
           "This post-evaluation summary uses only versioned aggregate reports. It neither fits models nor accesses per-model predictions, labels or profiles. The primary model remains the previously locked expression-only ridge.","",
           "## 1. Transcriptomic prediction beyond lineage","",
           "![Development and holdout RMSE by feature set](../figures/final_model_rmse.png)","",
           f"The primary model achieved holdout RMSE {rmse:.4f}, predictive R² {primary['holdout']['r2']:.4f} and Spearman {primary['holdout']['spearman']:.4f}; relative RMSE reduction against lineage was {improvement:.1f}%. Development nested-CV RMSE was {primary['development']['rmse']:.4f}. Similar internal holdout and development estimates are encouraging, but not external validation. Lineage itself predicts some response variability; expression-only models can encode tissue context. The lineage-adjusted expression comparison is secondary and also improves on lineage in the fixed holdout.","",
           "## 2. Compact pathway modules and incremental mutation information","",
           "![Paired improvement intervals](../figures/final_paired_improvements.png)","",
           "Expression beats lineage in all three prespecified curve-fit subsets. The narrower subsets are smaller and contain different outcome distributions; do not interpret cross-subset error changes as evidence of improved generalizability. Positive paired differences favor the model with the added feature block. Lineage plus modules yields a modest positive difference in the primary cohort, but the strict subset interval spans zero. Expression + mutations gives a tiny primary improvement with an interval spanning zero; it is not promoted after observing holdout outcomes.","",
           "## 3. Biological interpretation of mutation coverage","",
           "![Targeted mutation prevalence and missing-category coverage](../figures/final_mutation_panel.png)","",
           "The curated core MAPK and PI3K–AKT–mTOR panel contains heterogeneous mutation coverage. For example, the development cohort has 73 KRAS hotspot calls, 50 PIK3CA hotspot calls and 45 PTEN damaging-category calls (counts of models, not distinct variants). A zero in a mapped category is distinct from an absent matrix column. Counts are descriptive; neither mutation frequency nor a pathway component's abundance measures activation or establishes a drug-response mechanism.","",
           "## 4. Conclusions and limitations","",
           "- Broad basal gene expression gives useful predictive information relative to tissue lineage in this fixed internal cell-line study. The wider gene-expression model outperforms the five hand-defined module scores; those scores compress information and are not validated pathway-activity signatures.",
           "- The sparse targeted binary panel adds little to the already informative expression block under this regularization design. This does not rule out effects of specific mutations, variants outside the panel, copy number or alternative modeling designs.",
           f"- The development fitted AUC distribution is concentrated at its upper endpoint: {summary['development_eda']['exactly_one']}/354 values equal 1, and AUC vs curve-fit R² Spearman is {summary['development_eda']['curve_r2_auc_spearman']:.3f}. Curve-quality sensitivity analysis matters because filtering changes the endpoint distribution.",
           "- The primary endpoint is fitted in-vitro viability AUC, not clinical response. The release documentation does not establish exact AUC normalization; lower AUC is interpreted as greater in-vitro sensitivity over the tested range.",
           "- The holdout contains 88 models across 17 lineages and 87 shared-tissue-sample groups; four development lineages are absent. One primary prediction falls outside the observed range and is retained by the no-clipping protocol. Aggregate QC was observed before splitting, and paired fixed-prediction intervals do not capture training/refitting uncertainty.",
           "- No external validation, independent donor verification, causal biomarker validation or nonlinear model comparison was performed. Further model selection requires an independent validation set; do not retune against this holdout.","",
           "## Reproduce figures","",
           "```bash","python3 src/summarize_final_results.py","```","",
           "Source checksums and plotting version are in [interpretation_v1.json](interpretation_v1.json). All plots use versioned aggregate counts or metrics; no individual cell-line records are exported."]
    (out/"interpretation_v1.md").write_text("\n".join(lines)+"\n")
    print(f"Generated three summary figures and interpretation from {len(SOURCES)} saved aggregate reports.")


if __name__=="__main__":
    main()
