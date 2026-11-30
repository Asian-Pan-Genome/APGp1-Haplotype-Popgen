import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import tskit
import os
import seaborn as sns
import gzip
from matplotlib.patches import Patch

import matplotlib as mpl
mpl.rcParams["pdf.fonttype"] = 42

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


#CHM13 annotation, chr6 HLA region (29-34 Mb)
gtf_path = f"{SCRIPT_DIR}/GCF_009914755.1_T2T-CHM13v2.0_genomic.gtf.gz"
chrom = "NC_060930.1" #6
start, end = int(2.9e7), int(3.4e7)

records = []

def parse_attributes(attr_str):
    attrs = {}
    for item in attr_str.strip().split(";"):
        item = item.strip()
        if not item:
            continue
        key, value = item.split(" ", 1)
        attrs[key] = value.strip('"')
    return attrs


with gzip.open(gtf_path, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue

        fields = line.rstrip().split("\t")
        if len(fields) != 9:
            continue

        chrom_name, source, feature, f_start, f_end, score, strand, frame, attributes = fields
        f_start, f_end = int(f_start), int(f_end)

        if chrom_name == chrom and f_end >= start and f_start <= end:
            record = {
                "chrom": chrom_name,
                "source": source,
                "feature": feature,
                "start": f_start,
                "end": f_end,
                "score": score,
                "strand": strand,
                "frame": frame,
            }

            record.update(parse_attributes(attributes))
            records.append(record)

df = pd.DataFrame(records)


biotype_colors = {
    "protein_coding": "black",
    "lncRNA": "#fc8803",
    "pseudogene": "blue",
    "transcribed_pseudogene": "blue",
    "miRNA": "purple",
    "other": "purple",
    "ncRNA": "purple",
    "snRNA": "purple",
    "snoRNA": "purple",
    "C_region": "purple",
    "misc_RNA": "purple",
    "C_region_pseudogene": "purple",
    "J_segment": "purple",
    "V_segment": "purple",
    "tRNA": "grey",
    "V_segment_pseudogene": "blue",
    "NA":"red",
    "ncRNA_pseudogene":"yellow"
}


def to_interval(a):
    extended=[]
    assert(len(a)>1)
    for i in range(len(a)):
        extended.append(a[i])
        if i==0 or i==len(a)-1:
            pass
        else:
            extended.append(a[i]+0.1)
    return np.array(extended)
def doubled(a):
    extended=[]
    for i in a:
        extended.append(i)
        extended.append(i)
    return np.array(extended)


def simple_plot_genes_df(plot_df, ax,color='blue', fontsize=10,biotype_color=True,x_shift=0,line_color="grey",line_lw=0.5):
    for x in plot_df['x']:
        ax.axvline(x=x, color=line_color, linestyle='--', alpha=0.5,lw=line_lw)
    for _, row in plot_df.iterrows():
        color=row["color"]
        ax.annotate(
            row['gene_id'],
            (row['x'], row['y']),
            xytext=(x_shift, 4),
            textcoords='offset points',
            fontsize=fontsize,
            ha='left',
            va='bottom',
            color=color,
            fontstyle='italic'
        )


#SINGER posterior samples, MCMC=100 (-n 100 -thin 100, see 01_arg_construction/singer.sh)
#tree sequences are SINGER outputs
#we use the last 60 samples (99..40), the first 40 are discarded as burn-in
lr_prefix = f"{SCRIPT_DIR}/trees/singer/lr/2.9e7_3.4e7.CHM13-APGp1_MC.chr6.ex_tc.final.SNPs.biallelic.addtag.filter.97.polarized.no_missing.snv" #assembly-based data
sr_prefix = f"{SCRIPT_DIR}/trees/singer/sr/2.9e7_3.4e7.CHM13-APGp1.chr6.recalibrated.ex_tc.unrelated_CHA.biallelic.addtag.filter.SNP.phased.full.97.polarized.no_missing.snv" #short-read-based data

step=1000
cuts = np.array(list(range(0, int(5e6) + 1, step)))

step=1
k=60
numbers = [99 - i*step for i in range(k)]

lr_values = []
sr_values = []

for num in numbers:
    lr = tskit.load(f"{lr_prefix}_{num}.trees")
    sr = tskit.load(f"{sr_prefix}_{num}.trees")

    #pairwise TMRCA (Mya), generation time 25 years
    lr_values.append(lr.diversity(windows=cuts, mode="branch") * 25/1e6/2)
    sr_values.append(sr.diversity(windows=cuts, mode="branch") * 25/1e6/2)

lr_values = np.array(lr_values)
sr_values = np.array(sr_values)

lr_mean = np.mean(lr_values, axis=0)
sr_mean = np.mean(sr_values, axis=0)

lr_q25 = np.quantile(lr_values, 0.25, axis=0)
lr_q75 = np.quantile(lr_values, 0.75, axis=0)

lr_q0 = np.quantile(lr_values, 0, axis=0)
lr_q100 = np.quantile(lr_values, 1, axis=0)


df1 = pd.DataFrame({
    "Position (BP)": to_interval(2.9e7+cuts),
    "Pairwise TMRCA (Mya)": doubled(sr_mean),
    "Method": "SR (Singer)",
})
df2 = pd.DataFrame({
    "Position (BP)": to_interval(2.9e7+cuts),
    "Pairwise TMRCA (Mya)": doubled(lr_mean),
    "Method": "LR (Singer)",
})
tmrca_df = pd.concat([df1, df2])


together_genes=[
    "HLA-DPB1",
    "HLA-DPA1",
    "MUC22",
    "BRD2",
    "HLA-V"
]
together_df = df[(df['feature'] == 'gene') & (df['gene_id'].isin(together_genes))]

together_df = together_df.sort_values(['chrom','start'])

together_df["x"]=(together_df['start']+together_df['end'])/2
together_df["y"] = 20
together_df.loc[together_df["gene_id"] == "HLA-DPA1", "y"] = 25

together_df["color"] = together_df["gene_biotype"].map(biotype_colors).fillna("gray")


palette = {
    "LR (Singer)": "skyblue",
    "SR (Singer)":  "darkslategrey"
}

line_color="olive"
threshold=6

#window size of each zoom-in plot, 100 kb
length=0.01e7

plot_genes=[
    "HLA-DPA1",
    "MUC22",
    "BRD2",
    "HLA-V"
]

os.makedirs(f"{SCRIPT_DIR}/figures", exist_ok=True)

for gene in plot_genes:

    fig, ax = plt.subplots(figsize=(8, 4))

    simple_plot_genes_df(
        together_df,
        ax,
        x_shift=1,
        line_color=line_color,
        line_lw=1
    )

    sns.lineplot(
        data=tmrca_df,
        x="Position (BP)",
        y="Pairwise TMRCA (Mya)",
        hue="Method",
        hue_order=["LR (Singer)", "SR (Singer)"],
        palette=palette,
        alpha=0.9,
        lw=1,
        ax=ax
    )

    #posterior quantiles, assembly only
    ax.fill_between(
        to_interval(cuts + 2.9e7),
        doubled(lr_q0),
        doubled(lr_q100),
        color="red",
        alpha=0.1,
        linewidth=0,
    )

    ax.fill_between(
        to_interval(cuts+2.9e7),
        doubled(lr_q25),
        doubled(lr_q75),
        color="red",
        alpha=0.3,
        linewidth=0,
        label="25-75% quantile"
    )

    ax.axhline(y=threshold, color=line_color, linestyle='--', lw=0.6,alpha=0.5)

    #zoom into the 100 kb window around the gene
    center = together_df.loc[together_df['gene_id'] == gene, "x"].iloc[0]
    left=center-length/2
    round_left=round(left/1e4)*1e4
    if gene=="HLA-DPA1":
        round_left+=1e4

    ax.set_xlim(round_left,round_left+length)

    ax.set_ylim([0, 50])

    handles, labels = ax.get_legend_handles_labels()
    label_map = {"LR (Singer)": "Assembly", "SR (Singer)": "NGS"}
    new_labels = [label_map.get(l, l) for l in labels]
    quantile_patch = Patch(
        facecolor="red",
        alpha=0.1,
        label="0–100% quantile"
    )

    iqr_patch = Patch(
        facecolor="red",
        alpha=0.3,
        label="25–75% quantile"
    )

    leg = ax.legend(
        handles=handles[:2] + [quantile_patch, iqr_patch],
        labels=new_labels[:2] + ["0–100% quantile", "25–75% quantile"],
        title=None
    )

    yticks = list(np.arange(0, 55, 5))
    if threshold not in yticks:
        yticks.append(threshold)
    yticks = sorted(yticks)
    ax.set_yticks(yticks)

    plt.savefig(f"{SCRIPT_DIR}/figures/{gene}.pdf")
    plt.close(fig)
