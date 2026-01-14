import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

MetaRNN170 = pd.read_csv("MetaRNN_CFTR_ p.Arg170His/dbnsfp_v5.3.1c_all_transcripts_2026-01-06_16_15_47.csv") 

MetaRNN836 = pd.read_csv("MetaRNN_CFTR_ p.Asp836Tyr/dbnsfp_v5.3.1c_all_transcripts_2026-01-06_16_20_31.csv")

MetaRNN508 = pd.read_csv("MetaRNN_CFTR_ p.Phe508Cys/dbnsfp_v5.3.1c_all_transcripts_2026-01-06_16_25_08.csv")

MetaRNN562 = pd.read_csv("MetaRNN_CFTR_ p.Val562Ile/dbnsfp_v5.3.1c_all_transcripts_2026-01-06_16_27_03.csv")

MetaRNN807 = pd.read_csv("MetaRNN_CFTR_ p.Ile807Met/dbnsfp_v5.3.1c_all_transcripts_2026-01-06_16_23_00.csv")

MetaRNN1053 = pd.read_csv("MetaRNN_CFTR_p.Thr1053Ile/dbnsfp_v5.3.1c_all_transcripts_2026-01-06_15_13_02.csv")

Alphamissense = pd.read_csv("AlphaMissense-Search-P13569.tsv", sep="\t")

EVE = pd.read_csv("CFTR_HUMAN_EVE.csv")

VARITY_R = pd.read_csv("CFTR[P13569]_1-2000_VARITY_R_20260112111701837723.csv")

#the 6 variants are denotes [1] through [6] :
# [1] CFTR_ p.Arg170His
# [2] CFTR_ p.Asp836Tyr
# [3] CFTR_ p.Ile807Met
# [4] CFTR_ p.Phe508Cys
# [5] CFTR_ p.Val562Ile
# [6] CFTR_ p.Thr1053Ile

#-----------functional percentages

func_percentage_1 = 150.4
func_percentage_2 = 122.1
func_percentage_3 = 115.2
func_percentage_4 = 114.0
func_percentage_5 = 116.4
func_percentage_6 = 78.8

#-------------Alphamissense

func_percentage_1 = 150.4

alphamissense_1 =  Alphamissense.loc[Alphamissense["protein variant"] == "p.Arg170His","pathogenicity score"].values[0]

alphamissense_2 = Alphamissense.loc[Alphamissense["protein variant"] == "p.Asp836Tyr","pathogenicity score"].values[0]

alphamissense_3 = Alphamissense.loc[Alphamissense["protein variant"] == "p.Ile807Met","pathogenicity score"].values[0]

alphamissense_4 = Alphamissense.loc[Alphamissense["protein variant"] == "p.Phe508Cys","pathogenicity score"].values[0]

alphamissense_5 = Alphamissense.loc[Alphamissense["protein variant"] == "p.Val562Ile","pathogenicity score"].values[0]

alphamissense_6 = Alphamissense.loc[Alphamissense["protein variant"] == "p.Thr1053Ile","pathogenicity score"].values[0]



#---------------MetaRNN


metarnn_1 = MetaRNN170.loc[
    MetaRNN170["MANE"] == "Select","MetaRNN_score"].values[0]

metarnn_2 = MetaRNN836.loc[
    MetaRNN836["MANE"] == "Select","MetaRNN_score"].values[0]

metarnn_3 = MetaRNN807.loc[
    MetaRNN807["MANE"] == "Select","MetaRNN_score"].values[0]

metarnn_4 = MetaRNN508.loc[
    MetaRNN508["MANE"] == "Select","MetaRNN_score"].values[0]

metarnn_5 = MetaRNN562.loc[
    MetaRNN562["MANE"] == "Select","MetaRNN_score"].values[0]

metarnn_6 = MetaRNN1053.loc[
    MetaRNN1053["MANE"] == "Select","MetaRNN_score"].values[0]


#----------------EVE

eve_1 = EVE.loc[
    (EVE["wt_aa"] == "R") &
    (EVE["position"] == 170) &
    (EVE["mt_aa"] == "H"),
    "EVE_scores_ASM"
].values[0]

eve_2 = EVE.loc[
    (EVE["wt_aa"] == "D") &
    (EVE["position"] == 836) &
    (EVE["mt_aa"] == "Y"),
    "EVE_scores_ASM"
].values[0]

eve_3 = EVE.loc[
    (EVE["wt_aa"] == "I") &
    (EVE["position"] == 807) &
    (EVE["mt_aa"] == "M"),
    "EVE_scores_ASM"
].values[0]

eve_4 = EVE.loc[
    (EVE["wt_aa"] == "F") &
    (EVE["position"] == 508) &
    (EVE["mt_aa"] == "C"),
    "EVE_scores_ASM"
].values[0]

eve_5 = EVE.loc[
    (EVE["wt_aa"] == "V") &
    (EVE["position"] == 562) &
    (EVE["mt_aa"] == "I"),
    "EVE_scores_ASM"
].values[0]

eve_6 = EVE.loc[
    (EVE["wt_aa"] == "T") &
    (EVE["position"] == 1053) &
    (EVE["mt_aa"] == "I"),
    "EVE_scores_ASM"
].values[0]


#---------------------VARITY_R

varity_1 = VARITY_R.loc[
    (VARITY_R["aa_ref"] == "R") &
    (VARITY_R["aa_alt"] == "H") &
    (VARITY_R["aa_pos"] == 170),
    "VARITY_R"].values[0]

varity_2 = VARITY_R.loc[
    (VARITY_R["aa_ref"] == "D") &
    (VARITY_R["aa_alt"] == "Y") &
    (VARITY_R["aa_pos"] == 836),
    "VARITY_R"].values[0]

varity_3 = VARITY_R.loc[
    (VARITY_R["aa_ref"] == "I") &
    (VARITY_R["aa_alt"] == "M") &
    (VARITY_R["aa_pos"] == 807),
    "VARITY_R"].values[0]

varity_4 = VARITY_R.loc[
    (VARITY_R["aa_ref"] == "F") &
    (VARITY_R["aa_alt"] == "C") &
    (VARITY_R["aa_pos"] == 508),
    "VARITY_R"].values[0]

varity_5 = VARITY_R.loc[
    (VARITY_R["aa_ref"] == "V") &
    (VARITY_R["aa_alt"] == "I") &
    (VARITY_R["aa_pos"] == 562),
    "VARITY_R"].values[0]

varity_6 = VARITY_R.loc[
    (VARITY_R["aa_ref"] == "T") &
    (VARITY_R["aa_alt"] == "I") &
    (VARITY_R["aa_pos"] == 1053),
    "VARITY_R"].values[0]


#==================================================plot



fig, axes = plt.subplots(2, 2, figsize=(10, 8), sharex=True, sharey=True)

# Common X values (% WT function)
x_vals = [
    func_percentage_1,
    func_percentage_2,
    func_percentage_3,
    func_percentage_4,
    func_percentage_5,
    func_percentage_6
]

# ---------- AlphaMissense ----------
axes[0, 0].scatter(
    x_vals,
    [
        alphamissense_1,
        alphamissense_2,
        alphamissense_3,
        alphamissense_4,
        alphamissense_5,
        alphamissense_6
    ],
    s=80
)
axes[0, 0].set_title("AlphaMissense", pad=18)

# ---------- MetaRNN ----------
axes[0, 1].scatter(
    x_vals,
    [
        metarnn_1,
        metarnn_2,
        metarnn_3,
        metarnn_4,
        metarnn_5,
        metarnn_6
    ],
    s=80
)
axes[0, 1].set_title("MetaRNN", pad=18)

# ---------- EVE ----------
axes[1, 0].scatter(
    x_vals,
    [
        eve_1,
        eve_2,
        eve_3,
        eve_4,
        eve_5,
        eve_6
    ],
    s=80
)
axes[1, 0].set_title("EVE", pad=18)

# ---------- VARITY_R ----------
axes[1, 1].scatter(
    x_vals,
    [
        varity_1,
        varity_2,
        varity_3,
        varity_4,
        varity_5,
        varity_6
    ],
    s=80
)
axes[1, 1].set_title("VARITY_R", pad=18)

# ---------- Common formatting ----------
for ax in axes.flatten():
    ax.axvline(x=75, linestyle="--", color="gray", linewidth=1)
    ax.set_ylim(0, 1)

fig.supxlabel("% Wild-Type CFTR Function")
fig.supylabel("Predicted Pathogenicity Score")
fig.suptitle("VEP predictions vs CFTR functional evidence", fontsize=14)

# Add spacing between panels
plt.subplots_adjust(wspace=0.25, hspace=0.35)

plt.show()








