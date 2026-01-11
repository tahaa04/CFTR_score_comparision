import pandas as pd
import matplotlib.pyplot as plt

MetaRNN170 = pd.read_csv("MetaRNN_CFTR_ p.Arg170His/dbnsfp_v5.3.1c_all_transcripts_2026-01-06_16_15_47.csv") 

MetaRNN836 = pd.read_csv("MetaRNN_CFTR_ p.Asp836Tyr/dbnsfp_v5.3.1c_all_transcripts_2026-01-06_16_20_31.csv")

MetaRNN508 = pd.read_csv("MetaRNN_CFTR_ p.Phe508Cys/dbnsfp_v5.3.1c_all_transcripts_2026-01-06_16_25_08.csv")

MetaRNN562 = pd.read_csv("MetaRNN_CFTR_ p.Val562Ile/dbnsfp_v5.3.1c_all_transcripts_2026-01-06_16_27_03.csv")

MetaRNN807 = pd.read_csv("MetaRNN_CFTR_ p.Ile807Met/dbnsfp_v5.3.1c_all_transcripts_2026-01-06_16_23_00.csv")

MetaRNN1053 = pd.read_csv("MetaRNN_CFTR_p.Thr1053Ile/dbnsfp_v5.3.1c_all_transcripts_2026-01-06_15_13_02.csv")

Alphamissense = pd.read_csv("AlphaMissense-Search-P13569.tsv", sep="\t")

EVE = pd.read_csv("CFTR_HUMAN_EVE.csv")

VARITY_R = pd.read_csv("CFTR[P13569]_1-1000_VARITY_R_20260106103753162358.csv")

#the 6 variants are denotes [1] through [6] :

# [1] CFTR_ p.Arg170His

metarnn_1 = MetaRNN170.loc[
    MetaRNN170["MANE"] == "Select","MetaRNN_score"].values[0]

alphamissense_1 =  Alphamissense.loc[Alphamissense["protein variant"] == "p.Arg170His","pathogenicity score"].values[0]

eve_1 = EVE.loc[
    (EVE["wt_aa"] == "R") &
    (EVE["position"] == 170) &
    (EVE["mt_aa"] == "H"),
    "EVE_scores_ASM"
].values[0]

varity_1 = VARITY_R.loc[
    (VARITY_R["aa_ref"] == "R") &
    (VARITY_R["aa_alt"] == "H") &
    (VARITY_R["aa_pos"] == 170),
    "VARITY_R"].values[0]

func_percentage = 150.4


scores = {
    "MetaRNN": metarnn_1,
    "AlphaMissense": alphamissense_1,
    "EVE": eve_1,
    "VARITY_R": varity_1
}

# Prepare plotting
predictors = list(scores.keys())
values = list(scores.values())

plt.figure(figsize=(7, 4))

plt.scatter(predictors, values, s=100)

plt.axhline(
    y=0.5,
    color="gray",
    linestyle="--",
    linewidth=1,
    label="Typical pathogenicity threshold"
)

plt.ylim(0, 1)
plt.ylabel("Predicted pathogenicity score")
plt.title(
    f"Predicted pathogenicity for CFTR p.Arg170His\n"
    f"Experimental function = {func_percentage:.1f}% WT"
)

plt.legend()
plt.tight_layout()
plt.show()
