# -*- coding: utf-8 -*-
"""
Created on Tue Jul  8 19:36:16 2025

@author: rkahncle
"""

import cobra
import os
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from cobra.flux_analysis import single_gene_deletion
#from escher import Builder
from cobra.io import load_json_model
#import plotly.express as px

#------ Setup & load Data

# set working directory
os.chdir(r"M:\Roxanne_local\Scripts\Hierarchical_Clustering")

# call the model
model = load_json_model("iML1515.json")

GOI_in_iML1515 = pd.read_csv(r"M:\Roxanne_local\Scripts\Genomescale_metabolic_models\Genes_of_interest_in_iML1515.csv")

# testing due to problems when running the function
gene_ids = GOI_in_iML1515["b_number"].tolist()

wt_df = model.optimize().to_frame()
results = []

for _, row in GOI_in_iML1515.iterrows():
    gene_id = row['b_number']
    gene_name = row['gene']
    print(gene_name)
    with model:
        model.genes.get_by_id(gene_id).knock_out()
        opt = model.optimize()
        res = opt.to_frame()
        res['gene_name'] = gene_name
        res['b_number'] = gene_id
        res['growth_rate'] = opt.objective_value
        res['delta_fluxes'] = sum(abs(res.fluxes-wt_df.fluxes))
        results.append(res)

df = pd.concat(results)

# Make a wide-format dataframe and plot as clustermap. Here, we will have to take care of 0 fluxes!
wide_df = df.reset_index().pivot_table(index = 'index', columns = 'gene_name', values = 'fluxes')
sns.clustermap(wide_df)
plt.show()

#---------------

# my version of the df
wide_df2 = df.reset_index().pivot_table(index= 'gene_name', columns = 'index', values = 'fluxes')

# save the df
wide_df2.to_csv('148_Flux_Summaries.csv', index=True)

sns.clustermap(wide_df2)
plt.show()

#----

# Get index names
index_labels = wide_df2.index.tolist()
print(index_labels)


#---------- slim down df

# delete all columns where the sum of the rows= 0
#df_cleaned = wide_df2.loc[:, df.sum(axis=0) != 0]
df_cleaned = wide_df2.loc[:, wide_df2.sum(axis=0) != 0]


df_cleaned.columns

sns.clustermap(df_cleaned)
plt.show()

#---------- slim down df to only immediate genes of interest

gene_list = ['acnB', 'acrA', 'acrB', 'atpA', 'atpB', 'atpC', 'atpD', 'atpE',
             'atpF', 'atpG', 'atpH', 'atpI','crr', 'cyaA',  'cyoA', 'cyoB',
             'cyoC', 'cyoD', 'cyoE', 'dcd', 'ftsI', 'gpsA',  'iscA', 'iscS',
             'iscU', 'lpd',  'malE', 'malF', 'malG', 'malP', 'mdh', 'nuoA',
             'nuoB', 'nuoC', 'nuoE', 'nuoF', 'nuoG', 'nuoH', 'nuoI', 'nuoJ',
             'nuoK', 'nuoL', 'nuoM', 'nuoN', 'ompA', 'ompC', 'sdhA', 'sdhB',
             'sdhC', 'sdhD', 'sucA', 'sucB', 'tolC',  'waaA', 'waaB',
             'waaC', 'waaF', 'waaG', 'waaJ', 'waaO', 'waaP', 'waaQ', 'waaS',
             'waaY', ]


# Convert to DataFrame
genes_df = pd.DataFrame(gene_list, columns=['gene'])

# If your main DataFrame uses gene names as index, reset it first
df_reset = df_cleaned.reset_index()

df_reset.columns

# make sure column names to merge are the same
df_reset =df_reset.rename(columns={'gene_name': 'gene'})


# Merge on the gene name column (adjust column name if needed)
merged_df = pd.merge(df_reset, genes_df, on='gene', how='inner')

# Optional: Set 'gene' back as index if needed
merged_df = merged_df.set_index('gene')

# delete all columns where the sum of the rows= 0
zero_sum_cols = merged_df.columns[merged_df.sum(axis=0) == 0]
merged_df.drop(columns=zero_sum_cols, inplace=True)

#---------------- cluster map

sns.clustermap(merged_df)

# Save it as a PNG file
plt.savefig("Flux_clusters_no0_only_GOI.png", dpi=300, bbox_inches='tight')

# show
plt.show()

# still too much fluff in the middle

#------------ set a cutoff threshold for absolute value and std deviation

#----- first need to determine cutoff via viusalization

# arrange fluxes by ascending or descending order and plot
# dropoff point is good cutoff

import matplotlib.pyplot as plt

# Compute max absolute change for each reaction
abs_change = merged_df.abs().max(axis=0).sort_values(ascending=False)

# Plot
plt.figure(figsize=(14, 4))
plt.plot(abs_change.values, marker='o', linestyle='-', alpha=0.6)
plt.title('Max Absolute Flux Change per Reaction')
plt.xlabel('Reactions (sorted)')
plt.ylabel('Max flux across knockouts')
plt.grid(True)
plt.show()

# cutoff is at around 100 reactions, absolute value as of about 2-5 upwards?

#-----------------

# Compute standard deviation per reaction
stds = merged_df.std(axis=0)

# Define thresholds to test
std_thresholds = [ 0.1, 0.2, 0.35, 0.5, 0.85, 1, 2, 3, 4,]

# Count how many reactions exceed each threshold
reaction_counts_std = [(stds > t).sum() for t in std_thresholds]

# Plot as bar chart
plt.figure(figsize=(6, 4))
plt.bar([str(t) for t in std_thresholds], reaction_counts_std, color='teal')
plt.title('Number of Reactions Above Standard Deviation Threshold')
plt.xlabel('Std Dev Threshold')
plt.ylabel('Count of Reactions')
plt.grid(True)
plt.show()

# standard deviation of 0.35-0.5 leads to around 100 reactions

#-----------------
# Compute std dev per reaction
stds = merged_df.std(axis=0).sort_values(ascending=False)

# Line plot: sorted stds
plt.figure(figsize=(12, 4))
plt.plot(stds.values, marker='o', linestyle='-', alpha=0.6)
plt.title('Standard Deviation of Flux per Reaction')
plt.xlabel('Reactions (sorted)')
plt.ylabel('Standard Deviation')
plt.grid(True)
plt.show()

# standard deviation dropps off similarly as to max. absolute value
# around 100 reactions have a standard deviation value over 0
# => should only focus on the 100 significant reactions

# distribution of std deviation
plt.figure(figsize=(8, 5))
plt.hist(stds, bins=80, color='teal', edgecolor='black')
plt.title('Distribution of Reaction Standard Deviations')
plt.xlabel('Standard Deviation')
plt.ylabel('Reaction Count')
plt.yscale('log')  # Helpful if the distribution is skewed
plt.grid(True)
plt.show()

# most reactions have standard deviation of 0
# most reactions can be deleted ignored safely



#----- Histogram to plot flux change magnitudes
plt.figure(figsize=(8, 5))
plt.hist(abs_change, bins=100, color='skyblue', edgecolor='gray')
plt.title('Distribution of Max Absolute Values')
plt.xlabel('Max Absolute Values')
plt.ylabel('Number of Reactions')
plt.yscale('log')  # Optional: makes skewed data easier to see
plt.grid(True)
plt.show()
# still lots of reaction (10^2) that are have valuesof around 0

#----------- Try different thresholds to find optimal and plot 
thresholds = [1e-8, 1e-6, 1e-4, 1e-2, 1, 2, 3, 4, 5]
reaction_counts = [(abs_change > t).sum() for t in thresholds]

plt.figure(figsize=(6, 4))
plt.bar([str(t) for t in thresholds], reaction_counts, color='coral')
plt.title('Number of Reactions Above Threshold')
plt.xlabel('Threshold')
plt.ylabel('Count')
plt.grid(True)
plt.show()

# looks like the optimal absolute value is around 2-3 to get around 100 reactions

# set threshold and see
# e.g., keep if absolute max values > 1e-5 AND std > 1e-6
mask = (merged_df.abs().max(axis=0) > 1e-5) & (merged_df.std(axis=0) > 1e-6)
filtered_df = merged_df.loc[:, mask]
# still have about 500 reactions so let's cut more

mask = (merged_df.abs().max(axis=0) > 1) & (merged_df.std(axis=0) > 1e-6)
filtered_df = merged_df.loc[:, mask]
# now have aroun 131 reactions
# let's plot and if need b reduce further

mas1 = (merged_df.abs().max(axis=0) > 1) & (merged_df.std(axis=0) > 1)
filtered_df_std = merged_df.loc[:, mas1]
# now only have 76 reactions if put std deviation and absolute value to 1


#------------ cluster map of significant reactions
sns.clustermap(filtered_df)

# Save it as a PNG file
plt.savefig("Flux_clusters_abs1_GOI_sig.png", dpi=300, bbox_inches='tight')

# show
plt.show()

#------
sns.clustermap(filtered_df_std)

# Save it as a PNG file
plt.savefig("Flux_clusters_abs1_std_dev1_GOI_sigg", dpi=300, bbox_inches='tight')

# show
plt.show()

#------------- increase thresholds a bit

mas2 = (merged_df.abs().max(axis=0) > 2) & (merged_df.std(axis=0) > 2)
filtered_df_2 = merged_df.loc[:, mas2]
# now only have 60 reactions left

#----- plot
sns.clustermap(filtered_df_2)

# Save it as a PNG file
plt.savefig("Flux_clusters_abs2_stddev2_GOI_sig", dpi=300, bbox_inches='tight')

# show
plt.show()

#-----

sns.clustermap(
    filtered_df_2,
    figsize=(16, 12),         # Adjust figure size to give labels room
    xticklabels=True,         # Show all column labels (reactions)
    yticklabels=True,         # Show all row labels (genes)
    cmap='vlag',             # Optional: nicer color palette
    dendrogram_ratio=(.1, .2) # Shrink dendrogram to make room for heatmap
)

# Save it as a PNG file
plt.savefig("Flux_clusters_absstddev2_GOI_sig_alllabels_vlag", dpi=300, bbox_inches='tight')

# show
plt.show()

#-----

sns.clustermap(
    filtered_df_2,
    figsize=(16, 12),         # Adjust figure size to give labels room
    xticklabels=True,         # Show all column labels (reactions)
    yticklabels=True,         # Show all row labels (genes)
    cmap='mako',             # Optional: nicer color palette
    dendrogram_ratio=(.1, .2) # Shrink dendrogram to make room for heatmap
)

# Save it as a PNG file
plt.savefig("Flux_clusters_absstddev2_GOI_sig_alllabels_mako", dpi=300, bbox_inches='tight')

# show
plt.show()

#------------------ increase threshold one more bit

mas5 = (merged_df.abs().max(axis=0) > 5) & (merged_df.std(axis=0) > 5)
filtered_df_5 = merged_df.loc[:, mas5]
# now only have 30 reactions left


mas3 = (merged_df.abs().max(axis=0) > 3) & (merged_df.std(axis=0) > 3)
filtered_df_3 = merged_df.loc[:, mas3]
# now only have 51 reactions left 

mas4 = (merged_df.abs().max(axis=0) > 4) & (merged_df.std(axis=0) > 4)
filtered_df_4 = merged_df.loc[:, mas4]
# now only have 44 reactions left

mas7 = (merged_df.abs().max(axis=0) > 4) & (merged_df.std(axis=0) > 7)
filtered_df_7 = merged_df.loc[:, mas7]
# now only have 44 reactions left

sns.clustermap(
    filtered_df_7,
    figsize=(16, 12),         # Adjust figure size to give labels room
    xticklabels=True,         # Show all column labels (reactions)
    yticklabels=True,         # Show all row labels (genes)
    cmap='vlag',             # Optional: nicer color palette
    dendrogram_ratio=(.1, .2) # Shrink dendrogram to make room for heatmap
)

# Save it as a PNG file
plt.savefig("Flux_clusters_abs4_stddev7_alllabels_vlag", dpi=300, bbox_inches='tight')


# show
plt.show()

#--------- low absolute values but high spread

mas8 = (merged_df.abs().max(axis=0) > 1) & (merged_df.std(axis=0) > 7)
filtered_df_8 = merged_df.loc[:, mas8]
# now only have 44 reactions left

sns.clustermap(
    filtered_df_8,
    figsize=(16, 12),         # Adjust figure size to give labels room
    xticklabels=True,         # Show all column labels (reactions)
    yticklabels=True,         # Show all row labels (genes)
    cmap='vlag',             # Optional: nicer color palette
    dendrogram_ratio=(.1, .2) # Shrink dendrogram to make room for heatmap
)

# Save it as a PNG file
plt.savefig("Flux_clusters_abs1_stddev7_alllabels_vlag", dpi=300, bbox_inches='tight')


# show
plt.show()


#---------------------- using all genes yet also threshold to limit

#---------- slim down df

# delete all columns where the sum of the rows= 0
df_cleaned = wide_df2.loc[:, df.sum(axis=0) != 0]

df_cleaned.columns

sns.clustermap(df_cleaned)
plt.show()
