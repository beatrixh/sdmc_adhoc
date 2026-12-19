## ---------------------------------------------------------------------------##
# Author: Beatrix Haddock
# Date: 10/12/2026
# Purpose: Process PNNL Proteomics data. Create qdata + adata
## ---------------------------------------------------------------------------##

import pandas as pd
import numpy as np
import os
import datetime

## read in pilot data ---------------------------------------------------------------------------##
prev = pd.read_csv(
    "/networks/cavd/Objective 4/GH-VAP/ID52-Frahm/Data/OHSU_omics/processed_by_sdmc/LCMS_Proteomics_processed_2025-03-11.txt",
    sep="\t",
)
prev_proteins = prev.Protein.str.split("|", expand=True)[1]

## read in dataset ---------------------------------------------------------------------------##
filepath = "/networks/cavd/Objective 4/GH-VAP/ID52-Frahm/Data/OHSU_omics/20261202-04/PNNL_Proteomics_Gates_mri_protein_groups_20261112_FINAL.xlsx"
data = pd.read_excel(
    filepath,
    sheet_name=None
)

## check if proteins from this data match proteins from pilot --------------------------------##
raw = data['pg_raw']
# len(set(raw.protein_group).intersection(prev_proteins))

# these each only appear once, even when nested with others --------------------------------##
proteins = raw.protein_group.str.split(";", expand=True)
proteins = proteins.melt().value.dropna()
assert proteins.value_counts().max() == 1

# pull out raw, normalized, and metadata, cast to long, merge  -------------------------------##
raw = data['pg_raw']
normalized = data['pg_normalized']
p_metadata = data['protein_metadata']
pnnl = data['pnnl_metadata']

assert pnnl.shape[0] == pnnl.sample_id.nunique()
assert raw.shape[0] == raw.protein_group.nunique()
assert p_metadata.shape[0] == p_metadata.protein_group.nunique()
assert normalized.shape[0] == normalized.protein_group.nunique()
assert set(raw.columns).symmetric_difference(normalized.columns) == set()

# cast normalized to long
melt_cols = normalized.columns.tolist()[2:]
id_vars = ['protein_group','genes']
normalized = normalized.melt(
    id_vars=id_vars,
    value_vars=melt_cols,
    var_name='sample_name',
    value_name='normalized_value'
)
normalized = normalized.loc[normalized.normalized_value.notna()]

# cast raw to long
raw = raw.melt(
    id_vars=id_vars,
    value_vars=melt_cols,
    var_name='sample_name',
    value_name='raw_value'
)
raw = raw.loc[raw.raw_value.notna()]
df = raw.merge(
    normalized,
    on=['protein_group','genes','sample_name']
)

assert len(df) == len(raw)
assert len(df) == len(normalized)

# ensure these are a full match
a = df[['protein_group','genes']].astype(str).agg("|".join, axis=1)
b = p_metadata[['protein_group','genes']].astype(str).agg("|".join, axis=1)
assert set(a).symmetric_difference(b) == set()

df = df.merge(
    p_metadata,
    on=['protein_group','genes'],
    how='left'
)

assert len(df) == len(raw)
assert set(df.sample_name).difference(pnnl.sample_id) == set()

# merge on metadata ------------------------------------------------------------- #
# set(pnnl.sample_id).difference(df.sample_name)
df = df.merge(
    pnnl.rename(columns={'sample_id':'sample_name'}),
    on='sample_name',
    how='left'
)

# merge on standard metadata ------------------------------------------------------------------------- #
id_map = pd.concat([df[['sample_name']], df.sample_name.str.split("_", expand=True)], axis=1)
id_map.columns = ['sample_name','ptid','visit_id']
id_map = id_map.loc[id_map.sample_name.str.contains("_")].drop_duplicates()
id_map.ptid = id_map.ptid.str[2:]
id_map["Visit"] = id_map.visit_id.map({'d0':'Day 0', 'd37':'Day 37', 'd180':'Month 6'})

df['Visit'] = df.sample_name.map(id_map.set_index('sample_name')['Visit'])
df['ptid'] = df.sample_name.map(id_map.set_index('sample_name')['ptid']).astype("Int64")

# define bioid: gene when its unique and available, else gene_protein_group when gene exists, else protein_group
uq_protein_per_gene = df.groupby('genes').protein_group.transform("nunique")

df['bioid'] = df.genes.copy()
df.loc[uq_protein_per_gene!=1, 'bioid'] = df.loc[uq_protein_per_gene!=1,['genes','protein_group']].astype(str).agg("|".join, axis=1)
df.loc[df.genes.isna(), 'bioid'] = df.loc[df.genes.isna(), 'protein_group']

# define sampleid
df['sampleid'] = df[['ptid','Visit']].astype(str).agg("|".join, axis=1)

# ensure bioid/protein_group are bijective
assert df["protein_group"].nunique(dropna=False) == df["bioid"].nunique(dropna=False) == len(df[["protein_group", "bioid"]].drop_duplicates())

# processing stamps
timestamp = datetime.datetime.fromtimestamp(os.path.getmtime(filepath)).date().isoformat()
sdmc_processing_datetime = datetime.datetime.now().replace(microsecond=0).isoformat()

std_metadata = pd.DataFrame({
    'network': ['GHDC'],
    'protocol': ['ID52-Frahm'],
    'assay_lab_name': ['OHSU/PNNL'],
    'assay_type': ['Proteomics'],
    'transform': ['linear'],
    'Unit': ['intensity'],
    'upload_date': [timestamp],
    'filename': [filepath.rpartition("/")[-1]],
    'LLOD': [0.0],
    'sdmc_processing_datetime':[sdmc_processing_datetime],
})

qdata = df.merge(std_metadata, how='cross')

# reorder columns
cols = [
    'network',
    'protocol',
    'assay_lab_name',
    'assay_type',
    'ptid',
    'Visit',
    'sampleid',
    'sample_name',
    'protein_group',
    'genes',
    'bioid',
    'normalized_value',
    'raw_value',
    'Unit',
    'transform',
    'LLOD',
    'entry_names',
    'descriptions',
    'uniprot_db',
    'n_accessions',
    'coverage_median',
    'single_hit_any',
    'contaminant',
    'human_contaminant_flag',
    'n_quant_study',
    'pct_detected_study',
    'n_quant_nist',
    'plate_var_frac',
    'b01_offset_log2',
    'batch_corrected',
    'in_matrices',
    'seer_plate',
    'seer_plate_barcode',
    'seer_date',
    'seer_well',
    'seer_load_ul',
    'peptide_yield_ng',
    'reconstitution_ul',
    'lc_queue_injection',
    'plate_acq_order',
    'acq_order',
    'acq_start',
    'raw_dataset_name',
    'raw_size_gb',
    'scan_count',
    'precursors',
    'peptides',
    'protein_groups',
    'errlog_spray',
    'errlog_ion_foil',
    'enzyme_frac',
    'skin_frac',
    'geyer_erythrocyte',
    'geyer_platelet',
    'geyer_coagulation',
    'fibrinogen_share_rel',
    'qc_action',
    'qc_reason',
    'sample_note',
    'upload_date',
    'filename',
    'sdmc_processing_datetime',
]

assert set(cols).symmetric_difference(qdata.columns) == set()
qdata = qdata[cols]

# misc checks ----------------------------------------------------------------------------------- #
# the count of genes/proteins per row should be the same. looks like there are two exceptions
pr_count = qdata.protein_group.str.count(";")
gene_count = qdata.genes.str.count(";")

qdata.loc[(qdata.genes.notna()) & (pr_count != gene_count), ['genes','protein_group']].drop_duplicates()

# distribution of proteins per protein_group
qdata[['protein_group']].drop_duplicates().protein_group.str.count(";").value_counts()

# CHECK IF SINGLE_HIT_ANY WOULD FILTER OUT MUCH
filter_check = qdata[['protein_group','single_hit_any','pct_detected_study']].drop_duplicates().copy()
filter_check['pct_above_20'] = filter_check.pct_detected_study < 80.

# # single hit any consistent per protein group (NOT per sample_name)
# filter_check.groupby(['protein_group'])['single_hit_any'].mean().value_counts()

# # pct_above_80 consistent per protein group
# filter_check.groupby(['protein_group'])['pct_above_20'].mean().value_counts()

filter_check = filter_check.groupby(['pct_above_20','single_hit_any']).protein_group.count().reset_index()

filter_check["pct_proteins"] = 100*filter_check.protein_group / filter_check.protein_group.sum()
filter_check = filter_check.rename(columns={"protein_group":"N_proteins"})
print(filter_check)

# COMPLETENESS CHECK ----------------------------------------------------------------------------------- #
ptid_list = pd.read_csv("/networks/cavd/Objective 4/GH-VAP/ID52-Frahm/Data/cc_adata/clinical/TB018_ptid_cc.csv")

print(qdata.groupby('ptid').Visit.nunique().value_counts())

assert set(qdata.ptid.dropna().astype(int).unique()).symmetric_difference(ptid_list.loc[ptid_list.full_set_ind==1.].ptid) == set()

assert len(qdata[['sample_name','protein_group']].drop_duplicates()) == len(qdata)

# genes with >1 protein_group / gene
qdata.loc[qdata.genes.isin(['COL18A1','KRT15']),['genes','protein_group']].drop_duplicates().sort_values(by='genes')

# proteins where gene is NaN
qdata.loc[(qdata.genes.isna()) & (qdata.protein_group.notna()),['genes','protein_group']].drop_duplicates()

# save to .txt ----------------------------------------------------------------------------------- #
savedir = '/networks/cavd/Objective 4/GH-VAP/ID52-Frahm/Data/OHSU_omics/20261202-04/processed_by_sdmc/'
qdata.to_csv(
    savedir + "PNNL_Proteomics_draft_qdata_processed_2026-12-18.txt",
    sep="\t",
    index=False
)

qdata_summary = qdata.loc[~qdata.sample_name.str.contains("NIST")].pivot_table(
    index='bioid',
    columns=['ptid','Visit'],
    values='normalized_value',
    aggfunc='count'
)
qdata_summary.to_excel(
    savedir + "PNNL_Proteomics_qdata_sample_summary.xlsx"
)

## PROCESS TO ADATA ------------------------------------------------------------------------------------ ##

# drop contam rows
# drop NIST rows
# drop a lot of the metadata -- check what we did last time
# exclude any protein_group with >= 20% missing samples

adata = qdata.copy()

# make sure contaminant flag agrees with protein_group names
assert (adata.protein_group.str.contains("Cont_") & ~adata.contaminant).sum() == 0
assert (~adata.protein_group.str.contains("Cont_") & adata.contaminant).sum() == 0

# filter out contaminant protein groups
adata = adata.loc[~(adata.contaminant)]

# make sure that n_quant_study accurately counts protein_group completeness across samples
tmp = adata.loc[~adata.sample_name.str.contains("NIST")]
tmp = tmp[['protein_group','n_quant_study','pct_detected_study']].drop_duplicates().merge(
    tmp.groupby('protein_group').sample_name.nunique().reset_index(), on='protein_group'
)
assert (tmp.n_quant_study != tmp.sample_name).sum() == 0

# proteins with less than 20pct missingness across samples
adata = adata.loc[adata.pct_detected_study >= 80]

# samples only
adata = adata.loc[~adata.sample_name.str.contains("NIST")]

# drop any single hit any proteins
adata.groupby('protein_group').single_hit_any.mean().unique()

# drop single_hit_any == True
adata = adata.loc[adata.single_hit_any==False]

# reformatting ------------------------------------------------- #
adata = adata.rename(columns={'normalized_value':'Value'})

adata_cols = [
    'ptid',
    'Visit',
    'sampleid',
    'sample_name',
    'protein_group',
    'genes',
    'bioid',
    'Value',
    'raw_value',
    'Unit',
    'transform',
    'LLOD',
    'n_quant_nist',
    'plate_var_frac',
    'b01_offset_log2',
    'batch_corrected',
    'qc_action',
    'qc_reason',
    'sample_note',
    'upload_date',
    'filename',
]
adata = adata[adata_cols]

# save to .txt ----------------------------------------------------- ##
savedir = '/networks/cavd/Objective 4/GH-VAP/ID52-Frahm/Data/OHSU_omics/20261202-04/processed_by_sdmc/'
adata.to_csv(
    savedir + "PNNL_Proteomics_draft_adata_processed_2026-12-18.txt",
    sep="\t",
    index=False
)

adata_summary = adata.loc[~adata.sample_name.str.contains("NIST")].pivot_table(
    index='bioid',
    columns=['ptid','Visit'],
    values='Value',
    aggfunc='count'
)
adata_summary.to_excel(
    savedir + "PNNL_Proteomics_adata_sample_summary.xlsx"
)

adata_summary

# examine data missingness ----------------------------------------------------- ##
# import matplotlib.pyplot as plt

# missings = data['pg_raw'].copy()
# missings['protein_gene'] = missings[['protein_group','genes']].astype(str).agg("|".join, axis=1)
# id_cols = [i for i in missings.columns if i[:2]=='id']
# missings = missings[['protein_gene'] + id_cols]
# missings = missings.set_index('protein_gene').isna().sum(axis=1).rename("n").reset_index()
# missings['pct'] = 100*missings.n / len(id_cols)
# missings = missings.sort_values(by='pct')

# fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4))

# ax1.hist(missings.pct, bins=np.linspace(0, 100, 30))
# ax1.set_xlabel("Pct of ptid-visits missing per gene")
# ax1.set_ylabel("Count of protein_genes")

# ax2.plot(missings.pct, np.arange(1, len(missings)+1)/len(missings))
# ax2.set_xlabel("Percent of ptid-visits missing per protein_gene")
# ax2.set_ylabel("Proportion of protein_genes\n with <=x% missingness")

# plt.show()

# missings = data['pg_raw'].copy()
# missings['protein_gene'] = missings[['protein_group','genes']].astype(str).agg("|".join, axis=1)
# id_cols = [i for i in missings.columns if i[:2]=='id']
# missings = missings[['protein_gene'] + id_cols]
# missings = missings.isna().sum().rename("n").iloc[1:].reset_index()
# missings['pct'] = 100*missings.n / len(data['pg_raw'])
# missings = missings.sort_values(by='pct')

# fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4))

# ax1.hist(missings.pct, bins=np.linspace(0, 100, 30))
# ax1.set_xlabel("Pct of protein_genes missing per ptid-visit")
# ax1.set_ylabel("Count of ptid-visits")

# ax2.plot(missings.pct, np.arange(1, len(missings)+1)/len(missings))
# ax2.set_xlabel("Percent of protein_genes missing per ptid-visit")
# ax2.set_ylabel("Proportion of ptid-visits\n with <=x% missingness")

# plt.show()