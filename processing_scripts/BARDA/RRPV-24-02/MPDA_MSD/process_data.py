## ---------------------------------------------------------------------------##
# Author: Beatrix Haddock
# Date: 2026-12-07
# Purpose: Process BARDA binding ab via MSD
## ---------------------------------------------------------------------------##

import pandas as pd
import numpy as np
import os
from datetime import date

import sdmc_tools.process as sdmc_tools
import sdmc_tools.access_ldms as access_ldms

path = '/trials/barda/p009/data/LabData/MSD/submitted_by_lab/RRPV-24-02_PPDVAC167_UB_20261203_v1.csv'
df = pd.read_csv(path)

# ONCE RECON FILE UPLOADED, USE IT TO CHECK FOR SAMPLE COMPLETENESS (rewrite check below so its not just subject) -------------------------- #
# recon = pd.read_csv('/networks/vtn/lab/SDMC_labscience/studies/BARDA/RRPV-24-02/assays/Binding_Ab_via_MSD/RECON_FILE_TO_BE_UPLOADED.csv')
# assert len(set(df.SUBJECT).symmmetric_difference(recon.SUBJECT)) == 0


# first, ensure that all rows with a decimal have two trailing zeros.
# then, clip the decimal + trailing zeros

assert df.loc[(df.RESULT.notna()) & (df.RESULT.str.contains("\."))].RESULT.str[-3:].unique() == np.array(['.00'])
df.loc[(df.RESULT.notna()) & (df.RESULT.str.contains("\.")),'RESULT'] = df.loc[(df.RESULT.notna()) & (df.RESULT.str.contains("\."))].RESULT.str[:-3]

def _assert_none_bad(df: pd.DataFrame, bad: pd.Series, col: str) -> None:
    if bad.any():
        examples = df.loc[bad, col].astype(str).value_counts().head(10).to_dict()
        raise AssertionError(f"{bad.sum()} bad row(s) in {col!r}; examples: {examples}")


## checks against DTA
assert df.PROTOCOL.unique() == np.array(['RRPV-24-02'])

# def check_subject(df: pd.DataFrame) -> pd.Series:
#     """SUBJECT must be '<SITE>-NNNN', using each row's own SITE_ID."""
#     subj = df["SUBJECT"].astype("string")
#     site = df["SITE"].astype("string").str.strip()

#     has_4_digit_suffix = subj.str.fullmatch(r".+-\d{4}").fillna(False).astype(bool)
#     prefix_matches = (subj.str[:-5] == site).fillna(False).astype(bool)  # drop "-NNNN"

#     bad = ~(has_4_digit_suffix & prefix_matches)
#     if bad.any():
#         examples = df.loc[bad, ["SITE", "SUBJECT"]].head(10).to_dict("records")
#         raise AssertionError(f"{bad.sum()} bad row(s) in 'SUBJECT'; examples: {examples}")
#     return bad
# check_subject(df)

# print out subjects whose prefix doesnt match site
df.loc[(df.SUBJECT.str[:3]!=df.SITE.astype(str)),['SUBJECT','SITE']].drop_duplicates()

# barcode length does not match length in 'data example' from DTA, but i wouldnt have necessarily expected this length to match
df.BARCODE.unique().tolist()

assert df[['BARCODE','ANALYTE']].drop_duplicates().shape[0] == df.shape[0]

# visit codes match DTA
assert np.all(df.VISIT.isin(['V1D1', 'V2D31', 'V3D91', 'V4D181', 'V5D366', 'ET', 'Unscheduled [X]']))

# check datetime format
parsed = pd.to_datetime(df.COLLECT_DATE, format="%Y-%m-%d", errors="coerce")
assert parsed.notna().all()

# check limits of quantitation
limits_from_dta = pd.DataFrame({
    'ANALYTE':[
        'VAC167_ECL_SER_S',
        'VAC167_ECL_SER_LB.1',
        'VAC167_ECL_SER_N',
        'VAC167_ECL_SER_BA.2.86',
        'VAC167_ECL_SER_XBB.1.5v2',
        'VAC167_ECL_SER_KP.3',
        'VAC167_ECL_SER_JN.1v2',
        'VAC167_ECL_SER_KP.2',
        'VAC167_ECL_SER_B.1.617.2',
        'VAC167_ECL_SER_BA.5',
    ],
    'LLOQ':[
        420,
        465,
        725,
        690,
        875,
        570,
        665,
        615,
        740,
        525,
    ],
    'Analytical ULOQ':[
        692599,
        290681,
        1006443,
        371214,
        366762,
        362655,
        370831,
        382728,
        486991,
        305169,
    ],
    'Dynamic ULOQ':[
        63500000,
        11250000,
        44250000,
        16800000,
        21350000,
        13800000,
        16150000,
        14900000,
        45050000,
        31750000,
    ]
})
limits_check = df[['ANALYTE','LLOQ','Analytical ULOQ', 'Dynamic ULOQ']].drop_duplicates().merge(
    limits_from_dta,
    on='ANALYTE',
    suffixes=('_data', '_dta')
)
assert len(limits_check) == len(limits_from_dta)
assert (limits_check.LLOQ_data!=limits_check.LLOQ_dta).sum() == 0
assert (limits_check['Analytical ULOQ_data']!=limits_check['Analytical ULOQ_dta']).sum() == 0
assert (limits_check['Dynamic ULOQ_data']!=limits_check['Dynamic ULOQ_dta']).sum() == 0

# examine
df.RESULT.unique()

# we didnt get any of these
assert len(df.loc[(df.RESULT.notna()) & (df.RESULT.str.contains(">")), ['RESULT','LLOQ','Analytical ULOQ', 'Dynamic ULOQ']].drop_duplicates()) == 0

# make sure this looks as expected
df.loc[(df.RESULT.notna()) & (df.RESULT.str.contains("<")), ['RESULT','LLOQ','Analytical ULOQ', 'Dynamic ULOQ']].drop_duplicates()

#The DTA does not say that 'nan' is a valid result value, but 'comments' says insufficient sample quantity so i have no questions
df.loc[(df.RESULT.isna()),['RESULT','RESULT_UNIT','COMMENTS']].drop_duplicates()

assert len(df.loc[~(df.RESULT_UNIT.isna() | df.RESULT_UNIT.isin(['AU/mL']))]) == 0
assert len(df.loc[df.RESULT_UNIT.isna() & df.RESULT.notna()]) == 0

assert len(df.loc[(df.COMMENTS.notna()) & ~(df.COMMENTS.isin(['UTP (Unable to Perform)']))]) == 0

col_rename = {
    'PROTOCOL': 'protocol',
    'MATRIX': 'spectype',
    'ANALYTE': 'analyte',
    'BARCODE': 'sample_id_lab',
    'SUBJECT': 'ptid',
    'SITE': 'site_id',
    'VISIT': 'visitno',
    'COLLECT_DATE': 'drawdt',
    'LLOQ': 'lloq',
    'Analytical ULOQ': 'uloq_analytical',
    'Dynamic ULOQ': 'uloq_dynamic',
    'RESULT': 'result',
    'RESULT_UNIT': 'result_units',
    'COMMENTS': 'comments_lab',
}

data = df.copy().rename(columns=col_rename)

data.head()

md = {
    'network':'BARDA',
    'specrole':'Sample',
    'upload_lab_id':'P8',
    'assay_lab_name':'PPD-BioA',
    'assay_type':'Binding Antibody',
    'assay_subtype':'MSD',
    'isotype':'IgG',
    'assay_precision':'Quantitative',
}

outputs = sdmc_tools.processing_minus_ldms(
    data,
    metadata_dict=md,
    input_data_path=path,
    cols_to_lower=True,
)

reorder = [
    'network',
    'protocol',
    'specrole',
    'sample_id_lab',
    'ptid',
    'visitno',
    'site_id',
    'drawdt',
    'spectype',
    'upload_lab_id',
    'assay_lab_name',
    'assay_type',
    'assay_subtype',
    'isotype',
    'analyte',
    'assay_precision',
    'result',
    'result_units',
    'lloq',
    'uloq_analytical',
    'uloq_dynamic',
    'comments_lab',
    'sdmc_processing_datetime',
    'sdmc_data_receipt_datetime',
    'input_file_name',
]
assert set(reorder).symmetric_difference(outputs.columns) == set()
outputs = outputs[reorder]

outputs.to_csv(
    "/networks/vtn/lab/SDMC_labscience/studies/BARDA/RRPV-24-02_Retail/assays/Binding_Ab_via_MSD/misc_files/data_processing/BARDA_RRPV-24-02_bindingMSD_processed_2026-12-09.txt",
    sep="\t",
    index=False
)


# check that for all samples with at least one result, there are 10 unique analytes
assert outputs.groupby('sample_id_lab').analyte.nunique().unique() == np.array([10])

summary_counts = outputs.pivot_table(
    index='ptid',
    columns=['visitno'],
    values='analyte',
    aggfunc='nunique'
).fillna(0)

summary_counts.to_excel(
    '/networks/vtn/lab/SDMC_labscience/studies/BARDA/RRPV-24-02_Retail/assays/Binding_Ab_via_MSD/misc_files/data_processing/RRPV-24-02_binding_ab_via_msd_data_summary_2026-12-09.xlsx'
)

# waiting for RECON file to make sure these are expected missing
summary_counts.sum(axis=1).loc[summary_counts.sum(axis=1) < 50].index
