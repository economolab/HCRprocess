# -*- coding: utf-8 -*-
"""

"""

import anndata as ad
import numpy as np
import pandas as pd

from ABC_toolbox import ABC_utils, cell_funcs

import matplotlib as mpl
import matplotlib.pyplot as plt

import scvi
import scanpy.external as sce

import os
from anndata import AnnData

import tifffile
from ABC_toolbox import ABC_plot
from tqdm import tqdm

from analysis_utils import load_data, filter_data, img_utils, mnn
from scipy.stats.mstats import winsorize
from scipy import stats
from scipy.stats import wasserstein_distance
from collections import Counter
import scanpy as sc
from sklearn.ensemble import GradientBoostingClassifier

mpl.rcParams['image.composite_image'] = False
plt.rcParams['svg.fonttype'] = 'none'

# %%

exp_dir = 'D:\\2026-10-30_contra_1'
cell_df = pd.read_csv(os.path.join(exp_dir,'cell_mat.csv'), index_col=0)


genes = ['slc17a6_b', 'slc32a1_b', 'slc5a7_b', 'phox2b', 'ralyl', 'tenm2', 
         'ebf3', 'pcp4', 'tshz2', 'alcam', 'celf2', 'meis2', 'robo1', 
         'syt1', 'zfhx3', 'rph3a', 'snap25-atp1b1']

# median_count_for_count_genes = np.median(np.median(cell_df[genes[3:-2]].to_numpy(), axis=0))
# rph3a_median = np.median(cell_df['rph3a'].values)
# snap_median = np.median(cell_df['snap25-atp1b1'].values)
# rph3a_correction_factor = (median_count_for_count_genes / rph3a_median)
# snap_correction_factor = (median_count_for_count_genes / snap_median)
# cell_df['rph3a'] = cell_df['rph3a'].values * rph3a_correction_factor
# cell_df['snap25-atp1b1'] = cell_df['snap25-atp1b1'] * snap_correction_factor

cell_df_genes = cell_df[genes]

HCR_exp = cell_df_genes.to_numpy()
HCR_genes = cell_df_genes.columns
HCR_genes = [gene.capitalize() for gene in HCR_genes]
HCR_genes = HCR_genes[3:]
HCR_exp = HCR_exp[:,3:]
HCR_exp = HCR_exp.astype(float)

cht_group = ['242 PGRNd Dmbx1 Glut', '252 DMX VII Tbx20 Chol', '261 HB Calcb Chol']
vgat_group = ['264 PRNc Otp Gly-Gaba','266 PRNc Prox1 Brs3 Gly-Gaba','278 NLL Gata3 Gly-Gaba',
              '282 POR Spp1 Gly-Gaba','283 PRP Otp Gly-Gaba','285 MY Lhx1 Gly-Gaba',
              '287 MV-SPIV-PRP Dmbx1 Gly-Gaba','290 MY Prox1 Lmo7 Gly-Gaba','299 MARN-PPY Ngfr Gly-Gaba',
              '300 PARN-MDRNd-NTS Gbx2 Gly-Gaba','301 MV Nr4a2 Gly-Gaba','302 MV Xdh Gly-Gaba',
              '303 IRN Dmbx1 Pax2 Gly-Gaba','304 NTS-PARN Neurod2 Gly-Gaba','306 SPVI-SPVC Sall3 Lhx1 Gly-Gaba',
              '308 DCO Il22 Gly-Gaba']
vglut_group = ['224 PCG-PRNr Vsx2 Nkx6-1 Glut','225 PRNc-NI-SG-RPO Vsx2 Nr4a2 Glut',
               '226 PRNc-PARN Tlx1 Glut','228 PSV Pvalb Lhx2 Glut','229 PB-NTS Phox2b Ebf3 Lmx1b Glut',
               '230 PRNr Otp Nfib Glut','233 NLL-SOC Spp1 Glut','235 PG-TRN-LRN Fat2 Glut',
               '236 IRN Vip Glut','237 PRP-NI-PRNc-GRN Otp Glut','238 NTS Phox2b Glut','243 PGRN-PARN-MDRN Hoxb5 Glut',
               '245 SPVI-SPVC Tlx3 Ebf3 Glut','246 CU-ECU-SPVI Foxb1 Glut','247 MV-SPIV Phox2b Ebf3 Lbx1 Glut',
               '254 VCO Mafa Meis2 Glut','255 SPVO Mafa Meis2 Glut']
phox2b_group_st = ['0936 PRNc-PARN Tlx1 Glut_2', '0937 PRNc-PARN Tlx1 Glut_3', '0944 PB-NTS Phox2b Ebf3 Lmx1b Glut_2',
                '0959 NTS Phox2b Glut_1', '0967 NTS Phox2b Glut_9', '0968 NTS Phox2b Glut_10', 
                '0992 MV-SPIV Phox2b Ebf3 Lbx1 Glut_1', '0993 MV-SPIV Phox2b Ebf3 Lbx1 Glut_2',
                '1007 NTS Dbh Glut_4', '1010 DMX VII Tbx20 Chol_1']
phox2b_group_c = ['4386 PGRN-PARN-MDRN Hoxb5 Glut_6', '4395 PGRN-PARN-MDRN Hoxb5 Glut_6',
                  '4402 PGRN-PARN-MDRN Hoxb5 Glut_7', '4402 PGRN-PARN-MDRN Hoxb5 Glut_7']

nt_group_dict = {'cht': cht_group, 'vgat': vgat_group, 'vglut': vglut_group}

cell_df['nt_group'] = np.repeat('None', len(cell_df))
cht_bool = (cell_df['slc5a7_b'] == 1)
cell_df.loc[cht_bool, 'nt_group'] = 'cht'
vgat_bool = (cell_df['slc32a1_b'] == 1) & (cell_df['nt_group'] == 'None')
cell_df.loc[vgat_bool, 'nt_group'] = 'vgat'
vglut_bool = (cell_df['slc17a6_b'] == 1) & (cell_df['nt_group'] == 'None')
cell_df.loc[vglut_bool, 'nt_group'] = 'vglut'

cell_df['class'] = np.repeat('None', len(cell_df))
cell_df['subclass'] = np.repeat('None', len(cell_df))
cell_df['supertype'] = np.repeat('None', len(cell_df))
cell_df['cluster'] = np.repeat('None', len(cell_df))


#%%

def roll_data():

    local_data_dir = r'C:\Users\jpv88\Documents\GenePicker9001_data'
    meta = pd.read_csv(os.path.join(local_data_dir, "antIRN-PARN-scRNAseq-meta.csv"), low_memory=False)
    exp = np.load(os.path.join(local_data_dir, "antIRN-PARN-scRNAseq-raw.npy"))
    freqs = pd.read_pickle(os.path.join(local_data_dir, "antIRN-PARN-MERFISH-freqs.pkl"))
    
    k_overrides = {'Phox2b': 9,
                   'Ralyl': 1,
                   'Tenm2': 1,
                   'Ebf3': 7,
                   'Pcp4': 2,
                   'Tshz2': 2,
                   'Alcam': 2,
                   'Celf2': 2,
                   'Meis2': 2,
                   'Robo1': 1,
                   'Syt1': 1,
                   'Zfhx3': 2,
                   'Rph3a': 1,
                   'Snap25': 1,
                   'Atp1b1': 1}
    
    ABC_genes = list(ABC_utils.load_gene('scRNAseq'))
    exp_super, meta_super = cell_funcs.boot_super_gene_k(exp, meta, k_overrides, ABC_genes, boot_factor=5)
    boot_mat, boot_meta = cell_funcs.bootstrap_scRNAseq(meta_super, exp_super, freqs, n=10000)
    
    ABC_gene_idx = [ABC_genes.index(gene) for gene in HCR_genes[:-1]]
    ABC_gene_idx.append(ABC_genes.index('Snap25'))
    ABC_gene_idx.append(ABC_genes.index('Atp1b1'))
    
    boot_mat = boot_mat[:,ABC_gene_idx]
    kept = boot_mat[:, :-2]
    snap25 = boot_mat[:, -2]
    atp1b1 = boot_mat[:, -1]
    summed = snap25 + atp1b1
    summed_col = summed.reshape(-1, 1)
    boot_mat = np.hstack((kept, summed_col))
    # trimmed_means_boot = stats.trim_mean(boot_mat, 0.1, axis=0)
    # iqr_boot = stats.iqr(boot_mat, axis=0)
    
    scale_opts = []
    # scale_opts_tm = []
    # scale_opts_iqr = []
    scales = np.linspace(0.1, 10, 1000)
    for idx in tqdm(np.arange(HCR_exp.shape[1])[:-2]):
    
        emds = []
        # d_trimmed_means = []
        # d_iqr = []
        for s in scales:
            scaled_exp = HCR_exp[:,idx] * s
            emds.append(wasserstein_distance(np.log1p(scaled_exp), np.log1p(boot_mat[:,idx])))
            # emds.append(wasserstein_distance(scaled_exp, boot_mat[:,idx]))
            # d_trimmed_means.append(abs(stats.trim_mean(scaled_exp, 0.1, axis=0) - trimmed_means_boot[idx]))
            # d_iqr.append(abs(stats.iqr(scaled_exp, axis=0) - iqr_boot[idx]))
            
        scale_opts.append(scales[np.argmin(emds)])
        # scale_opts_tm.append(scales[np.argmin(d_trimmed_means)])
        # scale_opts_iqr.append(scales[np.argmin(d_iqr)])
        
    scale_opts_dff = []
    scales = np.linspace(0.0001, 1, 10000)
    for idx in tqdm(np.arange(HCR_exp.shape[1])[-2:]):
    
        emds = []
        for s in scales:
            scaled_exp = HCR_exp[:,idx] * s
            emds.append(wasserstein_distance(scaled_exp, boot_mat[:,idx]))
            
        scale_opts_dff.append(scales[np.argmin(emds)])
        
    scale_opts.extend(scale_opts_dff)
    
    HCR_exp_LS = HCR_exp * scale_opts
    HCR_exp_LS = np.round(HCR_exp_LS.astype(float)).astype(np.uint16)
    
    # HCR_exp_corr = mnn.mnn_correct(boot_mat, HCR_exp_LS, k=5)
    # HCR_exp_corr[HCR_exp_corr < 0] = 0
    # HCR_exp_corr = np.round(HCR_exp_corr).astype(np.uint16)
    
    X = np.concatenate([boot_mat, HCR_exp_LS], axis=0)
    adata = AnnData(X)
    adata.var_names = HCR_genes
    adata.obs["batch"] = ["ABC"] * boot_mat.shape[0] + ["HCR"] * HCR_exp_LS.shape[0]
    sc.pp.normalize_total(adata)
    
    HCR_exp_LS = np.round(adata[adata.obs["batch"] == 'HCR'].X).astype(np.uint16)
    boot_mat = np.round(adata[adata.obs["batch"] == 'ABC'].X).astype(np.uint16)
    
    return HCR_exp_LS, boot_mat, boot_meta

#%%

from sklearn.ensemble import RandomForestClassifier

def predict_clu(cell_df, HCR_mat, boot_mat, boot_meta, target_nt_group, nt_group_dict,
                do_supertype=True, do_cluster=True, use_subclass=False, use_supertype=False):
    
    if not use_subclass:
        subclasses = nt_group_dict[target_nt_group]
        
        boot_keep = np.isin(boot_meta['subclass'], subclasses)
        # clf = RandomForestClassifier(class_weight='balanced_subsample')
        clf = GradientBoostingClassifier()
        clf.fit(np.log1p(boot_mat[boot_keep]), boot_meta.loc[boot_keep, 'subclass'].values)
        
        cell_df_keep = (cell_df['nt_group'] == target_nt_group)
        HCR_exp_target = HCR_mat[cell_df_keep,:]
        cell_df.loc[cell_df_keep, 'subclass'] = clf.predict(np.log1p(HCR_exp_target))
    
    if do_supertype and not use_supertype:
        for subclass in np.unique(cell_df['subclass'][cell_df['nt_group'] == target_nt_group]):
            
            boot_keep = (boot_meta['subclass'] == subclass)
            clf = GradientBoostingClassifier()
            clf.fit(boot_mat[boot_keep], boot_meta[boot_keep]['supertype'].values)
            
            cell_df_keep = (cell_df['subclass'] == subclass)
            HCR_exp_target = HCR_mat[cell_df_keep,:]
            cell_df.loc[cell_df_keep, 'supertype'] = clf.predict(HCR_exp_target)
        
    if do_cluster:
        for supertype in np.unique(cell_df['supertype'][cell_df['nt_group'] == target_nt_group]):
            
            boot_keep = (boot_meta['supertype'] == supertype)
            clf = GradientBoostingClassifier()
            # clf = RandomForestClassifier(class_weight='balanced_subsample')
            clf.fit(boot_mat[boot_keep], boot_meta[boot_keep]['cluster'].values)
            
            cell_df_keep = (cell_df['supertype'] == supertype)
            HCR_exp_target = HCR_mat[cell_df_keep,:]
            cell_df.loc[cell_df_keep, 'cluster'] = clf.predict(HCR_exp_target)
        
    return cell_df

def vote(guesses):
    return Counter(guesses).most_common(1)[0][0]

#%%
        
putative_labels = [[] for _ in range(len(cell_df))]
for _ in range(5):
    
    HCR_exp_LS, boot_mat, boot_meta = roll_data()
        
    cell_df = predict_clu(cell_df, HCR_exp_LS, boot_mat, boot_meta, 'cht', nt_group_dict, do_supertype=False, do_cluster=False)
    cell_df = predict_clu(cell_df, HCR_exp_LS, boot_mat, boot_meta, 'vglut', nt_group_dict, do_supertype=False, do_cluster=False)
    cell_df = predict_clu(cell_df, HCR_exp_LS, boot_mat, boot_meta, 'vgat', nt_group_dict, do_supertype=False, do_cluster=False)
    
    for lst, val in zip(putative_labels, cell_df['subclass']):
        lst.append(val)
        
labels = [vote(g) for g in putative_labels]
cell_df['subclass'] = labels

putative_labels = [[] for _ in range(len(cell_df))]
for _ in range(5):
    
    HCR_exp_corr, boot_mat, boot_meta = roll_data()
        
    cell_df = predict_clu(cell_df, HCR_exp_corr, boot_mat, boot_meta, 'cht', nt_group_dict, do_supertype=True, use_subclass=True, do_cluster=False)
    cell_df = predict_clu(cell_df, HCR_exp_corr, boot_mat, boot_meta, 'vglut', nt_group_dict, do_supertype=True, use_subclass=True, do_cluster=False)
    cell_df = predict_clu(cell_df, HCR_exp_corr, boot_mat, boot_meta, 'vgat', nt_group_dict, do_supertype=True, use_subclass=True, do_cluster=False)
    
    for lst, val in zip(putative_labels, cell_df['supertype']):
        lst.append(val)
        
labels = [vote(g) for g in putative_labels]
cell_df['supertype'] = labels

putative_labels = [[] for _ in range(len(cell_df))]
for _ in range(5):
    
    HCR_exp_corr, boot_mat, boot_meta = roll_data()
        
    cell_df = predict_clu(cell_df, HCR_exp_corr, boot_mat, boot_meta, 'cht', nt_group_dict, do_supertype=False, use_subclass=True, do_cluster=True, use_supertype=True)
    cell_df = predict_clu(cell_df, HCR_exp_corr, boot_mat, boot_meta, 'vglut', nt_group_dict, do_supertype=False, use_subclass=True, do_cluster=True, use_supertype=True)
    cell_df = predict_clu(cell_df, HCR_exp_corr, boot_mat, boot_meta, 'vgat', nt_group_dict, do_supertype=False, use_subclass=True, do_cluster=True, use_supertype=True)
    
    for lst, val in zip(putative_labels, cell_df['supertype']):
        lst.append(val)
        
labels = [vote(g) for g in putative_labels]
cell_df['cluster'] = labels

#%%

import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

plt.rcdefaults()
plt.rcParams.update({
    "axes.linewidth": 1.5,
    "xtick.major.width": 1.5,
    "ytick.major.width": 1.5,
    "xtick.major.size": 5,
    "ytick.major.size": 5,
    "axes.xmargin": 0,   # bars run edge to edge, no side padding
})

ks = (np.arange(15) + 1)
idxs = {0: 'Phox2b', 3: 'Ebf3'}
# idxs = {10: 'Syt1', 6: 'Alcam'}

local_data_dir = r'C:\Users\jpv88\Documents\GenePicker9001_data'
meta = pd.read_csv(os.path.join(local_data_dir, "antIRN-PARN-scRNAseq-meta.csv"), low_memory=False)
exp = np.load(os.path.join(local_data_dir, "antIRN-PARN-scRNAseq-raw.npy"))
freqs = pd.read_pickle(os.path.join(local_data_dir, "antIRN-PARN-MERFISH-freqs.pkl"))


for k in ks:
    
    exp_super, meta_super = cell_funcs.boot_super(exp, meta, k=k, boot_factor=5)
    boot_mat, boot_meta = cell_funcs.bootstrap_scRNAseq(meta_super, exp_super, freqs, n=10000)

    ABC_genes = list(ABC_utils.load_gene('scRNAseq'))
    ABC_gene_idx = [ABC_genes.index(gene) for gene in HCR_genes[:-2]]
    boot_mat = boot_mat[:,ABC_gene_idx]
    
    for idx in idxs.keys():
        
        a, b = HCR_exp[:, idx], boot_mat[:, idx]
        pooled = np.concatenate([a, b])
        bins = np.histogram_bin_edges(pooled, bins=60)
        
        c_a, c_b = "#4C72B0", "#DD8452"
        
        def draw(ax):
            ax.hist(a, bins=bins, density=True, alpha=0.55, color=c_a,
                    edgecolor="white", linewidth=0.5, label="HCR")
            ax.hist(b, bins=bins, density=True, alpha=0.55, color=c_b,
                    edgecolor="white", linewidth=0.5, label="ABC")
            ax.spines[["top", "right"]].set_visible(False)
        
        fig, ax = plt.subplots(figsize=(8, 4.5), dpi=120)
        draw(ax)
        ax.grid(True, alpha=0.3, lw=1.2)
        ax.set_axisbelow(True)
        
        ax.set_xlabel("Counts", fontsize=16, labelpad=4)
        ax.set_ylabel("Density", fontsize=16, labelpad=4)
        # ax.set_title(f"{idxs[idx]}, k = {k}", fontsize=18, pad=8)
        ax.tick_params(labelsize=14, pad=3)
        ax.legend(frameon=False, fontsize=15, loc="lower right")
        
        # --- Inset: y-axis zoomed in on the tail ---
        h_a = np.histogram(a, bins=bins, density=True)[0]
        h_b = np.histogram(b, bins=bins, density=True)[0]
        tail_start = bins[2]  # adjust to where the big spike ends
        tail_max = max(h_a[2:].max(), h_b[2:].max())
        
        axins = inset_axes(ax, width="55%", height="50%", loc="upper right",
                           borderpad=0.8)
        draw(axins)
        axins.set_xlim(tail_start, bins[-1])
        axins.set_ylim(0, tail_max * 1.15)
        axins.tick_params(labelsize=11, pad=2)
        
        fig.tight_layout(pad=0.5)
        plt.show()

#%%

local_data_dir = r'C:\Users\jpv88\Documents\GenePicker9001_data'
meta = pd.read_csv(os.path.join(local_data_dir, "antIRN-PARN-scRNAseq-meta.csv"), low_memory=False)
exp = np.load(os.path.join(local_data_dir, "antIRN-PARN-scRNAseq-raw.npy"))
freqs = pd.read_pickle(os.path.join(local_data_dir, "antIRN-PARN-MERFISH-freqs.pkl"))

n_genes = HCR_exp.shape[1]
ks = [1,2,3,4,5,6,7,8,9,10]

runs = 10
Rs_list = []

for r in range(runs):
    
    print(r)
    
    Rs = np.zeros((len(ks), n_genes))
    
    for i, k in enumerate(ks):
    
        ABC_genes = list(ABC_utils.load_gene('scRNAseq'))
        exp_super, meta_super = cell_funcs.boot_super(exp, meta, k=k, boot_factor=5)
        boot_mat, boot_meta = cell_funcs.bootstrap_scRNAseq(meta_super, exp_super, freqs, n=10000)
        
        ABC_gene_idx = [ABC_genes.index(gene) for gene in HCR_genes[:-1]]
        ABC_gene_idx.append(ABC_genes.index('Snap25'))
        ABC_gene_idx.append(ABC_genes.index('Atp1b1'))
        
        boot_mat = boot_mat[:,ABC_gene_idx]
        kept = boot_mat[:, :-2]
        snap25 = boot_mat[:, -2]
        atp1b1 = boot_mat[:, -1]
        summed = snap25 + atp1b1
        summed_col = summed.reshape(-1, 1)
        boot_mat = np.hstack((kept, summed_col))
        
        for g in range(n_genes):
        
            q = np.linspace(0, 1, num=100)
            quantile_HCR = np.quantile(HCR_exp[:,g].astype(float), q)
            quantile_ABC = np.quantile(boot_mat[:,g], q)
            R = np.corrcoef(quantile_HCR, quantile_ABC)
            Rs[i,g] = (R[0,1])
        
        Rs_list.append(Rs)
        
Rs_stack = np.stack(Rs_list)
Rs_means = np.mean(Rs_stack, axis=0)
Rs_stds = np.std(Rs_stack, axis=0)

k1s = [12, 13]

genes = {12: "Rph3a", 13: "Snap25 + Atp1b1"}
colors = plt.cm.tab10.colors  # or e.g. ["#4C72B0", "#DD8452", "#55A868", "#C44E52"]

plt.rcParams.update({
    "font.size": 20,
    "axes.linewidth": 2.5,
    "xtick.major.width": 2.5,
    "ytick.major.width": 2.5,
    "xtick.major.size": 8,
    "ytick.major.size": 8,
})

fig, ax = plt.subplots(figsize=(11, 7), dpi=120)

for (idx, name), color in zip(genes.items(), colors):
    m = Rs_means[:, idx]
    s = Rs_stds[:, idx]
    ax.plot(ks, m, label=name, color=color, lw=5, marker="o", ms=11,
            markeredgecolor="white", markeredgewidth=1.5)
    ax.fill_between(ks, m - s, m + s, color=color, alpha=0.2, lw=0)

ax.set_xlabel("Supercell k", fontsize=26, labelpad=10)
ax.set_ylabel("Probability Plot Correlation Coefficient", fontsize=20, labelpad=10)
ax.set_title("Optimal supercell k = 1 (continuous genes)", fontsize=28, pad=18)

ax.tick_params(labelsize=22)
ax.grid(True, alpha=0.3, lw=1.5)
ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False, title="Gene", fontsize=22, title_fontsize=24, loc="best")

ax.set_xticks(np.arange(1, 11))
ax.set_xlim(0.5, 10.5)  # room so the first and last markers aren't clipped

fig.tight_layout()
plt.show()


#%%

norms_HCR = np.linalg.norm(HCR_exp.astype(np.uint16), axis=1, keepdims=True)
norms_boot = np.linalg.norm(boot_mat, axis=1, keepdims=True)

cell_df = predict_clu(cell_df, HCR_exp / norms_HCR, boot_mat / norms_boot, boot_meta, 'cht', nt_group_dict)
cell_df = predict_clu(cell_df, HCR_exp / norms_HCR, boot_mat / norms_boot, boot_meta, 'vglut', nt_group_dict)
cell_df = predict_clu(cell_df, HCR_exp / norms_HCR, boot_mat / norms_boot, boot_meta, 'vgat', nt_group_dict)

#%%

ABC_num_vglut = 5001
ABC_num_vgat = 3543
ABC_vglut = 5001 / (3543 + 5001)
ABC_vgat = 3543 / (3543 + 5001)

HCR_num_vgat = np.sum(cell_df['slc32a1_b'])
HCR_num_vglut = np.sum(cell_df['slc17a6_b'])
HCR_vglut = HCR_num_vglut / (HCR_num_vglut + HCR_num_vgat)
HCR_vgat = HCR_num_vgat / (HCR_num_vglut + HCR_num_vgat)

phox2b_mask = np.logical_or(np.isin(boot_meta['supertype'], phox2b_group_st), np.isin(boot_meta['cluster'], phox2b_group_c))
phox2b_neg_mask = np.logical_and(np.isin(boot_meta['subclass'], vglut_group), ~phox2b_mask)
ABC_num_phox2b = sum(phox2b_mask)
ABC_num_phox2b_neg = sum(phox2b_neg_mask)
ABC_phox2b = ABC_num_phox2b / (ABC_num_phox2b + ABC_num_phox2b_neg)
ABC_phox2b_neg = ABC_num_phox2b_neg / (ABC_num_phox2b + ABC_num_phox2b_neg)

phox2b_mask = np.logical_and(cell_df['slc17a6_b'], cell_df['phox2b'] > 15)
phox2b_neg_mask = np.logical_and(cell_df['slc17a6_b'], ~phox2b_mask)
HCR_num_phox2b = sum(phox2b_mask)
HCR_num_phox2b_neg = sum(phox2b_neg_mask)
HCR_phox2b = HCR_num_phox2b / (HCR_num_phox2b + HCR_num_phox2b_neg)
HCR_phox2b_neg = HCR_num_phox2b_neg / (HCR_num_phox2b + HCR_num_phox2b_neg)

#%%

sum_wga_phox2b = np.sum(cell_df['egfp_b'][phox2b_mask])
sum_wga_phox2b_neg = np.sum(cell_df['egfp_b'][phox2b_neg_mask])

# sum_wga_phox2b = sum_wga_phox2b / np.sum(phox2b_mask)
# sum_wga_phox2b_neg = sum_wga_phox2b_neg / np.sum(phox2b_neg_mask)

# sum_wga_phox2b = sum_wga_phox2b / np.sum(cell_df['cell_area'][phox2b_mask])
# sum_wga_phox2b_neg = sum_wga_phox2b_neg / np.sum(cell_df['cell_area'][phox2b_neg_mask])

categories = ['Phox2b+ exc. cells', 'Phox2b- exc. cells']
values = [sum_wga_phox2b, sum_wga_phox2b_neg]
bar_colors = ['#E76F51', '#264653']  # coral, deep blue-green

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 12,
    'axes.titlesize': 14,
    'axes.titleweight': 'bold',
    'axes.labelsize': 12,
})

fig, ax = plt.subplots(figsize=(5, 4.5), dpi=150)

bars = ax.bar(categories, values, width=0.5, color=bar_colors,
              edgecolor='white', linewidth=1.2, zorder=3)

custom_labels = ['35%', '65%']
ax.bar_label(bars, labels=custom_labels, padding=3, fontsize=11, color='#222222')

ax.set_ylabel('N')
ax.set_title('EGFP Labeled Neurons (SNr-receiving)', pad=12)
ax.set_ylim(0, max(values) * 1.15)
ax.set_xlim(-0.6, 1.6)
ax.yaxis.grid(True, color='#E5E5E5', linewidth=0.8, zorder=0)
ax.set_axisbelow(True)
ax.spines[['top', 'right']].set_visible(False)
ax.spines[['left', 'bottom']].set_color('#888888')
ax.tick_params(axis='both', colors='#444444', length=0)

plt.tight_layout()
plt.show()

#%%

# wga_by_subclass = cell_df.groupby('subclass')["wga"].mean()
# null_wga = np.sum(cell_df['wga']) / len(cell_df)
# mean_cell_area = cell_df.groupby('subclass')["cell_area"].mean()
# null_cell_area = np.sum(cell_df['cell_area']) / len(cell_df)
# area_ratio = mean_cell_area / null_cell_area
# null_mean = area_ratio * null_wga

dtom_mask = cell_df['dtom_b'].astype(bool)
n_dtom = dtom_mask.sum()

# Proportion of all cells belonging to each subclass
subclass_prop = cell_df['subclass'].value_counts(normalize=True)

# Null: expected dtom-labeled cells per subclass
null_counts = subclass_prop * n_dtom   # keep unrounded for stats; round only for display if you like
null_counts = null_counts.round()

# Observed: dtom-labeled cells per subclass (0 for subclasses with none)
obs_counts = (
    cell_df.loc[dtom_mask, 'subclass']
    .value_counts()
    .reindex(subclass_prop.index, fill_value=0)
)

# Sort by observed count for readability
order = obs_counts.sort_values(ascending=False).index
obs = obs_counts.reindex(order)
null = null_counts.reindex(order)

# --- Style ---
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#444444",
    "axes.labelcolor": "#222222",
    "xtick.color": "#444444",
    "ytick.color": "#444444",
})

c_obs = "#2F6B9A"
c_null = "#C9CED6"

# --- Plot ---
x = np.arange(len(order))
width = 0.38

fig, ax = plt.subplots(figsize=(11, 6.5), dpi=150)

ax.bar(x - width/2, obs.values, width, color=c_obs,
       label="Observed dtom+ cells", zorder=3)
ax.bar(x + width/2, null.values, width, color=c_null,
       edgecolor="#9AA1AC", linewidth=0.8,
       label="Null (proportional to subclass size)", zorder=3)

# Axes
ax.set_xticks(x)
ax.set_xticklabels(order, rotation=45, ha="right")
ax.set_ylabel("Number of dtom-labeled cells")
ax.set_title("dtom-labeled Cells by Subclass vs. Null Expectation",
             fontsize=14, fontweight="bold", loc="left", pad=14)

# Light horizontal grid only
ax.yaxis.grid(True, color="#E5E7EB", linewidth=0.8, zorder=0)
ax.set_axisbelow(True)
ax.margins(x=0.02)

ax.legend(frameon=False, loc="upper right")

plt.tight_layout()
plt.savefig("dtom_counts_by_subclass.png", bbox_inches="tight")
plt.show()


#%% phox2b+ vs phox2b-

import numpy as np
import matplotlib.pyplot as plt

categories = ['Phox2b+ exc. cells', 'Phox2b- exc. cells']
series1 = [ABC_phox2b * 100, ABC_phox2b_neg * 100]   # ABC (as %)
series2 = [HCR_phox2b * 100, HCR_phox2b_neg * 100]   # HCR (as %)

x = np.arange(len(categories))
width = 0.36

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 12,
    'axes.titlesize': 14,
    'axes.titleweight': 'bold',
    'axes.labelsize': 12,
})
colors = {'ABC': '#1F3A5F', 'HCR': '#F2A541'}

fig, ax = plt.subplots(figsize=(6, 4.5), dpi=150)

bars1 = ax.bar(x - width/2, series1, width, label='ABC, n=5,387',
               color=colors['ABC'], edgecolor='white', linewidth=1.2, zorder=3)
bars2 = ax.bar(x + width/2, series2, width, label='HCR, n=673',
               color=colors['HCR'], edgecolor='white', linewidth=1.2, zorder=3)

ax.bar_label(bars1, padding=3, fontsize=11, fmt='%.1f%%', color='#222222')
ax.bar_label(bars2, padding=3, fontsize=11, fmt='%.1f%%', color='#222222')

ax.set_xticks(x)
ax.set_xticklabels(categories)
ax.set_ylabel('Percentage (%)')
ax.set_title('Phox2b+ vs. Phox2b-', pad=12)
ax.set_ylim(0, max(series1 + series2) * 1.15)

ax.yaxis.grid(True, color='#E5E5E5', linewidth=0.8, zorder=0)
ax.set_axisbelow(True)
ax.spines[['top', 'right']].set_visible(False)
ax.spines[['left', 'bottom']].set_color('#888888')
ax.tick_params(axis='both', colors='#444444', length=0)

ax.legend(frameon=False, loc='upper center')

plt.tight_layout()

#%% excit vs inhib

import numpy as np
import matplotlib.pyplot as plt

categories = ['Excitatory cells', 'Inhibitory cells']
series1 = [ABC_vglut * 100, ABC_vgat * 100]   # ABC (as %)
series2 = [HCR_vglut * 100, HCR_vgat * 100]   # HCR (as %)

x = np.arange(len(categories))
width = 0.36

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 12,
    'axes.titlesize': 14,
    'axes.titleweight': 'bold',
    'axes.labelsize': 12,
})
colors = {'ABC': '#1F3A5F', 'HCR': '#F2A541'}

fig, ax = plt.subplots(figsize=(6, 4.5), dpi=150)

bars1 = ax.bar(x - width/2, series1, width, label='ABC, n=10,000',
               color=colors['ABC'], edgecolor='white', linewidth=1.2, zorder=3)
bars2 = ax.bar(x + width/2, series2, width, label='HCR, n=1,135',
               color=colors['HCR'], edgecolor='white', linewidth=1.2, zorder=3)

ax.bar_label(bars1, padding=3, fontsize=11, fmt='%.1f%%', color='#222222')
ax.bar_label(bars2, padding=3, fontsize=11, fmt='%.1f%%', color='#222222')

ax.set_xticks(x)
ax.set_xticklabels(categories)
ax.set_ylabel('Percentage (%)')
ax.set_title('Excitatory vs. Inhibitory', pad=12)
ax.set_ylim(0, max(series1 + series2) * 1.15)

ax.yaxis.grid(True, color='#E5E5E5', linewidth=0.8, zorder=0)
ax.set_axisbelow(True)
ax.spines[['top', 'right']].set_visible(False)
ax.spines[['left', 'bottom']].set_color('#888888')
ax.tick_params(axis='both', colors='#444444', length=0)

ax.legend(frameon=False, loc='upper right')

plt.tight_layout()

#%% excit vs inhib wga

excit_wga = np.sum(cell_df['dtom_b'][cell_df['slc17a6_b']])
inhib_wga = np.sum(cell_df['dtom_b'][cell_df['slc32a1_b']])
# excit_wga = excit_wga / np.sum(cell_df['cell_area'][cell_df['slc17a6_b']])
# inhib_wga = inhib_wga / np.sum(cell_df['cell_area'][cell_df['slc32a1_b']])
# excit_wga = excit_wga / np.sum([cell_df['slc17a6_b']])
# inhib_wga = inhib_wga / np.sum([cell_df['slc32a1_b']])

import matplotlib.pyplot as plt

categories = ['Excitatory cells', 'Inhibitory cells']
values = [excit_wga, inhib_wga]   # as %
bar_colors = ['#2A9D8F', '#9B5DE5']  # teal, violet

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 12,
    'axes.titlesize': 14,
    'axes.titleweight': 'bold',
    'axes.labelsize': 12,
})

fig, ax = plt.subplots(figsize=(5, 4.5), dpi=150)

bars = ax.bar(categories, values, width=0.5, color=bar_colors,
              edgecolor='white', linewidth=1.2, zorder=3)

custom_labels = ['59%', '41%']
ax.bar_label(bars, labels=custom_labels, padding=3, fontsize=11, color='#222222')

ax.set_ylabel('N')
ax.set_title('EGFP Labeled Neurons (SNr-receiving)', pad=12)
ax.set_ylim(0, max(values) * 1.15)

ax.yaxis.grid(True, color='#E5E5E5', linewidth=0.8, zorder=0)
ax.set_axisbelow(True)
ax.spines[['top', 'right']].set_visible(False)
ax.spines[['left', 'bottom']].set_color('#888888')
ax.tick_params(axis='both', colors='#444444', length=0)

plt.tight_layout()
plt.show()

#%%

excit_wga = np.mean(cell_df['cell_area'][cell_df['slc17a6_b']])
inhib_wga = np.mean(cell_df['cell_area'][cell_df['slc32a1_b']])
excit_std = np.std(cell_df['cell_area'][cell_df['slc17a6_b']])
inhib_std = np.std(cell_df['cell_area'][cell_df['slc32a1_b']])

categories = ['Excitatory cells', 'Inhibitory cells']
values = [excit_wga, inhib_wga]
errors = [excit_std, inhib_std]
bar_colors = ['#2A9D8F', '#9B5DE5']  # teal, violet

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 12,
    'axes.titlesize': 14,
    'axes.titleweight': 'bold',
    'axes.labelsize': 12,
})

fig, ax = plt.subplots(figsize=(5, 4.5), dpi=150)

bars = ax.bar(categories, values, width=0.5, color=bar_colors,
              edgecolor='white', linewidth=1.2, zorder=3,
              yerr=errors, capsize=6,
              error_kw=dict(ecolor='#333333', elinewidth=1.3, capthick=1.3, zorder=4))

ax.set_ylabel('AU (Pixels)')
ax.set_title('Exc. vs Inhib. Cell Size', pad=12)
ax.set_ylim(0, max(v + e for v, e in zip(values, errors)) * 1.1)

ax.yaxis.grid(True, color='#E5E5E5', linewidth=0.8, zorder=0)
ax.set_axisbelow(True)
ax.spines[['top', 'right']].set_visible(False)
ax.spines[['left', 'bottom']].set_color('#888888')
ax.tick_params(axis='both', colors='#444444', length=0)

plt.tight_layout()
plt.show()

#%%

excit_wga = np.sum(cell_df['cell_area'][cell_df['slc17a6_b']])
inhib_wga = np.sum(cell_df['cell_area'][cell_df['slc32a1_b']])

import matplotlib.pyplot as plt

categories = ['Excitatory cells', 'Inhibitory cells']
values = [excit_wga, inhib_wga]   # as %
bar_colors = ['#2A9D8F', '#9B5DE5']  # teal, violet

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 12,
    'axes.titlesize': 14,
    'axes.titleweight': 'bold',
    'axes.labelsize': 12,
})

fig, ax = plt.subplots(figsize=(5, 4.5), dpi=150)

bars = ax.bar(categories, values, width=0.5, color=bar_colors,
              edgecolor='white', linewidth=1.2, zorder=3)

custom_labels = ['59%', '41%']
ax.bar_label(bars, labels=custom_labels, padding=3, fontsize=11, color='#222222')

ax.set_ylabel('Pixels')
ax.set_title('Summed Mask Area', pad=12)
ax.set_ylim(0, max(values) * 1.15)

ax.yaxis.grid(True, color='#E5E5E5', linewidth=0.8, zorder=0)
ax.set_axisbelow(True)
ax.spines[['top', 'right']].set_visible(False)
ax.spines[['left', 'bottom']].set_color('#888888')
ax.tick_params(axis='both', colors='#444444', length=0)

plt.tight_layout()
plt.show()

#%%

excit_wga = np.sum([cell_df['slc17a6_b']])
inhib_wga = np.sum([cell_df['slc32a1_b']])

import matplotlib.pyplot as plt

categories = ['Excitatory cells', 'Inhibitory cells']
values = [excit_wga, inhib_wga]   # as %
bar_colors = ['#2A9D8F', '#9B5DE5']  # teal, violet

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 12,
    'axes.titlesize': 14,
    'axes.titleweight': 'bold',
    'axes.labelsize': 12,
})

fig, ax = plt.subplots(figsize=(5, 4.5), dpi=150)

bars = ax.bar(categories, values, width=0.5, color=bar_colors,
              edgecolor='white', linewidth=1.2, zorder=3)

custom_labels = ['65%', '35%']
ax.bar_label(bars, labels=custom_labels, padding=3, fontsize=11, color='#222222')

ax.set_ylabel('Number of cells')
ax.set_title('Total cells', pad=12)
ax.set_ylim(0, max(values) * 1.15)

ax.yaxis.grid(True, color='#E5E5E5', linewidth=0.8, zorder=0)
ax.set_axisbelow(True)
ax.spines[['top', 'right']].set_visible(False)
ax.spines[['left', 'bottom']].set_color('#888888')
ax.tick_params(axis='both', colors='#444444', length=0)

plt.tight_layout()
plt.show()

        


#%%

HCR_exp = HCR_exp[:,3:]
HCR_genes = HCR_genes[3:]

ABC_genes = list(ABC_utils.load_gene('scRNAseq'))
ABC_gene_idx = [ABC_genes.index(gene) for gene in HCR_genes[:-2]]

local_data_dir = r'C:\Users\jpv88\Documents\GenePicker9001_data'
meta = pd.read_csv(os.path.join(local_data_dir, "antIRN-PARN-scRNAseq-meta.csv"), low_memory=False)
exp = np.load(os.path.join(local_data_dir, "antIRN-PARN-scRNAseq-norm.npy"))
freqs = pd.read_pickle(os.path.join(local_data_dir, "antIRN-PARN-MERFISH-freqs.pkl"))

#%%

k_overrides = {'Phox2b': 8,
               'Ralyl': 1,
               'Tenm2': 1,
               'Ebf3': 7,
               'Pcp4': 3,
               'Tshz2':2,
               'Alcam':2,
               'Celf2':2,
               'Meis2':2,
               'Robo1':1,
               'Syt1':1,
               'Zfhx3':2}

ABC_genes = list(ABC_utils.load_gene('scRNAseq'))

exp_super, meta_super = cell_funcs.boot_super_gene_k(exp, meta, k_overrides, ABC_genes, boot_factor=2)
boot_mat, boot_meta = cell_funcs.bootstrap_scRNAseq(meta_super, exp_super, freqs, n=5000)

#%% mnn tests

exp_super, meta_super = cell_funcs.boot_super(exp, meta, k=1, boot_factor=2)
boot_mat, boot_meta = cell_funcs.bootstrap_scRNAseq(meta_super, exp_super, freqs, n=5000)

ABC_genes = list(ABC_utils.load_gene('scRNAseq'))
ABC_gene_idx = [ABC_genes.index(gene) for gene in HCR_genes[:-2]]

ref_adata = AnnData(np.asarray(boot_mat, dtype=np.float64))
ref_adata.obs['batch'] = 'ABC'

qry_adata = AnnData(np.asarray(HCR_exp, dtype=np.float64))
qry_adata.obs['batch'] = 'HCR'

datas, mnn_list, angle_list = sce.pp.mnn_correct(ref_adata, qry_adata)


#%%

exp_super, meta_super = cell_funcs.boot_super(exp, meta, k=1, boot_factor=2)
boot_mat, boot_meta = cell_funcs.bootstrap_scRNAseq(meta_super, exp_super, freqs, n=5000)

ABC_genes = list(ABC_utils.load_gene('scRNAseq'))
ABC_gene_idx = [ABC_genes.index(gene) for gene in HCR_genes[:-1]]
ABC_gene_idx.append(ABC_genes.index('Snap25'))
ABC_gene_idx.append(ABC_genes.index('Atp1b1'))

boot_mat = boot_mat[:,ABC_gene_idx]
kept = boot_mat[:, :-2]
snap25 = boot_mat[:, -2]
atp1b1 = boot_mat[:, -1]
summed = snap25 + atp1b1
summed_col = summed.reshape(-1, 1)
boot_mat = np.hstack((kept, summed_col))



#%%

exp_super, meta_super = cell_funcs.boot_super(exp, meta, k=7, boot_factor=2)
boot_mat, boot_meta = cell_funcs.bootstrap_scRNAseq(meta_super, exp_super, freqs, n=5000)
boot_mat = boot_mat[:,ABC_gene_idx]

#%%

idx = 3

bins = np.histogram_bin_edges(np.concatenate([HCR_exp[:,idx], boot_mat[:,idx]]), bins=40)

plt.figure()
plt.hist(HCR_exp[:,idx], bins=bins, alpha=0.5, density=True, label='HCR')
plt.hist(boot_mat[:,idx], bins=bins, alpha=0.5, density=True, label='ABC')
plt.legend()

#%% trimmed mean alignment

ks = [1,2,3,4,5,6,7,8,9,10]
trimmed_means = []

HCR_mat = HCR_exp[:,:-2]
trimmed_means_HCR = stats.trim_mean(HCR_mat, 0.1, axis=0)

for k in ks:
    
    exp_super, meta_super = cell_funcs.boot_super(exp, meta, k=k, boot_factor=2)
    boot_mat, boot_meta = cell_funcs.bootstrap_scRNAseq(meta_super, exp_super, freqs, n=5000)
    
    ABC_genes = list(ABC_utils.load_gene('scRNAseq'))
    ABC_gene_idx = [ABC_genes.index(gene) for gene in HCR_genes[:-2]]
    boot_mat = boot_mat[:,ABC_gene_idx] 
    
    trimmed_means.append(stats.trim_mean(boot_mat, 0.1, axis=0))
    
trimmed_means = np.stack(trimmed_means)

#%% measuring different EMDs of different k's

import numpy as np

local_data_dir = r'C:\Users\jpv88\Documents\GenePicker9001_data'
meta = pd.read_csv(os.path.join(local_data_dir, "antIRN-PARN-scRNAseq-meta.csv"), low_memory=False)
exp = np.load(os.path.join(local_data_dir, "antIRN-PARN-scRNAseq-raw.npy"))
freqs = pd.read_pickle(os.path.join(local_data_dir, "antIRN-PARN-MERFISH-freqs.pkl"))

def emd(base, new):
    base, new = base.astype(float).copy(), new.astype(float).copy()

    per_feature = np.array([
        wasserstein_distance(base[:, j], new[:, j])
        for j in range(base.shape[1])
    ])
    
    return per_feature

runs = 10
emds_runs = []
trimmed_means_runs = []

HCR_mat = HCR_exp[:,:-2]
trimmed_means_HCR = stats.trim_mean(HCR_mat, 0.1, axis=0)
HCR_mat = np.log1p(HCR_mat)

for r in range(runs):
    print(r)

    ks = (np.arange(15) + 1)
    # ks = [8, 9, 10, 11, 12]
    emds = []
    trimmed_means = []
    
    for k in ks:
        
        exp_super, meta_super = cell_funcs.boot_super(exp, meta, k=k, boot_factor=5)
        boot_mat, boot_meta = cell_funcs.bootstrap_scRNAseq(meta_super, exp_super, freqs, n=10000)
        
        ABC_genes = list(ABC_utils.load_gene('scRNAseq'))
        ABC_gene_idx = [ABC_genes.index(gene) for gene in HCR_genes[:-2]]
        boot_mat = boot_mat[:,ABC_gene_idx] 
        trimmed_means.append(stats.trim_mean(boot_mat, 0.1, axis=0))
        
        boot_mat_log = np.log1p(boot_mat)
        emds.append(emd(boot_mat_log, HCR_mat))
        
        
    trimmed_means = np.stack(trimmed_means)
    emds = np.stack(emds)
    
    emds_runs.append(emds)
    trimmed_means_runs.append(trimmed_means)
    
#%%

mean_emds = np.mean(emds_runs, axis=0)
std_emds = np.std(emds_runs, axis=0)

#%%

k_overrides = {'Phox2b': 8,
               'Ralyl': 1,
               'Tenm2': 1,
               'Ebf3': 7,
               'Pcp4': 2,
               'Tshz2': 2,
               'Alcam': 2,
               'Celf2': 2,
               'Meis2': 2,
               'Robo1': 1,
               'Syt1': 1,
               'Zfhx3': 2,
               'Rph3a': 1,
               'Snap25': 1,
               'Atp1b1': 1}

k1s = [1, 2, 9, 10]
k2s = [4, 5, 6, 7, 8, 11]

# Edit this mapping if the gene order doesn't match your indices
# genes = {1: "Ralyl", 2: "Tenm2", 9: "Syt1", 10: "Robo1"}
# genes = {4: "Pcp4", 5: "Tshz2", 6: "Alcam", 7: "Celf2", 8: "Meis2", 11: "Zfhx3"}
genes = {0: "Phox2b", 3: "Ebf3"}
colors = plt.cm.tab10.colors  # or e.g. ["#4C72B0", "#DD8452", "#55A868", "#C44E52"]

plt.rcParams.update({
    "font.size": 20,
    "axes.linewidth": 2.5,
    "xtick.major.width": 2.5,
    "ytick.major.width": 2.5,
    "xtick.major.size": 8,
    "ytick.major.size": 8,
})

fig, ax = plt.subplots(figsize=(11, 7), dpi=120)

for (idx, name), color in zip(genes.items(), colors):
    m = mean_emds[:, idx]
    s = std_emds[:, idx]
    ax.plot(ks, m, label=name, color=color, lw=5, marker="o", ms=11,
            markeredgecolor="white", markeredgewidth=1.5)
    ax.fill_between(ks, m - s, m + s, color=color, alpha=0.2, lw=0)

ax.set_xlabel("Supercell k", fontsize=26, labelpad=10)
ax.set_ylabel("Earth mover's distance", fontsize=26, labelpad=10)
ax.set_title("Optimal supercell k = ? (2 genes)", fontsize=28, pad=18)

ax.tick_params(labelsize=22)
ax.grid(True, alpha=0.3, lw=1.5)
ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False, title="Gene", fontsize=22, title_fontsize=24, loc="best")

ax.set_xticks(np.arange(1, 16))
ax.set_xlim(0.5, 16.5)  # room so the first and last markers aren't clipped

fig.tight_layout()
plt.show()
    
#%%

for k in ks:
    
    idx = 3
    
    exp_super, meta_super = cell_funcs.boot_super(exp, meta, k=k, boot_factor=5)
    boot_mat, boot_meta = cell_funcs.bootstrap_scRNAseq(meta_super, exp_super, freqs, n=10000)
    
    ABC_genes = list(ABC_utils.load_gene('scRNAseq'))
    ABC_gene_idx = [ABC_genes.index(gene) for gene in HCR_genes[:-2]]
    boot_mat = boot_mat[:,ABC_gene_idx] 
    
    bins = np.histogram_bin_edges(np.concatenate([HCR_exp[:,idx], boot_mat[:,idx]]), bins=40)
    
    plt.figure()
    plt.hist(HCR_exp[:,idx], bins=bins, alpha=0.5, density=True, label='HCR')
    plt.hist(boot_mat[:,idx], bins=bins, alpha=0.5, density=True, label='ABC')
    plt.legend()
    plt.title(f'Phox2b, k = {k}')
    





#%%

g = 11
for i in range(len(ks)):
    emds_g = [emd[g] for emd in emds]
    
plt.plot(ks, emds_g)
plt.title(HCR_genes[g])


    
#%%

bins = np.histogram_bin_edges(np.concatenate([HCR_exp[:,idx], boot_mat[:,idx]]), bins=40)
plt.figure()
plt.hist(HCR_exp[:,idx] * scale_opt, bins=bins, alpha=0.5, density=True, label='HCR')
plt.hist(boot_mat[:,idx], bins=bins, alpha=0.5, density=True, label='ABC')
plt.legend()


    
#%%

import numpy as np
from scipy.stats.mstats import winsorize

def robust_loc_scale(x, loc="median", scale="mad", q=0.5):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if loc == "median":
        m = np.median(x)
    elif loc == "quantile":          # anchor on a less contaminated quantile
        m = np.quantile(x, q)
    elif loc == "trimmed":
        lo, hi = np.quantile(x, [0.1, 0.9])
        m = x[(x >= lo) & (x <= hi)].mean()
    else:
        raise ValueError(loc)

    if scale == "mad":
        s = 1.4826 * np.median(np.abs(x - np.median(x)))
    elif scale == "iqr":
        s = np.subtract(*np.quantile(x, [0.75, 0.25])) / 1.349
    else:
        raise ValueError(scale)
    return m, s

def shift_scale_align(x, ref, mode="affine", mask_x=None, mask_ref=None, **kw):
    """Align x to ref.
    mode: 'shift' (location only), 'scale' (spread only), 'affine' (both).
    mask_*: optional boolean arrays selecting a trusted subset used for fitting."""
    fit_x = x if mask_x is None else x[mask_x]
    fit_r = ref if mask_ref is None else ref[mask_ref]

    mx, sx = robust_loc_scale(fit_x, **kw)
    mr, sr = robust_loc_scale(fit_r, **kw)

    if sx == 0 or sr == 0:
        raise ValueError("Zero spread: MAD is 0 (too many ties/zeros). "
                         "Use IQR or fit on the nonzero values.")

    a = 1.0 if mode == "shift" else sr / sx
    if mode == "scale":
        b = mx - a * mx          # scale around B's own center
    else:
        b = mr - a * mx
    return a * x + b, (a, b)

#%%

from scipy.stats.mstats import winsorize

idx = 3

mean_HCR = np.mean(winsorize(HCR_exp[:,idx], limits=(0.05, 0.05)))
mean_boot = np.mean(winsorize(boot_mat[:,idx], limits=(0.05, 0.05)))
scale = mean_boot / mean_HCR
y_adj = HCR_exp[:,idx] * scale

# y_adj, (a, b) = shift_scale_align(HCR_exp[:,idx], boot_mat[:,idx], mode="affine")
y_adj = np.asarray(y_adj, dtype=float)
y_adj = np.round(y_adj)
y_adj[y_adj < 0] = 0

bins = np.histogram_bin_edges(np.concatenate([HCR_exp[:,idx], boot_mat[:,idx]]), bins=40)

plt.figure()
# plt.hist(HCR_exp[:,idx], bins=bins, alpha=0.5, density=True, label='HCR')
plt.hist(boot_mat[:,idx], bins=bins, alpha=0.5, density=True, label='ABC')
plt.hist(y_adj, bins=bins, alpha=0.5, density=True, label='HCR shifted')
plt.legend()
    
#%%

import numpy as np
from scipy.stats import wasserstein_distance as w1

hcr_log = HCR_mat                           # already log1p of HCR counts
gains = np.geomspace(0.05, 10, 80)

n_genes = hcr_log.shape[1]
shape_emd = np.zeros((len(ks), n_genes))
best_gain = np.zeros((len(ks), n_genes))

for i, k in enumerate(ks):
    raw = raw_by_k[k].astype(float)
    for j in range(n_genes):
        vals = [w1(np.log1p(c * raw[:, j]), hcr_log[:, j]) for c in gains]
        m = int(np.argmin(vals))
        shape_emd[i, j] = vals[m]
        best_gain[i, j] = gains[m]





#%%

# assign batch
n_HCR = HCR_exp_target.shape[0]
n_ABC = boot_mat.shape[0]

adata.obs['batch'] = np.concatenate((n_HCR*['HCR'], n_ABC*['ABC']))
adata.var_names = HCR_genes

n_layers = 3
n_latent = 16
    
scvi.model.SCVI.setup_anndata(adata, batch_key="batch")

model = scvi.model.SCVI(
    adata,
    n_layers=n_layers,
    n_latent=n_latent
)

model.train(max_epochs=100,
            early_stopping=True,
            early_stopping_monitor="reconstruction_loss_validation",
            early_stopping_patience=2)

adata.obsm["X_scVI"] = model.get_latent_representation(adata)

# sce.pp.harmony_integrate(adata, 
#                          "batch",
#                          basis="X_scVI",
#                          max_iter_harmony=100,
#                          max_iter_kmeans=20)

HCR_bool = (adata.obs['batch'].values == 'HCR')
ABC_bool = (adata.obs['batch'].values == 'ABC')

from sklearn.neighbors import KNeighborsClassifier
neigh = KNeighborsClassifier(n_neighbors=5)

X = adata.obsm['X_pca_harmony']
X = X[ABC_bool,:]
y = boot_meta[level].values
neigh.fit(X, y)

X = adata.obsm['X_pca_harmony']
X = X[HCR_bool,:]
y = neigh.predict(X)

target_cell_df[level] = y

return target_cell_df

#%%

np.percentile(HCR_exp[:,0], 1)


# %%

cht_cell_df = assign_cell_type(cell_df, HCR_exp, HCR_genes, 'cht', nt_group_dict, level='subclass')
vglut_cell_df = assign_cell_type(cell_df, HCR_exp, HCR_genes, 'vglut', nt_group_dict, level='subclass')
vgat_cell_df = assign_cell_type(cell_df, HCR_exp, HCR_genes, 'vgat', nt_group_dict, level='subclass')

target_cell_dfs = [cht_cell_df, vglut_cell_df, vgat_cell_df]
target_cell_df = pd.concat(target_cell_dfs)

#%%

def calc_frac_per_type(cell_labels):
    
    # find every unique cell type of the prescribed level in this metadata dataframe
    uniq_clu = np.unique(cell_labels)
    
    # find how many cells of each type there are
    num_per_clu = []
    for clu in uniq_clu:
        num_per_clu.append(sum(cell_labels == clu))
    
    # calculate the fraction per cell type
    num_cells = len(cell_labels)
    frac_per_clu = [x/num_cells for x in num_per_clu]
    
    # convert to dictionary
    d = {uniq_clu[i]: frac_per_clu[i] for i in range(len(uniq_clu))}
    
    return d

level = 'subclass'
local_data_dir = r'C:\Users\jpv88\Documents\GenePicker9001_data'
freqs = pd.read_pickle(os.path.join(local_data_dir, "antIRN-PARN-MERFISH-freqs.pkl"))

if level == 'cluster':
    subclass_freqs = freqs
else:
    subclass_freqs = cell_funcs.recalc_freqs(freqs, new_level=level)
    
pred_freqs = calc_frac_per_type(target_cell_df[level])

real_subclasses = np.unique(list(subclass_freqs.keys()))
categories = real_subclasses
group_a = list(subclass_freqs.values())
group_b = []

for real_subclass in real_subclasses:
    if real_subclass in pred_freqs:
        group_b.append(pred_freqs[real_subclass])
    else:
        group_b.append(0)
        
group_a = np.array(group_a) * 100
group_b = np.array(group_b) * 100
        
x = np.arange(len(categories))
width = 0.35  # width of each bar
 
fig, ax = plt.subplots(figsize=(8, 5))
 
bars_a = ax.bar(x - width/2, group_a, width, label='ABC Atlas Cell Type Proportions', color='steelblue')
bars_b = ax.bar(x + width/2, group_b, width, label='HCR Data Cell Type Proportions', color='coral')

# Labels and formatting
ax.set_xlabel('ABC Atlas ant-IRN-PARN Subclasses')
ax.set_ylabel('Cell Type Proportion (%)')
ax.set_title('ABC Atlas vs. HCR Data')
ax.legend()

# %%

usecols = ['Cell ID', 'Mask ID', 'slc17a6', 'slc32a1', 'slc5a7', 'phox2b', 
           'ralyl', 'tenm2', 'ebf3', 'pcp4', 'tshz2', 'alcam', 'celf2', 
           'meis2', 'rph3a', 'robo1', 'syt1', 'zfhx3']

cell_dfs = []

for filepath in filepaths:
    cell_dfs.append(load_cell_df(filepath, usecols, index_col='Cell ID'))
    
cell_df = concat_cell_dfs(cell_dfs)
target_cell_df['Mask ID'] = cell_df['Mask ID']

colors_dict = ABC_plot.fetch_colors_dict('subclass')

for key, value in colors_dict.items():
    new_value = np.round(np.array(value) * 255)
    new_value = new_value.astype(np.uint8)
    colors_dict[key] = new_value
    
masks_im = tifffile.imread('MC_SC_17_s01R_pp_masks.tif')

z, h, w = np.shape(masks_im)
rgb_masks = np.zeros((z, h, w, 4), dtype=np.uint8)

in_im_bool = np.array(['s01R' in cell_id for cell_id in target_cell_df.index.values])
in_im_cell_df = target_cell_df[in_im_bool]

for i in tqdm(range(len(in_im_cell_df))):
    mask_id = in_im_cell_df['Mask ID'].iloc[i]
    im_mask = (masks_im == mask_id)
    c = colors_dict[in_im_cell_df['subclass'].iloc[i]]
    c = np.append(c, 255)
    c = c.astype(np.uint8)
    c = c.reshape(1, -1)
    rgb_masks[im_mask,:] = c

tifffile.imwrite(
    's01R_subclasses.tiff',
    rgb_masks,
    photometric='rgb',
    extrasamples=['unassalpha'],
    imagej=True
)
#%%

level = 'subclass'

n_real_cells = len(cell_df)

local_data_dir = r'C:\Users\jpv88\Documents\GenePicker9001_data'
meta = pd.read_csv(os.path.join(local_data_dir, "antIRN-PARN-scRNAseq-meta.csv"), low_memory=False)
exp = np.load(os.path.join(local_data_dir, "antIRN-PARN-scRNAseq-norm.npy"))
freqs = pd.read_pickle(os.path.join(local_data_dir, "antIRN-PARN-MERFISH-freqs.pkl"))


exp_super, meta_super = cell_funcs.boot_super(exp, meta, k=1)
boot_mat, boot_meta = cell_funcs.bootstrap_scRNAseq(meta_super, exp_super, freqs, n=n_real_cells)

ABC_genes = list(ABC_utils.load_gene('scRNAseq'))
ABC_gene_idx = [ABC_genes.index(gene) for gene in HCR_genes]

boot_mat = boot_mat[:,ABC_gene_idx]

adata = AnnData(np.vstack((HCR_exp, boot_mat)))

# assign batch
n_HCR = HCR_exp.shape[0]
n_ABC = boot_mat.shape[0]

adata.obs['batch'] = np.concatenate((n_HCR*['HCR'], n_ABC*['ABC']))
adata.var_names = HCR_genes

n_layers = 3
n_latent = 16
    
scvi.model.SCVI.setup_anndata(adata, batch_key="batch")

model = scvi.model.SCVI(
    adata,
    n_layers=n_layers,
    n_latent=n_latent
)

model.train(max_epochs=100,
            early_stopping=True,
            early_stopping_monitor="reconstruction_loss_validation",
            early_stopping_patience=2)

adata.obsm["X_scVI"] = model.get_latent_representation(adata)

sce.pp.harmony_integrate(adata, 
                         "batch",
                         basis="X_scVI",
                         max_iter_harmony=100,
                         max_iter_kmeans=20)

HCR_bool = (adata.obs['batch'].values == 'HCR')
ABC_bool = (adata.obs['batch'].values == 'ABC')

from sklearn.neighbors import KNeighborsClassifier
neigh = KNeighborsClassifier(n_neighbors=5)

X = adata.obsm['X_pca_harmony']
X = X[ABC_bool,:]
y = boot_meta[level].values
neigh.fit(X, y)

X = adata.obsm['X_pca_harmony']
X = X[HCR_bool,:]
y = neigh.predict(X)

cell_df[level] = y

norm_exp = model.get_normalized_expression(adata,transform_batch='HCR')

#%%

def plot_hist_gene(norm_exp, gene):
    
    # norm_cell_df = model.get_normalized_expression(adata,transform_batch='HCR')
    # gene_exp = norm_cell_df[gene].values
    
    gene_exp = norm_exp[gene]
    
    HCR_bool = (adata.obs['batch'].values == 'HCR')
    ABC_bool = (adata.obs['batch'].values == 'ABC')
    
    fig,ax = plt.subplots()
    plt.hist(gene_exp[HCR_bool], bins=20, alpha=0.5, label='HCR')
    plt.hist(gene_exp[ABC_bool], bins=20, alpha=0.5, label='ABC')
    plt.legend()
    plt.title(gene)
    plt.xlabel('Normalized Gene Expression')
    plt.ylabel('# cells')

for gene in HCR_genes:
    plot_hist_gene(norm_exp,gene)

# %%

import os

n_real_cells = len(cell_df)

local_data_dir = r'C:\Users\jpv88\Documents\GenePicker9001_data'
meta = pd.read_csv(os.path.join(local_data_dir, "antIRN-PARN-scRNAseq-meta.csv"), low_memory=False)
exp = np.load(os.path.join(local_data_dir, "antIRN-PARN-scRNAseq-norm.npy"))
freqs = pd.read_pickle(os.path.join(local_data_dir, "antIRN-PARN-MERFISH-freqs.pkl"))

exp_super, meta_super = cell_funcs.boot_super(exp, meta, k=3)
boot_mat, boot_meta = cell_funcs.bootstrap_scRNAseq(meta_super, exp_super, freqs, n=n_real_cells)

ABC_plot.plot_gene('Slc17a6', meta_super, exp_super, level='subclass')
ABC_plot.plot_gene('Slc5a7', meta_super, exp_super, level='subclass')
ABC_plot.plot_gene('Slc32a1', meta_super, exp_super, level='subclass')
ABC_plot.plot_gene('Phox2b', meta_super, exp_super, level='subclass')
    
# %%

usecols = ['Cell ID', 'Mask ID', 'slc17a6', 'slc32a1', 'slc5a7', 'phox2b', 
           'ralyl', 'tenm2', 'ebf3', 'pcp4', 'tshz2', 'alcam', 'celf2', 
           'meis2', 'rph3a', 'robo1', 'syt1', 'zfhx3', 'Area']

cell_dfs = []

for filepath in filepaths:
    cell_dfs.append(load_cell_df(filepath, usecols, index_col='Cell ID'))
    
cell_df = concat_cell_dfs(cell_dfs)

HCR_exp = cell_df.to_numpy()
HCR_genes = cell_df.columns
HCR_genes = [gene.capitalize() for gene in HCR_genes]

cht_group = ['242 PGRNd Dmbx1 Glut', '252 DMX VII Tbx20 Chol', '261 HB Calcb Chol']
vgat_group = ['264 PRNc Otp Gly-Gaba','266 PRNc Prox1 Brs3 Gly-Gaba','278 NLL Gata3 Gly-Gaba',
              '282 POR Spp1 Gly-Gaba','283 PRP Otp Gly-Gaba','285 MY Lhx1 Gly-Gaba',
              '287 MV-SPIV-PRP Dmbx1 Gly-Gaba','290 MY Prox1 Lmo7 Gly-Gaba','299 MARN-PPY Ngfr Gly-Gaba',
              '300 PARN-MDRNd-NTS Gbx2 Gly-Gaba','301 MV Nr4a2 Gly-Gaba','302 MV Xdh Gly-Gaba',
              '303 IRN Dmbx1 Pax2 Gly-Gaba','304 NTS-PARN Neurod2 Gly-Gaba','306 SPVI-SPVC Sall3 Lhx1 Gly-Gaba',
              '308 DCO Il22 Gly-Gaba']
vglut_group = ['224 PCG-PRNr Vsx2 Nkx6-1 Glut','225 PRNc-NI-SG-RPO Vsx2 Nr4a2 Glut',
               '226 PRNc-PARN Tlx1 Glut','228 PSV Pvalb Lhx2 Glut','229 PB-NTS Phox2b Ebf3 Lmx1b Glut',
               '230 PRNr Otp Nfib Glut','233 NLL-SOC Spp1 Glut','235 PG-TRN-LRN Fat2 Glut',
               '236 IRN Vip Glut','237 PRP-NI-PRNc-GRN Otp Glut','238 NTS Phox2b Glut','243 PGRN-PARN-MDRN Hoxb5 Glut',
               '245 SPVI-SPVC Tlx3 Ebf3 Glut','246 CU-ECU-SPVI Foxb1 Glut','247 MV-SPIV Phox2b Ebf3 Lbx1 Glut',
               '254 VCO Mafa Meis2 Glut','255 SPVO Mafa Meis2 Glut']

nt_group_dict = {'cht': cht_group, 'vgat': vgat_group, 'vglut': vglut_group}

cell_df['nt_group'] = np.repeat('None', len(cell_df))
cht_bool = (cell_df['slc5a7'] == 1)
cell_df.loc[cht_bool, 'nt_group'] = 'cht'
vgat_bool = (cell_df['slc32a1'] == 1) & (cell_df['nt_group'] == 'None')
cell_df.loc[vgat_bool, 'nt_group'] = 'vgat'
vglut_bool = (cell_df['slc17a6'] == 1) & (cell_df['nt_group'] == 'None')
cell_df.loc[vglut_bool, 'nt_group'] = 'vglut'

cell_df['subclass'] = np.repeat('None', len(cell_df))

inhib_area = np.mean(cell_df['Area'][cell_df['nt_group'] == 'vgat'])
cht_area = np.mean(cell_df['Area'][cell_df['nt_group'] == 'cht'])
excit_area = np.mean(cell_df['Area'][cell_df['nt_group'] == 'vglut'])

inhib_std = np.std(cell_df['Area'][cell_df['nt_group'] == 'vgat'])
cht_std = np.std(cell_df['Area'][cell_df['nt_group'] == 'cht'])
excit_std = np.std(cell_df['Area'][cell_df['nt_group'] == 'vglut'])

stds = [inhib_std, excit_std, cht_std]

import matplotlib as mpl

labels = ["inhib", "excit", "cht"]

bars = plt.bar(labels,[inhib_area, excit_area, cht_area], yerr=stds, capsize=4,
        error_kw=dict(elinewidth=1.5, ecolor='black', capthick=1.5, alpha=0.8))
    
plt.ylabel("Principal plane area (pixels)")
plt.title("Neurotransmitter cell types average principal plane area")

mpl.rcParams['image.composite_image'] = False
plt.rcParams['svg.fonttype'] = 'none'


#%%
# cell_df_orig = load_data.load_experiments(exp_dirs)

# filepaths = ['MC_SC_17_s03L.csv', 'MC_SC_17_s01R.csv']

# usecols = ['Cell ID', 'slc17a6', 'slc32a1', 'slc5a7', 'phox2b', 
#            'ralyl', 'tenm2', 'ebf3', 'pcp4', 'tshz2', 'alcam', 'celf2', 
#            'meis2', 'rph3a', 'robo1', 'syt1', 'zfhx3']

# obs_anno = ['egfp', 'dtom']

# %%

# def load_cell_df(filepath, usecols, index_col='Cell ID'):
    
#     cell_df = pd.read_csv(filepath, index_col=index_col, usecols=usecols)
    
#     for col in cell_df.columns:
#         if not isinstance(cell_df[col].dtype, np.float64):
#             cell_df[col] = cell_df[col].astype(np.float64)
    
#     return cell_df

# def concat_cell_dfs(cell_dfs):
    
#     columns = [list(cell_df.columns) for cell_df in cell_dfs]
#     if not all(cols == columns[0] for cols in columns):
#         print("Columns do not match across all dataframes, concatenation failed.")
#         return
    
#     cell_df = pd.concat(cell_dfs)
    
#     return cell_df

# def build_cell_anndata(cell_df, obs_anno, norm_by_area=False):
    
#     obs_anno = dict.fromkeys(obs_anno)
    
#     for key in obs_anno.keys():
#         obs_anno[key] = cell_df[key].values
#         cell_df.drop(columns=key, inplace=True)
    
#     if norm_by_area == True:
        
#         one_pix = 0.325 * 0.325
        
#         for col in cell_df.columns:
#             cell_df[col] = cell_df[col] / (cell_df['Area'] * one_pix)
                                           
#         cell_df.drop(columns='Area', inplace=True)
        
#     adata = ad.AnnData(cell_df)
    
#     adata.layers['raw'] = np.copy(adata.X)
    
#     for key in obs_anno.keys():
#         adata.obs[key] = obs_anno[key]
        
#     return adata

# %%

# cell_dfs = []

# for filepath in filepaths:
#     cell_dfs.append(load_cell_df(filepath, usecols, index_col='Cell ID'))
    
# cell_df = concat_cell_dfs(cell_dfs)

#%%

# def scVI_integrate_to_ABC(cell_df, HCR_exp, HCR_genes, target_nt_group, nt_group_dict, level='subclass'):
    
#     HCR_exp = HCR_exp[:,3:]
#     HCR_genes = HCR_genes[3:]

#     target_cell_df = cell_df[cell_df['nt_group'] == target_nt_group]
#     n_real_cells = len(target_cell_df)
    
#     local_data_dir = r'C:\Users\jpv88\Documents\GenePicker9001_data'
#     meta = pd.read_csv(os.path.join(local_data_dir, "antIRN-PARN-scRNAseq-meta.csv"), low_memory=False)
#     exp = np.load(os.path.join(local_data_dir, "antIRN-PARN-scRNAseq-raw.npy"))
#     freqs = pd.read_pickle(os.path.join(local_data_dir, "antIRN-PARN-MERFISH-freqs.pkl"))
    
#     subclass_freqs = []
#     for key in freqs.keys():
#         subclass_freqs.append(str(ABC_utils.fetch_cluster_tax(key)[1]))
    
#     target_subclasses = np.isin(subclass_freqs, nt_group_dict[target_nt_group])
#     target_freqs = {k: v for (k, v), m in zip(freqs.items(), target_subclasses) if m}
    
#     def renorm_freqs(old_freqs):
#         sum_freqs = sum(list(old_freqs.values()))
#         new_freqs = {k: v / sum_freqs for k, v in old_freqs.items()}
#         return new_freqs
    
#     target_freqs = renorm_freqs(target_freqs)
#     meta_keep = np.isin(meta['cluster'], list(target_freqs.keys()))
    
#     exp = exp[meta_keep,:]
#     meta = meta[meta_keep]
#     meta.reset_index(drop=True, inplace=True)
    
#     exp_super, meta_super = cell_funcs.boot_super(exp, meta, k=3, boot_factor=2)
#     boot_mat, boot_meta = cell_funcs.bootstrap_scRNAseq(meta_super, exp_super, target_freqs, n=5000)
    
#     ABC_genes = list(ABC_utils.load_gene('scRNAseq'))
#     ABC_gene_idx = [ABC_genes.index(gene) for gene in HCR_genes[:-1]]
#     ABC_gene_idx.append(ABC_genes.index('Snap25'))
#     ABC_gene_idx.append(ABC_genes.index('Atp1b1'))
    
#     boot_mat = boot_mat[:,ABC_gene_idx]
    
#     kept = boot_mat[:, :-2]
#     snap25 = boot_mat[:, -2]
#     atp1b1 = boot_mat[:, -1]
#     summed = snap25 + atp1b1
#     summed_col = summed.reshape(-1, 1)
#     boot_mat = np.hstack((kept, summed_col))
    
#     HCR_exp_target = HCR_exp[cell_df['nt_group'] == target_nt_group,:]
    
#     adata = AnnData(np.vstack((HCR_exp_target, boot_mat)))
    
#     gene_names = [str(g) for g in HCR_genes[:-1]] + ['Snap25+Atp1b1']
#     var = pd.DataFrame(index=gene_names)
    
#     ref = AnnData(np.asarray(boot_mat, dtype=np.float32), var=var.copy())
#     ref.obs['batch'] = 'ABC'
#     ref.obs_names = [f'ABC_{i}' for i in range(ref.n_obs)]
    
#     qry = AnnData(np.asarray(HCR_exp_target, dtype=np.float32), var=var.copy())
#     qry.obs['batch'] = 'HCR'
#     qry.obs_names = [f'HCR_{i}' for i in range(qry.n_obs)]
    
#     joint = ad.concat([ref, qry], join='inner')
#     joint.obs['cluster_label'] = 'Unknown'
#     joint.obs.loc[joint.obs['batch'] == 'ABC', 'cluster_label'] = boot_meta['cluster'].astype(str).values
#     scvi.model.SCVI.setup_anndata(joint, batch_key='batch')
    
#     batch = joint.obs['batch'].values
#     hcr_idx = np.where(batch == 'HCR')[0]
#     abc_idx = np.where(batch == 'ABC')[0]
    
#     n_genes = joint.n_vars
#     n_cells = joint.n_obs
#     print(f'{n_cells} cells, {n_genes} genes')   # sanity check
    
#     model = scvi.model.SCVI(
#         joint,
#         n_layers=1,
#         n_hidden=32,
#         n_latent=max(2, min(5, n_genes // 4)),
#         dropout_rate=0.1,
#         dispersion='gene-batch',
#         gene_likelihood='nb',
#         encode_covariates=False,
#         use_observed_lib_size=False,
#     )
    
#     model.train(
#         max_epochs=400,
#         batch_size=128,
#         train_size=0.9,
#         validation_size=0.1,
#         shuffle_set_split=True,
#         early_stopping=True,
#         early_stopping_monitor='elbo_validation',
#         early_stopping_patience=20,
#         early_stopping_min_delta=0.0,
#         plan_kwargs=dict(lr=1e-3, n_epochs_kl_warmup=50),
#     )
    
#     lvae = scvi.model.SCANVI.from_scvi_model(
#         model, unlabeled_category='Unknown', labels_key='cluster_label'
#     )
#     lvae.train(max_epochs=100, n_samples_per_label=50)
    
#     pred = lvae.predict(joint[hcr_idx])           # predicted ABC cluster per HCR cell
#     print(pd.Series(pred).value_counts())
    
#     hcr_idx = np.where(joint.obs['batch'] == 'HCR')[0]
#     norm = model.get_normalized_expression(
#         joint, indices=hcr_idx, transform_batch='ABC',
#         library_size=1, n_samples=25, return_numpy=True,
#     )
#     lib = np.median(boot_mat.sum(axis=1))
#     mu = np.round(norm * lib)
    
   
    
#     ref_adata = AnnData(np.asarray(boot_mat, dtype=np.float64))
#     ref_adata.obs['batch'] = 'ABC'
    
#     qry_adata = AnnData(np.asarray(HCR_exp_target, dtype=np.float64))
#     qry_adata.obs['batch'] = 'HCR'
    
#     scvi.model.SCVI.setup_anndata(ref_adata, batch_key='batch')
    
#     n_layers = 3
#     n_latent = 16
    
#     # ref_model = scvi.model.SCVI(
#     #     ref_adata,
#     #     n_layers=n_layers,
#     #     n_latent=n_latent,
#     #     use_observed_lib_size=False
#     # )
    
#     # ref_model.train(max_epochs=100,
#     #             early_stopping=True,
#     #             early_stopping_monitor="reconstruction_loss_validation",
#     #             early_stopping_patience=2)
    
#     ref_model = scvi.model.SCVI(
#         ref_adata, n_layers=1, n_hidden=16, n_latent=2, dropout_rate=0.0
#     )
    
#     ref_model.train(max_epochs=500, batch_size=31, train_size=1.0,
#                 early_stopping=False, plan_kwargs=dict(lr=1e-2))
    
    
#     scvi.model.SCVI.prepare_query_anndata(qry_adata, ref_model)
#     qry_model = scvi.model.SCVI.load_query_data(qry_adata, ref_model)
#     qry_model.train(
#         max_epochs=500,
#         plan_kwargs=dict(weight_decay=0.0),   # avoid shrinking the new batch parameters
#         )
    
#     norm = qry_model.get_normalized_expression(
#         transform_batch='ABC',
#         library_size=1,
#         n_samples=25,
#         return_numpy=True,
#     )
           
#     # lib = qry_adata.X.sum(axis=1).reshape(-1, 1)
#     lib = np.median(np.sum(boot_mat, axis=1))
#     mu = np.round(norm * lib)
    
#     # assign batch
#     n_HCR = HCR_exp_target.shape[0]
#     n_ABC = boot_mat.shape[0]
    
#     adata.obs['batch'] = np.concatenate((n_HCR*['HCR'], n_ABC*['ABC']))
#     adata.var_names = HCR_genes
    
#     n_layers = 3
#     n_latent = 16
        
#     scvi.model.SCVI.setup_anndata(adata, batch_key="batch")
    
#     model = scvi.model.SCVI(
#         adata,
#         n_layers=n_layers,
#         n_latent=n_latent
#     )
    
#     model.train(max_epochs=100,
#                 early_stopping=True,
#                 early_stopping_monitor="reconstruction_loss_validation",
#                 early_stopping_patience=2)
    
#     adata.obsm["X_scVI"] = model.get_latent_representation(adata)
    
#     # sce.pp.harmony_integrate(adata, 
#     #                          "batch",
#     #                          basis="X_scVI",
#     #                          max_iter_harmony=100,
#     #                          max_iter_kmeans=20)
    
#     HCR_bool = (adata.obs['batch'].values == 'HCR')
#     ABC_bool = (adata.obs['batch'].values == 'ABC')
    
#     from sklearn.neighbors import KNeighborsClassifier
#     neigh = KNeighborsClassifier(n_neighbors=5)
    
#     X = adata.obsm['X_pca_harmony']
#     X = X[ABC_bool,:]
#     y = boot_meta[level].values
#     neigh.fit(X, y)
    
#     X = adata.obsm['X_pca_harmony']
#     X = X[HCR_bool,:]
#     y = neigh.predict(X)
    
#     target_cell_df[level] = y
    
#     return target_cell_df

#%%

# HCR_exp_target = HCR_exp

# adata = AnnData(np.vstack((HCR_exp_target, boot_mat)))

# gene_names = [str(g) for g in HCR_genes[:-1]] + ['Snap25+Atp1b1']
# var = pd.DataFrame(index=gene_names)

# ref = AnnData(np.asarray(boot_mat, dtype=np.float32), var=var.copy())
# ref.obs['batch'] = 'ABC'
# ref.obs_names = [f'ABC_{i}' for i in range(ref.n_obs)]

# qry = AnnData(np.asarray(HCR_exp_target, dtype=np.float32), var=var.copy())
# qry.obs['batch'] = 'HCR'
# qry.obs_names = [f'HCR_{i}' for i in range(qry.n_obs)]

# joint = ad.concat([ref, qry], join='inner')
# joint.obs['cluster_label'] = 'Unknown'
# joint.obs.loc[joint.obs['batch'] == 'ABC', 'cluster_label'] = boot_meta['cluster'].astype(str).values
# scvi.model.SCVI.setup_anndata(joint, batch_key='batch')

# batch = joint.obs['batch'].values
# hcr_idx = np.where(batch == 'HCR')[0]
# abc_idx = np.where(batch == 'ABC')[0]

# n_genes = joint.n_vars
# n_cells = joint.n_obs

# model = scvi.model.SCVI(
#     joint,
#     n_layers=1,
#     n_hidden=128,
#     n_latent=10,
#     dropout_rate=0.1,
#     dispersion='gene-batch',
#     gene_likelihood='nb',
#     encode_covariates=False,
#     use_observed_lib_size=False,
# )

# model.train(
#     max_epochs=400,
#     batch_size=128,
#     train_size=0.9,
#     validation_size=0.1,
#     shuffle_set_split=True,
#     early_stopping=True,
#     early_stopping_monitor='elbo_validation',
#     early_stopping_patience=20,
#     early_stopping_min_delta=0.0,
#     plan_kwargs=dict(lr=1e-3, n_epochs_kl_warmup=50),
# )

# lvae = scvi.model.SCANVI.from_scvi_model(
#     model, unlabeled_category='Unknown', labels_key='cluster_label'
# )
# lvae.train(max_epochs=100, n_samples_per_label=50)

# pred = lvae.predict(joint[hcr_idx])           # predicted ABC cluster per HCR cell
# print(pd.Series(pred).value_counts())

# hcr_idx = np.where(joint.obs['batch'] == 'HCR')[0]
# norm = model.get_normalized_expression(
#     joint, indices=hcr_idx, transform_batch='ABC',
#     library_size=1, n_samples=1, return_numpy=True,
# )
# lib = np.median(boot_mat.sum(axis=1))
# mu = np.round(norm * lib)



# ref_adata = AnnData(np.asarray(boot_mat, dtype=np.float64))
# ref_adata.obs['batch'] = 'ABC'

# qry_adata = AnnData(np.asarray(HCR_exp_target, dtype=np.float64))
# qry_adata.obs['batch'] = 'HCR'

# scvi.model.SCVI.setup_anndata(ref_adata, batch_key='batch')

# ref_model = scvi.model.SCVI(
#     ref_adata, n_layers=1, n_hidden=128, n_latent=4, dropout_rate=0.1,
#     use_layer_norm="both",
#     use_batch_norm="none",
#     encode_covariates=True,
# )

# ref_model.train(max_epochs=400,
#                 batch_size=128,
#                 train_size=0.9,
#                 validation_size=0.1,
#                 shuffle_set_split=True,
#                 early_stopping=True,
#                 early_stopping_monitor='elbo_validation',
#                 early_stopping_patience=20,
#                 early_stopping_min_delta=0.0,
#                 plan_kwargs=dict(lr=1e-3))


# scvi.model.SCVI.prepare_query_anndata(qry_adata, ref_model)
# qry_model = scvi.model.SCVI.load_query_data(qry_adata, ref_model)
# qry_model.train(
#     max_epochs=100,
#     plan_kwargs=dict(weight_decay=0.0)
#     )

# norm = qry_model.get_normalized_expression(
#     transform_batch='ABC',
#     library_size=1,
#     n_samples=25,
#     return_numpy=True,
# )
       
# lib = np.median(np.sum(boot_mat, axis=1))
# mu = np.round(norm * lib)

#%%

# Column names have spaces/hyphens, so normalize them first
df = cell_df.rename(columns={"Z-plane": "z_plane", "Principal Plane": "pp"})
df["pp_python"] = df["z_plane"] + df["pp"] - 2

def plot_avg_spots(df, gene, ax=None, sem=True):
    g = df.groupby("pp_python")[gene]
    stats = g.agg(["mean", "sem", "count"]).reset_index()

    if ax is None:
        fig, ax = plt.subplots(figsize=(8, 4))

    ax.errorbar(
        stats["pp_python"], stats["mean"],
        yerr=stats["sem"] if sem else None,
        fmt="-o", capsize=3,
    )
    ax.set_ylim(bottom=0)  # force y-axis to start at 0
    ax.set_xlabel("pp_python")
    ax.set_ylabel(f"Mean {gene} spots per cell")
    ax.set_title(f"{gene}: average spots per cell by pp_python")
    return stats

stats = plot_avg_spots(df, "tshz2")
plt.tight_layout()
plt.show()
