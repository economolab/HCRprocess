# -*- coding: utf-8 -*-
"""
Take a fully completed HCRprocess image directory and turn it into a data
matrix.
"""

# %% imports

import os
import pickle
import tifffile

import numpy as np
import pandas as pd

from tqdm import tqdm

from analysis_utils import matrix_utils, filter_data, img_utils

#%% 

def load_section(data_dir, mode='curated', CCF_idx=[131, 842]):

    uniq_id, post_dir, exp_name = matrix_utils.derive_params(data_dir)
    data_f, reg_f, bin_f, mask_f, mask_im_f = matrix_utils.build_paths(data_dir, 
                                                                       uniq_id, 
                                                                       post_dir, 
                                                                       exp_name,
                                                                       mode=mode)

    
    mask_df = pd.read_csv(os.path.join(data_dir,mask_f))
    
    match mode:
        case 'curated':
            bin_df = pd.read_csv(os.path.join(data_dir,bin_f))
            cell_df = matrix_utils.build_cell_df(mask_df, bin_df=bin_df)
        case 'uncurated':
            cell_df = matrix_utils.build_cell_df(mask_df, 
                                                 remove_unassessed=False,
                                                 remove_bad=False)
                
    data_f = matrix_utils.remove_label_channels(data_f)
    quant_genes = [f[3:-7] for f in data_f]
    quant_genes, data_f = matrix_utils.remove_uncountable_genes(quant_genes, data_f)
    quant_genes = [gene.lower() for gene in quant_genes]
        
    for quant_gene in quant_genes:
        cell_df.insert(cell_df.shape[1],quant_gene,np.zeros(cell_df.shape[0]))
        
    cell_df['Cell ID'] = cell_df['Cell ID'].astype(str)
    for i in range(cell_df.shape[0]):
        cell_df.loc[i,"Cell ID"] = exp_name + '_' + uniq_id + '_' + str(i+1)
        
    section_norm_factors = {}
    quant_gene_ims = []
    
    for i in tqdm(range(len(data_f)),desc='Loading images...'):
        im = tifffile.imread(os.path.join(data_dir,data_f[i]))
        im = np.transpose(im,[1,2,0])
        im[np.isnan(im)] = 0
        quant_gene_ims.append(im)
        
    quant_gene_ims = dict(zip(quant_genes, quant_gene_ims))
        
    match mode:
        
        case 'curated':
            
            masks_im = tifffile.imread(mask_im_f)
            masks_im = np.transpose(masks_im,[1,2,0])
            
            cp_mask_im_f = os.path.join(os.path.dirname(mask_im_f), uniq_id + '_cp_masks.tif')
            cp_masks_im = tifffile.imread(cp_mask_im_f)
            cp_masks_im = np.transpose(cp_masks_im,[1,2,0])
            cp_masks_im = (cp_masks_im > 0)
            
            ccf_vol_f = os.path.join(post_dir,'CCF_vols',uniq_id,uniq_id+'annotation.tif')
            ccf_vol = tifffile.imread(ccf_vol_f)
            ccf_vol = np.transpose(ccf_vol,[1,2,0])
            ccf_vol = np.isin(ccf_vol, CCF_idx) # 131 = IRN, 842 = PARN
            
            row_slice, col_slice = img_utils.make_crop_slices_ccf(ccf_vol)
            
        case 'uncurated':
            
            cp_mask_im_f = os.path.join(os.path.dirname(mask_im_f), uniq_id + '_cp_masks.tif')
            cp_masks_im = tifffile.imread(cp_mask_im_f)
            cp_masks_im = np.transpose(cp_masks_im,[1,2,0])
            
            masks_im = cp_masks_im.copy()
            cp_masks_im = (cp_masks_im > 0)
            
            pp_masks_im = None
            ccf_vol = None
            row_slice, col_slice = (None, None)
    
    pp_masks_im = filter_data.filt_masks_im_pp(masks_im, cell_df)
    
    section = {}
    section["cell_df"] = cell_df
    section["section_norm_factors"] = section_norm_factors
    section["uniq_id"] = uniq_id
    section["quant_genes"] = quant_genes
    section["quant_gene_ims"] = quant_gene_ims
    section["pp_masks_im"] = pp_masks_im
    section["cp_masks_im"] = cp_masks_im
    section["ccf_vol"] = ccf_vol
    section["row_slice"] = row_slice
    section["col_slice"] = col_slice
    section["mode"] = mode
    
    return section

gene_to_fluo = {
    "phox2b": "Alexa Fluor 594",
    "ralyl": "Alexa Fluor 647",
    "slc17a6": "Alexa Fluor 488",
    "tenm2": "Alexa Fluor 546",
    "ebf3": "Alexa Fluor 647",
    "pcp4": "Alexa Fluor 594",
    "slc32a1": "Alexa Fluor 488",
    "tshz2": "Alexa Fluor 546",
    "alcam": "Alexa Fluor 546",
    "celf2": "Alexa Fluor 647",
    "meis2": "Alexa Fluor 594",
    "rph3a": "Alexa Fluor 488",
    "robo1": "Alexa Fluor 647",
    "slc5a7": "Alexa Fluor 488",
    "syt1": "Alexa Fluor 594",
    "zfhx3": "Alexa Fluor 546",
    "fam84b": "Alexa Fluor 647",
    "rorb": "Alexa Fluor 594"
    }

dff_genes = ['rph3a', 'snap25-atp1b1']
dff_gene_im_fs = ['r3_rph3a488.tif', 'r1_neur445.tif']
    
#%%

# data_dirs = ['D:\\2026-09-12_FN_SNr_2\\post\\core_output\\s02L',
#              'D:\\2026-09-12_FN_SNr_2\\post\\core_output\\s02R']

# data_dirs = ['D:\\2026-09-12_FN_SNr_2\\post\\core_output\\s01L']

data_dirs = ['D:\\2026-10-30_contra_1\\post\\core_output\\s02L']

# data_dirs = ["D:\\2026-12-04_SDS_ONProK\\post\\core_output\\s03_SDS_ONProK"]

# data_dirs = ['D:\\2026-09-12_FN_SNr_2\\post\\core_output\\s01L',
#              'D:\\2026-09-12_FN_SNr_2\\post\\core_output\\s01R',
#              'D:\\2026-09-12_FN_SNr_2\\post\\core_output\\s02L',
#              'D:\\2026-09-12_FN_SNr_2\\post\\core_output\\s02R']

for data_dir in data_dirs:
    
    section = load_section(data_dir, mode='curated')
    
    # section = load_section(data_dir)
    # row_slice = section["row_slice"]
    # col_slice = section["col_slice"]

    for gene in section["quant_genes"]:
        
        fluo = gene_to_fluo[gene]
        
        matrix_utils.set_thresh(section, gene, fluo, data_dir, 
                                num_evals=100, plot_fit=True, second_iter=True)
        
        # fluo = gene_to_fluo[gene]
        # image = section["quant_gene_ims"][gene].copy()
        # image = image[row_slice, col_slice, :]
        # cp_masks_im_crop = section["cp_masks_im"].copy()
        # cp_masks_im_crop = cp_masks_im_crop[row_slice, col_slice, :]
        # ccf_vol_crop = section["ccf_vol"].copy()
        # ccf_vol_crop = ccf_vol_crop[row_slice, col_slice, :]
        
        # matrix_utils.set_thresh(image, fluo, cp_masks_im_crop, data_dir, 
        #                         ccf_vol=ccf_vol_crop, gene=gene, num_evals=100, plot_fit=False, second_iter=True)
        
        
#%%

# data_dirs = ['D:\\2026-09-12_FN_SNr_2\\post\\core_output\\s01L',
#              'D:\\2026-09-12_FN_SNr_2\\post\\core_output\\s01R',
#              'D:\\2026-09-12_FN_SNr_2\\post\\core_output\\s02L',
#              'D:\\2026-09-12_FN_SNr_2\\post\\core_output\\s02R']

# data_dirs = ['D:\\2026-09-12_FN_SNr_2\\post\\core_output\\s01L']

data_dirs = ['D:\\2026-10-30_contra_1\\post\\core_output\\s02L']

# data_dirs = ['D:\\2026-09-12_FN_SNr_2\\post\\core_output\\s01L',
#              'D:\\2026-09-12_FN_SNr_2\\post\\core_output\\s01R',
#              'D:\\2026-09-12_FN_SNr_2\\post\\core_output\\s02L',
#              'D:\\2026-09-12_FN_SNr_2\\post\\core_output\\s02R']



for data_dir in data_dirs:
    
    section = load_section(data_dir, mode='curated')

    for gene in section["quant_genes"]:
        
        fluo = gene_to_fluo[gene]

        cell_df, section_norm_factors, num_spots = matrix_utils.quantify_gene(section, gene, fluo, data_dir, 
                                                                              load_thresh=True,
                                                                              return_num_spots=True)
        
        section["cell_df"] = cell_df
        section["section_norm_factors"] = section_norm_factors
        
    for i in range(len(dff_genes)):
        
        gene = dff_genes[i]
        dff_gene_im_f = dff_gene_im_fs[i]
        dff_gene_im_f = os.path.join(data_dir, dff_gene_im_f)
        
        cell_df, section_norm_factors = matrix_utils.quant_gene_dff(cell_df, 
                                                                    section_norm_factors, 
                                                                    dff_gene_im_f, 
                                                                    pp_masks_im, 
                                                                    cp_masks_im, 
                                                                    ccf_vol,
                                                                    gene, 
                                                                    uniq_id,
                                                                    crop_im=True, 
                                                                    row_slice=row_slice, 
                                                                    col_slice=col_slice)
        
    masks, counts = np.unique(section["pp_masks_im"], return_counts=True)
    cell_df["cell_area"] = cell_df["Mask ID"].map(dict(zip(masks, counts)))
    
    section = img_utils.register_cells_to_ccf(section, data_dir)
        
    cell_df.to_csv(os.path.join(data_dir,section["uniq_id"]+'_cell_matrix.csv'))
    with open(os.path.join(data_dir,section["uniq_id"]+'_norm_factors.pkl'), "wb") as f:
        pickle.dump(section_norm_factors, f)
        
#%%

section = img_utils.register_cells_to_ccf(section, data_dir)

#%%

img_utils.overlay_slice(section, 1076)

#%%

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

pt_col = {0: 1, 1: 0, 2: 2}   # array axis -> column of [x, y, z] points (x=col, y=row, z=plane)

def overlay_slice(labels, pts, axis, s, thickness=1.5):
    other = [a for a in range(3) if a != axis]
    img = np.take(labels, s, axis=axis)

    ids, inv = np.unique(img, return_inverse=True)
    inv = inv.reshape(img.shape)
    colors = np.random.default_rng(0).random((len(ids), 3)) * 0.35 + 0.1
    colors[ids == 0] = 0                                  # background black

    near = np.abs(pts[:, pt_col[axis]] - s) <= thickness
    p = pts[near]

    fig, ax = plt.subplots()
    ax.imshow(inv, cmap=ListedColormap(colors), interpolation="nearest")
    ax.scatter(p[:, pt_col[other[1]]], p[:, pt_col[other[0]]],
               s=10, c="w", edgecolors="k", linewidths=0.4)
    ax.set_title(f"axis {axis}, slice {s}, {near.sum()} points")

    def fmt(x, y):
        c, r = int(round(x)), int(round(y))
        if 0 <= r < img.shape[0] and 0 <= c < img.shape[1]:
            return f"row={r} col={c} label={img[r, c]}"
        return ""
    ax.format_coord = fmt

    plt.show()

overlay_slice(ccf_volume, pts, axis=2, s=1078, thickness=0.5)

#%%
idx = np.round(pts[:, [1, 0, 2]]).astype(int)     # x,y,z -> row,col,plane

ccf_index = []
for i in range(pts.shape[0]):
    x, y, z = pts[i]
    ccf_index.append(ccf_volume[int(round(y)), int(round(x)), int(round(z))])

section["cell_df"]['ccf_index'] = ccf_index

#%%

def dist_to_intended(volume, pts, intended, wrong_mask, R=15):
    """pts: (N,3) [x,y,z]; intended: (N,) expected label per point;
    wrong_mask: bool (N,) points whose current label != intended."""
    out = []
    shape = np.array(volume.shape)
    for n in np.flatnonzero(wrong_mask):
        c = pts[n, [1, 0, 2]]                         # row, col, plane (float)
        ci = np.round(c).astype(int)
        lo = np.maximum(ci - R, 0)
        hi = np.minimum(ci + R + 1, shape)
        win = volume[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]]
        vox = np.argwhere(win == intended[n]) + lo    # row, col, plane of intended voxels
        if len(vox) == 0:
            out.append((n, np.inf, np.full(3, np.nan)))
            continue
        d = vox - c                                   # vectors from point to voxel centers
        k = np.argmin(np.linalg.norm(d, axis=1))
        out.append((n, np.linalg.norm(d[k]), d[k][[1, 0, 2]]))   # offset reported as x,y,z
    return out

labels_now = section["cell_df"]["ccf_index"].values   # current labels from your lookup
intended = np.array([el if el in (842, 131) else 131 for el in labels_now])
wrong = (labels_now != intended)                       # `intended` = your expected label per cell
res = dist_to_intended(ccf_volume, pts, intended, wrong)

dists = np.array([r[1] for r in res])
offs  = np.array([r[2] for r in res])
print("n wrong:", len(res))
print("distance (voxels): min %.2f  median %.2f  max %.2f" % (dists.min(), np.median(dists), dists.max()))
print("mean offset to intended voxel (x,y,z):", np.nanmean(offs, axis=0))
                                        
#%%

for i in range(len(dff_genes)):
    
    gene = dff_genes[i]
    dff_gene_im_f = dff_gene_im_fs[i]
    dff_gene_im_f = os.path.join(data_dir, dff_gene_im_f)
    
    cell_df, section_norm_factors = matrix_utils.quant_gene_dff(cell_df, 
                                                                section_norm_factors, 
                                                                dff_gene_im_f, 
                                                                pp_masks_im, 
                                                                cp_masks_im, 
                                                                gene, 
                                                                uniq_id,
                                                                crop_im=True, 
                                                                row_slice=row_slice, 
                                                                col_slice=col_slice)
    
#%%

image = quant_gene_ims[gene].copy()
fluo = gene_to_fluo[gene]

cell_df, section_norm_factors, num_spots = matrix_utils.quantify_gene(cell_df, 
                                                                      gene, 
                                                                      image, 
                                                                      pp_masks_im, 
                                                                      cp_masks_im, 
                                                                      section_norm_factors, 
                                                                      fluo, 
                                                                      data_dir, 
                                                                      uniq_id,
                                                                      load_thresh=True, 
                                                                      crop_im=True, 
                                                                      row_slice=row_slice, 
                                                                      col_slice=col_slice, 
                                                                      return_num_spots=True)
        
#%%
fluo = gene_to_fluo[gene]
image = quant_gene_ims[gene].copy()
image = image[row_slice, col_slice, :]
cp_masks_im_crop = cp_masks_im.copy()
cp_masks_im_crop = cp_masks_im_crop[row_slice, col_slice, :]
ccf_vol_crop = ccf_vol.copy()
ccf_vol_crop = ccf_vol[row_slice, col_slice, :]


matrix_utils.set_thresh(image, fluo, cp_masks_im_crop, ccf_vol_crop, data_dir, gene=gene, num_evals=100, plot_fit=False, second_iter=True)
    
#%%


#%%
threshs_genes = []
for gene in quant_genes:
    threshs_path = os.path.join(data_dir, gene + '_threshs.csv')
    if os.path.exists(threshs_path):
        threshs = np.loadtxt(threshs_path, delimiter=',')
        threshs_genes.append(threshs)
   

#%% explicit and derived params

data_dir = 'D:\\2026-09-12_FN_SNr_2\\post\\core_output\\s01L'

uniq_id, post_dir, exp_name = matrix_utils.derive_params(data_dir)
data_f, reg_f, bin_f, mask_f, mask_im_f = matrix_utils.build_paths(data_dir, 
                                                                   uniq_id, 
                                                                   post_dir, 
                                                                   exp_name,
                                                                   mode='curated')

remove_b = False

#%% load everything

mask_df = pd.read_csv(os.path.join(data_dir,mask_f))
bin_df = pd.read_csv(os.path.join(data_dir,bin_f))
cell_df = matrix_utils.build_cell_df(mask_df, bin_df)

data_f = matrix_utils.remove_label_channels(data_f)
quant_genes = [f[3:-7] for f in data_f]

if remove_b:
    cell_df = cell_df.loc[:, ~cell_df.columns.str.contains('_b')]
else:
    quant_genes.remove('slc17a6')
    quant_genes.remove('slc32a1')
    quant_genes.remove('rph3a')
    quant_genes.remove('slc5a7')
    data_f = data_f[data_f != 'r1_slc17a6488.tif']
    data_f = data_f[data_f != 'r2_slc32a1488.tif']
    data_f = data_f[data_f != 'r3_rph3a488.tif']
    data_f = data_f[data_f != 'r4_slc5a7488.tif']
    
for quant_gene in quant_genes:
    cell_df.insert(cell_df.shape[1],quant_gene,np.zeros(cell_df.shape[0]))
    
cell_df['Cell ID'] = cell_df['Cell ID'].astype(str)
for i in range(cell_df.shape[0]):
    cell_df.loc[i,"Cell ID"] = exp_name + '_' + uniq_id + '_' + str(i+1)
    
section_norm_factors = {}
    
gene_to_fluo = {
    "phox2b": "Alexa Fluor 594",
    "ralyl": "Alexa Fluor 647",
    "slc17a6": "Alexa Fluor 488",
    "tenm2": "Alexa Fluor 546",
    "ebf3": "Alexa Fluor 647",
    "pcp4": "Alexa Fluor 594",
    "slc32a1": "Alexa Fluor 488",
    "tshz2": "Alexa Fluor 546",
    "alcam": "Alexa Fluor 546",
    "celf2": "Alexa Fluor 647",
    "meis2": "Alexa Fluor 594",
    "rph3a": "Alexa Fluor 488",
    "robo1": "Alexa Fluor 647",
    "slc5a7": "Alexa Fluor 488",
    "syt1": "Alexa Fluor 594",
    "zfhx3": "Alexa Fluor 546"
    }

    
#%% load images

quant_gene_ims = []

for i in tqdm(range(len(data_f)),desc='Loading images...'):
    im = tifffile.imread(os.path.join(data_dir,data_f[i]))
    im = np.transpose(im,[1,2,0])
    im[np.isnan(im)] = 0
    quant_gene_ims.append(im)
    
quant_gene_ims = dict(zip(quant_genes, quant_gene_ims))
    
masks_im = tifffile.imread(mask_im_f)
masks_im = np.transpose(masks_im,[1,2,0])

cp_mask_im_f = os.path.join(os.path.dirname(mask_im_f), uniq_id + '_cp_masks.tif')
cp_masks_im = tifffile.imread(cp_mask_im_f)
cp_masks_im = np.transpose(cp_masks_im,[1,2,0])
cp_masks_im = (cp_masks_im > 0)

pp_masks_im = filter_data.filt_masks_im_pp(masks_im, cell_df)
row_slice, col_slice = img_utils.make_crop_slices(pp_masks_im)

#%%


from analysis_utils import matrix_utils, filter_data, img_utils

print(gene)
fluo = gene_to_fluo[gene]
image = quant_gene_ims[gene].copy()
image = image[row_slice, col_slice, :]
cp_masks_im_crop = cp_masks_im[row_slice, col_slice, :]

matrix_utils.set_thresh(image, fluo, data_dir, cp_masks_im_crop, gene=gene, num_evals=100, plot_fit=True, second_iter=True)


#%% 

for gene in quant_genes:
    
    print(gene)
    fluo = gene_to_fluo[gene]
    image = quant_gene_ims[gene].copy()
    image = image[row_slice, col_slice, :]

    matrix_utils.set_thresh(image, fluo, data_dir, gene=gene, num_evals=100, plot_fit=False)
    
#%% 

# genes_to_quant = ['phox2b', 'ralyl', 'zfhx3']

num_spots_dict = {}

for gene in quant_genes:
    
    image = quant_gene_ims[gene].copy()
    
    cell_df, section_norm_factors, num_spots_dict[gene] = matrix_utils.quantify_gene(cell_df, 
                                                                                     gene, 
                                                                                     image, 
                                                                                     pp_masks_im, 
                                                                                     cp_masks_im, 
                                                                                     section_norm_factors, 
                                                                                     fluo, 
                                                                                     data_dir, 
                                                                                     uniq_id,
                                                                                     crop_im=True, 
                                                                                     row_slice=row_slice, 
                                                                                     col_slice=col_slice, 
                                                                                     return_num_spots=True)
    
#%% quantified genes (delta F over F, no spot counting)

gene = 'rph3a'
im_f = os.path.join(data_dir,'r3_rph3a488.tif')

cell_df, section_norm_factors = matrix_utils.quant_gene_dff(cell_df, 
                                                            section_norm_factors,
                                                            im_f,
                                                            pp_masks_im,
                                                            cp_masks_im,
                                                            gene, 
                                                            uniq_id,
                                                            crop_im=True, 
                                                            row_slice=row_slice, 
                                                            col_slice=col_slice)

gene = 'snap25/atp1b1'
im_f = os.path.join(data_dir,'r1_neur445.tif')

cell_df, section_norm_factors = matrix_utils.quant_gene_dff(cell_df, 
                                                            section_norm_factors,
                                                            im_f,
                                                            pp_masks_im,
                                                            cp_masks_im,
                                                            gene, 
                                                            uniq_id,
                                                            crop_im=True, 
                                                            row_slice=row_slice, 
                                                            col_slice=col_slice)

#%%

exp_dir = 'D:\\2026-09-12_FN_SNr_2'
principal_section = 's01L'
skip_ids = []

core_dir = os.path.join(exp_dir,'post')
core_dir = os.path.join(core_dir,'core_output')

uniq_ids = [f for f in os.listdir(core_dir) if os.path.isdir(os.path.join(core_dir, f))]
uniq_ids = [uniq_id for uniq_id in uniq_ids if uniq_id not in skip_ids]
has_cell_mat = np.zeros(len(uniq_ids), dtype=bool)

for i, uniq_id in enumerate(uniq_ids):
    for f in os.listdir(os.path.join(core_dir, uniq_id)):
        if 'cell_matrix' in f:
            has_cell_mat[i] = True

cell_mats = {}
section_norm_factors_list = []
for i, uniq_id in enumerate(uniq_ids):
    if has_cell_mat[i]:
        cell_mats[uniq_id] = pd.read_csv(os.path.join(core_dir, uniq_id, uniq_id+'_cell_matrix.csv'),
                                         index_col=0)
        with open(os.path.join(core_dir,uniq_id,uniq_id+'_norm_factors.pkl'), "rb") as f:
            section_norm_factors_list.append(pickle.load(f))
        
section_norm_factors = {}
for d in section_norm_factors_list:
    for (outer_key, inner_key), value in d.items():
        if outer_key not in section_norm_factors:
            section_norm_factors[outer_key] = {}
        section_norm_factors[outer_key][inner_key] = value

genes = list(section_norm_factors[principal_section].keys())
sections = list(section_norm_factors.keys())
sections.remove(principal_section)

section_correction_factors = {}
for section in sections:
    section_correction_factors[section] = {}
    for gene in genes:
        section_correction_factors[section][gene] = section_norm_factors[principal_section][gene] / section_norm_factors[section][gene]

for section in sections:
    for gene in genes:
        cell_mats[section][gene] = cell_mats[section][gene] * section_correction_factors[section][gene]

cell_mats[principal_section][genes] = cell_mats[principal_section][genes].round()
cell_mats[principal_section][genes] = cell_mats[principal_section][genes].clip(lower=0)

for section in sections:
    cell_mats[section][genes] = cell_mats[section][genes].round()
    cell_mats[section][genes] = cell_mats[section][genes].clip(lower=0)

combined_cell_mat = pd.concat(list(cell_mats.values()), ignore_index=True)
combined_cell_mat.to_csv(os.path.join(exp_dir,'cell_mat.csv'))

#%%

gene='alcam'

fluo = gene_to_fluo[gene]
image = quant_gene_ims[gene].copy()
image = image[row_slice, col_slice, :]
cp_masks_im_crop = cp_masks_im.copy()
cp_masks_im_crop = cp_masks_im_crop[row_slice, col_slice, :]
ccf_vol_crop = ccf_vol.copy()
ccf_vol_crop = ccf_vol_crop[row_slice, col_slice, :]


matrix_utils.set_thresh(image, fluo, cp_masks_im_crop, ccf_vol_crop, data_dir, gene=gene, num_evals=100, plot_fit=False, second_iter=True)

#%%

gene = 'ralyl'

image = quant_gene_ims[gene].copy()
fluo = gene_to_fluo[gene]

cell_df, section_norm_factors, num_spots = matrix_utils.quantify_gene(cell_df, 
                                                                      gene, 
                                                                      image, 
                                                                      pp_masks_im, 
                                                                      cp_masks_im, 
                                                                      ccf_vol,
                                                                      section_norm_factors, 
                                                                      fluo, 
                                                                      data_dir, 
                                                                      uniq_id,
                                                                      load_thresh=True, 
                                                                      crop_im=True, 
                                                                      row_slice=row_slice, 
                                                                      col_slice=col_slice, 
                                                                      return_num_spots=True)

#%%

import matplotlib.pyplot as plt

manual_masks_dfs = []

data_dirs = ['D:\\2026-09-12_FN_SNr_2\\post\\masks\\s01L',
             'D:\\2026-09-12_FN_SNr_2\\post\\masks\\s01R',
             'D:\\2026-09-12_FN_SNr_2\\post\\masks\\s02L',
             'D:\\2026-09-12_FN_SNr_2\\post\\masks\\s02R']

for data_dir in data_dirs:
    
    manual_masks_dfs.append(pd.read_csv(os.path.join(data_dir,'manual_masks.txt')))
    
num_dtom = 0
num_egfp = 0

for df in manual_masks_dfs:
    num_dtom += np.sum(df['dTom546'])
    num_egfp += np.sum(df['EGFP488'])
    
num_dtom_final = np.sum(cell_df['dtom_b'])
num_egfp_final = np.sum(cell_df['egfp_b'])

#%%

categories = ['dTom-Flp-FN', 'EGFP-Cre-SNr']
marked = [num_dtom, num_egfp]               # one value per category
postqc = [num_dtom_final, num_egfp_final]

# ---- custom bar labels (edit these however you like) ----
marked_labels = [f'n = {v:,}' for v in marked]
postqc_labels = [f'n = {f:,}\n({f / m:.1%} kept)' if m else f'n = {f:,}'
                 for f, m in zip(postqc, marked)]
# or fully manual:
# marked_labels = ['label A', 'label B']
# postqc_labels = ['label C', 'label D']

x = np.arange(len(categories))
width = 0.36

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 12,
    'axes.titlesize': 14,
    'axes.titleweight': 'bold',
    'axes.labelsize': 12,
})
colors = {'marked': '#A8DADC', 'postqc': '#E76F51'}

fig, ax = plt.subplots(figsize=(6, 4.5), dpi=150)

bars1 = ax.bar(x - width/2, marked, width, label='Marked nuclei',
               color=colors['marked'], edgecolor='white', linewidth=1.2, zorder=3)
bars2 = ax.bar(x + width/2, postqc, width, label='Post-QC neurons',
               color=colors['postqc'], edgecolor='white', linewidth=1.2, zorder=3)

ax.bar_label(bars1, labels=marked_labels, padding=3, fontsize=10, color='#222222')
ax.bar_label(bars2, labels=postqc_labels, padding=3, fontsize=10, color='#222222')

ax.set_xticks(x)
ax.set_xticklabels(categories)
ax.set_ylabel('N')
ax.set_title('Labeled neurons in ant-IRN-PARN\n(4 out of 8 hemispheres)', pad=12)
ax.set_ylim(0, max(marked + postqc) * 1.35)   # headroom for labels and legend

ax.yaxis.grid(True, color='#E5E5E5', linewidth=0.8, zorder=0)
ax.set_axisbelow(True)
ax.spines[['top', 'right']].set_visible(False)
ax.spines[['left', 'bottom']].set_color('#888888')
ax.tick_params(axis='both', colors='#444444', length=0)

ax.legend(frameon=False, loc='upper right', fontsize=10)

plt.tight_layout()
plt.show()

#%%

from ABC_toolbox import ABC_utils, cell_funcs

local_data_dir = r'C:\Users\jpv88\Documents\GenePicker9001_data'
meta = pd.read_csv(os.path.join(local_data_dir, "MO-scRNAseq-meta.csv"), low_memory=False)
exp = np.load(os.path.join(local_data_dir, "MO-scRNAseq-raw.npy"))
freqs = pd.read_pickle(os.path.join(local_data_dir, "MO-MERFISH-freqs.pkl"))

exp_super, meta_super = cell_funcs.boot_super(exp, meta, k=1, boot_factor=1)
boot_mat, boot_meta = cell_funcs.bootstrap_scRNAseq(meta_super, exp_super, freqs, n=30000)

genes = ['Rorb', 'Lratd2']
ABC_genes = list(ABC_utils.load_gene('scRNAseq'))
ABC_gene_idx = [ABC_genes.index(gene) for gene in genes]

boot_mat = boot_mat[:, ABC_gene_idx]

#%%

cell_df_genes = cell_df[['rorb', 'fam84b']]
HCR_exp = cell_df_genes.to_numpy()
idx = 0

bins = np.histogram_bin_edges(np.concatenate([HCR_exp[:,idx], boot_mat[:,idx]]), bins=100)

plt.figure()
plt.hist(HCR_exp[:,idx], bins=bins, alpha=0.5, density=True, label='HCR')
plt.hist(boot_mat[:,idx], bins=bins, alpha=0.5, density=True, label='ABC')
plt.legend()
plt.title('rorb')

#%%

mask_ids = cell_df['Mask ID'].values
max_id = np.max(mask_ids)
LUT = np.full(max_id + 1, 0, dtype=np.uint16)
LUT[mask_ids] = np.round(cell_df['fam84b'].values)

gene_exp_im = LUT[section["pp_masks_im"]]
gene_exp_im = np.moveaxis(gene_exp_im, 2, 0) # move z to the front
gene_exp_im = np.expand_dims(gene_exp_im, 0) # add an empty t dimension at the front

tifffile.imwrite(
    'rorb_exp.tif',
    gene_exp_im,
    bigtiff=True,    
    ome=True,
    metadata={"axes": "TZYX"},
)

plane = 17
plt.imshow(gene_exp_im[:,:,plane], vmax=np.max(gene_exp_im[:,:,plane]))
plt.colorbar()

#%%

fluo = gene_to_fluo[gene]

matrix_utils.set_thresh(section, gene, fluo, data_dir, 
                        num_evals=100, plot_fit=True, second_iter=True)

