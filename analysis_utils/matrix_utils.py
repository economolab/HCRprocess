# -*- coding: utf-8 -*-
"""

"""

import bigfish.detection as detection
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import os
import tifffile

from analysis_utils import img_utils
from bigfish.stack import log_filter
from bigfish.detection.spot_detection import local_maximum_detection, spots_thresholding
from estimateBackground import estimateBackground
from kneed import KneeLocator
from scipy import ndimage
from scipy.ndimage import distance_transform_edt, uniform_filter1d
from tqdm import tqdm
from sklearn.base import BaseEstimator, RegressorMixin
from sklearn.utils.validation import check_X_y, check_array, check_is_fitted
from sklearn.linear_model import RANSACRegressor
from sklearn.preprocessing import MinMaxScaler

import anndata as ad
import scanpy as sc

def derive_params(data_dir):
    
    (head,uniq_id) = os.path.split(data_dir)
    (post_dir,tail) = os.path.split(head)
    (head,tail) =  os.path.split(post_dir)
    (head,tail) = os.path.split(head)
    exp_name = tail[11:]
    
    return uniq_id, post_dir, exp_name

# Check if any tokens are in a string. Returns bool
def check_for_tokens(string, tokens):
    
    TF = any([token.casefold() in string.casefold() for token in tokens])
    
    return TF

def build_paths(data_dir, uniq_id, post_dir, exp_name, mode='curated'):
    
    reg_tokens = ['nt', 'neur', 'snap25']
    bin_tokens = ['bin']
    curated_mask_tokens = ['final_qc_masks']
    uncurated_mask_tokens = ['uncurated_masks']
    data_f = np.array(os.listdir(data_dir))
    
    reg_f_mask = [check_for_tokens(f,reg_tokens) for f in data_f]
    reg_f = data_f[reg_f_mask]
    data_f = data_f[np.invert(reg_f_mask)]
    
    bin_f_mask = [check_for_tokens(f,bin_tokens) for f in data_f]
    bin_f = data_f[bin_f_mask]
    if bin_f.size != 0:
        bin_f = str(bin_f[0])
    data_f = data_f[np.invert(bin_f_mask)]
    
    match mode:
        
        case 'curated':
            
            mask_f_mask = [check_for_tokens(f,curated_mask_tokens) for f in data_f]
            mask_f = data_f[mask_f_mask]
            mask_f = str(mask_f[0])
            data_f = data_f[np.invert(mask_f_mask)]
            
            mask_im_dir = os.path.join(post_dir,'masks',uniq_id)
            mask_im_dir_f = np.array(os.listdir(mask_im_dir))
            mask_im_f_mask = [check_for_tokens(f,['masks_qc.tif']) for f in mask_im_dir_f]
            mask_im_f = mask_im_dir_f[mask_im_f_mask]
            mask_im_f = str(mask_im_f[0])
            mask_im_f = os.path.join(mask_im_dir, mask_im_f)
            
        case 'uncurated':
            
            mask_f_mask = [check_for_tokens(f,uncurated_mask_tokens) for f in data_f]
            mask_f = data_f[mask_f_mask]
            mask_f = str(mask_f[0])
            data_f = data_f[np.invert(mask_f_mask)]
            
            mask_im_dir = os.path.join(post_dir,'masks',uniq_id)
            mask_im_dir_f = np.array(os.listdir(mask_im_dir))
            mask_im_f_mask = [check_for_tokens(f,['cp_masks']) for f in mask_im_dir_f]
            mask_im_f = mask_im_dir_f[mask_im_f_mask]
            mask_im_f = str(mask_im_f[0])
            mask_im_f = os.path.join(mask_im_dir, mask_im_f)
            
    tifs_mask = [check_for_tokens(f,['.tif']) for f in data_f]
    data_f = data_f[tifs_mask]
    
    return data_f, reg_f, bin_f, mask_f, mask_im_f

def remove_label_channels(channels):
    
    channels = np.array(channels)
    labels = ['dtom', 'egfp', 'wga', 'ctb', 'auto']
    
    TF = [check_for_tokens(channel, labels) for channel in channels]
    channels_filt = channels[~np.array(TF)]
    
    return channels_filt

def remove_uncountable_genes(quant_genes, data_f):
    
    uncountable_genes = {}
    uncountable_genes['slc17a6'] = 'r1_slc17a6488.tif'
    uncountable_genes['slc32a1'] = 'r2_slc32a1488.tif'
    uncountable_genes['rph3a'] = 'r3_rph3a488.tif'
    uncountable_genes['slc5a7'] = 'r4_slc5a7488.tif'
    
    for gene in uncountable_genes:
        if gene in quant_genes:
            quant_genes.remove(gene)
            data_f = data_f[data_f != uncountable_genes[gene]]
    
    return quant_genes, data_f

def build_cell_df(mask_df, bin_df=None, remove_unassessed=True, remove_bad=True):
    
    cell_df = pd.DataFrame()
    cell_df.insert(0,'Cell ID',mask_df['Mask ID'])
    cell_df.insert(0,'Mask ID',mask_df['Mask ID'])
    cell_df.insert(cell_df.shape[1],'Z-plane',mask_df['Z-plane'])
    cell_df.insert(cell_df.shape[1],'Z-span',mask_df['Z-span'])
    cell_df.insert(cell_df.shape[1],'Principal Plane',mask_df['Principal Plane'])
    cell_df.insert(cell_df.shape[1],'Assessed',mask_df['Assessed'])
    cell_df.insert(cell_df.shape[1],'Result',mask_df['Result'])
    
    if bin_df is not None:
        bin_df.drop(columns='Row',inplace=True)
        bin_genes = list(bin_df.columns)
        for bin_gene in bin_genes:
            cell_df.insert(cell_df.shape[1], bin_gene + '_b', bin_df[bin_gene])
            cell_df[bin_gene + '_b'] = cell_df[bin_gene + '_b'].astype('bool')
    
    if remove_unassessed:
        cell_df = cell_df[cell_df['Assessed'] == 1]
        
    if remove_bad:
        cell_df = cell_df[cell_df['Result'] == 'good']
    
    cell_df.drop(columns=['Assessed','Result'],inplace=True)
    cell_df.reset_index(drop=True,inplace=True)
    
    return cell_df

def count_spots(im, fluo, thresh=None):
    
    psf_sigma = img_utils.calc_psf_sigma(fluo)
    
    if thresh is not None:
        
        spots = detection.detect_spots(im, 
                                       threshold=thresh,
                                       voxel_size=325, 
                                       spot_radius=psf_sigma)
        
    else:
        
        spots = detection.detect_spots(im, 
                                       voxel_size=325, 
                                       spot_radius=psf_sigma)

    try:
        
        spots_post_decomposition, _, _ = detection.decompose_dense(
             im,
             spots=spots,
             voxel_size=325,
             spot_radius=psf_sigma)
        
    except RuntimeError:
        
        print('Unable to build reference spot: this plane is likely out of focus')
        spots_post_decomposition = spots
            
    return spots_post_decomposition


def find_zstack_thresh_bigfish(im, fluo):
    
    thresholds_bigfish = []
    psf_sigma = img_utils.calc_psf_sigma(fluo)
    
    for k in tqdm(range(im.shape[2])):
        _, thresh = detection.detect_spots(im[:,:,k], 
                                           return_threshold=True,
                                           voxel_size=325, 
                                           spot_radius=psf_sigma)
        thresholds_bigfish.append(thresh)
        
    thresholds_bigfish = np.array(thresholds_bigfish)
    
    return thresholds_bigfish


class QuadraticRegressor(BaseEstimator, RegressorMixin):
    """
    Fits a quadratic function y = a*x^2 + b*x + c using least squares.

    Works with a single feature (1D x). For multiple features it fits
    each feature's quadratic term plus a shared intercept via least squares
    on [x^2, x, 1].
    """

    def __init__(self):
        pass

    def fit(self, X, y):
        X, y = check_X_y(X, y, ensure_2d=True)
        if X.shape[1] != 1:
            raise ValueError(
                "QuadraticRegressor expects a single feature column (X.shape[1] == 1). "
                "Reshape your data with X.reshape(-1, 1) if needed."
            )

        x = X[:, 0]
        # Design matrix: [x^2, x, 1]
        A = np.column_stack([x**2, x, np.ones_like(x)])

        # Least squares solve
        coeffs, residuals, rank, singular_values = np.linalg.lstsq(A, y, rcond=None)

        self.a_, self.b_, self.c_ = coeffs
        self.coef_ = np.array([self.a_, self.b_])
        self.intercept_ = self.c_
        self.n_features_in_ = 1

        return self

    def predict(self, X):
        check_is_fitted(self, ["a_", "b_", "c_"])
        X = check_array(X, ensure_2d=True)
        x = X[:, 0]
        return self.a_ * x**2 + self.b_ * x + self.c_

    def score(self, X, y):
        # R^2 score (default from RegressorMixin uses this via sklearn's r2_score)
        from sklearn.metrics import r2_score
        return r2_score(y, self.predict(X))
    
def fit_threshold_curve(z_plane, threshs, plot_fit=False, predict_z_plane=None, ransac=True, title=None):
    
    X = z_plane.reshape(-1, 1)
    
    if ransac:
        reg = RANSACRegressor(estimator=QuadraticRegressor(),min_samples=0.5, max_trials=int(1e4))
        reg.fit(X, threshs)
        model, inliers = reg.estimator_, reg.inlier_mask_
    else:
        model = QuadraticRegressor()
        model.fit(X, threshs)
        
    
    if predict_z_plane is not None:
        smooth_thresh = model.predict(predict_z_plane.reshape(-1,1))
    else:
        smooth_thresh = model.predict(X)
    
    if plot_fit:
        
        plt.figure()
        plt.xlabel("Z-index")
        plt.ylabel("Spot counting threshold")
        plt.plot(z_plane, threshs, label='data')
        
        if ransac:
            plt.scatter(z_plane[~inliers], threshs[~inliers], c='r', marker='x')
            plt.scatter(z_plane[inliers], threshs[inliers], c='g', marker='o')
        else:
            plt.scatter(z_plane, threshs, c='g', marker='o')
        
        plt.plot(z_plane, model.predict(X), label='fitted')
        plt.legend()
        
        if title is not None:
            plt.title(title)
    
    return smooth_thresh

def fit_lin_ransac(x, y, plot_fit=False):
    
    x = x.reshape(-1, 1)
    
    reg = RANSACRegressor(min_samples=0.5, max_trials=int(1e4))
    reg.fit(x, y)
    model, inliers = reg.estimator_, reg.inlier_mask_
    
    smooth_y = model.predict(x)
    
    if plot_fit:
        
        plt.figure()
        plt.xlabel("x")
        plt.ylabel("y")
        plt.plot(x, y, label='data')
        
        plt.scatter(x[~inliers], y[~inliers], c='r', marker='x')
        plt.scatter(x[inliers], y[inliers], c='g', marker='o')
        
        plt.plot(x, smooth_y, label='fitted')
        plt.legend()
    
    return smooth_y, inliers

def embed_cell_df(cell_df, n_components=2, embed="pca", 
                  ref_mask=None, norm_total=False, log_norm=False, z_score=True, 
                  clip_embedding=True, norm_embedding=True,
                  min_embed_pct=5, max_embed_pct=95):
    
    adata = ad.AnnData(cell_df.copy())
    
    if norm_total:
        sc.pp.normalize_total(adata)
    if log_norm:
        sc.pp.log1p(adata)
    if z_score:
        sc.pp.scale(adata)
    
    match embed:
        case "umap":
            obsm_key = "X_umap"
        case "pca":
            obsm_key = "X_pca"
        case _:
            raise ValueError(f"unknown embed: {embed!r}")
    
    if ref_mask is not None:
        
        adata_ref = adata[ref_mask].copy()
        adata_query = adata[~ref_mask].copy()
        
        match embed:
            case "umap":
                sc.pp.pca(adata_ref)
                sc.pp.neighbors(adata_ref)
                sc.tl.umap(adata_ref, n_components=n_components)
            case "pca":
                sc.pp.pca(adata_ref, n_comps=n_components)
                sc.pp.neighbors(adata_ref)
        
        sc.tl.ingest(adata_query, adata_ref, embedding_method=embed)
        
        adata_ref.obs["ref_or_query"] = "reference"
        adata_query.obs["ref_or_query"] = "query"
        adata = ad.concat(
            {"reference": adata_ref, "query": adata_query},
            label="ref_or_query",
            index_unique=None,
        )
        adata = adata[cell_df.index].copy()
        
    else:
            
        match embed:
            case "umap":
                sc.tl.pca(adata)
                sc.pp.neighbors(adata)
                sc.tl.umap(adata, n_components=n_components)
            case "pca":
                sc.tl.pca(adata, n_comps=n_components)
    
    cell_embedding = adata.obsm[obsm_key]
    
    if clip_embedding:
        embed_mins = np.percentile(cell_embedding, min_embed_pct, axis=0)
        embed_maxs = np.percentile(cell_embedding, max_embed_pct, axis=0)
        cell_embedding = np.clip(cell_embedding, a_min=embed_mins, a_max=embed_maxs)
        
    if norm_embedding:
        scaler = MinMaxScaler(feature_range=(0, 1))
        cell_embedding = scaler.fit_transform(cell_embedding)
    
    return cell_embedding

def smooth_ignoring_outliers(y, good, size=3):
    
    y = np.asarray(y, dtype=float).copy()
    x = np.arange(len(y))

    y[~good] = np.interp(x[~good], x[good], y[good])

    return uniform_filter1d(y, size=size, mode="nearest")

def preprocess_image(image, cp_masks_im, fluo=None, ccf_vol=None, return_bg=False):
    
    image = image.copy()
    
    # pixels that will be excluded from background estimation
    zero_pix = (image == 0)
    exclude_bg = cp_masks_im.copy()
    exclude_bg[zero_pix] = 1
    
    print('Estimating background...')
    b = estimateBackground(image, exclude_bg)
    image[zero_pix] = b[zero_pix]
    
    if ccf_vol is not None:
        
        ccf_vol = ccf_vol.copy()
        n_planes = image.shape[2]
        
        # dilate 100 pixels to make sure cells on the edge of the targeted ccf
        # area are not cut off
        for k in range(n_planes):
            ccf_vol[:,:,k] = (distance_transform_edt(~ccf_vol[:,:,k]) <= 100)
            
        image[~ccf_vol] = b[~ccf_vol]
    
    if fluo is not None:
        
        psf_sigma = img_utils.calc_psf_sigma(fluo)
        voxel_size = 325
        sigma = psf_sigma / voxel_size
        
        print('LoG filtering...')
        for k in tqdm(range(n_planes)):
            image[:,:,k] = log_filter(image[:,:,k], sigma)
    
    if return_bg:
        return image, b
    else:
        return image
    

def set_thresh(section, gene, fluo, data_dir,
               min_spots=int(100), max_spots=int(1e5), 
               num_iters=3, num_evals=100, 
               save_threshs=True, plot_fit=False):
    
    image = section["quant_gene_ims"][gene].copy()
    cp_masks_im = section["cp_masks_im"].copy()
    
    match section["mode"]:
        case 'curated':
            row_slice, col_slice = section["row_slice"], section["col_slice"]
            image = image[row_slice, col_slice, :]
            cp_masks_im = cp_masks_im[row_slice, col_slice, :]
            ccf_vol = section["ccf_vol"].copy()
            ccf_vol = ccf_vol[row_slice, col_slice, :]
        case 'uncurated':
            ccf_vol = None
    
    print('Calculating depth correction...')
    image, inlier_planes = img_utils.correct_depth_attenuation(image, 
                                                               cp_masks_im,
                                                               scale_to_log_filter=True,
                                                               plot_fit=plot_fit,
                                                               fluo=fluo)
    
    image = preprocess_image(image, cp_masks_im, fluo=fluo, ccf_vol=ccf_vol)
        
    psf_sigma = img_utils.calc_psf_sigma(fluo)
    voxel_size = 325
    sigma = psf_sigma / voxel_size
    minimum_distance = sigma
    
    n_planes = image.shape[2]
    plane_mins = [np.min(image[:,:,k]) for k in range(n_planes)]
    plane_maxs = [np.max(image[:,:,k]) for k in range(n_planes)]
    
    search_threshs = []
    for k in range(n_planes):
        threshs = np.linspace(plane_mins[k], plane_maxs[k], num_evals)
        search_threshs.append(threshs)
    
    for it in range(num_iters):
        
        print(f'Evaluating iteration {it+1} of {num_iters}...')
        
        knee_threshs = []
        knee_spots = []
        
        for k in tqdm(range(n_planes)):
            
            threshs = search_threshs[k]
            
            spots_mask = local_maximum_detection(image[:,:,k], minimum_distance)
            
            num_spots = []
            for thresh in tqdm(threshs):
                spots, _ = spots_thresholding(image[:,:,k], spots_mask, thresh, remove_duplicate=False)
                num_spots.append(len(spots))
                
            thresh_spots = np.column_stack((threshs, num_spots))
            _, idx = np.unique(thresh_spots[::-1, 1], return_index=True)
            orig_idx = thresh_spots.shape[0] - 1 - idx
            thresh_spots = thresh_spots[np.sort(orig_idx), :]
            
            thresh_spots = thresh_spots[thresh_spots[:,1] >= min_spots, :]
            thresh_spots = thresh_spots[thresh_spots[:,1] <= max_spots, :]
            
            if len(thresh_spots) == 0:
                inlier_planes[k] = False
                knee_threshs.append(np.nan)
                knee_spots.append(0)
            else:
                kl = KneeLocator(thresh_spots[:,0], thresh_spots[:,1], curve="convex", direction="decreasing")
                knee_threshs.append(kl.knee)
                spots, _ = spots_thresholding(image[:,:,k], spots_mask, kl.knee, remove_duplicate=False)
                knee_spots.append(len(spots))
            
        # threshs_inlier = np.array(knee_threshs)[inlier_planes]
        # z_plane = np.arange(n_planes)
        # z_plane_inlier = z_plane[inlier_planes]
        # smooth_threshs = fit_threshold_curve(z_plane_inlier, np.array(threshs_inlier),
        #                                     plot_fit=plot_fit, predict_z_plane=z_plane,
        #                                     title=gene + f' {it+1} iteration')
        
        search_ranges = [search_thresh[-1] - search_thresh[0] for search_thresh in search_threshs]
        search_ranges = [search_range/2 for search_range in search_ranges]
        search_radii = [search_range/2 for search_range in search_ranges]
        
        smooth_threshs = smooth_ignoring_outliers(knee_threshs, inlier_planes, size=3)
        search_radii = smooth_ignoring_outliers(search_radii, inlier_planes, size=3)
        
        search_threshs = []
        for k in range(n_planes):
            search_thresh = [smooth_threshs[k] - search_radii[k], smooth_threshs[k] + search_radii[k]]
            search_thresh = np.clip(search_thresh, a_min=plane_mins[k], a_max=plane_maxs[k])
            search_threshs.append(np.linspace(search_thresh[0], search_thresh[1], num=num_evals))
    
    if save_threshs:
        save_path = os.path.join(data_dir, gene + '_threshs.csv')
        np.savetxt(save_path, smooth_threshs, delimiter=',')
    
    return smooth_threshs
    

def find_outliers(data, threshold=3.5):
    """Return a boolean mask, True where a value is an outlier."""
    x = np.asarray(data, dtype=float)
    median = np.median(x)
    abs_dev = np.abs(x - median)
    mad = np.median(abs_dev)

    if mad == 0:
        # At least half the values are identical, so MAD can't measure spread.
        # Fall back to the mean absolute deviation.
        mean_ad = np.mean(abs_dev)
        if mean_ad == 0:  # all values are the same
            return np.zeros(x.shape, dtype=bool)
        scores = abs_dev / (1.253314 * mean_ad)
    else:
        scores = 0.6745 * abs_dev / mad

    return scores > threshold

def replace_outliers(data, out):
    
    x = np.arange(len(data))
    data[out] = np.interp(x[out], x[~out], data[~out])
    
    return data

def count_spots_per_cell(cell_df, 
                         gene, 
                         fluo, 
                         image, 
                         cp_masks_im, 
                         pp_masks_im,
                         threshs, 
                         uniq_id,
                         zero_pix,
                         ccf_vol=None,
                         return_num_spots=False):
    
    
    
    # if fluo is provided, image will be log filtered, which in this case is 
    # done later by bigfish during spot counting
    image = preprocess_image(image, cp_masks_im, fluo=None, ccf_vol=ccf_vol)
    
    cp_masks_im[zero_pix] = 0 # restrict cellpose mask pixels to those that are actually in the gene image
    if ccf_vol is not None:
        
        n_planes = image.shape[2]
        # dilate 100 pixels to make sure cells on the edge of the targeted ccf
        # area are not cut off
        for k in range(n_planes):
            ccf_vol[:,:,k] = (distance_transform_edt(~ccf_vol[:,:,k]) <= 100)
            
        cp_masks_im[~ccf_vol] = 0
    
    num_spots = []
    cell_spots_dict = {}
    for cell_id in cell_df['Mask ID'].values:
        cell_spots_dict[cell_id] = 0
        
    for k in tqdm(range(n_planes)):
        
        spots = count_spots(image[:,:,k], fluo, thresh=threshs[k])
        keep = cp_masks_im[spots[:, 0], spots[:, 1], k]
        num_spots.append(sum(keep))
        
        masks_at_spots = pp_masks_im[:,:,k][spots[:,0], spots[:,1]]
        unique_masks, unique_counts = np.unique(masks_at_spots, return_counts=True)
        keep = (unique_masks != 0)
        unique_masks, unique_counts = unique_masks[keep], unique_counts[keep]
        
        if len(unique_masks) != 0:
            for idx, mask in enumerate(unique_masks):
                cell_spots_dict[mask] += unique_counts[idx]
                
    cp_pix_per_plane = np.sum(cp_masks_im, axis=(0, 1))
    bad_planes = find_outliers(cp_pix_per_plane)
    
    num_spots_norm = (num_spots / cp_pix_per_plane)
    correction_factors = (num_spots_norm / np.median(num_spots_norm[~bad_planes]))
    correction_factors = (1 / correction_factors)
    x = np.arange(len(correction_factors))
    correction_factors = np.interp(x, x[~bad_planes], correction_factors[~bad_planes])
    correction_factors[~np.isfinite(correction_factors)] = 0
    
    z_plane = cell_df['Z-plane']
    pp = cell_df['Principal Plane']
    pp_python = z_plane + pp - 2
    pp_python = pp_python.values
    correction_factors_cell = correction_factors[pp_python]
    
    for i, cell_id in enumerate(cell_df['Mask ID'].values):
        cell_spots_dict[cell_id] = (cell_spots_dict[cell_id] * correction_factors_cell[i])
        
    cell_df[gene] = list(cell_spots_dict.values())
    
    if return_num_spots:
        return cell_df, num_spots
    else:
        return cell_df

def quantify_gene(section, gene, fluo, data_dir, 
                  load_thresh=True, return_num_spots=False):
    
    image = section["quant_gene_ims"][gene].copy()
    pp_masks_im = section["pp_masks_im"].copy()
    cp_masks_im = section["cp_masks_im"].copy()
    
    match section["mode"]:
        case "curated":
            row_slice = section["row_slice"]
            col_slice = section["col_slice"]
            image = image[row_slice, col_slice, :]
            pp_masks_im = pp_masks_im[row_slice, col_slice, :]
            cp_masks_im = cp_masks_im[row_slice, col_slice, :]
            ccf_vol = section["ccf_vol"].copy()
            ccf_vol = ccf_vol = ccf_vol[row_slice, col_slice, :]
        case "uncurated":
            ccf_vol = None

    zero_pix = (image == 0)
    
    image, inlier_planes = img_utils.correct_depth_attenuation(image, 
                                                               cp_masks_im,
                                                               scale_to_log_filter=True,
                                                               plot_fit=False,
                                                               fluo=fluo)
    
    if load_thresh:
        threshs_path = os.path.join(data_dir, gene + '_threshs.csv')
        if os.path.exists(threshs_path):
            threshs = np.loadtxt(threshs_path, delimiter=',')
        else:
            threshs = set_thresh(image, fluo, gene=gene)
    else:
        threshs = set_thresh(image, fluo, gene=gene)
    
    if return_num_spots:
        
        cell_df, num_spots = count_spots_per_cell(section["cell_df"], 
                                                                        gene, 
                                                                        fluo, 
                                                                        image, 
                                                                        cp_masks_im,
                                                                        pp_masks_im,
                                                                        threshs, 
                                                                        section["uniq_id"],
                                                                        zero_pix,
                                                                        ccf_vol=ccf_vol,
                                                                        return_num_spots=True)
        
        return cell_df, num_spots
    
    else:
        
        cell_df = count_spots_per_cell(section["cell_df"], 
                                                             gene, 
                                                             fluo, 
                                                             image, 
                                                             cp_masks_im,
                                                             pp_masks_im, 
                                                             threshs, 
                                                             section["uniq_id"],
                                                             zero_pix,
                                                             ccf_vol=ccf_vol)
        
        return cell_df
    
def quant_gene_dff(section, im_f, gene):
    
    cell_df = section["cell_df"]
    
    image = tifffile.imread(im_f)
    image = np.transpose(image,[1,2,0])
    image[np.isnan(image)] = 0
    
    pp_masks_im = section["pp_masks_im"].copy()
    cp_masks_im = section["cp_masks_im"].copy()
    
    match section["mode"]:
        case "curated":
            row_slice = section["row_slice"]
            col_slice = section["col_slice"]
            image = image[row_slice, col_slice, :]
            pp_masks_im = pp_masks_im[row_slice, col_slice, :]
            cp_masks_im = cp_masks_im[row_slice, col_slice, :]
            ccf_vol = section["ccf_vol"].copy()
            ccf_vol = ccf_vol = ccf_vol[row_slice, col_slice, :]
        case "uncurated":
            ccf_vol = None

    zero_pix = (image == 0)
    
    image, inlier_planes = img_utils.correct_depth_attenuation(image, 
                                                               cp_masks_im,
                                                               scale_to_log_filter=False,
                                                               plot_fit=False,
                                                               fluo=None)
    
    image, b = preprocess_image(
        image, 
        cp_masks_im, 
        fluo=None, 
        ccf_vol=ccf_vol, 
        return_bg=True
    )
    
    cp_masks_im[zero_pix] = 0
    
    if ccf_vol is not None:
            
        n_planes = image.shape[2]
        # dilate 100 pixels to make sure cells on the edge of the targeted ccf
        # area are not cut off
        for k in range(n_planes):
            ccf_vol[:,:,k] = (distance_transform_edt(~ccf_vol[:,:,k]) <= 100)
            
        cp_masks_im[~ccf_vol] = 0
    
    im_sub_b = (image - b)
    dff = (im_sub_b / b)

    dff_sum_per_cell = ndimage.sum_labels(
        dff, 
        labels=pp_masks_im, 
        index=cell_df['Mask ID'].values
    )

    dff_cp = np.sum(
        dff,
        axis=(0, 1),
        where=cp_masks_im,         
        dtype=np.float64,   
    )
    
    cp_pix_per_plane = np.sum(cp_masks_im, axis=(0, 1))
    bad_planes = find_outliers(cp_pix_per_plane)

    dff_cp_norm = (dff_cp / cp_pix_per_plane)
    correction_factors = (dff_cp_norm / np.median(dff_cp_norm[~bad_planes]))
    correction_factors = (1 / correction_factors)
    x = np.arange(len(correction_factors))
    correction_factors = np.interp(x, x[~bad_planes], correction_factors[~bad_planes])
    correction_factors[~np.isfinite(correction_factors)] = 0

    z_plane = cell_df['Z-plane']
    pp = cell_df['Principal Plane']
    pp_python = z_plane + pp - 2
    pp_python = pp_python.values
    correction_factors_cell = correction_factors[pp_python]

    cell_df[gene] = list(dff_sum_per_cell * correction_factors_cell)
    
    return cell_df


#%%

   # if second_iter:
   
   #     smooth_thresh_ptp = np.ptp(smooth_thresh)
   #     threshs_range = [min(smooth_thresh) - (3*smooth_thresh_ptp), 
   #                      max(smooth_thresh) + (3*smooth_thresh_ptp)]
       
   #     final_thresh = []
   #     final_spots = []
   #     num_spots_plane = []
   #     threshs_plane = []
   #     for k in tqdm(range(n_planes)):
           
   #         spots_mask = local_maximum_detection(im_filtered[:,:,k], minimum_distance)
   #         min_px = np.min(im_filtered[:,:,k])
   #         max_px = np.max(im_filtered[:,:,k])
   #         threshs_range_plane = np.clip(threshs_range, a_min=min_px, a_max=max_px)
   #         threshs = np.linspace(threshs_range_plane[0], threshs_range_plane[1], num_evals)
   #         threshs_plane.append(threshs)
           
   #         num_spots = []
   #         for thresh in tqdm(threshs):
   #             spots, _ = spots_thresholding(im_filtered[:,:,k], spots_mask, thresh, remove_duplicate=False)
   #             num_spots.append(len(spots))
           
   #         num_spots_plane.append(num_spots)
   #         thresh_spots = np.column_stack((threshs, num_spots))
   #         _, idx = np.unique(thresh_spots[::-1, 1], return_index=True)
   #         orig_idx = thresh_spots.shape[0] - 1 - idx
   #         thresh_spots = thresh_spots[np.sort(orig_idx), :]
           
   #         thresh_spots = thresh_spots[thresh_spots[:,1] >= min_spots, :]
   #         thresh_spots = thresh_spots[thresh_spots[:,1] <= max_spots, :]
           
   #         kl = KneeLocator(thresh_spots[:,0], thresh_spots[:,1], curve="convex", direction="decreasing")
   #         final_thresh.append(kl.knee)
           
   #         spots, _ = spots_thresholding(im_filtered[:,:,k], spots_mask, kl.knee, remove_duplicate=False)
   #         final_spots.append(len(spots))
       
   #     scale = np.median(np.array(final_thresh) / np.array(first_thresh))
   #     scaled_first_thresh = scale * np.array(first_thresh)
   #     # plt.plot(scale * np.array(first_thresh))
   #     z_plane = np.arange(n_planes)
   #     z_plane_inlier = z_plane[inlier_planes]
   #     smooth_thresh = fit_threshold_curve(z_plane_inlier, scaled_first_thresh[inlier_planes], 
   #                                                      plot_fit=plot_fit, predict_z_plane=z_plane,
   #                                                      title=gene+' second iteration')
       # plt.plot(smooth_final_thresh)
       # num_spots = []
       # for k in tqdm(range(n_planes)):
       #     spots_mask = local_maximum_detection(im_filtered[:,:,k], minimum_distance)
       #     spots, _ = spots_thresholding(im_filtered[:,:,k], spots_mask, smooth_final_thresh[k], remove_duplicate=False)
       #     keep = cp_masks_im[spots[:, 0], spots[:, 1], k]
       #     num_spots.append(sum(keep))
       # num_spots = np.array(num_spots) / cp_pix_per_plane
           
       # z_plane = np.arange(n_planes)
       # z_plane_inlier = z_plane[inlier_planes]
       # threshs_inlier = np.array(final_thresh)[inlier_planes]
       # smooth_thresh_second = fit_threshold_curve(z_plane_inlier, np.array(threshs_inlier), 
       #                                                  plot_fit=plot_fit, predict_z_plane=z_plane,
       #                                                  title=gene+' second iteration')

# def set_thresh(section, gene, fluo, data_dir,
#                min_spots=int(100), max_spots=int(1e5), 
#                num_evals=100, save_threshs=True, plot_fit=False, second_iter=True):
    
#     image = section["quant_gene_ims"][gene].copy()
#     cp_masks_im = section["cp_masks_im"].copy()
    
#     match section["mode"]:
#         case 'curated':
#             row_slice, col_slice = section["row_slice"], section["col_slice"]
#             image = image[row_slice, col_slice, :]
#             cp_masks_im = cp_masks_im[row_slice, col_slice, :]
#             ccf_vol = section["ccf_vol"].copy()
#             ccf_vol = ccf_vol[row_slice, col_slice, :]
#         case 'uncurated':
#             ccf_vol = None
    
#     image, inlier_planes = img_utils.correct_depth_attenuation(image, 
#                                                                cp_masks_im,
#                                                                scale_to_log_filter=True,
#                                                                plot_fit=plot_fit,
#                                                                fluo=fluo)
    
#     psf_sigma = img_utils.calc_psf_sigma(fluo)
#     voxel_size = 325
#     sigma = psf_sigma / voxel_size
#     minimum_distance = sigma
     
#     im_filtered = np.zeros_like(image)
#     n_planes = image.shape[2]
    
#     for k in tqdm(range(n_planes)):
#         im_filtered[:,:,k] = log_filter(image[:,:,k], sigma)
    
#     cp_masks_im[image == 0] = 1
#     b = estimateBackground(im_filtered, cp_masks_im)
#     im_filtered[im_filtered == 0] = b[im_filtered == 0]
    
#     if ccf_vol is not None:
#         im_filtered[~ccf_vol] = b[~ccf_vol]
    
#     first_thresh = []
#     first_spots = []
#     num_spots_plane = []
#     threshs_plane = []
#     for k in tqdm(range(n_planes)):
        
#         spots_mask = local_maximum_detection(im_filtered[:,:,k], minimum_distance)
#         min_px = np.min(im_filtered[:,:,k])
#         max_px = np.max(im_filtered[:,:,k])
#         threshs = np.linspace(min_px, max_px, num_evals)
#         threshs_plane.append(threshs)
        
#         num_spots = []
#         for thresh in tqdm(threshs):
#             spots, _ = spots_thresholding(im_filtered[:,:,k], spots_mask, thresh, remove_duplicate=False)
#             num_spots.append(len(spots))
            
#         num_spots_plane.append(num_spots)
#         thresh_spots = np.column_stack((threshs, num_spots))
#         _, idx = np.unique(thresh_spots[::-1, 1], return_index=True)
#         orig_idx = thresh_spots.shape[0] - 1 - idx
#         thresh_spots = thresh_spots[np.sort(orig_idx), :]
        
#         thresh_spots = thresh_spots[thresh_spots[:,1] >= min_spots, :]
#         thresh_spots = thresh_spots[thresh_spots[:,1] <= max_spots, :]
        
#         if len(thresh_spots) == 0:
#             inlier_planes[k] = False
#             first_thresh.append(np.nan)
#             first_spots.append(0)
#         else:
#             kl = KneeLocator(thresh_spots[:,0], thresh_spots[:,1], curve="convex", direction="decreasing")
#             first_thresh.append(kl.knee)
#             spots, _ = spots_thresholding(im_filtered[:,:,k], spots_mask, kl.knee, remove_duplicate=False)
#             first_spots.append(len(spots))
        
#     threshs_inlier = np.array(first_thresh)[inlier_planes]
#     z_plane = np.arange(n_planes)
#     z_plane_inlier = z_plane[inlier_planes]
#     smooth_thresh = fit_threshold_curve(z_plane_inlier, np.array(threshs_inlier),
#                                                      plot_fit=plot_fit, predict_z_plane=z_plane,
#                                                      title=gene+' first iteration')
    
#     search_range = [thresh_plane[-1] - thresh_plane[0] for thresh_plane in threshs_plane]
#     search_range = [el/2 for el in search_range]
#     search_radius = [el/2 for el in search_range]
    
#     new_search_range = []
#     for i in range(n_planes):
#         new_search_range.append((first_thresh[i] - search_radius[i], first_thresh[i] + search_radius[i]))
    
#     if second_iter:
        
#         final_thresh = []
#         final_spots = []
#         num_spots_plane = []
#         threshs_plane = []
#         for k in tqdm(range(n_planes)):
            
#             spots_mask = local_maximum_detection(im_filtered[:,:,k], minimum_distance)
#             min_px = np.min(im_filtered[:,:,k])
#             max_px = np.max(im_filtered[:,:,k])
#             threshs_range = new_search_range[k]
#             threshs_range_plane = np.clip(threshs_range, a_min=min_px, a_max=max_px)
#             threshs = np.linspace(threshs_range_plane[0], threshs_range_plane[1], num_evals)
#             threshs_plane.append(threshs)
            
#             num_spots = []
#             for thresh in tqdm(threshs):
#                 spots, _ = spots_thresholding(im_filtered[:,:,k], spots_mask, thresh, remove_duplicate=False)
#                 num_spots.append(len(spots))
            
#             num_spots_plane.append(num_spots)
#             thresh_spots = np.column_stack((threshs, num_spots))
#             _, idx = np.unique(thresh_spots[::-1, 1], return_index=True)
#             orig_idx = thresh_spots.shape[0] - 1 - idx
#             thresh_spots = thresh_spots[np.sort(orig_idx), :]
            
#             thresh_spots = thresh_spots[thresh_spots[:,1] >= min_spots, :]
#             thresh_spots = thresh_spots[thresh_spots[:,1] <= max_spots, :]
            
#             if len(thresh_spots) == 0:
#                 inlier_planes[k] = False
#                 final_thresh.append(np.nan)
#                 final_spots.append(0)
#             else:
#                 kl = KneeLocator(thresh_spots[:,0], thresh_spots[:,1], curve="convex", direction="decreasing")
#                 final_thresh.append(kl.knee)
#                 spots, _ = spots_thresholding(im_filtered[:,:,k], spots_mask, kl.knee, remove_duplicate=False)
#                 final_spots.append(len(spots))

#         z_plane = np.arange(n_planes)
#         z_plane_inlier = z_plane[inlier_planes]
#         threshs_inlier = np.array(final_thresh)[inlier_planes]
#         smooth_thresh = fit_threshold_curve(z_plane_inlier, threshs_inlier, 
#                                                          plot_fit=plot_fit, predict_z_plane=z_plane,
#                                                          title=gene+' second iteration')
    
#     if save_threshs:
#         save_path = os.path.join(data_dir, gene + '_threshs.csv')
#         np.savetxt(save_path, smooth_thresh, delimiter=',')
    
#     return smooth_thresh

#%%

# from scipy.special import erf, erfc
# from scipy.optimize import curve_fit

# def f(x, A_erf, x0_erf, sigma_erf, C):
#     erf_comp = A_erf * erf((x - x0_erf) / (sigma_erf))
#     return erf_comp + C

# class ErfRegressor(BaseEstimator, RegressorMixin):
#     """
#     Fits y = A_erf*erf((x-x0_erf)/sigma_erf) + C
#     using nonlinear least squares.

#     Works with a single feature (1D x).
#     """

#     def __init__(self):
#         pass

#     def fit(self, X, y):
#         X, y = check_X_y(X, y, ensure_2d=True)
#         if X.shape[1] != 1:
#             raise ValueError(
#                 "ErfRegressor expects a single feature column (X.shape[1] == 1). "
#                 "Reshape your data with X.reshape(-1, 1) if needed."
#             )

#         x = X[:, 0]

#         order = np.argsort(x)
#         xs, ys = x[order], y[order]
#         g = np.gradient(ys, xs)

#         xr, yr = np.ptp(xs), np.ptp(ys)
#         amp = yr / 2 * np.sign(ys[-1] - ys[0] or 1)
#         p0 = [amp, xs[np.argmax(np.abs(g))], xr / 20, ys.mean()]
#         lb = [-10 * yr, xs[0], xr / 1000, -np.inf]
#         ub = [10 * yr, xs[-1], xr, np.inf]

#         try:
#             params, pcov = curve_fit(f, x, y, p0=p0, bounds=(lb, ub),
#                                      x_scale="jac", max_nfev=2000)
#         except RuntimeError:
#             params = np.array(p0)

#         self.A_erf_, self.x0_erf_, self.sigma_erf_, self.C_ = params
#         self.coef_ = params[:-1]
#         self.intercept_ = self.C_
#         self.n_features_in_ = 1

#         return self

#     def predict(self, X):
#         check_is_fitted(self, ["A_erf_", "x0_erf_", "sigma_erf_", "C_"])
#         X = check_array(X, ensure_2d=True)
#         x = X[:, 0]
#         return f(x, self.A_erf_, self.x0_erf_, self.sigma_erf_, self.C_)

#     def score(self, X, y):
#         from sklearn.metrics import r2_score
#         return r2_score(y, self.predict(X))
    
# def fit_threshold_curve_double_erf(z_plane, threshs, plot_fit=False, predict_z_plane=None, ransac=True, title=None):
    
#     X = z_plane.reshape(-1, 1)
    
#     if ransac:
#         reg = RANSACRegressor(estimator=ErfRegressor(),min_samples=0.5, max_trials=int(1e4))
#         reg.fit(X, threshs)
#         model, inliers = reg.estimator_, reg.inlier_mask_
#     else:
#         model = ErfRegressor()
#         model.fit(X, threshs)
        
    
#     if predict_z_plane is not None:
#         smooth_thresh = model.predict(predict_z_plane.reshape(-1,1))
#     else:
#         smooth_thresh = model.predict(X)
    
#     if plot_fit:
        
#         plt.figure()
#         plt.xlabel("Z-index")
#         plt.ylabel("Spot counting threshold")
#         plt.plot(z_plane, threshs, label='data')
        
#         if ransac:
#             plt.scatter(z_plane[~inliers], threshs[~inliers], c='r', marker='x')
#             plt.scatter(z_plane[inliers], threshs[inliers], c='g', marker='o')
#         else:
#             plt.scatter(z_plane, threshs, c='g', marker='o')
        
#         plt.plot(z_plane, model.predict(X), label='fitted')
#         plt.legend()
        
#         if title is not None:
#             plt.title(title)
    
#     return smooth_thresh

# smooth_threshs = fit_threshold_curve_double_erf(z_plane_inlier, np.array(threshs_inlier),
#                                     plot_fit=plot_fit, predict_z_plane=z_plane, ransac=False,
#                                     title=gene + f' {it+1} iteration')

# def moving_average(data, window):
#     return [sum(data[i:i + window]) / window for i in range(len(data) - window + 1)]

# from scipy.ndimage import uniform_filter1d

# smooth_threshs = uniform_filter1d(knee_threshs, size=3)






    
    
    
    


            
            