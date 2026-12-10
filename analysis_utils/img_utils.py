# -*- coding: utf-8 -*-
"""

"""

import tifffile
import warnings

import matplotlib.pyplot as plt
import numpy as np
import scipy.io as sio
import skimage as ski

from ABC_toolbox import data_nav
from bigfish.stack import log_filter
from matplotlib.colors import ListedColormap
from pathlib import Path
from scipy import ndimage
from sklearn.linear_model import RANSACRegressor
from skimage.morphology import disk
from skimage.segmentation import find_boundaries
from tqdm import tqdm

from scipy.spatial.transform import Rotation as R

def gen_anno_bound(anno_im_f, dilation_iter=1):
    
    anno_im = tifffile.imread(anno_im_f)
    anno_im = np.moveaxis(anno_im, 0, 2)
    
    anno_bound_im = np.zeros(np.shape(anno_im), dtype=np.uint16)
    for i in tqdm(range(np.shape(anno_im)[2])):
        anno_bound_im[:,:,i] = find_boundaries(anno_im[:,:,i])
        
    for i in tqdm(range(np.shape(anno_bound_im)[2])):
        anno_bound_im[:,:,i] = ndimage.binary_dilation(anno_bound_im[:,:,i], 
                                                       structure=disk(1),
                                                       iterations=dilation_iter)
    
    return anno_bound_im

# source: Gaussian approximations of fluorescence microscope point-spread function models
# Bo Zhang, Josiane Zerubia, and Jean-Christophe Olivo-Marin (2007)
# PSF sigma when modeling as a Gaussian (in same units as lambda_em, should be nm)
def calc_psf_sigma(fluo, NA=1.15):
    
    fluo_to_lambda_em = {
        "Atto 425": 484,
        "Alexa Fluor 488": 525,
        "Alexa Fluor 546": 572,
        "Alexa Fluor 594": 618,
        "Alexa Fluor 647": 671
    }
    
    lambda_em = fluo_to_lambda_em[fluo]
    sigma = 0.21 * (lambda_em / NA)
    
    return sigma

def correct_depth_attenuation(im,
                              cp_masks_im,
                              plot_fit=False,
                              scale_to_log_filter=False, 
                              fluo=None, 
                              log_filter_zstack=False,
                              return_inliers=True):
    
    if scale_to_log_filter and fluo is None:
        raise ValueError("Must pass fluorophore argument when scaling correction to log filter")
        
    z_indices = np.arange(im.shape[2])
    
    im = np.float64(im)
    not_cp = ~cp_masks_im
    background = np.where(not_cp, im, np.nan)
    z_medians = np.nanmedian(background, axis=(0, 1))
    
    log_medians = np.zeros_like(z_medians)
    nonzero_mask = (z_medians != 0)
    log_medians[nonzero_mask] = np.log(z_medians[nonzero_mask])
    
    reg = RANSACRegressor(min_samples=0.5, max_trials=int(1e4))
    reg.fit(z_indices.reshape(-1, 1), log_medians)
    alpha = -reg.estimator_.coef_
    
    correction = np.exp(alpha * z_indices)
    corrected_im = im * correction[np.newaxis, np.newaxis, :]
    
    if plot_fit:
        
        plt.figure()
        plt.xlabel("Z-index")
        plt.ylabel("log of median intensity")
        plt.plot(z_indices, log_medians, label='data')
        plt.scatter(z_indices[~reg.inlier_mask_], log_medians[~reg.inlier_mask_], c='r', marker='x')
        plt.scatter(z_indices[reg.inlier_mask_], log_medians[reg.inlier_mask_], c='g', marker='o')
        plt.plot(z_indices, reg.predict(z_indices.reshape(-1, 1)), label='fitted')
        plt.legend()
        
        corrected_z_means = np.mean(corrected_im, axis=(0, 1))
        
        plt.figure()
        plt.xlabel("Z-index")
        plt.ylabel("Median intensity")
        plt.plot(z_indices, z_medians, label='data')
        plt.plot(z_indices, corrected_z_means, label='corrected')
        plt.legend()
        
    if scale_to_log_filter:
        
        psf_sigma = calc_psf_sigma(fluo)
        voxel_size = 325
        sigma = psf_sigma / voxel_size
        
        n_planes = corrected_im.shape[2]
        im_filtered = np.zeros_like(corrected_im)
        
        uint16_max = np.iinfo(np.uint16).max
        
        restart = True
        while restart:
            
            restart = False
            
            match log_filter_zstack:
                
                case False:
                    
                    for k in tqdm(range(n_planes)):
                        
                        im_filtered[:,:,k] = log_filter(corrected_im[:,:,k], sigma)
                        plane_max = np.max(im_filtered[:,:,k])
                        ceiling_broken = (plane_max > uint16_max)
                        
                        if ceiling_broken:
                            print(f"Uint16 ceiling broken by value: {plane_max}, decrementing 1%")
                            corrected_im *= 0.99
                            restart = True
                            break
                        
                case True:
                    
                    im_filtered = log_filter(corrected_im, sigma)
                    stack_max = np.max(im_filtered)
                    ceiling_broken = (stack_max > uint16_max)
                    
                    if ceiling_broken:
                        print(f"Uint16 ceiling broken by value: {stack_max}, decrementing 1%")
                        corrected_im *= 0.99
                        restart = True
                        break
                    
    corrected_im = np.round(corrected_im).astype(np.uint16)
        
    if return_inliers:
        return corrected_im, reg.inlier_mask_
    else:
        return corrected_im
    

def make_crop_slices(pp_masks_im, margin=100):
    
    pp_masks_im_b = (pp_masks_im > 0)
    pp_masks_im_b = pp_masks_im_b.astype(np.uint8)
    pp_masks_im_b_max = np.max(pp_masks_im_b, axis=2)
    im = pp_masks_im_b_max
    
    im_n_rows = im.shape[0]
    im_n_cols = im.shape[1]
    
    slices = ndimage.find_objects(im)[0]
    
    row_slice = slice(max(slices[0].start - margin, 0), min(slices[0].stop + margin, im_n_rows), None)
    col_slice = slice(max(slices[1].start - margin, 0), min(slices[1].stop + margin, im_n_cols), None)
    margin_slices = (row_slice, col_slice)
    
    return margin_slices

def make_crop_slices_ccf(ccf_vol, margin=100):
    
    ccf_vol = ccf_vol.astype(np.uint8)
    ccf_vol_zmax = np.max(ccf_vol, axis=2)
    im = ccf_vol_zmax
    
    im_n_rows = im.shape[0]
    im_n_cols = im.shape[1]
    
    slices = ndimage.find_objects(im)[0]
    
    row_slice = slice(max(slices[0].start - margin, 0), min(slices[0].stop + margin, im_n_rows), None)
    col_slice = slice(max(slices[1].start - margin, 0), min(slices[1].stop + margin, im_n_cols), None)
    margin_slices = (row_slice, col_slice)
    
    return margin_slices

def _find_nearest_allowed_voxel(volume, point, allowed_labels, search_radius):
    """
    Return (voxel_index, distance) for `point` (row, col, plane), which must
    lie inside the volume.

    A point inside an allowed voxel gets that voxel at distance 0. Otherwise,
    the closest allowed voxel center within `search_radius` (inclusive) is
    returned, or (None, np.inf) if there is none.
    """
    center = np.round(point).astype(int)
    if np.isin(volume[tuple(center)], allowed_labels):
        return tuple(center), 0.0

    # Step 1: cut out a cube large enough to contain the whole search sphere,
    # since an array can be sliced into a box but not a sphere.
    half_width = int(np.ceil(search_radius))
    start = np.maximum(center - half_width, 0)  # negative would wrap around
    cube = volume[tuple(map(slice, start, center + half_width + 1))]

    # Step 2: list the allowed voxels in the cube, in volume coordinates.
    candidates = np.argwhere(np.isin(cube, allowed_labels)) + start
    if len(candidates) == 0:
        return None, np.inf

    # Step 3: pick the candidate closest to the point.
    distances = np.linalg.norm(candidates - point, axis=1)
    closest = distances.argmin()

    # Step 4: the cube reaches beyond the sphere (e.g. at its corners), so even
    # the closest candidate may be too far.
    if distances[closest] > search_radius:
        return None, np.inf

    return tuple(candidates[closest]), distances[closest]

def snap_to_allowed(volume, points_xyz, allowed_labels=(842, 131), search_radius=3):
    """
    Move each point outside the allowed labels to the nearest allowed voxel center.

    Parameters are as in nearest_allowed_label.

    Returns
    -------
    snapped_xyz : ndarray of float, shape (n_points, 3)
        Copy of the points (x, y, z) with the fixable ones moved.
    labels : ndarray of int, shape (n_points,)
        Allowed label each returned point belongs to, or -1 if none was in range.
    moved_indices : ndarray of int
        Indices of the points that were moved.

    A warning is issued for each point with no allowed voxel in range.
    """
    snapped_xyz = np.array(points_xyz, dtype=float)  # always a copy
    points_row_col_plane = snapped_xyz[:, [1, 0, 2]]  # (x, y, z) -> (y, x, z)
    labels = np.full(len(snapped_xyz), -1, dtype=int)
    moved_indices = []

    for point_index, point in enumerate(points_row_col_plane):
        voxel_index, distance = _find_nearest_allowed_voxel(
            volume, point, allowed_labels, search_radius
        )

        if voxel_index is None:
            warnings.warn(
                f"Point {point_index} at (x, y, z) = {snapped_xyz[point_index].tolist()}: "
                f"no voxel with a label in {allowed_labels} found within "
                f"{search_radius} voxels; point left unchanged.",
                stacklevel=2,
            )
            continue

        labels[point_index] = volume[voxel_index]

        if distance > 0:  # point was outside the allowed labels
            original_xyz = snapped_xyz[point_index].tolist()  # read before overwriting
            snapped_xyz[point_index] = np.array(voxel_index)[[1, 0, 2]]  # back to (x, y, z)
            moved_indices.append(point_index)
            print(
                f"Moved point {point_index} from {original_xyz} "
                f"to {snapped_xyz[point_index].tolist()} "
                f"(label {labels[point_index]}), distance {distance:.2f} voxels."
            )

    return snapped_xyz, labels, np.array(moved_indices, dtype=int)

def register_cells_to_ccf(section, data_dir):
    """
    Map cell centroids from section image space into CCF space.

    Parameters
    ----------
    section : dict
        Needs "pp_masks_im" (3D label image), "cell_df" (one row per label,
        in ascending label order) and "uniq_id".
    data_dir : str or Path
        Data directory. CCF_vols is expected two levels above it.
    ccf_volume : ndarray, optional
        Already loaded and reoriented CCF volume. Pass it when looping over
        sections to avoid reloading it each time.

    Returns
    -------
    snapped_xyz, labels, moved_indices
        Output of img_utils.snap_to_allowed.

    Notes
    -----
    Adds x_im, y_im, z_im, x_ccf, y_ccf, z_ccf to section["cell_df"] in place.
    """

    def unrotate(pts, angle_deg, axis, size_before_xyz, size_after_xyz):
        c_old = (size_before_xyz - 1) / 2  # 0-based center
        c_new = (size_after_xyz - 1) / 2
        rot = R.from_rotvec(np.deg2rad(angle_deg) * np.asarray(axis, float))
        return rot.inv().apply(pts - c_new) + c_old

    def xyz(size):
        """MATLAB [rows, cols, planes] -> [x, y, z]."""
        return np.asarray(size, float)[[1, 0, 2]]

    cell_df = section["cell_df"]

    # Cell centroids in image space (regionprops returns row, col, plane)
    props = ski.measure.regionprops(section["pp_masks_im"])
    if len(props) != len(cell_df):
        raise ValueError(
            f"{len(props)} mask labels but {len(cell_df)} rows in cell_df"
        )
    y_im, x_im, z_im = np.array([p.centroid for p in props]).T
    cell_df["x_im"] = x_im
    cell_df["y_im"] = y_im
    cell_df["z_im"] = z_im

    # Load registration
    uniq_id = section["uniq_id"]
    reg_file = Path(data_dir).parents[1] / "CCF_vols" / uniq_id / f"{uniq_id}CCFReg.mat"
    state = sio.loadmat(str(reg_file), simplify_cells=True)["appStateStruct"]

    # Undo affine (MATLAB is 1-based)
    A_inv = np.linalg.inv(state["af"])
    offset = state["cuboid"][:3] - 1
    pts = np.column_stack([x_im, y_im, z_im]) + 1
    homog = np.column_stack([pts, np.ones(len(pts))])
    pts = (homog @ A_inv.T)[:, :3] - 1 + offset

    # Undo rotations: yaw was applied second, so undo it first
    pts = unrotate(pts, state["Yaw"], [0, 1, 0],
                   xyz(state["postPitchSize"]), xyz(state["postYawSize"]))
    pts = unrotate(pts, state["Pitch"], [1, 0, 0],
                   xyz(state["origSize"]), xyz(state["postPitchSize"]))


    ccf_volume = data_nav.load_image_volume()
    ccf_volume = np.rot90(ccf_volume, k=-1, axes=(0, 1))
    ccf_volume = np.rot90(ccf_volume, k=-1, axes=(1, 2))

    snapped_xyz, labels, moved_indices = snap_to_allowed(ccf_volume, pts)

    cell_df["x_ccf"], cell_df["y_ccf"], cell_df["z_ccf"] = np.asarray(snapped_xyz).T
    cell_df["ccf_index"] = labels
    section["cell_df"] = cell_df

    return section

def overlay_slice(section, slice_index, axis=2, half_thickness=0.5):
    """
    Show one slice of a 3D label volume with nearby points on top.
    labels is indexed [y, x, z], and pts has columns [x, y, z].
    """
    axis_to_point_column = {0: 1, 1: 0, 2: 2}  # rows->y, cols->x, planes->z
    row_axis, col_axis = [a for a in range(3) if a != axis]
    
    pts = section["cell_df"][['x_ccf', 'y_ccf', 'z_ccf']].to_numpy()
    
    ccf_volume = data_nav.load_image_volume()
    ccf_volume = np.rot90(ccf_volume, k=-1, axes=(0, 1))
    ccf_volume = np.rot90(ccf_volume, k=-1, axes=(1, 2))

    # Map labels to color indices: black background, dim random colors otherwise
    label_slice = np.take(ccf_volume, slice_index, axis=axis)
    unique_labels, color_indices = np.unique(label_slice, return_inverse=True)
    color_indices = color_indices.reshape(label_slice.shape)
    colors = np.random.default_rng(0).uniform(0.1, 0.45, (len(unique_labels), 3))
    colors[unique_labels == 0] = 0

    # Keep only the points close to this slice
    depth = pts[:, axis_to_point_column[axis]]
    nearby_points = pts[np.abs(depth - slice_index) <= half_thickness]
    point_rows = nearby_points[:, axis_to_point_column[row_axis]]
    point_cols = nearby_points[:, axis_to_point_column[col_axis]]

    fig, ax = plt.subplots()
    ax.imshow(color_indices, cmap=ListedColormap(colors), interpolation="nearest")
    ax.scatter(point_cols, point_rows, s=10, c="white", edgecolors="black", linewidths=0.4)
    ax.set_title(f"axis {axis}, slice {slice_index}, {len(nearby_points)} points")

    # Show the original label value under the cursor
    def format_coord(x, y):
        row, col = int(round(y)), int(round(x))
        if 0 <= row < label_slice.shape[0] and 0 <= col < label_slice.shape[1]:
            return f"row={row} col={col} label={label_slice[row, col]}"
        return ""

    ax.format_coord = format_coord
    plt.show()


