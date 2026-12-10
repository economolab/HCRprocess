# -*- coding: utf-8 -*-
"""
Use photutils to estimate the background of a 2D grayscale, or 3D single-channel multi-Z image.
Background is estimated using the sigma-clipped median in each box of a grid 
that covers the input data to create a low-resolution background map.
"""

import numpy as np

from astropy.stats import SigmaClip
from photutils.background import Background2D, MedianBackground

def estimateBackground(data, mask):

    if data.ndim < 2 or data.ndim > 3:
        raise ValueError(
            "Input image must be either 2D or 3D")

    if data.ndim == 2:
        data = np.expand_dims(data, axis=2)

    num_planes = np.shape(data)[2]
    
    # Average cell diameter was determined to be about 60 pixels. 
    # This is a little over 3x that.
    box_size = 200
    filter_size = 3

    sigma_clip = SigmaClip(sigma=3.0)
    bkg_estimator = MedianBackground()

    background = np.zeros(np.shape(data))
    data = data.astype(np.float64)
    zero_data_mask = (data == 0)
    data[zero_data_mask] = np.nan
    data[mask] = np.nan
    
    for i in range(num_planes):
        
        try:
            bkg = Background2D(data[:,:,i],
                               box_size,
                               filter_size=filter_size,
                               sigma_clip=sigma_clip,
                               bkg_estimator=bkg_estimator)
            background[:,:,i] = bkg.background
            
        except ValueError as e:
            if "All boxes contain" not in str(e):
                raise
            else:
                if np.count_nonzero(zero_data_mask[:,:,i]) == 0:
                    background[:,:,i] = 0
                else:
                    background[:,:,i] = np.nanmedian(data[:,:,i])
        
        
    return background

