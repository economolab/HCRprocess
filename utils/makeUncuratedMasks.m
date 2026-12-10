function makeUncuratedMasks(parentApp, inputf_masks, inputf_im)

dlg = uiprogressdlg(parentApp.UIFigure,'Title','Making table...',...
    'Message','Making cellpose masks table for this file...', ...
    'Indeterminate','on');

[masks_im, ~] = read_tiff(inputf_masks);
[im, ~] = read_tiff(inputf_im);

masks = unique(masks_im);
masks(1) = [];
num_masks = length(masks);

masks_stats = regionprops3(masks_im,{"BoundingBox","Centroid"});
masks_stats(any(ismissing(masks_stats),2),:) = []; % remove NaN rows
masks_stats.Properties.RowNames = string(masks);

% find principal planes of each ROI
principal_planes = zeros(num_masks,1,'uint8');
for i=1:num_masks
    principal_planes(i) = find_principal_plane(masks(i), masks_im, im, masks_stats);
end

masks_table = table;
assessed = zeros(num_masks,1,'logical');
results = repelem({'null'},num_masks,1);
masks_table = addvars(masks_table,masks,assessed,results,'NewVariableNames',{'Mask ID','Assessed','Result'});
masks_table = addvars(masks_table,ceil(masks_stats.BoundingBox(:,3)),'Before','Assessed','NewVariableNames',{'Z-plane'});
masks_table = addvars(masks_table,masks_stats.BoundingBox(:,6),'Before','Assessed','NewVariableNames',{'Z-span'});
masks_table = addvars(masks_table,principal_planes,'Before','Assessed','NewVariableNames',{'Principal Plane'});

[path,~,~] = fileparts(inputf_im);
f_name = fullfile(path,'uncurated_masks.csv');
writetable(masks_table,f_name)

delete(dlg)

end

function principal_plane = find_principal_plane(mask, masks_im, im, masks_stats)

[vol,vol_mask] = extract_ROI_pp(mask, masks_im, im, masks_stats);

num_planes = size(vol,3);

if num_planes == 1
    principal_plane = 1;
    return
end

binary_mask = (vol_mask == mask);
plane_means = zeros(num_planes,1);
plane_sizes = zeros(num_planes,1);

for i=1:num_planes
    ROI_plane = vol(:,:,i);
    binary_mask_plane = binary_mask(:,:,i);
    plane_means(i) = mean(ROI_plane(binary_mask_plane));
    plane_sizes(i) = sum(binary_mask_plane,"all");
end

plane_means = normalize(plane_means,"zscore");
plane_sizes = normalize(plane_sizes,"zscore");
scores = mean(horzcat(plane_means,plane_sizes),2);
[~,I] = max(scores);

principal_plane = I;

end

function [vol,vol_masks] = extract_ROI_pp(mask, masks_im, im, masks_stats)

bbox = num2cell(masks_stats{string(mask),"BoundingBox"});
[ulf_x, ulf_y, ulf_z, width_x, width_y, width_z] = bbox{:};

min1 = ceil(ulf_y);
min2 = ceil(ulf_x);
min3 = ceil(ulf_z);

max1 = floor(ulf_y + width_y);
max2 = floor(ulf_x + width_x); 
max3 = floor(ulf_z + width_z);

ind1 = min1:max1;
ind2 = min2:max2;
ind3 = min3:max3;
vol = im(ind1, ind2, ind3);
vol_masks = masks_im(ind1, ind2, ind3);

end