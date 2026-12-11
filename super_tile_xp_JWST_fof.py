# -*- coding: utf-8 -*-
"""
Created on Thu Apr  9 12:46:07 2026

@author: amartinez
"""

import sys
sys.path.append("/Users/amartinez/Desktop/pythons_imports/")
from sys import exit as stop
import numpy as np
import matplotlib.pyplot as plt
from astropy.table import Table
import sys
from astropy.coordinates import SkyCoord
from astropy import units as u
from matplotlib.colors import LogNorm
from scipy import stats
import compare_lists as complists
from astropy.table import vstack
from astropy.table import unique
import time
import IPython
from ds9_region import region
from itertools import combinations
from sklearn.neighbors import KDTree
from pyplots import l_function
from scipy.sparse import csr_array
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from reproject import reproject_interp
from reproject.mosaicking import find_optimal_celestial_wcs
# %%
# IPython.get_ipython().run_line_magic('matplotlib', 'auto')
IPython.get_ipython().run_line_magic('matplotlib', 'inline')    

def tile_filename(base_path, prefix, fields, ext=".txt"):
    fields_str = "_".join(f"f{f}" for f in fields)
    return f"{base_path}{prefix}_{fields_str}{ext}"

check_plots = 'yes'
# optimze_tiles = 'yes'#!!!
optimze_tiles = 'no'#!!!
# survey = 1
# survey = 2

pruebas = '/Users/amartinez/Desktop/Projects/JWST/pruebas/weight_map.fits'

# fields= [1,2,3,4]
# fields= ['a1','a2','a3','a4', 'b1','b2','b3','b4']
detectors = ['a1','a2','a3','a4', 'b1','b2','b3','b4']
# detectors = ['a1',]
pointings = np.arange(1,7)



band = 'H'
pixel_scale = 0.031 # hijos de puta!!
uncer_in_mas = 1 #!!! express the positions uncertainties in mas
# uncer_in_mas = 0 #!!! Otherhise it woulb be in deg
smag_max = 10

poserr = 20 #max position uncertaintiy in mas
# poserr = 10 #max position uncertaintiy in arcsec
if (band == 'J'):
    mag_bright = 13
    mag_faint = 19
if (band == 'H'):
    mag_bright = 10
    mag_faint = 18
if (band == 'Ks'):
    mag_bright = 13
    mag_faint = 16
# tolerance = 35 * u.mas  # 
tolerance = 70 * u.mas  # 
# tolerance = 1e6 * u.mas  #

tg_point = SkyCoord(l = 359.9443, b = -0.0462, unit = 'degree', frame = 'galactic').fk5


fig, ax = plt.subplots(1,1)
ax.invert_xaxis()
ax.axis('equal')
ax.set_xlabel('xp')
ax.set_ylabel('yp')

# method_single = 'convex_hull'#!!!
method_single = 'weights'

# subfix = tile_filename('', '', fields)
# x_off = np.loadtxt(inpath  + f'x_offsets{subfix}').reshape(len(fields),4)
# y_off = np.loadtxt(inpath  + f'y_offsets{subfix}').reshape(len(fields),4)
# m_off = np.loadtxt(inpath  + f'm_offsets{subfix}').reshape(len(fields),4)



d_chip = {}
ids = 0
total = 0

tile_a = Table(
    names=('x','y','f','sx','sy','sf','RA','Dec','m','sm','id','field'),
    dtype=(float, float, float, float, float, float,
           float, float, float, float, str, str)
)

folder = f'/Users/amartinez/Desktop/Projects/JWST/data/rainer_ls/'

for cf, de in enumerate(detectors):
   
   
   
    # for po in range(1,3,1):
    for po in pointings:
        print(de,po)
        
        
        
        cat = Table.read(folder + f'jw10678098001_02101_0000{po}_nrc{de}_destreak_o098_crf_stars_cal.txt', format = 'ascii')
        # cat = Table.read(folder + f'0{c}_nrc{f}_stars_calib.txt', format = 'ascii')
        cat['id'] = [f"{i}d{de}p{po}" for i in range(len(cat))]
        cat['field'] = [f"d{de}p{po}" for i in range(len(cat))]
        
        
        if uncer_in_mas:
            cat['sRA'] = cat['sx']*0.031*1000
            cat['sDec'] =  cat['sy']*0.031*1000
        else:
            cat['sRA'] = cat['sx']*0.031/3600
            cat['sDec'] =  cat['sy']*0.031/3600
        # #select stars in calibration magnitude range
        
        

        coord1 = SkyCoord(ra = cat['RA'], dec = cat['Dec'], unit='deg')
        
        
        offset_frame = tg_point.skyoffset_frame()
        
        xyp = coord1.transform_to(offset_frame)

        
        cat['xp'] = xyp.lon 
        cat['yp'] = xyp.lat 
        if uncer_in_mas:
            cat['sxp'] = cat['sx']*0.031*1000
            cat['syp'] = cat['sy']*0.031*1000
        else:
            cat['sxp'] = cat['sx']*0.031/3600
            cat['syp'] = cat['sy']*0.031/3600
        
        # =============================================================================
        #         Quality cuts
        # =============================================================================
# =============================================================================
#         mag_m = ((cat['m'] > mag_bright)
#          & (cat['m'] < mag_faint)
#          & (cat['sm'] < smag_max)
#          & (np.sqrt(cat['sxp']**2 + cat['syp']**2) < poserr))
#         cat = cat[mag_m]
#         total += len(cat)
# =============================================================================
            
        # =============================================================================
        # 
        # =============================================================================
        
        # if optimze_tiles == 'yes':
        #     print(30*'<' + '\nApplied optimization\n' + 30*'>')
        #     cat['xp'] =  cat['xp'] +  x_off[cf, c-1]
        #     cat['yp'] =  cat['yp'] + y_off[cf, c-1]
        #     cat['m'] =  cat['m'] + m_off[cf, c-1]
        
        xypC = SkyCoord(lon = cat['xp'], lat = cat['yp'], frame = offset_frame)
        cat['xypC'] = xypC
        
        # print(30*'*'+ f'\nField{cf}, Chip{c}: x_off = {x_off[cf, c-1]}\n' + 30*'_')
        # stop(161)
        
        # ax.scatter(lb.l.wrap_at('180d'), cat['b'], s = 0.1,alpha = 0.3, label = f'field {f}, c {c}' )
        ax.scatter(cat['xp'], cat['yp'], s = 0.1,alpha = 0.3, label = f'dctr {de}, pntg {po}' )
        
        
        lg = ax.legend() 
        for handle in lg.legend_handles:
            handle.set_sizes([10])
            handle.set_alpha(1)
            
        # d_chip[f'f{f}c{c}'] = cat['xp','yp','sx','sy','fm']
        d_chip[f'd{de}p{po}'] = cat
        
        tile_a = vstack([tile_a, cat])
        
        # break
plt.show()


fig, (ax,ax2) = plt.subplots(1,2)
ax.set_title('Before grouping')
# ax.set_ylim(0,10)
# ax2.set_ylim(0,0.5)
ax.hexbin(tile_a['m'], np.sqrt(tile_a['sxp']**2 + tile_a['syp']**2), norm = LogNorm())
ax2.hexbin(tile_a['m'], tile_a['sm'], norm = LogNorm())
ax.set_xlabel('[m]')
ax2.set_xlabel('[m]')
ax2.set_ylabel('$\sigma_{m}$[mag]')
ax.axvline(21, ls = '-', color = 'grey')
ax.axhline(poserr, ls = 'dashed', color = 'r')
if uncer_in_mas:
    ax.set_ylabel('$\sigma_{Pos}$[mas]]')
else:
    ax.set_ylabel('$\sigma_{Pos}$[deg]')
fig.tight_layout()


mag_m = ((tile_a['m'] > mag_bright)
 & (tile_a['m'] < mag_faint)
 & (tile_a['sm'] < smag_max)
 & (np.sqrt(tile_a['sxp']**2 + tile_a['syp']**2) < poserr))
tile_a = tile_a[mag_m]
    

# stop(190)
# %%

chip_keys = list(d_chip.keys())
# %%
# =============================================================================
# Friends-of-friends (FoF) grouping
# Every pair of detections from DIFFERENT catalogs closer than `tolerance` is
# linked. Each connected group of linked detections is one star. Unlike the
# round-by-round grouping, the result does not depend on the order of the
# catalogs, every detection ends up in exactly one star, and none is lost.
# =============================================================================
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

ta = time.time()

#all detection in one table: det
keep_cols = ['x','y','xp','yp','sxp','syp','f','sx','sy','sf',
             'RA','Dec','sRA','sDec','m','sm','id','field']
det = vstack([d_chip[k][keep_cols] for k in chip_keys])   # all detections
n_all = len(det)

def arr(col):
    return np.asarray(np.ma.getdata(det[col]), dtype=float)

xp_all, yp_all = arr('xp'), arr('yp')
field_all = np.asarray(det['field'])

# 1) links: all pairs within tolerance ...
# Generaye a KDtree and look for dectecion within tolerance. Pairs contain
# the indeces of all matching detection to a sible star, including itself
tree = KDTree(np.column_stack([xp_all, yp_all]))
pairs = tree.query_radius(np.column_stack([xp_all, yp_all]),
                          r=tolerance.to(u.degree).value)

# row: array showing how many matches have a stars in it positio in the array
# for example row = [0,0,1,1,1,2,3,3]: firt deteciion: two matchs, second: 3 matc, thrid: one(itself), foruth: 2 ...
# col: the array with the index of the mathces. tha is simple flatted pairs,so
#for exampe: pair = [[0,123], [1,222,3789], [2], [672, 3]]
row = np.repeat(np.arange(n_all), [len(p) for p in pairs])
col = np.concatenate(pairs)

# ... between different catalogs only (and each pair once)
# This eliminate self matches and duplicates matches and mathes from the same field.
link = (row < col) & (field_all[row] != field_all[col])
row, col = row[link], col[link]


# 2) connected components = stars
# this generates a sparse matrix (as a regular matrix but lighter for computation) that is 1 for the linked pairs, for example:
#           col → 0     1     2     3     4     5     6     7     8
#                 A_p1  A_p2  A_p3  B_p1  C_p2  D_p2  E_p1  F_p1  F_p3
# row 0  A_p1  [  0     1     1     0     0     0     0     0     0  ]
# row 1  A_p2  [  0     0     1     0     0     0     0     0     0  ]
# row 2  A_p3  [  0     0     0     0     0     0     1     0     0  ]
# row 3  B_p1  [  0     0     0     0     0     0     0     0     0  ]
# row 4  C_p2  [  0     0     0     0     0     0     0     0     0  ]
# row 5  D_p2  [  0     0     0     0     0     0     0     0     0  ]
# row 6  E_p1  [  0     0     0     0     0     0     0     0     0  ]
# row 7  F_p1  [  0     0     0     0     0     0     0     0     1  ]
# row 8  F_p3  [  0     0     0     0     0     0     0     0     0  ]

# This is how graph coo_matrix is buid
# >>> # Constructing a matrix using ijv format
# >>> row  = np.array([0, 3, 1, 0])
# >>> col  = np.array([0, 3, 1, 2])
# >>> data = np.array([4, 5, 7, 9])
# >>> coo_matrix((data, (row, col)), shape=(4, 4)).toarray()
# array([[4, 0, 9, 0],
#        [0, 7, 0, 0],
#        [0, 0, 0, 0],
#        [0, 0, 0, 5]])
graph = coo_matrix((np.ones(len(row)), (row, col)), shape=(n_all, n_all))

# connected_components find the conections between the values from the matrix above
# from the example above we see that the stars A_p1 is conected with A_p2 and A_p3 (see the ones in the matrix index)
# and also A_p1 is conected with Ep_1, since is both are conected with A_p3, so
# the from a gropu of 4 (3 directling and the 4 is chainded). 
# Chained values fall far that the tolerated distance for at leas one member of the group
# connected_components return the number for groups and the theri labels
n_groups, label = connected_components(graph, directed=False)

# number of elements of each group
n_mem = np.bincount(label, minlength=n_groups)

# Groups with more than one detection from the same catalog: the links have
# chained two (or more) different stars together. Flag them.
lab_field = np.unique(np.column_stack([label, np.unique(field_all, return_inverse=True)[1]]), axis=0)
n_fields = np.bincount(lab_field[:, 0], minlength=n_groups)
chained = n_fields < n_mem

# 3) combine: mean values and sigma of the mean (std/sqrt(N)) for N >= 2

# This generate the means of the positions from the groups (and their sigmas). 
# It is build inside of the module np.bincount()
# This module count the number of apearence of each value in label. If an array
# of the same length as label is introduced as "weights" it sums the values in 
# weights that corresponde with the same position of the repeated values in labels
def g_mean(v):
    return np.bincount(label, weights=v, minlength=n_groups) / n_mem

def g_sem(v, mean):
    # std computed around the group mean (avoids precision loss for RA~266 deg)
    var = np.bincount(label, weights=(v - mean[label])**2, minlength=n_groups) / n_mem
    return np.sqrt(var) / np.sqrt(n_mem)

fac = 3.6e6 if uncer_in_mas else 1.0   # deg -> mas, as the single-catalog sigmas

# first detection of each group gives the row template (x, y, sx, sy, id, field)
first = np.unique(label, return_index=True)[1]
tile_a = det[first]
multi = n_mem[np.arange(n_groups)] > 1          # rows that are combinations

means = {c: g_mean(arr(c)) for c in ['xp', 'yp', 'f', 'RA', 'Dec', 'm']}
cos_dec = np.cos(np.deg2rad(means['Dec']))
sig = {'sxp':  fac * g_sem(arr('xp'),  means['xp']),
       'syp':  fac * g_sem(arr('yp'),  means['yp']),
       'sRA':  fac * cos_dec * g_sem(arr('RA'), means['RA']),
       'sDec': fac * g_sem(arr('Dec'), means['Dec']),
       'sm':   g_sem(arr('m'), means['m']),
       'sf':   g_sem(arr('f'), means['f'])}
for c, v in means.items():
    tile_a[c][multi] = v[multi]
for c, v in sig.items():
    tile_a[c][multi] = v[multi]     # single detections keep their own sigmas

tile_a['n_group'] = n_mem          # number of detections combined
tile_a['chained'] = chained        # True: group has >1 detection of the same catalog

# bookkeeping: every detection is in exactly one group
assert n_mem.sum() == n_all

print(f'FoF: {n_all} detections -> {n_groups} stars '
      f'({multi.sum()} combined, {(~multi).sum()} single)')
print('Detections per star:', dict(zip(*np.unique(n_mem, return_counts=True))))
print(f'Chained groups (>1 detection from the same catalog): {chained.sum()}')

tb = time.time()

print(f'loop took {(tb-ta)/60: .2f} min')

# zeros = (tile_a['sxp']**2 + tile_a['syp']**2) == 0
tile_a = tile_a[~tile_a['chained']]
# %%
# =============================================================================
# Coverage vs detections: for each star, how many catalogs cover its position
# (n_cover) and in how many of them it was found within `tolerance` (n_det).
# Stars with n_cover >= 2 and n_det < n_cover are in an overlap area but were
# missed in at least one pointing; n_det == 1 means detected only once.
# =============================================================================
if method_single ==  'convex_hull':
    from scipy.spatial import ConvexHull
    
    # edge_margin = (0*u.arcsec).to(u.deg).value   # ignore the outer 1" of each detector
    edge_margin = (0*u.arcsec).to(u.deg).value   # select the whole detector
    tol_deg = tolerance.to(u.deg).value
    
    P = np.column_stack([np.ma.getdata(tile_a['xp']),
                         np.ma.getdata(tile_a['yp'])]).astype(float)
    n_cover = np.zeros(len(tile_a), int)
    n_det = np.zeros(len(tile_a), int)
    for k in chip_keys:
        q = np.column_stack([np.ma.getdata(d_chip[k]['xp']),
                             np.ma.getdata(d_chip[k]['yp'])]).astype(float)
        hull = ConvexHull(q)
        # signed distance to the hull edges (negative inside)
        inside = (P @ hull.equations[:, :2].T + hull.equations[:, 2]).max(axis=1) < -edge_margin
        d, _ = KDTree(q).query(P[inside], k=1)
        n_cover[inside] += 1
        n_det[np.where(inside)[0][d[:, 0] < tol_deg]] += 1
        
        # points = hull.points
        # # cetx = hull.points[0].mean()
        # # cety = hull.points[1].mean()
        # cetx = np.mean(hull.points[hull.vertices,1])
        # cety = np.mean(hull.points[hull.vertices,0])
        # closed_vertices = np.append(hull.vertices, hull.vertices[0])
        # plt.plot(
        #     points[closed_vertices, 0],
        #     points[closed_vertices, 1],
        #     lw=2,
            # label="Hull",)
        # plt.plot(cety, cetx, '.')
        # plt.text(0.170, 0.300, 'name')
    tile_a['n_cover'] = n_cover
    tile_a['n_det'] = n_det
    missed = (n_cover >= 2) & (n_det < n_cover)        # missed in >= 1 covering pointing
    # missed = (n_cover >= 2) & (n_det < 2)        # missed in >= 1 covering pointing
    single_in_overlap = (n_cover >= 2) & (n_det <= 1)  # detected only once (or not at all) in an overlap
    
    print(f'Stars in overlaps: {(n_cover >= 2).sum()}, missed in some pointing: {missed.sum()}, '
          f'detected only once: {single_in_overlap.sum()}')
# =============================================================================
# 
# =============================================================================
# %%

# =============================================================================
# Weight images method
# =============================================================================

if method_single == 'weights':

    im_folder = '/Users/amartinez/Desktop/Projects/JWST/data/im_098/'
    
    # 1) read the images: WCS + matrix of ones
    images = {}
    for de in detectors:
        for po in pointings:
            with fits.open(im_folder + f'jw10678098001_02101_0000{po}_nrc{de}_destreak_o098_crf_im_rep.fits') as hdul:
                data = hdul[0].data
                wcs = WCS(hdul[0].header)
            weight = np.ones(data.shape)          # or np.isfinite(data).astype(np.uint8) to give 0 to NaN pixels
            images[f'd{de}p{po}'] = (wcs, weight)
    
    # 2) the big matrix: a simple RA/Dec (TAN) grid that covers all the footprints
    fps = np.vstack([w.calc_footprint() for w, _ in images.values()])   # all image corners
    # centre of the grid = middle of the full RA/Dec range (not the mean of the
    # corners, which shifts the grid when the pointings are not symmetric)
    ra_c  = (fps[:, 0].min() + fps[:, 0].max()) / 2
    dec_c = (fps[:, 1].min() + fps[:, 1].max()) / 2
    pix = 0.031 / 3600                     # big-matrix pixel in deg (0.062/3600 -> 4x smaller, faster)
    cosd = np.cos(np.deg2rad(dec_c))
    nx = int(np.ceil((fps[:, 0].max() - fps[:, 0].min()) * cosd / pix)) + 20
    ny = int(np.ceil((fps[:, 1].max() - fps[:, 1].min()) / pix)) + 20
    
    w_big = WCS(naxis=2)
    w_big.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w_big.wcs.crval = [ra_c, dec_c]        # centre of the grid
    w_big.wcs.crpix = [nx / 2, ny / 2]
    w_big.wcs.cdelt = [-pix, pix]          # RA grows to the left
    big = np.zeros((ny, nx), dtype=np.int16)
    
    # 3) add every image to the big matrix
    for key, (wcs, weight) in images.items():
        # only the part of the big grid this image can touch
        fx, fy = w_big.world_to_pixel_values(*wcs.calc_footprint().T)
        x0, x1 = max(int(fx.min()) - 2, 0), min(int(fx.max()) + 3, nx)
        y0, y1 = max(int(fy.min()) - 2, 0), min(int(fy.max()) + 3, ny)
        gx, gy = np.meshgrid(np.arange(x0, x1), np.arange(y0, y1))
    
        # big-grid pixel -> RA/Dec -> pixel of this image
        ra, dec = w_big.pixel_to_world_values(gx, gy)
        ix, iy = wcs.all_world2pix(ra, dec, 0)
        ix, iy = np.round(ix).astype(int), np.round(iy).astype(int)
        h, w = weight.shape
        on = (ix >= 0) & (ix < w) & (iy >= 0) & (iy < h)        # falls inside this image
        big[gy[on], gx[on]] += weight[iy[on], ix[on]].astype(np.int16)
    
    fits.writeto(pruebas + 'weight_map.fits', big, w_big.to_header(), overwrite=True)   # optional: open it in DS9
    
    
    # 4) plot in RA/Dec
    fig = plt.figure()
    ax = fig.add_subplot(projection=w_big)
    im = ax.imshow(big, origin='lower', cmap='gray_r')
    fig.colorbar(im, ax=ax, label='# images')
    ax.coords[0].set_axislabel('RA')
    ax.coords[1].set_axislabel('Dec')
    
    # 5) value of the big matrix at each star of tile_a
    sx, sy = w_big.world_to_pixel_values(np.ma.getdata(tile_a['RA']), np.ma.getdata(tile_a['Dec']))
    sx, sy = np.round(sx).astype(int), np.round(sy).astype(int)
    inside = (sx >= 0) & (sx < nx) & (sy >= 0) & (sy < ny)
    n_img = np.zeros(len(tile_a), int)
    n_img[inside] = big[sy[inside], sx[inside]]
    tile_a['n_images'] = n_img
    print(dict(zip(*np.unique(n_img, return_counts=True))))   # how many stars in 1s, 2s, 3s...
    n_img = np.asarray(tile_a['n_images'])
    n_grp = np.asarray(tile_a['n_group'])
    
    single_in_overlap = (n_img >= 2) & (n_grp <= 1)   # covered by >=2 images, detected only once
    missed            = (n_img >= 2) & (n_grp < n_img)  # missed in at least one covering image
    
    print(f'Stars in overlaps: {(n_img >= 2).sum()}, missed in some image: {missed.sum()}, '
          f'detected only once: {single_in_overlap.sum()}')


# =============================================================================
# 
# =============================================================================

# %%


if check_plots == 'yes':
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))
    ax.set_title('Detected once in an overlap')
    ax.scatter(tile_a['xp'], tile_a['yp'], color='k', s=0.1, alpha=0.05)
    ax.scatter(tile_a['xp'][single_in_overlap], tile_a['yp'][single_in_overlap],
               color='red', s=0.1, alpha=0.3)
    ax.invert_xaxis()
    ax.axis('equal')
    ax.set_xlabel('xp')
    ax.set_ylabel('yp')
    bins = np.arange(mag_bright, mag_faint + 0.5, 0.5)
    if method_single ==  'convex_hull': 
        h_all, _ = np.histogram(tile_a['m'][n_cover >= 2], bins)   # convex hull method
    if method_single ==  'weights': 
       h_all, _ = np.histogram(tile_a['m'][n_img >= 2], bins)       # weight map method
    h_one, _ = np.histogram(tile_a['m'][single_in_overlap], bins)
    ax2.step(bins[:-1], h_one/np.maximum(h_all, 1), where='post')
    ax2.set_xlabel('[m]')
    ax2.set_ylabel('fraction detected only once (overlaps)')
    fig.tight_layout()

# %%
# Remove stars that lie in an overlap (n_cover >= 2) but were detected in
# only one catalog (n_det <= 1)
remove_singles = 'yes'#!!!
# remove_singles = 'no'#!!!
if remove_singles == 'yes':
    n_before = len(tile_a)
    tile_a = tile_a[~single_in_overlap]
    zeros = (tile_a['sxp']**2 + tile_a['syp']**2) == 0   # recompute for the new length
    print(f'Removed {n_before - len(tile_a)} single detections in overlaps; '
          f'{len(tile_a)} stars left')

# filename = tile_filename(tiles_f, f"tile_gns{survey}_pro", fields)
# tile_a.write(filename, format="ascii", overwrite=True) 


# tile_a = unique(tile_a, keys = 'id')
# %%
# Appling the cuts again
mag_m = ((tile_a['m'] > mag_bright)
 & (tile_a['m'] < mag_faint)
 & (tile_a['sm'] < smag_max)
 & (np.sqrt(tile_a['sxp']**2 + tile_a['syp']**2) < poserr))
tile_a = tile_a[mag_m]

if check_plots == 'yes':
    fig, ax = plt.subplots(1,1)
    ax.set_title(f'Pntgn{pointings} dect{detectors}\nMetodo FoF {len(tile_a)}')
    # ax.scatter(tile['xp'], tile['yp'], color = 'lime',s = 0.5, alpha = 0.01)
    h2 = ax.hexbin(tile_a['xp'], tile_a['yp'], norm = LogNorm() )
    # h2 = ax.hexbin(tile_a['xp'], tile_a['yp'] )
    # h2 = ax.hist2d(tile['xp'], tile['yp'],bins = (60,60))
    # plt.colorbar(h2, ax = ax)
    ax.axis('equal')   
# idxc, group_md, d2d, d3d = ap_coor.search_around_sky(
#  
   

# %%


    # IPython.get_ipython().run_line_magic('matplotlib', 'auto')
    # IPython.get_ipython().run_line_magic('matplotlib', 'inline')    
    # tile_a = unique(tile_a, keys = 'id')
    fig, ax = plt.subplots(1,1)
    # ax.set_title(f'remove_singles = {remove_singles}')
    ax.set_title(f'Pntgn{pointings} dect{detectors}\nMetodo FoF {len(tile_a)}\nremove_singles = {remove_singles}')
    ax.scatter(tile_a['xp'], tile_a['yp'], color = 'k',s = 0.01, alpha = 0.1)
    # h2 = ax.hexbin(tile_a['sl'], tile_a['sb'], norm = LogNorm() )
    # h2 = ax.hist2d(tile['xp'], tile['yp'],bins = (60,60))
    # plt.colorbar(h2, ax = ax)
    ax.axis('equal')   
    
    # ax.scatter(tile_gi['xp'], tile_gi['yp'], edgecolor = 'red', lw = 1,s = 10, alpha = 1, facecolor = 'none' ) 
    # ax.scatter(tile_gj['xp'], tile_gj['yp'], edgecolor = 'blue', lw = 1,s = 10, alpha = 1, facecolor = 'none' ) 
    
    # region(tile_gj,'RA', 'Dec', name = 'extra_detection',
    #        save_in = '/Users/amartinez/Desktop/for_people/for_Lucia/pruebas/',
    #        )
# %%

# %%


    fig, ax = plt.subplots(1,1)
    ax.set_title(f'$\sigma$ position.Crs-Math dis = {tolerance.to(u.arcsec):.2f}')
    ax.axis('equal')
    ax.set_xlabel('xp')
    ax.set_ylabel('yp')
    num_bins = 60
    s_xy = np.sqrt(tile_a['sxp']**2 + tile_a['syp']**2)
    # s_xy = np.sqrt(tile_a['sRA']**2 + tile_a['sDec']**2)
    
    # s_xy = np.sqrt(tile_a['sm']**2 )
    statistic, x_edges, y_edges, binnumber = stats.binned_statistic_2d(tile_a['xp'], tile_a['yp'], s_xy, statistic='mean', bins=(num_bins,int(num_bins/2)))
    # statistic, x_edges, y_edges, binnumber = stats.binned_statistic_2d(tile_a['RA'], tile_a['Dec'], s_xy, statistic='mean', bins=(num_bins,int(num_bins/2)))
    X, Y = np.meshgrid(x_edges, y_edges)
    
    # c = ax.pcolormesh(X, Y, statistic.T, cmap='Spectral_r',norm = LogNorm() )
    c = ax.pcolormesh(X, Y, statistic.T, cmap='Spectral_r')
    # c = ax.pcolormesh(X, Y, statistic.T, cmap='Spectral_r')
    if uncer_in_mas:
        cb1 = fig.colorbar(c, ax=ax, label=r'$\sigma_{xy}$ [mas]', shrink = 0.8, )
    else:
        cb1 = fig.colorbar(c, ax=ax, label=r'$\sigma_{xy}$ [mas]$ [deg]', shrink = 0.8, )
    
    
    # stop(476)
    # ax.colorbar(c, ax=ax, label=r'$\sqrt{sl^2 +sb^2}$ [arcsec]', shrink = 0.5)
# %%
    

    fig, ax = plt.subplots(1,1)
    ax.set_title(f'Pntgn{pointings} dect{detectors}')
    ax.axis('equal')
    ax.set_xlabel('xp')
    ax.set_ylabel('yp')
    num_bins = 60
    s_m = tile_a['sm']
    
    # s_xy = np.sqrt(tile_a['sm']**2 )
    statistic, x_edges, y_edges, binnumber = stats.binned_statistic_2d(tile_a['xp'], tile_a['yp'], s_m, statistic='mean', bins=(num_bins,int(num_bins/2)))
    X, Y = np.meshgrid(x_edges, y_edges)
    
    # c = ax.pcolormesh(X, Y, statistic.T, cmap='Spectral_r',norm = LogNorm() )
    c = ax.pcolormesh(X, Y, statistic.T, cmap='Spectral_r' )
    # c = ax.pcolormesh(X, Y, statistic.T, cmap='Spectral_r')
    cb1 = fig.colorbar(c, ax=ax, label=r'$\sigma$[m] mag', shrink = 0.8,)
    # ax.colorbar(c, ax=ax, label=r'$\sqrt{sl^2 +sb^2}$ [arcsec]', shrink = 0.5)

# %%
    

    fig, (ax,ax2) = plt.subplots(1,2)
    ax.set_title('After grouping')
    # ax.set_ylim(0,10)
    # ax2.set_ylim(0,0.5)
    ax.hexbin(tile_a['m'], s_xy, norm = LogNorm())
    ax2.hexbin(tile_a['m'], s_m, norm = LogNorm())
    ax.set_xlabel('[m]')
    ax2.set_xlabel('[m]')
    ax2.set_ylabel('$\sigma_{m}$[mag]')
    ax.axvline(21, ls = '-', color = 'grey')
    ax.axhline(poserr, ls = 'dashed', color = 'r')
    if uncer_in_mas:
        ax.set_ylabel('$\sigma_{Pos}$[mas]]')
    else:
        ax.set_ylabel('$\sigma_{Pos}$[deg]')
    fig.tight_layout()
# %%
    

    fig, (ax,ax2) = plt.subplots(1,2)
    ax.set_title('After grouping')
    # ax.set_ylim(-0.1,0.1)
    ax.scatter(tile_a['m'], s_xy, s=0.01)
    ax2.hexbin(tile_a['m'], s_m, norm = LogNorm())
    ax.set_xlabel('[m]')
    ax2.set_xlabel('[m]')
    ax2.set_ylabel('$\sigma_{m}$[mag]')
    ax.axvline(21, ls = 'dashed', color = 'r')
    if uncer_in_mas:
        ax.set_ylabel('$\sigma_{Pos}$[mas]]')
    else:
        ax.set_ylabel('$\sigma_{Pos}$[deg]')
    fig.tight_layout()
# %%
    

    bA, cA = l_function(tile_a, 'm', 0.3)
    
    
    
    
    fig, ax = plt.subplots()
    ax.set_title(f'remove_singles = {remove_singles} Methos = {method_single}\nTotal stars = {len(tile_a)}')
    ax.plot(bA, cA, marker='.',)
    ax.legend()
    ax.set_yscale('log')
    ax.grid(which='both')
    ax.set(xlabel = '[m]', ylabel = '# stars')
    plt.show()
    
    
    
    
    
    
    