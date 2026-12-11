# -*- coding: utf-8 -*-
"""
Weight (coverage) map from the images, and number of images covering each star.

Idea
----
Each image gives weight 1 to every valid pixel (finite data) and 0 to NaN /
bad pixels and to everything outside the detector. Stacking all images on a
common sky grid gives a map whose value is "how many images cover this point".

Reading that map at a star's position tells you in how many images the star
could have been detected (n_images). Compare it with n_group (detections that
were actually combined) to find stars that were missed.

We don't need to reproject the images pixel by pixel: for any sky position
(RA, Dec) the image WCS tells us which image pixel it falls on, so we just ask
every image "is this position on one of your valid pixels?" and add the 1s.
The same function builds the map (sky positions = centres of a grid) and the
per-star counts (sky positions = the stars).

How to use
----------
Run super_tile_xp_JWST_fof.py first, then in the same console:
    %run -i weight_map_example.py
It uses `detectors`, `pointings` and `tile_a` from that script.
"""
import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from astropy.coordinates import SkyCoord
from astropy import units as u
import warnings

warnings.simplefilter('ignore', FITSFixedWarning)

im_folder = '/Users/amartinez/Desktop/Projects/JWST/data/im_098/'
detectors = ['a1','a2','a3','a4', 'b1','b2','b3','b4']
# detectors = ['a1',]
pointings = np.arange(1,7)


def image_name(de, po):
    return im_folder + f'jw10678098001_02101_0000{po}_nrc{de}_destreak_o098_crf_im_rep.fits'


# %%
# =============================================================================
# 1) Load, for every image, its WCS and its weight (1 = valid pixel, 0 = bad)
#    This replaces your np.ones(...): np.ones would also give weight 1 to the
#    NaN (bad) pixels, where no star can be detected.
# =============================================================================
images = {}
for de in detectors:
    for po in pointings:
        with fits.open(image_name(de, po)) as hdul:
            data = hdul[0].data
            wcs = WCS(hdul[0].header)
        weight = np.isfinite(data).astype(np.uint8)     # 1 valid, 0 NaN
        images[f'd{de}p{po}'] = (wcs, weight)
        print(f'd{de}p{po}: {weight.shape}, bad pixels = {(weight == 0).sum()}')


def coverage(ra, dec):
    """Number of images that have a valid pixel at each (ra, dec) [deg]."""
    ra, dec = np.asarray(ra, float), np.asarray(dec, float)
    n = np.zeros(ra.shape, dtype=np.int16)
    for key, (wcs, weight) in images.items():
        ny, nx = weight.shape
        # quick pre-selection with the image footprint (saves time)
        fp = wcs.calc_footprint()                      # 4 corners (ra, dec)
        pad = 5 / 3600                                 # 5" margin
        sel = ((ra > fp[:, 0].min() - pad) & (ra < fp[:, 0].max() + pad) &
               (dec > fp[:, 1].min() - pad) & (dec < fp[:, 1].max() + pad))
        if not sel.any():
            continue
        # sky -> pixel (0-based, includes the SIP distortion)
        x, y = wcs.all_world2pix(ra[sel], dec[sel], 0)
        ix, iy = np.round(x).astype(int), np.round(y).astype(int)
        on = (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny)
        idx = np.where(sel)[0][on]
        n[idx] += weight[iy[on], ix[on]]               # +1 only on valid pixels
    return n


# %%
# =============================================================================
# 2) The weight map: evaluate coverage() on a regular grid in (xp, yp), the same
#    offset frame used in the tile script.
# =============================================================================
tg_point = SkyCoord(l=359.9443, b=-0.0462, unit='degree', frame='galactic').fk5
offset_frame = tg_point.skyoffset_frame()

# grid limits from the image footprints
corners = np.vstack([w.calc_footprint() for w, _ in images.values()])
c_xyp = SkyCoord(ra=corners[:, 0], dec=corners[:, 1], unit='deg').transform_to(offset_frame)
xmin, xmax = c_xyp.lon.deg.min(), c_xyp.lon.deg.max()
ymin, ymax = c_xyp.lat.deg.min(), c_xyp.lat.deg.max()

grid_step = 0.31 * u.arcsec      # 10 image pixels; use 0.031 for full resolution (slow)
step = grid_step.to(u.deg).value
gx = np.arange(xmin, xmax + step, step)
gy = np.arange(ymin, ymax + step, step)
GX, GY = np.meshgrid(gx, gy)

grid_sky = SkyCoord(lon=GX.ravel() * u.deg, lat=GY.ravel() * u.deg,
                    frame=offset_frame).icrs
wmap = coverage(grid_sky.ra.deg, grid_sky.dec.deg).reshape(GX.shape)

fig, ax = plt.subplots(1, 1, figsize=(7, 6))
ax.set_title(f'Weight map: number of images ({len(images)} images)')
im = ax.pcolormesh(gx, gy, wmap, cmap='Blues', shading='nearest')
fig.colorbar(im, ax=ax, label='# images')
ax.invert_xaxis()
ax.axis('equal')
ax.set_xlabel('xp')
ax.set_ylabel('yp')

# %%
# =============================================================================
# 3) Number of images covering each star, and comparison with detections
# =============================================================================
tile_a['n_images'] = coverage(np.ma.getdata(tile_a['RA']), np.ma.getdata(tile_a['Dec']))
n_img = np.asarray(tile_a['n_images'])
n_grp = np.asarray(tile_a['n_group'])

print('\nStars per number of covering images:',
      dict(zip(*np.unique(n_img, return_counts=True))))
print('Stars detected in fewer images than cover them:', (n_grp < n_img).sum())
print('Stars detected in MORE images than cover them :', (n_grp > n_img).sum(),
      '(should be ~0; edge/bad-pixel cases)')

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12, 5))
ax.set_title('n_images - n_group (missed detections)')
sc = ax.scatter(tile_a['xp'], tile_a['yp'], c=n_img - n_grp, s=0.1, cmap='magma_r',
                vmin=0, vmax=max(1, np.percentile(n_img - n_grp, 99)))
fig.colorbar(sc, ax=ax, label='# images where the star was not detected')
ax.invert_xaxis()
ax.axis('equal')
ax.set_xlabel('xp')
ax.set_ylabel('yp')

ax2.set_title('Detection fraction vs magnitude')
frac = n_grp / np.maximum(n_img, 1)
bins = np.arange(np.floor(tile_a['m'].min()), np.ceil(tile_a['m'].max()) + 0.5, 0.5)
idx = np.digitize(tile_a['m'], bins)
med = [np.mean(frac[(idx == i) & (n_img > 0)]) if ((idx == i) & (n_img > 0)).any() else np.nan
       for i in range(1, len(bins))]
ax2.step(bins[:-1], med, where='post')
ax2.set_xlabel('[m]')
ax2.set_ylabel('mean n_group / n_images')
fig.tight_layout()
plt.show()
