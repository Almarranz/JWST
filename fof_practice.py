# -*- coding: utf-8 -*-
"""
Friends-of-friends (FoF) practice script.

Same steps as the grouping block in super_tile_xp_JWST_fof.py, but with
8 made-up detections so you can print and check every intermediate array.
Positions are in mas (no degrees, no SkyCoord) to keep the numbers readable.

Run it cell by cell (# %%) in Spyder and look at the variables.
"""
import numpy as np
import matplotlib.pyplot as plt
from astropy.table import Table
from sklearn.neighbors import KDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse import csr_array
from sys import exit as stop
tolerance = 23.0   # mas, linking length

# %%
# =============================================================================
# 0) The detections
#    star A: seen in p1, p2, p3                -> should become 1 star, N = 3
#    star B: seen only in p1                   -> single, N = 1
#    stars C and D: both in p2, 5 mas apart    -> must NOT be linked (same catalog)
#    star E: p1 at 30 mas, 20 mas from A's p3  -> chains onto A ("chained" group)
#    star F: seen in p1 and p3                 -> 1 star, N = 2
#    star G: p1, p2, p3 in a line, 20 mas steps -> p1-p3 are 40 mas apart:
#            one detection per catalog (not 'chained') but 'spread'
# =============================================================================
det = Table()
det['id']    = ['A_p1', 'A_p2', 'A_p3', 'B_p1', 'C_p2', 'D_p2', 'E_p1', 'F_p1', 'F_p3', 'G_p1', 'G_p2', 'G_p3']
det['field'] = ['p1',   'p2',   'p3',   'p1',   'p2',   'p2',   'p1',   'p1',   'p3',   'p1',   'p2',   'p3']
det['xp']    = [  0.0,    5.0,   10.0,  100.0,  500.0,  505.0,   30.0,  300.0,  304.0,  700.0,  720.0,  740.0]
det['yp']    = [  0.0,    2.0,   -1.0,    0.0,    0.0,    0.0,    0.0,  200.0,  197.0,    0.0,    0.0,    0.0]
det['m']     = [ 18.0,   18.1,   17.9,   20.0,   21.0,   21.2,   19.5,   16.0,   16.2,   17.0,   17.1,   17.0]
det['sm']    = [ 0.02,   0.02,   0.02,   0.05,   0.08,   0.09,   0.04,   0.01,   0.01,   0.02,   0.02,   0.02]

n_all = len(det)
xp_all = np.asarray(det['xp'], dtype=float)
yp_all = np.asarray(det['yp'], dtype=float)
field_all = np.asarray(det['field'])

print('Detections:')
det['index'] = np.arange(n_all)
print(det['index', 'id', 'field', 'xp', 'yp', 'm'])

fig, ax = plt.subplots(1, 1, figsize=(7, 5))
colors = {'p1': 'C0', 'p2': 'C1', 'p3': 'C2'}
for f in colors:
    s = field_all == f
    ax.scatter(xp_all[s], yp_all[s], color=colors[f], s=60, label=f, zorder=3)
for i in range(n_all):
    num = 10 if i % 2 == 1 else -10
    ax.annotate(f"{i}:{det['id'][i]}", (xp_all[i] + num, yp_all[i] - i*4 + num),
                textcoords='offset points', xytext=(5, 6), fontsize=8)
    ax.add_patch(plt.Circle((xp_all[i], yp_all[i]), tolerance,
                            color=colors[field_all[i]], fill=False, alpha=0.3))
ax.set_aspect('equal')
ax.set_xlabel('xp [mas]')
ax.set_ylabel('yp [mas]')
ax.set_title(f'Detections (circles = tolerance {tolerance:.0f} mas)')
ax.legend()

# %%
# =============================================================================
# 1) Links: all pairs within tolerance, from different catalogs, each once
# =============================================================================
P = np.column_stack([xp_all, yp_all])
tree = KDTree(P)
pairs = tree.query_radius(P, r=tolerance)

print('\nNeighbours within tolerance of each detection (includes itself):')
for i, p in enumerate(pairs):
    print(f'  {i} {det["id"][i]:5s} -> {sorted(p)}')

row = np.repeat(np.arange(n_all), [len(p) for p in pairs])
col = np.concatenate(pairs)
stop(80)

print('\nAll candidate pairs:')
print('  row =', row)
print('  pairs =', pairs)
print('  col =', col)

not_self_once = row < col
diff_catalog = field_all[row] != field_all[col]
link = not_self_once & diff_catalog
print('\nPair         row<col  diff.catalog  kept')
for r, c, a, b, k in zip(row, col, not_self_once, diff_catalog, link):
    print(f'  ({r},{c})  {str(a):7s}  {str(b):12s}  {k}')

row, col = row[link], col[link]
print('\nLinks kept:', list(zip(row.tolist(), col.tolist())))

for r, c in zip(row, col):
    ax.plot([xp_all[r], xp_all[c]], [yp_all[r], yp_all[c]], 'k-', lw=1, zorder=2)

# %%
# =============================================================================
# 2) Connected components = stars
# =============================================================================
graph = coo_matrix((np.ones(len(row)), (row, col)), shape=(n_all, n_all))
print('\nGraph as a dense matrix (1 = link):')
print(graph.toarray().astype(int))
print(csr_array(graph))

n_groups, label = connected_components(graph, directed=False)
n_mem = np.bincount(label, minlength=n_groups)
det['label'] = label
print(f'\nn_groups = {n_groups}')
print('label    =', label, '  (group number of each detection)')
print('n_mem    =', n_mem, '  (detections per group)')

# chained groups: more than one detection from the same catalog
field_code = np.unique(field_all, return_inverse=True)[1]
lab_field = np.unique(np.column_stack([label, field_code]), axis=0)
n_fields = np.bincount(lab_field[:, 0], minlength=n_groups)
chained = n_fields < n_mem
print('\n(label, field_code) combinations:\n', lab_field)
print('n_fields =', n_fields, '  (different catalogs per group)')
print('chained  =', chained)

# %%
# =============================================================================
# 3) Combine: mean and sigma of the mean (std/sqrt(N)) per group
# =============================================================================
def g_mean(v):
    return np.bincount(label, weights=v, minlength=n_groups) / n_mem

def g_sem(v, mean):
    var = np.bincount(label, weights=(v - mean[label])**2, minlength=n_groups) / n_mem
    return np.sqrt(var) / np.sqrt(n_mem)

m_all = np.asarray(det['m'], dtype=float)
print('\nSum of xp per group :', np.bincount(label, weights=xp_all, minlength=n_groups))
print('Mean xp per group   :', g_mean(xp_all))
print('mean[label] (group mean copied to each detection):', g_mean(xp_all)[label])

first = np.unique(label, return_index=True)[1]
print('\nfirst detection of each group:', first)
tile = det[first]
multi = n_mem > 1

means = {c: g_mean(np.asarray(det[c], dtype=float)) for c in ['xp', 'yp', 'm']}
sig = {'sxp': g_sem(xp_all, means['xp']),
       'syp': g_sem(yp_all, means['yp']),
       'sm':  g_sem(m_all, means['m'])}

tile['sxp'] = np.nan     # single detections: no error from scatter (would be 0)
tile['syp'] = np.nan
for c, v in means.items():
    tile[c][multi] = v[multi]
for c, v in sig.items():
    tile[c][multi] = v[multi]   # singles keep their own sm, and NaN for sxp/syp

tile['n_group'] = n_mem
tile['chained'] = chained

# 'spread' groups: not all members within `tolerance` of each other, i.e. the
# largest separation between two members is > tolerance. This catches chains
# that have only one detection per catalog, which 'chained' misses.
max_sep = np.zeros(n_groups)
for g in np.where(n_mem > 1)[0]:
    pts = P[label == g]
    d = np.sqrt(((pts[:, None, :] - pts[None, :, :])**2).sum(axis=-1))
    max_sep[g] = d.max()
spread = max_sep > tolerance
tile['max_sep'] = max_sep
tile['max_sep'].format = '.1f'
tile['spread'] = spread
print('\nmax_sep [mas] =', max_sep.round(1))
print('spread        =', spread)
tile['members'] = [','.join(det['id'][label == g]) for g in range(n_groups)]

assert n_mem.sum() == n_all
print('\nFinal table (one row per star):')
tile['xp'].format = tile['yp'].format = tile['m'].format = '.2f'
tile['sxp'].format = tile['syp'].format = tile['sm'].format = '.3f'
print(tile['label', 'members', 'n_group', 'chained', 'max_sep', 'spread', 'xp', 'yp', 'sxp', 'syp', 'm', 'sm'])

ax.scatter(tile['xp'], tile['yp'], marker='x', color='red', s=80, zorder=4,
           label='combined star')
ax.legend()

plt.show()

# %%
# =============================================================================
# Exercises
#  1. Change tolerance to 3 mas: which links disappear? How many stars now?
#  2. Change tolerance to 60 mas: what happens to B and to the chain?
#  3. Change field of D_p2 to 'p3': C and D are now linked. Is that right?
#  4. Move E_p1 to xp = 50: is the group still chained?
#  5. Check group 0 by hand (A + chained E): np.std([0, 5, 10, 30]) / np.sqrt(4)
#     should equal tile['sxp'][0]. Then do the same for F: np.std([300, 304]) / np.sqrt(2)
#  6. Add a new detection 'B_p2' at (110, 3) and see how B changes.
#  7. Move G_p3 to xp = 725: is group G still 'spread'?
# =============================================================================




















