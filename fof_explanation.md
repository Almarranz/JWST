This block turns many detections (the same star seen in several pointings) into one row per star. I'll use a small example throughout: 6 detections along a line, positions in mas, `tolerance` = 23 mas.

| index | field | xp (mas) |
|---|---|---|
| 0 | p1 | 0 |
| 1 | p2 | 5 |
| 2 | p3 | 10 |
| 3 | p1 | 100 |
| 4 | p2 | 500 |
| 5 | p2 | 505 |

Detections 0, 1 and 2 are clearly one star seen three times. Detection 3 is a lone star. Detections 4 and 5 are 5 mas apart but both come from p2, so they are two different stars and must not be linked.

---

### Step 0 – Put all detections in one table

```python
keep_cols = [...]
det = vstack([d_chip[k][keep_cols] for k in chip_keys])
n_all = len(det)
```
This stacks every catalog (detector + pointing) into one table, `det`. From here on, each detection is identified by its row number (0 … n_all−1). `keep_cols` drops extra columns such as the `xypC` SkyCoord so `vstack` stays simple.

```python
def arr(col):
    return np.asarray(np.ma.getdata(det[col]), dtype=float)
```
After `vstack`, astropy columns can be *masked* columns, which break some numpy operations. `arr('xp')` returns a plain float numpy array.

```python
xp_all, yp_all = arr('xp'), arr('yp')
field_all = np.asarray(det['field'])     # e.g. ['da1p1','da1p2','da1p3','da1p1','da1p2','da1p2']
```

---

### Step 1 – Find the links ("friends")

```python
tree = KDTree(np.column_stack([xp_all, yp_all]))
pairs = tree.query_radius(np.column_stack([xp_all, yp_all]), r=tolerance.to(u.degree).value)
```
This builds a KD-tree with all detections and, for **every** detection, asks which detections lie within 23 mas, including itself. `pairs` is a list with one array per detection:

```
pairs[0] = [0, 1, 2]
pairs[1] = [0, 1, 2]
pairs[2] = [0, 1, 2]
pairs[3] = [3]
pairs[4] = [4, 5]
pairs[5] = [4, 5]
```

```python
row = np.repeat(np.arange(n_all), [len(p) for p in pairs])
col = np.concatenate(pairs)
```
This flattens the list into two parallel arrays, so `(row[i], col[i])` is one candidate pair:
```
row = [0,0,0, 1,1,1, 2,2,2, 3, 4,4, 5,5]
col = [0,1,2, 0,1,2, 0,1,2, 3, 4,5, 4,5]
```

```python
link = (row < col) & (field_all[row] != field_all[col])
row, col = row[link], col[link]
```
This keeps only the real links:
- `row < col` removes self-pairs (0,0) and keeps each pair once: (0,1) stays and (1,0) goes.
- `field_all[row] != field_all[col]` removes pairs from the same catalog, such as (4,5), both p2. Two detections in the same image are never the same star.

What's left:
```
row = [0, 0, 1]
col = [1, 2, 2]      → links: 0–1, 0–2, 1–2
```

---

### Step 2 – Connected groups = stars

```python
graph = coo_matrix((np.ones(len(row)), (row, col)), shape=(n_all, n_all))
```
This turns the links into a graph. It's an n_all × n_all sparse matrix with a 1 at each `(row, col)` link, which is the standard way to store a graph for scipy. "Sparse" means only the 1s are stored, so it works with 100k+ detections.

```python
n_groups, label = connected_components(graph, directed=False)
```
This is the friends-of-friends step. Two detections end up in the same group if you can walk from one to the other through links: if A is linked to B and B to C, then A, B and C form one group even if A and C aren't directly linked. `directed=False` means a link counts both ways.
```
n_groups = 4
label    = [0, 0, 0, 1, 2, 3]   # group number of each detection
```
So detections 0, 1, 2 form star 0; detection 3 is star 1; detections 4 and 5 are stars 2 and 3.

```python
n_mem = np.bincount(label, minlength=n_groups)    # → [3, 1, 1, 1]
```
`bincount` counts how many times each group number appears, which is the number of detections in each star.

#### Flagging chained groups

The weakness of FoF is that links can chain. Suppose there's also a 7th detection: p1 at 30 mas. It is 20 mas from detection 2 (p3), so it gets linked, and the group becomes {0, 1, 2, 6}, with **two** p1 detections. Two detections from the same image can't be the same star, so the chain has joined two real stars together.

```python
field_code = np.unique(field_all, return_inverse=True)[1]      # p1→0, p2→1, p3→2
lab_field  = np.unique(np.column_stack([label, field_code]), axis=0)
```
This lists the distinct (group, catalog) combinations. For the 7-detection case, group 0 gives (0,p1), (0,p2), (0,p3); the second p1 duplicates (0,p1) and is collapsed.

```python
n_fields = np.bincount(lab_field[:, 0], minlength=n_groups)    # different catalogs per group
chained  = n_fields < n_mem
```
Group 0 then has 4 members but only 3 different catalogs, so 3 < 4 and the group is flagged as `chained = True`. A clean group has at most one detection per catalog, so `n_fields == n_mem`.

---

### Step 3 – Combine each group into one row

```python
def g_mean(v):
    return np.bincount(label, weights=v, minlength=n_groups) / n_mem
```
With `weights=v`, `bincount` **sums** `v` within each group instead of counting. Dividing by the group size gives the mean of each group, for all groups at once with no Python loop:
```
xp = [0, 5, 10, 100, 500, 505]
sums  = [15, 100, 500, 505]
means = [5, 100, 500, 505]
```

```python
def g_sem(v, mean):
    var = np.bincount(label, weights=(v - mean[label])**2, minlength=n_groups) / n_mem
    return np.sqrt(var) / np.sqrt(n_mem)
```
This is the standard error of the mean, std/√N.
- `mean[label]` copies each group's mean onto each of its detections: `[5,5,5,100,500,505]`.
- `(v - mean[label])**2` is each detection's squared deviation from its group's mean.
- Summing per group and dividing by N gives the variance; its square root is the std, the same as `np.std` with `ddof=0`. Dividing by √N gives σ/√N.

For star 0: deviations are −5, 0, +5, so var = 50/3, std = 4.08 and σ = 4.08/√3 = 2.36. For single detections the result is 0, which is why they keep their own errors below.

The deviations are taken around the mean rather than using the shortcut `mean(x²) − mean²`. With RA ≈ 266°, that shortcut subtracts two numbers around 70,000 that differ by about 1e-12, and float precision destroys the result.

```python
fac = 3.6e6 if uncer_in_mas else 1.0
```
Positions are in degrees, but the single-detection errors are in mas, so this converts the combined errors from degrees to mas. It's the same fix as before.

```python
first  = np.unique(label, return_index=True)[1]    # → [0, 3, 4, 5]
tile_a = det[first]
```
For each group, this takes the row of its first detection as a template. It gives the output row columns that aren't averaged (`x, y, sx, sy, id, field`). Because `np.unique` returns the labels sorted (0, 1, 2, …), **row i of `tile_a` is group i**, so arrays indexed by group (`means`, `sig`, `n_mem`) line up with `tile_a`.

```python
multi = n_mem[np.arange(n_groups)] > 1       # → [True, False, False, False]
```
This marks which stars are real combinations. (`np.arange` is redundant here; `n_mem > 1` is the same.)

```python
means = {c: g_mean(arr(c)) for c in ['xp','yp','f','RA','Dec','m']}
cos_dec = np.cos(np.deg2rad(means['Dec']))
sig = {'sxp': fac*g_sem(arr('xp'), means['xp']), ...,
       'sRA': fac*cos_dec*g_sem(arr('RA'), means['RA']), ...}
```
This computes the group means and errors for every column. `cos_dec` converts the RA scatter into a real angle on the sky; without it, 1 mas of RA difference wouldn't be 1 mas on the sky.

```python
for c, v in means.items():
    tile_a[c][multi] = v[multi]
for c, v in sig.items():
    tile_a[c][multi] = v[multi]
```
This overwrites values **only for combined stars**. Single detections keep their original measured values and errors. Otherwise their error would be std/√1 of one value, which is 0, the same problem you had before.

```python
tile_a['n_group'] = n_mem     # how many detections went into each star
tile_a['chained'] = chained   # True = suspicious, two stars joined
```

---

### Step 4 – Checks and summary

```python
assert n_mem.sum() == n_all
```
The group sizes must add up to the total number of detections. This is the guarantee the old loop lacked: no detection is lost and none is counted twice. If it ever fails, the script stops.

The `print` lines report how many detections became how many stars, the distribution of group sizes, and how many groups are chained.

---

### Old loop vs FoF

| | old loop | FoF |
|---|---|---|
| Who groups with whom | the order of rounds decides (p1 first, then p2, …) | only the distances decide |
| A detection near two "centres" | can be used twice | belongs to exactly one group |
| Pair split by an earlier round | the other half is lost | can't happen |
| Speed | Python loop over stars | a few vectorised numpy/scipy calls |

The one thing FoF adds is the chaining risk. That's what the `chained` flag is for, and with a 23 mas tolerance it only affects 34 of 65,822 stars.