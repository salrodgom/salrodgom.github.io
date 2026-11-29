"""Web figure of a crystal structure from an experimental (CCDC) CIF.

usage: python render_structure.py file.cif out.png "Title" [zeolite|mof] [uvw e.g. 001]

1. Read with ASE keeping fractional occupancies; read the _atom_site_disorder_group column.
2. Clean disorder: drop minor disorder groups (>=2), then greedy de-overlap in the
   expanded cell (highest occupancy wins within 0.9 Å; 0.6 Å for H). Mixed Si/Ge
   sites therefore keep the majority element.
3. Zeolite mode keeps only framework atoms: T (Si, Ge, Al, P, B, Ga, Ti, Zn), O and
   H bonded to framework O (silanols). OSDA, F and water are removed.
   MOF mode keeps everything except H on carbon.
4. Viewing direction = low-index [uvw] whose one-period projection shows the widest
   open channel (scores saved in *_views.json), unless uvw is given.
5. Ball-and-stick with depth cueing; bonds are drawn from base-atom indices, so no
   image mapping is needed.
"""
import itertools, json, sys
import numpy as np
from ase.io import read
from ase.io.cif import parse_cif
from ase.neighborlist import neighbor_list, natural_cutoffs
from scipy import ndimage
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgb

T = {"Si", "Ge", "Al", "P", "B", "Ga", "Ti", "Zn"}
METAL = {"Cu", "Zn", "Co", "Fe", "Ni", "In", "Mn", "Cr", "Zr", "Al", "Mg", "Cd", "Ga"}
COL = {"Si": "#f0c419", "Ge": "#7b68ee", "Al": "#9e9e9e", "P": "#ff8f00", "O": "#d32f2f", "H": "#f5f5f5",
       "C": "#606060", "N": "#3949ab", "S": "#fbc02d", "F": "#66bb6a", "Cl": "#43a047",
       "Cu": "#c77b30", "Zn": "#8e7cc3", "Co": "#1e88e5", "Fe": "#ef6c00", "Ni": "#2e7d32", "In": "#8d6e63"}
RAD = {"H": 0.32, "O": 0.55, "C": 0.5, "N": 0.5, "S": 0.6, "F": 0.5}


def sanitize(cif):
    """Remove free-text blocks (e.g. checkCIF validation reply forms) that break the parser."""
    import re, os
    t = open(cif, errors="ignore").read().replace("\r", "")
    t = re.sub(r"# start Validation Reply Form.*?# end Validation Reply Form", "", t, flags=re.S)
    t = t[t.find("data_"):] if "data_" in t else t
    blocks = re.split(r"(?m)^(?=data_)", t)
    t = "".join(b for b in blocks if "_atom_site_fract_x" in b) or t  # drop text-only blocks
    t = "\n".join(re.sub(r"^(_\S+)\s+#.*$", r"\1", ln) for ln in t.split("\n"))
    t = re.sub(r"\n(_\S+)[ \t]*\n;.*?\n;[ \t]*(?=\n)", r"\n\1 ?", t, flags=re.S)  # free-text fields
    out = cif.replace(".cif", "_clean_in.cif")
    open(out, "w").write(t)
    return out


def load_clean(cif, mode):
    cif = sanitize(cif)
    atoms = read(cif, fractional_occupancies=True)
    blk = parse_cif(cif)
    blk = next(b for b in blk if b.has_structure())
    groups = blk.get("_atom_site_disorder_group")
    occ_site = blk.get("_atom_site_occupancy")
    tags = atoms.arrays.get("spacegroup_kinds", atoms.get_tags()).astype(int)  # CIF row of each atom
    atoms.set_tags(tags)
    # mixed Si/Ge sites (ASE keeps one atom per site with an occupancy dict): Si
    if mode == "zeolite":
        od0 = atoms.info.get("occupancy", {})
        s0 = atoms.get_chemical_symbols()
        for n, t_ in enumerate(tags):
            o_ = od0.get(str(t_), {})
            if o_.get("Si", 0) > 0 and o_.get("Ge", 0) > 0: s0[n] = "Si"
        atoms.set_chemical_symbols(s0)
    keep = np.ones(len(atoms), bool)
    if groups is not None:
        g = [str(x).strip() for x in groups]
        # keep the major part (group 1) and symmetry disorder (negative groups);
        # the latter is resolved below by the overlap filter
        bad = {k for k, x in enumerate(g) if x not in (".", "?", "", "1", "None") and not x.startswith("-")}
        keep &= ~np.isin(tags, list(bad))
    od = atoms.info.get("occupancy", {})
    syms0 = atoms.get_chemical_symbols()
    occ = np.array([od.get(str(t), {}).get(e, 1.0) for t, e in zip(tags, syms0)], float)
    if mode == "mof":  # rotational/orientational disorder without group tags: keep majority sites only
        keep &= occ >= 0.5
    atoms, occ = atoms[keep], occ[keep]
    sym = np.array(atoms.get_chemical_symbols())
    if mode == "mof":  # hydrogens off before de-overlap (C-H < exclusion radius)
        atoms, occ = atoms[sym != "H"], occ[sym != "H"]; sym = sym[sym != "H"]
    # greedy de-overlap with PBC: closer than a bond => alternative position
    EXCL = 1.2 if mode == "mof" else 0.9
    i, j, d = neighbor_list("ijd", atoms, EXCL)
    order = np.argsort(-occ, kind="stable")
    alive = np.ones(len(atoms), bool)
    nbr = {}
    for a, b, dd in zip(i, j, d):
        lim = 0.6 if "H" in (sym[a], sym[b]) else EXCL
        if dd < lim: nbr.setdefault(a, []).append(b)
    # symmetry copies of the same partially occupied site closer than 2 Å are
    # alternative orientations of one disordered group, not neighbours
    tg = atoms.get_tags()
    i2, j2, d2 = neighbor_list("ijd", atoms, 2.0)
    for a, b in zip(i2, j2):
        if tg[a] == tg[b] and occ[a] < 0.99 and sym[a] != "H": nbr.setdefault(a, []).append(b)
    for a in order:
        if not alive[a]: continue
        for b in nbr.get(a, []):
            if b != a: alive[b] = False
    # mixed Si/Ge T sites (Ge sharing a position with Si): draw them as Si
    mixed = np.zeros(len(atoms), bool)
    for a, b, dd in zip(i, j, d):
        if dd < 0.9 and {sym[a], sym[b]} == {"Si", "Ge"}: mixed[a] = mixed[b] = True
    atoms = atoms[alive]; mixed = mixed[alive]
    sym = np.array(atoms.get_chemical_symbols())
    if mode == "zeolite":
        sym[mixed & (sym == "Ge")] = "Si"; atoms.set_chemical_symbols(list(sym))
        i, j, d = neighbor_list("ijd", atoms, 2.1)
        tO = {a for a, b, dd in zip(i, j, d) if sym[a] == "O" and sym[b] in T and dd < 2.0}
        silanolH = {b for a, b, dd in zip(i, j, d) if a in tO and sym[b] == "H" and dd < 1.15}
        k = [(s in T) or (n in tO) or (n in silanolH) for n, s in enumerate(sym)]
        atoms = atoms[k]
    # keep only fragments bonded (periodically) to the framework: drops guests,
    # counter-ions, solvent and orphan pieces left by disorder
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    sym = np.array(atoms.get_chemical_symbols())
    i, j = neighbor_list("ij", atoms, natural_cutoffs(atoms, mult=1.15))
    A = coo_matrix((np.ones(len(i)), (i, j)), shape=(len(atoms),) * 2)
    nc, lab = connected_components(A, directed=False)
    anchor = METAL if mode == "mof" else T
    good = {lab[n] for n in range(len(atoms)) if sym[n] in anchor}
    sizes = np.bincount(lab)
    keep = np.array([lab[n] in good and sizes[lab[n]] > 4 for n in range(len(atoms))])
    return atoms[keep]


def rotation_to_z(d, up_hint):
    z = d / np.linalg.norm(d)
    u = up_hint - np.dot(up_hint, z) * z
    if np.linalg.norm(u) < 1e-6:
        u = np.cross(z, [1, 0, 0]) if abs(z[0]) < 0.9 else np.cross(z, [0, 1, 0])
    y = u / np.linalg.norm(u); x = np.cross(y, z)
    return np.vstack([x, y, z])


def images(atoms, R, z0, z1, hw):
    cell = atoms.cell.array
    corners = np.array(list(itertools.product([-hw, hw], [-hw, hw], [z0, z1])))
    frac = (corners @ R) @ np.linalg.inv(cell)
    lo = np.floor(frac.min(0)) - 1; hi = np.ceil(frac.max(0)) + 1
    base = atoms.get_scaled_positions(wrap=True)
    sh = np.array(list(itertools.product(*[range(int(a), int(b) + 1) for a, b in zip(lo, hi)])))
    idx = np.tile(np.arange(len(atoms)), len(sh))
    shf = np.repeat(sh, len(atoms), axis=0)
    p = ((base[idx] + shf) @ cell) @ R.T
    m = (np.abs(p[:, 0]) <= hw) & (np.abs(p[:, 1]) <= hw) & (p[:, 2] >= z0) & (p[:, 2] < z1)
    return p[m], idx[m]


def view_frame(atoms, uvw):
    cell = atoms.cell.array
    d = np.array(uvw) @ cell
    up = cell[np.argmin([abs(np.dot(c, d)) / np.linalg.norm(c) / np.linalg.norm(d) for c in cell])]
    return rotation_to_z(d, up), np.linalg.norm(d)


def open_disk(xy, hw, r_atom=1.4, res=0.25):
    n = int(2 * hw / res); occ = np.zeros((n, n), bool)
    ij = np.clip(((xy + hw) / res).astype(int), 0, n - 1); occ[ij[:, 0], ij[:, 1]] = True
    dist = ndimage.distance_transform_edt(~occ) * res - r_atom
    m = int(n * 0.2); inner = dist[m:n - m, m:n - m]
    k = np.unravel_index(np.argmax(inner), inner.shape)
    return float(inner.max()), ((np.array(k) + m) * res - hw).tolist()


def choose_view(atoms, hw):
    rows = []
    big = max(atoms.cell.lengths())
    for uvw in itertools.product((-1, 0, 1), repeat=3):
        if uvw == (0, 0, 0) or next(v for v in uvw if v) < 0: continue
        R, per = view_frame(atoms, uvw)
        if per > max(40, 1.8 * big): continue
        p, _ = images(atoms, R, 0, min(per, 25.0), hw + 4)
        r, c = open_disk(p[:, :2], hw + 4)
        rows.append(dict(uvw=list(uvw), period=round(per, 2), free_diameter=round(2 * r, 2), centre=c))
    return sorted(rows, key=lambda r: -r["free_diameter"])


def draw(atoms, view, out, title, mode, hw):
    R, per = view_frame(atoms, view["uvw"])
    depth = min(per, 25.0 if mode == "mof" else 40.0)
    cx, cy = view["centre"]
    sym = np.array(atoms.get_chemical_symbols())
    cut = natural_cutoffs(atoms, mult=1.15)
    i, j, D = neighbor_list("ijD", atoms, cut)
    L = np.linalg.norm(D, axis=1)
    ok = L < 2.4
    if mode == "zeolite":
        ok &= ~(np.isin(sym[i], list(T)) & np.isin(sym[j], list(T)))
    i, j, D = i[ok], j[ok], D[ok]
    nb = {}
    for a, b, v in zip(i, j, D): nb.setdefault(a, []).append((b, v))
    p, idx = images(atoms, R @ np.eye(3), 0, depth, hw + 3 + max(abs(cx), abs(cy)))
    p = p - np.array([cx, cy, 0])
    zmin, zmax = 0, depth
    f = lambda z: np.clip((z - zmin) / (zmax - zmin), 0, 1)
    segs, dep, col = [], [], []
    for q, a in zip(p, idx):
        for b, v in nb.get(a, []):
            q2 = q + v @ R.T
            mid = (q + q2) / 2
            segs.append([q[:2], mid[:2]]); dep.append(mid[2]); col.append(COL.get(sym[a], "#888"))
    segs, dep = np.array(segs), np.array(dep)
    fig, ax = plt.subplots(figsize=(6, 6), dpi=200)
    def shade(c, z):
        k = 0.4 + 0.6 * f(z); return np.array(to_rgb(c)) * k + (1 - k)
    # painter: sticks and balls sorted together by depth
    items = [(dz, "s", n) for n, dz in enumerate(dep)] + [(q[2], "b", n) for n, q in enumerate(p)]
    items.sort(key=lambda t: t[0])
    lw_s = 1.8 if mode == "zeolite" else 1.6
    for dz, kind, n in items:
        if kind == "s":
            (x0, y0), (x1, y1) = segs[n]
            ax.plot([x0, x1], [y0, y1], color=shade(col[n], dz), lw=lw_s * (0.6 + 0.6 * f(dz)), solid_capstyle="round", zorder=1)
        else:
            s_ = sym[idx[n]]
            if mode == "mof" and s_ not in METAL: continue
            r = RAD.get(s_, 0.75 if s_ in T else 0.9) * (0.55 if mode == "zeolite" else 1.0)
            ax.add_patch(plt.Circle(p[n, :2], r * (0.75 + 0.35 * f(dz)), facecolor=shade(COL.get(s_, "#888"), dz),
                                    edgecolor=shade("#222222", dz), lw=0.3, zorder=1))
    ax.set_xlim(-hw, hw); ax.set_ylim(-hw, hw); ax.set_aspect("equal"); ax.axis("off")
    uvw = "".join(str(v) if v >= 0 else "\u0305" + str(-v) for v in view["uvw"])
    els = sorted(set(sym), key=lambda e: (e not in T and e not in METAL, e))
    ax.set_title(f"{title}  ·  view along [{uvw}]", fontsize=10, color="#333", y=-0.06)
    hand = [plt.Line2D([], [], marker="o", ls="", ms=6, mfc=COL.get(e, "#888"), mec="#222", mew=0.4, label=e) for e in els if e != "C" or mode == "mof"]
    ax.legend(handles=hand, loc="upper right", frameon=True, fontsize=7, ncol=len(hand), handletextpad=0.1, columnspacing=0.6, borderpad=0.3)
    fig.savefig(out, bbox_inches="tight", pad_inches=0.05, facecolor="white"); plt.close(fig)


if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    cif, out, title = sys.argv[1:4]
    mode = sys.argv[4] if len(sys.argv) > 4 else "zeolite"
    atoms = load_clean(cif, mode)
    big = max(atoms.cell.lengths())
    hw = 21.0 if mode == "zeolite" else max(20.0, 0.55 * big)
    views = choose_view(atoms, hw)
    if len(sys.argv) > 5:
        want = [int(c) for c in sys.argv[5]]
        views = [v for v in views if v["uvw"] == want] + [v for v in views if v["uvw"] != want]
    json.dump(views, open(out.replace(".png", "_views.json"), "w"), indent=1)
    print(title, atoms.get_chemical_formula(), "| top views:", [(v["uvw"], v["free_diameter"]) for v in views[:3]])
    draw(atoms, views[0], out, title, mode, hw)
