"""Real orbital isosurface thumbnails for Figure 5 (EuF and NdF windows).

Evaluates the large-component Kramers-pair spinor orbitals stored in the
DIRAC checkpoints on a Cartesian grid (using the checkpoint basis conventions
of work/m178_iao/iao_lib.py and raw_overlap.py), extracts +/- isosurfaces at
|psi| = 0.05 a.u. with marching cubes, and renders shaded RGBA orbitall
icons (+ phase blue, - phase orange; Okabe-Ito palette).

Orbital mapping used for Fig. 5 (verified against the published labels):
  EuF (Fig. 5a, SCF pairs 33-40):
    work/m190_iao/data/euf_12pair_gas1e_EuF.h5 (X2C, dyall.v2z),
    checkpoint orbital columns 33-40 (1-based).
    Mulliken dominant shells: 33-38 Eu:f, 39 Eu:d, 40 Eu:s.
  NdF (Fig. 5b, window pairs 1-11 = SCF orbitals 19-24,35,36,37,25,26):
    work/m164/data/ndf_8p_om9b.h5 (2c SO-ECP, def2-TZVP; same SCF energy,
    basis and overlap matrix as the 11-pair checkpoint), checkpoint orbital
    columns [19,20,21,22,23,24,35,36,37,25,26] (1-based).
    Dominant shells: f,f,f,f,f,s,p,p,f,d,d
    (matches work/m139/ndf14/ndf_ref11_shells.json and Fig. 5 data).
    The active columns of om9_11from8p_NdF_so_ecp.h5 were checked and do not
    follow this mapping (column 22 is the pure g virtual in that file).

Outputs (in fig5_orbitals/):
  EuF_33.png ... EuF_40.png, NdF_1.png ... NdF_11.png  (RGB icons on white)
  orbitals_metadata.json  (orbitals, isovalue, norm checks, shell weights)
  orbitals_montage.png    (preview sheet)
"""

import json
import math
import sys
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from skimage.measure import marching_cubes

import figstyle_jctc as fs

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "work" / "m178_iao"))

import iao_lib as base  # noqa: E402
from raw_overlap import COMPONENTS  # noqa: E402

OUT_DIR = HERE / "fig5_orbitals"

ISO = 0.05  # |psi| isovalue in a.u.
BOHR_PER_ANGSTROM = 1.8897259886
COARSE_H = 0.5
COARSE_BOX = (-11.0, 11.0, -11.0, 11.0, -11.0, 11.0)  # bohr, x/y/z ranges
FINE_MARGIN = 2.0   # bohr added around the coarse isosurface extent
FINE_STEP_MAX = 96  # max grid points along the longest axis
CANVAS_SUPERSAMPLE = 720
CANVAS_FINAL = 360

# View: camera near the equatorial plane of the molecular z axis so the
# molecular axis projects vertically on screen.
VIEW_AZIMUTH_DEG = 32.0
VIEW_ELEVATION_DEG = 15.0
FIT_FRACTION = 0.86

COLOR_POS = np.array([0x00, 0x72, 0xB2], dtype=float) / 255.0  # Okabe-Ito blue
COLOR_NEG = np.array([0xE6, 0x9F, 0x00], dtype=float) / 255.0  # Okabe-Ito orange

# Checkpoint orbital column (1-based) for each Fig. 5 node label.
ORBITAL_SPECS = [
    {
        "system": "EuF",
        "checkpoint": ROOT / "work" / "m190_iao" / "data" / "euf_12pair_gas1e_EuF.h5",
        "shells": {str(p): "Eu:f" for p in range(33, 39)} | {"39": "Eu:d", "40": "Eu:s"},
        "columns": {str(p): p for p in range(33, 41)},
    },
    {
        "system": "NdF",
        "checkpoint": ROOT / "work" / "m164" / "data" / "ndf_8p_om9b.h5",
        "shells": {
            "1": "Nd:f", "2": "Nd:f", "3": "Nd:f", "4": "Nd:f", "5": "Nd:f",
            "6": "Nd:s", "7": "Nd:p", "8": "Nd:p", "9": "Nd:f",
            "10": "Nd:d", "11": "Nd:d",
        },
        "columns": {
            "1": 19, "2": 20, "3": 21, "4": 22, "5": 23, "6": 24,
            "7": 35, "8": 36, "9": 37, "10": 25, "11": 26,
        },
    },
]


def build_raw_aos(checkpoint):
    """Raw Cartesian AOs in aobasis order: center, l, component, terms."""
    shells = base.build_raw_shells(checkpoint)
    aos = []
    for shell in shells:
        center = np.asarray(shell["center"], dtype=float)
        terms = list(zip(np.asarray(shell["exponents"], dtype=float),
                         np.asarray(shell["coefficients"], dtype=float)))
        for component in COMPONENTS[shell["l"]]:
            aos.append((center, component, terms))
    return aos


def raw_coefficients(checkpoint, permutation, so_column):
    """SO-basis orbital column -> raw Cartesian AO coefficients."""
    coeff = np.zeros(checkpoint["n_basis"])
    coeff[np.argsort(permutation)] = checkpoint["C"][:, so_column]
    return coeff


def eval_psi(coeff, aos, x, y, z, active=None):
    """Evaluate the orbital on flat coordinate arrays (bohr coordinates)."""
    if active is None:
        active = np.nonzero(np.abs(coeff) > 1e-12)[0]
    out = np.zeros_like(x, dtype=float)
    for idx in active:
        center, component, terms = aos[idx]
        dx = x - center[0]
        dy = y - center[1]
        dz = z - center[2]
        r2 = dx * dx + dy * dy + dz * dz
        poly = np.ones_like(x)
        if component[0]:
            poly *= dx ** component[0]
        if component[1]:
            poly *= dy ** component[1]
        if component[2]:
            poly *= dz ** component[2]
        rad = np.zeros_like(x)
        for alpha, c in terms:
            rad += c * np.exp(-alpha * r2)
        out += coeff[idx] * poly * rad
    return out


def eval_gradient(coeff, aos, pts, active=None):
    """Analytic Cartesian gradient of the orbital at points (n, 3) in bohr."""
    if active is None:
        active = np.nonzero(np.abs(coeff) > 1e-12)[0]
    x, y, z = pts[:, 0], pts[:, 1], pts[:, 2]
    gx = np.zeros(len(pts))
    gy = np.zeros(len(pts))
    gz = np.zeros(len(pts))
    for idx in active:
        center, component, terms = aos[idx]
        dx = x - center[0]
        dy = y - center[1]
        dz = z - center[2]
        r2 = dx * dx + dy * dy + dz * dz
        lx, ly, lz = component
        px = np.ones_like(x) if lx == 0 else dx ** lx
        py = np.ones_like(x) if ly == 0 else dy ** ly
        pz = np.ones_like(x) if lz == 0 else dz ** lz
        poly = px * py * pz
        dpx = 0.0 if lx == 0 else lx * (dx ** (lx - 1)) * py * pz
        dpy = 0.0 if ly == 0 else ly * px * (dy ** (ly - 1)) * pz
        dpz = 0.0 if lz == 0 else lz * px * py * (dz ** (lz - 1))
        rad = np.zeros_like(x)
        drad_factor = np.zeros_like(x)
        for alpha, c in terms:
            e = c * np.exp(-alpha * r2)
            rad += e
            drad_factor += -2.0 * alpha * e
        c0 = coeff[idx]
        gx += c0 * (dpx * rad + poly * drad_factor * dx)
        gy += c0 * (dpy * rad + poly * drad_factor * dy)
        gz += c0 * (dpz * rad + poly * drad_factor * dz)
    return np.column_stack([gx, gy, gz])


def view_basis():
    az = math.radians(VIEW_AZIMUTH_DEG)
    el = math.radians(VIEW_ELEVATION_DEG)
    v = np.array([math.cos(el) * math.cos(az),
                  math.cos(el) * math.sin(az),
                  math.sin(el)])
    up_world = np.array([0.0, 0.0, 1.0])
    forward = -v
    right = np.cross(forward, up_world)
    right /= np.linalg.norm(right)
    up = np.cross(right, forward)
    up /= np.linalg.norm(up)
    return v, right, up


def render_thumbnail(psi_grid, step, origin, coeff, aos, active, iso=ISO, size=CANVAS_FINAL):
    """Extract +/- isosurfaces and render a shaded RGBA thumbnail."""
    lobes = []
    for sign, color in ((1, COLOR_POS), (-1, COLOR_NEG)):
        vol = sign * psi_grid
        if vol.max() <= iso or vol.min() >= iso:
            continue
        verts, faces, _, _ = marching_cubes(
            vol, level=iso, spacing=(step, step, step), allow_degenerate=False)
        verts = verts + np.asarray(origin, dtype=float)
        # Outward normal: for +lobe (region psi>iso) it is -grad(psi);
        # for -lobe (region psi<-iso) it is +grad(psi).
        # With vol = sign*psi, outward = -grad(vol) = -sign*grad(psi).
        grad = eval_gradient(coeff, aos, verts, active=active)
        normals = -sign * grad
        norms = np.linalg.norm(normals, axis=1, keepdims=True)
        norms[norms < 1e-12] = 1.0
        normals = normals / norms
        lobes.append((verts, faces, normals, color))

    v_dir, right, up = view_basis()
    # Project all vertices to screen coordinates and find the bounding box.
    all_xy = []
    for verts, faces, normals, color in lobes:
        sx = verts @ right
        sy = verts @ up
        all_xy.append(np.column_stack([sx, sy]))
    all_xy = np.vstack(all_xy)
    xy_min = all_xy.min(axis=0)
    xy_max = all_xy.max(axis=0)
    mid = 0.5 * (xy_min + xy_max)
    span = max(xy_max[0] - xy_min[0], xy_max[1] - xy_min[1])
    scale = FIT_FRACTION * CANVAS_SUPERSAMPLE / span
    cx = cy = CANVAS_SUPERSAMPLE / 2.0

    light = np.array([-0.45, 0.60, 0.78])
    light /= np.linalg.norm(light)
    half = light + np.array([0.0, 0.0, 1.0])
    half /= np.linalg.norm(half)

    triangles = []
    for verts, faces, normals, color in lobes:
        sx = verts @ right
        sy = verts @ up
        depth = verts @ v_dir
        px = cx + (sx - mid[0]) * scale
        py = cy - (sy - mid[1]) * scale
        # View-space normal components: screen x, screen y, toward viewer.
        n_view = np.column_stack([
            normals @ right,
            normals @ up,
            normals @ v_dir,
        ])
        for tri in faces:
            i0, i1, i2 = tri
            d = depth[tri].mean()
            n = n_view[tri].mean(axis=0)
            nn = np.linalg.norm(n)
            if nn < 1e-12:
                continue
            n = n / nn
            ndotl = max(float(n @ light), 0.0)
            ndoth = max(float(n @ half), 0.0)
            intensity = 0.42 + 0.62 * ndotl
            spec = 0.16 * ndoth ** 18
            rgb = np.clip(color * intensity + spec, 0.0, 1.0)
            fill = (int(round(rgb[0] * 255)), int(round(rgb[1] * 255)),
                    int(round(rgb[2] * 255)), 255)
            triangles.append((d, (px[i0], py[i0]), (px[i1], py[i1]),
                              (px[i2], py[i2]), fill))

    triangles.sort(key=lambda item: item[0])  # far (small depth) first
    img = Image.new("RGB", (CANVAS_SUPERSAMPLE, CANVAS_SUPERSAMPLE),
                    (255, 255, 255))
    draw = ImageDraw.Draw(img)
    for _, p0, p1, p2, fill in triangles:
        draw.polygon([p0, p1, p2], fill=fill[:3])
    img = img.resize((size, size), Image.LANCZOS)
    return img


def generate():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    metadata = {
        "isovalue_au": ISO,
        "bohr_per_angstrom": BOHR_PER_ANGSTROM,
        "coarse_grid_step_bohr": COARSE_H,
        "fine_grid_max_points_per_axis": FINE_STEP_MAX,
        "fine_grid_margin_bohr": FINE_MARGIN,
        "view": {"azimuth_deg": VIEW_AZIMUTH_DEG,
                 "elevation_deg": VIEW_ELEVATION_DEG},
        "colors": {"positive": "#0072B2", "negative": "#E69F00"},
        "camera": "orthographic; z-axis vertical on screen",
        "orbitals": [],
    }

    for spec in ORBITAL_SPECS:
        checkpoint = base.read_checkpoint(spec["checkpoint"])
        labels, permutation, _, _ = base.so_permutation(checkpoint)
        families = base.family_indices(labels)
        aos = build_raw_aos(checkpoint)
        shells = base.build_raw_shells(checkpoint)
        for label, column in spec["columns"].items():
            coeff = raw_coefficients(checkpoint, permutation, column - 1)
            active = np.nonzero(np.abs(coeff) > 1e-12)[0]

            # Coarse pass to locate the isosurface.
            axes = [np.arange(lo, hi + 1e-9, COARSE_H)
                    for lo, hi in zip(COARSE_BOX[0::2], COARSE_BOX[1::2])]
            gx, gy, gz = np.meshgrid(*axes, indexing="ij")
            psi_coarse = eval_psi(coeff, aos, gx.ravel(), gy.ravel(),
                                  gz.ravel(), active).reshape(gx.shape)
            norm_coarse = float(np.sum(psi_coarse ** 2) * COARSE_H ** 3)
            mask = np.abs(psi_coarse) >= ISO
            if not mask.any():
                raise RuntimeError(f"no isosurface for {spec['system']} {label}")
            ext = []
            for axis_index, axis in enumerate(axes):
                sel = np.where(mask)[axis_index]
                ext.append((float(axis[sel.min()]), float(axis[sel.max()])))
            bounds = [(lo - FINE_MARGIN, hi + FINE_MARGIN) for lo, hi in ext]
            widths = [hi - lo for lo, hi in bounds]
            step = max(0.14, max(widths) / FINE_STEP_MAX)
            fine_axes = [np.arange(lo, hi + 1e-9, step) for lo, hi in bounds]
            fx, fy, fz = np.meshgrid(*fine_axes, indexing="ij")
            origin = np.array([ax[0] for ax in fine_axes])
            psi = eval_psi(coeff, aos, fx.ravel(), fy.ravel(), fz.ravel(),
                           active).reshape(fx.shape)
            norm_fine = float(np.sum(psi ** 2) * step ** 3)
            # Ensure the surface is closed inside the fine box.
            edge_max = max(np.abs(psi[0]).max(), np.abs(psi[-1]).max(),
                           np.abs(psi[:, 0]).max(), np.abs(psi[:, -1]).max(),
                           np.abs(psi[:, :, 0]).max(), np.abs(psi[:, :, -1]).max())
            if edge_max >= ISO:
                raise RuntimeError(
                    f"isosurface touches fine box edge for {spec['system']} {label}")

            img = render_thumbnail(psi, step, origin, coeff, aos, active)
            stem = f"{spec['system']}_{label}"
            png_path = OUT_DIR / f"{stem}.png"
            img.save(png_path)

            mulliken = base.mulliken_family_weights(
                checkpoint["C"][:, column - 1], checkpoint["S"], families)
            top = sorted(mulliken.items(), key=lambda kv: -kv[1])[:4]
            expected = spec["shells"][label]
            dominant_letter = expected.split(":")[1]
            weight = float(mulliken.get(expected, 0.0))
            record = {
                "file": png_path.name,
                "system": spec["system"],
                "label": label,
                "shell_label": expected,
                "checkpoint": str(spec["checkpoint"].relative_to(ROOT)),
                "orbital_column_1based": int(column),
                "checkpoint_scf_energy_hartree": float(checkpoint["energy"]),
                "max_abs_psi": float(np.abs(psi).max()),
                "norm_integral_coarse_box": round(norm_coarse, 4),
                "norm_integral_fine_box": round(norm_fine, 4),
                "mulliken_family": {k: round(v, 4) for k, v in top},
                "dominant_shell_expected": expected,
                "dominant_shell_weight": round(weight, 4),
                "fine_grid": [int(n) for n in psi.shape],
                "fine_step_bohr": round(step, 4),
                "isovalue": ISO,
            }
            metadata["orbitals"].append(record)
            print(f"{stem:8s} {spec['system']} pair {label:>2s} "
                  f"({expected}) col {column:3d}  max|psi|={record['max_abs_psi']:.3f}  "
                  f"norm={norm_fine:.3f}  dominant weight={weight:.3f}  "
                  f"shells={ {k: round(v,3) for k,v in top} }")

    (OUT_DIR / "orbitals_metadata.json").write_text(
        json.dumps(metadata, indent=2), encoding="utf-8")

    # Montage preview.
    n_max = max(len(spec["columns"]) for spec in ORBITAL_SPECS)
    cols = 8
    rows = 3
    cell = CANVAS_FINAL // 2
    sheet = Image.new("RGBA", (cols * cell, rows * cell), (255, 255, 255, 255))
    index = 0
    for spec in ORBITAL_SPECS:
        for label in spec["columns"]:
            stem = f"{spec['system']}_{label}"
            path = OUT_DIR / f"{stem}.png"
            if not path.exists():
                continue
            icon = Image.open(path).convert("RGBA").resize((cell, cell),
                                                            Image.LANCZOS)
            r, c = divmod(index, cols)
            if r >= rows:
                break
            sheet.alpha_composite(icon, (c * cell, r * cell))
            index += 1
    sheet.convert("RGB").save(OUT_DIR / "orbitals_montage.png")
    print("wrote", OUT_DIR)


def main():
    generate()


if __name__ == "__main__":
    main()
