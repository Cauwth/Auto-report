"""
GPSite binding site visualization: B-factor gradient on structure.
"""
import os
import pymol2
from Bio.PDB import PDBParser
from Bio.PDB.PDBIO import PDBIO
from config import (
    RENDER_WIDTH, RENDER_HEIGHT, RENDER_DPI,
    GPSITE_SPECTRUM, VIEW_DIRECTIONS,
)


def render_gpsite_binding(pdb_path: str, per_residue: list, top_bindings: list,
                           out_dir: str) -> list:
    """
    For each top binding type, write scores to B-factor and render gradient.
    Returns list of output paths.
    """
    os.makedirs(out_dir, exist_ok=True)
    outputs = []

    parser = PDBParser(QUIET=True)

    for binding_type, score in top_bindings:
        func_label = f"{binding_type}_binding"

        # Reload fresh structure for each binding type
        structure = parser.get_structure("target", pdb_path)

        # Write scores to B-factors (0-100 range)
        i = 0
        for model in structure:
            for chain in model:
                for res in chain:
                    if res.id[0] != " ":
                        continue
                    if i < len(per_residue):
                        val = per_residue[i].get(binding_type, 0) * 100
                    else:
                        val = 0
                    for atom in res:
                        atom.bfactor = val
                    i += 1

        # Save modified structure to temp PDB so PyMOL can read the B-factors
        temp_pdb = os.path.join(out_dir, f"_temp_{func_label}.pdb")
        io = PDBIO()
        io.set_structure(structure)
        io.save(temp_pdb)

        # Render with PyMOL
        with pymol2.PyMOL() as pymol:
            cmd = pymol.cmd
            cmd.set("depth_cue", 0)
            cmd.set("ray_trace_mode", 0)
            cmd.set("antialias", 2)
            cmd.set("ray_opaque_background", 1)
            cmd.bg_color("white")

            obj = "target"
            cmd.load(temp_pdb, obj)  # Load temp PDB with modified B-factors
            cmd.hide("everything", obj)
            cmd.show("cartoon", obj)

            # B-factor discrete color mapping (layered: later overrides earlier)
            cmd.color("gray90",   f"{obj}")
            cmd.color("lightpink", f"{obj} and b > 25")
            cmd.color("salmon",   f"{obj} and b > 50")
            cmd.color("red",      f"{obj} and b > 75")

            # Front and back views (no label — binding type is shown in report caption)
            for direction in ["front", "back"]:
                turns = VIEW_DIRECTIONS[direction]
                cmd.orient()
                cmd.zoom("all", buffer=-2, complete=1)
                for t in turns:
                    cmd.do(t)
                path = os.path.join(out_dir, f"gpsite_{func_label}_{direction}.png")
                cmd.png(path, width=RENDER_WIDTH, height=RENDER_HEIGHT, dpi=RENDER_DPI, ray=0)
                outputs.append(path)
                print(f"  [gpsite] {binding_type} {direction} → {path}")

        # Clean up temp PDB
        if os.path.exists(temp_pdb):
            os.remove(temp_pdb)

    return outputs


def render_gpsite_tsne(pdb_path: str, per_residue: list, binding_types: list,
                        out_dir: str) -> list:
    """
    Generate t-SNE plots for GPSite binding predictions.
    """
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from sklearn.manifold import TSNE
    from matplotlib.colors import LinearSegmentedColormap

    os.makedirs(out_dir, exist_ok=True)
    outputs = []

    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("target", pdb_path)

    coords = []
    for residue in structure.get_residues():
        if "CA" in residue:
            coords.append(residue["CA"].get_coord())

    if len(coords) < 5:
        print("[WARN] Too few Cα atoms for t-SNE")
        return []

    coords = np.array(coords)
    tsne = TSNE(n_components=2, perplexity=30, random_state=42)
    coords_2d = tsne.fit_transform(coords)

    for binding_type in binding_types:
        scores = [r.get(binding_type, 0) for r in per_residue]
        if len(scores) != len(coords):
            continue

        cmap = LinearSegmentedColormap.from_list("gray_red", ["gray", "lightcoral", "red"], N=256)

        plt.figure(figsize=(6, 5))
        sc = plt.scatter(
            coords_2d[:, 0], coords_2d[:, 1],
            c=scores, cmap=cmap, s=35,
            edgecolors='k', linewidths=0.3,
            vmin=0, vmax=1,
        )
        plt.colorbar(sc, label=f"{binding_type} binding score")
        plt.axis('off')
        plt.tight_layout()

        path = os.path.join(out_dir, f"gpsite_{binding_type}_tsne.png")
        plt.savefig(path, dpi=300)
        plt.close()
        outputs.append(path)
        print(f"  [gpsite-tsne] {binding_type} → {path}")

    return outputs
