import os
import glob
import pymol2
import numpy as np
import matplotlib.pyplot as plt
from sklearn.manifold import TSNE
from Bio.PDB import PDBParser
from Bio.PDB.PDBIO import PDBIO
from matplotlib.colors import LinearSegmentedColormap
import pandas as pd


def render_gpsite_gradient(prefix):
    in_dir = f"data/{prefix}/004GPSite"
    out_dir = f"output/{prefix}/004GPSite"
    os.makedirs(out_dir, exist_ok=True)

    pdb_files = sorted(glob.glob(os.path.join(in_dir, f"{prefix}_*.pdb")))
    if not pdb_files:
        raise FileNotFoundError(f"No GPSite PDBs found in {in_dir}")

    directions = {
        "front": [],
        "back": ["turn y, 180"],
        "left": ["turn y, -90"],
        "right": ["turn y, 90"],
        "top": ["turn x, -90"],
        "bottom": ["turn x, 90"],
    }

    for pdb_file in pdb_files:
        label = os.path.splitext(os.path.basename(pdb_file))[0].replace(f"{prefix}_", "")
        base = os.path.splitext(os.path.basename(pdb_file))[0]

        with pymol2.PyMOL() as pymol:
            cmd = pymol.cmd
            cmd.reinitialize()

            cmd.set("depth_cue", 0)
            cmd.set("ray_trace_mode", 0)
            cmd.set("antialias", 2)
            cmd.set("ray_opaque_background", 1)
            cmd.bg_color("white")

            obj = "target"
            cmd.load(pdb_file, obj)
            cmd.hide("everything", obj)
            cmd.show("cartoon", obj)

            # B因子渐变配色
            cmd.color("gray90", f"{obj} and b < 25")
            cmd.color("lightpink", f"{obj} and b > 25 and b < 50")
            cmd.color("salmon", f"{obj} and b > 50 and b < 75")
            cmd.color("red", f"{obj} and b > 75")

            # 加入标签
            cmd.pseudoatom("lbl", pos=[0, 0, 0], label=label)
            cmd.set("label_color", "black", "lbl")
            cmd.set("label_size", 20, "lbl")
            cmd.set("label_shadow_mode", 2, "lbl")
            cmd.set("label_relative_mode", 1, "lbl")
            cmd.set("label_screen_point", [-0.7, 0.7, 0])

            # cmd.orient()
            # cmd.zoom("all", buffer=10, complete=1)

            for direction, turns in directions.items():
                cmd.orient()
                cmd.zoom("all", buffer=-10, complete=1)
                for t in turns:
                    cmd.do(t)
                path = os.path.join(out_dir, f"{base}_{direction}.png")
                cmd.png(path, width=1200, height=1200, dpi=300, ray=0)
                print(f"[OK] {direction} → {path}")

            out_path = os.path.join(out_dir, f"{base}.pse")
            cmd.save(out_path)


def draw_tsne_bfactor(pdb_path, out_dir):
    os.makedirs(out_dir, exist_ok=True)

    parser = PDBParser(QUIET=True)
    structure_id = os.path.basename(pdb_path).replace(".pdb", "")
    structure = parser.get_structure(structure_id, pdb_path)

    ligand_name = structure_id.split("_")[-1]

    coords = []
    b_factors = []
    for residue in structure.get_residues():
        if "CA" in residue:
            ca_atom = residue["CA"]
            coords.append(ca_atom.get_coord())
            b_factors.append(ca_atom.get_bfactor())

    if len(coords) < 5:
        print(f"[WARN] Too few Cα atoms in {pdb_path}, skipping.")
        return

    coords = np.array(coords)
    b_factors = np.array(b_factors)

    # t-SNE 降维
    tsne = TSNE(n_components=2, perplexity=30, random_state=42)
    coords_2d = tsne.fit_transform(coords)

    # 自定义灰→红 colormap
    cmap = LinearSegmentedColormap.from_list("gray_red", ["gray", "lightcoral", "red"], N=256)

    # 绘图
    plt.figure(figsize=(6, 5))
    sc = plt.scatter(
        coords_2d[:, 0],
        coords_2d[:, 1],
        c=b_factors,
        cmap=cmap,
        s=35,
        edgecolors='k',
        linewidths=0.3,
        vmin=0,  # 统一颜色轴下限
        vmax=100  # 统一颜色轴上限
    )
    plt.colorbar(sc, label=f"{ligand_name} binding score")
    plt.axis('off')
    plt.tight_layout()

    out_path = os.path.join(out_dir, f"{structure_id}_tsne.png")
    plt.savefig(out_path, dpi=300)
    plt.close()
    print(f"[OK] Saved → {out_path}")

def run_tsne_for_prefix(prefix):
    pdb_dir = f"data/{prefix}/004GPSite"
    out_dir = f"output/{prefix}/004GPSite_tsne"

    if not os.path.exists(pdb_dir):
        print(f"[ERROR] PDB folder not found: {pdb_dir}")
        return

    for fname in os.listdir(pdb_dir):
        if fname.endswith(".pdb"):
            pdb_path = os.path.join(pdb_dir, fname)
            draw_tsne_bfactor(pdb_path, out_dir)


def render_gpsite_multi_binding_gradients(prefix):
    in_dir = f"data/{prefix}/004GPSite"
    out_dir = f"output/{prefix}/004GPSite"
    os.makedirs(out_dir, exist_ok=True)

    pdb_path = os.path.join(in_dir, f"{prefix}.pdb")
    txt_path = os.path.join(in_dir, f"{prefix}.txt")
    if not os.path.exists(pdb_path) or not os.path.exists(txt_path):
        raise FileNotFoundError("Missing PDB or TXT file")

    # 读取功能打分数据
    df = pd.read_csv(txt_path, sep="\t")
    df = df.drop(columns=["No.", "AA"])  # 仅保留功能列

    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("target", pdb_path)

    directions = {
        "front": [],
        "back": ["turn y, 180"],
        "left": ["turn y, -90"],
        "right": ["turn y, 90"],
        "top": ["turn x, -90"],
        "bottom": ["turn x, 90"],
    }

    for func in df.columns:
        scores = df[func].values
        if len(scores) != len([res for res in structure.get_residues() if res.id[0] == " "]):
            raise ValueError(f"Residue count mismatch for {func}")

        # 修改每个残基的 B 因子
        i = 0
        for model in structure:
            for chain in model:
                for res in chain:
                    if res.id[0] != " ":  # 跳过HETATM或插入残基
                        continue
                    for atom in res:
                        atom.bfactor = scores[i] * 100  # 归一化处理
                    i += 1

        # 写入新的临时PDB文件
        temp_pdb = os.path.join(out_dir, f"{prefix}_{func}.pdb")
        io = PDBIO()
        io.set_structure(structure)
        io.save(temp_pdb)

        # 渲染该功能打分的结构图
        base = f"{prefix}_{func}"
        with pymol2.PyMOL() as pymol:
            cmd = pymol.cmd
            cmd.reinitialize()
            cmd.set("depth_cue", 0)
            cmd.set("ray_trace_mode", 0)
            cmd.set("antialias", 2)
            cmd.set("ray_opaque_background", 1)
            cmd.bg_color("white")

            obj = "target"
            cmd.load(temp_pdb, obj)
            cmd.hide("everything", obj)
            cmd.show("cartoon", obj)

            cmd.spectrum("b", "gray90 lightpink salmon red", obj)

            cmd.pseudoatom("lbl", pos=[0, 0, 0], label=func)
            cmd.set("label_color", "black", "lbl")
            cmd.set("label_size", 20, "lbl")
            cmd.set("label_shadow_mode", 2, "lbl")
            cmd.set("label_relative_mode", 1, "lbl")
            cmd.set("label_screen_point", [-0.7, 0.7, 0])

            for direction, turns in directions.items():
                cmd.orient()
                cmd.zoom("all", buffer=-10, complete=1)
                for t in turns:
                    cmd.do(t)
                path = os.path.join(out_dir, f"{base}_{direction}.png")
                cmd.png(path, width=1200, height=1200, dpi=300, ray=0)
                print(f"[OK] {func} - {direction} → {path}")

            out_path = os.path.join(out_dir, f"{base}.pse")
            cmd.save(out_path)


def draw_tsne_from_txt(prefix):
    from Bio.PDB import PDBParser, PDBIO
    pdb_path = f"data/{prefix}/004GPSite/{prefix}.pdb"
    txt_path = f"data/{prefix}/004GPSite/{prefix}.txt"
    out_dir = f"output/{prefix}/004GPSite_tsne"
    os.makedirs(out_dir, exist_ok=True)

    if not os.path.exists(pdb_path) or not os.path.exists(txt_path):
        print(f"[ERROR] Missing PDB or TXT file for prefix: {prefix}")
        return

    # 读取 binding score 表格
    df = pd.read_csv(txt_path, sep="\t")
    df = df.drop(columns=["No.", "AA"])

    parser = PDBParser(QUIET=True)
    structure = parser.get_structure(prefix, pdb_path)

    # 遍历每一列功能打分
    for func in df.columns:
        scores = df[func].values
        if len(scores) != len([res for res in structure.get_residues() if res.id[0] == " "]):
            print(f"[WARN] Skipping {func}: Residue count mismatch.")
            continue

        # 写入每个 Cα 的 bfactor
        i = 0
        for model in structure:
            for chain in model:
                for res in chain:
                    if res.id[0] != " ":
                        continue
                    for atom in res:
                        atom.bfactor = scores[i] * 100  # 归一化到 0-100
                    i += 1

        # 收集 Cα 坐标和 bfactor
        coords = []
        b_factors = []
        for residue in structure.get_residues():
            if "CA" in residue:
                ca_atom = residue["CA"]
                coords.append(ca_atom.get_coord())
                b_factors.append(ca_atom.get_bfactor())

        if len(coords) < 5:
            print(f"[WARN] Too few Cα atoms for {func}, skipping.")
            continue

        coords = np.array(coords)
        b_factors = np.array(b_factors)

        # t-SNE 降维
        tsne = TSNE(n_components=2, perplexity=30, random_state=42)
        coords_2d = tsne.fit_transform(coords)

        # 自定义颜色映射
        cmap = LinearSegmentedColormap.from_list("gray_red", ["gray", "lightcoral", "red"], N=256)

        # 绘图
        plt.figure(figsize=(6, 5))
        sc = plt.scatter(
            coords_2d[:, 0],
            coords_2d[:, 1],
            c=b_factors,
            cmap=cmap,
            s=35,
            edgecolors='k',
            linewidths=0.3,
            vmin=0,
            vmax=100
        )
        plt.colorbar(sc, label=f"{func} binding score")
        plt.axis('off')
        plt.tight_layout()

        out_path = os.path.join(out_dir, f"{prefix}_{func}_tsne.png")
        plt.savefig(out_path, dpi=300)
        plt.close()
        print(f"[OK] Saved → {out_path}")
