import os
import glob
import pymol2


def visualize_global_docking(prefix):
    """
    全局对接渲染 —— 以蛋白全貌为主视角，聚焦小分子但保持其朝向不变，
    并渲染前后两张视图，标签放在小分子旁。
    """
    in_dir = f"data/{prefix}/003docking/global_docking"
    out_dir = f"output/{prefix}/003docking/global_docking"
    os.makedirs(out_dir, exist_ok=True)

    # 查找 docking 文件
    files = glob.glob(os.path.join(in_dir, f"{prefix}-*.pdb")) \
            or glob.glob(os.path.join(in_dir, f"{prefix}-*.cif"))
    if not files:
        raise FileNotFoundError(f"No docking file in {in_dir}")
    dock_file = files[0]
    base = os.path.splitext(os.path.basename(dock_file))[0]
    ligand_label = base.split("-", 1)[1]

    with pymol2.PyMOL() as pymol:
        cmd = pymol.cmd

        # 全局设置
        cmd.set("depth_cue", 0)
        cmd.set("ray_trace_mode", 1)
        cmd.set("antialias", 2)
        cmd.bg_color("white")
        cmd.set("ray_opaque_background", 1)  # 确保背景完全不透明

        # 加载复合体
        cmd.load(dock_file, "complex")
        cmd.hide("everything", "complex")

        # 定义选择
        sel_prot = "complex and polymer"
        sel_lig = "complex and not polymer"

        # 蛋白：cartoon + 绿色
        cmd.show("cartoon", sel_prot)
        cmd.color("green", sel_prot)

        # 小分子：sticks + 元素配色
        cmd.show("sticks", sel_lig)

        # 修正元素着色顺序，确保特异性覆盖
        cmd.color("yellow", sel_lig)  # 默认颜色
        # cmd.color("gray70", f"({sel_lig}) and elem C")
        cmd.color("red", f"({sel_lig}) and elem O")
        cmd.color("blue", f"({sel_lig}) and elem N")
        cmd.color("yellow", f"({sel_lig}) and elem S")

        # 计算小分子质心与尺寸，用于后续 zoom 和标签定位
        model = cmd.get_model(sel_lig)
        coords = [atom.coord for atom in model.atom]

        # 使用与参考代码相同的标签位置计算方法
        if coords:
            xs, ys, zs = zip(*coords)
            cx, cy, cz = sum(xs) / len(xs), sum(ys) / len(ys), sum(zs) / len(zs)
            size = max(max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs))
            lx, ly, lz = cx + size, cy, cz
        else:
            cx = cy = cz = 0.0
            size = 20.0  # 默认缓冲
            lx, ly, lz = cx + size, cy, cz

        # —— 聚焦 ligand 朝向不变 + 显示蛋白全貌 —— #
        cmd.center(sel_lig)
        cmd.orient(sel_lig)
        cmd.turn('x', 110)

        # 优化 zoom 参数，消除黑边
        cmd.zoom("all", buffer=size * -0.7, complete=1)  # 使用正值确保足够的边距

        # 添加黄色标签
        lbl = "lig_lbl"
        cmd.pseudoatom(lbl, pos=[lx, ly, lz], label=ligand_label)
        cmd.set("label_color", "yellow", lbl)
        cmd.set("label_size", 24, lbl)
        cmd.set("label_shadow_mode", 3, lbl)
        cmd.set("label_position", (2, 2, 2), lbl)

        # —— 输出正面视图 —— #
        front_png = os.path.join(out_dir, f"{base}_front.png")
        cmd.png(front_png, width=1200, height=1200, dpi=300, ray=1)  # 指定尺寸避免黑边
        print(f"[OK] front view → {front_png}")

        # —— 输出背面视图 —— #
        cmd.turn("y", 180)
        back_png = os.path.join(out_dir, f"{base}_back.png")
        cmd.png(back_png, width=1200, height=1200, dpi=300, ray=1)  # 指定尺寸避免黑边
        print(f"[OK] back view → {back_png}")

        # 保存会话
        pse = os.path.join(out_dir, f"{base}.pse")
        cmd.save(pse)
        print(f"[OK] session saved → {pse}")