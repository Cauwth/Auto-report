# 文件：renderer/alignment.py
import os
import csv
import pymol2

def list_structures(dir_path):
    """列出目录中所有 .pdb 和 .cif 文件的完整路径"""
    exts = (".pdb", ".cif")
    return [
        os.path.join(dir_path, f)
        for f in os.listdir(dir_path)
        if f.lower().endswith(exts)
    ]

def align_structures(prefix, pdb_files):
    """
    对每个预测结构与 TM-align 目录下的每个目标结构进行比对，
    渲染带有标签和颜色示例的 PNG & PSE，并将所有结果写入同一个 CSV。
    """
    tm_dir = f"data/{prefix}/002TM-align"
    out_dir = f"output/{prefix}/002TM-align"
    os.makedirs(out_dir, exist_ok=True)

    target_structs = list_structures(tm_dir)
    csv_path = os.path.join(out_dir, "alignment_results.csv")

    # 一次性打开 CSV，写入表头
    with open(csv_path, 'w', newline='') as csvfile, pymol2.PyMOL() as pymol:
        writer = csv.writer(csvfile)
        writer.writerow(["pred", "target", "RMSD", "png", "pse"])
        cmd = pymol.cmd
        idx = 0

        for pred_label, pred_path in pdb_files.items():
            pred_name = os.path.splitext(os.path.basename(pred_path))[0]
            for tgt_path in target_structs:
                tgt_name = os.path.splitext(os.path.basename(tgt_path))[0]

                # 重置 PyMOL 会话
                cmd.reinitialize()
                cmd.load(pred_path, "pred")
                cmd.load(tgt_path,  "tgt")

                # 执行比对，兼容不同返回格式
                try:
                    result = cmd.align("tgt", "pred")
                    rmsd = result[0] if hasattr(result, "__len__") else result
                except Exception as e:
                    print(f"[WARN] 比对失败：{pred_name} vs {tgt_name} → {e}")
                    continue

                # 渲染
                cmd.set("depth_cue", 0)
                cmd.set("ray_trace_mode", 1)
                cmd.set("antialias", 2)
                cmd.bg_color("white")
                cmd.set("ray_opaque_background", 1)  # 确保背景完全不透明

                # 左上角主标签：只显示 RMSD
                lbl = f"lbl{idx}"
                cmd.pseudoatom(lbl, pos=[0,0,0], label=f"RMSD={rmsd:.2f}")
                cmd.set("label_color", "black", lbl)
                cmd.set("label_size", 20, lbl)
                cmd.set("label_shadow_mode", 2, lbl)
                cmd.set("label_relative_mode", 1, lbl)
                cmd.set("label_screen_point", [-0.7, 0.9, 0], lbl)

                # 左上角下方：结构名称颜色图例
                leg1 = f"leg1_{idx}"
                cmd.pseudoatom(leg1, pos=[0,0,0], label=pred_name)
                cmd.set("label_color", "blue", leg1)
                cmd.set("label_size", 16, leg1)
                cmd.set("label_relative_mode", 1, leg1)
                cmd.set("label_screen_point", [-0.7, 0.8, 0], leg1)

                leg2 = f"leg2_{idx}"
                cmd.pseudoatom(leg2, pos=[0,0,0], label=tgt_name)
                cmd.set("label_color", "red", leg2)
                cmd.set("label_size", 16, leg2)
                cmd.set("label_relative_mode", 1, leg2)
                cmd.set("label_screen_point", [-0.7, 0.7, 0], leg2)

                cmd.orient()
                cmd.zoom("all", buffer=-2, complete=1)

                # 导出
                base = os.path.join(out_dir, f"{pred_name}_vs_{tgt_name}")
                png_path = base + ".png"
                pse_path = base + ".pse"
                cmd.png(png_path, width=1200, height=1200, dpi=300, ray=1)
                cmd.save(pse_path)

                # 写入同一个 CSV
                writer.writerow([pred_name, tgt_name, f"{rmsd:.3f}", png_path, pse_path])
                print(f"[OK] {pred_name} vs {tgt_name} → RMSD={rmsd:.3f}")

                idx += 1
