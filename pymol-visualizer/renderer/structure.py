import pymol2
import os

def render_models_from_folder(pdb_dict, out_dir):
    os.makedirs(out_dir, exist_ok=True)

    label_names = {
        "af3": "AlphaFold3",
        "chai1": "Chai1",
        "afdb": "AlphaFold-DB",
        "esmfold": "ESMFold"
    }

    for label, path in pdb_dict.items():
        with pymol2.PyMOL() as pymol:
            cmd = pymol.cmd
            # 基础渲染设置
            cmd.set("depth_cue", 0)
            cmd.set("ray_trace_mode", 1)
            cmd.set("antialias", 2)
            cmd.bg_color("white")
            cmd.set("ray_opaque_background", 1)  # 确保背景完全不透明

            obj = label
            cmd.load(path, obj)
            cmd.hide("everything", obj)
            cmd.show("cartoon", obj)

            # 如果是 esmfold，将 B 因子从 0–1 缩放至 0–100
            if label == "esmfold":
                cmd.alter(obj, "b = b * 100")

            # 使用 coloraf 样式进行 pLDDT 四段颜色映射
            cmd.color("blue",   f"{obj} and b > 90")
            cmd.color("cyan",   f"{obj} and b < 90 and b > 70")
            cmd.color("yellow", f"{obj} and b < 70 and b > 50")
            cmd.color("orange", f"{obj} and b < 50")

            # 在左上角添加结构标签
            label_text = label_names.get(label, label)
            cmd.pseudoatom("lbl", pos=[0,0,0], label=label_text)
            cmd.set("label_color", "black")
            cmd.set("label_size", 20)
            cmd.set("label_shadow_mode", 2)
            cmd.set("label_relative_mode", 1)
            cmd.set("label_screen_point", [-0.7, 0.7, 0])

            cmd.orient()
            cmd.zoom("all", buffer=-2, complete=1)

            # 输出 PNG 和 PSE
            out_path = os.path.join(out_dir, label)
            cmd.png(out_path + ".png", width=1200, height=1200, dpi=300, ray=1)
            cmd.save(out_path + ".pse")
