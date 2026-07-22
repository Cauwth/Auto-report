import os

# 项目结构定义
project_structure = {
    "pymol-visualizer": {
        "main.py": "# 项目入口，命令行调度\n",
        "README.md": "# pymol-visualizer\n\nPyMOL 可视化平台的结构与使用说明。",
        "requirements.txt": "pymol-open-source==3.0.0\nnumpy\npandas\n",
        "configs": {
            "color_maps.py": "# 颜色映射，如 plDDT、GPSite 等\n"
        },
        "renderer": {
            "structure.py": "# 结构可视化（含 plDDT 显示）\n",
            "alignment.py": "# 结构比对（RMSD）\n",
            "docking.py": "# 对接结果可视化（全局/局部）\n",
            "function.py": "# 热图展示、PPI 位点、互作面\n",
            "design.py": "# binder / nanobody 设计展示\n"
        },
        "utils": {
            "file_loader.py": "# 自动解析 PDB 命名规则\n",
            "gp_site_parser.py": "# 读取 GPSite 结果并映射打分\n"
        },
        "data": {
            "inputs": {}  # 空目录用于放 PDB 输入
        },
        "output": {
            "images": {}  # 输出图片目录
        }
    }
}

def create_structure(base_path, structure):
    for name, content in structure.items():
        path = os.path.join(base_path, name)
        if isinstance(content, dict):
            os.makedirs(path, exist_ok=True)
            create_structure(path, content)
        else:
            with open(path, "w") as f:
                f.write(content)

# 在当前路径创建项目
create_structure(".", project_structure)

print("✅ 项目文件已生成：pymol-visualizer/")

