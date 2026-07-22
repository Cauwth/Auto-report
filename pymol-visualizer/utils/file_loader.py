# 文件：utils/file_loader.py

import os
import zipfile

def extract_and_prepare_structures(input_dir):
    """
    解压 input_dir 下的 ZIP，提取 CIF，重命名为 {prefix}-af3.pdb / {prefix}-chai1.pdb，
    并收集所有类型的结构文件路径。
    """
    result_files = {}

    # 从路径推断 prefix（父目录名称）
    prefix = os.path.basename(os.path.dirname(os.path.abspath(input_dir)))

    for filename in os.listdir(input_dir):
        in_path = os.path.join(input_dir, filename)

        # ZIP 文件处理
        if filename.lower().endswith(".zip"):
            with zipfile.ZipFile(in_path, 'r') as z:
                for member in z.namelist():
                    # AF3 模型
                    if member.endswith("model_0.cif"):
                        z.extract(member, input_dir)
                        old_path = os.path.join(input_dir, member)
                        new_name = f"{prefix}-af3.cif"
                        new_path = os.path.join(input_dir, new_name)
                        os.replace(old_path, new_path)
                        result_files["af3"] = new_path

                    # Chai1 预测
                    elif member.endswith("pred.rank_0.cif"):
                        z.extract(member, input_dir)
                        old_path = os.path.join(input_dir, member)
                        new_name = f"{prefix}-chai1.cif"
                        new_path = os.path.join(input_dir, new_name)
                        os.replace(old_path, new_path)
                        result_files["chai1"] = new_path

        # 直接存在的 PDB 文件
        elif filename.lower().endswith(".pdb"):
            low = filename.lower()
            full_path = os.path.join(input_dir, filename)
            if "afdb" in low:
                result_files["afdb"] = full_path
            elif "esmfold" in low:
                result_files["esmfold"] = full_path
            elif "-af3.pdb" in low:
                result_files["af3"] = full_path
            elif "-chai1.pdb" in low:
                result_files["chai1"] = full_path

    return result_files
