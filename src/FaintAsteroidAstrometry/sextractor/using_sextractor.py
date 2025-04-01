'''
Author: ironlionwgHH huanghao_bnu@163.com
Date: 2023-06-26 17:12:02
LastEditors: ironlionwgHH huanghao_bnu@163.com
LastEditTime: 2023-06-26 19:56:02
FilePath: /asteroid_observe/src/sextractor/_using_sextractor.py
Description: 这是默认设置,请设置`customMade`, 打开koroFileHeader查看配置 进行设置: https://github.com/OBKoro1/koro1FileHeader/wiki/%E9%85%8D%E7%BD%AE
'''


import os
import pandas as pd
import re
import numpy as np


def run_sextractor(file_path, file_name, output_file_name):
    path_now = os.getcwd()
    # ========== 进入到储存结果的路径 ==========
    os.chdir(os.path.join(file_path))
    os.system("sextractor %s -CATALOG_NAME %s"%(file_name, output_file_name))
    # ========== 返回当前工作路径 ==========
    os.chdir(path_now)
    
    

# https://github.com/rstancioli/read_sextractor
def column_names(file_path):
    with open(file_path, 'r') as fp:
        columns = []
        comment = True
        while comment:
            line = fp.readline()
            line_split = re.split(r'\s{2,}', line)
            if (line_split[0]!='#'):
                comment = False
            else:
                column = re.sub(r'^[0-9 ]+', '', line_split[1])
                columns.append(column)
    return columns
# https://github.com/rstancioli/read_sextractor
def read_sex(file_path):
    columns = column_names(file_path)
    df = pd.read_table(file_path, comment='#', header=None, sep=r'\s+', engine='python', names=columns)
    return df