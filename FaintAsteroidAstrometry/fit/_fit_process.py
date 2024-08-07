'''
Author: ironlionwgHH huanghao_bnu@163.com
Date: 2023-06-08 15:02:04
LastEditors: ironlionwgHH huanghao_bnu@163.com
LastEditTime: 2023-11-14 10:47:44
FilePath: /asteroid_observe/src/fit/_fit_process.py
Description: 这是默认设置,请设置`customMade`, 打开koroFileHeader查看配置 进行设置: https://github.com/OBKoro1/koro1FileHeader/wiki/%E9%85%8D%E7%BD%AE
'''
'''
 _   _                                     _   _                   _          ____               _
| | | |  _   _    __ _   _ __     __ _    | | | |   __ _    ___   ( )___     / ___|   ___     __| |   ___ 
| |_| | | | | |  / _` | | '_ \   / _` |   | |_| |  / _` |  / _ \  |// __|   | |      / _ \   / _` |  / _ \
|  _  | | |_| | | (_| | | | | | | (_| |   |  _  | | (_| | | (_) |   \__ \   | |___  | (_) | | (_| | |  __/
|_| |_|  \__,_|  \__,_| |_| |_|  \__, |   |_| |_|  \__,_|  \___/    |___/    \____|  \___/   \__,_|  \___|
                                  |___/
'''
# coding=utf-8
import numpy as np
from FaintAsteroidAstrometry.astrometry_net._corr_file_process import *
from FaintAsteroidAstrometry.gaia._gaia import *

from astropy.io import fits

import sep

class fit_hh():
    def __init__(self, fit_file_path: str, fit_file_name: str) -> None:
        self.fit_file_path = fit_file_path
        self.fit_file_name = fit_file_name
        self.fit_file_path_name = os.path.join(self.fit_file_path, self.fit_file_name)
        
        pass
    
    def read_specific_item(self, item_name: str):
        
        hdul = fits.open(self.fit_file_path_name, ignore_missing_simple=True)
        
        value = hdul[0].header[item_name]

        hdul.close()
        return value        

    
    def sub_bkg(self, output_file_path: str, output_file_name: str):
        # ++++++++++++++++++++++++++++++++++++++++ 新建文件夹 ++++++++++++++++++++++++++++++++++++++++
        if not os.path.exists(output_file_path):
            os.makedirs(output_file_path)
        
        # ++++++++++++++++++++++++++++++++++++++++ 读取输入文件 ++++++++++++++++++++++++++++++++++++++++
        HDUlist = fits.open(self.fit_file_path_name)

        # ========== 提取源文件数据 ==========
        header = HDUlist[0].header
        data = HDUlist[0].data
        # print(data)
        HDUlist.close()
        # ========== 计算背景值 ==========
        # data = data.byteswap().newbyteorder()
        data = np.float32(data)
        bkg = sep.Background(data)
        # ========== 减去背景值 ==========
        data_sub = data - bkg
        # ==========生成新文件 ==========
        output_file_path_name = os.path.join(output_file_path, output_file_name)
        PrimaryHDU = fits.PrimaryHDU(header=header, data=data_sub)
        PrimaryHDU.writeto(output_file_path_name, overwrite=True)