'''
Author: ironlionwgHH huanghao_bnu@163.com
Date: 2023-06-19 11:17:16
LastEditors: ironlionwgHH huanghao_bnu@163.com
LastEditTime: 2024-03-09 16:26:30
FilePath: /asteroid_observe/src/horizon_file/_horizon_file_process.py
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
import os

import pandas as pd
import numpy as np
from scipy import interpolate
from astropy.time import Time
'''
Class    :
            horizon_file
Description:
            process of horizon eph file
Edition  :  黄皓/2023.06.19/
Log      :
__init__ :
            
Method   :
            
Warning  :
            
'''
class HorizonFile():
    def __init__(self, file_path: str, file_name: str) -> None:
        self.horizon_file_path_name = os.path.join(file_path, file_name)
        
        
    '''
    Method      :   Read Horizon eph data
    Version     :   V1 Huang Hao /2022.11.13/
    Log         :   
                    V1: Basic function  /2022.11.13/
    input       :  
                    self
    return      :   
                    horizon_data    DataFrame(pandas)   DataFram format of Horizon eph data
    Method used :   
                    None
    '''
    def read_horizon_data(self):
        #================================================================================#
        #Read Horizon eph data
        with open(self.horizon_file_path_name, 'r') as horizon_file:
            #根据$$SOE和$$EOE确定skiprows和nrows
            horizon_file_list = horizon_file.readlines()
            skiprows = horizon_file_list.index("$$SOE\n")
            nrows = horizon_file_list.index("$$EOE\n")
            label_list = horizon_file_list[skiprows-2].split(",")  #每列对应的标签
            #label出现空格或最后的换行符时dataframe重命名列标签会报错，因此要进行更改
            #对于Horizon历表文件是这样的，因为每一行最后会有一个额外的","
            blank_num = 0
            for i in range(len(label_list)):
                if label_list[i] == " " or label_list[i] == "\n":
                    blank_num += 1
                    label_list[i] = "Blank"+str(blank_num)
            pass
        nrows = nrows - skiprows - 1 - 1 #第一个-1是为了计算共有多少条数据，第二个-1是为了去掉最后一条在下个月第一天的数据
        skiprows += 1

        #nrows是指读取文件的行数
        horizon_data = pd.read_csv(self.horizon_file_path_name, header=None,
                                engine='python',skiprows=skiprows, nrows=nrows)
        horizon_data.columns = label_list
        
        return horizon_data
    
    '''
    Function :
                插值计算小行星的站心ICRS赤经赤纬坐标
    Description :
                
    Edition  :  Huang Hao/2023.06.19/
    Log      :
    Input    :
                time_isot_utc   str
    Return   :
                ra      float       |deg
                dec     float       |deg
    func used:
                self.read_horizon_data()
    Warning  :
                
    '''
    def interpolate_ra_dec_icrf(self, time_isot_utc: str):
        # ++++++++++++++++++++++++++++++++++++++++ 读取Horizon数据 ++++++++++++++++++++++++++++++++++++++++
        horizon_data = self.read_horizon_data()
        data_length = len(horizon_data)
        # ========== 读取对应行的数据 ==========
        date_jd = np.array(horizon_data[' Date_________JDUT']).reshape(data_length, 1)
        ra_icrf = np.array(horizon_data[' R.A._(ICRF)']).reshape(data_length, 1)
        dec_icrf = np.array(horizon_data[' DEC_(ICRF)']).reshape(data_length, 1)

        ra_interpolate_func = interpolate.UnivariateSpline(date_jd, ra_icrf,s=0)#强制通过所有点
        dec_interpolate_func = interpolate.UnivariateSpline(date_jd, dec_icrf,s=0)#强制通过所有点
        
        interpolate_time_jd = Time(time_isot_utc, format="isot", scale="utc").jd
        
        
        ra = ra_interpolate_func(interpolate_time_jd)
        dec = dec_interpolate_func(interpolate_time_jd)
        
        return ra, dec
        
        