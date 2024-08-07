'''
Author: HuangHao ironlionwg@outlook.com
Date: 2023-11-10 10:44:26
LastEditors: ironlionwgHH huanghao_bnu@163.com
LastEditTime: 2024-03-15 00:43:48
Description: 

Copyright (c) 2023 by HuangHao ironlionwg@outlook.com, All Rights Reserved. 
'''
'''
 _   _                                     _   _                   _          ____               _
| | | |  _   _    __ _   _ __     __ _    | | | |   __ _    ___   ( )___     / ___|   ___     __| |   ___ 
| |_| | | | | |  / _` | | '_ \   / _` |   | |_| |  / _` |  / _ \  |// __|   | |      / _ \   / _` |  / _ \
|  _  | | |_| | | (_| | | | | | | (_| |   |  _  | | (_| | | (_) |   \__ \   | |___  | (_) | | (_| | |  __/
|_| |_|  \__,_|  \__,_| |_| |_|  \__, |   |_| |_|  \__,_|  \___/    |___/    \____|  \___/   \__,_|  \___|
                                  |___/
'''
from astropy.io import fits
import os
import numpy as np
from astropy.table import Table
import pandas as pd

from FaintAsteroidAstrometry.gaia._gaia import *

'''
Class    :
            corr_file
Description:
            对使用Astrometry.net生成的.corr文件进行读取和操作
Edition  :  黄皓/2023.10.12/
Log      :
__init__ :
            corr_file_path      str 
            corr_file_name      str
Method   :
            
Warning  :
            
'''
class corr_file():
    def __init__(self, corr_file_path: str, corr_file_name: str) -> None:
        self.corr_file_path = corr_file_path
        self.corr_file_name = corr_file_name
        self.corr_file_path_name = os.path.join(self.corr_file_path, self.corr_file_name)
    '''
        Function :  generate_corr_array
        Description:
                    Read corr file and generate a DataFrame data type
        Edition  :  Huang Hao/2023.05.17/
        Log      :
        Input    :  
        return   :  
                    corr_data_dataframe     DataFrame
        func used:
    '''
    def generate_corr_array(self):
        corr_data = Table.read(self.corr_file_path_name, hdu=1)
        corr_data_dataframe = corr_data.to_pandas()
        return corr_data_dataframe

    '''
    Function :
                cross_corr_gaia
    Description :
                Cross the corr_data with Gaia, corr的历元是J2000，需要先转换至J2000
    Edition  :  Huang Hao/2023.05.17/
    Log      :
                2024.03.15      可以设置自己传入gaia_query_data
    Input    :  
                ra_deg          float       |deg
                dec_deg                     |deg
                radius                      |arcmin
                gaia_file_p_n   float       Crossing gaia file path and name | e.g. XXXX_gaia.csv
                corr_jd                     Corr cat epoch
    return   :
                
    func used:
    '''
    def cross_corr_gaia(self,
                        ra_deg: float, dec_deg: float, radius: float,
                        gaia_file_p_n: str,
                        observe_jd: float,
                        input_gaia_data: bool,
                        corr_jd: float = 2451545.0, gaia_query_data_input = None):
        corr_data_dataframe = self.generate_corr_array()

        cross_gaia_data = GAIA_data()
        if input_gaia_data:
            gaia_query_data = gaia_query_data_input
        else:
            gaia_query_data = cross_gaia_data.query_star(ra_deg, dec_deg,radius)
        
        cross_gaia_data.crossmatching_corr(corr_data_dataframe, corr_jd, observe_jd, gaia_query_data, 0.2, gaia_file_p_n)

        return gaia_query_data


if __name__ == "__main__":
    corr_file_test = corr_file(corr_file_path="./../test/astrometry",
                               corr_file_name="202211150062_PHOTTARGET_2019VL5_Free_Free_Free.corr")
    corr_array = corr_file_test.generate_corr_array()
    
    #data from Horizon
    corr_file_test.cross_corr_gaia(273.14772,66.56871,4.5, "./../test/astrometry/cross_gaia_result.csv",2459898.950418866)
    