'''
 _   _                                     _   _                   _          ____               _
| | | |  _   _    __ _   _ __     __ _    | | | |   __ _    ___   ( )___     / ___|   ___     __| |   ___ 
| |_| | | | | |  / _` | | '_ \   / _` |   | |_| |  / _` |  / _ \  |// __|   | |      / _ \   / _` |  / _ \
|  _  | | |_| | | (_| | | | | | | (_| |   |  _  | | (_| | | (_) |   \__ \   | |___  | (_) | | (_| | |  __/
|_| |_|  \__,_|  \__,_| |_| |_|  \__, |   |_| |_|  \__,_|  \___/    |___/    \____|  \___/   \__,_|  \___|
                                  |___/
'''
# coding=utf-8
import sys
sys.path.append("/mnt/e/study/codefield/program/NEO/asteroid_observe/src")
import os
# os.system("export PYTHONPATH=/mnt/e/study/codefield/program/NEO/asteroid_observe/src")
from matplotlib import pyplot as plt
from scipy import interpolate
from astropy.io import fits
from tqdm import tqdm
from astropy.time import Time
import os
import numpy as np
from astropy.io import fits
import pandas as pd
from astropy.coordinates import SkyCoord


from FaintAsteroidAstrometry.main_function.stack_image import calculate_asteroid_x_y_pixel

from FaintAsteroidAstrometry.horizon._horizon_file_process import HorizonFile

# from centroid_evaluation import *

from FaintAsteroidAstrometry.fit._fit_process import fit_hh

from FaintAsteroidAstrometry.ccd_astrometry._streak_process import streak_image


OUTPUT_CENTER_LENGTH = 100
TELE_FOV_AM = 5

FILE_NAME = "long_exposure"


from astropy.stats import sigma_clipped_stats

def long_exposure_extract(fit_path, fit_name, horizon_file_pd:HorizonFile,
                          scale_low_am: float, scale_high_am: float, 
                          astrometry_radius_deg: float, gaia_radius_am: float,
                          criterion_d,criterion_n=151,
                          generate_sim=True,using_astrometry=True,
                          input_gaia_data: bool = False, gaia_query_data=None):
    '''
    Function :
                提取小行星跟踪模式下长时间曝光的图像信息
    Description :
                
    Edition  :  Huang Hao/2024.03.24/
    Log      :
    Input    :
                fit_path            str
                fit_name            str
                horizon_file_pd
                criterion_d         int         判断图中长条星象的长度判据(在x,y方向的投影长度)
                criterion_n                     寻找极值点的方框边长
                generate_sim        bool        是否生成中点时刻的仿真图像
                using_astrometry                是否对中点时刻的仿真图象进行astrometry计算
    Return   :
                
    func used:
                
    Warning  :
                
    '''
    print((" Processing Streak Result: %s "%(fit_name)).center(100, "+"))
    # ++++++++++++++++++++++++++++++++++++++++ 给出图像的信息并给出理论坐标 ++++++++++++++++++++++++++++++++++++++++
    observe_fit = fit_hh(fit_file_path=fit_path, fit_file_name=fit_name)
    # 拍摄时间
    time_isot_utc = observe_fit.read_specific_item("DATE-OBS")
    time_unix = Time(time_isot_utc, format="isot", scale="utc").unix
    # 曝光时间
    exp_time_second = observe_fit.read_specific_item("EXPTIME")
    # 曝光中间时刻
    middle_time = time_unix + exp_time_second / 2
    middle_time_isot_utc = Time(middle_time, format="unix", scale="utc").isot
    # 小行星ICRS坐标
    ra_deg_asteroid_prior, dec_deg_asteroid_prior = horizon_file_pd.interpolate_ra_dec_icrf(middle_time_isot_utc)
    
    
    # ++++++++++++++++++++++++++++++++++++++++ 输入图片信息并计算相关统计量 ++++++++++++++++++++++++++++++++++++++++
    streak_fit = streak_image(fit_path, fit_name)
    if generate_sim:
        # ++++++++++++++++++++++++++++++++++++++++ 步骤一：寻找peak point ++++++++++++++++++++++++++++++++++++++++
        print(" Find Peak Point, Streak Line and Centroid ".center(60,"=").center(100, " "))
        peak_tbl = streak_fit.find_peak_point()
        # ++++++++++++++++++++++++++++++++++++++++ 步骤二：寻找条纹并定心 ++++++++++++++++++++++++++++++++++++++++
        x_center_list, y_center_list, amplitude_list = streak_fit.find_streak_centroid(criterion_n=criterion_n, criterion_d=criterion_d, peak_tbl = peak_tbl)
        # ++++++++++++++++++++++++++++++++++++++++ 生成新的模拟图像并返回每颗星的坐标以及强度 ++++++++++++++++++++++++++++++++++++++++
        print(" Generate Sim Fits and Matching Star ".center(60,"=").center(100, " "))
        streak_fit.generate_the_sim_fit(x_center_list, y_center_list, amplitude_list)
    if using_astrometry:
        # ++++++++++++++++++++++++++++++++++++++++ 生成背景恒星的信息 ++++++++++++++++++++++++++++++++++++++++
        gaia_query_data_new = streak_fit.generate_bkg_star_info(ra_deg_asteroid_prior, dec_deg_asteroid_prior,
                                          scale_low_am=scale_low_am, scale_high_am=scale_high_am, 
                                          astrometry_radius_deg=astrometry_radius_deg, gaia_radius_am=gaia_radius_am,
                                          input_gaia_data= input_gaia_data, gaia_query_data=gaia_query_data)
        path_now = os.getcwd()
        gaia_cross_csv_file_name = "%s_cross_gaia_result.csv"%(fit_name.split(".")[0])
        os.chdir(streak_fit.sim_fit_path)
        if not os.path.exists("../output_file/"):
            os.makedirs("../output_file")
        os.system("cp %s ../output_file/"%(gaia_cross_csv_file_name))
        os.chdir(path_now)
        
    if using_astrometry:
        return gaia_query_data_new
    else:
        print("For %s do not use 'using_astrometry' function, no gaia_query_data return!"%(streak_fit.fit_path_name))
        return None



