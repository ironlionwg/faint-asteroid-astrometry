'''
Author: 
ironlionwgHH huanghao_bnu@163.com
Date: 2024-03-12 17:28:50
LastEditors: HuangHao ironlionwg@outlook.com
LastEditTime: 2026-02-20 16:15:29
Description: 
        用于对短时曝光图像的叠加和天体测量计算
Copyright (c) 2024 by ironlionwgHH huanghao_bnu@163.com, All Rights Reserved. 
'''
'''
 _   _                                     _   _                   _          ____               _
| | | |  _   _    __ _   _ __     __ _    | | | |   __ _    ___   ( )___     / ___|   ___     __| |   ___ 
| |_| | | | | |  / _` | | '_ \   / _` |   | |_| |  / _` |  / _ \  |// __|   | |      / _ \   / _` |  / _ \
|  _  | | |_| | | (_| | | | | | | (_| |   |  _  | | (_| | | (_) |   \__ \   | |___  | (_) | | (_| | |  __/
|_| |_|  \__,_|  \__,_| |_| |_|  \__, |   |_| |_|  \__,_|  \___/    |___/    \____|  \___/   \__,_|  \___|
                                  |___/
'''
import sys
sys.path.append("/mnt/e/study/codefield/program/NEO/asteroid_observe/src")
from matplotlib import pyplot as plt
from scipy import interpolate
import seaborn as sns
from astropy.table import QTable
from tqdm import tqdm
from astropy.time import Time
import os
import numpy as np
from astropy.io import fits
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.stats import sigma_clipped_stats

from FaintAsteroidAstrometry.astrometry_net.using_astrometry import using_astrometry_net
from FaintAsteroidAstrometry.astrometry_net.corr_file_process import corr_file
from FaintAsteroidAstrometry.horizon.horizon_file_process import HorizonFile
from FaintAsteroidAstrometry.fit.fit_process import fit_hh
from FaintAsteroidAstrometry.ccd_astrometry.distortion import calculate_distortion_convert, distrotion_spherical2xy, distrotion_xy2spherical


# from centroid_evaluation import *



OUTPUT_CENTER_LENGTH = 100

FILE_NAME = "stack_image"



import scipy.optimize as opt

# ++++++++++++++++++++++++++++++++++++++++ 通过高斯拟合计算结果 ++++++++++++++++++++++++++++++++++++++++
def twoD_GaussianScaledAmp(xy_mesh_list, xo, yo, sigma_x, sigma_y, amplitude, offset):
    """Function to fit, returns 2D gaussian function as 1D array"""
    xo = float(xo)
    yo = float(yo)
    x = xy_mesh_list[0]
    y = xy_mesh_list[1]
    g = offset + amplitude*np.exp( - (((x-xo)**2)/(2*sigma_x**2) + ((y-yo)**2)/(2*sigma_y**2)))
    return g.ravel()
def getFWHM_GaussianFitScaledAmp(img):
    """Get FWHM(x,y) of a blob by 2D gaussian fitting
    Parameter:
        img - image as numpy array
    Returns: 
        FWHMs in pixels, along x and y axes.
    """
    x = np.linspace(0, img.shape[1], img.shape[1])
    y = np.linspace(0, img.shape[0], img.shape[0])
    x, y = np.meshgrid(x, y)
    #Parameters: xpos, ypos, sigmaX, sigmaY, amp, baseline
    initial_guess = (img.shape[1]/2,img.shape[0]/2,10,10,1,0)
    popt, pcov = opt.curve_fit(twoD_GaussianScaledAmp, [x, y], 
                               img.ravel(), p0=initial_guess,
                               bounds = ((0, 0, 1, 1, 0.5, -0.1),
                                     (img.shape[1], img.shape[0], 1e2, 1e2, 1e7, 1e7)))
    xcenter, ycenter, sigmaX, sigmaY, amp, offset = popt[0], popt[1], popt[2], popt[3], popt[4], popt[5]
    FWHM_x = np.abs(4*sigmaX*np.sqrt(-0.5*np.log(0.5)))
    FWHM_y = np.abs(4*sigmaY*np.sqrt(-0.5*np.log(0.5)))
    return xcenter, ycenter, sigmaX, sigmaY, amp, offset, FWHM_x, FWHM_y
#返回的结果是在201*201图像中的坐标
def fit_stack(img_file_path_name, pixel_scope):
    img = fits.open(img_file_path_name)[0].data[100-pixel_scope:100+pixel_scope+1, 100-pixel_scope:100+pixel_scope+1]
    xcenter, ycenter, sigmaX, sigmaY, amp, offset, FWHM_x, FWHM_y = getFWHM_GaussianFitScaledAmp(img)
    xcenter += 100-pixel_scope
    ycenter += 100-pixel_scope

    x = np.linspace(0, img.shape[1], img.shape[1])
    y = np.linspace(0, img.shape[0], img.shape[0])
    x, y = np.meshgrid(x, y)
    img_fit = twoD_GaussianScaledAmp([x,y], xcenter, ycenter, sigmaX, sigmaY, amp, offset).reshape(img.shape[0],img.shape[1])

    img_res = img - img_fit
    return x, y, img, img_fit, img_res, xcenter, ycenter, sigmaX, sigmaY, amp, offset, FWHM_x, FWHM_y


def calculate_asteroid_x_y_pixel(fit_name_no_suffix, horizon_file_pd: HorizonFile, fit_file_path, astrometry_net_gaia_judge, 
                                 input_gaia_data_judge, gaia_query_data_input = None,
                                 scale_low_am = 1, scale_high_am = 50, radius_deg = 0.5):
    '''
    Function :
                根据horizon文件中的小行星ICRS坐标计算小行星的理论像素坐标
    Description :
                
    Edition  :  Huang Hao/2023.06.19/
    Log      :  2024.03.15      指定最高阶次是3，超过后会有问题
                2025.04.29      修改了一下读取交叉csv文件的方法，可以直接用更方便的列名读取某一列
    Input    :
                
    Return   :
                
    func used:
                
    Warning  :
    '''
    # ++++++++++++++++++++++++++++++++++++++++ 给出图像的信息 ++++++++++++++++++++++++++++++++++++++++
    observe_fit = fit_hh(fit_file_path=fit_file_path, fit_file_name="%s.fit"%(fit_name_no_suffix))
    # 拍摄时间
    time_isot_utc = observe_fit.read_specific_item("DATE-OBS")
    
    time_unix = Time(time_isot_utc, format="isot", scale="utc").unix
    # 曝光时间
    exp_time_second = observe_fit.read_specific_item("EXPTIME")
    # 曝光中间时刻
    middle_time = time_unix + exp_time_second / 2
    middle_time_isot_utc = Time(middle_time, format="unix", scale="utc").isot
    # print(middle_time_isot_utc)
    observed_jd = Time(middle_time, format="unix", scale="utc").jd
    # 小行星ICRS坐标
    ra_deg_asteroid, dec_deg_asteroid = horizon_file_pd.interpolate_ra_dec_icrf(middle_time_isot_utc)
    # print(__name__, ra_deg_asteroid, dec_deg_asteroid)
    if astrometry_net_gaia_judge:
        # ++++++++++++++++++++++++++++++++++++++++ 使用astrometry提取恒星的位置 ++++++++++++++++++++++++++++++++++++++++
        using_astrometry_net(fit_file_path=fit_file_path, fit_file_name="%s.fit"%(fit_name_no_suffix),
                            ra_prior_deg=ra_deg_asteroid, dec_prior_deg=dec_deg_asteroid,
                            scale_low_am = scale_low_am, scale_high_am = scale_high_am, radius_deg=radius_deg)

        # ++++++++++++++++++++++++++++++++++++++++ 将corr中的文件与星表进行交叉 ++++++++++++++++++++++++++++++++++++++++
        corr_file_test = corr_file(corr_file_path=os.path.join(fit_file_path,"output_file"),
                                corr_file_name="%s.corr"%(fit_name_no_suffix))
        corr_array = corr_file_test.generate_corr_array()
    
        #data from Horizon
        gaia_query_data = corr_file_test.cross_corr_gaia(ra_deg_asteroid, dec_deg_asteroid, radius_deg*60,
                                    os.path.join(fit_file_path,"output_file/%s_cross_gaia_result.csv"%(fit_name_no_suffix)),
                                    observed_jd, 
                                    input_gaia_data_judge, gaia_query_data_input=gaia_query_data_input)
    else:
        gaia_query_data = None


    # ++++++++++++++++++++++++++++++++++++++++ 计算畸变 ++++++++++++++++++++++++++++++++++++++++
    gaia_pd = pd.read_csv(os.path.join(fit_file_path,"output_file/%s_cross_gaia_result.csv"%(fit_name_no_suffix)))
    gaia_pd.columns = gaia_pd.columns.str.strip()   #去除空格
    ra_real_list = list(gaia_pd["ra_real"])
    dec_real_list = list(gaia_pd["dec_real"])
    x_field_list = list(gaia_pd["field_x"])
    y_field_list = list(gaia_pd["field_y"])
    
    # ========== 根据筛选出来的结果计算可以使用的底片常数模型阶次 ==========
    number_of_cross_star = len(ra_real_list)
    # 一阶 >3
    if number_of_cross_star < 3:
        raise ValueError("Can't solve for the plate const model!\nFile:%s just have %d crossed star!"%
                         (os.path.join(fit_file_path, fit_name_no_suffix), number_of_cross_star))
    elif (number_of_cross_star >= 3) and (number_of_cross_star < 6):
        plate_mdoel_order_use = 1
        
    # 二阶 >6
    elif (number_of_cross_star >= 6) and (number_of_cross_star < 10):
        plate_mdoel_order_use = 2
    # 三阶 >10
    elif (number_of_cross_star >= 10) and (number_of_cross_star < 15):
        plate_mdoel_order_use = 3
    # elif (number_of_cross_star >= 15) and (number_of_cross_star < 21):
    #     plate_mdoel_order_use = 4
    # elif (number_of_cross_star >= 21) and (number_of_cross_star < 28):
    #     plate_mdoel_order_use = 5
    # elif (number_of_cross_star >= 28) and (number_of_cross_star < 36):
    #     plate_mdoel_order_use = 6
    # elif (number_of_cross_star >= 36) and (number_of_cross_star < 45):
    #     plate_mdoel_order_use = 7
    # elif (number_of_cross_star >= 45) and (number_of_cross_star < 55):
    #     plate_mdoel_order_use = 8
    # else:
    #     plate_mdoel_order_use = 8
    else:
        plate_mdoel_order_use = 3
    # print("Solve for the plate const model!\nFile:%s\n Number star:%d\n Order:%d!"%
        #   (os.path.join(fit_file_path, fit_name_no_suffix), number_of_cross_star, plate_mdoel_order_use))
    # ========== 计算底片常数模型 ==========
    fit_hdul = fits.open(os.path.join(fit_file_path, "%s.fit"%(fit_name_no_suffix)))
    fit_size = np.shape(fit_hdul[0].data)
    
    
    ra_deg_center = ra_deg_asteroid
    dec_deg_center = dec_deg_asteroid
    xy2standard_const_array_3order, standard2xy_const_array_3order = \
    calculate_distortion_convert(ra_center_deg=ra_deg_center, dec_center_deg=dec_deg_center,
                                ra_deg_list=list(ra_real_list), dec_deg_list=list(dec_real_list),
                                x_pix_list=list(x_field_list), y_pix_list=list(y_field_list),
                                plat_const_order= plate_mdoel_order_use)


    # ++++++++++++++++++++++++++++++++++++++++ 计算小行星坐标 ++++++++++++++++++++++++++++++++++++++++
    x,y = distrotion_spherical2xy(standard2xy_const_array_3order, plate_mdoel_order_use, ra_deg_asteroid, dec_deg_asteroid, ra_deg_center, dec_deg_center)
    # print("solve PCM: ra: %.5f, dec: %.5f, x:%.3f, y:%.3f"%(ra_deg_asteroid, dec_deg_asteroid, x, y))
    return ra_deg_center, dec_deg_center, ra_deg_asteroid, dec_deg_asteroid, x, y, xy2standard_const_array_3order, standard2xy_const_array_3order, plate_mdoel_order_use, gaia_query_data

def generate_file_using_astrometry_gaia(fit_num_list, fit_file_path, horizon_file: HorizonFile,fit_name_no_suffix_to_fill,
                                        scale_low_am = 1, scale_high_am = 50, radius_deg = 0.5):
    '''
    Function :
                生成的astrometry文件和gaia的星表
    Description :
                
    Edition  :  Huang Hao/2023.06.19/
    Log      :
                2024.03.15      设置只有在计算第一张图像时才查询gaia结果，后面使用前文的结果
    Input    :
                
    Return   :
                
    func used:
                
    Warning  :
                还需要解决fit_name_no_suffix的问题，现在根据目标的不同每次都需要更改一下
    '''
    # a = input("Plaease confirm that the fit you analyzed is the star tracking mode and all fits have the same star in the FOV!!")
    for fit_num in tqdm(fit_num_list):
        fit_name_no_suffix = fit_name_no_suffix_to_fill%(fit_num)
        HO3_horizon_file = horizon_file
        # ++++++++++++++++++++++++++++++++++++++++ 先使用astrometry.net和gaia进行计算生成响应文件 ++++++++++++++++++++++++++++++++++++++++
        if fit_num == fit_num_list[0]:
            ra_deg, dec_deg, ra_deg_asteroid, dec_deg_asteroid, x, y, xy2standard_const_array_3order, standard2xy_const_array_3order,plate_model_order, gaia_query_data= \
                                            calculate_asteroid_x_y_pixel(fit_name_no_suffix= fit_name_no_suffix,
                                            horizon_file_pd=HO3_horizon_file,
                                            fit_file_path=fit_file_path, astrometry_net_gaia_judge=True,
                                            input_gaia_data_judge=False, gaia_query_data_input=None, 
                                            scale_low_am = scale_low_am, scale_high_am = scale_high_am, radius_deg = radius_deg)
            gaia_query_data_use_follow = gaia_query_data
        else:
            ra_deg, dec_deg, ra_deg_asteroid, dec_deg_asteroid, x, y, xy2standard_const_array_3order, standard2xy_const_array_3order,plate_model_order, gaia_query_data= \
                                            calculate_asteroid_x_y_pixel(fit_name_no_suffix= fit_name_no_suffix,
                                            horizon_file_pd=HO3_horizon_file,
                                            fit_file_path=fit_file_path, astrometry_net_gaia_judge=True,
                                            input_gaia_data_judge=True, gaia_query_data_input=gaia_query_data_use_follow, 
                                            scale_low_am = scale_low_am, scale_high_am = scale_high_am, radius_deg = radius_deg)
        pass
    
def stack_short_exp(fit_num_list, fit_file_path, horizon_file,fit_name_no_suffix_to_fill, log_file):
    '''
    Function :
                叠加计算(使用已生成的astrometry文件和gaia的星表)
    Description :
                
    Edition  :  Huang Hao/2023.06.19/   对于每个子图增加了使用sigma clip剔除的操作
    Log      :
    Input    :
                
    Return   :
                
    func used:
                
    Warning  :
                还需要解决fit_name_no_suffix的问题，现在根据目标的不同每次都需要更改一下
    '''
    for fit_num in tqdm(fit_num_list):
        fit_name_no_suffix = fit_name_no_suffix_to_fill%(fit_num)
        if not os.path.exists(os.path.join(fit_file_path, "stack_image")):
            os.makedirs(os.path.join(fit_file_path, "stack_image"))
        # ++++++++++++++++++++++++++++++++++++++++ 使用astrometry.net和gaia生成的文件 ++++++++++++++++++++++++++++++++++++++++
        ra_deg, dec_deg,ra_asteroid, dec_asteroid, x,y, xy2standard_const_array_3order, standard2xy_const_array_3order, plate_model_order, gaia_query_data = \
                                            calculate_asteroid_x_y_pixel(fit_name_no_suffix= fit_name_no_suffix,
                                            horizon_file_pd=horizon_file,
                                            fit_file_path=fit_file_path,
                                            astrometry_net_gaia_judge=False,
                                            input_gaia_data_judge=False)
        x_int = int(x); y_int = int(y)
        print(__name__,"fit_num:%d, int_x:%d, int_y:%d, ra:%.5f, dec:%.5f"%(fit_num,x_int, y_int, ra_deg, dec_deg))
        log_file.write("fit_num:%d, int_x:%d, int_y:%d, ra:%.5f, dec:%.5f\n"%(fit_num,x_int, y_int, ra_deg, dec_deg))
        
        fit_hdul = fits.open(os.path.join(fit_file_path, "%s.fit")%(fit_name_no_suffix))
        fit_data_small = fit_hdul[0].data[y_int-100:y_int+100, x_int-100:x_int+100]
        # ========== 数据清洗 ==========
        # 计算均值和标准差
        # mean = np.mean(fit_data_small)
        # std = np.std(fit_data_small)
        # # 计算图像的中值
        # median_value = np.median(fit_data_small)
        # # 找到大于 3σ 或小于 -3σ 的数据点并替换为中值
        # fit_data_small[np.abs(fit_data_small - mean) > 0.1 * std] = median_value
        # print(np.shape(fit_data_small))
        
        
        fit_data_big = fit_hdul[0].data[y_int-300:y_int+300, x_int-300:x_int+300]
        # ++++++++++++++++++++++++++++++++++++++++ 保存每一张子图 ++++++++++++++++++++++++++++++++++++++++
        # print("save every sub fig!")
        # if not os.path.exists("stack_image/%d_python_stack.fit"%(fit_num)):
        #     grey = fits.PrimaryHDU(fit_data_small)
        #     greyHDU = fits.HDUList([grey])
        #     greyHDU.writeto(os.path.join(fit_file_path, "stack_image/%d_python_stack.fit"%(fit_num)),overwrite=True)
        
        # ++++++++++++++++++++++++++++++++++++++++ 叠加图像 ++++++++++++++++++++++++++++++++++++++++
        # ========== 进行3sigma剔除 ==========
        # mean = np.mean(fit_data_small)
        # std_dev = np.std(fit_data_small)
        # # 计算3σ的阈值
        # threshold = mean + 3 * std_dev
        # # 将大于3σ的元素变为0
        # fit_data_small[fit_data_small > threshold] = 0
        # ========== 叠加 ==========
        if fit_num == fit_num_list[0]:
            fit_data_stack_small = np.int32(fit_data_small)
            fit_data_stack_big = np.int32(fit_data_big)
        else:
            fit_data_stack_small += np.int32(fit_data_small)
            fit_data_stack_big += np.int32(fit_data_big)
                
    grey = fits.PrimaryHDU(fit_data_stack_small)
    greyHDU = fits.HDUList([grey])
    greyHDU.writeto(os.path.join(fit_file_path, "stack_image/%d_%d_python_stack_small.fit"%(fit_num_list[0], fit_num_list[-1])),overwrite=True)
    # grey = fits.PrimaryHDU(fit_data_stack_big)
    # greyHDU = fits.HDUList([grey])
    # greyHDU.writeto(os.path.join(fit_file_path, "stack_image/%d_%d_python_stack_big.fit"%(fit_num_list[0], fit_num_list[-1])),overwrite=True)
    
    # hdul = fits.open(os.path.join(fit_file_path, "stack_image/%d_%d_python_stack_small.fit"%(fit_num_list[0], mode="update")
    # hdul[0].header["BITPIX"] = 64
    # 
    
                           
    
    # grey = fits.PrimaryHDU(fit_data_stack_big)
    # greyHDU = fits.HDUList([grey])
    # greyHDU.writeto(os.path.join(fit_file_path, "stack_image/%d_%d_python_stack_big.fit"%(fit_num_list[0], fit_num_list[-1])),overwrite=True)
        
    
    
    pass

def calculate_ra_dec_difference_mpc_report(fit_num_list, fit_file_path, horizon_file, dx_pixel, dy_pixel,fit_name_no_suffix_to_fill,
                                           target_id: str, obs_code_id: str):
    for fit_num in fit_num_list[:1]:
        fit_name_no_suffix = fit_name_no_suffix_to_fill%(fit_num)
        
        # ++++++++++++++++++++++++++++++++++++++++ 先计算原来的赤经赤纬以及x,y ++++++++++++++++++++++++++++++++++++++++
        ra_deg_center, dec_deg_center, ra_deg_asteroid, dec_deg_asteroid, x, y, xy2standard_const_array_3order, standard2xy_const_array_3order, plate_model_order, gaia_query_data= \
                                            calculate_asteroid_x_y_pixel(fit_name_no_suffix= fit_name_no_suffix,
                                            horizon_file_pd=horizon_file,
                                            fit_file_path=fit_file_path,
                                            astrometry_net_gaia_judge=False,
                                            input_gaia_data_judge=False)
        x_new = x + dx_pixel
        y_new = y + dy_pixel
        ra_new_deg, dec_new_deg = distrotion_xy2spherical(xy2standard_const_array_3order, plate_model_order, x_new, y_new,
                                                          ra_deg_center, dec_deg_center)
        # print("\n\n",ra_new_deg, ra_new_deg)
        # ++++++++++++++++++++++++++++++++++++++++ 给出图像时间 ++++++++++++++++++++++++++++++++++++++++
        observe_fit = fit_hh(fit_file_path=fit_file_path, fit_file_name="%s.fit"%(fit_name_no_suffix))
        # 拍摄时间
        time_isot_utc = observe_fit.read_specific_item("DATE-OBS")
        time_unix = Time(time_isot_utc, format="isot", scale="utc").unix
        # 曝光时间
        exp_time_second = observe_fit.read_specific_item("EXPTIME")
        # 曝光中间时刻
        middle_time = time_unix + exp_time_second / 2
        middle_time_isot_utc = Time(middle_time, format="unix", scale="utc").isot
        observed_jd = Time(middle_time, format="unix", scale="utc").jd
        
        # 转换成MPC时间格式
        date_time_utc = Time(middle_time, format="unix", scale="utc").datetime
        year = date_time_utc.year; month = date_time_utc.month; day = date_time_utc.day
        h = date_time_utc.hour; m = date_time_utc.minute; s = date_time_utc.second
        hour = h + m / 60 + s / 3600
        day += hour / 24
        
        
        # 转换坐标
        icrs_deg = SkyCoord(ra_new_deg, dec_new_deg, frame='icrs', unit='deg')
        ra_hms = icrs_deg.ra.hms
        dec_dms = icrs_deg.dec.dms
        ra_h = int(ra_hms[0]); ra_m = int(ra_hms[1]); ra_s = ra_hms[2]
        dec_d = int(dec_dms[0]); dec_m = int(dec_dms[1]); dec_s = dec_dms[2]
        
        if len(fit_num_list) > 1:
            mpc_report_line = "%5s        KC%04d %02d %9.6f%02d %02d %05.2f %+02d %02d %4.1f                      %3s"%\
                            (target_id, year, month, day, ra_h, ra_m, ra_s, dec_d, dec_m, dec_s, obs_code_id)
        else:
            mpc_report_line = "%5s         C%04d %02d %9.6f%02d %02d %05.2f %+02d %02d %4.1f                      %3s"%\
                            (target_id, year, month, day, ra_h, ra_m, ra_s, dec_d, dec_m, dec_s, obs_code_id)
        
        dracosd_as = (ra_new_deg - ra_deg_asteroid)*3600*np.cos(np.radians(dec_new_deg))
        ddec_as = (dec_new_deg - dec_deg_asteroid)*3600
        # print("Stack num: %d-%d"%(fit_num_list[0], fit_num_list[-1]))
        print("Time: %s"%(date_time_utc))
        
        # print(FILE_NAME+"utc",middle_time_isot_utc)
        # print(FILE_NAME+"ra dec horizon",ra_deg, dec_deg)
        # print(FILE_NAME+"ra dec ast",ra_new_deg, dec_new_deg)
    return dracosd_as, ddec_as, ra_new_deg, dec_new_deg, mpc_report_line


class stack_sub_image():
    def __init__(self, fit_path: str, fit_name: str):
        self.fit_path = fit_path
        self.fit_name = fit_name
        self.fit_name_no_suffix = fit_name.split(".")[0]
        self.fit_path_name = os.path.join(fit_path, fit_name)
        # # ++++++++++++++++++++++++++++++++++++++++ 给出图像时间 ++++++++++++++++++++++++++++++++++++++++
        # observe_fit = fit_hh(fit_file_path=self.fit_path, fit_file_name="%s.fit"%(self.fit_name_no_suffix))
        # # 拍摄时间
        # time_isot_utc = observe_fit.read_specific_item("DATE-OBS")
        # time_unix = Time(time_isot_utc, format="isot", scale="utc").unix
        # # 曝光时间
        # exp_time_second = observe_fit.read_specific_item("EXPTIME")
        # # 曝光中间时刻
        # self.middle_time = time_unix + exp_time_second / 2
        # middle_time_isot_utc = Time(self.middle_time, format="unix", scale="utc").isot
        # self.observed_jd = Time(self.middle_time, format="unix", scale="utc").jd
        # ++++++++++++++++++++++++++++++++++++++++ 输入图片信息并计算相关统计量 ++++++++++++++++++++++++++++++++++++++++
        hdul = fits.open(self.fit_path_name)
        self.source_header = hdul[0].header
        self.source_data = hdul[0].data
        self.source_mean, self.source_median, self.source_std = sigma_clipped_stats(self.source_data, sigma=3.0)
        hdul.close()
        
        
        pass
    
    
    '''
    Function :
                根据极值点x,y的像素坐标判断所在区域是否未恒星条纹并将其输出，输出子图不为条纹的部分为0
    Description :
                算法：Zhang et al. 2023 Cassini-ISS
                生长算法:https://blog.csdn.net/sgzqc/article/details/119682864
    Edition  :  Huang Hao/2023.09.13/
    Log      :
    Input    :
                source_image        np.array        Source image information
                x_peak              int             X peak pixel number
                y_peak              int             Y peak pixel number
                criterion_n         int             Square region length pixel, should be an ood number（奇数）
                criterion_d         int             Criterion length to judge whether the region is a star streak
    Return   :
                streak_sub_image    np.array        Input sub image intensity of streak (other pixel is 0)
                True
                or
                Zero array          np.array        If not a streak or the box extended the boundry
                False               bool            
    func used:
                
    Warning  :
                1. 目前还没有考虑同一个条纹有两个极值点的情况
                2. 目前直接把以极值点为中心的方框超过整个图像边界的情况给舍去了
                3. 还没有判断条纹是否超出了Square region
    '''
    def generate_streak_image_out(self, source_image: np.array, x_peak: int, y_peak: int, criterion_n: int):
        # ++++++++++++++++++++++++++++++++++++++++ 生长算法 ++++++++++++++++++++++++++++++++++++++++
        # https://blog.csdn.net/sgzqc/article/details/119682864
        RG_directs = [(-1,-1), (0,-1), (1,-1), (1,0), (1,1), (0,1),(-1,1),(-1,0), (0,0)]
        h = source_image.shape[0]; w = source_image.shape[1]
        # 确定上下边界的范围
        x_max = x_peak + int(criterion_n / 2); x_min = x_peak - int(criterion_n / 2)
        y_max = y_peak + int(criterion_n / 2); y_min = y_peak - int(criterion_n / 2)
        
        x_box_max = x_peak + int(criterion_n / 4); x_box_min = x_peak - int(criterion_n / 4)
        y_box_max = y_peak + int(criterion_n / 4); y_box_min = y_peak - int(criterion_n / 4)
        if (x_max < w and x_min >= 0) and (y_max < h and y_min >= 0):   # 判断所选的区域是不是超出了图片的边界\
            # ========== new ==========
            # 直接将全部box的一半都变为信号区域
            sub_image = np.array(source_image)[y_min:y_max+1, x_min:x_max+1]
            # 剩余部分均变为0
            for y_index in range(np.shape(sub_image)[1]):
                for x_index in range(np.shape(sub_image)[0]):
                    if y_index <= criterion_n / 4 or y_index > criterion_n / 4 *3:
                        sub_image[y_index][x_index] = 0
                    if x_index <= criterion_n / 4 or x_index > criterion_n / 4 *3:
                        sub_image[y_index][x_index] = 0

            # ========== new ==========
        # plt.imshow(sub_image); plt.show(); plt.close()
        return sub_image, True
        
            
        
        
    '''
    Function :
                将条纹区域进行扩充，从而计算背景值的相关信息
    Description :
                
    Edition  :  Huang Hao/2023.09.12/
    Log      :
    Input    :
                streak_sub_image    np.array        Input sub image intensity of streak (other pixel is 0)
                source_image        np.array        Source image information
                x_peak              int             Peak point x pixel number in source image
                y_peak              int             Peak point y pixel number in source image
                extend_pix          int             Pixel extende for the streak region
    Return   :
                extended_sub_image  np.array        Extended sub image, containing streak and background information, other pixel is zero
                bkg_mean            float           Background mean
                bkg_std             float           Background std
    func used:
                
    Warning  :
                
    '''
    def extend_streak_region(self, streak_sub_image: np.array, source_image: np.array,peak_point_x: int, peak_point_y: int, extend_pix: int):
        streak_sub_image_w = np.shape(streak_sub_image)[1]
        streak_sub_image_h = np.shape(streak_sub_image)[0]
        plt.imshow(streak_sub_image); plt.savefig(os.path.join(self.fit_path, "sub_asteroid.png"), bbox_inches="tight"); plt.close()
        extended_sub_image = np.zeros((streak_sub_image_h, streak_sub_image_w))
        bkg_sub_image = np.zeros((streak_sub_image_h, streak_sub_image_w))
        # ++++++++++++++++++++++++++++++++++++++++ 在streak_sub_image基础上先判断需要扩充的区域是多少 ++++++++++++++++++++++++++++++++++++++++
        # 使用nxn的网格()去和原来的streak_sub_image相乘，如果存在大于0的数值就留下这个点
        n = extend_pix * 2 + 1
        judge_array = np.ones((n, n))
        for y_pix in range(extend_pix ,streak_sub_image_h-extend_pix):
            for x_pix in range(extend_pix ,streak_sub_image_w-extend_pix):
                # ========== 在streak_sub_image裁切出和judge_array一样尺寸的数组 ==========
                sub_streak_sub_image = streak_sub_image[y_pix-extend_pix: y_pix+extend_pix+1, x_pix-extend_pix: x_pix+extend_pix+1]
                # ========== 判断是否网格和原来对应部分相乘之后存在大于0的数值，是的话就说明这一个点属于拓展的部分 ==========
                if (np.multiply(sub_streak_sub_image, judge_array) > 0).any():
                    extended_sub_image[y_pix][x_pix] = 1
                    if streak_sub_image[y_pix][x_pix] == 0:     #判断原来是不是条纹区域，如果不是(=0)则赋值为1，这样就可以只保留拓展区域的信息
                        bkg_sub_image[y_pix][x_pix] = 1
                    else:
                        pass
                else:
                    pass
                pass
            pass
        # plt.imshow(extended_sub_image)
        # plt.show()
        
        # ++++++++++++++++++++++++++++++++++++++++ 根据条纹扩充区域选取原图对应的区域范围的像素值，除了扩充区域均为0 ++++++++++++++++++++++++++++++++++++++++
        # ========== 在原图中裁剪和子图相同的尺寸 ==========
        # 各向两边扩充多少个像素
        extend_pix_in_source_img = int(streak_sub_image_w / 2)
        sub_source_image = source_image[peak_point_y-extend_pix_in_source_img: peak_point_y+extend_pix_in_source_img+1, 
                                        peak_point_x-extend_pix_in_source_img: peak_point_x+extend_pix_in_source_img+1]
        
        
        # ========== 提取背景区域的数据 ==========
        sub_bkg_area = np.multiply(bkg_sub_image, sub_source_image)
        plt.imshow(sub_bkg_area); plt.savefig(os.path.join(self.fit_path, "sub_bkg_area.png"), bbox_inches="tight"); plt.close()
        sub_bkg_area = sub_bkg_area.flatten()
        sub_bkg_area_list = sub_bkg_area.tolist()
        sub_bkg_area_list = [i for i in sub_bkg_area_list if i != 0]
        
        bkg_mean = np.mean(sub_bkg_area_list)
        bkg_std = np.std(sub_bkg_area_list)
        
        
        # ========== 提取原图像包含streak和bkg的区域 ==========
        sub_bkg_streak_area = np.multiply(extended_sub_image, sub_source_image)
        # plt.imshow(sub_bkg_streak_area); plt.show(); plt.close()
        
        
        return sub_bkg_streak_area, bkg_mean, bkg_std


    '''
    Function :
                Centroid using modified moment algeithm for a extended sub image (Zhang et al. 2021 Cassini)
    Description :
                
    Edition  :  Huang Hao/2023.09.12/
    Log      :  
                2024.03.24  将定心计算时直接按阈值进行筛选修改成了根据区域生长算法选择连续的区域
    Input    :
                img         np.array        Extended sub image
                threshold   float           Threshold for calculating
    Return   :
                (x, y)      tuple           Center of star
    '''
    def modified_moment_centroid(self, img: np.array, threshold: float):
        width_x = np.shape(img)[1]
        height_y = np.shape(img)[0]
        # ++++++++++++++++++++++++++++++++++++++++ 图像预处理 ++++++++++++++++++++++++++++++++++++++++
        img_out = np.copy(img)
        # ========== 小于等于阈值的变为0 ==========
        index_to_zero = np.argwhere(img_out <= threshold)
        for index in index_to_zero:
            img_out[index[0]][index[1]] = 0
        # ========== 大于阈值的减去阈值 ==========
        index_to_sub_T = np.argwhere(img_out > threshold)
        for index in index_to_sub_T:
            img_out[index[0]][index[1]] -= threshold
            
        # ========== 区域生长算法 2024.03.24 ==========
        # https://blog.csdn.net/sgzqc/article/details/119682864
        RG_directs = [(-1,-1), (0,-1), (1,-1), (1,0), (1,1), (0,1),(-1,1),(-1,0), (0,0)]
        sub_image_out = np.zeros((width_x, height_y))  # sub_image
        visited = np.zeros(shape=(img_out.shape), dtype=np.uint8)
        seeds = [(int(height_y / 2), int(width_x / 2))]
        while len(seeds):
            seed = seeds.pop(0)
            x = seed[0]
            y = seed[1]
            
            for direct in RG_directs:
                cur_x = x + direct[0]
                cur_y = y + direct[1]
                # 非法
                if cur_x <0 or cur_y<0 or cur_x >= width_x or cur_y >= height_y :
                    continue
                # 没有访问过且数值大于0(没有被阈值筛选掉的)的按原来的值赋值
                if (not visited[cur_y][cur_x]) and (img_out[cur_y][cur_x] > 0) :
                    sub_image_out[cur_y][cur_x] = img_out[cur_y][cur_x]
                    visited[cur_y][cur_x] = 1
                    seeds.append((cur_x,cur_y))
                    pass
        img_out = sub_image_out
        
        
        # print("draw_result_here in %s"%(__name__))
        # sns.heatmap(sub_image_out)
        # plt.show()
        # plt.close()
        # ++++++++++++++++++++++++++++++++++++++++ 定心 ++++++++++++++++++++++++++++++++++++++++
        A = np.sum(img_out)
        # ========== 计算x方向 ==========
        img_out_cal_x = np.copy(img_out)
        for i in range(width_x):
            img_out_cal_x[:,i] *= i
            pass
        x0 = np.sum(img_out_cal_x) / A
        
        # ========== 计算y方向 ==========
        img_out_cal_y = np.copy(img_out)
        for i in range(height_y):
            img_out_cal_y[i,:] *= i
            pass
        y0 = np.sum(img_out_cal_y) / A
        
        
        return x0, y0
    
    
    '''
    Function :
                根据peak point的坐标寻找条纹并定心
    Description :
                
    Edition  :  Huang Hao/2023.09.13/
    Log      :
    Input    :
                criterion_n         int                     Square box length(should be an odd number e.g. 151)
                criterion_d         int                     Length to judge whether the peak point belongs to a streak
                peak_tbl            ~astropy.table.Table    Information contains peak pixel number and other thing
                T_bkg_times         float                   在选取筛选ADU值时考虑进行多少倍的背景值筛选
    Return   :
                x_center_list       list                    Streak center x pix number
                y_center_list       list                    Streak center y pix number
                amplitude_list      list                    Streak max intensity
    func used:
                self.generate_streak_image_out
                self.extend_streak_region
                self.modified_moment_centroid
    Warning  :
                
    '''
    def find_streak_centroid(self, criterion_n:int, peak_tbl, extend_pixel, T_bkg_times:float):
        peak_point_array = np.transpose((peak_tbl['x_peak'], peak_tbl['y_peak']))
        h = self.source_data.shape[0]; w = self.source_data.shape[1]

        x_center_list = []; y_center_list = []; amplitude_list = []
        for x, y in peak_point_array:
            streak_sub_image, is_a_streak = self.generate_streak_image_out(source_image = self.source_data, x_peak = x, y_peak = y,
                                                                           criterion_n = criterion_n)
            if is_a_streak:
                sub_bkg_streak_area, bkg_mean, bkg_std = self.extend_streak_region(
                                                        streak_sub_image = streak_sub_image, source_image = self.source_data,
                                                        peak_point_x = x, peak_point_y = y, extend_pix = extend_pixel)
                T = bkg_mean + T_bkg_times * bkg_std
                # ++++++++++++++++++++++++++++++++++++++++ 定心 ++++++++++++++++++++++++++++++++++++++++
                x0, y0 = self.modified_moment_centroid(sub_bkg_streak_area, threshold = T)
                source_x = x + x0 - int(criterion_n/2) + 1
                source_y = y + y0 - int(criterion_n/2) + 1
                if source_x not in x_center_list:   #判断是否为同一个条纹的定心结果
                    x_center_list.append(source_x)
                    y_center_list.append(source_y)
                    amplitude_list.append(np.max(sub_bkg_streak_area))
                    
                else:
                    pass
                pass
            pass
        
        
        return x_center_list, y_center_list, amplitude_list

# ++++++++++++++++++++++++++++++++++++++++ 叠加 ++++++++++++++++++++++++++++++++++++++++
def stack_and_mpc_output(fit_num_list_list:list, fit_file_path:str, sb_horizon_file:HorizonFile, 
                         fit_name_no_suffix_to_fill:str, 
                         target_id: str, obs_code_id: str,
                         need_to_stack: bool=True, 
                         manual_pix: bool = False, manual_x_pix: float = 0, manual_y_pix: float = 0,
                         method: str = "modified", log_file_name: str = "astrometry_process_log_file.csv",
                         **kwargs):
    '''
    Function :
                叠加图像并输出结果
    Description :
                
    Edition  :  Huang Hao/2024.03.25/
    Log      :  2025.04.30  修改了输出结果文件信息及名称，增加了高斯定心方法
    Input    :
                fit_num_list_list               list\n
                fit_file_path                   str \n
                sb_horizon_file                 HorizonFile\n
                fit_name_no_suffix_to_fill      str\n
                need_to_stack                   bool\n
                method                                          使用的定心方法（"modified","gauss"）
                **kwargs                                        修正矩方法的一些参数\n
                    mm_T_bkg_times                              选取定心区域的sigma clip的倍数\n
                    gauss_pix_fit                               使用高斯方法拟合时相对图像中心周围的像素数范围
                    
    Return   :
                
    func used:
                
    Warning  :
                
    '''
    print(("Processing %s"%(fit_file_path)).center(OUTPUT_CENTER_LENGTH+50,"+"))
    T_bkg_times = kwargs.get('mm_T_bkg_times', None)
    gauss_pix_fit = kwargs.get('gauss_pix_fit', None)
    mpc_line_list = []
    
    log_file = os.path.join(fit_file_path, log_file_name)
    
    with open(log_file, "w") as log_file:
        for fit_num_list in fit_num_list_list:
            print((("               STACK ID from %d to %d               "%(fit_num_list[0], fit_num_list[-1])).\
                center(OUTPUT_CENTER_LENGTH,"=")).center(OUTPUT_CENTER_LENGTH+50," "))
            log_file.write("Asteroid Centroid Method: %s\n"%(method))
            if T_bkg_times:
                log_file.write("mm_T_bkg_times (选取定心区域的sigma clip的倍数): %4.1f\n"%(T_bkg_times))
            if gauss_pix_fit:
                log_file.write("gauss_pix_fit (使用高斯方法拟合时相对图像中心周围的像素数范围): %4d pix\n"%(gauss_pix_fit))
            log_file.write((("**STACK ID from %d to %d**\n"%(fit_num_list[0], fit_num_list[-1]))))
            if need_to_stack:
                stack_short_exp(fit_num_list, fit_file_path, sb_horizon_file,fit_name_no_suffix_to_fill,log_file=log_file)

            
            stack_sub_fit_path = os.path.join(fit_file_path, "stack_image")
            stack_sub_fit_name = "%d_%d_python_stack_small.fit"%(fit_num_list[0], fit_num_list[-1])
            if method == "modified":
                # ++++++++++++++++++++++++++++++++++++++++ 使用modified方法提取结果 ++++++++++++++++++++++++++++++++++++++++
                # ========== 输入图片信息并计算相关统计量 ==========
                stacked_asteroid = stack_sub_image(stack_sub_fit_path, stack_sub_fit_name)
                # ========== 步骤一：寻找peak point ==========
                peak_tbl = QTable()
                peak_tbl["x_peak"] = [100]; peak_tbl["y_peak"] = [100]; peak_tbl["peak_value"] = [1000]
                # ========== 步骤二：寻找条纹并定心 ==========
                x_center_list, y_center_list, amplitude_list = stacked_asteroid.find_streak_centroid(criterion_n=21, peak_tbl = peak_tbl, 
                                                                                                extend_pixel=3, T_bkg_times=T_bkg_times)
                x_pix = x_center_list[0]
                y_pix = y_center_list[0]
            
            elif method == "gauss":
                x, y, img, img_fit, img_res, xcenter, ycenter, sigmaX, sigmaY, amp, offset, FWHM_x, FWHM_y = \
                    fit_stack(os.path.join(stack_sub_fit_path, stack_sub_fit_name), gauss_pix_fit)
                x_pix = xcenter
                y_pix = ycenter
            else:
                raise ValueError(f"Check the centroid method of asteroid: in \'modified\', \'gauss\'")
            if manual_pix:
                x_pix = manual_x_pix
                y_pix = manual_y_pix
            # ========== 计算偏移量 ==========
            x_bias = x_pix - 100
            y_bias = y_pix - 100
            print("x_center = %.2f, y_center = %.2f\nx_bias = %.2f, y_bias = %.2f"%(x_pix, y_pix, x_bias,y_bias))
            d_racosdec_as, ddec_as, ra_new_deg, dec_new_deg, mpc_report_line =\
                        calculate_ra_dec_difference_mpc_report(fit_num_list, fit_file_path, 
                                                            sb_horizon_file, x_bias, y_bias,fit_name_no_suffix_to_fill,
                                                            target_id=target_id, obs_code_id=obs_code_id)
            # print(np.sqrt(d_racosdec_as**2 + ddec_as**2))
            log_file.write("x = %6.2f, y = %6.2f, dra = %3.2f\", ddec = %3.2f\", ra = %10.6f, dec = %10.6f\n"%
                (x_pix, y_pix, d_racosdec_as, ddec_as, ra_new_deg, dec_new_deg))
            log_file.write("%s\n"%(mpc_report_line))
            print("x = %6.2f, y = %6.2f, dra = %3.2f\", ddec = %3.2f\", ra = %10.6f, dec = %10.6f\n"%
                (x_pix, y_pix, d_racosdec_as, ddec_as, ra_new_deg, dec_new_deg))
            print("%s\n"%(mpc_report_line))
            # print("ra_ast = %f, dec_ast = %f"%(ra_new_deg, dec_new_deg))
            mpc_line_list.append(mpc_report_line)
        
        log_file.write("\n**All MPC report**\n")
        for mpc_line in mpc_line_list:
            log_file.write("%s\n"%(mpc_line))
            pass
    
    pass

if __name__ == "__main__":
    
    # ++++++++++++++++++++++++++++++++++++++++ 2024.03.11 兴隆观测 ++++++++++++++++++++++++++++++++++++++++
    # HO3_horizon_file = HorizonFile("../../horizon_eph", "xinglong_2016HO3_240311_1s_airless_interpolate.csv")
    # fit_file_path = "../../observe_fits/xinglong/216/2016HO3/geliang_bfosc_20240311/geliang_bfosc_20240311_processed"
    # fit_name_no_suffix_to_fill = "2016HO3-0%03d"
    # # ========== 生成交叉星表文件 ==========
    # fit_num_list = list(np.arange(4,46))
    # # generate_file_using_astrometry_gaia(fit_num_list, fit_file_path, HO3_horizon_file,fit_name_no_suffix_to_fill)
    # fit_num_list_list = []
    # # ========== 设置叠加序号 ==========
    # # fit_num_list_list.append(list(np.arange(4,46)))
    # # fit_num_list_list.append(list(np.arange(4,14)))
    # # fit_num_list_list.append(list(np.arange(36,46)))
    # fit_num_list_list.append(list(np.arange(26,36)))
    
    
    
    # ++++++++++++++++++++++++++++++++++++++++ 2023.03观测 ++++++++++++++++++++++++++++++++++++++++
    HO3_horizon_file = HorizonFile("../../horizon_eph", "xinglong_2016HO3_230325_1s_airless_interpolate.csv")
    fit_file_path = "../../observe_fits/xinglong/216/2016HO3/geliang_bfosc_2016HO3_20230325/geliang_bfosc"
    fit_name_no_suffix_to_fill = "202303250%03d_PHOTTARGET_2016HO3_Free_Free_Free"
    # ========== 生成交叉星表文件 ==========
    fit_num_list = list(np.arange(42,102))
    # generate_file_using_astrometry_gaia(fit_num_list, fit_file_path, HO3_horizon_file,fit_name_no_suffix_to_fill)

    fit_num_list_list = []
    # ========== 20张 ==========
    fit_num_list_list.append(list(np.arange(101,102)))

    # ++++++++++++++++++++++++++++++++++++++++ 2024.03 muztag观测 ++++++++++++++++++++++++++++++++++++++++
    # HO3_horizon_file = HorizonFile("../../horizon_eph", "muztag_2016HO3_240309_1s_airless_interpolate.csv")
    # fit_file_path = "../../observe_fits/muztag/20240309_2016HO3"
    # fit_name_no_suffix_to_fill = "_000%03d"
    # # ========== 生成交叉星表文件 ==========
    # fit_num_list = list(np.arange(0,1))
    # generate_file_using_astrometry_gaia(fit_num_list, fit_file_path, HO3_horizon_file,fit_name_no_suffix_to_fill,
    #                                     scale_low_am = 10, scale_high_am = 50, radius_deg = 0.5)
    # ========== 生成叠加图像的交叉星表 ==========
    # fit_name_no_suffix_to_fill = "stack_%d_110"
    # fit_num_list = list(np.arange(0,1))
    # generate_file_using_astrometry_gaia(fit_num_list, fit_file_path, HO3_horizon_file,fit_name_no_suffix_to_fill,
    #                                     scale_low_am = 10, scale_high_am = 50, radius_deg = 0.5)
    # ========== 生成葛亮叠加图像的交叉星表 ==========
    # fit_name_no_suffix_to_fill = "geliang_coadd_%d"
    # fit_num_list = list(np.arange(0,1))
    # generate_file_using_astrometry_gaia(fit_num_list, fit_file_path, HO3_horizon_file,fit_name_no_suffix_to_fill,
    #                                     scale_low_am = 10, scale_high_am = 50, radius_deg = 0.5)
    

    
    
    # ++++++++++++++++++++++++++++++++++++++++ 叠加 ++++++++++++++++++++++++++++++++++++++++
    # for fit_num_list in fit_num_list_list:
    #     print(("STACK ID from %d to %d"%(fit_num_list[0], fit_num_list[-1])).center(OUTPUT_CENTER_LENGTH,"+"))
    #     stack_short_exp(fit_num_list, fit_file_path, HO3_horizon_file,fit_name_no_suffix_to_fill)
        
        
        
        # using_sextractor(fit_file_path, fit_num_list)
        
    #     # ++++++++++++++++++++++++++++++++++++++++ 使用sextractor提取自己叠加的结果 ++++++++++++++++++++++++++++++++++++++++
    #     # cat_file_path = os.path.join(fit_file_path, "stack_image")
    #     # cat_file_name = "%d_%d.cat"%(fit_num_list[0], fit_num_list[-1])
    #     # cat_file_path_name = os.path.join(cat_file_path, cat_file_name)
    #     # x_pix, y_pix, FWHM, A, B, ELLIPTICITY = read_sex_result(cat_file_path_name)
        
    #     # # x_pix = 99.47; y_pix = 99.4
    #     # x_bias = x_pix - 100
    #     # y_bias = y_pix - 100
    #     # d_racosdec_as, ddec_as, ra_new_deg, dec_new_deg, mpc_report_line =\
    #     #             calculate_ra_dec_difference_mpc_report(fit_num_list, fit_file_path, 
    #     #                                                    HO3_horizon_file, x_bias, y_bias,fit_name_no_suffix_to_fill, 2)
        
    #     # print(np.sqrt(d_racosdec_as**2 + ddec_as**2))
    #     # print("x = %6.2f, y = %6.2f, dra = %3.2f\", ddec = %3.2f\",  FWHM = %3.2f\", ELLIPTICITY = %3.2f, "%
    #     #       (x_pix, y_pix, d_racosdec_as, ddec_as, FWHM*0.274, ELLIPTICITY))
    #     # # print("ra_ast = %f, dec_ast = %f"%(ra_new_deg, dec_new_deg))
    #     # print(mpc_report_line)
        
        
        # ++++++++++++++++++++++++++++++++++++++++ 使用modified方法提取结果 ++++++++++++++++++++++++++++++++++++++++
        # from astropy.table import QTable
        # stack_sub_fit_path = os.path.join(fit_file_path, "stack_image")
        # stack_sub_fit_name = "%d_%d_python_stack_small.fit"%(fit_num_list[0], fit_num_list[-1])
        # # ++++++++++++++++++++++++++++++++++++++++ 输入图片信息并计算相关统计量 ++++++++++++++++++++++++++++++++++++++++
        # fit_num_103 = stack_sub_image(stack_sub_fit_path, stack_sub_fit_name)
        # # ++++++++++++++++++++++++++++++++++++++++ 步骤一：寻找peak point ++++++++++++++++++++++++++++++++++++++++
        # peak_tbl = QTable()
        # peak_tbl["x_peak"] = [100]; peak_tbl["y_peak"] = [100]; peak_tbl["peak_value"] = [1000]
        # # ++++++++++++++++++++++++++++++++++++++++ 步骤二：寻找条纹并定心 ++++++++++++++++++++++++++++++++++++++++
        # x_center_list, y_center_list, amplitude_list = fit_num_103.find_streak_centroid(criterion_n=50, criterion_d=10, peak_tbl = peak_tbl, 
        #                                                                                 extend_pixel=3, sigma_clip_source=1)
        # x_pix = x_center_list[0]
        # y_pix = y_center_list[0]
        

        # # x_pix = 99.47; y_pix = 99.4
        # x_bias = x_pix - 100
        # y_bias = y_pix - 100
        # d_racosdec_as, ddec_as, ra_new_deg, dec_new_deg, mpc_report_line =\
        #             calculate_ra_dec_difference_mpc_report(fit_num_list, fit_file_path, 
        #                                                    HO3_horizon_file, x_bias, y_bias,fit_name_no_suffix_to_fill)
        
        # print(np.sqrt(d_racosdec_as**2 + ddec_as**2))
        # print("x = %6.2f, y = %6.2f, dra = %3.2f\", ddec = %3.2f\""%
        #       (x_pix, y_pix, d_racosdec_as, ddec_as))
        # # print("ra_ast = %f, dec_ast = %f"%(ra_new_deg, dec_new_deg))
        # print(mpc_report_line)
        
        
        
        
        # ++++++++++++++++++++++++++++++++++++++++ 使用高斯拟合定心 ++++++++++++++++++++++++++++++++++++++++
        # stack_sub_fit_path = os.path.join(fit_file_path, "stack_image")
        # stack_sub_fit_name = "%d_%d_python_stack_small.fit"%(fit_num_list[0], fit_num_list[-1])

        # x, y, img, img_fit, img_res, xcenter, ycenter, sigmaX, sigmaY, amp, offset, FWHM_x, FWHM_y = \
        #     fit_stack(os.path.join(stack_sub_fit_path, stack_sub_fit_name))
        # x_pix = xcenter
        # y_pix = ycenter
        # # x_pix = 99.47; y_pix = 99.4
        # x_bias = x_pix - 100
        # y_bias = y_pix - 100
        # d_racosdec_as, ddec_as, ra_new_deg, dec_new_deg, mpc_report_line =\
        #             calculate_ra_dec_difference_mpc_report(fit_num_list, fit_file_path, 
        #                                                    HO3_horizon_file, x_bias, y_bias,fit_name_no_suffix_to_fill)
        
        # print(np.sqrt(d_racosdec_as**2 + ddec_as**2))
        # print("x = %6.2f, y = %6.2f, dra = %3.2f\", ddec = %3.2f\""%
        #       (x_pix, y_pix, d_racosdec_as, ddec_as))
        # # print("ra_ast = %f, dec_ast = %f"%(ra_new_deg, dec_new_deg))
        # print(mpc_report_line)
        
        # ++++++++++++++++++++++++++++++++++++++++ 使用1阶矩方法提取 ++++++++++++++++++++++++++++++++++++++++
        # # ========== 提取源文件数据
        # stack_fit_file_file_path = os.path.join(fit_file_path, "stack_image")
        # stack_fit_file_name= "%d_%d_python_stack_small.fit"%(fit_num_list[0], fit_num_list[-1])
        # stack_fit_file_path_name = os.path.join(stack_fit_file_file_path, stack_fit_file_name)
        # HDUlist = fits.open(stack_fit_file_path_name)
        # header = HDUlist[0].header
        # data = HDUlist[0].data
        # # print(data)
        # HDUlist.close()
        # # ========== 计算背景值
        # # data = data.byteswap().newbyteorder()
        # data = np.float32(data)
        # bkg = sep.Background(data)
        # bkg = np.mean(bkg)
        # # print(np.mean(bkg))
        # x_pix, y_pix = centroid(stack_fit_file_path_name, 100, 100, bkg, 1)
        
        # x_bias = x_pix - 100
        # y_bias = y_pix - 100
        # d_racosdec_as, ddec_as, ra_new_deg, dec_new_deg, mpc_report_line =\
        #             calculate_ra_dec_difference_mpc_report(fit_num_list, fit_file_path, 
        #                                                    HO3_horizon_file, x_bias, y_bias,fit_name_no_suffix_to_fill)
        
        # print("x = %6.2f, y = %6.2f, dra = %3.2f\", ddec = %3.2f\""%
        #       (x_pix, y_pix, d_racosdec_as, ddec_as))
        # print(mpc_report_line)
        
        
        
    
    # # ++++++++++++++++++++++++++++++++++++++++ 使用sextractor提取astrometrica的结果 ++++++++++++++++++++++++++++++++++++++++
    # fit_file_path = "../../observe_fits/xinglong/216/2016HO3/geliang_bfosc_2016HO3_20230325/geliang_bfosc_astrometrica/tailor_fig"
    # fit_file_name_list = ["42_61_sub.fits",\
    #                       "62_81_sub.fits",\
    #                       "82_101_sub.fits",\
    #                       "42_71_sub.fits",\
    #                       "72_101_sub.fits",\
    #                       "42_101_sub.fits"]
    # for fit_file_name in fit_file_name_list:
        
    #     print(fit_file_name)
    #     cat_file_path = fit_file_path
    #     cat_file_name = "%s_sub.cat"%(fit_file_name.split(".")[0])
    #     cat_file_path_name = os.path.join(cat_file_path, cat_file_name)
        
        
    #     # run_sextractor(fit_file_path, fit_file_name, cat_file_name)
        
    #     # ========== 使用sextractor提取自己叠加的结果 ==========
        
    #     x_pix, y_pix, FWHM, A, B, ELLIPTICITY = read_sex_result(cat_file_path_name)
        
    #     print("x = %6.2f, y = %6.2f, FWHM = %3.2f\", ELLIPTICITY = %3.2f, "%
    #           (x_pix, y_pix, FWHM*0.274, ELLIPTICITY))
    
    
    # ++++++++++++++++++++++++++++++++++++++++ 将0430 astrometrica的图片进行裁剪 ++++++++++++++++++++++++++++++++++++++++
    # ++++++++++++++++++++++++++++++++++++++++ 裁剪图像 ++++++++++++++++++++++++++++++++++++++++
    # fit_file_path = "/mnt/e/study/codefield/program/NEO/asteroid_observe/observe_fits/xinglong/216/2016HO3/geliang_bfosc_2016HO3_20220430/20220430_calibrate/astrometrica"
    # fit_name = "41_55.fit"
    # file_path_name = os.path.join(fit_file_path, fit_name)
    # fit_hdul = fits.open(file_path_name)
    
    # x_center = 984; y_center = 1072
    # fit_data_small = fit_hdul[0].data[y_center-100:y_center+100, x_center-100:x_center+100]
    # # ++++++++++++++++++++++++++++++++++++++++ 生成新图像 ++++++++++++++++++++++++++++++++++++++++
    # fit_name_no_suffix = fit_name.split(".")[0]
    # new_fit_file_path = os.path.join(fit_file_path, "tailor_fig")
    # if not os.path.exists(new_fit_file_path):
    #     os.makedirs(new_fit_file_path)
    # new_fit_name = "%s_sub.fits"%(fit_name_no_suffix)
    
    # grey = fits.PrimaryHDU(fit_data_small)
    # greyHDU = fits.HDUList([grey])
    # greyHDU.writeto( os.path.join(new_fit_file_path, new_fit_name), overwrite=True)