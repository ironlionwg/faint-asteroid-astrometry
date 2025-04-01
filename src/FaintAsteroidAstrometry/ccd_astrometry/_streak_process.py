'''
Author: ironlionwgHH huanghao_bnu@163.com
Date: 2023-09-12 14:55:43
LastEditors: HuangHao ironlionwg@outlook.com
LastEditTime: 2025-03-10 14:33:38
FilePath: /asteroid_observe/src/ccd_astrometry/_streak_process.py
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

'''
Warning:    在判断是否为同一个条纹的结果时现在只是假设对同一个条纹而言定心结果相同，由此进行剔除，不知道在数值上会不会有问题/2023.09.13/
'''
import sys
sys.path.append("/mnt/e/study/codefield/program/NEO/asteroid_observe/src")
import numpy as np
import matplotlib.pyplot as plt
import os
import pandas as pd

from photutils.datasets import load_star_image
from photutils.detection import DAOStarFinder
from photutils.detection import find_peaks
from photutils.aperture import CircularAperture
from photutils.datasets import make_noise_image
# from photutils.datasets import make_gaussian_sources_image


from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astropy.visualization.mpl_normalize import ImageNormalize
from astropy.table import QTable
from astropy.time import Time
from astropy.coordinates import SkyCoord

from tqdm import tqdm


from FaintAsteroidAstrometry.ccd_astrometry._distortion import *
from FaintAsteroidAstrometry.astrometry_net._using_astrometry import using_astrometry_net
from FaintAsteroidAstrometry.astrometry_net._corr_file_process import corr_file
from FaintAsteroidAstrometry.fit._fit_process import fit_hh




class streak_image():
    def __init__(self, fit_path: str, fit_name: str):
        self.fit_path = fit_path
        self.fit_name = fit_name
        self.fit_name_no_suffix = fit_name.split(".")[0]
        self.fit_path_name = os.path.join(fit_path, fit_name)
        
        self.sim_fit_path = os.path.join(self.fit_path, "streak_result/")
        self.sim_fit_name = "%s_bkg_star_sim.fits"%(self.fit_name_no_suffix)
        
        self.cross_gaia_path_name = os.path.join(self.sim_fit_path, "%s_cross_gaia_result.csv"%(self.fit_name_no_suffix))
        # # ++++++++++++++++++++++++++++++++++++++++ 给出图像时间 ++++++++++++++++++++++++++++++++++++++++
        observe_fit = fit_hh(fit_file_path=self.fit_path, fit_file_name="%s.fit"%(self.fit_name_no_suffix))
        # 拍摄时间
        time_isot_utc = observe_fit.read_specific_item("DATE-OBS")
        time_unix = Time(time_isot_utc, format="isot", scale="utc").unix
        # 曝光时间
        exp_time_second = observe_fit.read_specific_item("EXPTIME")
        # 曝光中间时刻
        self.middle_time = time_unix + exp_time_second / 2
        middle_time_isot_utc = Time(self.middle_time, format="unix", scale="utc").isot
        self.observed_jd = Time(self.middle_time, format="unix", scale="utc").jd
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
    def generate_streak_image_out(self, source_image: np.array, x_peak: int, y_peak: int, criterion_n: int, criterion_d: int):
        # ++++++++++++++++++++++++++++++++++++++++ 生长算法 ++++++++++++++++++++++++++++++++++++++++
        # https://blog.csdn.net/sgzqc/article/details/119682864
        RG_directs = [(-1,-1), (0,-1), (1,-1), (1,0), (1,1), (0,1),(-1,1),(-1,0), (0,0)]
        h = source_image.shape[0]; w = source_image.shape[1]
        # 确定上下边界的范围
        x_max = x_peak + int(criterion_n / 2); x_min = x_peak - int(criterion_n / 2)
        y_max = y_peak + int(criterion_n / 2); y_min = y_peak - int(criterion_n / 2)
        if (x_max < w and x_min >= 0) and (y_max < h and y_min >= 0):   # 判断所选的区域是不是超出了图片的边界
            # ========== 裁剪图像并设置阈值 ==========
            sub_image = np.array(source_image)[y_min:y_max+1, x_min:x_max+1]
            subimg_mean = np.mean(sub_image); subimg_std = np.std(sub_image)
            subimg_thresh = subimg_mean + 2 * subimg_std
            
            # # ========== 将低于阈值的变为0 ==========
            subimg_h = sub_image.shape[0]; subimg_w = sub_image.shape[1]
            for subimg_y_index in range(subimg_h):
                for subimg_x_index in range(subimg_h):
                    if sub_image[subimg_y_index][subimg_x_index] < subimg_thresh:
                        sub_image[subimg_y_index][subimg_x_index] = 0
            
            # ========== 区域生长 ==========
            # https://blog.csdn.net/sgzqc/article/details/119682864
            sub_image_out = np.zeros((subimg_h, subimg_w))  # sub_image
            visited = np.zeros(shape=(sub_image.shape), dtype=np.uint8)
            seeds = [(int(criterion_n / 2), int(criterion_n / 2))]
            while len(seeds):
                seed = seeds.pop(0)
                x = seed[0]
                y = seed[1]
                
                for direct in RG_directs:
                    cur_x = x + direct[0]
                    cur_y = y + direct[1]
                    # 非法
                    if cur_x <0 or cur_y<0 or cur_x >= criterion_n or cur_y >= criterion_n :
                        continue
                    # 没有访问过且数值大于0(没有被阈值筛选掉的)的按原来的值赋值
                    if (not visited[cur_y][cur_x]) and (sub_image[cur_y][cur_x] > 0) :
                        sub_image_out[cur_y][cur_x] = sub_image[cur_y][cur_x]
                        visited[cur_y][cur_x] = 1
                        seeds.append((cur_x,cur_y))
                        pass
                    
            # ========== 计算线条长度在x,y两方向的投影长度并进行判断 ==========
            if (sub_image_out > 0).any():       #判断是不是有大于0的点
                index_RG = np.argwhere(sub_image_out > 0)
                index_RG_x_max = np.max(index_RG.transpose()[1])
                index_RG_x_min = np.min(index_RG.transpose()[1])
                index_RG_y_max = np.max(index_RG.transpose()[0])
                index_RG_y_min = np.min(index_RG.transpose()[0])
                Lx = index_RG_x_max - index_RG_x_min
                Ly = index_RG_y_max - index_RG_y_min
            else:
                Lx = 0; Ly = 0
                
            if (np.array([Lx,Ly]) > criterion_d).any():
                streak_sub_image = np.copy(sub_image_out)
                
                # plt.imshow(sub_image_out, cmap='Greys_r', origin='lower',
                #         interpolation='nearest', vmin=5000, vmax=12000)
                
                # # ========== 手动筛选 ==========
                # plt.show(block=False)
                # if input("'y' for next; 'n' for pause") == "y":
                #     plt.close()
                # else:
                #     pass
                
                return streak_sub_image, True
            else:
                # print("Detected peak point but not a streak!")
                return np.zeros((1,1)), False
            
        else:
            # print("The judge box extend the image boundary!")
            return np.zeros((1,1)), False
            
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
        # 绘制每拓展区域的图像(目前只保存最后一个)
        plt.imshow(sub_bkg_area); plt.savefig(os.path.join(self.fit_path, "streak_result/sub_bkg_area_image.png"), bbox_inches="tight")
        plt.close()
        
        sub_bkg_area = sub_bkg_area.flatten()
        sub_bkg_area_list = sub_bkg_area.tolist()
        sub_bkg_area_list = [i for i in sub_bkg_area_list if i != 0]
        bkg_mean = np.mean(sub_bkg_area_list)
        bkg_std = np.std(sub_bkg_area_list)
        
        # ========== 提取原图像包含streak和bkg的区域 ==========
        sub_bkg_streak_area = np.multiply(extended_sub_image, sub_source_image)
        
        
        
        return sub_bkg_streak_area, bkg_mean, bkg_std


    '''
    Function :
                Centroid using modified moment algeithm for a extended sub image (Zhang et al. 2021 Cassini)
    Description :
                
    Edition  :  Huang Hao/2023.09.12/
    Log      :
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
        
        # ++++++++++++++++++++++++++++++++++++++++ 定心 ++++++++++++++++++++++++++++++++++++++++
        A = np.sum(img_out)
        
        # ========== 一阶矩方法 ==========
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
        
        
        
        # # ========== 二阶矩方法 ==========
        # # ========== 计算x方向 ==========
        # img_out_cal_x = np.copy(img_out)
        # for i in range(width_x):
        #     img_out_cal_x[:,i] = i*img_out_cal_x[:,i]**2
        #     pass
        # x0 = np.sum(img_out_cal_x) / A
        # x0 = np.sqrt(x0)
        # # ========== 计算y方向 ==========
        # img_out_cal_y = np.copy(img_out)
        # for i in range(height_y):
        #     img_out_cal_y[i,:] = i*img_out_cal_y[i,:]**2
        #     pass
        # y0 = np.sum(img_out_cal_y) / A
        # y0 = np.sqrt(y0)
        
        
        
        return x0, y0
    
    
    
    '''
    Function :
                寻找peak_point
    Description :
                
    Edition  :  Huang Hao/2023.09.13/
    Log      :
    Input    :
                self
    Return   :
                peak_tbl        ~astropy.table.Table        Information contains peak pixel number and other thing
    func used:
                
    Warning  :
                
    '''
    def find_peak_point(self):
        # ++++++++++++++++++++++++++++++++++++++++ 步骤一：寻找peak point ++++++++++++++++++++++++++++++++++++++++
        # # ++++++++++++++++++++++++++++++++++++++++ 寻找peak point ++++++++++++++++++++++++++++++++++++++++
        # daofind = DAOStarFinder(fwhm=15, threshold=0.5*self.source_std, roundlo=-2, roundhi=2)  
        peak_tbl = find_peaks(self.source_data, threshold=self.source_mean+5*self.source_std, box_size=20)
        # # ++++++++++++++++++++++++++++++++++++++++ 绘制寻找peak_point的图 ++++++++++++++++++++++++++++++++++++++++
        positions = np.transpose((peak_tbl['x_peak'], peak_tbl['y_peak']))
        apertures = CircularAperture(positions, r=5.0)
        plt.imshow(self.source_data, cmap='Greys_r', origin='lower',
                interpolation='nearest', vmin=5000, vmax=12000)
        apertures.plot(color='#0547f9', lw=0.5)
        plt.xlim(0, self.source_data.shape[1] - 1)
        plt.ylim(0, self.source_data.shape[0] - 1)
        fig_path = os.path.join(self.fit_path, "streak_result/")
        if not os.path.exists(fig_path):
            os.makedirs(fig_path)
        plt.savefig(os.path.join(fig_path, "%s_find_peak_point.png"%(self.fit_name_no_suffix)),bbox_inches="tight",dpi=1000)
        plt.close()
        
        return peak_tbl
    
    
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
    def find_streak_centroid(self, criterion_n:int, criterion_d:int, peak_tbl):
        peak_point_array = np.transpose((peak_tbl['x_peak'], peak_tbl['y_peak']))
        h = self.source_data.shape[0]; w = self.source_data.shape[1]
        num = 0
        len_all = len(peak_point_array)
        x_center_list = []; y_center_list = []; amplitude_list = []
        print("Process Streak Background Star and centroiding!")
        for x, y in tqdm(peak_point_array):
            num += 1
            # print("Streak process Already process: %3d, total have %3d"%(num, len_all))
            streak_sub_image, is_a_streak = self.generate_streak_image_out(source_image = self.source_data, x_peak = x, y_peak = y,
                                                                           criterion_n = criterion_n, criterion_d = criterion_d)
            
            if is_a_streak:
                sub_bkg_streak_area, bkg_mean, bkg_std = self.extend_streak_region(
                                                        streak_sub_image = streak_sub_image, source_image = self.source_data,
                                                        peak_point_x = x, peak_point_y = y, extend_pix = 6)
                # ========== 绘制每一个条纹的图像(目前只保存最后一个) ==========
                plt.imshow(streak_sub_image); plt.savefig(os.path.join(self.fit_path, "streak_result/streak_sub_image.png"), bbox_inches="tight")
                plt.close()
                plt.imshow(sub_bkg_streak_area); plt.savefig(os.path.join(self.fit_path, "streak_result/sub_bkg_streak_area_image.png"), bbox_inches="tight")
                plt.close()
                T = bkg_mean + 2 * bkg_std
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
        
        
        # # ++++++++++++++++++++++++++++++++++++++++ 绘制定心后的图 ++++++++++++++++++++++++++++++++++++++++
        font_legend = {'family' : 'Times New Roman',
                        'weight' : 'heavy',
                        'size'   : 12,}
        font_title = {'family' : 'Times New Roman',
                        'weight' : 'heavy',
                        'size'   : 14,}
        font_label = {'family' : 'Times New Roman',
                        'weight' : 'heavy',
                        'size'   : 14,}
        plt.scatter(x_center_list, y_center_list, marker="+", s=20)
        plt.rcParams['xtick.direction'] = 'in'#将x周的刻度线方向设置向内
        plt.rcParams['ytick.direction'] = 'in'#将y轴的刻度方向设置向内
        plt.xlabel("X pix", fontdict=font_label)
        plt.ylabel("Y pix", fontdict=font_label)
        plt.imshow(self.source_data, cmap='Greys', origin='lower',
                interpolation='nearest', vmin=5000, vmax=12000)
        plt.xlim(0, self.source_data.shape[1] - 1)
        plt.ylim(0, self.source_data.shape[0] - 1)
        fig_path = os.path.join(self.fit_path, "streak_result/")
        if not os.path.exists(fig_path):
            os.makedirs(fig_path)
        plt.savefig(os.path.join(fig_path, "%s_centroid_point.png"%(self.fit_name_no_suffix)),bbox_inches="tight",dpi=1000)
        plt.savefig(os.path.join(fig_path, "%s_centroid_point.svg"%(self.fit_name_no_suffix)),bbox_inches="tight",format="svg")
        plt.close()
        
        # ++++++++++++++++++++++++++++++++++++++++ 将定心坐标保存成csv ++++++++++++++++++++++++++++++++++++++++
        with open(os.path.join(self.fit_path, "streak_result/%s_centeroid.csv"%(self.fit_name_no_suffix)),"w") as centroid_csv:
            centroid_csv.write("%10s,%10s\n"%("x/pix","y/pix"))
            for i in range(len(x_center_list)):
                centroid_csv.write("%10.3f,%10.3f\n"%(x_center_list[i], y_center_list[i]))
                pass
            pass
        
        return x_center_list, y_center_list, amplitude_list
    
    '''
    Function :
                生成新的模拟图像并返回每颗星的坐标以及强度
    Description :
                
    Edition  :  Huang Hao/2023.09.13/
    Log      :
    Input    :
                x_center_list       list                    Streak center x pix number
                y_center_list       list                    Streak center y pix number
                amplitude_list      list                    Streak max intensity
    Return   :
                
    func used:
                
    Warning  :
                
    '''
    def generate_the_sim_fit(self, x_center_list, y_center_list, amplitude_list):
        # ++++++++++++++++++++++++++++++++++++++++ 绘制模拟图像 ++++++++++++++++++++++++++++++++++++++++
        synthetic_image = (np.shape(self.source_data)[1], np.shape(self.source_data)[0])
        source_table = QTable()
        source_table['amplitude'] = amplitude_list
        source_table['x_mean'] = x_center_list
        source_table['y_mean'] = y_center_list
        source_table['x_stddev'] = [4] * len(amplitude_list)
        source_table['y_stddev'] = [4] * len(amplitude_list)
        stars_only = make_gaussian_sources_image(synthetic_image, source_table)
        star_with_noise = stars_only + make_noise_image(synthetic_image, distribution='poisson', mean=10000., stddev=100.)
        star_with_noise = star_with_noise.astype(np.int32)
        PrimaryHDU = fits.PrimaryHDU(header=self.source_header,data=star_with_noise)
        
        if not os.path.exists(self.sim_fit_path):
            os.makedirs(self.sim_fit_path)
        PrimaryHDU.writeto(os.path.join(self.sim_fit_path, self.sim_fit_name), overwrite=True)
        
        pass
    
    
    
    '''
    Function :
                生成背景恒星的信息
    Description :
                
    Edition  :  Huang Hao/2023.09.13/
    Log      :
    Input    :
                
    Return   :
                
    func used:
                
    Warning  :
                
    '''
    def generate_bkg_star_info(self, asteroid_ra_prior_deg, asteroid_dec_prior_deg, 
                               scale_low_am, scale_high_am, astrometry_radius_deg, gaia_radius_am,
                               input_gaia_data=False, gaia_query_data = None ):
        # # ++++++++++++++++++++++++++++++++++++++++ 使用Astrometry进行提取并生成背景星交叉星表 ++++++++++++++++++++++++++++++++++++++++
        path_this_file = os.getcwd()
        # ========== 转换工作路径 ==========
        os.chdir(self.sim_fit_path)
        # ========== 解算==========
        using_astrometry_net("./",self.sim_fit_name,
                            ra_prior_deg = asteroid_ra_prior_deg, dec_prior_deg = asteroid_dec_prior_deg,
                            scale_low_am = scale_low_am, scale_high_am = scale_high_am, 
                            radius_deg= astrometry_radius_deg, output_file_path_to="./astrometry_net_output/")
        # ========== 转换工作路径 ==========
        os.chdir(path_this_file)
        
        
        corr_file_test = corr_file(corr_file_path=os.path.join(self.sim_fit_path, "astrometry_net_output/"),
                                   corr_file_name=self.sim_fit_name.split(".")[0]+".corr")
        # corr_array = corr_file_test.generate_corr_array()
        gaia_query_data =  corr_file_test.cross_corr_gaia(asteroid_ra_prior_deg,asteroid_dec_prior_deg,gaia_radius_am, self.cross_gaia_path_name, self.observed_jd,
                                       input_gaia_data=input_gaia_data, gaia_query_data_input=gaia_query_data)
        
        return gaia_query_data

    
    '''
    Function :
                根据背景星信息计算小行星的真实坐标并生成MPC格式的报告
    Description :
                
    Edition  :  Huang Hao/2023.09.13/
    Log      :
    Input    :
                
    Return   :
                
    func used:
                
    Warning  :
                MPC报告生成的格式中最开始小行星的编号需要更改         
    '''
    def calculate_asteroid_coordinate_mpc_report(self, asteroid_ra_prior_deg, asteroid_dec_prior_deg, asteroid_x_pix, asteroid_y_pix, obs_id, plate_model_order = 2, ):
        # ++++++++++++++++++++++++++++++++++++++++ 计算畸变 ++++++++++++++++++++++++++++++++++++++++
        
        gaia_pd = pd.read_csv(self.cross_gaia_path_name)
        ra_real_list = list(gaia_pd["ra_real"])
        dec_real_list = list(gaia_pd["dec_real"])
        x_field_list = list(gaia_pd["field_x"])
        y_field_list = list(gaia_pd["field_y"])

        
        ra_deg_center = asteroid_ra_prior_deg; dec_deg_center = asteroid_dec_prior_deg
        # ========== 模型畸变 ==========
        xy2standard_const_array_order, standard2xy_const_array_order = \
        calculate_distortion_convert(ra_center_deg=ra_deg_center, dec_center_deg=dec_deg_center,
                                    ra_deg_list=list(ra_real_list), dec_deg_list=list(dec_real_list),
                                    x_pix_list=list(x_field_list), y_pix_list=list(y_field_list),
                                    plat_const_order= plate_model_order)

        
        # # ++++++++++++++++++++++++++++++++++++++++ 计算恒星的反算精度 ++++++++++++++++++++++++++++++++++++++++
        # for i in range(len(ra_real_list)):
        #     ra_real = ra_real_list[i]
        #     dec_real = dec_real_list[i]
        #     x,y = distrotion_spherical2xy(standard2xy_const_array_order, plate_model_order, 
        #                                   ra_real, dec_real, ra_deg_center, dec_deg_center)
        #     # print("No. %d pixel convert - pixel field\n dx = %.3f dy = %.3f"%(i ,x-x_field_list[i], y-y_field_list[i]))
            

        # ++++++++++++++++++++++++++++++++++++++++ 计算小行星坐标 ++++++++++++++++++++++++++++++++++++++++
        
        x,y = distrotion_spherical2xy(standard2xy_const_array_order, plate_model_order, asteroid_ra_prior_deg, asteroid_dec_prior_deg, ra_deg_center, dec_deg_center)
        
        x_theory = x; y_theory = y
        x = int(x); y = int(y)
        # print("theory:",x_theory, y_theory)
        # ++++++++++++++++++++++++++++++++++++++++ 裁剪图像 并生成新的图像++++++++++++++++++++++++++++++++++++++++
        sub_source_img = self.source_data[y-30: y+31, x-30:x+31]
        PrimaryHDU = fits.PrimaryHDU(data=sub_source_img)
        new_fit_path = os.path.join(self.fit_path, "streak_result/")
        if not os.path.exists(new_fit_path):
            os.makedirs(new_fit_path)
        PrimaryHDU.writeto(os.path.join(new_fit_path,"%s_sub_asteroid.fits"%self.fit_name_no_suffix), overwrite=True)
        
        ra_new_deg, dec_new_deg =  distrotion_xy2spherical(xy2standard_const_array_order, plate_model_order, asteroid_x_pix, asteroid_y_pix, ra_deg_center, dec_deg_center)
        # print((ra-ra_horizon)*3600*np.cos(np.radians(dec_horizon)), (dec-dec_horizon)*3600)
        
        
        
        
        # 转换成MPC时间格式
        date_time_utc = Time(self.middle_time, format="unix", scale="utc").datetime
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
        
        mpc_report_line = "k9219        KC%04d %02d %9.6f%02d %02d %05.2f %+02d %02d %4.1f                      %s"%\
                            (year, month, day, ra_h, ra_m, ra_s, dec_d, dec_m, dec_s, obs_id)
        
        dracosd_as = (ra_new_deg - asteroid_ra_prior_deg)*3600*np.cos(np.radians(dec_new_deg))
        ddec_as = (dec_new_deg - asteroid_dec_prior_deg)*3600
        
        # print(FILE_NAME+"utc",middle_time_isot_utc)
        # print(FILE_NAME+"ra dec horizon",ra_deg, dec_deg)
        # print(FILE_NAME+"ra dec ast",ra_new_deg, dec_new_deg)
        print("Fit Path Name: %s"%(self.fit_path_name))
        print("Time: %s"%(date_time_utc))
        return dracosd_as, ddec_as, ra_new_deg, dec_new_deg, mpc_report_line, x_theory, y_theory
        




if __name__ == "__main__":
    # asteroid_ra_prior_deg_list = [197.26907; asteroid_dec_prior_deg_list = [51.93674
    # asteroid_x_pix_list = [1046; asteroid_y_pix_list = [1008.5
    # fit_path = "./../../test/ccd_astrometry/"
    # fit_name = "202303250103_PHOTTARGET_2016HO3_Free_Free_Free.fit"
    # # ++++++++++++++++++++++++++++++++++++++++ 输入图片信息并计算相关统计量 ++++++++++++++++++++++++++++++++++++++++
    # fit_num_103 = streak_image(fit_path, fit_name)
    # # ++++++++++++++++++++++++++++++++++++++++ 步骤一：寻找peak point ++++++++++++++++++++++++++++++++++++++++
    # peak_tbl = fit_num_103.find_peak_point()
    # # ++++++++++++++++++++++++++++++++++++++++ 步骤二：寻找条纹并定心 ++++++++++++++++++++++++++++++++++++++++
    # x_center_list, y_center_list, amplitude_list = fit_num_103.find_streak_centroid(criterion_n=151, criterion_d=50, peak_tbl = peak_tbl)
    # # ++++++++++++++++++++++++++++++++++++++++ 生成新的模拟图像并返回每颗星的坐标以及强度 ++++++++++++++++++++++++++++++++++++++++
    # fit_num_103.generate_the_sim_fit(x_center_list, y_center_list, amplitude_list)
    # # ++++++++++++++++++++++++++++++++++++++++ 生成背景恒星的信息 ++++++++++++++++++++++++++++++++++++++++
    # fit_num_103.generate_bkg_star_info(asteroid_ra_prior_deg, asteroid_dec_prior_deg, 1, 10, 2, 4.5)
    # # ++++++++++++++++++++++++++++++++++++++++ 根据背景星信息计算小行星的真实坐标并生成MPC格式的报告 ++++++++++++++++++++++++++++++++++++++++
    # dracosd_as, ddec_as, ra_new_deg, dec_new_deg, mpc_report_line = \
    # fit_num_103.calculate_asteroid_coordinate_mpc_report(asteroid_ra_prior_deg, asteroid_dec_prior_deg, 
    #                                                      asteroid_x_pix, asteroid_y_pix, "327", plate_model_order = 2)
    # print(dracosd_as, ddec_as, mpc_report_line)
    pass