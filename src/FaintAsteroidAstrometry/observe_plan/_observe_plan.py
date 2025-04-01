'''
Author: ironlionwgHH huanghao_bnu@163.com
Date: 2024-01-09 14:44:33
LastEditors: HuangHao ironlionwg@outlook.com
LastEditTime: 2025-02-20 23:03:56
Description: 

Copyright (c) 2024 by ironlionwgHH huanghao_bnu@163.com, All Rights Reserved. 
'''

import os
import numpy as np
import pandas as pd
from datetime import datetime, timedelta
from matplotlib import pyplot as plt
import matplotlib.dates as mdates

from FaintAsteroidAstrometry.horizon._horizon_file_process import HorizonFile

# 如果是一整年那么主要去生成星等、天空背景移动速率等，使用一小时间隔的文件
# 如果是一个月的话，生成每天的观测星等、高度、仰角、TOM等信息，使用1min的间隔
'''
Class    :
            
Description:
            输入的星历文件时间系统是UTC
Edition  :  黄皓/2024.01.09/
Log      :
            2024.02.29      增加是否为彗星的选项，并且对应的全部视星等为"    T-mag"
            2024.03.02      增加输出望远镜观测历表功能，目前只有兴隆216的输出格式
__init__ :
            obj_str             str         e.g. "2016HO3","str"   
            obj_number          int         e.g. id of small body
            observatory         str         台站名称
            air_influence       bool        是否考虑大气影响
            time_zone           int         时区
            eph_file_path       str         星历文件路径
            eph_file_name       str         
            input_eph_type      str         输入历表的类型，目前为Horizon下载，后续可以自己添加额外的类型
            input_eph_time_type             输入历表时间，e.g. 年："Y", 月:"M"
            input_eph_step      int         输入历表时间间隔(s)
Method   :
            
Warning  :
            
'''
class SmallBosyObservePlan():
    def __init__(self, obj_str : str, obj_number : int, 
                 observatory : str, air_influence : bool, time_zone: int, 
                 eph_file_path : str, eph_file_name : str,
                 input_eph_time_type : str, input_eph_step : int, input_eph_type : str = "Horizon",
                 whether_comet: bool =  False) -> None:
        self.observatory_list = ["Muztag_4m", "Xinglong_216"]
        self.input_eph_type_list = ["Horizon"]
        self.input_eph_time_type_list = ["Y", "M"]
        # ++++++++++++++++++++++++++++++++++++++++ 目标天体 ++++++++++++++++++++++++++++++++++++++++
        self.obj_str = obj_str
        self.obj_number = obj_number
        self.whether_comet = whether_comet
        
        # ++++++++++++++++++++++++++++++++++++++++ 观测信息 ++++++++++++++++++++++++++++++++++++++++
        self.observatory = observatory
        if self.observatory not in self.observatory_list:
            raise ValueError("Please check the 'observatory' param is in \"%s\""%(", ".join(self.observatory_list)))
        # if self.observatory == "Muztag_4m":
        #     print("Warning: Please check the eph time is UTC+8 and Provide the same file for Sun!!!!!")
        self.time_zone = time_zone
        self.air_influence = air_influence
        
        # ++++++++++++++++++++++++++++++++++++++++ 历表信息 ++++++++++++++++++++++++++++++++++++++++
        self.input_eph_type = input_eph_type
        if self.input_eph_type not in self.input_eph_type_list:
            raise ValueError("Please check the 'input_eph_type' param is in \"%s\""%(", ".join(self.input_eph_type_list)))
        self.input_eph_time_type = input_eph_time_type
        if self.input_eph_time_type not in self.input_eph_time_type_list:
            raise ValueError("Please check the 'input_eph_time_type' param is in \"%s\""%(", ".join(self.input_eph_time_type_list)))
        self.input_eph_step = input_eph_step
        # ========== 历表位置 ==========
        self.eph_file_path = eph_file_path
        self.eph_file_name = eph_file_name
        self.eph_file_path_name = os.path.join(self.eph_file_path, self.eph_file_name)
        
        self.horizon_df = HorizonFile(file_path=self.eph_file_path, file_name=eph_file_name).read_horizon_data()
        
        # ========== 详细信息 ==========
        self.time_utc = self.horizon_df[' Date__(UT)__HR:MN:SC.fff']
        self.time_julian = self.horizon_df[' Date_________JDUT']
        self.ra_ICRF = self.horizon_df[' R.A._(ICRF)']
        self.dec_ICRF = self.horizon_df[' DEC_(ICRF)']
        self.ra_apprent = self.horizon_df[' R.A._(a-app)']
        self.dec_apprent = self.horizon_df[' DEC_(a-app)']
        if not self.whether_comet:
            self.ap_mag = self.horizon_df['    APmag']
            print("The mag is not for comet!")
        else:
            self.ap_mag = self.horizon_df['    T-mag']
            print("The mag is for comet!")
        # self.delta = self.horizon_df['             delta']
        self.moon_angle = self.horizon_df['  T-O-M']
        # self.phase_angle = self.horizon_df['       phi']
        self.sky_motion = self.horizon_df['  Sky_motion']
        if not self.air_influence:
            self.az = self.horizon_df[' Azi_(a-app)']
            self.ele = self.horizon_df[' Elev_(a-app)']
            self.air_influence_str = "airless"
        else:
            self.az = self.horizon_df[' Azi_(r-app)']
            self.ele = self.horizon_df[' Elev_(r-app)']
            self.air_influence_str = "air"
        
        
        # ++++++++++++++++++++++++++++++++++++++++ 将时间转为对应时区的时间并且将日期和原有的数据写到一个新的dataframe中，方便后续筛选 ++++++++++++++++++++++++++++++++++++++++
        new_time_zone_horizon_df = self.horizon_df.copy(deep=True)
        time_list = list(self.time_utc)
        for time_list_num in range(len(time_list)):
            utc_isot = time_list[time_list_num]
            utc_iso = "%s %s"%(utc_isot[:12], utc_isot[-12:])
            time_list[time_list_num] = utc_iso
            pass
        time_utc_df = pd.to_datetime(time_list) 
        time_zone_list = []
        day_num_list = []
        month_num_list = []
        for i in range(len(time_utc_df)):
            time_zone_list.append(time_utc_df[i]+timedelta(hours=time_zone))
            day_num = str(time_utc_df[i]+timedelta(hours=time_zone))[8:10]
            day_num_list.append(int(day_num))
            month_num = str(time_utc_df[i]+timedelta(hours=time_zone))[5:7]
            month_num_list.append(int(month_num))
        new_time_zone_horizon_df.insert(new_time_zone_horizon_df.shape[1], 'time_zone_utc', time_zone_list)
        new_time_zone_horizon_df.insert(new_time_zone_horizon_df.shape[1], 'day_num', day_num_list)
        new_time_zone_horizon_df.insert(new_time_zone_horizon_df.shape[1], 'month_num', month_num_list)
        self.new_time_zone_horizon_df = new_time_zone_horizon_df
        pass
    
    def draw_year_info(self, fig_path: str, fig_name: str):
        if self.input_eph_time_type != "Y":
            raise ValueError("Please check the 'input_eph_time_type' param is \"Y\" when use the 'draw_year_info' function")
        else:
            # ++++++++++++++++++++++++++++++++++++++++ 横坐标时间列表(utc iso格式) ++++++++++++++++++++++++++++++++++++++++
            time_list = list(self.time_utc)
            for time_list_num in range(len(time_list)):
                utc_isot = time_list[time_list_num]
                utc_iso = "%s %s"%(utc_isot[:12], utc_isot[-12:])
                time_list[time_list_num] = utc_iso
                pass
            time_draw_list = pd.to_datetime(time_list)
            # ++++++++++++++++++++++++++++++++++++++++ 绘制星等、天空背景移动速率随时间的变化 ++++++++++++++++++++++++++++++++++++++++
            size_legend = 13; size_title = 15; size_label = 15; size_tick = 15
            font_legend = {'family' : 'Times New Roman',
                        'weight' : 'heavy',
                        'size'   : size_legend,}
            font_title = {'family' : 'Times New Roman',
                        'weight' : 'heavy',
                        'size'   : size_title,}
            font_label = {'family' : 'Times New Roman',
                        'weight' : 'heavy',
                        'size'   : size_label,}
            font_tick = {'family' : 'Times New Roman',
                            'weight' : 'heavy',
                            'size'   : size_tick,}
            # # ========== 生成画布 ==========
            fig,ax = plt.subplots(1,1,figsize=(10,4),sharex="all")
            plt.subplots_adjust(hspace=0)

            # ========== 绘制视星等 ==========
            ln1 = ax.plot(time_draw_list,self.ap_mag,lw=2, label="V mag")
            ax.tick_params(axis='both',direction="in",labelsize=14)
            ax.set_ylabel("V mag",fontdict=font_label)
            ax.set_xlabel("Time/Month-Day",fontdict=font_label)
            # ========== 绘制移动速度 ==========
            ax2 = ax.twinx()
            ln2 = ax2.plot(time_draw_list,self.sky_motion,lw=1, label="Sky motion", c="orange")
            ax2.tick_params(axis='both',direction="in",labelsize=14)
            ax2.set_ylabel("Sky motion/\"",fontdict=font_label)

            
            # ========== 根据使用数据的天数不同设置横轴不同的标签时间间隔 ==========    
            ax.xaxis.set_major_locator(mdates.MonthLocator())
            ax.xaxis.set_major_formatter(mdates.DateFormatter('%m-%d'))
            # ========== 坐标轴刻度字体设置 ==========
            # 星等
            x1_label = ax.get_xticklabels() 
            [x1_label_temp.set_fontname('Times New Roman') for x1_label_temp in x1_label]
            [x1_label_temp.set_fontweight('bold') for x1_label_temp in x1_label]
            y1_label = ax.get_yticklabels() 
            [y1_label_temp.set_fontname('Times New Roman') for y1_label_temp in y1_label]
            [y1_label_temp.set_fontweight('bold') for y1_label_temp in y1_label]
            # 移动速度
            y1_label = ax2.get_yticklabels() 
            [y1_label_temp.set_fontname('Times New Roman') for y1_label_temp in y1_label]
            [y1_label_temp.set_fontweight('bold') for y1_label_temp in y1_label]
            
            # ========== 图例控制 ==========
            ln = ln1 + ln2
            labs = [l.get_label() for l in ln]
            ax.legend(ln, labs, loc="lower center", fontsize=14, ncol=2, prop=font_legend)
            ax.grid()

            if not os.path.exists(fig_path):
                os.makedirs(fig_path)
            fig_path_name = os.path.join(fig_path, fig_name)
            plt.savefig(fig_path_name,bbox_inches="tight",dpi=1000)
            # plt.savefig("%s.svg"%(self.obj_str),format="svg",bbox_inches="tight",dpi=1000)
            plt.close()
            pass
        pass
    
    def draw_one_day_info(self, month_num: int, month_abbr: str, day_num: int,
                          ele_limit: float, begin_time_hour: float, end_time_hour: float,
                          fig_path: str):
        '''
        Function :
                    
        Description :
                    通过每月1min间隔的历表绘制指定日期的观测数据
        Edition  :  Huang Hao/2024.01.11/
        Log      :
        Input    :
                    self
                    ele_limit           float       elevation limit(degree)
                    day_num             int         绘制月份对应日期的结果
                    begin_time_hour     float       begin observation time at observatory(hour 对应设定的时区)
                    end_time_hour       float       end observation time at observatory(hour 对应设定的时区)
        Return   :
                    
        func used:
                    
        Warning  :
                    
        '''
        time_zone = self.time_zone
        if self.input_eph_time_type != "M":
            raise ValueError("Please check the 'input_eph_time_type' param is \"M\" when use the 'draw_one_day_info' function")
        else:
            # ++++++++++++++++++++++++++++++++++++++++ 筛选指定日期的数据 ++++++++++++++++++++++++++++++++++++++++
            df_one_day = self.new_time_zone_horizon_df[self.new_time_zone_horizon_df["day_num"] == day_num]
            df_one_day = df_one_day[df_one_day["month_num"] == month_num]   #目的是防止出现不同月份的同一个日期整数
            time_iso_list = list(df_one_day["time_zone_utc"])
            day_str = str(time_iso_list[0])[:10]
            time_draw_df = pd.to_datetime(time_iso_list)
            # ++++++++++++++++++++++++++++++++++++++++ 绘制结果 ++++++++++++++++++++++++++++++++++++++++
            #Judge whether the hour of observation is valid
            #Can't exceed (0,24)
            if begin_time_hour < 0 or begin_time_hour > 24:
                raise ValueError("Begin_time_hour should between 0-24")
            if end_time_hour < 0 or end_time_hour > 24:
                raise ValueError("End_time_hour should between 0-24")
            #Can't be equal 
            if begin_time_hour == end_time_hour:
                raise ValueError("Begin time and End time can't be equal!")
            #================================================================================#
            #Generate new path to output the figure
            if not os.path.exists(fig_path):
                os.makedirs(fig_path)
            #================================================================================#
            #Draw the az & ele every day
            size_legend = 13; size_title = 15; size_label = 15; size_tick = 15; size_cb = 10
            font_legend = {'family' : 'Times New Roman',
                        'weight' : 'heavy',
                        'size'   : size_legend,}
            font_title = {'family' : 'Times New Roman',
                        'weight' : 'heavy',
                        'size'   : size_title,}
            font_label = {'family' : 'Times New Roman',
                        'weight' : 'heavy',
                        'size'   : size_label,}
            font_tick = {'family' : 'Times New Roman',
                            'weight' : 'heavy',
                            'size'   : size_tick,}
            font_cb = {'family' : 'Times New Roman',
                        'weight' : 'heavy',
                        'size'   : size_cb,
                        }
            num = 0
            
            fig, ax = plt.subplots(2, 1, figsize = (8,5), sharex = True)
            plt.subplots_adjust(hspace=0.1,wspace=0)

            if not self.whether_comet:
                ap_mag = df_one_day['    APmag']
            else:
                ap_mag = df_one_day['    T-mag']
            delta = df_one_day['             delta']
            moon_angle = df_one_day['  T-O-M']
            moon_illu = df_one_day[" MN_Illu%"]
            if not self.air_influence:
                az = df_one_day[' Azi_(a-app)']
                ele = df_one_day[' Elev_(a-app)']
            else:
                az = df_one_day[' Azi_(r-app)']
                ele = df_one_day[' Elev_(r-app)']
            
            time_float_hour = time_draw_df.hour+time_draw_df.minute/60
            # Draw the elevation
            ax[0].plot(time_draw_df, ele, c="k", lw=3)
            ## Draw the elevation limitation area
            ax[0].fill_between(time_draw_df, ele_limit, [0]*len(time_draw_df), 
                            color="grey", alpha=0.7, label = "Elevation restrict area")
            # Draw the time for valid observation
            if begin_time_hour < end_time_hour:
                ax[0].fill_between(time_draw_df, ele, [0]*len(time_draw_df), 
                        where= ((time_float_hour >= begin_time_hour) & (time_float_hour <= end_time_hour)),
                        color="blue", alpha=0.5, label = "Time restrict area")
            else:
                ax[0].fill_between(time_draw_df, ele, [0]*len(time_draw_df), 
                        where=(time_float_hour > begin_time_hour),
                        color="blue", alpha=0.5, label = "Time restrict area")
                ax[0].fill_between(time_draw_df, ele, [0]*len(time_draw_df), 
                                where=(time_float_hour < end_time_hour),
                                color="blue", alpha=0.5)
                
            ax[0].set_ylim((0,90))    #valid ele is smaller than 90 degree
            ax[0].set_yticks([0,30,60,90])
            ax[0].set_ylabel("Elevation /"+r"$\degree$", fontdict=font_label)
            
            # 绘制和月亮之间的夹角
            ax0_twin = ax[0].twinx()
            # ax0_twin.plot(time_draw_df, moon_angle, lw=3,label="TOM")
            cm = plt.cm.get_cmap('RdYlBu')
            sc = ax0_twin.scatter(time_draw_df, moon_angle,\
                                c=moon_illu,s=3,\
                                vmin=0,vmax=100,\
                                cmap=cm,label="TOM")
            ax0_twin.set_ylim(0,180)
            ax0_twin.set_ylabel("TOM /"+r"$\degree$",fontdict=font_label)
            # ax0_twin.legend(prop=font_legend)
            
            
            # 绘制月相colorbar
            #fig 的位置为[0,1]，设置前面4个子图的占的位置为[0,0.8]
            fig.subplots_adjust(bottom=0.15)
            #在原fig上添加一个子图句柄为cbar_ax, 设置其位置为[0.85,0.15,0.05,0.7]
            #colorbar 左 下 宽 高 
            l = 0.13; b = 0.01; w = 0.77; h = 0.02 
            #对应 l,b,w,h；设置colorbar位置；
            rect = [l,b,w,h] 
            cbar_ax = fig.add_axes(rect)
            cb = fig.colorbar(sc, cax = cbar_ax, orientation='horizontal') 
            #设置colorbar标签字体等
            cb.ax.tick_params(labelsize=10)  #设置色标刻度字体大小。
            cb.set_label('Fraction of the lunar disk illuminated / %' ,fontdict=font_cb) #设置colorbar的标签字体及其大小
            
            
            
            # ========== 根据使用数据的天数不同设置横轴不同的标签时间间隔 ==========    
            ax[1].xaxis.set_major_locator(mdates.HourLocator(interval = 2))
            ax[1].xaxis.set_major_formatter(mdates.DateFormatter('%H'))
            # Draw the azimuth
            az_hour = az / 15
            ax[1].plot(time_draw_df, az_hour, c="k", lw=3)
            # Draw the time for valid observation
            if begin_time_hour < end_time_hour:
                ax[1].fill_between(time_draw_df, az_hour, [0]*len(time_draw_df), 
                        where= ((time_float_hour >= begin_time_hour) & (time_float_hour <= end_time_hour)),
                        color="blue", alpha=0.5, label="Time restrict area")
            else:
                ax[1].fill_between(time_draw_df, az_hour, [0]*len(time_draw_df), 
                        where=(time_float_hour > begin_time_hour),
                        color="blue", alpha=0.5, label = "Time restrict area")
                ax[1].fill_between(time_draw_df, az_hour, [0]*len(time_draw_df), 
                                where=(time_float_hour < end_time_hour),
                                color="blue", alpha=0.5)
            ax[1].set_xlabel("Hour (UTC%+d)"%(time_zone), fontdict=font_label)
            ax[1].set_ylabel("Azimuth / hour", fontdict=font_label)
            ax[1].set_ylim((0,24))    #valid ele is smaller than 24 hour
            ax[1].set_yticks([0,6,12,18,24])
            # 绘制星等值
            ax1_twin = ax[1].twinx()
            ax1_twin.plot(time_draw_df, ap_mag, lw=3,label="V mag", c="g")
            ax1_twin.set_ylim(float(list(ap_mag)[0])-1, float(list(ap_mag)[0])+1)
            ax1_twin.set_ylabel("V mag",fontdict=font_label)
            
            
            
            #初始化labels和线型数组
            lines=[]
            labels=[]
            for sub_ax in [ax[0], ax0_twin]:
                #通过循环获取线型和labels
                axLine, axLabel = sub_ax.get_legend_handles_labels()
                lines.extend(axLine)
                labels.extend(axLabel)
            #设置图例和调整图例位置
            ax[0].legend(lines, labels,loc='upper left',
                    ncol=3,prop=font_legend)
            
            #初始化labels和线型数组
            lines=[]
            labels=[]
            for sub_ax in [ax[1], ax1_twin]:
                #通过循环获取线型和labels
                axLine, axLabel = sub_ax.get_legend_handles_labels()
                lines.extend(axLine)
                labels.extend(axLabel)
            #设置图例和调整图例位置
            ax[1].legend(lines, labels,loc='upper left',
                    ncol=2,prop=font_legend)
            
            for sub_ax in list(ax)+[ax0_twin,ax1_twin]:
                # sub_ax.legend(prop = font_legend, loc = "upper right")
                sub_ax.tick_params(axis='both',direction="in",labelsize = size_tick, top = True)
                # ========== 坐标轴刻度字体设置 ==========
                x1_label = sub_ax.get_xticklabels() 
                [x1_label_temp.set_fontname('Times New Roman') for x1_label_temp in x1_label]
                [x1_label_temp.set_fontweight('bold') for x1_label_temp in x1_label]
                y1_label = sub_ax.get_yticklabels() 
                [y1_label_temp.set_fontname('Times New Roman') for y1_label_temp in y1_label]
                [y1_label_temp.set_fontweight('bold') for y1_label_temp in y1_label]
                sub_ax.grid(axis="x", c = 'k', ls = "--")
                
            
    
            fig_name_no_suffix = "%s_%s_at_%s_az_ele_%s"%\
                                 (self.obj_str, self.observatory, day_str,self.air_influence_str)
            fig_title = "%s %s at %s Az & Ele (%s)"%\
                        (self.obj_str, self.observatory, day_str,self.air_influence_str)
            ax[0].set_title(fig_title, fontdict=font_title)
            plt.savefig(os.path.join(fig_path,"%s.png"%(fig_name_no_suffix)), bbox_inches = "tight", dpi = 1000)
            plt.close()
        pass
    
    
    
    def write_one_day_info(self, month_num: int, month_abbr: str, day_num: int,
                          ele_limit: float, vmag_limit: float, begin_time_hour: float, end_time_hour: float):
        '''
        Function :
                    
        Description :
                    根据星等数值、仰角限制、月份及日期输出每天可以观测的时间段
        Edition  :  Huang Hao/2024.01.11/
        Log      :
        Input    :
                    self
                    ele_limit           float       elevation limit(degree)
                    day_num             int         绘制月份对应日期的结果
                    begin_time_hour     float       begin observation time at observatory(hour 对应设定的时区)
                    end_time_hour       float       end observation time at observatory(hour 对应设定的时区)
        Return   :
                    
        func used:
                    
        Warning  :
                    
        '''
        if self.input_eph_time_type != "M":
            raise ValueError("Please check the 'input_eph_time_type' param is \"M\" when use the 'print_one_day_info' function")
        else:
            # ++++++++++++++++++++++++++++++++++++++++ 筛选指定日期的数据 ++++++++++++++++++++++++++++++++++++++++
            df_one_day = self.new_time_zone_horizon_df[self.new_time_zone_horizon_df["day_num"] == day_num]
            df_one_day = df_one_day[df_one_day["month_num"] == month_num]   #目的是防止出现不同月份的同一个日期整数
            
            # ========== 筛选可观测时间 ==========
            time_iso_list = list(df_one_day["time_zone_utc"])
            time_df = pd.to_datetime(time_iso_list)
            time_float_hour = time_df.hour+time_df.minute/60
            df_one_day.insert(df_one_day.shape[1], 'float_hour', time_float_hour)
            if begin_time_hour < end_time_hour:
                df_time_limit = df_one_day[(df_one_day['float_hour'] >= begin_time_hour) &\
                                           (df_one_day['float_hour'] <= end_time_hour)]
            else:
                df_time_limit = df_one_day[(df_one_day['float_hour'] >= begin_time_hour) |\
                                           (df_one_day['float_hour'] <= end_time_hour)]
            df_filt = df_time_limit
            # ========== 视星等 ==========
            if not self.whether_comet:
                df_filt = df_filt[df_filt["    APmag"] <= vmag_limit]
            else:
                df_filt = df_filt[df_filt["    T-mag"] <= vmag_limit]
            # ========== 高度角 ==========
            if not self.air_influence:
                df_filt = df_filt[df_filt[" Elev_(a-app)"] >= ele_limit]
            else:
                df_filt = df_filt[df_filt[" Elev_(r-app)"] >= ele_limit]
            
            if len(df_filt) != 0:
                time_iso_list = list(df_filt["time_zone_utc"])
                # ++++++++++++++++++++++++++++++++++++++++ 计算星等值及月球夹角、月相等信息 ++++++++++++++++++++++++++++++++++++++++
                # ========== 取当天零点时刻的数值 ==========
                if not self.whether_comet:
                    v_mag_value = list(df_filt["    APmag"])[0]
                else:
                    v_mag_value = list(df_filt["    T-mag"])[0]
                distance_value = list(df_filt["             delta"])[0]
                sky_motion_value = list(df_filt["  Sky_motion"])[0]
                TOM_value = list(df_filt["  T-O-M"])[0]
                ill_value = list(df_filt[" MN_Illu%"])[0]
                ele_value = list(df_filt[" Elev_(a-app)"])
                ele_max_index = int(np.where(ele_value == np.max(ele_value))[0][0])
                
                # ++++++++++++++++++++++++++++++++++++++++ 计算可观测的时间段 ++++++++++++++++++++++++++++++++++++++++
                sector_num = 0
                output_str = ""
                for utc_time_cycle_num in range(len(time_iso_list)):
                    if utc_time_cycle_num == 0:
                        utc_time_old = time_iso_list[0]
                        output_str += str(utc_time_old)[-8:]
                        pass
                    elif utc_time_cycle_num == len(time_iso_list) - 1:
                        output_str += "-"
                        output_str += str(time_iso_list[utc_time_cycle_num])[-8:]
                    else:
                        utc_time_new = time_iso_list[utc_time_cycle_num]
                        if (utc_time_new - utc_time_old).seconds == 60:
                            utc_time_old = utc_time_new
                            pass
                        else:
                            output_str += "-"
                            output_str += str(utc_time_old)[-8:]
                            output_str += "  "
                            sector_num += 1
                            output_str += str(utc_time_new)[-8:]
                            utc_time_old = utc_time_new
                            pass
                        pass
                    pass
                
                output_str_final = "%s-%s;%s;%.2f;%.5f;%.2f;%.2f;%.2f;%s"%\
                            (str(month_num).zfill(2),str(day_num).zfill(2),output_str,\
                            v_mag_value, distance_value, sky_motion_value, TOM_value, ill_value,
                            time_iso_list[ele_max_index])
                return output_str_final
            
            else:
                output_str_final = "%s-%s;%s;%.2f;%.5f;%.2f;%.2f;%.2f;%.2f"%\
                            (str(month_num).zfill(2),str(day_num).zfill(2),"-",\
                            -1,-1,-1,-1,-1,-1)
                return output_str_final
                
        
        
    
    def write_every_day_eph_file_in_observatory_asteroid_format(self, output_eph_file_path:str,
                                                                year_num:int, month_abbr: str, month_num: int):
        '''
        Method      :   Write everyday eph file in xinglong asteroid format
        Version     :   V1 Huang Hao /2024.03.02/
        Log         :   
                        V1: Basic function  /2024.03.02/
                        2024.03.05  将兴隆的输出历表位置改为瞬时非折射的结果
        input       :  
                        self
        return      :   
                        None
        Method used :   
                        read_horizon_data
        ''' 
        #================================================================================#
        #Read every column data
        horizon_data = self.horizon_df
        if self.observatory == "Xinglong_216":
            #================================================================================#
            #Generate new path to output
            if not os.path.exists(output_eph_file_path):
                os.makedirs(output_eph_file_path)
            #================================================================================#
            #Write data in file 1 and file 2
            print("Generate %s observation eph in %s %s at %s !"%(self.obj_str, str(year_num), month_abbr, self.observatory))
            time_ut = np.array(horizon_data[" Date__(UT)__HR:MN:SC.fff"])
            if self.air_influence:
                pass
            else:
                ra_icrs_airless = list(map(float, np.array(horizon_data[" R.A._(a-app)"])))
                dec_icrs_airless = list(map(float, np.array(horizon_data[" DEC_(a-app)"])))
            num = 0
            for i in range(len(time_ut)):
                utc_hour_str = time_ut[i].split(":")[0][-2:]
                utc_minute_str = time_ut[i].split(":")[1]
                utc_second_str = time_ut[i].split(":")[2]
                #Generate eph file everyday
                if num % 1440 == 0:
                    if self.air_influence:
                        file1_name = "%s_%s_%s_%s_1.txt"%(self.observatory, self.obj_str, time_ut[i][1:12], "air")
                    else:
                        file1_name = "%s_%s_%s_%s_1.txt"%(self.observatory, self.obj_str, time_ut[i][1:12], "airless")
                    file1_path_name = os.path.join(output_eph_file_path, file1_name)
                    output_file_1 = open(file1_path_name,"w")
                    output_file_1.write("%s %d %s %s 0.0 0.0\n"%(self.obj_str, year_num, str(month_num).zfill(2), time_ut[i].split("-")[2][:2]))
                    
                    
                    # file2_name = self.obs_root_path+"/"+self.air_influence+"/2/"+\
                    #             self.observatory + "_" + self.obj_number+"_"+time_ut[i][1:12]+"_2.txt"
                    # output_file_2 = open(file2_name,"w")
                    # output_file_2.write(self.obj_number+" "+self.year_str+" "+self.month_str+" "+time_ut[i].split("-")[2][:3]+"0.0 0.0\n")
                
                num += 1
                #file 1 Including time, ra and dec at observatory
                output_file_1.write(utc_hour_str+" "+utc_minute_str+" "+utc_second_str+" ")
                output_file_1.write("%.4f "%(ra_icrs_airless[i]))
                
                if dec_icrs_airless[i] >= 0:
                    output_file_1.write("+%.4f"%(dec_icrs_airless[i])+"\n")
                else:
                    output_file_1.write("%.4f"%(dec_icrs_airless[i])+"\n")

                if num % 1440 == 0:
                    output_file_1.close()
                
                #file 2 Including time, ra and dec, alzimuth and elevation at observatory 
                # output_file_2.write(utc_hour_str+" "+utc_minute_str+" "+utc_second_str+" ")
                # output_file_2.write("%.4f "%(ra_app_airless[i]))
                # if dec_app_airless[i] >= 0:
                #     output_file_2.write("+%.4f"%(dec_app_airless[i]))
                # else:
                #     output_file_2.write("%.4f"%(dec_app_airless[i]))
                # output_file_2.write(" %.4f %.4f\n"%(az_app_airless[i],ele_app_airless[i]))
                
                # if num % 1440 == 0:
                #     output_file_2.close()
            output_file_1.close()
            # output_file_2.close()
        
        # if self.observatory == "Muztag_4m":
        #     time_utc_zone = horizon_data[' Date_(ZONE)_HR:MN:SC.fff']
        #     time_julian = horizon_data[' Date_________JDUT']
        #     ra_ICRF = horizon_data[' R.A._(ICRF)']
        #     dec_ICRF = horizon_data[' DEC_(ICRF)']
        #     ra_apprent = horizon_data[' R.A._(a-app)']
        #     dec_apprent = horizon_data[' DEC_(a-app)']
        #     ap_mag = horizon_data['    APmag']
        #     delta = horizon_data['             delta']
        #     moon_angle = horizon_data['  T-O-M']
        #     phase_angle = horizon_data['       phi']
            
            
        #     if self.air_influence == "airless":
        #         az = horizon_data[' Azi_(a-app)']
        #         ele = horizon_data[' Elev_(a-app)']
        #     else:
        #         az = horizon_data[' Azi_(r-app)']
        #         ele = horizon_data[' Elev_(r-app)']
        #     # ========== generate directory ==========
        #     # if not os.path.exists(self.obs_root_path+"/"+self.air_influence):
        #     if not os.path.exists(os.path.join(self.obs_root_path, self.air_influence)):
        #         os.makedirs(os.path.join(self.obs_root_path, self.air_influence))
                
        #     # ========== Write data into csv file ==========
        #     print("Generate "+ self.obj_str + " observation eph in " + 
        #         self.year_str + " " + self.month_abbr +" at "+ self.observatory +" !")
        #     num = 0
        #     for i in trange(len(time_utc_zone)):
        #         #Generate eph file everyday
        #         if num % 1440 == 0:
        #             file_name = self.obs_root_path+"/"+self.air_influence+"/"+\
        #                         self.observatory + "_" + self.obj_number+"_"+time_utc_zone[i][1:12]+"_UTC_ZONE_%d.eph"%(self.time_zone)
        #             output_file = open(file_name,"w")
        #             output_file.write("%s %s %s 0.0 0.0\n"%(self.year_str, self.month_str,time_utc_zone[i].split("-")[2][:2]))
        #             output_file.write("hr min sec ra[deg] dec[deg] rho[km] az[deg] alt[deg] phase_angle[deg] moon_separation[deg] solar_altitude[deg]\n")
                
        #         num += 1
        #         utc8_hour_str = time_utc_zone[i][13:15]; 
        #         utc8_minute_str = time_utc_zone[i][16:18]; 
        #         utc8_second_str = time_utc_zone[i][19:25]
        #         #file 1 Including time, ra and dec at observatory
        #         output_file.write("%s %s  0.000 %8.4f %+8.4f 448836.8847 %8.4f%8.4f 7.77 4.93 -30.16\n"%
        #                           (utc8_hour_str,utc8_minute_str, ra_apprent[i], dec_apprent[i], az[i], ele[i]))

        #         if num % 1440 == 0:
        #             output_file.close()

        pass
if __name__ == "__main__":
    HO3_2024_plan = SmallBosyObservePlan(obj_str = "2016HO3", obj_number = 469219, 
                                         observatory = "Muztag_4m", air_influence = False, time_zone = 8,
                                         input_eph_time_type = "Y", input_eph_step = 3600,
                                         eph_file_path="./", eph_file_name="horizon_eph_469219_2024_1hour_airless.csv")
    HO3_2024_plan.draw_year_info()
    
    
    VL5_2024_plan = SmallBosyObservePlan(obj_str = "2019VL5", obj_number = 2019000, 
                                         observatory = "Muztag_4m", air_influence = False, time_zone = 8,
                                         input_eph_time_type = "Y", input_eph_step = 3600,
                                         eph_file_path="./", eph_file_name="horizon_eph_2019VL5_2024_1hour_airless.csv")
    
    VL5_2024_plan.draw_year_info()
    
    
    # HO3_2024_03_plan =  SmallBosyObservePlan(obj_str = "2016HO3", obj_number = 469219, 
    #                                          observatory = "Muztag_4m", air_influence = False, time_zone = 8,
    #                                          input_eph_time_type = "M", input_eph_step = 3600,
    #                                          eph_file_path="./", eph_file_name="horizon_eph_469219_2024_03_1min_airless.csv")
    # for day_num in range(1,31):
    #     output_str = HO3_2024_03_plan.write_one_day_info(month_num=3, month_abbr="Mar",day_num=day_num+1,
    #                                     ele_limit=20, vmag_limit=23, begin_time_hour=22, end_time_hour=8.5)
    #     print(output_str)