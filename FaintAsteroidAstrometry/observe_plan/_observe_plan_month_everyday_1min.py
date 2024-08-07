# #================================================================================#
# #                           Version information                                  #
# #                                                                                #
# # Version 1.0    2022.11.10  Basic generate function                             #
# # Version 2.0    2022.11.13  Add plot funtion per night and change to            #
# #                            class coding model                                  # 
# # Version 3.0    2023.02.24  Draw the TOM                                        # 
# #                            Change the write eph function to specific obs format#
# #                                                                                #
# #================================================================================#
# #                             Function                                           #
# #                                                                                #
# # 1.Generate obs ephemerise everday in a whole month at specific observatory     #
# # 2.Draw the azimuth and elevation everyday at specific observatory              # 
# #                                                                                # 
# #================================================================================#
# #                    What data need for horizon eph                              #
# #                                                                                #
# # Model:                Small-bodies                                             #
# # Refraction Model:     No Refraction                                            #
# # Time span             First day 00:00 ~ Next month's first day 00:00           #
# #                       e.g. Nov-01 00:00 ~ Dec-01 00:00                         #
# # Step of the eph:      1 min                                                    #
# # Angle:                Degree                                                   #
# # Elevation cutoff:     -90 degree                                               #   
# # Eph file name:        observatory_name_year_month_airless.csv                  #
# #                       e.g. Muztag_2016HO3_2022_11_airless.csv                  #
# # Eph file path:        ./horizon_eph/                                           #
# #                                                                                #
# #================================================================================#
# #                        File output                                             #
# #                                                                                #
# # In ./Xinglong_observe_eph/ directory                                           #
# #                                                                                #
# #================================================================================#
# #                        Warning!!!!                                             #
# #                                                                                #
# #  The astropy.time module using to convert time scale may download iers file and#
# #  might need VPN in Chinese mainland to do that.                                #
# #                                                                                #
# #================================================================================#
# import numpy as np
# from astropy.time import Time
# import os
# import pandas as pd
# from tqdm import trange
# import sys
# from matplotlib import pyplot as plt


# '''
# Class    :
            
# Description:
            
# Edition  :  黄皓/2023.05.28/
# Log      :
# __init__ :
#             time_zone       int         time zone, if 0, equal to UTC
# Method   :
            
# Warning  :
            
# '''
# class Horizon_small_body_observe_eph_month_1min():
#     def __init__(self, year_str, month_abbr, month_str, obj_str, obj_number, observatory, air_influence,time_zone):
#         self.year_str = year_str
#         self.month_abbr = month_abbr
#         self.month_str = month_str
#         self.obj_str = obj_str
#         self.obj_number = obj_number
#         self.observatory = observatory
#         if self.observatory == "Muztag_4m":
#             print("Warning: Please check the time is UTC+8 and Provide the same file for Sun!!!!!")
#         self.time_zone = time_zone
#         if air_influence not in ['airless','air']:
#             raise ValueError("Please check the 'air_influence' param is '%s' or '%s'"%("air_less","air"))
#         self.air_influence = air_influence
#         #================================================================================#
#         #observatory eph root path
#         self.obs_root_path = os.path.join(observatory+"_observe_eph", obj_str)
#         self.obs_root_path = os.path.join(self.obs_root_path, year_str)
#         self.obs_root_path = os.path.join(self.obs_root_path, month_abbr)
        
#     '''
#     Method      :   Read Horizon eph data
#     Version     :   V1 Huang Hao /2022.11.13/
#     Log         :   
#                     V1: Basic function  /2022.11.13/
#     input       :  
#                     self
#     return      :   
#                     horizon_data    DataFrame(pandas)   DataFram format of Horizon eph data
#     Method used :   
#                     None
#     '''
#     def read_horizon_data(self):
#         #================================================================================#
#         #Read Horizon eph data
#         horizon_file_name = self.observatory + "_" + self.obj_str + "_" + self.year_str +\
#                             "_" + self.month_str + "_"+self.air_influence+".csv"
#         with open('./horizon_eph/'+horizon_file_name, 'r') as horizon_file:
#             #根据$$SOE和$$EOE确定skiprows和nrows
#             horizon_file_list = horizon_file.readlines()
#             skiprows = horizon_file_list.index("$$SOE\n")
#             nrows = horizon_file_list.index("$$EOE\n")
#             label_list = horizon_file_list[skiprows-2].split(",")  #每列对应的标签
#             #label出现空格或最后的换行符时dataframe重命名列标签会报错，因此要进行更改
#             #对于Horizon历表文件是这样的，因为每一行最后会有一个额外的","
#             blank_num = 0
#             for i in range(len(label_list)):
#                 if label_list[i] == " " or label_list[i] == "\n":
#                     blank_num += 1
#                     label_list[i] = "Blank"+str(blank_num)
#             pass
#         nrows = nrows - skiprows - 1 - 1 #第一个-1是为了计算共有多少条数据，第二个-1是为了去掉最后一条在下个月第一天的数据
#         skiprows += 1

#         #nrows是指读取文件的行数
#         horizon_data = pd.read_csv("./horizon_eph/"+horizon_file_name, header=None,
#                                 engine='python',skiprows=skiprows, nrows=nrows)
#         horizon_data.columns = label_list
        
#         return horizon_data
    
#     '''
#     Method      :   Generate observation eph and drwa az & ele info at Xinglong obs.
#     Version     :   V1 Huang Hao /2022.11.13/
#     Log         :   
#                     V1: Basic function  /2022.11.13/
#     input       :  
#                     self
#     return      :   
#                     None
#     Method used :   
#                     write_every_day_eph_file_in_xinglong_asteroid_format
#                     draw_every_day_eph_pic_in_xinglong_asteroid_info
#                     write_xinglong_read_me_file
#     '''
#     def generate_observatory(self):
#         self.write_every_day_eph_file_in_observatory_asteroid_format()
#         self.draw_every_day_eph_pic_in_observatory_asteroid_info()
#         self.write_observatory_readme_file()
        
    
#     '''
#     Method      :   Write everyday eph file in xinglong asteroid format
#     Version     :   V1 Huang Hao /2022.11.13/
#     Log         :   
#                     V1: Basic function  /2022.11.13/
#     input       :  
#                     self
#     return      :   
#                     None
#     Method used :   
#                     read_horizon_data
#     ''' 
#     def write_every_day_eph_file_in_observatory_asteroid_format(self):
#         #================================================================================#
#         #Read every column data
#         horizon_data = self.read_horizon_data()
    
        
#         if self.observatory == "Xinglong":
#             #================================================================================#
#             #Generate new path to output
#             if not os.path.exists(self.obs_root_path+"/"+self.air_influence+"/1/"):
#                 os.makedirs(self.obs_root_path+"/"+self.air_influence+"/1/")
#             if not os.path.exists(self.obs_root_path+"/"+self.air_influence+"/2/"):
#                 os.makedirs(self.obs_root_path+"/"+self.air_influence+"/2/")
            
            
            
#             #================================================================================#
#             #Write data in file 1 and file 2
#             print("Generate "+ self.obj_str + " observation eph in " + 
#                 self.year_str + " " + self.month_abbr +" at "+ self.observatory +" !")
#             num = 0
#             for i in trange(len(time_ut)):
#                 #Generate eph file everyday
#                 if num % 1440 == 0:
#                     file1_name = self.obs_root_path+"/"+self.air_influence+"/1/"+\
#                                 self.observatory + "_" + self.obj_number+"_"+time_ut[i][1:12]+"_1.txt"
#                     file2_name = self.obs_root_path+"/"+self.air_influence+"/2/"+\
#                                 self.observatory + "_" + self.obj_number+"_"+time_ut[i][1:12]+"_2.txt"
#                     output_file_1 = open(file1_name,"w")
#                     output_file_1.write(self.obj_number+" "+self.year_str+" "+self.month_str+" "+time_ut[i].split("-")[2][:3]+"0.0 0.0\n")
#                     output_file_2 = open(file2_name,"w")
#                     output_file_2.write(self.obj_number+" "+self.year_str+" "+self.month_str+" "+time_ut[i].split("-")[2][:3]+"0.0 0.0\n")
                
#                 num += 1
#                 #transfor ut to utc
#                 julian_day_utc = str(time_julian[i])
#                 t = Time(julian_day_utc, format='jd', scale='utc')
#                 t_utc = t.utc.isot
#                 utc_hour_str = t_utc[11:13]; utc_minute_str = t_utc[14:16]; utc_second_str = t_utc[17:]
#                 #file 1 Including time, ra and dec at observatory
#                 output_file_1.write(utc_hour_str+" "+utc_minute_str+" "+utc_second_str+" ")
#                 output_file_1.write("%.4f "%(ra_app_airless[i]))
                
#                 if dec_app_airless[i] >= 0:
#                     output_file_1.write("+%.4f"%(dec_app_airless[i])+"\n")
#                 else:
#                     output_file_1.write("%.4f"%(dec_app_airless[i])+"\n")

#                 if num % 1440 == 0:
#                     output_file_1.close()
                
#                 #file 2 Including time, ra and dec, alzimuth and elevation at observatory 
#                 output_file_2.write(utc_hour_str+" "+utc_minute_str+" "+utc_second_str+" ")
#                 output_file_2.write("%.4f "%(ra_app_airless[i]))
#                 if dec_app_airless[i] >= 0:
#                     output_file_2.write("+%.4f"%(dec_app_airless[i]))
#                 else:
#                     output_file_2.write("%.4f"%(dec_app_airless[i]))
#                 output_file_2.write(" %.4f %.4f\n"%(az_app_airless[i],ele_app_airless[i]))
                
#                 if num % 1440 == 0:
#                     output_file_2.close()
#             output_file_1.close()
#             output_file_2.close()
        
#         if self.observatory == "Muztag_4m":
#             time_utc_zone = horizon_data[' Date_(ZONE)_HR:MN:SC.fff']
#             time_julian = horizon_data[' Date_________JDUT']
#             ra_ICRF = horizon_data[' R.A._(ICRF)']
#             dec_ICRF = horizon_data[' DEC_(ICRF)']
#             ra_apprent = horizon_data[' R.A._(a-app)']
#             dec_apprent = horizon_data[' DEC_(a-app)']
#             ap_mag = horizon_data['    APmag']
#             delta = horizon_data['             delta']
#             moon_angle = horizon_data['  T-O-M']
#             phase_angle = horizon_data['       phi']
            
            
#             if self.air_influence == "airless":
#                 az = horizon_data[' Azi_(a-app)']
#                 ele = horizon_data[' Elev_(a-app)']
#             else:
#                 az = horizon_data[' Azi_(r-app)']
#                 ele = horizon_data[' Elev_(r-app)']
#             # ========== generate directory ==========
#             # if not os.path.exists(self.obs_root_path+"/"+self.air_influence):
#             if not os.path.exists(os.path.join(self.obs_root_path, self.air_influence)):
#                 os.makedirs(os.path.join(self.obs_root_path, self.air_influence))
                
#             # ========== Write data into csv file ==========
#             print("Generate "+ self.obj_str + " observation eph in " + 
#                 self.year_str + " " + self.month_abbr +" at "+ self.observatory +" !")
#             num = 0
#             for i in trange(len(time_utc_zone)):
#                 #Generate eph file everyday
#                 if num % 1440 == 0:
#                     file_name = self.obs_root_path+"/"+self.air_influence+"/"+\
#                                 self.observatory + "_" + self.obj_number+"_"+time_utc_zone[i][1:12]+"_UTC_ZONE_%d.eph"%(self.time_zone)
#                     output_file = open(file_name,"w")
#                     output_file.write("%s %s %s 0.0 0.0\n"%(self.year_str, self.month_str,time_utc_zone[i].split("-")[2][:2]))
#                     output_file.write("hr min sec ra[deg] dec[deg] rho[km] az[deg] alt[deg] phase_angle[deg] moon_separation[deg] solar_altitude[deg]\n")
                
#                 num += 1
#                 utc8_hour_str = time_utc_zone[i][13:15]; 
#                 utc8_minute_str = time_utc_zone[i][16:18]; 
#                 utc8_second_str = time_utc_zone[i][19:25]
#                 #file 1 Including time, ra and dec at observatory
#                 output_file.write("%s %s  0.000 %8.4f %+8.4f 448836.8847 %8.4f%8.4f 7.77 4.93 -30.16\n"%
#                                   (utc8_hour_str,utc8_minute_str, ra_apprent[i], dec_apprent[i], az[i], ele[i]))

#                 if num % 1440 == 0:
#                     output_file.close()

#         pass
    
#     '''
#     Method      :   draw_every_day_eph_pic_in_observatory_asteroid_info
#     Version     :   V2 Huang Hao /2022.11.15/
#     Log         :   
#                     V1: Basic function  /2022.11.13/
#                     V2: Change UTC >>> UTC+8
#                         Set ticks on the top of the figure
#                         Draw the grid
#     input       :  
#                     self
#                     ele_limit          float       elevation limit(degree)
#                     begin_time_hour    float       begin observation time at observatory(hour, UTC,default:10)
#                     end_time_hour      float       end observation time at observatory(hour, UTC,default:24)
#     return      :   
#                     None
#     Method used :   
#                     read_horizon_data
#     ''' 
#     def draw_every_day_eph_pic_in_observatory_asteroid_info(self, ele_limit=20, begin_time_hour=10, end_time_hour= 24):
#         #================================================================================#
#         #Judge whether the hour of observation is valid
#         #Can't exceed (0,24)
#         if begin_time_hour < 0 or begin_time_hour > 24:
#             raise ValueError("Begin_time_hour should between 0-24")
#         if end_time_hour < 0 or end_time_hour > 24:
#             raise ValueError("End_time_hour should between 0-24")
#         #Can't be equal 
#         if begin_time_hour == end_time_hour:
#             raise ValueError("Begin time and End time can't be equal!")
#         #================================================================================#
#         # Judge the daylight restrict time
#         if self.observatory == "Xinglong":
#             begin_time_hour = 10
#             end_time_hour = 24
#         elif self.observatory == "Muztag":
#             begin_time_hour = 13
#             end_time_hour = 3
#         #================================================================================#
#         #Generate new path to output the figure
#         if not os.path.exists(self.obs_root_path+"/"+self.air_influence+"/figure/"):
#             os.makedirs(self.obs_root_path+"/"+self.air_influence+"/figure/")
#         #================================================================================#
#         #Read every column data
#         horizon_data = self.read_horizon_data()
#         time_ut = horizon_data[' Date__(UT)__HR:MN:SC.fff']
#         time_julian = horizon_data[' Date_________JDUT']
#         ra_ICRF = horizon_data[' R.A._(ICRF)']
#         dec_ICRF = horizon_data[' DEC_(ICRF)']
#         ra_app_airless = horizon_data[' R.A._(a-app)']
#         dec_app_airless = horizon_data[' DEC_(a-app)']
#         az_app_airless = horizon_data[' Azi_(a-app)']
#         ele_app_airless = horizon_data[' Elev_(a-app)']
#         v_mag = horizon_data['    APmag']
#         TOM = horizon_data['  T-O-M']
#         moon_bright = horizon_data[' MN_Illu%']
        
        
#         #================================================================================#
#         #Draw the az & ele every day
#         size_legend = 13; size_title = 15; size_label = 15; size_tick = 15; size_cb = 10
#         font_legend = {'family' : 'Times New Roman',
#                     'weight' : 'heavy',
#                     'size'   : size_legend,}
#         font_title = {'family' : 'Times New Roman',
#                     'weight' : 'heavy',
#                     'size'   : size_title,}
#         font_label = {'family' : 'Times New Roman',
#                     'weight' : 'heavy',
#                     'size'   : size_label,}
#         font_tick = {'family' : 'Times New Roman',
#                         'weight' : 'heavy',
#                         'size'   : size_tick,}
#         font_cb = {'family' : 'Times New Roman',
#                     'weight' : 'heavy',
#                     'size'   : size_cb,
#                     }
#         print("Draw "+ self.obj_str + " observation az & ele in " + 
#               self.year_str + " " + self.month_abbr +" at "+ self.observatory +" !")
#         num = 0
#         for i in trange(len(time_ut)):
#             #1440 point per day
#             if i % 1440 == 0:
#                 figure_name = self.obs_root_path+"/"+self.air_influence+"/figure/"+\
#                              self.observatory + "_" + self.obj_number+"_"+time_ut[i][1:12]+"_az_ele.png"
#                 figure_title = self.observatory + " " + self.obj_number+" "+time_ut[i][1:12]+" Az & Ele"
#                 fig, ax = plt.subplots(2, 1, figsize = (8,5), sharex = True)
#                 plt.subplots_adjust(hspace=0.1,wspace=0)


#                 #time span conver to hour per everyday
#                 t_span = (time_julian[num*1440 : num*1440+1440] - time_julian[num*1440]) * 24
                
#                 # Draw the elevation
#                 ax[0].plot(t_span, ele_app_airless[num*1440 : num*1440+1440], c="k", lw=3)
#                 ## Draw the elevation limitation area
#                 ax[0].fill_between(t_span, [ele_limit]*len(t_span), [0]*len(t_span), 
#                                    color="grey", alpha=0.7, label = "Elevation restrict area")
#                 # Draw the time for valid observation
#                 if begin_time_hour < end_time_hour:
#                     ax[0].fill_between(t_span, ele_app_airless[num*1440 : num*1440+1440], [0]*len(t_span), 
#                             where=((t_span > begin_time_hour) & (t_span < end_time_hour)),
#                             color="blue", alpha=0.5, label = "Time restrict area")
#                 else:
#                     ax[0].fill_between(t_span, ele_app_airless[num*1440 : num*1440+1440], [0]*len(t_span), 
#                             where=(t_span > begin_time_hour),
#                             color="blue", alpha=0.5, label = "Time restrict area")
#                     ax[0].fill_between(t_span, ele_app_airless[num*1440 : num*1440+1440], [0]*len(t_span), 
#                                     where=(t_span < end_time_hour),
#                                     color="blue", alpha=0.5)
                    
#                 ax[0].set_ylim((0,90))    #valid ele is smaller than 90 degree
#                 ax[0].set_yticks([0,30,60,90])
#                 ax[0].set_ylabel("Elevation / degree", fontdict=font_label)
#                 ax[0].set_title(figure_title, fontdict=font_title)
#                 # 绘制和月亮之间的夹角
#                 ax0_twin = ax[0].twinx()
#                 # ax0_twin.plot(t_span, TOM[num*1440 : num*1440+1440], lw=3,label="TOM")
#                 ax0_twin.set_ylim(0,180)
#                 ax0_twin.set_ylabel("TOM/deg",fontdict=font_label)
                
#                 cm = plt.cm.get_cmap('RdYlBu')
#                 sc = ax0_twin.scatter(t_span, TOM[num*1440 : num*1440+1440],\
#                                       c=TOM[num*1440 : num*1440+1440],s=3,\
#                                       vmin=0,vmax=100,\
#                                       cmap=cm,label="TOM")

                
                
                
#                 # Draw the azimuth
#                 ax[1].plot(t_span, az_app_airless[num*1440 : num*1440+1440] / 15, c="k", lw=3)
#                 # Draw the time for valid observation
#                 if begin_time_hour < end_time_hour:
#                     ax[1].fill_between(t_span, az_app_airless[num*1440 : num*1440+1440]/15, [0]*len(t_span), 
#                             where=((t_span > begin_time_hour) & (t_span < end_time_hour)),
#                             color="blue", alpha=0.5, label = "Time restrict area")
#                 else:
#                     ax[1].fill_between(t_span, az_app_airless[num*1440 : num*1440+1440]/15, [0]*len(t_span), 
#                             where=(t_span > begin_time_hour),
#                             color="blue", alpha=0.5, label = "Time restrict area")
#                     ax[1].fill_between(t_span, az_app_airless[num*1440 : num*1440+1440]/15, [0]*len(t_span), 
#                                     where=(t_span < end_time_hour),
#                                     color="blue", alpha=0.5)
                    
#                 ax[1].set_xlabel(self.year_str+ "-" + self.month_abbr + "-"+ str(num+1) +" hour(UTC+8)", fontdict=font_label)
#                 ax[1].set_ylabel("Azimuth / hour", fontdict=font_label)
#                 ax[1].set_ylim((0,24))    #valid ele is smaller than 24 hour
#                 ax[1].set_yticks([0,6,12,18,24])
#                 #设置横坐标刻度
#                 xticks = np.arange(0,25,2)
#                 ax[1].set_xticks(xticks)
#                 xticklabel = [] #横坐标标签(UTC+8)
#                 for xticklabel_num in range(len(xticks)):
#                     beijing_time = xticks[xticklabel_num] + 8
#                     if beijing_time > 24:
#                         xticklabel.append(str(beijing_time-24))
#                     else:
#                         xticklabel.append(str(beijing_time))
#                 ax[1].set_xticklabels(xticklabel)
                
#                 for sub_ax in ax:
#                     sub_ax.set_xlim((0,24))
#                     sub_ax.legend(prop = font_legend, loc = "upper right")
#                     sub_ax.tick_params(axis='both',direction="in",labelsize = size_tick, top = True)
#                     sub_ax.grid(axis="x", c = 'k', ls = "--")
                
#                 # # 绘制月相colorbar
#                 # #fig 的位置为[0,1]，设置前面4个子图的占的位置为[0,0.8]
#                 # fig.subplots_adjust(bottom=0.1)
#                 # #在原fig上添加一个子图句柄为cbar_ax, 设置其位置为[0.85,0.15,0.05,0.7]
#                 # #colorbar 左 下 宽 高 
#                 # l = 0.05
#                 # b = 0.01
#                 # w = 0.9
#                 # h = 0.02 
#                 # #对应 l,b,w,h；设置colorbar位置；
#                 # rect = [l,b,w,h] 
#                 # cbar_ax = fig.add_axes(rect)
#                 # cb = fig.colorbar(sc, cax = cbar_ax, orientation='horizontal') 
#                 # #设置colorbar标签字体等
#                 # cb.ax.tick_params(labelsize=10)  #设置色标刻度字体大小。
                
#                 # cb.set_label('T' ,fontdict=font_cb) #设置colorbar的标签字体及其大小
#                 # ax0_twin.legend(prop=font_legend, loc = "upper left")
                
                
                
                
                
#                 plt.savefig(figure_name, bbox_inches = "tight", dpi = 1000)
#                 # plt.show()
#                 plt.close()
#                 num += 1
            
#         pass


#     # # 编写该月中按半小时分布的小行星坐标位置
#     # def write_star_fixed_observe_list(self):
#     #     with open("%s_%s_every_hour_position.csv"%(self.observatory, self.obj_str),"w"):
#     '''
#     Method      :   Write Xinglong README file
#     Version     :   V1 Huang Hao /2022.11.13/
#     Log         :   
#                     V1: Basic function  /2022.11.13/
#     input       :  
#                     self
#     return      :   
#                     None
#     Method used :   
#                     read_horizon_data
#     ''' 
#     def write_observatory_readme_file(self):
#         #================================================================================#
#         #README file write
#         readme_file_name = self.obs_root_path+"/"+self.air_influence+"/"+\
#                         "README.txt"
#         with open(readme_file_name, 'w') as readme_file:
#             # Eph file content
#             readme_file.write("本历表基于NASA Horizon系统生成\n")
#             readme_file.write("文件夹1中为对应月份每天在%s的时间(UTC)、小行星测站赤经赤纬信息\n"%(self.observatory))
#             readme_file.write("文件夹2中为对应月份每天在%s的时间(UTC)、小行星测站赤经赤纬、高度角和方位角信息\n\n"%(self.observatory))
            
#             # Figure file content
#             readme_file.write("文件夹figure中为对应月份每天在%s的时间(UTC)、小行星高度角和方位角的信息\n"%(self.observatory))



# if __name__ == "__main__":
    
#     #================================================================================#
#     #Read in parameter from cmd
#     # year_str = sys.argv[1]      #e.g. 2022
#     # month_abbr = sys.argv[2]    #e.g. Jan
#     # month_str = sys.argv[3]     #e.g. 04
#     # obj_str = sys.argv[4]       #e.g. 2016HO3
#     # obj_number = sys.argv[5]    #e.g. 469219
#     # observatory = sys.argv[6]   #e.g. Xinglong
    
#     #================================================================================#
#     #Generate eph at Xinglong
#     obj_str_list = ["2016HO3"]
#     obj_number_list = ["469219"]
#     for i in range(len(obj_str_list)):
#         print("#================================================================================#")
#         print("For object " + obj_str_list[i] + "!")
#         horizon_eph_file = Horizon_small_body_observe_eph_month_1min\
#                            ("2023", "May", "05", obj_str_list[i], obj_number_list[i], "Muztag_4m","airless", 8)

#         horizon_eph_file.write_every_day_eph_file_in_observatory_asteroid_format()