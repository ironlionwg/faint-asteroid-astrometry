'''
 _   _                                     _   _                   _          ____               _
| | | |  _   _    __ _   _ __     __ _    | | | |   __ _    ___   ( )___     / ___|   ___     __| |   ___ 
| |_| | | | | |  / _` | | '_ \   / _` |   | |_| |  / _` |  / _ \  |// __|   | |      / _ \   / _` |  / _ \
|  _  | | |_| | | (_| | | | | | | (_| |   |  _  | | (_| | | (_) |   \__ \   | |___  | (_) | | (_| | |  __/
|_| |_|  \__,_|  \__,_| |_| |_|  \__, |   |_| |_|  \__,_|  \___/    |___/    \____|  \___/   \__,_|  \___|
                                  |___/
'''
from astroquery.gaia import Gaia
from astropy.coordinates import SkyCoord
from astropy import units as u
import numpy as np
from astropy.time import Time   #时间转换


from skyfield.api import Star, load
from skyfield.data import hipparcos
from skyfield import timelib
from skyfield.units import Angle
Gaia.MAIN_GAIA_TABLE = "gaiadr3.gaia_source"

'''
Class    :
            GAIA_data 
Description:
            用于从GAIAdr3星表中进行交在线叉匹配计算
Edition  :  黄皓/2023.10.12/
Log      :
__init__ :
            
Method   :
            
Warning  :
            
'''
class GAIA_data():
    def __init__(self):
        
        pass
    
    '''
    Method      :   在线根据坐标及筛选半径筛选星表
    Version     :   V1 Huang Hao /2022.12.12/
    Log         :   
                    V1:     Basic function  /2022.12.12/
    input       :  
                    self
                    ra_degree
                    dec_degree
                    radius_arcmin              
    return      :   
                    gaia_table
    Method used :   
                    None
    '''
    def query_star(self, ra_degree, dec_degree, radius_arcmin):
        Gaia.ROW_LIMIT = -1  #gaia输出星表数目上限
        c = SkyCoord(ra=ra_degree, dec=dec_degree, unit=(u.degree, u.degree), frame='icrs')
        r = u.Quantity(radius_arcmin, u.arcmin)        #选取观测源周边半径为1倍视场内范围的恒星
        gaia_table = Gaia.cone_search_async(c, radius=r)
        
        # result_table = gaia_table.get_results()
        # result_table.pprint(max_lines=5, max_width=130)
        # Gaia.ROW_LIMIT = 999
        # print(np.array(gaia_table.get_results()["ref_epoch"][:]))
        return gaia_table
    
    # 
    #t的尺度为jd儒略日 其他单位都为rad
    
    
    
    '''
    Method      :   将Gaia星表中的赤经赤纬转换至特定历元
    Version     :   V1 Huang Hao /2022.12.12/
    Log         :   
                    V1:     Basic function  /2022.12.12/
    input       :  
                    self
                    ra, dec, pmra, pmdec    对应mean历元的赤经赤纬以及自行信息(rad)
                    t_real                  实时儒略日
                    t_epoch_mean            mean历元
                    apparent_judge          判断是否计算地球质心处的视位置
    return      :   
                    ra_real, dec_real       转换后的赤经赤纬(rad)
    Method used :   
                    None
    '''
    def star_real_time_position_ICRS(self, ra_rad, dec_rad, pmra, pmdec, 
                                     parallex_mas, radial_km_s,
                                     t_real, t_epoch_mean_jd, apparent_judge = False):
        t_real_use = t_real / 365.25; t_epoch_mean_jd_use = t_epoch_mean_jd / 365.25
        ra_real_rad = ra_rad + pmra*(t_real_use-t_epoch_mean_jd_use)/np.cos(dec_rad)
        dec_real_rad = dec_rad + pmdec*(t_real_use-t_epoch_mean_jd_use)
        # if apparent_judge:
        #     ra_real_rad, dec_real_rad = calculate_apparent_ICRS(np.degrees(ra_rad), np.degrees(dec_rad), 
        #                             pmra, pmdec, 
        #                             parallex_mas, radial_km_s,
        #                             t_real, t_epoch_mean_jd)
        # else:
        #     ra_real_rad, dec_real_rad = calculate_apparent_ICRS(np.degrees(ra_rad), np.degrees(dec_rad), 
        #                             pmra, pmdec, 
        #                             0, 0,
        #                             t_real, t_epoch_mean_jd)
        # print("here!",np.degrees(ra_real_rad-ra_real_rad_past)*3600,np.degrees(dec_real_rad-dec_real_rad_past)*3600,)
        # 计算转换后的误差值
        # t_epoch_ra/= 365.25; t_epoch_dec /= 365.25
        # sigma_ra = (error_ra**2+(t_real-t_epoch_ra)**2*error_pmra**2)**0.5
        # sigma_dec = (error_dec**2+(t_real-t_epoch_dec)**2*error_pmdec**2)**0.5
        return ra_real_rad,dec_real_rad
    
    '''
    Method      :   将筛选出来的gaia星表坐标进行历元转换
    Version     :   V1 Huang Hao /2022.12.12/
    Log         :   
                    V1:     Basic function  /2022.12.12/
                    2024.03.11      在输出的结果中增加了phot_g_mean_mag和phot_g_mean_flux
    input       :  
                    gaia_table              astroquery生成的星表
                    epoch_to_convert        转换至的历元(utc，儒略日)
    return      :   
                    coordinate_array        第一列为特定历元赤经，第二列为特定历元赤纬(rad),三四列为自行，五列为星表历元
    Method used :   
                    self.star_real_time_position_ICRS()
    Warning     :
                    pm值可能不存在，因此最后计算的ra,dec的转换值为nan
    '''
    def conver_gaia_coordinate_to_epoch(self, gaia_table, epoch_to_convert, apparent_judge = False):
        # ========== 读取并将nan转化成0 ==========
        ra = np.nan_to_num(np.array((gaia_table.get_results()["ra"])))  #deg
        dec = np.nan_to_num(np.array((gaia_table.get_results()["dec"])))  #deg
        pmra = np.nan_to_num(np.array((gaia_table.get_results()["pmra"])))  #mas/yr   
        pmdec = np.nan_to_num(np.array((gaia_table.get_results()["pmdec"]))) #mas/yr
        epoch_mean = np.nan_to_num(np.array((gaia_table.get_results()["ref_epoch"])))
        palallax = np.nan_to_num(np.array((gaia_table.get_results()["parallax"])))
        radial_km_per_s = np.nan_to_num(np.array((gaia_table.get_results()["radial_velocity"])))
        phot_g_mean_mag = np.nan_to_num(np.array((gaia_table.get_results()["phot_g_mean_mag"])))
        phot_g_mean_flux = np.nan_to_num(np.array((gaia_table.get_results()["phot_g_mean_flux"])))
        bp_rp = np.nan_to_num(np.array((gaia_table.get_results()["bp_rp"])))
        
        


        # 转换至弧度单位
        ra = np.radians(ra); dec = np.radians(dec)
        pmra = np.radians(pmra/1e3/3600); pmdec = np.radians(pmdec/1e3/3600); 
        coordinate_array = np.zeros((len(ra),13))
        
        # 进行坐标转换
        for i in range(len(ra)):
            # 星表历元(e.g. J2015.5转换至jd)
            t_epoch_mean = Time("J"+str(epoch_mean[i]), format='jyear_str', scale='utc').jd
            ra_real,dec_real = self.star_real_time_position_ICRS(ra[i], dec[i], pmra[i], pmdec[i],
                                                                 palallax[i], radial_km_per_s[i],
                                                                 epoch_to_convert, t_epoch_mean, apparent_judge)
            coordinate_array[i][0] = ra_real
            coordinate_array[i][1] = dec_real
            coordinate_array[i][2] = pmra[i]
            coordinate_array[i][3] = pmdec[i]
            coordinate_array[i][4] = palallax[i]
            coordinate_array[i][5] = radial_km_per_s[i]
            coordinate_array[i][6] = epoch_to_convert
            coordinate_array[i][7] = phot_g_mean_mag[i]
            coordinate_array[i][8] = phot_g_mean_flux[i]
            coordinate_array[i][9] = ra[i]
            coordinate_array[i][10] = dec[i]
            coordinate_array[i][11] = bp_rp[i]
            coordinate_array[i][12] = epoch_mean[i]
            
            
        return coordinate_array
    

    '''
    Method      :   和.corr星表(J2000坐标)进行交叉匹配
    Version     :   V1 Huang Hao /2022.12.12/
    Log         :   
                    V1:     Basic function  /2022.12.12/
                    2024.03.11      输出结果增加phot_g_mean_mag和phot_g_mean_flux
                    2025.04.29      修改了表头，增加了一些星表里的原始数据
    input       :  
                    corr_array              DataFrame   .corr星表,直接使用astropy.io.fit进行读取
                    corr_epoch              float       .corr星表的历元(utc，儒略日)
                    observe_epoch                       观测时刻儒略日
                    gaia_table                          astroquery生成的星表
                    cross_criterion         float       交叉半径标准(arcsec)
    return      :   
                    corr_crossmatching_array 
                    
    output      :
                    output_file_name_gaia.csv
                    ########################标题(pixel, degree)
                    field_x,field_y,index_x,index_y,
                    field_ra_corr,field_dec_corr,index_ra_corr,index_dec_corr,
                    index_ra_gaia,index_dec_gaia
                    ########################
    Method used :   
                    self.conver_gaia_coordinate_to_epoch()
    '''
    def crossmatching_corr(self, corr_array, corr_epoch, observe_epoch, gaia_table, cross_criterion, output_file_name):
        cross_criterion_rad = np.radians(cross_criterion/3600)
        # print("here: cross matching")
        gaia_corr_coordinate_array = self.conver_gaia_coordinate_to_epoch(gaia_table, corr_epoch)
        # print("hrer,\n\n\n")
        # 提取.corr信息
        field_x = corr_array['field_x']
        field_y = corr_array['field_y']
        index_x = corr_array['index_x']
        index_y = corr_array['index_y']
        field_ra = corr_array['field_ra']
        field_dec = corr_array['field_dec']
        index_ra = corr_array['index_ra']
        index_dec = corr_array['index_dec']
        flux_corr = corr_array['FLUX']
        background_corr = corr_array['BACKGROUND']
        
        with open( output_file_name, "w") as crossmathing_cat_file:
            crossmathing_cat_file.write("%12s, %12s, %12s, %12s, " % \
                                         ('field_x','field_y','index_x','index_y'))
            crossmathing_cat_file.write("%15s, %15s, %15s, %15s, %15s, %15s, " % \
                                         ('field_ra_corr','field_dec_corr','index_ra_corr','index_dec_corr', "FLUX", "BACKGROUND"))
            
            crossmathing_cat_file.write("%12s, %12s, " % \
                                         ('ra_real','dec_real'))
            crossmathing_cat_file.write("%12s, %12s, %12s, %15s, " % \
                                         ('epoch_gaia','ra','dec','phot_g_mean_mag'))
            crossmathing_cat_file.write("%12s, %12s, %12s, %12s, %12s, %12s\n" % \
                                         ('pm_ra/mas','pm_dec/mas','parallax/mas','rv/kms','bp_rp','cross \"'))
            # 进行筛选，.corr中的每一颗星,在所有夹角小于筛选标准中取最小值
            for i in range(len(index_ra)):
                ra_corr = np.radians(index_ra[i]); dec_corr = np.radians(index_dec[i])
                
                # 储存计算的夹角信息
                angle_tem = []
                angle_index = [] #记录astroquery gaia表中的序号
                for j in range(len(gaia_corr_coordinate_array)):
                    ra_gaia_corr = gaia_corr_coordinate_array[j][0]
                    dec_gaia_corr = gaia_corr_coordinate_array[j][1]
                    # 判断筛选的Gaia星表里是否存在非数字
                    if (str(ra_gaia_corr) != 'nan') and (str(dec_gaia_corr) != 'nan'):
                        angle_value = self.calculate_angle_between_star(ra_corr, dec_corr, ra_gaia_corr, dec_gaia_corr)
                        angle_tem.append(angle_value)
                        angle_index.append(j)
                # 判断是否存在小于筛选标准的值
                if any(np.array(angle_tem) < cross_criterion_rad):
                    min_index = angle_index[angle_tem.index(min(angle_tem))]
                    min_cross_angle_rad = min(angle_tem)
                    min_cross_angle_as = np.rad2deg(min_cross_angle_rad)*3600
                    ra_gaia_corr = gaia_corr_coordinate_array[min_index][0]
                    dec_gaia_corr = gaia_corr_coordinate_array[min_index][1]
                    pm_ra = gaia_corr_coordinate_array[min_index][2]
                    pm_dec = gaia_corr_coordinate_array[min_index][3]
                    parallax = gaia_corr_coordinate_array[min_index][4]
                    radial_v_km_s = gaia_corr_coordinate_array[min_index][5]
                    phot_g_mean_mag = gaia_corr_coordinate_array[min_index][7]
                    phot_g_mean_flux = gaia_corr_coordinate_array[min_index][8]
                    ra = gaia_corr_coordinate_array[min_index][9]
                    dec = gaia_corr_coordinate_array[min_index][10]
                    bp_rp = gaia_corr_coordinate_array[min_index][11]
                    epoch_mean = gaia_corr_coordinate_array[min_index][12]
                    # print("parallax:",parallax)
                    # ra_real,dec_real = self.star_real_time_position_ICRS\
                    #     (ra_gaia_corr, dec_gaia_corr, pm_ra, pm_dec, observe_epoch, corr_epoch)
                    ra_real,dec_real = self.star_real_time_position_ICRS(ra_gaia_corr, dec_gaia_corr, pm_ra, pm_dec,
                                                                 parallax, radial_v_km_s,
                                                                 observe_epoch, corr_epoch, True)
                    ra_real_epoch = np.rad2deg(ra_real); dec_real_epoch = np.rad2deg(dec_real)
                    # .corr中的数据
                    crossmathing_cat_file.write("%12.6f, %12.6f, %12.6f, %12.6f, " % \
                                                (field_x[i], field_y[i], index_x[i], index_y[i]))
                    crossmathing_cat_file.write("%15.10f, %15.10f, %15.10f, %15.10f, %15f, %15f, " % \
                                                (field_ra[i], field_dec[i], index_ra[i], index_dec[i], flux_corr[i], background_corr[i]))
                    
                    crossmathing_cat_file.write("%12.6f, %12.6f, " % \
                                                (ra_real_epoch, dec_real_epoch))
                    crossmathing_cat_file.write("%12.6f, %12.8f, %12.8f, %15.6f, " % \
                                                (epoch_mean, np.rad2deg(ra), np.rad2deg(dec), phot_g_mean_mag))
                    crossmathing_cat_file.write("%12.6f, %12.6f, %12.6f, %12.6f, %12.6f, %12.6f\n" % \
                                                (np.rad2deg(pm_ra)*3600*1000, np.rad2deg(pm_dec)*3600*1000, parallax, radial_v_km_s, bp_rp, min_cross_angle_as))
                    # print((ra_gaia-index_ra[i])*3600)
        
        # print(gaia_table["phot_g_mean_mag"])
            
    # 弧度
    def ra_dec2unit_vec(self, ra, dec):
        unit_vec = np.zeros((3,1))
        unit_vec[0][0] = np.cos(dec)*np.cos(ra)
        unit_vec[1][0] = np.cos(dec)*np.sin(ra)
        unit_vec[2][0] = np.sin(dec)
        return unit_vec
    # 计算两方向向量的夹角
    def calculate_angle_between_star(self, ra1, dec1, ra2, dec2):
        unit1 = self.ra_dec2unit_vec(ra1,dec1)
        unit2 = self.ra_dec2unit_vec(ra2,dec2)
        angle_tem = np.matmul(np.transpose(unit1),unit2)
        angle = np.arccos(angle_tem[0][0])
        return angle
                    
# def star_real_time_position_ICRS(ra, dec, pmra, pmdec, t_real, t_epoch_mean):
#     t_real /= 365.25; t_epoch_mean /= 365.25
#     ra_real = ra + pmra*(t_real-t_epoch_mean)/np.cos(dec)
#     dec_real = dec + pmdec*(t_real-t_epoch_mean)
#     return ra, dec

def calculate_apparent_ICRS(ra_deg, dec_deg, ra_mas_per_year, dec_mas_per_year, 
                            parallax_mas, radial_km_s, observe_jd, cat_epoch_jd):
    ra_hour = ra_deg / 15
    planets = load('/mnt/e/study/codefield/naif_file/spice_kernels/spk/de440.bsp')
    earth = planets['earth']
    ts = load.timescale()
    t = ts.tt_jd(observe_jd)
    catalogue_epoch = ts.tt_jd(cat_epoch_jd)
    # ra_hour = Angle(hours=ra_hour)
    # dec_degree = Angle(degrees=dec_deg)
    star = Star(ra_hours=ra_hour,
                    dec_degrees=dec_deg,
                    ra_mas_per_year=ra_mas_per_year,
                    dec_mas_per_year=dec_mas_per_year,
                    parallax_mas=parallax_mas,
                    radial_km_per_s=radial_km_s,
                    epoch=catalogue_epoch)
    ra, dec, distance = earth.at(t).observe(star).radec()
    
    ra_rad = ra.radians; dec_rad = dec.radians
    return ra_rad, dec_rad


if __name__ == "__main__":
    gaia_cat = GAIA_data()
    result_table = gaia_cat.query_star(100,20, 5)
    J2000_search_result = gaia_cat.conver_gaia_coordinate_to_epoch(result_table, 2459898.950418866,)
    
    # barnard = Star(ra_hours=(17, 57, 48.49803),
    #            dec_degrees=(4, 41, 36.2072),
    #            ra_mas_per_year=-798.71,
    #            dec_mas_per_year=+10337.77,
    #            parallax_mas=545.4,
    #            radial_km_per_s=-110.6)
    # planets = load('/mnt/e/study/codefield/naif_file/spice_kernels/spk/de440.bsp')
    # earth = planets['earth']
    # ts = load.timescale()
    # t = ts.now()
    # t = ts.tt_jd(2460270.828794855)
    # print(t)
    # astrometric = earth.at(t).observe(barnard)
    # ra, dec, distance = astrometric.radec()

    