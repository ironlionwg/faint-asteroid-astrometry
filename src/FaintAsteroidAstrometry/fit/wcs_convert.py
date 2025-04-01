'''
Author: ironlionwgHH huanghao_bnu@163.com
Date: 2023-06-12 21:46:39
LastEditors: ironlionwgHH huanghao_bnu@163.com
LastEditTime: 2023-06-12 21:46:40
FilePath: /asteroid_observe/src/fit/_wcs_convert.py
Description: 这是默认设置,请设置`customMade`, 打开koroFileHeader查看配置 进行设置: https://github.com/OBKoro1/koro1FileHeader/wiki/%E9%85%8D%E7%BD%AE
'''
from astropy.io import fits
from astropy.wcs import WCS
import os
from astropy import units as u
from astropy.coordinates import SkyCoord
import numpy as np


def wcs_pixel_2_world(filename, x, y):
    fn = filename
    f = fits.open(fn)
    w = WCS(f[0].header)
    sky = w.pixel_to_world(x, y)
    f.close()
    return sky

def wcs_world_2_pixel(filename, ra, dec):
    fn = filename
    f = fits.open(fn)
    w = WCS(f[0].header)
    sky = SkyCoord(ra=ra*u.degree, dec=dec*u.degree, frame='icrs')
    x, y = w.world_to_pixel(sky)
    f.close()
    return x,y


if __name__ == "__main__":
    filedir = ".\\observe_fits\\xinglong\\216\\2019VL5\\"+\
              "geliang_bfosc_2019VL5_20221115\\geliang_bfosc_2019VL5_20221115_processed\\astrometry_net_file\\"
    filename = "202211150063_PHOTTARGET_2019Vl5_Free_Free_Free.new"
    filename = os.path.join(filedir, filename)
    sky_fk5 = wcs_pixel_2_world(filename, 516.2465, 1354.9357)
    # sky_fk5 = wcs_pixel_2_world(os.path.join(filedir, filename), 1024, 1024)
    sky_icrs = sky_fk5.transform_to('icrs')
    print(sky_icrs)
    # print(sky_icrs.dec.dms)
    xy = wcs_world_2_pixel(filename, 273.14748, 66.56877)

