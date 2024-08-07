import numpy as np



# https://phys.libretexts.org/Bookshelves/Astronomy__Cosmology/Celestial_Mechanics_(Tatum)/11%3A_Photographic_Astrometry/11.02%3A_Standard_Coordinates_and_Plate_Constants
def spherical_to_standard_coordinate(ra_center_deg:float, dec_center_deg:float,
                                     ra_deg:float, dec_deg:float):
    # ++++++++++++++++++++++++++++++++++++++++ 转换至弧度 ++++++++++++++++++++++++++++++++++++++++
    A = np.radians(ra_center_deg)
    D = np.radians(dec_center_deg)
    
    ra_rad = np.radians(ra_deg); dec_rad = np.radians(dec_deg)
    
    # ++++++++++++++++++++++++++++++++++++++++ 计算结果 ++++++++++++++++++++++++++++++++++++++++
    denominator = np.sin(dec_rad) * np.sin(D) + np.cos(dec_rad) * np.cos(D) * np.cos(ra_rad-A)
    xi = np.cos(dec_rad) * np.sin(ra_rad-A)
    xi /= denominator
    
    eta = np.sin(dec_rad) * np.cos(D) - np.cos(dec_rad) * np.sin(D) * np.cos(ra_rad-A)
    eta /= denominator
    
    return xi, eta

def spherical_to_standard_coordinate(ra_center_deg:float, dec_center_deg:float,
                                     ra_deg:float, dec_deg:float):
    # ++++++++++++++++++++++++++++++++++++++++ 转换至弧度 ++++++++++++++++++++++++++++++++++++++++
    A = np.radians(ra_center_deg)
    D = np.radians(dec_center_deg)
    
    ra_rad = np.radians(ra_deg); dec_rad = np.radians(dec_deg)
    
    # ++++++++++++++++++++++++++++++++++++++++ 计算结果 ++++++++++++++++++++++++++++++++++++++++
    denominator = np.sin(dec_rad) * np.sin(D) + np.cos(dec_rad) * np.cos(D) * np.cos(ra_rad-A)
    xi = np.cos(dec_rad) * np.sin(ra_rad-A)
    xi /= denominator
    
    eta = np.sin(dec_rad) * np.cos(D) - np.cos(dec_rad) * np.sin(D) * np.cos(ra_rad-A)
    eta /= denominator
    
    return xi, eta

# https://phys.libretexts.org/Bookshelves/Astronomy__Cosmology/Celestial_Mechanics_(Tatum)/11%3A_Photographic_Astrometry/11.02%3A_Standard_Coordinates_and_Plate_Constants
def standard_coordinate_to_spherical(ra_center_deg:float, dec_center_deg:float,
                                     xi:float, eta:float) -> tuple:
    # ++++++++++++++++++++++++++++++++++++++++ 转换至弧度 ++++++++++++++++++++++++++++++++++++++++
    A = np.radians(ra_center_deg)
    D = np.radians(dec_center_deg)
    
    # ++++++++++++++++++++++++++++++++++++++++ 计算结果 ++++++++++++++++++++++++++++++++++++++++
    ra = A + np.arctan(xi / ( np.cos(D)-eta*np.sin(D) ))
    
    dec = (eta * np.cos(D) + np.sin(D) ) * np.sin( ra - A ) / xi
    dec = np.arctan(dec)
    
    # ========== 转换至角度 ==========
    ra_deg = np.degrees(ra)
    dec_deg = np.degrees(dec)
    
    return ra_deg, dec_deg
    
    
    




    
def calculate_distortion_convert(ra_center_deg:float, dec_center_deg:float,
                                 ra_deg_list:list, dec_deg_list:list,
                                 x_pix_list:list, y_pix_list:list, plat_const_order:int):
    # ++++++++++++++++++++++++++++++++++++++++ 共有plat_const_number_every_dim*2个系数 ++++++++++++++++++++++++++++++++++++++++
    # ++++++++++++++++++++++++++++++++++++++++ 至少需要plat_const_number_every_dim颗星 ++++++++++++++++++++++++++++++++++++++++
    num_of_star = len(ra_deg_list)
    plat_const_number_every_dim = int((1+(plat_const_order+1)) * (plat_const_order +1) / 2)
    if num_of_star < plat_const_number_every_dim:
        raise ValueError("The order is %d, which means need %d star! However the input star number is %d"%\
                         (plat_const_order, plat_const_number_every_dim, num_of_star))
    # ++++++++++++++++++++++++++++++++++++++++ 计算理想坐标 ++++++++++++++++++++++++++++++++++++++++
    xi_list = []; eta_list = []
    for i in range(num_of_star):
        xi, eta = spherical_to_standard_coordinate(ra_center_deg=ra_center_deg, dec_center_deg=dec_center_deg,
                                                   ra_deg=ra_deg_list[i], dec_deg=dec_deg_list[i])
        xi_list.append(xi), eta_list.append(eta)
    
    # ++++++++++++++++++++++++++++++++++++++++ 计算x,y到理想坐标的转换关系 ++++++++++++++++++++++++++++++++++++++++
    
    # ========== 求解y=Ax的方程 ==========
    # 求a系数的解
    y_array = np.array(xi_list).reshape(num_of_star,1)
    for i in range(num_of_star):
        A_list = [1]
        for x_max_order in range(1,plat_const_order+1):
            for x_order in range(x_max_order+1):
                A_list.append(x_pix_list[i]**x_order * y_pix_list[i]**(x_max_order-x_order))
        A_array_every_line = np.array(A_list).reshape(1,plat_const_number_every_dim)
        if i == 0:
            A = A_array_every_line
        else:
            A = np.vstack((A, A_array_every_line))
    a_const_array = np.linalg.lstsq(A,y_array,rcond=None)[0].reshape(1,plat_const_number_every_dim)
    
    # 求解b系数
    y_array = np.array(eta_list).reshape(num_of_star,1)
    for i in range(num_of_star):
        A_list = [1]
        for x_max_order in range(1,plat_const_order+1):
            for x_order in range(x_max_order+1):
                A_list.append(x_pix_list[i]**x_order * y_pix_list[i]**(x_max_order-x_order))
        A_array_every_line = np.array(A_list).reshape(1,plat_const_number_every_dim)
        if i == 0:
            A = A_array_every_line
        else:
            A = np.vstack((A, A_array_every_line))
    b_const_array = np.linalg.lstsq(A,y_array,rcond=None)[0].reshape(1,plat_const_number_every_dim)
    
    xy2standard_const_array = np.vstack((a_const_array, b_const_array))
    

    # ++++++++++++++++++++++++++++++++++++++++ 计算理想坐标到x,y的转换关系 ++++++++++++++++++++++++++++++++++++++++
    # ========== 求解y=Ax的方程 ==========
    # 求a系数的解
    y_array = np.array(x_pix_list).reshape(num_of_star,1)
    for i in range(num_of_star):
        A_list = [1]
        for x_max_order in range(1,plat_const_order+1):
            for x_order in range(x_max_order+1):
                A_list.append(xi_list[i]**x_order * eta_list[i]**(x_max_order-x_order))
        A_array_every_line = np.array(A_list).reshape(1,plat_const_number_every_dim)
        if i == 0:
            A = A_array_every_line
        else:
            A = np.vstack((A, A_array_every_line))
    a_const_array = np.linalg.lstsq(A,y_array,rcond=None)[0].reshape(1,plat_const_number_every_dim)
    
    # 求解b系数
    y_array = np.array(y_pix_list).reshape(num_of_star,1)
    for i in range(num_of_star):
        A_list = [1]
        for x_max_order in range(1,plat_const_order+1):
            for x_order in range(x_max_order+1):
                A_list.append(xi_list[i]**x_order * eta_list[i]**(x_max_order-x_order))
        A_array_every_line = np.array(A_list).reshape(1,plat_const_number_every_dim)
        if i == 0:
            A = A_array_every_line
        else:
            A = np.vstack((A, A_array_every_line))
    b_const_array = np.linalg.lstsq(A,y_array,rcond=None)[0].reshape(1,plat_const_number_every_dim)
    
    standard2xy_const_array = np.vstack((a_const_array, b_const_array))
    

    return xy2standard_const_array, standard2xy_const_array


def distrotion_spherical2xy(standard2xy_const_array: np.array, plate_const_order: int, 
                            ra_deg: float, dec_deg: float,
                            ra_center_deg: float, dec_center_deg: float):
    # ++++++++++++++++++++++++++++++++++++++++ 先转换至理想坐标 ++++++++++++++++++++++++++++++++++++++++
    xi, eta = spherical_to_standard_coordinate(ra_center_deg=ra_center_deg, dec_center_deg=dec_center_deg,
                                               ra_deg=ra_deg, dec_deg=dec_deg)
    
    # ++++++++++++++++++++++++++++++++++++++++ 计算plate_const_order阶的理想坐标数组 ++++++++++++++++++++++++++++++++++++++++
    plat_const_number_every_dim = int((1+(plate_const_order+1)) * (plate_const_order+1) / 2)
    standard_list = [1]
    for x_max_order in range(1,plate_const_order+1):
        for x_order in range(x_max_order+1):
            standard_list.append(xi**x_order * eta**(x_max_order-x_order))
            
    standard_array = np.array(standard_list).reshape(plat_const_number_every_dim,1)
    
    # ++++++++++++++++++++++++++++++++++++++++ 计算xy坐标 ++++++++++++++++++++++++++++++++++++++++
    xy_array = np.dot(standard2xy_const_array, standard_array)

    x = xy_array[0][0]; y = xy_array[1][0]
    
    return x,y



def distrotion_xy2spherical(xy2standard_const_array: np.array, plate_const_order: int, 
                            x_pix: float, y_pix: float,
                            ra_center_deg: float, dec_center_deg: float):
    
    # ++++++++++++++++++++++++++++++++++++++++ 计算plate_const_order阶的xy坐标数组 ++++++++++++++++++++++++++++++++++++++++
    plat_const_number_every_dim = int((1+(plate_const_order+1)) * (plate_const_order+1) / 2)
    pix_list = [1]
    for x_max_order in range(1,plate_const_order+1):
        for x_order in range(x_max_order+1):
            pix_list.append(x_pix**x_order * y_pix**(x_max_order-x_order))
            
    pix_array = np.array(pix_list).reshape(plat_const_number_every_dim,1)
    # ++++++++++++++++++++++++++++++++++++++++ 计算理想坐标 ++++++++++++++++++++++++++++++++++++++++
    xi_eta_array = np.dot(xy2standard_const_array, pix_array)
    xi = xi_eta_array[0][0]; eta = xi_eta_array[1][0]
    # ++++++++++++++++++++++++++++++++++++++++ 转换至球面坐标 ++++++++++++++++++++++++++++++++++++++++
    ra_deg, dec_deg = standard_coordinate_to_spherical(ra_center_deg=ra_center_deg, dec_center_deg=dec_center_deg,
                                                       xi=xi, eta=eta)
    
    return ra_deg, dec_deg