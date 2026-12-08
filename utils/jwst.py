import numpy as np

lowmass_r = x_more = np.array([
0.43856921, 1.29237947, 2.15085537
])

lowmass_balmer = np.array([4.46441948, 2.0, 3.64044944])

lowmass_err = y_more = np.array([4.65917603, 1.80524345, 5.33333333])
    

lowmass_err -= lowmass_balmer



midmass_r = np.array([
3.82115086, 4.7029549, 5.55209953, 6.41057543
]) - 3.4012441679626746


midmass_balmer = np.array([
4.2247191, 3.0411985, 3.55805243, 3.11610487
])

midmass_err = np.array([
4.32209738, 3.16104869, 3.72284644, 3.38576779
])

midmass_err -= midmass_balmer




highmass_r = np.array([
    7.22239502332815, 8.090202177293934, 8.948678071539657, 9.825816485225506
]) - 6.7838258164852245

highmass_balmer = np.array([
    2.426966292134832, 2.5617977528089897, 4.134831460674158, 2.9063670411985028
])

highmass_err = np.array([
    2.5617977528089897, 2.711610486891386, 4.719101123595506, 3.3108614232209743

])

highmass_err -= highmass_balmer


def jwst_result(mass_type):
    if mass_type == 'low':
        return lowmass_r, lowmass_balmer, lowmass_err
    elif mass_type == 'middle':
        return midmass_r, midmass_balmer, midmass_err
    elif mass_type == 'high':
        return highmass_r, highmass_balmer, np.abs(highmass_err)
    else:
        return np.array([]), np.array([]), np.array([])
    

def integrated_jwst():
    m = np.array([ 8.41101624,  9.41611003, 10.03068485])
    balmer = np.array([2.76057784, 3.12781194, 3.34633152])
    balmer_err =np.array([3.3888942 , 3.43757367,
        3.93923561])
    balmer_err -= balmer
    return m, balmer, balmer_err


# Ren et al. 2026 (GLASS-JWST NIRISS), Fig. 4 bottom row: A(Ha) as published, 1.10 <= z <= 1.53 (blue);
# digitized from the vector figure. err arrays hold the lower end of the (symmetric) error bars.

# 7.0 < logM <= 8.5
ren_lowmass_r = np.array([
    0.0000, 0.3200, 0.6400, 0.9600, 1.2810
])

ren_lowmass_A = np.array([
    2.0570, 1.3440, 0.6960, 0.3720, -0.2410
])

ren_lowmass_err = np.array([
    1.2170, 0.6640, 0.0800, -0.3090, -0.8720
])

ren_lowmass_err = ren_lowmass_A - ren_lowmass_err


# 8.5 < logM <= 9.5
ren_midmass_r = np.array([
    0.0000, 0.3200, 0.6400, 0.9600, 1.2810, 1.6010, 1.9210
])

ren_midmass_A = np.array([
    1.8760, 1.5250, 0.8240, 0.6940, 0.4910, -0.0990, 0.1780
])

ren_midmass_err = np.array([
    1.2870, 1.0100, 0.1980, 0.1410, -0.3200, -0.7280, -0.5050
])

ren_midmass_err = ren_midmass_A - ren_midmass_err


# 9.5 < logM <= 11.0
ren_highmass_r = np.array([
    0.0000, 0.3200, 0.6400, 0.9600, 1.2810, 1.6010, 1.9210, 2.2410, 2.5610, 2.8810
])

ren_highmass_A = np.array([
    2.1550, 1.5860, 1.4740, 1.2300, 1.1020, 1.1020, 0.9730, 0.8910, 0.6810, 0.5190
])

ren_highmass_err = np.array([
    1.4910, 0.9700, 0.8580, 0.6290, 0.4890, 0.4570, 0.3920, 0.2920, 0.0680, -0.0940
])

ren_highmass_err = ren_highmass_A - ren_highmass_err


def ren_result(mass_type):
    if mass_type == 'low':
        return ren_lowmass_r, ren_lowmass_A, ren_lowmass_err
    elif mass_type == 'middle':
        return ren_midmass_r, ren_midmass_A, ren_midmass_err
    elif mass_type == 'high':
        return ren_highmass_r, ren_highmass_A, ren_highmass_err
    else:
        return np.array([]), np.array([]), np.array([])
