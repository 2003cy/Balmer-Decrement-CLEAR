import numpy as np

#----------------------------------------------------------------------------
# Referee Major 1 ("specify which [Zahid+13] epoch was used ... check the redshift
# dependence of the MZR"): Zahid+13 MZR interpolated between epochs, converted to [NII]/Ha.
#----------------------------------------------------------------------------
# Zahid+13 Table 1 (KK04): sample, z, Z0, log(M0), gamma
ZAHID13_TABLE1 = (
    ("SDSS", 0.08, 9.121, 8.999, 0.85),
    ("SHELS", 0.29, 9.130, 9.304, 0.77),
    ("DEEP2", 0.78, 9.161, 9.661, 0.65),
    ("Y12", 1.40, 9.06, 9.6, 0.7),
    ("E06", 2.26, 9.06, 9.7, 0.6),
)
# Kewley & Ellison 2008 Table 3: KK04 -> PP04 N2, valid for 8.2 <= KK04 <= 9.2
KE08_KK04_TO_PP04N2 = (916.7484, -309.54480, 35.051680, -1.3188000)


def zahid13_metallicity_kk04(logm, redshift):
    """Zahid+13 Eq. 4 MZR (KK04), interpolated linearly in redshift between the epochs."""
    logm, redshift = np.broadcast_arrays(np.asarray(logm, float), np.asarray(redshift, float))
    zs = np.array([row[1] for row in ZAHID13_TABLE1])
    vals = np.array([z0 - np.log10(1.0 + 10 ** (-g * (logm - m0))) for _, _, z0, m0, g in ZAHID13_TABLE1])
    zc = np.clip(redshift, zs[0], zs[-1])
    j = np.clip(np.searchsorted(zs, zc) - 1, 0, len(zs) - 2)
    w = (zc - zs[j]) / (zs[j + 1] - zs[j])
    v0 = np.take_along_axis(vals, j[None], 0)[0]
    v1 = np.take_along_axis(vals, (j + 1)[None], 0)[0]
    return (1 - w) * v0 + w * v1


def nii_ha_ratio_zahid13(stellar_mass, redshift):
    """([NII]6548+6584)/Ha from the Zahid+13 MZR (KK04 -> PP04 N2 with Kewley & Ellison 2008).
    Alternative correction, used only as a test."""
    x = np.clip(zahid13_metallicity_kk04(np.log10(stellar_mass), redshift), 8.2, 9.2)
    a, b, c, d = KE08_KK04_TO_PP04N2
    n2 = (a + b * x + c * x**2 + d * x**3 - 8.90) / 0.57
    return 4.0 / 3.0 * 10 ** n2


#----------------------------------------------------------------------------
# Adopted correction: Zahid+14 MZR (PP04 N2) at z = 1.55, as in Nelson+16b and Matharu+23
#----------------------------------------------------------------------------
# Zahid+14 Table 2 (PP04 N2): z, Z0, log(M0), gamma
ZAHID14_TABLE2 = ((0.08, 8.710, 8.76, 0.66), (1.55, 8.740, 9.93, 0.88))


def nii_ha_ratio_zahid(stellar_mass, redshift):
    """
    Calculate the ([NII]6548+6584)/Ha flux ratio from the Zahid et al. (2014) MZR
    (PP04 N2 calibration) at z = 1.55; [NII]6584/Ha times 4/3 for the doublet.

    Parameters:
    stellar_mass (float): Stellar mass of the galaxy (in solar masses)
    redshift (float): Redshift (z); not used

    Returns:
    float: Computed ([NII]6548+6584)/Ha flux ratio
    """
    _, z0, m0, g = ZAHID14_TABLE2[1]
    oh = z0 - np.log10(1 + 10 ** (-g * (np.log10(stellar_mass) - m0)))
    return 4.0 / 3.0 * 10 ** ((oh - 8.90) / 0.57)


def nii_ha_ratio_zahid14_interp(stellar_mass, redshift):
    """Zahid+14 MZR interpolated linearly in redshift between z = 0.08 and 1.55. Test only."""
    logm = np.log10(stellar_mass)
    (za, z0a, m0a, ga), (zb, z0b, m0b, gb) = ZAHID14_TABLE2
    w = np.clip((redshift - za) / (zb - za), 0, 1)
    oh = (1 - w) * (z0a - np.log10(1 + 10 ** (-ga * (logm - m0a)))) + w * (z0b - np.log10(1 + 10 ** (-gb * (logm - m0b))))
    return 4.0 / 3.0 * 10 ** ((oh - 8.90) / 0.57)
