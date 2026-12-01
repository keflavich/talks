# common native-frame grid for the W51 giant-filament field (matches dropbox_only/hfs_extreme_assets/Downloads__W51SW_giant_filament.png, which stays local-only)
import numpy as np, warnings; warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.wcs import WCS
F210='/Users/adam/work/w51/jwst/jw06151-o001_t003_nircam_clear-f210m_i2d.fits'
X0,Y0,WX,WY,BIN=6794,381,3740,1655,4
def grid():
    w=WCS(fits.getheader(F210,'SCI')).celestial
    return w[Y0:Y0+WY:BIN, X0:X0+WX:BIN], (WY//BIN+ (WY%BIN>0), WX//BIN+(WX%BIN>0))
