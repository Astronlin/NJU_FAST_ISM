# transform the (x,y,z) coordinates of the feed to celestial frame

import numpy as np
import astropy.units as u
from astropy.io import fits
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from fastfish.io.read_crafts_spec import read_crafts_spec
from fastfish.io.read_crafts_cal import read_crafts_cal
import matplotlib.pyplot as plt
from astropy.utils import iers
from fastfish.calibration.interpolation import interp

#iers.conf.auto_download = False  
iers.conf.auto_max_age = None  

POSE_COLUMNS = ("SDP_SwtDPose_Y", "SDP_SwtDPose_P", "SDP_SwtDPose_R")
CABIN_POSE = "cabin_pose"
SPHERICAL_POSE = "spherical_pose"
SPHERICAL_LEGACY = "spherical_legacy"
FAST_SITE = EarthLocation(x=-1668557.9202*u.m, y=5506865.964*u.m, z=2744946.0867*u.m)

# Original FISH beam offsets in arcminutes, east and north at zero sky rotation.
_BEAM_OFFSETS = (
    (0, 0), (5.74, 0.00811), (2.88, -4.97), (-2.86, -4.98),
    (-5.74, -0.0127), (-2.88, 4.97), (2.86, 4.98), (11.5, 0.0116),
    (8.61, -4.96), (5.75, -9.93), (0.018, -9.94), (-5.71, -9.96),
    (-8.6, -4.99), (-11.5, -0.03), (-8.63, 4.95), (-5.77, 9.93),
    (-0.0181, 9.94), (5.73, 9.95), (8.61, 4.98),
)

# FAST feed centers on a hexagonal lattice of 0.27-m pitch. The second
# lattice coordinate is in units of sqrt(3)/2 times the pitch.
# Geometry convention: FAST_ResultDataInversTool, documented in HiFAST.
# https://arxiv.org/abs/2401.17364
_FEEDS = (
    (0, 0), (-1, 0), (-0.5, 1), (0.5, 1), (1, 0), (0.5, -1), (-0.5, -1),
    (-2, 0), (-1.5, 1), (-1, 2), (0, 2), (1, 2), (1.5, 1), (2, 0),
    (1.5, -1), (1, -2), (0, -2), (-1, -2), (-1.5, -1),
)


def pointing_model(columns, *, full_cabin=None):
    """Select the pointing model for the available telemetry."""
    if full_cabin is not None and type(full_cabin) is not bool:
        raise ValueError('full_cabin must be true, false or null')
    available = set(POSE_COLUMNS).intersection(columns)
    if not available:
        if full_cabin:
            raise ValueError('The full cabin model requires yaw, pitch and roll telemetry')
        return SPHERICAL_LEGACY
    missing = set(POSE_COLUMNS) - available
    if missing:
        raise ValueError("Incomplete FAST cabin pose: missing " + ", ".join(sorted(missing)))
    return CABIN_POSE if full_cabin is None or full_cabin else SPHERICAL_POSE


def _rotate_cabin_vector(dx, dy, angle, yaw, pitch, roll):
    """Rotate a vector in the feed plane into the FAST telemetry frame."""
    x = dx * np.cos(angle) - dy * np.sin(angle)
    y = dx * np.sin(angle) + dy * np.cos(angle)

    # Roll about X, then pitch about Y, then yaw about Z.
    yr, zr = y * np.cos(roll), y * np.sin(roll)
    xp = x * np.cos(pitch) + zr * np.sin(pitch)
    zp = -x * np.sin(pitch) + zr * np.cos(pitch)
    return xp * np.cos(yaw) - yr * np.sin(yaw), xp * np.sin(yaw) + yr * np.cos(yaw), zp


def _cabin_displacement(beam, angle, yaw, pitch, roll):
    """Rotate a physical feed offset in metres into the FAST telemetry frame."""
    dx, dy = _FEEDS[beam - 1]
    return _rotate_cabin_vector(dx * 0.27, dy * (0.27 * np.sqrt(3) / 2),
                                angle, yaw, pitch, roll)


def reconstruct_pointing(spec_mjd, xyztable, beam=1, *, full_cabin=None):
    """Reconstruct ICRS pointing at the supplied times.

    With complete cabin pose, default to the three-dimensional feed model.
    Set full_cabin=False to use the original angular beam pattern oriented by
    the available telemetry. If all pose columns are absent, the default uses
    spherical offsets and approximates sky rotation with the mechanical angle.
    Set full_cabin=True to require complete pose. Out-of-range times give NaN.
    """
    spec_mjd = np.asarray(spec_mjd, dtype=float)
    cabin_mjd = (Time(np.asarray(xyztable['SysTime'], dtype=str), format='iso') - 8*u.hr).mjd
    model = pointing_model(xyztable.keys(), full_cabin=full_cabin)
    feed = int(beam)
    if not 1 <= feed <= 19:
        raise ValueError('Beam must be between 1 and 19')
    names = ('SDP_PhaPos_X', 'SDP_PhaPos_Y', 'SDP_PhaPos_Z', 'SDP_AngleM')
    has_pose = model != SPHERICAL_LEGACY
    if has_pose:
        names += POSE_COLUMNS
    fields = [np.asarray(xyztable[name], dtype=float) for name in names]
    good = np.isfinite(cabin_mjd)
    for values in fields:
        good &= np.isfinite(values)
    cabin_mjd = cabin_mjd[good]
    fields = [values[good] for values in fields]
    order = np.argsort(cabin_mjd)
    cabin_mjd = cabin_mjd[order]
    fields = [values[order] for values in fields]
    if len(cabin_mjd) < 2 or np.any(np.diff(cabin_mjd) <= 0):
        raise ValueError('Pointing telemetry requires at least two unique, increasing timestamps')
    covered = np.isfinite(spec_mjd) & (spec_mjd >= cabin_mjd[0]) & (spec_mjd <= cabin_mjd[-1])
    ra = np.full(spec_mjd.shape, np.nan)
    dec = np.full(spec_mjd.shape, np.nan)
    if not covered.any():
        return ra, dec
    t = spec_mjd[covered]
    east, north, sky = [np.interp(t, cabin_mjd, values) for values in fields[:3]]
    angle = np.interp(t, cabin_mjd, np.unwrap(fields[3]))
    atmosphere = {}
    if has_pose:
        # Keep the existing nominal FAST radio-refraction conditions.
        atmosphere = dict(pressure=925*u.hPa, temperature=15*u.deg_C,
                          relative_humidity=0.8, obswl=0.21*u.m)
        pose = [np.interp(t, cabin_mjd, np.unwrap(values)) for values in fields[4:]]
    obstime = Time(t, format='mjd')

    def to_icrs(x, y, z):
        return SkyCoord(x=-y, y=-x, z=-z, representation_type='cartesian',
                        frame='altaz', location=FAST_SITE, obstime=obstime,
                        **atmosphere).icrs

    if model == CABIN_POSE and feed != 1:
        de, dn, dz = _cabin_displacement(feed, angle, *pose)
        coord = to_icrs(east + de, north + dn, sky + dz)
    else:
        coord = to_icrs(east, north, sky)
        if feed != 1:
            dx, dy = _BEAM_OFFSETS[feed - 1]
            pa = np.arctan2(dx, dy) * u.rad
            if has_pose:
                # Cabin -X is the nominal M01-to-M02 direction. Project a
                # short step along this axis to measure its sky position
                # angle. The step sets no physical feed spacing.
                de, dn, dz = _rotate_cabin_vector(-1., 0., angle, *pose)
                step = 1e-4 * np.sqrt(east**2 + north**2 + sky**2)
                axis = to_icrs(east + step*de, north + step*dn, sky + step*dz)
                dx_ref, dy_ref = _BEAM_OFFSETS[1]
                pa_ref = np.arctan2(dx_ref, dy_ref) * u.rad
                pa = coord.position_angle(axis) + (pa - pa_ref)
            else:
                # With no measured pose, retain the old angle convention.
                pa = pa - angle * u.rad
            coord = coord.directional_offset_by(pa, np.hypot(dx, dy) * u.arcmin)
    ra[covered], dec[covered] = coord.ra.deg, coord.dec.deg
    return ra, dec


def xyz2celestial(specfits,xyztable,beam=1,plot=False,psrflag=False):

    if not psrflag:

        spec_hdu0,spec_hdu1 = read_crafts_spec(specfits)

        spec_mjd  = spec_hdu1.data['utobs']
        spec_fmin = spec_hdu1.data['freq'][0]
        spec_chw  = spec_hdu1.data['chan_bw'][0]
        spec_nch  = spec_hdu1.data['nchan'][0]
        spec_fmax = spec_fmin+spec_nch*spec_chw
        spec_freq = np.arange(spec_fmin,spec_fmax,spec_chw)/1e3 # freq in topo
    else:
        spec_hdu0,spec_hdu1,spec_hdu2 = read_crafts_cal(specfits)
        spec_mjd = spec_hdu2.data['MJD']
    
    obj_ra, obj_dec = reconstruct_pointing(spec_mjd, xyztable, beam=beam)

    n = len(obj_ra)
    
    if not psrflag:
        spec_hdu1.data['OBJ_RA']  = obj_ra
        spec_hdu1.data['OBJ_DEC'] = obj_dec
        hduout = fits.HDUList([spec_hdu0,spec_hdu1])
    else:
        col_ra  = fits.Column(name='OBJ_RA',format="1D", array=obj_ra)
        col_dec = fits.Column(name='OBJ_DEC',format="1D", array=obj_dec)
        spec_hdu2.columns.add_col(col_ra)
        spec_hdu2.columns.add_col(col_dec)
        hduout = fits.HDUList([spec_hdu0,spec_hdu1,spec_hdu2])
    
    rootname  = specfits[:-5]
    hduout.writeto(rootname+'_icrs.fits', overwrite=True)
    hduout.close()

    if plot:
        fig = plt.figure()
        plt.plot(spec_hdu1.data['OBJ_RA'],spec_hdu1.data['OBJ_DEC'],color='black')
        plt.xlabel('R.A. [ICRS]')
        plt.ylabel('Dec. [ICRS]')
        plt.savefig(rootname+'_scan.pdf',format='pdf',bbox_inches='tight')
        plt.close()

# Kept for reference. The current pipeline has no callers.
# def dp_tracking():
#
#     ## This part is under construction.
#
#     print('Star tracking.')
