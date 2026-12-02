"""Export an existing intrinsic or instrument-response NPZ as an IFU FITS cube."""
import argparse
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC

def load_product(path):
    with np.load(path,allow_pickle=False) as z:
        h=z["horizontal_edges_pc"]*PC if "horizontal_edges_pc" in z else z["horizontal_edges_cm"]
        v=z["vertical_edges_pc"]*PC if "vertical_edges_pc" in z else z["vertical_edges_cm"]
        q=synth.PPVCube(str(z["ion"]),float(z["wavelength_A"]),
            str(z["los_axis"]) if "los_axis" in z else "view",
            str(z["horizontal_axis"]) if "horizontal_axis" in z else "u",
            str(z["vertical_axis"]) if "vertical_axis" in z else "v",
            h,v,z["velocity_edges_kms"],float((h[1]-h[0])*(v[1]-v[0])),
            z["luminosity_cube_erg_s"],float(z["input_luminosity"]),
            int(z["los_sign"]),bool(z["thermal"]),float(z["instrumental_fwhm_kms"]))
        view=None
        if "view_basis" in z:
            u,_,n=z["view_basis"]
            i=np.rad2deg(np.arccos(np.clip(n[2],-1,1)))
            a=np.rad2deg(np.arctan2(n[1],n[0]))
            base=synth.ViewingGeometry(i,a)
            r=np.rad2deg(np.arctan2(u@base.basis[1],u@base.basis[0]))
            view=synth.ViewingGeometry(i,a,r,tuple(z["origin_pc"]) if "origin_pc" in z else (0.,0.,0.))
            q.viewing=view
        if "psf_fwhm_pc" not in z:return q,None
        after=q.total_luminosity+float(z["spectral_lost_luminosity"])
        obs=synth.InstrumentObservation(q,after+float(z["spatial_lost_luminosity"]),after,
            tuple(z["psf_fwhm_pc"]),float(z["lsf_fwhm_kms"]),float(z["distance_pc"]),
            float(z["source_instrumental_fwhm_kms"]),view)
        detector=None
        if "expected_source_e" in z:
            detector=synth.DetectorCounts(z["expected_source_e"],z["expected_background_e"],
                z["detector_electrons"] if "detector_electrons" in z else None,
                float(z["exposure_s"]),float(z["collecting_area_cm2"]),float(z["throughput"]),
                float(z["read_noise_e"]),int(z["seed"]) if "seed" in z else None)
        return obs,detector

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("npz")
    p.add_argument("--spectral-axis",choices=("velocity","wavelength","energy"),default="velocity")
    p.add_argument("--quantity",choices=("luminosity","luminosity_density","flux","flux_density","surface_brightness"),default="luminosity")
    p.add_argument("--distance-pc",type=float)
    p.add_argument("--ra",type=float);p.add_argument("--dec",type=float)
    p.add_argument("--pa",type=float,default=0)
    p.add_argument("--chianti-version")
    p.add_argument("--out",default="ifu.fits")
    p.add_argument("--overwrite",action="store_true")
    a=p.parse_args()
    if (a.ra is None)!=(a.dec is None):p.error("Supply both RA and Dec or neither")
    q,d=load_product(a.npz)
    synth.write_fits(q,a.out,spectral_axis=a.spectral_axis,quantity=a.quantity,
        distance_pc=a.distance_pc,sky_center_deg=None if a.ra is None else (a.ra,a.dec),
        sky_pa_deg=a.pa,chianti_version=a.chianti_version,detector=d,overwrite=a.overwrite)
    print(a.out)
if __name__=="__main__":main()
