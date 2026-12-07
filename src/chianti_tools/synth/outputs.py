"""Astronomical FITS products with explicit bin edges and unit conventions."""
from __future__ import annotations
import numpy as np
import hashlib
import json
from .spectra import PPVCube, PositionVelocity, LineProfile
from .geometry import SlitPV, _edges, _uniform_edges, moment_maps, channel_map
from .instrument import InstrumentObservation, DetectorCounts, _matrix
from .projection import EmissionMap, project, _uniform_axis
from .emission import LineEmission
from .readers._common import PC

_C=299792.458
_HC_KEVA=12.398419843320026

def _fits():
    try:
        from astropy.io import fits
    except ImportError as exc:
        raise ImportError("FITS export requires astropy (install chianti-tools[synth])") from exc
    return fits

def _spectral(velocity,wave,kind):
    v=np.asarray(velocity,float)
    if not np.isfinite(wave) or wave<=0 or np.any(v<=-_C):
        raise ValueError("Invalid wavelength or optical velocity")
    w=wave*(1+v/_C)
    if kind=="velocity":return v,"VOPT","km/s"
    if kind=="wavelength":return w,"WAVE","Angstrom"
    if kind=="energy":return _HC_KEVA/w,"ENER","keV"
    raise ValueError("spectral_axis must be velocity, wavelength or energy")

def _velocity(x,wave,kind):
    if kind=="velocity":return x
    if np.any(x<=0):raise ValueError("Wavelength/energy edges must be positive")
    return _C*((x if kind=="wavelength" else _HC_KEVA/x)/wave-1)

def _linear(h,axis,edges,ctype,unit,name):
    h[f"CTYPE{axis}"]=ctype; h[f"CUNIT{axis}"]=unit
    h[f"CNAME{axis}"]=name; h[f"CRPIX{axis}"]=1.
    h[f"CRVAL{axis}"]=float((edges[0]+edges[1])/2)
    h[f"CDELT{axis}"]=float(edges[1]-edges[0])

def _spatial(h,he,ve,*,ha="u",va="v",distance_pc=None,sky_center_deg=None,sky_pa_deg=0.):
    he=_uniform_edges(he,"horizontal edges"); ve=_uniform_edges(ve,"vertical edges")
    if sky_center_deg is None:
        _linear(h,1,he,"LINEAR","pc",ha); _linear(h,2,ve,"LINEAR","pc",va)
        return
    d=float(distance_pc) if distance_pc is not None else np.nan
    center=np.asarray(sky_center_deg,float); pa=float(sky_pa_deg)
    if not np.isfinite(d) or d<=0 or center.shape!=(2,) or not np.isfinite(center).all() or not -90<=center[1]<=90 or not np.isfinite(pa):
        raise ValueError("Celestial WCS requires positive distance, valid RA/Dec and PA")
    h["CTYPE1"]="RA---TAN";h["CTYPE2"]="DEC--TAN";h["CUNIT1"]="deg";h["CUNIT2"]="deg"
    h["RADESYS"]="ICRS";h["CRVAL1"]=float(center[0]%360);h["CRVAL2"]=float(center[1])
    dx,dy=he[1]-he[0],ve[1]-ve[0]
    h["CRPIX1"]=float(.5-he[0]/dx);h["CRPIX2"]=float(.5-ve[0]/dy)
    r=np.deg2rad(pa); h["CDELT1"]=float(-dx/d*180/np.pi);h["CDELT2"]=float(dy/d*180/np.pi)
    # PC rotation in the tangent plane, accounting for unequal pixel sizes.
    h["PC1_1"]=float(np.cos(r));h["PC1_2"]=float(-np.sin(r)*dy/dx)
    h["PC2_1"]=float(np.sin(r)*dx/dy);h["PC2_2"]=float(np.cos(r))
    h["SKYPA"]=pa

def _spectral_header(h,axis,edges,ctype,unit,extname="WCS-TAB"):
    """Linear WCS or standards-compliant one-dimensional -TAB at bin centers."""
    fits=_fits()
    centers=(edges[1:]+edges[:-1])/2
    if np.allclose(np.diff(edges),edges[1]-edges[0],rtol=1e-10,atol=0):
        _linear(h,axis,edges,"LINEAR" if ctype=="LINE" else ctype,unit,ctype);return None
    h[f"CTYPE{axis}"]=ctype+"-TAB";h[f"CUNIT{axis}"]=unit
    h[f"CRPIX{axis}"]=1.;h[f"CRVAL{axis}"]=1.;h[f"CDELT{axis}"]=1.
    h[f"PS{axis}_0"]=extname;h[f"PS{axis}_1"]="COORD"
    h[f"PV{axis}_1"]=1;h[f"PV{axis}_3"]=1
    col=fits.Column(name="COORD",format=f"{len(centers)}D",dim=f"(1,{len(centers)})",unit=unit,array=[centers])
    tab=fits.BinTableHDU.from_columns([col],name=extname);tab.header["EXTVER"]=1
    return tab

def _base(ion,wave):
    h=_fits().Header();h["ION"]=str(ion);h["RESTWAV"]=float(wave*1e-10)
    h["RESTFRQ"]=float(2.99792458e18/wave)
    h["VELCONV"]="OPTICAL";h["SIMFRAME"]="MODEL"
    from .. import __version__
    h["CTVER"]=__version__
    h.add_history("chianti-tools synthetic observation; no observed reference frame implied.")
    return h

def _axis_table(edges,unit,velocity=None):
    f=_fits()
    cols=[f.Column(name="LOWER",format="D",unit=unit,array=edges[:-1]),
          f.Column(name="UPPER",format="D",unit=unit,array=edges[1:]),
          f.Column(name="CENTER",format="D",unit=unit,array=(edges[1:]+edges[:-1])/2)]
    if velocity is not None:
        for name,x in (("VLOWER",np.minimum(velocity[:-1],velocity[1:])),("VUPPER",np.maximum(velocity[:-1],velocity[1:]))):
            cols.append(f.Column(name=name,format="D",unit="km/s",array=x))
    return f.BinTableHDU.from_columns(cols,name="AXES")

def _image(name,data,header,unit):
    h=header.copy();h["BUNIT"]=unit
    return _fits().ImageHDU(np.asarray(data),header=h,name=name)

def _write(path,hdus,overwrite):
    f=_fits()
    f.HDUList(hdus).writeto(path,overwrite=overwrite,checksum=True,output_verify="exception")
    return path

def _distance(d):
    if d is None:return None
    d=float(d)
    if not np.isfinite(d) or d<=0:raise ValueError("distance_pc must be positive")
    return d

def write_fits(product,path,*,spectral_axis="velocity",quantity="luminosity",
               spectral_edges=None,distance_pc=None,sky_center_deg=None,sky_pa_deg=0.,
               detector=None,include_moments=True,chianti_version=None,overwrite=False,
               provenance=None):
    """Export PPV/observation, emission map, 3D emissivity, PV or line profile.

    PPV SCI order on disk is FITS (horizontal,vertical,spectral); NumPy
    order is reversed. Spectral edges are km/s, Angstrom or keV in selected
    coordinate. Optional rebin assumes uniform density in source velocity
    bins; exact transformed edges and integrated luminosity are retained.
    Detector arrays can be reordered but not rebinned (noise covariance).
    Optional provenance mapping is serialized as strict UTF-8 JSON in a
    checksummed PROVENANCE byte-image extension, with SHA-256 in its header.
    Caller supplies source/atomic/selection metadata; no provenance inferred.
    No heliocentric/LSR system is invented. Celestial WCS is ICRS TAN, with
    +u west and +v north at PA=0, PA of +v measured north toward east.
    """
    f=_fits()
    if provenance is not None and not isinstance(product,(PPVCube,InstrumentObservation)):
        raise ValueError("Provenance extension currently supported for PPV/observation only")
    if not isinstance(product,(PPVCube,InstrumentObservation)) and (quantity!="luminosity" or spectral_edges is not None or detector is not None):
        raise ValueError("Quantity, spectral rebin or detector options apply only to PPV exports")
    if isinstance(product,LineEmission):
        return write_emissivity_fits(product,path,overwrite=overwrite)
    if isinstance(product,EmissionMap):
        return write_map_fits(product,path,distance_pc=distance_pc,sky_center_deg=sky_center_deg,sky_pa_deg=sky_pa_deg,overwrite=overwrite)
    if isinstance(product,(PositionVelocity,SlitPV)):
        return write_pv_fits(product,path,spectral_axis=spectral_axis,overwrite=overwrite)
    if isinstance(product,LineProfile):
        return write_profile_fits(product,path,spectral_axis=spectral_axis,overwrite=overwrite)
    obs=product if isinstance(product,InstrumentObservation) else None
    q=obs.cube if obs else product
    if not isinstance(q,PPVCube):raise TypeError("Unsupported FITS product")
    d=_distance(obs.distance_pc if distance_pc is None and obs else distance_pc)
    if obs and obs.distance_pc is not None and distance_pc is not None and d!=obs.distance_pc:
        raise ValueError("Cannot silently change an instrument observation distance")
    ve=_edges(q.velocity_edges_kms,"velocity edges")
    native,ctype,unit=_spectral(ve,q.wavelength,spectral_axis)
    reverse=native[0]>native[-1]
    data=np.asarray(q.luminosity_cube,float)
    if data.shape!=(len(ve)-1,len(q.vertical_edges_pc)-1,len(q.horizontal_edges_pc)-1) or not np.isfinite(data).all() or np.any(data<0):
        raise ValueError("Invalid luminosity cube")
    if spectral_edges is None:
        edges=native[::-1].copy() if reverse else native.copy()
        vel=ve[::-1].copy() if reverse else ve.copy()
        lum=data[::-1] if reverse else data
    else:
        if detector is not None:raise ValueError("Detector rebinning is not supported")
        edges=_edges(spectral_edges,"spectral edges")
        vel=_velocity(edges,q.wavelength,spectral_axis)
        if not np.isfinite(vel).all() or np.any(vel<=-_C):raise ValueError("Invalid transformed optical velocities")
        # Exact native transformed boundaries must not lose flux to inverse
        # floating-point cancellation near the rest wavelength.
        for j,x in enumerate(edges):
            k=int(np.argmin(np.abs(native-x)))
            if abs(native[k]-x)<=8*np.finfo(float).eps*max(abs(x),abs(native[k]),1e-30):
                vel[j]=ve[k]
        increasing=vel[::-1] if reverse else vel
        m=_matrix(ve,increasing,0)
        lum=np.tensordot(m,data,axes=1)
        if reverse:lum=lum[::-1]
    widths=np.diff(edges)
    science=lum
    bun="erg s-1"
    if quantity in ("flux","flux_density"):
        if d is None:raise ValueError("Flux requires distance_pc")
        science=lum/(4*np.pi*(d*PC)**2);bun="erg s-1 cm-2"
    elif quantity=="surface_brightness":
        science=lum/(4*np.pi*q.pixel_area_cm2);bun="erg s-1 cm-2 sr-1"
    elif quantity not in ("luminosity","luminosity_density"):
        raise ValueError("Unknown quantity")
    if quantity.endswith("_density"):
        science=science/widths[:,None,None]
        if spectral_axis=="velocity":bun=bun.replace(" s-1","")+" km-1"
        else:bun+= {"wavelength":" Angstrom-1","energy":" keV-1"}[spectral_axis]
    h=_base(q.ion,q.wavelength);h["LOSAXIS"]=q.los_axis;h["LOSSIGN"]=q.los_sign
    h["THERMAL"]=q.thermal;h["LSFKMS"]=q.instrumental_fwhm_kms
    h["INLUM"]=float(data.sum());h["OUTLUM"]=float(lum.sum())
    h["EXPLLOSS"]=max(0.,float(data.sum()-lum.sum()))
    if d is not None:h["DISTPC"]=d
    if chianti_version is not None:h["CHIANTIV"]=str(chianti_version)
    view=obs.viewing if obs else getattr(q,"viewing",None)
    if view is not None:
        h["INCLDEG"]=view.inclination_deg;h["AZIMDEG"]=view.azimuth_deg;h["ROLLDEG"]=view.roll_deg
        for i,x in enumerate(view.origin_pc):h[f"ORIGIN{i+1}"]=x
    if not obs and hasattr(q,"spatial_lost_luminosity"):
        h["SPATLOSS"]=q.spatial_lost_luminosity;h["SPECLOSS"]=q.spectral_lost_luminosity
        h["SRCLUM"]=q.input_luminosity;h["SKYLUM"]=q.sky_luminosity
    if obs:
        h["PSFU_PC"],h["PSFV_PC"]=obs.psf_fwhm_pc
        h["ADLSFKMS"]=obs.lsf_fwhm_kms;h["SPATLOSS"]=obs.spatial_lost_luminosity;h["SPECLOSS"]=obs.spectral_lost_luminosity
    _spatial(h,q.horizontal_edges_pc,q.vertical_edges_pc,ha=q.horizontal_axis,va=q.vertical_axis,distance_pc=d,sky_center_deg=sky_center_deg,sky_pa_deg=sky_pa_deg)
    mh=h.copy()
    tab=_spectral_header(h,3,edges,ctype,unit)
    primary=_base(q.ion,q.wavelength)
    for k in ("LOSAXIS","LOSSIGN","THERMAL","LSFKMS","INLUM","OUTLUM","EXPLLOSS","DISTPC","INCLDEG","AZIMDEG","ROLLDEG","ORIGIN1","ORIGIN2","ORIGIN3","PSFU_PC","PSFV_PC","ADLSFKMS","SPATLOSS","SPECLOSS","SRCLUM","SKYLUM","SKYPA","CHIANTIV"):
        if k in h:primary[k]=h[k]
    hdus=[f.PrimaryHDU(header=primary),_image("SCI",science,h,bun),
          _image("LUMINOSITY",lum,h,"erg s-1"),_axis_table(edges,unit,vel)]
    if tab is not None:hdus.append(tab)
    hdus.append(_spectrum_hdu(edges,unit,lum.sum(axis=(1,2)),vel))
    if include_moments:
        from types import SimpleNamespace
        a=lum[::-1] if reverse else lum; v=vel[::-1] if reverse else vel
        mm=moment_maps(SimpleNamespace(luminosity_cube=a,velocity_centers_kms=(v[:-1]+v[1:])/2))
        for name,a,b in (("MOMENT0",mm.moment0,"erg s-1"),("MOMENT1",mm.moment1,"km s-1"),("MOMENT2",mm.moment2,"km s-1")):
            hdus.append(_image(name,a,mh,b))
    if detector is not None:
        if not isinstance(detector,DetectorCounts) or obs is None:
            raise ValueError("Detector counts require InstrumentObservation")
        dh=h.copy();dh["EXPTIME"]=detector.exposure_s;dh["AREA_CM2"]=detector.collecting_area_cm2
        dh["THRUPUT"]=detector.throughput;dh["RDNOISE"]=detector.read_noise_e
        if detector.seed is not None:dh["RNGSEED"]=int(detector.seed)
        exp,bg=detector.expected_source,detector.expected_background
        for name,x,b in (("EXPECT",exp,"electron"),("BACKGROUND",bg,"electron"),("VAR",exp+bg+detector.read_noise_e**2,"electron2"),("COUNTS",detector.electrons,"electron")):
            if x is None:continue
            if x.shape!=data.shape or not np.isfinite(x).all():raise ValueError("Invalid detector shape or values")
            hdus.append(_image(name,x[::-1] if reverse else x,dh,b))
    if provenance is not None:
        if not isinstance(provenance,dict): raise TypeError("Expected provenance dict")
        raw=json.dumps(provenance,sort_keys=True,ensure_ascii=False,allow_nan=False,separators=(",",":")).encode("utf-8")
        ph=f.Header();ph["ENCODING"]="UTF-8";ph["CONTENT"]="JSON";ph["PROVSHA"]=hashlib.sha256(raw).hexdigest()
        hdus.append(f.ImageHDU(np.frombuffer(raw,dtype=np.uint8).copy(),header=ph,name="PROVENANCE"))
        hdus[0].header["PROVSHA"]=ph["PROVSHA"]
    return _write(path,hdus,overwrite)

def read_fits_provenance(path):
    """Read and verify the optional PPV provenance extension (no pickle)."""
    with _fits().open(path,checksum=True) as hdus:
        h=hdus["PROVENANCE"]
        if h.header.get("ENCODING")!="UTF-8" or h.header.get("CONTENT")!="JSON" or h.data.ndim!=1 or h.data.dtype!=np.uint8:
            raise ValueError("Invalid FITS provenance encoding")
        raw=h.data.tobytes(); digest=hashlib.sha256(raw).hexdigest()
        if digest!=h.header.get("PROVSHA") or digest!=hdus[0].header.get("PROVSHA") or h.verify_checksum()!=1 or h.verify_datasum()!=1:
            raise ValueError("FITS provenance checksum mismatch")
        value=json.loads(raw.decode("utf-8"))
        if not isinstance(value,dict): raise ValueError("Invalid FITS provenance object")
        return value

def _spectrum_hdu(e,unit,lum,vel=None):
    f=_fits(); h=_axis_table(e,unit,vel)
    cols=h.columns+f.ColDefs([f.Column(name="LUMINOSITY",unit="erg s-1",format="D",array=lum),
        f.Column(name="DENSITY",unit={"km/s":"erg km-1","Angstrom":"erg s-1 Angstrom-1","keV":"erg s-1 keV-1"}[unit],format="D",array=lum/np.diff(e))])
    return f.BinTableHDU.from_columns(cols,name="SPECTRUM")

def write_profile_fits(profile,path,*,spectral_axis="velocity",overwrite=False):
    """Export a spatially integrated spectrum as a binary table."""
    f=_fits(); v=profile.velocity_edges_kms; e,_,unit=_spectral(v,profile.wavelength,spectral_axis)
    a=profile.luminosity
    if e[0]>e[-1]:e,v,a=e[::-1],v[::-1],a[::-1]
    return _write(path,[f.PrimaryHDU(header=_base(profile.ion,profile.wavelength)),_spectrum_hdu(e,unit,a,v)],overwrite)

def write_pv_fits(pv,path,*,spectral_axis="velocity",overwrite=False):
    """Export PV luminosity image with position offset and spectral WCS."""
    f=_fits();v=pv.velocity_edges_kms;e,ct,unit=_spectral(v,pv.wavelength,spectral_axis)
    a=pv.luminosity
    if e[0]>e[-1]:e,v,a=e[::-1],v[::-1],a[::-1]
    pos=_edges(pv.position_edges_pc,"slit position edges")
    h=_base(pv.ion,pv.wavelength);ptab=_spectral_header(h,1,pos,"LINE","pc","POS-TAB")
    h["CNAME1"]=pv.position_axis
    if isinstance(pv,SlitPV):
        h["SLITPA"]=pv.pa_deg;h["SLITWID"]=pv.width_pc;h["SLITCU"],h["SLITCV"]=pv.center_pc
    else:
        if pv.slit_width_pc is not None:h["SLITWID"]=pv.slit_width_pc
        if pv.slit_center_pc is not None:h["SLITCEN"]=pv.slit_center_pc
    tab=_spectral_header(h,2,e,ct,unit)
    hdus=[f.PrimaryHDU(header=_base(pv.ion,pv.wavelength)),_image("SCI",a,h,"erg s-1"),_axis_table(e,unit,v)]
    if tab is not None:hdus.append(tab)
    if ptab is not None:hdus.append(ptab)
    position_table=_axis_table(pos,"pc");position_table.name="POSITION";hdus.append(position_table)
    hdus.append(_spectrum_hdu(e,unit,a.sum(axis=1),v))
    return _write(path,hdus,overwrite)

def write_map_fits(m,path,*,distance_pc=None,sky_center_deg=None,sky_pa_deg=0.,overwrite=False):
    """Write an emission map with integrated luminosity and intensity extensions."""
    f=_fits();h=_base(m.ion,m.wavelength);d=_distance(distance_pc)
    if d is not None:h["DISTPC"]=d
    _spatial(h,m.horizontal_edges_pc,m.vertical_edges_pc,ha=m.horizontal_axis,va=m.vertical_axis,distance_pc=d,sky_center_deg=sky_center_deg,sky_pa_deg=sky_pa_deg)
    return _write(path,[f.PrimaryHDU(header=_base(m.ion,m.wavelength)),
        _image("SCI",m.luminosity_map,h,"erg s-1"),
        _image("INTENSITY",m.surface_brightness,h,"erg s-1 cm-2 sr-1")],overwrite)

def write_channel_fits(cube,path,vmin_kms,vmax_kms,*,distance_pc=None,sky_center_deg=None,sky_pa_deg=0.,overwrite=False):
    """Write a velocity-integrated channel map with exact velocity bounds."""
    f=_fits(); m=channel_map(cube,vmin_kms,vmax_kms);h=_base(cube.ion,cube.wavelength)
    h["VLOWER"]=vmin_kms;h["VUPPER"]=vmax_kms
    _spatial(h,cube.horizontal_edges_pc,cube.vertical_edges_pc,ha=cube.horizontal_axis,va=cube.vertical_axis,distance_pc=_distance(distance_pc),sky_center_deg=sky_center_deg,sky_pa_deg=sky_pa_deg)
    return _write(path,[f.PrimaryHDU(header=_base(cube.ion,cube.wavelength)),_image("SCI",m.luminosity_map,h,"erg s-1")],overwrite)

def write_emissivity_fits(line,path,*,overwrite=False):
    """Write a complete uniform Cartesian emissivity lattice (FITS x,y,z).

    SCI is intrinsic; selected lines add REGWEIGHT and EFFEMIS (SCI * weight).
    """
    f=_fits();project(line,axis="z") # accepted geometry checks
    c=line.plasma.cells
    info=[_uniform_axis(p,w,line.emissivity.size) for p,w in zip(c.position_cm,c.width_cm)]
    (ix,nx,xe,_),(iy,ny,ye,_),(iz,nz,ze,_)=info
    a=np.empty((nz,ny,nx));a[iz,iy,ix]=line.emissivity
    h=_base(line.ion,line.matched_wavelength)
    for i,e in enumerate((xe,ye,ze),1):_linear(h,i,e/PC,"LINEAR","pc","xyz"[i-1])
    hdus=[f.PrimaryHDU(header=_base(line.ion,line.matched_wavelength)),_image("SCI",a,h,"erg s-1 cm-3")]
    if line.plasma.selection is not None:
        selection=line.plasma.selection
        weights=np.empty_like(a); weights[iz,iy,ix]=selection.weights
        hdus[0].header["REGMETH"]=selection.method
        hdus[0].header["REGSUB"]=selection.subdivisions
        hdus[0].header["REGVOL"]=(selection.effective_volume_cm3,"Selected volume (cm3)")
        hdus.extend([_image("REGWEIGHT",weights,h,"1"),_image("EFFEMIS",a*weights,h,"erg s-1 cm-3")])
        from .filters import FilterSelection
        if isinstance(selection,FilterSelection):
            mask=np.empty(a.shape,dtype=np.uint8); mask[iz,iy,ix]=selection.mask
            hdus[0].header["PHYFILT"]=(True,"Physical cell filter applied")
            hdus[0].header["FILTCNT"]=selection.matching_cells
            hdus[0].header.add_history("Physical filter: "+ascii(selection.predicate))
            hdus.append(_image("FILTMASK",mask,h,"1"))
            if selection.geometry is not None:
                geom=np.empty_like(a); geom[iz,iy,ix]=selection.geometry.weights
                hdus.append(_image("GEOWEIGHT",geom,h,"1"))
    return _write(path,hdus,overwrite)
