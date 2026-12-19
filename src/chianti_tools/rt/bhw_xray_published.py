"""Offline, data-only readers. No atomic-structure executable is required.

CDS J/A+A/484/879: fixed-width fields as defined in the catalog ReadMe.
The CDS axes are kept as published, not assumed incident/excess energies.
No interpolation, extrapolation, or production activation.
"""
import hashlib
import math
import re
from pathlib import Path

RYD_KEV = 0.013605693122994
MEC2_KEV = 510.99895069
PI_A0_SQ_CM2 = math.pi * (5.29177210903e-9)**2
CDS_RYD = (700, 800, 900, 1000, 1200, 1500)
CDS_LOGT = (5.6, 5.8, 6., 6.2, 6.4, 6.6, 6.8, 7., 7.2, 7.4, 7.6, 7.7)

def require(ok, message):
    if not ok:
        raise ValueError(message)

def digest_bytes(raw):
    return hashlib.sha256(raw).hexdigest()

def checked_bytes(path, expected):
    require(isinstance(expected, str) and re.fullmatch('[0-9a-f]{64}', expected), 'invalid SHA256')
    raw = Path(path).read_bytes()
    require(digest_bytes(raw) == expected, 'raw SHA256 mismatch')
    return raw

def number(s):
    # CDS exponential notation and Fortran D exponents; no implicit zeros.
    s = s.strip()
    require(re.fullmatch(r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][+-]?\d+)?', s), 'malformed numeric field')
    v = float(s.replace('D', 'E').replace('d', 'e'))
    require(math.isfinite(v) and v >= 0, 'nonfinite or negative data')
    return v

def fixed_rows(raw, width, count):
    rows = raw.decode('ascii').splitlines()
    require(len(rows) == count and all(len(x) == width for x in rows), 'CDS record count/width')
    return rows

def pair(row):
    i, j = int(row[:2]), int(row[3:5])
    require(1 <= i < j <= 25 and row[2] == ' ', 'CDS level pair')
    return i, j

def cds_collision(raw, *, table):
    """Retain raw Omega or Upsilon separately, including all 300 transitions."""
    require(table in (4, 5), 'CDS collision table must be 4 or 5')
    axis = CDS_RYD if table == 4 else CDS_LOGT
    result = {}
    for row in fixed_rows(raw, 5 + 9*len(axis), 300):
        ij = pair(row)
        require(ij not in result, 'duplicate CDS transition')
        require(all(row[5+9*k] == ' ' for k in range(len(axis))), 'CDS field separator')
        result[ij] = tuple(number(row[6+9*k:14+9*k]) for k in range(len(axis)))
    require(set(result) == {(i,j) for i in range(1,25) for j in range(i+1,26)}, 'incomplete CDS transitions')
    return result

def cds_levels(raw):
    """GRASP3 QED corrected energy column; comparison columns not consumed."""
    result = {}
    for row in fixed_rows(raw, 77, 25):
        i = int(row[:2])
        require(1 <= i <= 25 and i not in result and row[3:5].strip() and row[6:18].strip(), 'CDS level identity')
        result[i] = dict(configuration=row[3:5].strip(), term=row[6:18].strip(), energy_Ryd=number(row[59:68]))
    require(set(result)==set(range(1,26)) and result[1]['energy_Ryd']==0, 'CDS ground/level completeness')
    return result

def cds_radiative(raw, *, table):
    """Read both multipoles; no missing channels inferred from absent rows."""
    require(table in (2,3), 'CDS radiative table must be 2 or 3')
    result = {}
    for row in fixed_rows(raw, 75, 197 if table==2 else 189):
        ij = pair(row)
        require(ij not in result, 'duplicate CDS radiative pair')
        require(all(row[5+10*k]==' ' for k in range(7)), 'CDS field separator')
        values = tuple(number(row[6+10*k:15+10*k]) for k in range(7))
        result[ij] = dict(published_DEij=values[0], A_dipole_s_1=values[1], A_quadrupole_s_1=values[4])
    return result

def provenance(meta):
    require(meta.get('schema') == 'ct-published-excitation-v1', 'schema')
    for k in ('citation','source_url','table_id','version','convention_reference','rights_reference','lower_level','upper_level'):
        require(isinstance(meta.get(k),str) and meta[k].strip(), 'missing provenance: '+k)
    require(meta['lower_level'] != meta['upper_level'], 'identical levels')
    require(meta.get('rights_status') in ('restricted_private','permission_pending','redistribution_verified'), 'explicit rights status')
    require(meta.get('method') in ('relativistic_distorted_wave','dirac_r_matrix','other_benchmark'), 'method')
    z, q = meta.get('Z'), meta.get('charge')
    require(type(z) is int and type(q) is int and 1 <= z <= 118 and 0 <= q < z, 'ion identity')

def read_two_column(path, meta):
    """Reviewed two-column ASCII extraction of published data.

    First noncomment column = energy, second = cross section or Omega.
    Hash original file and extraction separately at the acquisition layer.
    Never convert effective collision strengths. No implicit threshold node.
    """
    provenance(meta)
    raw = checked_bytes(path, meta.get('sha256'))
    threshold = float(meta['threshold_keV'])
    require(math.isfinite(threshold) and threshold>0, 'threshold')
    axis, unit = meta.get('energy_axis'), meta.get('energy_unit')
    require(axis in ('incident','excess','threshold_ratio'), 'energy axis')
    scales = {'eV':.001,'keV':1.,'Ryd':RYD_KEV}
    require((axis=='threshold_ratio' and unit=='dimensionless') or (axis!='threshold_ratio' and unit in scales), 'energy units')
    quantity, convention = meta.get('quantity'), meta.get('sigma_convention')
    if quantity=='cross_section':
        require(convention in ('cm2','barn','megabarn','1e-20_cm2'), 'cross section units')
    else:
        require(quantity=='collision_strength' and convention in ('nonrel_E_over_Ryd','rel_p2_over_2m_Ryd'), 'unresolved or effective collision strength convention')
        require(type(meta.get('g_lower')) is int and meta['g_lower']>0, 'statistical weight')
    E=[]; sigma=[]
    for line in raw.decode('ascii').splitlines():
        line=line.strip()
        if not line or line.startswith('#'): continue
        cols=line.split()
        require(len(cols)==2, 'expected two columns')
        x,y=map(number,cols)
        e=x*threshold if axis=='threshold_ratio' else x*scales[unit]+(threshold if axis=='excess' else 0.)
        require(math.isfinite(e) and e>=threshold and (not E or e>E[-1]), 'invalid or unordered incident energy')
        if quantity=='cross_section':
            v=y*{'cm2':1.,'barn':1e-24,'megabarn':1e-18,'1e-20_cm2':1e-20}[convention]
        else:
            k=e/RYD_KEV
            if convention=='rel_p2_over_2m_Ryd': k*=1+e/(2*MEC2_KEV)
            v=PI_A0_SQ_CM2*y/(meta['g_lower']*k)
        require(math.isfinite(v) and (y==0 or v>0), 'cross section overflow/underflow')
        E.append(e); sigma.append(v)
    require(len(E)>=2, 'insufficient energy nodes')
    return dict(energy_keV=E,sigma_cm2=sigma,threshold_keV=threshold,
                threshold_node_present=E[0]==threshold,upper_support_keV=E[-1],
                source_sha256=meta['sha256'],production_activation=False)
