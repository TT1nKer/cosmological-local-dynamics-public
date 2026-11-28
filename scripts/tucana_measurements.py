"""Rebuild the six HST rows and sky directions from checksum-verified public inputs."""
import csv
import io
import json
from pathlib import Path

from read_escape_edge_astrometry import SOURCES, cells, numbers, source

OUT=Path(__file__).resolve().parents[1]/"results/tucana_passage"


def main():
    hst=source("Bennet 2025",False).decode()
    catalog={r['key']:r for r in csv.DictReader(io.StringIO(source('Pace LVDB',False).decode()))}
    galaxies={}
    for name,key in [('Aquarius','aquarius_1'),('Cetus','cetus_1'),('Leo T','leo_t'),('Pegasus','pegasus_dirr'),
                     ('Pisces','lgs_3'),('Tucana','tucana_1')]:
        row,=cells(hst,name,8)
        table3=next(v for v in cells(hst,name,7) if all(len(numbers(c))==2 for c in v[1:]))
        values=[numbers(row[i]) for i in (1,2,3,4,5)]
        assert all(len(v)==2 for v in values)
        galaxies[name]=dict(center_deg=[float(catalog[key]['ra']),float(catalog[key]['dec'])],
            lvdb_key=key,D_kpc=values[0],published_D_m31_kpc=values[1],vlos_kms=values[2],
            pm_east_masyr=values[3],pm_north_masyr=values[4],
            published_galactocentric_xyz_vxyz=[numbers(x)[0] for x in table3[1:]])
    result=dict(galaxies=galaxies,M31=dict(center_deg=[10.684,41.269],D_kpc=[776.2,21.,22.],vlos_kms=[-301.,1.]),
        alternative_tucana=dict(D_kpc=[887.,49.],vlos_kms=[180.,1.3]),
        pre_HST_tucana_forecast_masyr=[.0206,-.0754],
        sources=dict(HST=dict(url=SOURCES['Bennet 2025'][1],member=SOURCES['Bennet 2025'][2],sha256=SOURCES['Bennet 2025'][3],
                              table='Tables 2 and 3, heliocentric astrometry and independent Galactocentric check'),
                     centroids=dict(url=SOURCES['Pace LVDB'][1],sha256=SOURCES['Pace LVDB'][3]),
                     M31_distance='https://arxiv.org/html/2206.02801#S4',
                     M31_center_LOS_and_pre_HST_forecast='https://arxiv.org/html/2207.02229',
                     alternate_Tucana_distance_and_reduced_spectroscopy='https://doi.org/10.1051/0004-6361/201937240'))
    (OUT/'measurements.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    main()
