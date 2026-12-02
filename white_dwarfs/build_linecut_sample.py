"""Build the white dwarf comparison samples from the Gaia DR3 WD-region query.

Input:  gaia_cmd_wd_region.parquet (written by get_gaia_cmd.py)
Cuts:   G < 21, M_G > 10 + 3 (G_BP - G_RP), -0.8 <= G_BP - G_RP <= 1.3
Output: sample_linecut_G21.parquet   (all distances)
        sample_linecut_100pc.parquet (parallax > 10 mas; used for Fig. 6 and Fig. S5)
"""
import pandas as pd
Z='.'
reg=pd.read_parquet(f'{Z}/gaia_cmd_wd_region.parquet')
reg=reg[(reg.phot_g_mean_mag<21)]
line=reg[(reg.abs_g> 10.0+3.0*reg.bp_rp)&(reg.bp_rp>=-0.8)&(reg.bp_rp<=1.3)]
line.to_parquet('sample_linecut_G21.parquet',index=False)
line[line.parallax>10].to_parquet('sample_linecut_100pc.parquet',index=False)
print('sample_linecut_G21.parquet', len(line), 'sample_linecut_100pc.parquet', int((line.parallax>10).sum()))
