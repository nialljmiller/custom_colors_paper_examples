"""Fraction of colour-magnitude-selected red white dwarfs (BP-RP > 0.65, 13 <= M_G < 15) that a
Gaia DR3 DSC cut (classprob_dsc_combmod_whitedwarf = wd_prob >= 0.5) keeps.
Reference sample: the WD-region query gaia_cmd_wd_region.parquet (parallax_over_error>10, RUWE<1.4),
with the cuts of the comparison sample: G<21, M_G > 10 + 3(BP-RP), -0.8 <= BP-RP <= 1.3
(as in build_linecut_sample.py -> sample_linecut_G21 / _100pc). 'Kept' = source_id present in
gaia_cmd_all_plus_dsc_wds.parquet with wd_prob >= 0.5. Output: dsc_red_fraction.csv."""
import pandas as pd, numpy as np
Z='.'
reg=pd.read_parquet(f'{Z}/gaia_cmd_wd_region.parquet')
reg=reg[reg.phot_g_mean_mag<21]
line=reg[(reg.abs_g>10.0+3.0*reg.bp_rp)&(reg.bp_rp>=-0.8)&(reg.bp_rp<=1.3)]
# consistency with archived samples
for nm,sub in [('G21',line),('100pc',line[line.parallax>10])]:
    arch=pd.read_parquet(f'sample_linecut_{nm}.parquet')
    print(nm,'rebuilt',len(sub),'archived',len(arch),'same ids',set(sub.source_id)==set(arch.source_id))
allp=pd.read_parquet(f'{Z}/gaia_cmd_all_plus_dsc_wds.parquet',columns=['source_id','wd_prob'])
dscids=set(allp.source_id[allp.wd_prob>=0.5]); print('DSC wd_prob>=0.5 ids',len(dscids))
d2=pd.read_parquet(f'{Z}/gaia_cmd_dsc_wds.parquet',columns=['source_id','wd_prob']); print('gaia_cmd_dsc_wds rows',len(d2),'min wd_prob',d2.wd_prob.min(),'same id set', set(d2.source_id)==dscids)
line=line.assign(kept=line.source_id.isin(dscids))
rows=[]
for dist,sub in [('all distances (G<21)',line),('within 100 pc (parallax>10 mas)',line[line.parallax>10])]:
    for lab,lo,hi in [('13-15',13,15),('13-14',13,14),('14-15',14,15)]:
        for col,cm in [('BP-RP>0.65',sub.bp_rp>0.65),('BP-RP<=0.65',sub.bp_rp<=0.65)]:
            s=sub[(sub.abs_g>=lo)&(sub.abs_g<hi)&cm]
            rows.append(dict(sample=dist,M_G=lab,colour=col,N_linecut=len(s),N_kept_by_DSC=int(s.kept.sum()),frac_kept=s.kept.mean() if len(s) else np.nan))
t=pd.DataFrame(rows); t.to_csv('dsc_red_fraction.csv',index=False)
pd.set_option('display.width',200); print(t.to_string(index=False))
