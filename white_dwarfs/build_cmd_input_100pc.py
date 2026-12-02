"""Input table for plot_gaia_cmd.py (gaia_wd_cmd_mesa_overlay_apj.pdf).

Background: gaia_cmd_all.parquet (random_index subsample, parallax_over_error>10, RUWE<1.4, G<21)
restricted to parallax > 10 mas. White dwarfs: the 100 pc line-cut sample sample_linecut_100pc.parquet
(written by build_linecut_sample.py). The two tables are concatenated and de-duplicated on source_id.
Output: gaia_cmd_100pc_bg_plus_linecut_wds.parquet."""
import pandas as pd
Z='.'
bg=pd.read_parquet(f'{Z}/gaia_cmd_all.parquet'); bg=bg[bg.parallax>10]
wd=pd.read_parquet('sample_linecut_100pc.parquet')
cols=['source_id','phot_g_mean_mag','bp_rp','parallax','parallax_over_error','ruwe','abs_g']
m=pd.concat([bg[cols],wd[cols]],ignore_index=True).drop_duplicates('source_id')
m.to_parquet('gaia_cmd_100pc_bg_plus_linecut_wds.parquet',index=False)
print('background 100pc',len(bg),'linecut WDs',len(wd),'overlap',len(bg)+len(wd)-len(m),'merged',len(m))
