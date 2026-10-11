#!/usr/bin/env python3
"""Render frozen AlphaFold models using their residue pLDDT values."""
import os,json
from pathlib import Path
os.environ['PYMOL_BATCH']='1'
import pymol
from pymol import cmd
ROOT=Path(os.environ.get('GLOF_FIG_OUT','revision/output/figures'))
models=json.loads((ROOT/'structure_models.json').read_text())
pymol.finish_launching(['pymol','-cq'])
for gene,meta in models.items():
    cmd.reinitialize()
    cmd.load(meta['pdb_path'],'prot')
    cmd.hide('everything'); cmd.show('cartoon','prot')
    for name,color in [('very_high','#0053D6'),('high','#65CBF3'),('low','#FFDB13'),('very_low','#FF7D45')]:
        cmd.set_color(name,[int(color[i:i+2],16)/255 for i in (1,3,5)])
    cmd.color('very_low','prot and b < 50')
    cmd.color('low','prot and not b < 50 and b < 70')
    cmd.color('high','prot and not b < 70 and b < 90')
    cmd.color('very_high','prot and not b < 90')
    cmd.set('cartoon_fancy_helices',1); cmd.set('cartoon_smooth_loops',0)
    cmd.set('orthoscopic',1); cmd.set('antialias',2); cmd.set('depth_cue',0)
    cmd.set('ray_shadows',0); cmd.set('specular',.15); cmd.set('ambient',.6)
    cmd.set('ray_opaque_background',1); cmd.bg_color('white')
    cmd.orient('prot')
    if gene == 'CASR': cmd.rotate('z',90)
    cmd.zoom('prot',buffer=3)
    cmd.ray(1200,1000); cmd.png(str(ROOT/f'{gene}_confidence.png'),dpi=300)
    print(gene,flush=True)
cmd.quit()
