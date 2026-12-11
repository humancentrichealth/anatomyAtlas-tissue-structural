# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native half-sections for discovering the registered internal specimens."""
import json
import sys
import author as a
import specimens as s
from native import mount,put

def clip(rows,prefix,parts,origin,normal):
    result=[]
    for n,(key,mesh,color) in enumerate(parts):
        var=f'{prefix}_{n}'
        rows.append(a.inv(var,'manifold.bisect_plane','{mesh:'+mesh+',plane_origin:'+json.dumps(origin)+
                     ',plane_normal:'+json.dumps(normal)+',clear_outer:true,clear_inner:false,fill_cap:false}'))
        result.append((key,var,color))
    return result

def make(tag):
    rows=[]; outputs=[]
    osteon,cells=s.osteon(rows,cells=True)
    _,marrow=s.marrow(rows,fabric=True)
    chondron=s.chondron(rows)
    triad=s.triad(rows)
    sarcomere=s.sarcomere(rows)
    enthesis=s.enthesis(rows)
    optical_offset=[0,0,.000137]
    displays={
       'longitudinal_osteon_canal_half':clip(rows,'opened_cortex',[('osteonal-matrix',osteon,s.BONE)],optical_offset,[0,0,1]),
       'trabecular_marrow_half':clip(rows,'opened_marrow',marrow,optical_offset,[0,0,1]),
       'chondron_pericellular_half':clip(rows,'opened_chondron',chondron,optical_offset,[0,0,1]),
       'triad_membrane_half':clip(rows,'opened_triad',triad,optical_offset,[0,0,1]),
       'sarcomere_myofilament_architecture':sarcomere,
       'fibrocartilaginous_four_zone_tidemark':enthesis}
    for part in ('transverse','oblique'):
        bands=s.old.lamella_parts(rows,part)
        displays[part+'_osteonal_lamellae']=[(k.replace('_','-'),k,s.BONE if i%2==0 else s.OCHRE)
                                           for i,k in enumerate(bands)]
    for name,parts in displays.items():
        mount(rows,name,parts)
        slug=name.replace('_','-')
        outputs.extend((put('views/'+slug+'.10d',name+'.container_10d'),put('views/'+slug+'.png',name+'.turntable_png')))
    return a.produce(a.HERE/tag,a.source(rows,outputs),'registered-interior.hmc')

if __name__=='__main__':print(make(sys.argv[1]))
