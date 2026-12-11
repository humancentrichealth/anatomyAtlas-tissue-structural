# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Read back native cut descriptors and requalify their cap centroids."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from subprocess import run
import json
import sys
import author as a
from specimens import PLANES

LOCALS={
 'osteon-bridge-normal':('osteon',[1,0,0,0],'open-anatomical-canal'),
 'trabecular-arch-registered-marrow-interface':('marrow',PLANES['transverse-osteon-and-trabecular-arch'],'occupied-interface'),
 'trabecular-arch-intact-marrow-tissue':('marrow-intact',PLANES['transverse-osteon-and-trabecular-arch'],'intact'),
 'axial-marrows-sinusoidal-blood-lumen':('sinusoid',PLANES['transverse-osteon-and-trabecular-arch'],'lumen'),
 't-tubule-normal-patent-transverse-route':('triad',PLANES['longitudinal-sarcomere-triad-and-enthesis-tidemark'],'open-anatomical-canal'),
 'first-terminal-cisterna-transverse':('first',PLANES['longitudinal-sarcomere-triad-and-enthesis-tidemark'],'lumen'),
 'second-terminal-cisterna-transverse':('second',PLANES['longitudinal-sarcomere-triad-and-enthesis-tidemark'],'lumen'),
 'axial-chondron-intact-cell':('chondron',PLANES['axial-chondron-lacunar-capsule'],'morphology-only'),
 'longitudinal-enthesis-tidemark-four-zones':('enthesis',PLANES['longitudinal-sarcomere-triad-and-enthesis-tidemark'],'morphology-only')}

def configure(tag,source,variant):
    base=a.HERE/tag
    leaf=a.HERE/source/'export'/(a.SLUG+'.10d')
    candidates=[(name,'whole',plane,'cardinal',leaf) for name,plane in PLANES.items()]
    candidates += [(name,key,plane,mode,a.HERE/f'local-{key}-{("c" if key in ("first","triad","marrow","marrow-intact","sinusoid") else variant)}'/'export'/'source.10d')
                   for name,(key,plane,mode) in LOCALS.items()]
    inputs=[]; outputs=[]; rows=[]; sections={}
    for i,(name,key,plane,mode,path) in enumerate(candidates):
        alias='shape_'+str(i); token='cut_'+str(i)
        keyname=('diagnostics/' if mode=='cardinal' else 'sections/')+name+'.json'
        inputs.append((alias,'10d',a.long_path(path)))
        rows.append(a.inv(token,'manifold.configure_interactive_cutaway',
                          '{source:'+json.dumps(alias)+',plane_abcd:'+json.dumps(plane)+'}'))
        outputs.append('{key:'+json.dumps(keyname)+',resource:'+token+'.descriptor}')
        sections[name]={'targetKey':key,'mode':mode,'nativeMember':'outputs/'+keyname,
                        'sourceLeaf':a.pin(path),'sourceField':a.pin(path.with_suffix('.sdfb')),
                        'planeABCD':plane}
    folder=a.produce(base,a.source(rows,outputs),'section-replay.hmc',inputs)
    for name,row in sections.items():
        path=folder/row['nativeMember'][8:]
        desc=json.loads(path.read_bytes())
        assert desc['source_sha256']==row['sourceLeaf']['sha256']
        labels={str(x['surface_region']):x['iri'] for x in desc['pick_groups']}
        row.update({'descriptor':a.pin(path),'rawTissueTriangles':desc['cut_wall_triangles'],
                    'rawLumenTriangles':desc['lumen_triangles'],'nativePickGroups':labels})
        print(name,desc['cut_wall_triangles'],desc['lumen_triangles'],flush=True)
    a.save(base/'descriptor-registration.json',{'sections':sections})

def measure(tag):
    root=a.HERE/tag
    items=json.loads((root/'descriptor-registration.json').read_bytes())['sections']
    def one(item):
        name,row=item
        cmd=[sys.executable,'-B',str(a.HERE/'native_cap_replay.py'),row['sourceLeaf']['path'],
             row['sourceField']['path'],*map(str,row['planeABCD'])]
        if row['mode']=='occupied-interface':
            cmd.append('include='+items['trabecular-arch-intact-marrow-tissue']['sourceLeaf']['path'])
        out=run(cmd,cwd='C:/github/synth',encoding='utf8',capture_output=True,timeout=400)
        if out.returncode:raise RuntimeError((name,out.stderr))
        geometry=json.loads(out.stdout)
        assert geometry['rawTissueTriangles']==row['rawTissueTriangles']
        assert geometry['rawLumenTriangles']==row['rawLumenTriangles']
        row['nativeCentroidReplay']=geometry
        row['qualifiedTissueTriangles']=geometry['qualifiedTissueCentroids']
        row['genuineLumenTriangles']=sum(group['exactContourCentroids'] for group in geometry['connectedPositiveCapGroups'])
        print(name,row['qualifiedTissueTriangles'],row['genuineLumenTriangles'],flush=True)
        return name,row
    with ThreadPoolExecutor(max_workers=5) as pool:
        selected=dict(pool.map(one,((k,v) for k,v in items.items() if v['mode']!='cardinal')))
    a.save(root/'physical-centroid-replay.json',{'sections':selected})

if __name__=='__main__':
    if sys.argv[1]=='measure':measure(sys.argv[2])
    else:configure(*sys.argv[1:])
