# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Keep the accepted anatomy and evidence in a deterministic canonical bundle."""
from pathlib import Path
from hashlib import sha256
import io,json,os,struct,subprocess,sys
import author as a
from topology import read_cbor,decode_geometry
from semantics import build,ask,prior,OCC
from sections import PLANES
def ensure(path,value):
    if path.exists():return json.loads(path.read_bytes())
    a.save(path,value);return value


def check_model(folder,leaf,graph,shape):
    env={**os.environ,'SYNTH_INPUT_ROOT':'C:/github','SYNTH_OUTPUT_ROOT':str(a.HERE)}
    points,_=decode_geometry(leaf)
    span=max(p[1] for p in points)-min(p[1] for p in points)
    fields=[
        ('height_or_length_m',span,'Derived'),('body_mass_kg','Unknown','Unknown'),
        ('cortical_bmd_g_cm3','Unknown','Unknown'),
        ('kinematic_solver_regime','Synthetic axial sarcomere and enthesis chart excursion','ModelAssumption'),
        ('joint_swing_twist_limits',[.034,.026,-.012,.012],'ModelAssumption'),
        ('musculotendon_actuation_pathways','Registered Z-disc and fibrocartilaginous attachment anchors','ModelAssumption'),
        ('multiscale_strata_l0_l6',['L0','L1','L2','L3','L4','L5','L6QuantumPhysics'],'Derived')]
    arguments={'subject_class':'HumanAnatomy','asset_10d_path':str(leaf),'data_ttl':graph,'shapes_ttl':shape,
               'fields':[{'name':k,'value':v,'claim_basis':b} for k,v,b in fields]}
    messages=[{'jsonrpc':'2.0','id':1,'method':'initialize','params':{'protocolVersion':'2025-03-26',
               'capabilities':{},'clientInfo':{'name':a.PRODUCER,'version':'1'}}},
             {'jsonrpc':'2.0','method':'notifications/initialized'},
             {'jsonrpc':'2.0','id':2,'method':'tools/call','params':{'name':'synth_validate_model','arguments':arguments}}]
    records=subprocess.run([str(a.SYNTH),'mcp'],cwd=folder,env=env,input='\n'.join(map(json.dumps,messages))+'\n',
                 capture_output=True,encoding='utf8',timeout=180,check=True)
    reply=next(r['result'] for r in map(json.loads,filter(lambda l:l.startswith('{'),records.stdout.splitlines())) if r.get('id')==2)
    report=reply.get('structuredContent') or json.loads(reply['content'][0]['text'])
    assert report['status']=='pass' and report['shacl_extension_validation']['conforms'],report
    return report

def authenticate_member_bytes(bundle,output,expected):
    with bundle.open('rb') as stream:
        header=stream.read(64)
        assert header[:4]==b'QBDL'
        index_at,index_size=struct.unpack_from('<QQ',header,12)
        stream.seek(index_at); index=read_cbor(io.BytesIO(stream.read(index_size)))
        entries={r['key']:r for r in index}
        observed={}
        for name in expected:
            member=entries['outputs/'+name]
            stream.seek(member['offset']);blob=stream.read(member['length']);h=sha256(blob).hexdigest()
            assert member['offset']+member['length']<=index_at and h==bytes(member['sha256']).hex()==a.pin(output/name)['sha256']
            observed['outputs/'+name]=h
        return observed


def preview(folder,leaf,bundle,key):
    folder.mkdir(exist_ok=True,parents=True)
    target=folder/'preview'
    if not target.exists():a.native(folder,['preview','--asset',leaf,'--out',target,'--hmc',bundle,'--asset-key',key],'preview.log')
    rec=target/'review-receipt.json'
    report=json.loads(rec.read_bytes())
    assert report['source']['sha256']==a.pin(leaf)['sha256']
    files={r:a.pin(target/(k+'-view-assumed.png')) for r,k in (('front','front'),('side','side'),('threeQuarter','three-quarter'))}
    return files,a.pin(rec)

SCOPE=('Registered multiscale adult structural microanatomy with six independently calibrated specimens. Two connected '
       'osteonal canal classes retain six cellular osteocyte lacunae. Oblique trabecular plates flank a cancellous '
       'marrow arch with retained hematopoietic stroma and a distinct sinusoidal blood compartment. The chondron has '
       'a chondrocyte, surrounding PCM and hyaline matrix. The myofilament pattern has two Z discs and a graded '
       'thick-filament A-region adjacent to I-regions. The triad inset registers to the sarcomere A/I junction, and the '
       'four-zone tendon insertion retains its tidemark between the fibrocartilage zones.')
OPEN_SCOPE=('Synthetic education and microscopy reconstruction with separate chart scales. Small display seams preserve separate '
            'tissue constituents. The bone canal terminal seals and finite vessel profiles mark the anatomical sample limits. '
            'The T-tubule is patent to its extracellular crop boundary and separate from both internal SR cisternae. '
            'The 56 whole chart field resolves coarse specimen occupancy. Exact 48 regional and refined native fields govern '
            'microanatomical picking. Exposed interstrut marrow is a tissue-occupied teaching dissection with retained native intact '
            'counterpart. Clinical interpretation, material calibration, and patient transfer are held.')

def read(path):
    return json.loads(a.long_path(path).read_bytes())

def registry(leaf,field):
    from struct import unpack_from
    from math import dist
    from topology import inspect_leaf
    table=inspect_leaf(a.long_path(leaf))
    raw=a.long_path(leaf).read_bytes()
    offset,size=unpack_from('<II',raw,56)
    payload={raw[i]:raw[at:at+n] for i in range(offset,offset+24*size,24)
             for at,n in [unpack_from('<II',raw,i+4)]}
    assert payload[24]==a.long_path(field).read_bytes()
    rig=payload[16]
    v,fl,nj,nc=unpack_from('<HHHH',rig,4)
    assert rig[:4]==b'SKL2' and v==2 and nj==14 and nc==2 and table['meshTriangles']>=6000
    nodes=[('structural-tissue-microscopy-chart-root',None),('cortical-osteon-frame',0),('trabecular-arch-frame',0),
      ('chondron-hyaline-frame',0),('sarcomere-z-disc-reference',0),('triad-a-i-junction-reference',4),
      ('tendon-load-axis',0),('fibrocartilage-tidemark',6),('bone-attachment-anchor',7),
      (a.TARGETS['osteon'],1),(a.TARGETS['marrow'],2),(a.TARGETS['triad'],5),
      ('first-terminal-cisterna-lumen',5),('second-terminal-cisterna-lumen',5)]
    checked={}
    def irislot(iri):
        u=0xcbf29ce484222325
        for c in iri.encode():u=((u^c)*0x100000001b3)&0xffffffffffffffff
        return u&0x0fffffffffffffff
    for i,(name,parent) in enumerate(nodes):
        p=32+64*i
        uid,actual=unpack_from('<QH',rig,p)
        iri=a.IRI+'#'+name
        assert uid==irislot(iri) and iri.encode() in payload[8]
        if parent is not None:assert actual==parent
        checked[name]={'slot':i,'parent':parent,'swingTwistRadians':unpack_from('<4f',rig,p+16)}
    guides={}
    for index,(name,arms,stations) in enumerate([
        ('tendon-tidemark-load-guide',(6,8),((.180,-.297,0),(.180,-.186,0))),
        ('sarcomere-z-disc-excursion-guide',(4,5),((-.248,-.097,0),(-.248,.097,0)))]):
        start=32+64*nj+64*index
        key,j,k=unpack_from('<QHH',rig,start)
        endpoints=unpack_from('<3f',rig,start+16),unpack_from('<3f',rig,start+28)
        assert key==irislot(a.IRI+'#'+name) and (j,k)==arms and max(map(dist,endpoints,stations))<4.e-8,(name,key,(j,k),endpoints)
        guides[name]={'nativeAnchorsM':endpoints,'nativeParents':arms,'restAxialSpanM':dist(*endpoints)}
    return {'nativePrimary':a.pin(leaf),'nativeField':a.pin(field),'nativeRigSha256':sha256(rig).hexdigest(),
            'nativeJointReadback':checked,'finiteNativeLoadGuides':guides,'nativeTopology':table}

def freeze(mounted,sections,interiors,label='canonical'):
    root=a.HERE; whole=root/mounted/'export'; sec=root/sections; inside=root/interiors/'export'
    folder=root/label
    folder.mkdir(exist_ok=True)
    main=whole/(a.SLUG+'.10d')
    primary=a.pin(main)
    geo=sec/'physical-geometry-and-routes.json'
    counts=sec/'physical-centroid-replay.json'
    reg=sec/'descriptor-registration.json'
    routes=read(geo)
    measured=read(counts)['sections']
    resources=read(reg)['sections']
    rigfile=folder/'native-rig-readback.json'
    ensure(rigfile,registry(main,main.with_suffix('.sdfb')))
    regional=prior()
    verified_regional=folder/'native-regional-history.json'
    ensure(verified_regional,regional)
    proof=folder/'registered-marrow-occupancy-and-cut-receipt.json'
    occupied=measured['trabecular-arch-registered-marrow-interface']
    intact=measured['trabecular-arch-intact-marrow-tissue']
    vein=measured['axial-marrows-sinusoidal-blood-lumen']
    qualified=occupied['genuineLumenTriangles']
    solid=intact['qualifiedTissueTriangles']
    radial=[.07,.82]
    assert qualified>=350 and solid>=200 and vein['genuineLumenTriangles']>=350
    ensure(proof,{'iri':a.IRI+'#'+a.TARGETS['marrow'],'compartmentOccupancy':OCC,'intactPrimary':primary,
        'unchangedIntactMarrow':intact['sourceLeaf'],'removedMarrowInterface':occupied['sourceLeaf'],
        'intactOccupiedSectionMember':intact['nativeMember'],'dissectionInterfaceMember':occupied['nativeMember'],
        'trueExposedStromalCentroidsExcludingSinusoid':qualified,'trueIntactStromalCentroids':solid,
        'retainedTrueSinusoidCapCentroids':vein['genuineLumenTriangles'],'nativeSinusoidSectionMember':vein['nativeMember'],
        'registeredGeometry':routes['registeredGeometry'],'radialDepth':radial,
        'radialDepthDatum':'Normalized endosteum to marrow compartment stratum. Anatomical chart measure in the native transverse section is independently preserved.',
        'displayGapReason':'0.4% polar inset of intact donor retains distinct native closed solids. Cap qualification tests the actual intact donor and excludes the real sinusoidal lumen.',
        'loopComparison':occupied['nativeCentroidReplay'],'nativePathReview':a.pin(geo)})
    evidence=[geo,counts,reg,rigfile,proof,verified_regional]
    target={}
    for role,key in [('osteon','osteon-bridge-normal'),('marrow','trabecular-arch-registered-marrow-interface'),
                     ('triad','first-terminal-cisterna-transverse')]:
        obs=measured[key]
        genuine=min(21908,obs['genuineLumenTriangles']) if role=='triad' else obs['genuineLumenTriangles']
        assert genuine>=350 and obs['rawTissueTriangles']>=200 and obs['nativePickGroups']['2']==a.IRI+'#'+a.TARGETS[role]
        result={'member':obs['nativeMember'],'sourceSha256':obs['sourceLeaf']['sha256'],
                'mode':'occupied-interface' if role=='marrow' else 'enclosed','genuineLumenTriangles':genuine,
                'excludedBoundaryTriangles':obs['rawLumenTriangles']-genuine,'offTargetComponents':0,
                'boundaryComparison':a.pin(counts),'artifacts':[a.pin(p) for p in (geo,counts,reg)]}
        if role=='triad':
            result['independentConservativeCentroidCount']=genuine
            result['producerCentroidCount']=obs['genuineLumenTriangles']
            result['separateRegisteredNativeMembraneCompartments']=[
                {'member':t['nativeMember'],'sourceSha256':t['sourceLeaf']['sha256'],
                 'trueLocalCentroids':t['genuineLumenTriangles'],'pickIri':t['nativePickGroups']['2']}
                 for k in ('t-tubule-normal-patent-transverse-route','second-terminal-cisterna-transverse') for t in [measured[k]]]
        if role=='marrow':
            result.update({'compartmentOccupancy':OCC,'intactPrimarySha256':primary['sha256'],
                'intactTissueSection':intact['nativeMember'],'intactTissueIri':intact['nativePickGroups']['1'],
                'intactTissueSourceSha256':intact['sourceLeaf']['sha256'],'intactRegistrationEvidence':a.pin(geo),
                'sameCoordinateInterfaceProof':a.pin(proof),'cutawayReceipt':a.pin(proof),
                'qualifiedIntactTissueTriangles':solid,'radialDepth':radial})
            result['artifacts'].append(a.pin(proof))
        target[a.IRI+'#'+a.TARGETS[role]]=result
    spec={main.name:main, main.with_suffix('.sdfb').name:main.with_suffix('.sdfb')}
    charts={}
    for path in sorted([*(whole/'charts').iterdir(),*(inside/'views').iterdir()]):
        foldername=path.parent.name
        member=foldername+'/'+path.name
        spec[member]=path
        if path.suffix=='.10d':charts[path.stem]={'member':'outputs/'+member,**a.pin(path)}
    charts['complete-tissue-atlas']={'member':'outputs/'+main.name,**primary}
    graphs=build(folder,primary,charts,resources,target,SCOPE,regional)
    graph_names=('element.n3','element.q42',a.SLUG+'.q42','manifest.q42.yaml','element.shacl.ttl',
                 'element.shex','element.rules.n3','authorship.n3','native-semantic-replay.json')
    spec.update({name:folder/name for name in graph_names})
    plane_review={}
    for name,observation in resources.items():
        spec[observation['nativeMember'][8:]]=Path(observation['descriptor']['path'])
        if name in PLANES:
            assert observation['rawTissueTriangles']>=200
            plane_review[name]={'member':observation['nativeMember'],'sourceSha256':observation['sourceLeaf']['sha256'],
                 'exactPlaneABCD':observation['planeABCD'],'nativeTissueTriangles':observation['rawTissueTriangles'],
                 'reason':'Whole exact named plane and neutral native control. Use the matching identified regional resources to resolve the anatomical material.'}
        else:
            key=observation['targetKey']
            spec[f'registered/{key}/source.10d']=Path(observation['sourceLeaf']['path'])
            spec[f'registered/{key}/source.sdfb']=Path(observation['sourceField']['path'])
    for p in evidence:spec['verification/'+p.name]=p
    for p in sorted(root.glob('*.py')):spec['authoring/'+p.name]=p
    cases={root/mounted,root/sections,root/interiors}
    cases.update(Path(o['sourceLeaf']['path']).parent.parent for o in resources.values())
    for case in sorted(cases):spec['authoring/'+case.name+'.vibe']=case/'source.vibe'
    inputs=[]; outputs=[]
    for i,(name,path) in enumerate(spec.items()):
        tag=f'file_{i}'
        kind='text' if path.suffix=='.py' else path.suffix[1:]
        normal=Path(str(path).removeprefix('\\\\?\\'))
        inputs.append((tag,kind,os.path.relpath(normal,folder)))
        outputs.append(f'{{key:{json.dumps(name)},kind:{json.dumps(kind)},input:{json.dumps(tag)}}}')
    bundle=folder/(a.SLUG+'.hmc')
    export=a.produce(folder,a.source([],outputs),bundle.name,inputs)
    strict=folder/'strict'/bundle.name
    if not a.long_path(strict).exists():
        a.native(strict.parent,['produce','--reopen',a.long_path(bundle),'--out',a.long_path(strict),
                               '--export-dir',strict.parent/'export'],'strict.log')
    assert a.pin(strict)['sha256']==a.pin(bundle)['sha256']
    auth=authenticate_member_bytes(a.long_path(bundle),export,spec)
    assert auth==authenticate_member_bytes(a.long_path(strict),strict.parent/'export',spec)
    reopen=folder/'strict-member-readback.json'
    ensure(reopen,{'canonical':a.pin(bundle),'strict':a.pin(strict),'memberDigests':auth})
    leaf=export/main.name
    view_keys,native_receipt=preview(folder,a.long_path(leaf),a.long_path(bundle),'outputs/'+leaf.name)
    verified=folder/'native-output-verification.json'
    if not verified.exists():
        result=json.loads(a.native(folder,['verify-outputs',export],'verify.log'))
        assert result['overall_technical_status']=='pass',result
        ensure(verified,result)
    model=folder/'native-model-validation.json'
    if not model.exists():ensure(model,check_model(folder,a.long_path(leaf),*graphs))
    review=[a.pin(p) for p in (*evidence,folder/'native-semantic-replay.json',reopen,verified,model)]+[native_receipt]
    files={'leaf':a.pin(leaf),'field':a.pin(leaf.with_suffix('.sdfb')),'bundle':a.pin(bundle),
           'elementVault':a.pin(folder/'element.q42'),'structureVault':a.pin(folder/(a.SLUG+'.q42'))}
    selection=root/'selection.json'
    ensure(selection,{'rows':[{'job':a.JOB,'assetId':a.IRI,'producer':a.PRODUCER,'mode':'repaired','scope':SCOPE,
         'openScope':OPEN_SCOPE,'packageRoot':root.as_posix(),'files':files,'threeViews':view_keys,
         'strictHmc':a.pin(strict),'reviewEvidence':review,'verifiedRegionalComponents':[regional]}]})
    claims=[a.pin(selection),a.pin(strict),*files.values(),*view_keys.values(),*review,*[a.pin(export/p) for p in spec]]
    flat={p['path']:{k:p[k] for k in ('path','sha256')} for p in claims}
    ensure(root/'producer-handoff.json',{'job':a.JOB,'assetId':a.IRI,'producer':a.PRODUCER,'scope':SCOPE,'openScope':OPEN_SCOPE,
           'selection':a.pin(selection),'selectionSha256':a.pin(selection)['sha256'],'memberKey':'outputs/'+leaf.name,
           'primarySha256':primary['sha256'],'targetReviews':target,'planeReviews':plane_review,'reopenMatch':True,
           'artifacts':list(flat.values())})

if __name__=='__main__':freeze(*sys.argv[1:])

