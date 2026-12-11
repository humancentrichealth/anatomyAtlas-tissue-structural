# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Quantized topology, cell inclusion and registered microanatomical route proofs."""
from collections import defaultdict, deque
from itertools import product
from math import dist
from pathlib import Path
import json
import sys
import author as a
from specimens import SCALE, PLANES
from topology import inspect_leaf, decode_geometry, sha_mesh, section_contours
from signed_graph import lattice, STEPS
from crossings import surface_pair_screen

def positive_component(field,hints):
    shape,phi,coords,index=lattice(field)
    selected={role:index(p) for role,p in hints.items()}
    starting=next(iter(selected.values()))
    assert phi(starting)>0
    todo=deque([starting]); seen={starting}; exterior=[]
    while todo:
        p=todo.popleft()
        if any(k in (0,n-1) for k,n in zip(p,shape)):
            exterior.append(p)
            # The native lumen-to-exterior path already proves openness.
            break
        for shift in STEPS:
            q=tuple(x+y for x,y in zip(p,shift))
            if q not in seen and all(0<=v<n for v,n in zip(q,shape)) and phi(q)>0:
                todo.append(q);seen.add(q)
    return {'sdfb':a.pin(field),'effectiveShape':shape,'visitedPositiveNodes':len(seen),'boundaryReached':bool(exterior),
            'boundaryPointM':coords(exterior[0]) if exterior else None,
            'stations':{role:{'requestedM':hints[role],'sampleM':coords(p),'positiveMetres':phi(p),
                             'inFoundComponent':p in seen} for role,p in selected.items()}}

def line(field,starts,ends):
    _,phi,coords,index=lattice(field)
    stations=[tuple(a+(b-a)*i/96 for a,b in zip(starts,ends)) for i in range(97)]
    points=list(dict.fromkeys(index(p) for p in stations))
    return {'minimumM':min(phi(p) for p in points),'nodes':len(points),
            'firstMetres':coords(points[0]),'lastMetres':coords(points[-1])}

def triangles_toward(points,faces,predicate):
    return [tuple(sum(points[i][k] for i in face)/3 for k in range(3)) for face in faces
            if predicate(tuple(sum(points[i][k] for i in face)/3 for k in range(3)))]

def cohort_fit(primary,local,predicate):
    lpoints,lfaces=decode_geometry(local)
    wpoints,wfaces=decode_geometry(primary)
    lcentres=triangles_toward(lpoints,lfaces,lambda q:True)
    wcentres=triangles_toward(wpoints,wfaces,predicate)
    lrange=[max(p[i] for p in lpoints)-min(p[i] for p in lpoints) for i in range(3)]
    wrange=[max(p[i] for p in wpoints)-min(p[i] for p in wpoints) for i in range(3)]
    bound=(dist(lrange,[0,0,0])+dist(wrange,[0,0,0]))/65535+.000001
    bucket=lambda p:tuple(int(x//bound) for x in p)
    slots=defaultdict(list)
    for p in wcentres:slots[bucket(p)].append(p)
    neighbors=list(product((-1,0,1),repeat=3))
    delta=[]
    for p in lcentres:
        bx=bucket(p)
        delta.append(min((dist(p,c) for offset in neighbors
                          for c in slots.get(tuple(i+j for i,j in zip(bx,offset)),())),default=1.))
    assert max(delta)<bound,(local,max(delta),bound)
    return {'primary':a.pin(primary),'registeredSource':a.pin(local),'nativeTriangles':len(lfaces),
            'allCanonicalTriangleCentroidsWithinEncodingBound':True,'maximumMetres':float(max(delta)),
            'sumEncodingToleranceMetres':bound}

def run(tag,cuts):
    root=a.HERE/tag
    leaf=root/'export'/(a.SLUG+'.10d')
    readback=inspect_leaf(leaf)
    assert all(readback[k] for k in ('hasHolo','hasSdfb','hasCbld','hasSkl2'))
    assert not any(readback[k] for k in ('boundaryEdges','unbalancedEdges','nonmanifoldEdges','degenerateFaces'))
    cross=surface_pair_screen(*decode_geometry(leaf))
    assert cross['crossingPairs']==0,cross
    rows=json.loads((a.HERE/cuts/'descriptor-registration.json').read_bytes())['sections']
    named={r['targetKey']:{k:Path(r[k]['path']) for k in ('sourceLeaf','sourceField')}
           for r in rows.values() if r['targetKey']!='whole'}
    field=lambda key:named[key]['sourceField']
    routes={
      'osteon':positive_component(field('osteon'),{
          'volkmann':(0,0,0),'left-haversian':(-.022,-.026,0),'right-haversian':(.022,-.026,0),
          'left-haversian-upper':(-.022,.020,0),'right-haversian-upper':(.022,.020,0)}),
      'marrow':positive_component(field('marrow'),{'registered-removed-occupant':(.224,-.026,0)}),
      'sinusoid':positive_component(field('sinusoid'),{'native-blood-lumen':(.226,-.026,0)}),
      't-tubule':positive_component(field('triad'),{'patent-invagination':(-.116,0,0)}),
      'first-cisterna':positive_component(field('first'),{'first-sr':(-.157,0,0)}),
      'second-cisterna':positive_component(field('second'),{'second-sr':(-.074,0,0)})}
    for name,item in routes.items():
        assert item['boundaryReached']==(name=='t-tubule'),(name,item)
        assert all(v['inFoundComponent'] for v in item['stations'].values()),(name,item)
    routes['t-tubule']['centralRouteToBothActualMouths']={
        name:line(field('triad'),(-.116,0,0),(-.116,0,end))
        for name,end in [('superficial',-.046),('retained-opposite',.046)]}
    assert all(v['minimumM']>0 for v in routes['t-tubule']['centralRouteToBothActualMouths'].values())
    marrow=cohort_fit(leaf,named['marrow-intact']['sourceLeaf'],lambda q:q[0]>.11 and q[1]>-.10)
    support=cohort_fit(leaf,named['marrow']['sourceLeaf'],lambda q:q[0]>.11 and q[1]>-.10)
    coframes={'marrow-intact':marrow,'architectural-arch':support}
    for role in ('osteon','triad','first','second','chondron','enthesis'):
        coframes[role]=cohort_fit(leaf,named[role]['sourceLeaf'],lambda q:True)
    sections={role:section_contours(decode_geometry(record['sourceLeaf']),next(
               r['planeABCD'] for r in rows.values() if r['targetKey']==role))
              for role,record in named.items()}
    data={'primary':a.pin(leaf),'inlineMeshSha256':sha_mesh(leaf),'primaryNativeTopology':readback,
          'properSurfaceScreen':cross,'registeredGeometry':coframes,'positiveComponents':routes,
          'sections':sections,'chartCalibrations':SCALE,
          'triadToSarcomereRegistration':{'triadOriginM':[-.116,0,0],'sarcomereAIJunctionM':[-.248,.057,0],
             'scale':1.4/12,'rotation':'identity','relativeToOrigin':'Sarcomere point = A–I landmark + 1.4/12 × (triad point − triad origin)'},
          'retainedOccupiedMarrow':{'periosteumToEndosteumNormalizedDepth':[.07,.82],
             'gapReason':'The donor surface inset 0.2% axially and 0.4% radially preserves separate watertight native solids.',
             'sinusoidalScope':'A finite true blood compartment in the occupied marrow source. The donor section retains this compartment and excludes it from marrow tissue counts.'},
          'micromechanics':{'rigIsSyntheticTeachingMotion':True,'forceParametersGeneralizeClinically':False,
             'sarcomereZDiscMidplanesM':[-.097,.097],'sarcomereRestLengthMicrometres':2.328,
             'enthesisTidemarkStationM':-.228,'enthesisTeachingLayerOrder':
               ['tendon','unmineralized fibrocartilage','mineralized fibrocartilage','bone']}}
    a.save(a.HERE/cuts/'physical-geometry-and-routes.json',data)

if __name__=='__main__':run(*sys.argv[1:])
