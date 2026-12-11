# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Wave59 B mesh-to-field/cut sequencing for registered structural tissue charts."""
import argparse
import json
import author as a
import specimens as s

def put(key,resource):
    return '{key:'+json.dumps(key)+',resource:'+resource+'}'

def mount(rows,name,parts):
    rows.append(a.display(name,parts).replace('shading:"flat"','shading:"smooth"'))
    return name+'.mesh'

def rig(source):
    nodes=[
      ('structural-tissue-microscopy-chart-root',None,0,[0,0,0,0]),
      ('cortical-osteon-frame',0,.087,[0,0,0,0]),
      ('trabecular-arch-frame',0,.114,[0,0,0,0]),
      ('chondron-hyaline-frame',0,.135,[0,0,0,0]),
      ('sarcomere-z-disc-reference',0,.194,[.015,.015,-.015,.015]),
      ('triad-a-i-junction-reference',4,.043,[0,0,0,0]),
      ('tendon-load-axis',0,.154,[.045,.045,-.025,.025]),
      ('fibrocartilage-tidemark',6,.030,[.020,.020,-.010,.010]),
      ('bone-attachment-anchor',7,.043,[0,0,0,0]),
      (a.TARGETS['osteon'],1,.073,[0,0,0,0]),
      (a.TARGETS['marrow'],2,.083,[0,0,0,0]),
      (a.TARGETS['triad'],5,.086,[0,0,0,0]),
      ('first-terminal-cisterna-lumen',5,.093,[0,0,0,0]),
      ('second-terminal-cisterna-lumen',5,.093,[0,0,0,0])]
    joints=[]
    for name,parent,length,st in nodes:
        p={'iri':a.IRI+'#'+name,'bone_length_m':length,'swing_twist_rad':st,
           'solver_regime':0,'confidence_q8':148,'epistemic_tier':6}
        if parent is not None:p['parent']=parent
        joints.append(p)
    constraints=[{'iri':a.IRI+'#tendon-tidemark-load-guide','joint_a':6,'joint_b':8,
        'anchor_a_m':[.180,-.297,0],'anchor_b_m':[.180,-.186,0],
        'stiffness_n_m':80,'damping_n_s_m':2.2,'tolerance_m':.001,
        'closure_type':0,'rest_angle_rad':0,'provenance_word':6,'flags':0},
      {'iri':a.IRI+'#sarcomere-z-disc-excursion-guide','joint_a':4,'joint_b':5,
        'anchor_a_m':[-.248,-.097,0],'anchor_b_m':[-.248,.097,0],
        'stiffness_n_m':22,'damping_n_s_m':1.1,'tolerance_m':.001,
        'closure_type':0,'rest_angle_rad':0,'provenance_word':6,'flags':0}]
    def fmt(items):
        return '['+','.join('{'+','.join(k+':'+json.dumps(v) for k,v in item.items())+'}' for item in items)+']'
    return a.inv('rigged','kinetics.compile_skl2_rig',
        '{source:'+source+',joints:'+fmt(joints)+',loop_closures:'+fmt(constraints)+'}')

def whole(tag,field):
    rows=[]; output=[]
    osteon,cells=s.osteon(rows,cells=True)
    _,marrow=s.marrow(rows,fabric=True)
    cartilage=s.chondron(rows)
    triad=s.triad(rows)
    myofilaments=s.sarcomere(rows)
    attachment=s.enthesis(rows)
    groups={
      'cortical-osteon': [('osteonal-lamellae-and-canals',osteon,s.BONE),*cells],
      'cancellous-trabecular-marrow':marrow,
      'hyaline-chondron':cartilage,
      'sarcomere':myofilaments,
      'triad':triad,
      'four-zone-enthesis':attachment}
    parts=[]
    for group,members in groups.items():
        parts.extend(members)
        token=group.replace('-','_')
        mount(rows,token,members)
        output+=[put('charts/'+group+'.10d',token+'.container_10d'),
                 put('charts/'+group+'.png',token+'.turntable_png')]
    mesh=mount(rows,'complete_tissue_atlas',parts)
    rows.append(a.encode('primary',mesh,a.IRI))
    output.append(put('charts/complete-tissue-atlas.png','complete_tissue_atlas.turntable_png'))
    if field:
        rows.append(a.seal('whole_signed',mesh,'unassigned-mixed-chart-control',56,
                          'intact-structural-tissue','primary',.004))
        rows.append(rig('whole_signed.asset'))
        output += [put(a.SLUG+'.10d','rigged.container_10d'),put(a.SLUG+'.sdfb','whole_signed.field')]
    else:
        output.append(put('mounted-structural-tissue.10d','primary'))
    return a.produce(a.HERE/tag,a.source(rows,output),'native-tissue.hmc')

def region(tag,key,refine):
    rows=[]; poses={}
    if key=='osteon':
        mesh,_=s.osteon(rows)
        target=a.TARGETS[key]; wall='cortical-osteonal-matrix'
        plane=[1,0,0,0]
    elif key in ('marrow','marrow-intact','sinusoid'):
        support,_=s.marrow(rows)
        mesh=support if key=='marrow' else 'marrow_with_sinusoid.mesh'
        target=a.TARGETS['marrow'] if key=='marrow' else 'marrow-sinusoidal-blood-lumen'
        wall='cancellous-trabecular-tissue' if key=='marrow' else 'hematopoietic-marrow-and-stroma'
        plane=s.PLANES['transverse-osteon-and-trabecular-arch']
    elif key=='chondron':
        s.chondron(rows)
        mesh='chondrocyte'; target='unassigned-occupied-lacuna-control'; wall='chondrocyte'
        plane=s.PLANES['axial-chondron-lacunar-capsule']
    elif key=='enthesis':
        layers=s.enthesis(rows)
        mesh=mount(rows,'registered_enthesis',layers)
        target='unassigned-tidemark-tissue-control'; wall='four-zone-fibrocartilaginous-enthesis'
        plane=s.PLANES['longitudinal-sarcomere-triad-and-enthesis-tidemark']
    else:
        s.triad(rows)
        mesh,center=s.TRIAD_LOCAL[key]
        target=a.TARGETS['triad'] if key=='first' else 'transverse-tubule-lumen' if key=='triad' else key+'-terminal-cisterna-lumen'
        wall='sarcolemmal-t-tubule-membrane' if key=='triad' else key+'-terminal-cisterna-membrane'
        plane=s.PLANES['longitudinal-sarcomere-triad-and-enthesis-tidemark']
        if refine:
            poses={'refine':['refinement_bounds:'+json.dumps([[center[0]-.030,-.025,-.019],[center[0]+.030,.025,.019]])]}
    rows.append(a.seal('region_signed',mesh,target,48,wall,**poses))
    output=[put('source.10d','region_signed.asset'),put('source.sdfb','region_signed.field')]
    return a.produce(a.HERE/tag,a.source(rows,output),'native-region.hmc')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('key')
    p.add_argument('tag')
    p.add_argument('--field',action='store_true')
    p.add_argument('--refine',action='store_true')
    args=p.parse_args()
    print(whole(args.tag,args.field) if args.key=='whole' else region(args.tag,args.key,args.refine))
